#= Model-based sizing of the evaporator and the condenser (pinch targets, user decision 2026-11-21).

The design points of the study are unchanged:
- evaporator: R290, two-phase duty `DESIGN.Qnom` = 6 kW at Te ≈ 0 °C, brine 4.35 → 1.35 °C
  (`DESIGN.Vs`), displacement `DESIGN.Vref`, liquid at 40 °C (`DESIGN.hei`);
- condenser: the compressor discharge of that suction state (ηis), water 30 → 35 °C.
Before, the areas came from A = Q/(U ΔT_lm) with an assumed U = 2000 W/(m² K). The model reaches
less (condenser: UA 58 % of the assumed one, desuperheating ignored), so the approaches were larger
than intended (condenser: 7.6 K at the dew point). Here each exchanger gets the smallest number of
plates (0.5 × 0.15 m, ϕ 1.189, the plate of the study) for which the solved component reaches the
target pinch, the minimum temperature difference along its profiles (`evaporator_profiles`,
`condenser_profiles`): 1.5 K in the evaporator, 2 K in the condenser. The condenser pinch is where
the profiles put it (the dew point for R290; the water may leave above the condensing temperature
by up to Q_d/C_w); its water flow is the one of a 5 K rise at the solved heat output.

The results are written as constants in `optimalflow_components.jl` (`EVAPORATOR_PLATES`) and
`condenser.jl` (`CONDENSER_PLATES`, `CONDENSER_VS`, `CONDENSER_Q1`), now from `MACHINES`, so that
including the examples solves nothing; `size_machines()` re-derives them.

Machines (user, 2026-12-09): the plate and the criterion are options, `size_machines()` re-derives the
three machines of `MACHINES` (`optimalflow_components.jl`): the study plate on the thermal pinch
targets, Longo's commercial plate on the same targets, and Longo's plate on commercial-practice
approaches (3 K / 5 K, the default machine). `PressureDropLimit` sizes on the secondary Δp instead.

Usage:
    include("examples/sizing.jl")
    ms = size_machines(); report_machines(ms); check_machines(ms)
=#
include(joinpath(@__DIR__, "condenser.jl"))

const PINCH_EVAPORATOR, PINCH_CONDENSER = 1.5, 2.0              # thermal sizing (9i)
const PINCH_EVAPORATOR_COMPACT, PINCH_CONDENSER_COMPACT = 3.0, 5.0  # commercial-practice approaches (user, 2026-12-09)

# NonlinearSolve with the results through barriers (`solve` is inferred as `Any`)
function solve_barrier(S, u0)
    sol = solve(NonlinearProblem(S, u0), TrustRegion(); abstol = 1e-10)
    u = convert(Vector{Float64}, sol.u)::Vector{Float64}
    return (ok = SciMLBase.successful_retcode(sol)::Bool && all(isfinite, u), u = u)
end

"""
    evaporator_sizing_point(np; r = ClapeyronRefrigerant(REFRIGERANT), plate = MACHINE.plate,
                            htc = MACHINE.brine_htc, u0 = nothing) -> NamedTuple

Standalone evaporator with `np` plates (`plate(np)`, brine-side correlation `htc`) at the design
point (brine inlet `DESIGN.Thh`, flow `DESIGN.Vs`, displacement `DESIGN.Vref`): pinch, evaporation
temperature, two-phase duty, brine pressure drop `Δp` and refrigerant mass flux `G`.
"""
function evaporator_sizing_point(np; r = ClapeyronRefrigerant(REFRIGERANT), plate = MACHINE.plate, htc = MACHINE.brine_htc,
                                 u0 = nothing)
    phx = plate(np)
    e = Evaporator(refrigerant = r, secondaryfluid = BRINE_PROPS, plateheatexchanger = phx, hei = DESIGN.hei,
                   Vs = DESIGN.Vs, Vref = DESIGN.Vref, ΔTsup = ΔTSUP, secondary_htc = htc)
    S = ComponentSystem((evaporator = e,); nodes = (T_out = (:evaporator => :Ts_out,), T_in = (:evaporator => :Ts_in,)),
                        fixed = (T_in = DESIGN.Thh,))
    g = u0 === nothing ? initial_guess(S; evaporator = (Te = DESIGN.Te, Qe = DESIGN.Qnom, Qsup = 0.03DESIGN.Qnom,
                                                        Ts_m = DESIGN.Thh - 0.1), nodes = (T_out = DESIGN.Thl,)) : u0
    s = solve_barrier(S, g)
    ph = physical(S, s.u)
    ep = evaporator_profiles(e, ph.evaporator, port_values(S, s.u, :evaporator))
    Tm = (DESIGN.Thh + ph.nodes.T_out) / 2
    m = ρ_pT(r, OptimalGshpFlow._p_dew(r, ph.evaporator.Te), ph.evaporator.Te + ΔTSUP; phase = :vapor) * DESIGN.Vref
    return (np = np, A = phx.A, ok = s.ok, u = s.u, pinch = minimum(ep.Ts .- ep.Tr), Te = ph.evaporator.Te,
            Qe = ph.evaporator.Qe, Ts_out = ph.nodes.T_out, end_error = ep.end_error,
            Δp = pressure_drop_evap(DESIGN.Vs, phx, BRINE_PROPS, Tm), Re = plate_reynolds(DESIGN.Vs, phx, BRINE_PROPS.ρ(Tm), BRINE_PROPS.μ(Tm)),
            G = OptimalGshpFlow.channel_mass_flux(phx, m))
end

"""
    condenser_sizing_point(np; r = ClapeyronRefrigerant(REFRIGERANT), Vs = :fivekelvin, plate = MACHINE.plate,
                           htc = MACHINE.water_htc) -> NamedTuple

Compressor + condenser with `np` plates (`plate(np)`, water-side correlation `htc`) at the design suction state (dew point at `DESIGN.Te`,
`ΔTSUP` superheat, mass flow ρ `DESIGN.Vref`), water in at `TW_IN` with the flow `Vs`, or with the
flow of a 5 K rise (`Vs = :fivekelvin`: fixed point on the heat output): pinch, condensing
temperature, water outlet, heat output, water pressure drop `Δp`, Reynolds number `Re` (on 2b).
"""
function condenser_sizing_point(np; r = ClapeyronRefrigerant(REFRIGERANT), Vs = :fivekelvin, plate = MACHINE.plate,
                                htc = MACHINE.water_htc)
    cphx = plate(np)
    pe, Tsuc = OptimalGshpFlow._p_dew(r, DESIGN.Te), DESIGN.Te + ΔTSUP
    m = ρ_pT(r, pe, Tsuc; phase = :vapor) * DESIGN.Vref
    Tm = (TW_IN + TW_OUT) / 2
    V = Vs === :fivekelvin ? 7000.0 / (WATER.ρ(Tm) * WATER.cp(Tm) * (TW_OUT - TW_IN)) : float(Vs)
    local x, S, s
    for _ in 1:(Vs === :fivekelvin ? 6 : 1)
        cond = Condenser(refrigerant = r, secondaryfluid = WATER, plateheatexchanger = cphx, Vs = V, Qscale = 7000.0,
                         secondary_htc = htc)
        S = ComponentSystem((compressor = Compressor(refrigerant = r, ηis = ηIS), condenser = cond);
            nodes = (p_suc = (:compressor => :p_suc,), T_suc = (:compressor => :T_suc,), m = (:compressor => :m, :condenser => :m),
                     pc = (:compressor => :pc, :condenser => :pc), h_dis = (:compressor => :h_dis, :condenser => :h_in),
                     h_out = (:condenser => :h_out,), Tw_in = (:condenser => :Tw_in,), Tw_out = (:condenser => :Tw_out,)),
            fixed = (p_suc = pe, T_suc = Tsuc, m = m, Tw_in = TW_IN))
        pc = OptimalGshpFlow._p_dew(r, TCOND - 3)
        h_dis = compression_state(r, pe, Tsuc, 0.0, pc, ηIS).h_out
        Q = m * (h_dis - h_bubble(r, pc))
        s = solve_barrier(S, initial_guess(S; condenser = (Qd = 0.15Q, Qc = 0.85Q, Tw_m = TW_OUT - 0.5),
                                           nodes = (pc = pc, h_dis = h_dis, h_out = h_bubble(r, pc), Tw_out = TW_OUT)))
        x = physical(S, s.u)
        Q1 = x.condenser.Qd + x.condenser.Qc
        Vs === :fivekelvin && (V = Q1 / (WATER.ρ(Tm) * WATER.cp(Tm) * (TW_OUT - TW_IN)))
    end
    cp = condenser_profiles(S.components.condenser, x.condenser, port_values(S, s.u, :condenser))
    pv = port_values(S, s.u, :condenser)
    Vw = S.components.condenser.Vs
    return (np = np, A = cphx.A, ok = s.ok, Vs = Vw, pinch = minimum(cp.Tr .- cp.Tw),
            T_dew = T_dew(r, x.nodes.pc), Tw_out = x.nodes.Tw_out, Q1 = x.condenser.Qd + x.condenser.Qc,
            Qd = x.condenser.Qd, end_error = cp.end_error, Δp = pressure_drop(S.components.condenser, pv),
            Re = plate_reynolds(Vw, cphx, WATER.ρ(Tm), WATER.μ(Tm)), G = OptimalGshpFlow.channel_mass_flux(cphx, m))
end

# sizing criteria: the smallest plate count that meets the criterion (pinch and pressure drop both
# fall with the plates)
"Pinch (minimum temperature difference along the profiles) at most `target` [K]: the thermal sizing of 9i."
struct PinchTarget
    target::Float64
end
"""Secondary-side pressure drop at most `Δp_max` [Pa] at the design flow: the fewest plates within the
limit (Alfa Laval lists floor-heating selections with 10–20 kPa); the pinch follows. Not a design
criterion on its own with a fixed plate: on Longo's plate, 20 kPa gives a 13-plate condenser
condensing at 49 °C (pinch 15 K) for water 30 → 35 °C; commercial units reach 10–55 kPa with longer,
narrower channels at a reasonable approach."""
struct PressureDropLimit
    Δp_max::Float64
end
meets(c::PinchTarget, p) = p.pinch ≤ c.target
meets(c::PressureDropLimit, p) = p.Δp ≤ c.Δp_max
describe(c::PinchTarget) = @sprintf("pinch ≤ %.1f K", c.target)
describe(c::PressureDropLimit) = @sprintf("Δp ≤ %.0f kPa", c.Δp_max / 1e3)

# smallest plate count meeting `criterion`; `point(np)` → (; ok, pinch, Δp). Points that do not solve
# (too few plates) are skipped.
function size_plates(point, criterion; np0 = 4, npmax = 200)
    for np in np0:npmax
        p = point(np)
        p.ok && meets(criterion, p) && return p
    end
    error("no plate count up to $npmax meets $(describe(criterion))")
end

size_evaporator(; criterion = PinchTarget(PINCH_EVAPORATOR), kw...) = size_plates(np -> evaporator_sizing_point(np; kw...), criterion)
size_condenser(; criterion = PinchTarget(PINCH_CONDENSER), kw...) = size_plates(np -> condenser_sizing_point(np; kw...), criterion)

"""
    size_machines() -> NamedTuple

The three machines of `MACHINES`, re-derived (each an `(evaporator, condenser)` pair of sizing
points): the study plate on the thermal pinch targets (1.5 K / 2 K, 9i; Wanniarachchi), Longo's plate
(Martin–Lévêque brine, Longo water) on the same targets, and Longo's plate on commercial-practice
approaches (3 K / 5 K: compact; the pressure drops follow).
"""
function size_machines()
    one(plate, be, wa, te, tc) = (evaporator = size_evaporator(criterion = PinchTarget(te), plate = plate, htc = be),
                                  condenser = size_condenser(criterion = PinchTarget(tc), plate = plate, htc = wa))
    return (study_pinch = one(study_plates, Wanniarachchi(), Wanniarachchi(), PINCH_EVAPORATOR, PINCH_CONDENSER),
            longo_pinch = one(longo_plate, MartinLeveque(), LongoWater(), PINCH_EVAPORATOR, PINCH_CONDENSER),
            longo_compact = one(longo_plate, MartinLeveque(), LongoWater(), PINCH_EVAPORATOR_COMPACT, PINCH_CONDENSER_COMPACT))
end

function report_machines(ms)
    @printf("%-14s %-10s %4s %6s %6s %8s %6s %6s %7s\n", "machine", "exchanger", "np", "A[m²]", "pinch", "Δp[kPa]", "Re", "G", "T[°C]")
    for (name, m) in pairs(ms), (side, p) in pairs(m)
        T = side === :evaporator ? p.Te : p.T_dew
        @printf("%-14s %-10s %4d %6.2f %6.2f %8.2f %6.0f %6.1f %7.2f\n", name, side, p.np, p.A, p.pinch, p.Δp / 1e3, p.Re, p.G,
                T - 273.15)
    end
end

# the sized machines against the constants of `MACHINES`
function check_machines(ms)
    for (name, m) in pairs(ms)
        c = MACHINES[name]
        ok = (m.evaporator.np, m.condenser.np) == (c.ne, c.nc) && isapprox(m.condenser.Vs, c.Vw; rtol = 1e-6)
        @printf("%-14s evaporator %d (constant %d), condenser %d (%d), Vw %.6e (%.6e): %s\n", name, m.evaporator.np, c.ne,
                m.condenser.np, c.nc, m.condenser.Vs, c.Vw, ok ? "up to date" : "out of date: update MACHINES")
    end
end
