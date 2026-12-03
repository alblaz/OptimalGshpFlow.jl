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
`condenser.jl` (`CONDENSER_PLATES`, `CONDENSER_VS`, `CONDENSER_Q1`), so that including the examples
solves nothing; `check_sizing()` re-derives them.

Usage:
    include("examples/sizing.jl")
    ev = size_evaporator(); cd = size_condenser(); check_sizing(ev, cd)
=#
include(joinpath(@__DIR__, "condenser.jl"))

const PINCH_EVAPORATOR, PINCH_CONDENSER = 1.5, 2.0

# NonlinearSolve with the results through barriers (`solve` is inferred as `Any`)
function solve_barrier(S, u0)
    sol = solve(NonlinearProblem(S, u0), TrustRegion(); abstol = 1e-10)
    u = convert(Vector{Float64}, sol.u)::Vector{Float64}
    return (ok = SciMLBase.successful_retcode(sol)::Bool && all(isfinite, u), u = u)
end

"""
    evaporator_sizing_point(np; r = ClapeyronRefrigerant(REFRIGERANT), u0 = nothing) -> NamedTuple

Standalone evaporator with `np` plates at the design point (brine inlet `DESIGN.Thh`, flow
`DESIGN.Vs`, displacement `DESIGN.Vref`): pinch, evaporation temperature, two-phase duty.
"""
function evaporator_sizing_point(np; r = ClapeyronRefrigerant(REFRIGERANT), u0 = nothing)
    phx = study_plates(np)
    e = Evaporator(refrigerant = r, secondaryfluid = BRINE_PROPS, plateheatexchanger = phx, hei = DESIGN.hei,
                   Vs = DESIGN.Vs, Vref = DESIGN.Vref, ΔTsup = ΔTSUP)
    S = ComponentSystem((evaporator = e,); nodes = (T_out = (:evaporator => :Ts_out,), T_in = (:evaporator => :Ts_in,)),
                        fixed = (T_in = DESIGN.Thh,))
    g = u0 === nothing ? initial_guess(S; evaporator = (Te = DESIGN.Te, Qe = DESIGN.Qnom, Qsup = 0.03DESIGN.Qnom,
                                                        Ts_m = DESIGN.Thh - 0.1), nodes = (T_out = DESIGN.Thl,)) : u0
    s = solve_barrier(S, g)
    ph = physical(S, s.u)
    ep = evaporator_profiles(e, ph.evaporator, port_values(S, s.u, :evaporator))
    return (np = np, A = phx.A, ok = s.ok, u = s.u, pinch = minimum(ep.Ts .- ep.Tr), Te = ph.evaporator.Te,
            Qe = ph.evaporator.Qe, Ts_out = ph.nodes.T_out, end_error = ep.end_error)
end

"""
    condenser_sizing_point(np; r = ClapeyronRefrigerant(REFRIGERANT), Vs = :fivekelvin) -> NamedTuple

Compressor + condenser with `np` plates at the design suction state (dew point at `DESIGN.Te`,
`ΔTSUP` superheat, mass flow ρ `DESIGN.Vref`), water in at `TW_IN` with the flow `Vs`, or with the
flow of a 5 K rise (`Vs = :fivekelvin`: fixed point on the heat output): pinch, condensing
temperature, water outlet, heat output.
"""
function condenser_sizing_point(np; r = ClapeyronRefrigerant(REFRIGERANT), Vs = :fivekelvin)
    cphx = study_plates(np)
    pe, Tsuc = OptimalGshpFlow._p_dew(r, DESIGN.Te), DESIGN.Te + ΔTSUP
    m = ρ_pT(r, pe, Tsuc; phase = :vapor) * DESIGN.Vref
    Tm = (TW_IN + TW_OUT) / 2
    V = Vs === :fivekelvin ? 7000.0 / (WATER.ρ(Tm) * WATER.cp(Tm) * (TW_OUT - TW_IN)) : float(Vs)
    local x, S, s
    for _ in 1:(Vs === :fivekelvin ? 6 : 1)
        cond = Condenser(refrigerant = r, secondaryfluid = WATER, plateheatexchanger = cphx, Vs = V, Qscale = 7000.0)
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
    return (np = np, A = cphx.A, ok = s.ok, Vs = S.components.condenser.Vs, pinch = minimum(cp.Tr .- cp.Tw),
            T_dew = T_dew(r, x.nodes.pc), Tw_out = x.nodes.Tw_out, Q1 = x.condenser.Qd + x.condenser.Qc,
            Qd = x.condenser.Qd, end_error = cp.end_error)
end

# smallest plate count with pinch ≤ target (pinch falls with the plates); `point(np)` → (; ok, pinch)
function size_plates(point, target; np0 = 6, npmax = 80)
    np = np0
    p = point(np)
    while p.ok && p.pinch > target && np < npmax
        np += 1
        p = point(np)
    end
    p.ok && p.pinch ≤ target || error("no plate count up to $npmax reaches a pinch of $target K")
    return p
end

size_evaporator(; target = PINCH_EVAPORATOR, kw...) = size_plates(np -> evaporator_sizing_point(np; kw...), target)
size_condenser(; target = PINCH_CONDENSER, kw...) = size_plates(np -> condenser_sizing_point(np; kw...), target)

function check_sizing(ev, cd)
    @printf("evaporator: %d plates, A = %.3f m², pinch %.2f K (target %.1f), Te %.2f °C, Qe %.0f W, brine out %.2f °C\n",
            ev.np, ev.A, ev.pinch, PINCH_EVAPORATOR, ev.Te - 273.15, ev.Qe, ev.Ts_out - 273.15)
    @printf("condenser:  %d plates, A = %.3f m², pinch %.2f K (target %.1f), T_dew %.2f °C, water out %.2f °C, Q1 %.0f W (Qd %.0f), Vs %.4e m³/s\n",
            cd.np, cd.A, cd.pinch, PINCH_CONDENSER, cd.T_dew - 273.15, cd.Tw_out - 273.15, cd.Q1, cd.Qd, cd.Vs)
    @printf("in the examples: evaporator %d plates, condenser %d plates, Vs %.4e, Q1 %.0f W%s\n", EVAPORATOR_PLATES,
            CONDENSER_PLATES, CONDENSER_VS, CONDENSER_Q1,
            (ev.np, cd.np) == (EVAPORATOR_PLATES, CONDENSER_PLATES) && isapprox(cd.Vs, CONDENSER_VS; rtol = 1e-3) ?
            " (up to date)" : " (out of date: update the constants)")
end
