#= Closed heat-pump cycle (step 9d): R290 and R454C with the condenser on the water side.

Evaporator + compressor + condenser + borehole solved together (`heatpump_cycle`): the condensing
pressure follows from the water side (R290-sized condenser of `examples/condenser.jl`, floor heating
water in at 30 °C, fixed water flow), the evaporator inlet enthalpy from the condenser outlet.
Each point is compared with the open cycle of the optimal-flow study (evaporator + borehole,
`hei` and condensing temperature from a convention, 5h) at the same ground temperature and brine
flow: which convention (`:bubble`, `:midpoint`, `:dew`) the closed cycle supports for R454C, and
the COP difference between the two refrigerants. Machine size as in 5h (same nominal two-phase
duty, `refrigerant_design(r)`, midpoint). No suction pressure drop on either side (compared like
for like).

Usage:
    include("examples/cycle.jl")
    r290 = ClapeyronRefrigerant("R290")
    r454c = ClapeyronRefrigerant(["R32", "R1234yf"]; mass_fractions = [0.215, 0.785], name = "R454C")
    rows = [compare_cycle(r290); compare_cycle(r454c)]; report_cycle(rows)
(one refrigerant per call: a vector of both has an abstract element type, and the loop body would
be inferred on the abstract `ClapeyronRefrigerant`, Clapeyron included: no result in 30 min)
=#
include(joinpath(@__DIR__, "condenser.jl"))

const TBS_CYCLE = 273.15 .+ (8.0, 0.0, -5.0)

# closed cycle of the refrigerant `r` (same machine as the open study: `refrigerant_design(r)`)
function cycle_system(r; Vf = 1.0, Tb = TB, Tw_in = TW_IN, design = refrigerant_design(r), sf = BRINE_PROPS,
                      condensation = LongoJH(), evaporator_phx = PHX, condenser_phx = CPHX, ΔTsup = ΔTSUP,
                      bh = BOREHOLE, compressor_model = ConstantEfficiency(ηIS), ΔTsub = 0.0, brine_htc = BRINE_HTC,
                      water_htc = WATER_HTC, water_Vs = CONDENSER_DESIGN.Vs, valve = nothing, charge = nothing,
                      void = RouhaniAxelsson())
    Vs = Vf * DESIGN.Vs
    evap = Evaporator(refrigerant = r, secondaryfluid = sf, plateheatexchanger = evaporator_phx, hei = nothing,
                      hei_nominal = design.hei, Vs = Vs, Vref = design.Vref, ΔTsup = ΔTsup, secondary_htc = brine_htc)
    comp = Compressor(refrigerant = r, model = compressor_model)
    cond = Condenser(refrigerant = r, secondaryfluid = WATER, plateheatexchanger = condenser_phx, Vs = water_Vs,
                     Qscale = CONDENSER_DESIGN.Q1, condensation = condensation, ΔTsub = ΔTsub, secondary_htc = water_htc)
    bhx = BoreholeHX(borehole = bh, secondaryfluid = sf, Vs = Vs, λground = λGROUND)
    # valve: `nothing` (perfect superheat control at ΔTsup) or a function of the refrigerant returning
    # an `ExpansionValveModel` (examples/valve.jl)
    v = valve === nothing ? nothing : ExpansionValve(refrigerant = r, model = valve(r))
    # charge: `nothing` (outlet set by ΔTsub) or the refrigerant mass [kg] (examples/charge_input.jl)
    ch = charge === nothing ? nothing : ChargeBalance(refrigerant = r, M = charge, model = ChargeModel(void = void))
    return heatpump_cycle(evaporator = evap, compressor = comp, condenser = cond, borehole = bhx, Tb = Tb, Tw_in = Tw_in, valve = v,
                          charge = ch)
end

# heat output of the condenser: desuperheating + condensation (+ subcooling, if the zone exists)
condenser_duty(x) = x.Qd + x.Qc + (haskey(x, :Qs) ? x.Qs : zero(x.Qc))

# scroll compressor of the machine (semi-empirical, `ScrollCompressor`): `base` its parameters
# (default the generic ones, Cuevas et al. 2010; a compressor of the private data, e.g.
# `load_data(:compressor, name)`), resized (`with_displacement`) so that its volume flow at the
# design point (dew 0 °C, 3.5 K superheat, condensing at TCOND) is the machine's `Vref`: it delivers
# the design mass flow there
const SCROLL_BASE = ScrollCompressor(Vs = 1.0)
function scroll_model(r; design = refrigerant_design(r), base = SCROLL_BASE)
    pe, pc = OptimalGshpFlow._p_dew(r, DESIGN.Te), OptimalGshpFlow._p_dew(r, TCOND)
    ηv = volumetric_efficiency(base, pe, pc)
    return with_displacement(base, design.Vref / ηv)
end
# the same compressor with a drive efficiency (frequency converter)
with_drive(sc::ScrollCompressor, η) = ScrollCompressor(; Vs = sc.Vs, rv = sc.rv, α = sc.α, W0 = sc.W0, c_leak = sc.c_leak,
                                                      n_leak = sc.n_leak, ξ = sc.ξ, speed = sc.speed, η_drive = η)

cycle_guess(S, Tb) = heatpump_guess(S; Te = Tb - 8, Tc = TCOND, T_cold = Tb - 6, T_warm = Tb - 2, Tw_out = TW_OUT)

# NonlinearSolve on the closed cycle, results through barriers (`solve` is inferred as `Any`: its
# `u` passed on to the post-processing would infer the model, Clapeyron included, on it)
#
# Default: Newton with a backtracking line search, at most 50 iterations, then the trust region
# from the same start if it fails. On 278 recorded part-load problems (fixed subcooling and charge
# as an input, weighted to the slow ones; 2026-12-11) against TrustRegion alone: 10 against 24–26
# median iterations, the long tail gone (TrustRegion crept up to 900 iterations), 17 more problems
# solved with the charge as an input, none lost with a fixed subcooling, 1.9–2.4 × faster, the
# same solutions (1e-9). Other trust-region radius schemes, Levenberg–Marquardt and RobustMultiNewton
# were no better or much slower; Broyden failed. `alg` gives a single algorithm instead.
const NEWTON_BT = NewtonRaphson(; linesearch = NonlinearSolve.BackTracking())
function cycle_solve(S, u0; alg = nothing, abstol = 1e-10)
    alg === nothing || return _cycle_solve(S, u0, alg, abstol, 1000)
    s = _cycle_solve(S, u0, NEWTON_BT, abstol, 50)
    s.ok && return s
    t = _cycle_solve(S, u0, TrustRegion(), abstol, 1000)
    return (ok = t.ok, u = t.u, iterations = s.iterations + t.iterations)
end
function _cycle_solve(S, u0, alg, abstol, maxiters)
    sol = solve(NonlinearProblem(S, u0), alg; abstol = abstol, maxiters = maxiters)
    u = convert(Vector{Float64}, sol.u)::Vector{Float64}
    return (ok = (SciMLBase.successful_retcode(sol)::Bool && all(isfinite, u)), u = u, iterations = Int(sol.stats.nsteps)::Int)
end

const BRINE_PUMP = ConstantEfficiencyPump(ηPUMP)
_pump_issue(s::Symbol) = s === :ok ? String[] : s === :below_min_speed ? ["brine pump below its minimum speed"] :
                         ["brine pump above its maximum speed"]

# performance of a closed-cycle solution; `pump`: the brine circulator (`Circulator`; default the
# constant efficiency ηPUMP of the studies; `GenericCirculator()` or a catalog pump: examples/circulator.jl)
function cycle_point(S, u; pump = BRINE_PUMP)
    (; evaporator, compressor, condenser, borehole) = S.components
    r = evaporator.refrigerant
    ph = physical(S, u); n = ph.nodes
    es = evaporator_solution(evaporator, ph.evaporator, port_values(S, u, :evaporator))
    bs = borehole_solution(borehole, port_values(S, u, :borehole))
    W = compressor_power(compressor, port_values(S, u, :compressor))
    # heat output from the refrigerant balance: every zone, also the explicit subcooling zone and
    # the flash gas of a cycle whose charge is an input (`condenser_duty` sums the unknowns only)
    Q1, Q2 = n.m * (n.h_dis - n.h_liq), ph.evaporator.Qe + ph.evaporator.Qsup
    # pumps: brine (borehole + evaporator, `pump` at their total pressure drop) and water (condenser
    # side only: the building circuit is outside the system, as EN 14511), constant efficiency ηPUMP
    Δpb = pressure_drop(es, BRINE_PROPS) + pressure_drop(bs, BRINE_PROPS)
    bp = circulator_power(pump, bs.Vs, Δpb, BRINE_PROPS.ρ((n.T_cold + n.T_warm) / 2))
    Pb = bp.P1
    Pw = pumping_power(condenser, port_values(S, u, :condenser), ηPUMP)
    P = Pb + Pw
    # condenser outlet: subcooling [K] (> 0) and flash-gas quality (charge as an input)
    hb = h_bubble(r, n.pc)
    sub = (hb - n.h_liq) / cp_bubble(r, n.pc)
    x_out = max(zero(sub), (n.h_liq - hb) / (h_dew(r, n.pc) - hb))
    return (Te = T_dew(r, n.p_suc), ΔTsup = n.T_suc - T_dew(r, n.p_suc), ΔTsub = sub, x_out = x_out, T_bubble = T_bubble(r, n.pc), T_dew = T_dew(r, n.pc), Tdis = vapour_T_ph(r, n.pc, n.h_dis),
            Tw_out = n.Tw_out, Ts_out = n.T_cold, m = n.m, Q1 = Q1, Q2 = Q2, W = W, Pbrine = Pb, Pwater = Pw, Ppump = P,
            COP1 = Q1 / (W + P), pump_setting = bp.setting,
            issues = [String[i.message for i in validity_issues(S, u)]; _pump_issue(bp.status)])
end

# open cycle (the study) at the same point, condenser convention `conv`
function open_point(r, Tb, conv; Vf = 1.0, u0 = nothing)
    design = refrigerant_design(r; condenser = conv)
    S = heatpump(r, Vf; Tb = Tb, design = design)
    sol = solve(NonlinearProblem(S, u0 === nothing ? first_guess(S, Tb) : u0), TrustRegion(); abstol = 1e-9)
    SciMLBase.successful_retcode(sol) || return nothing
    u = convert(Vector{Float64}, sol.u)::Vector{Float64}   # barrier: `sol.u` is not inferred (blend: Clapeyron on `Any`)
    v = evaluate(S, u, r, BRINE_PROPS; Tc = design.Tc)
    p = performance(v.es, v.bs, r, BRINE_PROPS; Δp_suction = 0.0, Tc = design.Tc)
    return (u = u, Te = v.es.twophase_region.Tcl, Tc = design.Tc, p...)
end

"""
    compare_cycle(r; Tbs = TBS_CYCLE, Vf = 1.0) -> Vector

For the refrigerant `r` and each borehole wall temperature: the closed cycle (`cycle_solve`, warm start
from the previous `Tb`, warmest first) and the open cycle with each condenser convention
(`:bubble`, `:midpoint`, `:dew`; one for a pure fluid).
"""
function compare_cycle(r; Tbs = TBS_CYCLE, Vf = 1.0, log = devnull)
    S = cycle_system(r; Vf = Vf, Tb = first(Tbs))
    u = cycle_guess(S, first(Tbs))
    convs = OptimalGshpFlow.ispure(r) ? (:midpoint,) : (:bubble, :midpoint, :dew)
    rows = []
    for Tb in Tbs
        St = set_fixed(S; Tb = Tb)
        _log(log, r.name, " Tb ", Tb - 273.15, ": closed cycle")
        x = cycle_solve(St, u)
        x.ok || (@warn "$(r.name): closed cycle failed at Tb = $(Tb - 273.15) °C"; break)
        u = x.u
        _log(log, "  newton ", x.iterations, " its; post-processing")
        c = cycle_point(St, u)
        opens = map(convs) do conv
            _log(log, "  open cycle ", conv)
            conv => open_point(r, Tb, conv; Vf = Vf)
        end
        push!(rows, (name = r.name, Tb = Tb, closed = c, open = opens))
    end
    return rows
end

_log(io, args...) = (println(io, args...); flush(io); nothing)

function report_cycle(rows)
    @printf("%-6s %5s | %7s %7s %7s %7s %7s %6s %6s %6s %6s | %s\n", "", "Tb", "Te", "T_bub", "T_dew", "Tdis", "Tw_out",
            "Q1", "W", "Ppump", "COP1", "open cycle: convention Tc → COP1 (Δ vs closed)")
    for x in rows
        c = x.closed
        @printf("%-6s %5.1f | %7.2f %7.2f %7.2f %7.1f %7.2f %6.0f %6.0f %6.1f %6.3f |", x.name, x.Tb - 273.15, c.Te - 273.15,
                c.T_bubble - 273.15, c.T_dew - 273.15, c.Tdis - 273.15, c.Tw_out - 273.15, c.Q1, c.W, c.Ppump, c.COP1)
        for (conv, o) in x.open
            o === nothing ? print(" $conv: failed") :
                @printf(" %s %.2f → %.3f (%+.1f %%)", conv, o.Tc - 273.15, o.COP1, 100(o.COP1 / c.COP1 - 1))
        end
        println(isempty(c.issues) ? "" : "  issues: " * join(c.issues, "; "))
    end
    # the blend against the pure fluid, closed cycle
    for Tb in unique(x.Tb for x in rows)
        rs = filter(x -> x.Tb == Tb, rows)
        length(rs) == 2 || continue
        @printf("Tb %5.1f °C: %s / %s COP1 %+.1f %%, Q1 %+.1f %%\n", Tb - 273.15, rs[2].name, rs[1].name,
                100(rs[2].closed.COP1 / rs[1].closed.COP1 - 1), 100(rs[2].closed.Q1 / rs[1].closed.Q1 - 1))
    end
end
