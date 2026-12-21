#= Dynamic evaporator with its expansion valve (D1, user 2026-12-12): transients and hunting.

The plate evaporator of the default machine as a moving-boundary model (`DynamicEvaporator`) between
its expansion valve and the scroll compressor, at the condensing pressure and liquid state of the
steady closed cycle (no refrigerant pressure drop on either side, so that the steady states agree),
brine inlet from the borehole of that cycle. Inputs: brine inlet temperature and compressor speed.
- valves: thermostatic with its bulb (`BulbTXV`, generic valve of `examples/valve.jl`, bulb time
  constant τ) and electronic with a PI superheat controller (`PIValve`, sensor lag τs);
- `steady_state(loop, x0)`: the loop at rest (NonlinearSolve on `steady_residual!`);
- `step_response(...)`: a step of an input from the steady state (OrdinaryDiffEqRosenbrock), the
  evaporator switching between `TwoZone` and `Flooded` (floodback);
- hunting: `SensorDelay` (dead time of the superheat response), `scaled_txv` (oversized valve),
  `hunting_summary` (period, floodback duration, amplitudes of a limit cycle), `linear_eigs`.

Usage:
    include("examples/dynamic_evaporator.jl")
    r = ClapeyronRefrigerant("R290")
    ref = reference_point(r; Tb = 273.15, Vf = 0.6)
    loop = evaporator_loop(r, ref; valve = txv(r))
    x0 = steady_state(loop, initial_state(loop, ref))
=#
include(joinpath(@__DIR__, "cycle.jl"))
using OrdinaryDiffEqRosenbrock, LinearAlgebra

# the steady closed cycle without refrigerant pressure drop (scroll, brine flow Vf × design): the
# boundary conditions of the loop (pc, h_liq, brine inlet) and the evaporator state for a guess
function reference_point(r; Tb = 273.15, Vf = 0.6, Tw_in = TW_IN, design = refrigerant_design(r), sc = scroll_model(r))
    ev = Evaporator(refrigerant = r, secondaryfluid = BRINE_PROPS, plateheatexchanger = PHX, hei = nothing,
                    hei_nominal = design.hei, Vs = Vf * DESIGN.Vs, Vref = design.Vref, ΔTsup = ΔTSUP,
                    secondary_htc = BRINE_HTC, refrigerant_pressure_drop = nothing)
    comp = Compressor(refrigerant = r, model = sc)
    cond = Condenser(refrigerant = r, secondaryfluid = WATER, plateheatexchanger = CPHX, Vs = CONDENSER_DESIGN.Vs,
                     Qscale = CONDENSER_DESIGN.Q1, condensation = LongoJH(), secondary_htc = WATER_HTC)
    bhx = BoreholeHX(borehole = BOREHOLE, secondaryfluid = BRINE_PROPS, Vs = Vf * DESIGN.Vs, λground = λGROUND)
    S = heatpump_cycle(evaporator = ev, compressor = comp, condenser = cond, borehole = bhx, Tb = Tb, Tw_in = Tw_in)
    s = cycle_solve(S, cycle_guess(S, Tb))
    s.ok || error("reference_point: no steady cycle")
    ph = physical(S, s.u)
    n, xe = ph.nodes, ph.evaporator
    return (S = S, u = s.u, pc = n.pc, h_liq = n.h_liq, Ts_in = n.T_warm, Ts_out = n.T_cold, m = n.m, p = n.p_suc,
            T_suc = n.T_suc, Te = xe[1], xs = xe.xs, Vs = Vf * DESIGN.Vs, sc = sc, Qe = xe.Qe, Qsup = xe.Qsup)
end

# generic valves sized for the design duty (examples/valve.jl)
txv(r; τ = 40.0) = BulbTXV(ThermostaticValve(r, DESIGN.Qnom, DESIGN.Te, TCOND); τ = τ)
# the generic thermostatic valve resized by `scale` (same characteristic): an oversized valve
function scaled_txv(r; scale = 1.0, τ = 40.0, SS = 3.0, friction = nothing)
    v = ThermostaticValve(r, DESIGN.Qnom, DESIGN.Te, TCOND; SS = SS)
    return BulbTXV(ThermostaticValve(k = v.k, p0 = v.p0, b = v.b, SS = v.SS, OS = v.OS, scale = scale); τ = τ, friction = friction)
end
eev(r; SH_set = 3.5, kw...) = PIValve(ElectronicValve(r, DESIGN.Qnom, DESIGN.Te, TCOND); SH_set = SH_set, kw...)

# the loop at the reference point; inputs default to the reference's (constant)
function evaporator_loop(r, ref; valve, Ts_in = t -> ref.Ts_in, speed = t -> 1.0, void = BhagwatGhajar(),
                         delay = SensorDelay(0.0; n = 0), cells = 1, outlet = NoMist(), x_dryout = 1.0, cooper = 1.5,
                         G_void = OptimalGshpFlow.channel_mass_flux(PHX, ref.m), void_flow_weight = 0.0)
    de = DynamicEvaporator(refrigerant = r, secondaryfluid = BRINE_PROPS, plateheatexchanger = PHX, Vs = ref.Vs,
                           G_void = G_void, void_flow_weight = void_flow_weight, secondary_htc = BRINE_HTC, void = void,
                           cells = cells, x_dryout = x_dryout, cooper = cooper)
    return EvaporatorValveLoop(evaporator = de, compressor = ref.sc, valve = valve, pc = ref.pc, h_in = ref.h_liq,
                               Ts_in = Ts_in, speed = speed, delay = delay, outlet = outlet)
end

# a guess of the state from the reference point (walls between brine and refrigerant)
initial_state(loop, ref) = _initial_state(loop.valve, loop, ref)
function _x_ref(loop, ref)
    r, N = loop.evaporator.refrigerant, ncells(loop.evaporator)
    hv, ho = h_dew(r, ref.p), h_pT(r, ref.p, ref.T_suc; phase = :vapor)
    return [ref.p, ref.xs, (hv .+ (ho - hv) .* (1:N) ./ N)..., ref.Te + 2.0, fill(ref.Ts_in - 1.0, N)...,
            fill(ref.T_suc, OptimalGshpFlow.n_delay_states(loop.delay))...]
end
_initial_state(v::BulbTXV, loop, ref) =
    OptimalGshpFlow.n_valve_states(v) == 1 ? [_x_ref(loop, ref); ref.T_suc] : [_x_ref(loop, ref); ref.T_suc; ref.T_suc - ref.Te; 0.0]
_initial_state(v::PIValve, loop, ref) = v.τp === nothing ? [_x_ref(loop, ref); ref.T_suc; 0.0] : [_x_ref(loop, ref); ref.T_suc; 0.0; ref.Te]

# the loop at rest at time t (NonlinearSolve, Newton with backtracking then TrustRegion)
function steady_state(loop, x0; t = 0.0)
    f!(r, x, p) = steady_residual!(r, x, loop, t)
    for alg in (NEWTON_BT, TrustRegion())
        sol = solve(NonlinearProblem(f!, x0), alg; abstol = 1e-11, maxiters = 200)
        SciMLBase.successful_retcode(sol) && return convert(Vector{Float64}, sol.u)::Vector{Float64}
    end
    error("steady_state: not converged")
end

"""
    step_response(loop, x0; T = 3600.0, t_step = 60.0, saveat = 5.0, kw...) -> NamedTuple

Integrate `loop` from `x0` over `T` seconds (inputs of the loop, typically a step at `t_step`),
the states and the loop quantities every `saveat` seconds.
"""
function step_response(loop, x0; T = 3600.0, t_step = 60.0, saveat = 5.0, reltol = 1e-6, kw...)
    sol = simulate(loop, x0, (0.0, T); tstops = [t_step], saveat = saveat, reltol = reltol, abstol = 1e-8, kw...)
    rows = [(t = t, x = x, loop_state(sol.prob.p, x, t)...) for (t, x) in zip(sol.t, sol.u)]
    return (retcode = sol.retcode, t = sol.t, rows = rows, stats = sol.stats, switches = sol.prob.p.switches)
end

# a steady state with the delay chain inserted (one-cell loop without delay → with n lags)
with_delay_states(x, n) = [x[1:5]; fill(x[6], n); x[6:end]]

# limit cycle of a simulation after `from` [s]: mean period between floodbacks, mean floodback
# duration, ranges of the superheat, outlet quality, evaporating temperature and heat
function hunting_summary(sol; from = sol.t[end] / 2)
    w = sol.prob.p
    ls = [loop_state(w, sol.u[i], sol.t[i]) for i in eachindex(sol.t) if sol.t[i] >= from]
    fl = [a for (a, b) in w.switches if b === Flooded && a >= from]
    period = length(fl) > 1 ? (fl[end] - fl[1]) / (length(fl) - 1) : NaN
    dur = [b[1] - a[1] for (a, b) in zip(w.switches[1:end-1], w.switches[2:end]) if a[2] === Flooded && a[1] >= from]
    return (switches = length(w.switches), period = period, flood = isempty(dur) ? 0.0 : sum(dur) / length(dur),
            SH = extrema(l.SH for l in ls), x_out = minimum(l.x_out for l in ls), Te = extrema(l.Te for l in ls),
            Q = extrema(l.Qr1 + l.Qr2 for l in ls))
end

# a step input: `a` before `t0`, `b` after
step_input(t0, a, b) = t -> t < t0 ? a : b

# eigenvalues of the loop linearised at the state x (central differences of `dynamics!`)
function linear_eigs(loop, x; t = 0.0, h = 1e-7)
    n = length(x)
    J = zeros(n, n)
    dp, dm = zeros(n), zeros(n)
    for j in 1:n
        δ = h * max(abs(x[j]), 1.0)
        xp = copy(x); xp[j] += δ; xm = copy(x); xm[j] -= δ
        dynamics!(dp, xp, loop, t); dynamics!(dm, xm, loop, t)
        J[:, j] = (dp - dm) / (2δ)
    end
    return eigvals(J)
end
