module OptimalGshpFlowOrdinaryDiffEqExt

using OptimalGshpFlow: EvaporatorValveLoop, EvaporatorMode, TwoZone, SwitchedLoop, dynamics!, switch_condition, switch_mode!, CondenserLoop,
                        initial_mode, HeatPumpLoop, switch_conditions, CycleMode, PIValve, PeriodicHold, side_charges, rest_state,
                        shell_after_stop, loop_state, mode_at, NORMAL, _shell_T, oil_after_stop, _oil_M, _oil_T
import OptimalGshpFlow: simulate, simulate_onoff
using OrdinaryDiffEqRosenbrock: OrdinaryDiffEqRosenbrock, ODEProblem, solve, Rodas5P, AutoFiniteDiff, ContinuousCallback, VectorContinuousCallback, terminate!

# `u_modified!` is deprecated in recent SciMLBase (`derivative_discontinuity!`), absent in old ones
const _modified! = isdefined(OrdinaryDiffEqRosenbrock, :derivative_discontinuity!) ?
                   OrdinaryDiffEqRosenbrock.derivative_discontinuity! : OrdinaryDiffEqRosenbrock.u_modified!

# Rodas5P (stiff, L-stable, its own error estimate) with a finite-difference Jacobian: the states are
# few (6–7) and ForwardDiff through the mass matrix (itself a ForwardDiff Jacobian into Clapeyron)
# would nest dual numbers, at a large compile cost. The configuration switches at the upward zero
# crossings of `switch_condition` (the state mapped by `switch_mode!`)
function simulate(s::Union{EvaporatorValveLoop, CondenserLoop}, x0, tspan; mode = initial_mode(s), δ = 1e-3,
                  alg = Rodas5P(autodiff = AutoFiniteDiff()), kwargs...)
    w = SwitchedLoop(s, mode; δ = δ)
    prob = ODEProblem(dynamics!, collect(float.(x0)), float.(tspan), w)
    cb = ContinuousCallback(_switch_g, _switch!, nothing)
    return solve(prob, alg; callback = cb, kwargs...)
end
_switch_g(u, t, integ) = switch_condition(integ.p.loop, u, integ.p.mode[], integ.p.δ)
function _switch!(integ)
    w = integ.p
    w.mode[] = switch_mode!(integ.u, w.loop, w.mode[], w.δ)
    push!(w.switches, (integ.t, w.mode[]))
    _modified!(integ, true)
    return nothing
end

# the closed circuit: each component switches at its own zero crossing (a vector callback)
function simulate(s::HeatPumpLoop, x0, tspan; mode = initial_mode(s), δ = 1e-3, alg = Rodas5P(autodiff = AutoFiniteDiff()), kwargs...)
    w = SwitchedLoop(s, mode; δ = δ)
    prob = ODEProblem(dynamics!, collect(float.(x0)), float.(tspan), w)
    cb = VectorContinuousCallback(_cycle_g!, _cycle_switch!, 2)
    return solve(prob, alg; callback = cb, kwargs...)
end
function _cycle_g!(out, u, t, integ)
    w = integ.p
    g = switch_conditions(w.loop, u, w.mode[], w.δ, t)
    out[1], out[2] = g[1], g[2]
    return nothing
end
# `which`: the index of the event, or (recent versions) a vector of flags of the simultaneous events
function _cycle_switch!(integ, which)
    w = integ.p
    for k in _events(which)
        m = switch_mode!(integ.u, w.loop, w.mode[], w.δ, k, integ.t)
        if m === nothing
            @warn "simulate: at t = $(integ.t) s the condenser left the modelled configurations (its condensation zone vanished, or a wet discharge after a deep floodback); stopping"
            terminate!(integ)
            return nothing
        end
        w.mode[] = m
    end
    push!(w.switches, (integ.t, w.mode[]))
    _modified!(integ, true)
    return nothing
end
# on/off cycling: each start from the rest state with the charges at the stop and the shell cooled
function simulate_onoff(s::HeatPumpLoop, x0, t_on, t_off, n::Integer; mode::CycleMode = NORMAL, y_start = 0.5, dt = 0.25, δ = 1e-2,
                        alg = Rodas5P(autodiff = AutoFiniteDiff()), kwargs...)
    y0, t_hold = _start_opening(s.valve, y_start)
    x, md = collect(float.(x0)), mode
    period = t_on + t_off
    cycles = NamedTuple{(:t_start, :Q, :W, :T_shell, :M_e, :M_c, :M_d, :retcode)}[]
    sol = nothing
    for k in 1:n
        t_stop = (k - 1) * period
        M_e, M_c = side_charges(s, x, t_stop, md)
        ta = t_stop + t_off
        Tk = shell_after_stop(s, _shell_T(s, x), t_off)
        M_d, To = nothing, Tk
        if s.oil !== nothing                       # shell and oil cool together; the oil absorbs from (or gives to) the low side
            M_d0 = _oil_M(s, x)
            xr0, _ = rest_state(s, M_e, M_c, ta; y_start = y0, T_shell = Tk, M_d = M_d0)
            M_d, Tk, To = oil_after_stop(s, M_d0, _shell_T(s, x), _oil_T(s, x), xr0[1], t_off)
            M_e -= M_d - M_d0
        end
        xr, mr = rest_state(s, M_e, M_c, ta; y_start = y0, T_shell = Tk, T_oil = To, M_d = M_d)
        sol = simulate(s, xr, (ta, ta + t_on); mode = mr, δ = δ, alg = alg, saveat = range(ta, ta + t_on; step = dt),
                       tstops = t_hold > 0 ? [ta + t_hold] : Float64[], kwargs...)
        w = sol.prob.p
        ok = OrdinaryDiffEqRosenbrock.SciMLBase.successful_retcode(sol.retcode)
        Q = W = 0.0
        if ok
            ls = [loop_state(w, u, t) for (t, u) in zip(sol.t, sol.u)]
            for i in 2:length(ls)
                h = sol.t[i] - sol.t[i - 1]
                Q += h * (ls[i].Q_h + ls[i - 1].Q_h) / 2
                W += h * (ls[i].W + ls[i - 1].W) / 2
            end
        end
        push!(cycles, (t_start = ta, Q = Q, W = W, T_shell = Tk, M_e = M_e, M_c = M_c, M_d = M_d === nothing ? 0.0 : M_d, retcode = sol.retcode))
        ok || break
        x, md = sol.u[end], mode_at(w, sol.t[end])
    end
    return [c for c in cycles], sol
end
_start_opening(v::PIValve{M, T, P, <:PeriodicHold}, y_start) where {M, T, P} = (v.hold.y, v.hold.t_hold)
_start_opening(v, y_start) = (y_start, 0.0)

_events(k::Integer) = (Int(k),)
_events(flags::AbstractVector) = [k for k in eachindex(flags) if !iszero(flags[k])]

end
