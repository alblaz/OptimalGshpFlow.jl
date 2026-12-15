module OptimalGshpFlowOrdinaryDiffEqExt

using OptimalGshpFlow: EvaporatorValveLoop, EvaporatorMode, TwoZone, SwitchedLoop, dynamics!, switch_condition, switch_mode!, CondenserLoop,
                        initial_mode, HeatPumpLoop
import OptimalGshpFlow: simulate
using OrdinaryDiffEqRosenbrock: OrdinaryDiffEqRosenbrock, ODEProblem, solve, Rodas5P, AutoFiniteDiff, ContinuousCallback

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

# the closed circuit (one configuration: no zone switching yet)
simulate(s::HeatPumpLoop, x0, tspan; alg = Rodas5P(autodiff = AutoFiniteDiff()), kwargs...) =
    solve(ODEProblem((dx, x, p, t) -> dynamics!(dx, x, p, t), collect(float.(x0)), float.(tspan), s), alg; kwargs...)

end
