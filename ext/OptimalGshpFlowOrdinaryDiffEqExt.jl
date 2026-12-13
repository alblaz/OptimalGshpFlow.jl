module OptimalGshpFlowOrdinaryDiffEqExt

using OptimalGshpFlow: EvaporatorValveLoop, dynamics!
import OptimalGshpFlow: simulate
using OrdinaryDiffEqRosenbrock: ODEProblem, solve, Rodas5P, AutoFiniteDiff

# Rodas5P (stiff, L-stable, its own error estimate) with a finite-difference Jacobian: the states are
# few (6–7) and ForwardDiff through the mass matrix (itself a ForwardDiff Jacobian into Clapeyron)
# would nest dual numbers, at a large compile cost
function simulate(s::EvaporatorValveLoop, x0, tspan; alg = Rodas5P(autodiff = AutoFiniteDiff()), kwargs...)
    prob = ODEProblem(dynamics!, collect(float.(x0)), float.(tspan), s)
    return solve(prob, alg; kwargs...)
end

end
