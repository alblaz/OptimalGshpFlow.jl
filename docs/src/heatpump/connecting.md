# Connecting components

Each component is a small system of equations. This page shows how two of them become one larger system, how the
whole heat pump is built that way, and how to add a component of your own. You do not need it to use
[`heatpump_cycle`](@ref).

```@setup connect
import OptimalGshpFlow
include(joinpath(pkgdir(OptimalGshpFlow), "docs", "homepage_system.jl"))
```

## Two systems become one

Take an evaporator and a borehole. Alone, each one needs a brine temperature that the other would provide:

| Alone | Given | Unknown | Equations |
|:---|:---|:---|:---|
| evaporator | ``T_\mathrm{warm}`` | ``T_\mathrm{cold}`` and 6 of its own, ``x`` | 7 |
| borehole | ``T_\mathrm{cold}``, ``T_b`` | ``T_\mathrm{warm}`` | 1 |

Written as differences that must be zero, the two systems are ``F_e`` and ``F_b``. Joined, they are stacked, and both
use the **same** two brine temperatures:

```math
F(x, T_\mathrm{cold}, T_\mathrm{warm}) =
\begin{bmatrix}
F_e(x, T_\mathrm{cold}, T_\mathrm{warm}) \\
F_b(T_\mathrm{cold}, T_\mathrm{warm}, T_b)
\end{bmatrix} = 0
```

This is one system of 7 + 1 = 8 equations with 8 unknowns. What was given to one component is now an unknown that the other
helps to determine. No equations are added to connect them.

![A node joins the outlet of the borehole and the inlet of the evaporator](../assets/ports.svg)

In the code, the places where a component can be joined are its **ports**: `Ts_in` and `Ts_out` for the evaporator, `Tin`,
`Tout` and `Tb` for the borehole. A **node** joins ports: it holds one value, which all its ports read. A node is
**fixed**, with a value you give, or **free**, and then it is an unknown.

```@example connect
evap = Evaporator(refrigerant = r290, secondaryfluid = brine,
    plateheatexchanger = PlateHeatExchanger(A = ev.A, L = 0.5, W = 0.15),
    hei = ev.hei, Vs = ev.Vs, Vref = ev.Vref, ΔTsup = 3.5)

evaporator_alone = ComponentSystem((; evap);
    nodes = (T_warm = (:evap => :Ts_in,), T_cold = (:evap => :Ts_out,)),
    fixed = (T_warm = 279.15,))

borehole_alone = ComponentSystem((; borehole);
    nodes = (T_cold = (:borehole => :Tin,), T_warm = (:borehole => :Tout,),
             Tb = (:borehole => :Tb,)),
    fixed = (T_cold = 276.15, Tb = 281.15))

joined = ComponentSystem((; evap, borehole);
    nodes = (T_cold = (:evap => :Ts_out, :borehole => :Tin),
             T_warm = (:borehole => :Tout, :evap => :Ts_in),
             Tb = (:borehole => :Tb,)),
    fixed = (Tb = 281.15,))

length(evaporator_alone), length(borehole_alone), length(joined)
```

The joined system is solved like any other. Only the borehole wall temperature is given:

```@example connect
start = initial_guess(joined;
    evap = (Te = 273.15, Qe = 5700.0, Qsup = 200.0, Ts_m = 278.5),
    nodes = (T_cold = 276.0, T_warm = 279.0))
sol_joined = solve(NonlinearProblem(joined, start), TrustRegion(); abstol = 1e-9)
@assert NonlinearSolve.SciMLBase.successful_retcode(sol_joined) && isempty(validity_issues(joined, sol_joined.u))  # hide

n = physical(joined, sol_joined.u).nodes
println("brine to the borehole    ", round(n.T_cold - 273.15, digits = 2), " °C")
println("brine from the borehole  ", round(n.T_warm - 273.15, digits = 2), " °C")
```

A component does not calculate outputs from inputs. It only says how far its equations are from being satisfied for the
values at its ports. This is why the order of the components does not matter, and why a closed cycle, where everything depends on
everything, needs no special treatment.

## The connections of the heat pump

[`heatpump_cycle`](@ref) is a list of nodes. Without a valve or charge model it is this one:

| Node | Quantity | Joins |
|:---|:---|:---|
| `T_cold` | brine to the borehole | evaporator `Ts_out`, borehole `Tin` |
| `T_warm` | brine from the borehole | borehole `Tout`, evaporator `Ts_in` |
| `p_suc`, `T_suc` | suction gas | evaporator, compressor |
| `m` | refrigerant flow | evaporator, compressor, condenser |
| `pc` | condensing pressure | compressor, condenser |
| `h_dis` | enthalpy of the discharge gas | compressor `h_dis`, condenser `h_in` |
| `h_liq` | enthalpy of the liquid | condenser `h_out`, evaporator `hei` |
| `Tw_out` | water outlet | condenser |
| `Tb`, `Tw_in` | borehole wall, water inlet | borehole; condenser. **Fixed** |

The expansion valve is the node `h_liq`: the enthalpy is the same before and after it.

The four components have 10 unknowns of their own, such as the position of the boundary between two zones, and there
are 9 free nodes. That makes 19, the same as the number of equations (the evaporator now has 10, because its refrigerant side is connected too):

```@example connect
for (name, c) in pairs((; evaporator, compressor, condenser, borehole))
    println(rpad(name, 12), length(unknowns(c)), " unknowns of its own, ", length(residual_scales(c)), " equations")
end
println("system      ", length(system), " unknowns")
```

## What a component provides

A component is a Julia type with a few short functions:

| Function | Returns |
|:---|:---|
| [`ports`](@ref) | the names of its ports |
| [`unknowns`](@ref) | the names of its own unknowns (none by default) |
| [`residuals!`](@ref) | its equations: the differences that must become zero |
| [`residual_scales`](@ref) | a typical size of each equation, so that watts and kelvins count equally |
| [`guess`](@ref) | a first guess of its own unknowns, if it has any |

[`ComponentSystem`](@ref) puts them together. For each set of trial values it hands every component the values of its nodes,
collects the differences, and divides them by their typical size.

## Adding your own component

As a simple example, let the brine come from the borehole through 30 m of buried pipe, in ground at 0 °C. Along the pipe the brine approaches the ground temperature ``T_g``:

```math
T_\mathrm{out} = T_g + (T_\mathrm{in} - T_g) \, e^{-UA / C_s}
```

``UA`` is the heat transfer from the brine to the ground, in W/K, and ``C_s = \rho c_p \dot V``. That is the whole component:

```@example connect
import OptimalGshpFlow: ports, residuals!, residual_scales

struct BuriedPipe{S} <: OptimalGshpFlow.AbstractComponent
    fluid::S
    Vs::Float64                                      # brine flow [m³/s]
    UA::Float64                                      # heat transfer to the ground [W/K]
    Tg::Float64                                      # ground temperature [K]
end

# `Free()`: any value is allowed
ports(::BuriedPipe) = (Tin = OptimalGshpFlow.Free(), Tout = OptimalGshpFlow.Free())
residual_scales(::BuriedPipe) = (1.0,)               # one equation, in kelvin

function residuals!(r, pipe::BuriedPipe, x, p)       # x: own unknowns (none), p: ports
    Cs = pipe.fluid.ρ(p.Tin) * pipe.fluid.cp(p.Tin) * pipe.Vs
    r[1] = p.Tout - (pipe.Tg + (p.Tin - pipe.Tg) * exp(-pipe.UA / Cs))
    return nothing
end
nothing # hide
```

To insert it, the node `T_warm` now ends at the pipe, and a new node `T_house` goes on to the evaporator. Everything else is
the list of `heatpump_cycle`:

```@example connect
pipe = BuriedPipe(brine, ev.Vs, 57.0, 273.15)        # 30 m, 1.9 W/(m K)

with_pipe = ComponentSystem(
    (; evaporator, compressor, condenser, borehole, pipe);
    nodes = (
        T_cold  = (:evaporator => :Ts_out, :borehole => :Tin),
        T_warm  = (:borehole => :Tout, :pipe => :Tin),             # changed
        T_house = (:pipe => :Tout, :evaporator => :Ts_in),         # new
        Tb      = (:borehole => :Tb,),
        p_suc   = (:evaporator => :p_suc, :compressor => :p_suc),
        T_suc   = (:evaporator => :T_suc, :compressor => :T_suc),
        m       = (:evaporator => :m, :compressor => :m, :condenser => :m),
        pc      = (:compressor => :pc, :condenser => :pc),
        h_dis   = (:compressor => :h_dis, :condenser => :h_in),
        h_liq   = (:condenser => :h_out, :evaporator => :hei),
        Tw_in   = (:condenser => :Tw_in,),
        Tw_out  = (:condenser => :Tw_out,)),
    fixed = (Tb = 281.15, Tw_in = 303.15))
nothing # hide
```

The solution without the pipe is a good first guess:

```@example connect
x = physical(system, sol.u)
guess_pipe = initial_guess(with_pipe;
    evaporator = x.evaporator, condenser = x.condenser,
    nodes = merge(x.nodes, (T_house = x.nodes.T_warm,)))
sol_pipe = solve(NonlinearProblem(with_pipe, guess_pipe), TrustRegion(); abstol = 1e-9)
@assert NonlinearSolve.SciMLBase.successful_retcode(sol_pipe) && isempty(validity_issues(with_pipe, sol_pipe.u))  # hide

function cop(system, u)
    c = physical(system, u).condenser
    power = compressor_power(system.components.compressor, port_values(system, u, :compressor))
    return (c.Qd + c.Qc) / power
end
y = physical(with_pipe, sol_pipe.u).nodes
println("brine from the borehole  ", round(y.T_warm - 273.15, digits = 2), " °C")
println("brine at the house       ", round(y.T_house - 273.15, digits = 2), " °C")
println("COP without the pipe     ", round(cop(system, sol.u), digits = 3))
println("COP with the pipe        ", round(cop(with_pipe, sol_pipe.u), digits = 3))
```

No existing component had to change. The compressor, for example, runs slightly differently, but only because the values at its nodes
have changed.

## When something is not connected

The system is checked when it is built. A port that is in no node, or in two, gives an error that names it, and so does a
number of equations that does not match the unknowns:

```@example connect
try
    ComponentSystem((; borehole);
        nodes = (T_cold = (:borehole => :Tin,), T_warm = (:borehole => :Tout,)))
catch e
    println(e.msg)
end
```

## Why a layer of its own

[NonlinearSolve.jl](https://docs.sciml.ai/NonlinearSolve/stable/) solves one system, given as one function of one vector of
unknowns. How that function is put together from components is left to the user. [`ComponentSystem`](@ref) does that step: it
decides which entry of the vector belongs to which component or node, and stacks the equations.

The general tool for building models from components in Julia is
[ModelingToolkit.jl](https://docs.sciml.ai/ModelingToolkit/stable/), where the equations are written symbolically. Here they stay
ordinary Julia functions, which call the property libraries and correlations directly. The layer is small, and does only
what this model needs.
