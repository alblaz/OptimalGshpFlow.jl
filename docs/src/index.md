# OptimalGshpFlow.jl

Simulation of a ground-source heat pump from first principles: evaporator, compressor, condenser,
expansion valve and borehole, solved together as one system of nonlinear equations. It was written to
find the brine flow that gives the best performance, and it can also be used to study refrigerants,
component sizes, refrigerant charge, part load and on/off cycling.

- **Steady state:** the evaporator and condenser are split into zones (superheat, two-phase,
  desuperheating, subcooling) whose sizes follow from the solution. Condensing and evaporating pressures
  are results, not inputs.
- **Refrigerants:** pure fluids and mixtures with temperature glide, with properties from
  [Clapeyron.jl](https://github.com/ClapeyronThermo/Clapeyron.jl) and [CoolProp](http://www.coolprop.org).
- **Dynamics:** a moving-boundary model of the closed cycle for start-up, cycling and hunting.

!!! note "Under construction"
    This site is being written. So far it has this page, a tutorial, the pages on the heat pump and the API
    reference; pages on the borehole and the dynamics follow.

## Installation

The package is not registered. In Julia (1.10 or later):

```julia
using Pkg
Pkg.add(url = "https://github.com/alblaz/OptimalGshpFlow.jl")
Pkg.add("NonlinearSolve")
```

## A first heat pump

A propane (R290) heat pump of about 8 kW with a 200 m borehole. All quantities are in SI units.

```@example first
using OptimalGshpFlow, NonlinearSolve

r290  = ClapeyronRefrigerant("R290")
antifreeze = "INCOMP::MEA-28%"                       # ethanol-water, CoolProp name
brine = SecondaryFluid(range(258.15, 303.15, length = 40), antifreeze)
water = SecondaryFluid(range(278.15, 343.15, length = 40), "Water")

# size the heat exchangers: evaporating at 0 °C, condensing at 37 °C, water 30 → 35 °C
ev = EvaporatorDesign(Q = 6000.0, Te = 273.15, Tc = 310.15,
                      refrigerant = "R290", secondaryfluid = brine)
cd = CondenserDesign(Q = 7500.0, Tc = 310.15, Tw_in = 303.15, Tw_out = 308.15,
                     secondaryfluid = water, U = 1100.0)   # U: heat transfer [W/(m² K)]

evaporator = Evaporator(
    refrigerant = r290, secondaryfluid = brine,
    plateheatexchanger = PlateHeatExchanger(A = ev.A, L = 0.5, W = 0.15),
    hei = nothing, hei_nominal = ev.hei,             # inlet enthalpy: from the condenser
    Vs = ev.Vs, Vref = ev.Vref, ΔTsup = 3.5)

compressor = Compressor(refrigerant = r290, ηis = 0.7)

condenser = Condenser(
    refrigerant = r290, secondaryfluid = water,
    plateheatexchanger = PlateHeatExchanger(A = cd.A, L = 0.5, W = 0.15),
    Vs = cd.Vs, Qscale = 7500.0)

pipes = ((0.04, 0.0), (-0.04, 0.0))                  # positions in the borehole [m]
borehole = BoreholeHX(
    borehole = SingleUPipeBorehole(H = 200.0, D = 4.0, λg = 3.0, pipe_position = pipes),
    secondaryfluid = brine, Vs = ev.Vs, λground = 3.0)

# borehole wall at 8 °C, water entering the condenser at 30 °C
system = heatpump_cycle(; evaporator, compressor, condenser, borehole,
                        Tb = 281.15, Tw_in = 303.15)
nothing # hide
```

Give a first guess of the temperatures, solve, and read the result:

```@example first
u0 = heatpump_guess(system; Te = 273.15, Tc = 310.15,
                    T_cold = 275.0, T_warm = 278.0, Tw_out = 308.15)
sol = solve(NonlinearProblem(system, u0), TrustRegion(); abstol = 1e-9)
@assert NonlinearSolve.SciMLBase.successful_retcode(sol)  # hide

x = physical(system, sol.u)                          # the unknowns in physical units
W = compressor_power(compressor, port_values(system, sol.u, :compressor))
Q = x.condenser.Qd + x.condenser.Qc                  # desuperheating + condensation
celsius(T) = round(T - 273.15, digits = 1)

println("heat output       ", round(Q / 1000, digits = 2), " kW")
println("compressor power  ", round(W / 1000, digits = 2), " kW")
println("COP               ", round(Q / W, digits = 2))
println("evaporating       ", celsius(T_dew(r290, x.nodes.p_suc)), " °C")
println("condensing        ", celsius(T_dew(r290, x.nodes.pc)), " °C")
println("water out         ", celsius(x.nodes.Tw_out), " °C")
```

The COP here counts the compressor only. An empty list from `validity_issues` means that the solution
is within the model's range (for example, the brine does not freeze):

```@example first
@assert isempty(validity_issues(system, sol.u))  # hide
validity_issues(system, sol.u)
```

## Where to find what

- The [tutorial](tutorials/optimal_flow.md) finds the brine flow with the best COP.
- The pages on [the heat pump](heatpump/method.md) explain the model, component by component.
- The [API reference](api/components.md) lists the components and functions.
- The [`examples`](https://github.com/alblaz/OptimalGshpFlow.jl/tree/main/examples) folder has the
  studies: optimal brine flow, sizing, part load over a season, refrigerant charge, hunting.
- The [effect sizes](https://github.com/alblaz/OptimalGshpFlow.jl/blob/main/docs/dev/effects.md) show
  what matters and what can be left out; the
  [roadmap](https://github.com/alblaz/OptimalGshpFlow.jl/blob/main/docs/dev/ROADMAP.md) has the
  development history and all results.
- Data sources and their licences are in the
  [README](https://github.com/alblaz/OptimalGshpFlow.jl#data-sources).
