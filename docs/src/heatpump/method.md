# The method

The model answers one question: **where does this heat pump run, and how well, when it is connected to this
borehole?** You give the machine, the borehole, the brine and water flows, and two temperatures. The model
finds the state at which everything is in balance: temperatures, pressures, heat flows and power.

It is built from physical balances and published correlations. It has no performance map of a heat pump, so
it can answer questions a map cannot, such as the effect of the brine flow or of another refrigerant.

## The system

![The four components of the heat pump and the borehole, with the quantities they share](../assets/system.svg)

Each component has its own equations. Components are joined by the quantities they share: the condenser
and the compressor, for example, see the same condensing pressure `pc` and the same refrigerant flow `m`. No component
knows the others, so one can be replaced without changing the rest: see
[Connecting components](connecting.md).

| Given | Calculated |
|:---|:---|
| plates, compressor, borehole, refrigerant | evaporating and condensing pressure |
| brine and water flows | refrigerant flow, heat flows, compressor power |
| water inlet temperature `Tw_in` | water outlet temperature |
| borehole wall temperature `Tb` | brine temperatures |

The superheat at the evaporator outlet and the subcooling at the condenser outlet can be given, or
calculated from an [expansion valve](@ref ExpansionValve) and a [refrigerant charge](@ref ChargeBalance).

## The equations

**Heat exchangers.** The evaporator and the condenser are divided into zones, by the state of the refrigerant:
two-phase and superheated, or desuperheating, condensing and subcooled. The boundary between the zones is
not fixed; its position is calculated. In each zone, the refrigerant must take up the heat that the brine gives
(here for the evaporator):

```math
Q = \dot m \, (h_\mathrm{out} - h_\mathrm{in}) = C_s \, (T_{s,\mathrm{in}} - T_{s,\mathrm{out}})
```

``C_s = \rho c_p \dot V`` is the heat capacity flow of the brine. The same heat has to pass through the plates. How much can
pass depends on the area of the zone, the flows and the temperature difference.

**Compressor.** It sets the refrigerant flow and the enthalpy of the discharge gas. In the simplest model,
with the displacement ``\dot V_\mathrm{ref}`` and the isentropic efficiency ``\eta_\mathrm{is}``:

```math
\dot m = \rho_\mathrm{suc} \dot V_\mathrm{ref}, \qquad
h_\mathrm{dis} = h_\mathrm{suc} + \frac{h_\mathrm{is} - h_\mathrm{suc}}{\eta_\mathrm{is}}, \qquad
W = \frac{\dot m \, (h_\mathrm{dis} - h_\mathrm{suc})}{1 - \xi}
```

``\xi`` is the share of the electric power ``W`` lost as heat to the surroundings.

**Expansion valve.** The enthalpy does not change.

**Borehole.** The brine approaches the wall temperature on its way down and up, with the thermal resistances of
the pipes and the filling:

```math
T_{s,\mathrm{out}} = k \, T_{s,\mathrm{in}} + (1 - k) \, T_b
```

``k`` depends on the flow, because the flow sets the time in the borehole and the heat transfer in the pipes.

These equations depend on each other. The evaporating temperature, for example, sets the refrigerant flow, which
sets the heat flow, which sets the brine temperature, which sets the evaporating temperature. They are therefore
solved together, numerically.

## An example

```@setup method
import OptimalGshpFlow
include(joinpath(pkgdir(OptimalGshpFlow), "docs", "homepage_system.jl"))
```

The heat pump of the [home page](../index.md) has 19 unknowns and 19 equations. `system`, `u0` (the first
guess of the unknowns) and `sol` are those of that page:

```@example method
length(u0)
```

Once it is solved, the energy must balance. The heat to the water is the heat from the borehole plus the
part of the compressor power that reaches the refrigerant:

```@example method
x = physical(system, sol.u)
W = compressor_power(compressor, port_values(system, sol.u, :compressor))
ξ = 0.07                                            # heat loss of the compressor (default)

from_borehole = x.evaporator.Qe + x.evaporator.Qsup
to_water = x.condenser.Qd + x.condenser.Qc
@assert isapprox(from_borehole + (1 - ξ) * W, to_water; rtol = 1e-6)  # hide

println("from the borehole             ", round(from_borehole, digits = 1), " W")
println("from the compressor           ", round((1 - ξ) * W, digits = 1), " W")
println("sum                           ", round(from_borehole + (1 - ξ) * W, digits = 1), " W")
println("to the water                  ", round(to_water, digits = 1), " W")
```

## What is assumed

- **Steady state.** Start, stop and control over time are treated by separate
  [dynamic models](../api/dynamics.md).
- **Plate heat exchangers in counter-flow**, with one heat transfer coefficient per zone and no heat loss to the room.
- **Refrigerant pressure drop** in the evaporator only; none in the condenser and, by default, none in the
  suction line.
- **One wall temperature** along the whole borehole. How it changes over days and seasons comes from a
  [ground model](../api/borehole.md).
- **No oil** in the refrigerant.

Most of these have been tested. The [effect sizes](https://github.com/alblaz/OptimalGshpFlow.jl/blob/main/docs/dev/effects.md)
list how much each effect changes the result, and when it matters.

## How far to trust it

- **Each solution is checked.** `validity_issues` reports, for example, freezing brine, a zone that has almost
  vanished, or temperatures that nearly meet in a heat exchanger.
- **Properties:** the thermodynamic properties agree with CoolProp, which uses the same equations of state, to
  about 1 part in 10⁹. See [where they come from](properties.md).
- **Borehole:** the thermal resistances between the pipes and the wall are the same as those of the line-source
  method in pygfunction.
- **Heat pump:** COPs are compared with those of certified heat pumps. At 0 °C brine and 30 °C water inlet, the
  on/off machine used in the studies reaches 46 % of the ideal (Carnot) COP between the mean water and brine
  temperatures. The median of 64 certified on/off
  units up to 20 kW is 51 %.[^1]

The complete model has **not** been compared with measurements on one heat pump. Comparisons between cases,
such as two flows or two refrigerants, are therefore more reliable than a single COP.

[^1]: Heat Pump Keymark data from the hplib database (Tjaden et al., CC BY 4.0), brine 0/−3 °C, water 30/35 °C.
    Details in the [roadmap](https://github.com/alblaz/OptimalGshpFlow.jl/blob/main/docs/dev/ROADMAP.md).
