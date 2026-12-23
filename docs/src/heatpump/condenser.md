# The condenser

In the condenser the refrigerant gives its heat to the heating water. It is a plate heat exchanger like the
[evaporator](evaporator.md), and the two fluids again flow in opposite directions.

```@setup condenser
import OptimalGshpFlow
include(joinpath(pkgdir(OptimalGshpFlow), "docs", "homepage_system.jl"))
```

## Two or three zones

The refrigerant arrives as hot gas and leaves as liquid. The model divides the plates into zones:

- **Desuperheating zone:** the hot gas cools down to the condensing temperature.
- **Condensing zone:** the gas becomes liquid, at an almost constant temperature. Most of the heat is given here.
- **Subcooling zone (optional):** the liquid cools below the condensing temperature. The amount is given with `ΔTsub`, or follows
  from the amount of refrigerant with a [`ChargeBalance`](@ref).

Without a subcooling zone, the refrigerant leaves as liquid at the condensing temperature. This is the case on the home page.

## The balances

In each zone, the heat given by the refrigerant is the heat taken up by the water.

**Desuperheating zone:**

```math
Q_d = \dot m \, (h_\mathrm{dis} - h_\mathrm{dew}) = C_w \, (T_{w,\mathrm{out}} - T_{w,m})
```

**Condensing zone:**

```math
Q_c = \dot m \, (h_\mathrm{dew} - h_\mathrm{bubble}) = C_w \, (T_{w,m} - T_{w,\mathrm{in}})
```

``C_w = \rho c_p \dot V`` is the heat capacity flow of the water, and ``T_{w,m}`` its temperature at the boundary between the zones.
The enthalpies ``h_\mathrm{dew}`` (all gas) and ``h_\mathrm{bubble}`` (all liquid) depend on the condensing pressure.

A fifth equation says that the refrigerant leaves as liquid, ``h_\mathrm{out} = h_\mathrm{bubble}``. The last 2 of the 7 equations
describe how much heat can pass through the plates in each zone. Together they determine the condensing pressure, the boundary between the
zones and the water temperatures.

A subcooling zone adds 3 equations and 3 unknowns: its heat ``Q_s``, its area, and the water temperature where it ends.

## The condenser of the home page

```@example condenser
x = physical(system, sol.u)
c, n = x.condenser, x.nodes
celsius(T) = round(T - 273.15, digits = 1)
T_dis = vapour_T_ph(r290, n.pc, n.h_dis)

println("desuperheating  ", round(100 * c.xd, digits = 1), " % of the area, ",
        round(Int, c.Qd), " W")
println("condensing      ", round(100 * (1 - c.xd), digits = 1), " % of the area, ",
        round(Int, c.Qc), " W")
println("refrigerant     ", celsius(T_dis), " °C in, condenses at ",
        celsius(T_dew(r290, n.pc)), " °C")
println("water           ", celsius(303.15), " °C in, ", celsius(n.Tw_out), " °C out")
```

The refrigerant condenses 2 K above the temperature of the leaving water, as the condenser was designed for. A smaller condenser needs a larger
difference: with half the area the refrigerant condenses 3 K higher, and the compressor has more work.

## What subcooling does

Subcooling has two opposite effects:

- **More heat:** each kilogram of refrigerant gives more heat to the water, for the same work per kilogram at the same pressures.
- **More work:** the liquid takes plate area from the condensing zone. The condensing temperature has to rise to give the heat
  through a smaller area.

To see which one wins, the heat pump is solved with different values:

```@example condenser
function solve_subcooling(ΔTsub)
    cond = Condenser(refrigerant = r290, secondaryfluid = water,
        plateheatexchanger = PlateHeatExchanger(A = cd.A, L = 0.5, W = 0.15),
        Vs = cd.Vs, Qscale = 7500.0, ΔTsub = ΔTsub)
    s = heatpump_cycle(; evaporator, compressor, condenser = cond, borehole,
                       Tb = 281.15, Tw_in = 303.15)
    guess = heatpump_guess(s; Te = 273.15, Tc = 310.15, T_cold = 275.0,
                           T_warm = 278.0, Tw_out = 308.15)
    return s, solve(NonlinearProblem(s, guess), TrustRegion(); abstol = 1e-9).u
end

for ΔTsub in (0.0, 2.0, 4.0, 6.0, 8.0, 10.0)
    s, u = solve_subcooling(ΔTsub)
    @assert isempty(validity_issues(s, u))  # hide
    y = physical(s, u)
    q = y.condenser
    heat = q.Qd + q.Qc + get(q, :Qs, 0.0)
    cop = heat / compressor_power(compressor, port_values(s, u, :compressor))
    println("subcooling ", ΔTsub, " K:  condensing ", celsius(T_dew(r290, y.nodes.pc)),
            " °C  heat ", round(heat / 1000, digits = 2), " kW  COP ",
            round(cop, digits = 2))
end
```

```@setup condenser
using CairoMakie
fig = Figure(size = (760, 380))
axes = map(enumerate((0.0, 6.0))) do (i, ΔTsub)
    s, u = solve_subcooling(ΔTsub)
    prof = condenser_profiles(s.components.condenser, physical(s, u).condenser, port_values(s, u, :condenser))
    ax = Axis(fig[1, i], title = i == 1 ? "no subcooling" : "subcooling 6 K", xlabel = "share of the plate area",
              xticks = ([0, 0.25, 0.5, 0.75, 1], ["0", "0.25", "0.5", "0.75", "1"]),
              ylabel = i == 1 ? "temperature [°C]" : "")
    vspan!(ax, 0, prof.xd, color = (:gray, 0.15))
    prof.xsub < 1 && vspan!(ax, prof.xsub, 1, color = (:gray, 0.35))
    lines!(ax, prof.a, prof.Tw .- 273.15, linewidth = 3, label = "water")
    lines!(ax, prof.a, prof.Tr .- 273.15, linewidth = 3, linestyle = :dash, label = "refrigerant")
    xlims!(ax, 0, 1)
    ax
end
linkyaxes!(axes...)
hideydecorations!(axes[2], grid = false)
colgap!(fig.layout, 30)
Legend(fig[2, 1:2], axes[1], orientation = :horizontal, framevisible = false)
```

```@example condenser
fig # hide
```

The light grey area is the desuperheating zone, the dark grey area the subcooling zone. The refrigerant flows from left to right, the
water from right to left.

In this machine the COP is highest at about 6 K, but the top is flat: anywhere between 4 and 7 K it is within 0.3 % of the best
value. The best subcooling depends mostly on the size of the condenser. With other sizes, the same model gives:

| Condenser area | Condensing temperature above the incoming water, without subcooling | Best subcooling |
|:---|:---|:---|
| 0.3 times | 13.0 K | 8 K |
| 0.5 times | 10.5 K | 7 K |
| as on the home page | 7.1 K | 6 K |
| 1.5 times | 6.0 K | 5.5 K |

Corberán et al. [1] found the best COP at 5 to 7 K for a 16 kW propane heat pump, with a model checked against
measurements. As a rule of thumb, they give 1 K less than the temperature difference in the second column. For the heat pump of the home page
this is 6 K, as calculated here; for a much too small condenser the rule gives too much. If the real subcooling is not known, 5 K is
a reasonable choice.

## What matters

| Effect | Size |
|:---|:---|
| Water inlet 8 K colder, borehole wall at 8 °C | COP +22 to +25 % |
| Subcooling of 2 K | COP +0.7 to +0.9 % |
| Subcooling of 5 K | COP +1.4 to +1.7 % |
| Water pump, for the flow through a real unit | COP −0.4 to −1.5 % |

These come from the studies with this model, listed in the
[effect sizes](https://github.com/alblaz/OptimalGshpFlow.jl/blob/main/docs/dev/effects.md), on slightly different machines.
The temperature of the heating water matters far more than anything inside the condenser.

**Left out:**

- the pressure drop of the refrigerant
- the resistance of the steel, and fouling
- uneven distribution of the refrigerant between the channels
- air or other gases that do not condense
- heat lost to the room

## References

1. Corberán et al. (2011), *Influence of the source and sink temperatures on the optimal refrigerant charge of a water-to-water heat
   pump*, International Journal of Refrigeration 34, 881–892.
