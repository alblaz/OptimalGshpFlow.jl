# The evaporator

In the evaporator the brine gives its heat to the refrigerant through thin steel plates. The two flow in opposite directions:
the refrigerant enters as a mixture of liquid and gas, evaporates, and leaves as slightly superheated gas.

```@setup evaporator
import OptimalGshpFlow
include(joinpath(pkgdir(OptimalGshpFlow), "docs", "homepage_system.jl"))
```

## Two zones

Boiling refrigerant takes up heat much better than gas. The model therefore divides the plates into two zones:

- **Two-phase zone:** the refrigerant boils, at an almost constant temperature.
- **Superheat zone:** all liquid is gone, and the gas warms up. The compressor needs this, because liquid can damage it.

The boundary between them is where the last liquid evaporates. The model calculates its position ``x_s``, the
share of the plate area that is in the two-phase zone.

## The balances

In each zone, the heat given by the brine is the heat taken up by the refrigerant.

**Two-phase zone:**

```math
Q_e = C_s \, (T_{s,m} - T_{s,\mathrm{out}}) = \dot m \, (h_\mathrm{dew} - h_\mathrm{in})
```

**Superheat zone:**

```math
Q_\mathrm{sup} = C_s \, (T_{s,\mathrm{in}} - T_{s,m}) = \dot m \, (h_\mathrm{suc} - h_\mathrm{dew})
```

``C_s = \rho c_p \dot V`` is the heat capacity flow of the brine, and ``T_{s,m}`` its temperature at the boundary between the zones. The
enthalpy ``h_\mathrm{suc}`` of the gas follows from the superheat, which is given or set by an
[expansion valve](@ref ExpansionValve). The refrigerant flow is ``\dot m = \rho_\mathrm{suc} \dot V_\mathrm{ref}``, or comes
from the compressor model.

These are 4 of the 7 equations of the evaporator. The other 3 describe how much heat can pass through the plates in each zone. Together
they determine the evaporating temperature, the boundary ``x_s`` and the brine temperatures.

## The evaporator of the home page

The solution holds the boundary and the heat flows:

```@example evaporator
x = physical(system, sol.u).evaporator
println("two-phase zone  ", round(100 * x.xs, digits = 1), " % of the area, ",
        round(Int, x.Qe), " W")
println("superheat zone  ", round(100 * (1 - x.xs), digits = 1), " % of the area, ",
        round(Int, x.Qsup), " W")
```

The superheat zone transfers 2 % of the heat but needs 12 % of the area.

## What superheat costs

The superheat zone takes its area from the boiling zone. To see how much, the heat pump is solved again with other
values of the superheat:

```@example evaporator
function solve_superheat(ΔTsup)
    evap = Evaporator(refrigerant = r290, secondaryfluid = brine,
        plateheatexchanger = PlateHeatExchanger(A = ev.A, L = 0.5, W = 0.15),
        hei = nothing, hei_nominal = ev.hei, Vs = ev.Vs, Vref = ev.Vref, ΔTsup = ΔTsup)
    s = heatpump_cycle(; evaporator = evap, compressor, condenser, borehole,
                       Tb = 281.15, Tw_in = 303.15)
    return s, solve(NonlinearProblem(s, sol.u), TrustRegion(); abstol = 1e-9).u
end

for ΔTsup in (2.0, 3.5, 5.0, 6.5)
    s, u = solve_superheat(ΔTsup)
    @assert isempty(validity_issues(s, u))  # hide
    y = physical(s, u)
    heat = y.condenser.Qd + y.condenser.Qc
    cop = heat / compressor_power(compressor, port_values(s, u, :compressor))
    share = round(Int, 100 * (1 - y.evaporator.xs))
    Te = T_dew(r290, y.nodes.p_suc) - 273.15
    println("superheat ", ΔTsup, " K:  superheat zone ", share, " %  evaporating ",
            round(Te, digits = 2), " °C  COP ", round(cop, digits = 2))
end
```

```@setup evaporator
using CairoMakie
fig = Figure(size = (760, 380))
axes = map(enumerate((3.5, 6.5))) do (i, ΔTsup)
    s, u = solve_superheat(ΔTsup)
    prof = evaporator_profiles(s.components.evaporator, physical(s, u).evaporator, port_values(s, u, :evaporator))
    ax = Axis(fig[1, i], title = "superheat $ΔTsup K", xlabel = "share of the plate area",
              xticks = ([0, 0.25, 0.5, 0.75, 1], ["0", "0.25", "0.5", "0.75", "1"]),
              ylabel = i == 1 ? "temperature [°C]" : "")
    vspan!(ax, prof.xs, 1, color = (:gray, 0.15))
    lines!(ax, prof.a, prof.Ts .- 273.15, linewidth = 3, label = "brine")
    lines!(ax, prof.a, prof.Tr .- 273.15, linewidth = 3, linestyle = :dash, label = "refrigerant")
    xlims!(ax, 0, 1)
    ax
end
linkyaxes!(axes...)
hideydecorations!(axes[2], grid = false)
colgap!(fig.layout, 30)
Legend(fig[2, 1:2], axes[1], orientation = :horizontal, framevisible = false)
```

```@example evaporator
fig # hide
```

The grey area is the superheat zone. The refrigerant flows from left to right, the brine from right to left.

The gas cannot get warmer than the incoming brine, and the brine is only 5 to 7 K warmer than the boiling
refrigerant. In this machine, a superheat of up to 5 K costs little. Beyond that, the gas comes so close to the brine temperature that the last
degrees need a large area. The boiling zone shrinks, and the evaporating temperature has to fall to keep the
heat flowing.

## What matters

| Effect | Size |
|:---|:---|
| Superheat of 5 K instead of 3.5 K, R290 | COP −0.2 to −0.5 % |
| Twice as many plates (21 to 41), R290 | COP +1.1 % |

These come from the studies with this model, listed in the
[effect sizes](https://github.com/alblaz/OptimalGshpFlow.jl/blob/main/docs/dev/effects.md), on slightly different machines.

**Left out:**

- the resistance of the steel, and fouling
- uneven distribution of the refrigerant between the channels
- drying of the plates before all liquid is gone
- oil in the refrigerant

Steel, fouling, uneven distribution and early drying all make a real evaporator worse than the calculated one. Oil can act either way.
