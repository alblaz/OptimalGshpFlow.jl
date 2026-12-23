# The expansion valve and the refrigerant charge

The heat pump of the [home page](../index.md) has a given superheat and no subcooling. In a real machine neither is given:

- The **expansion valve** sets the superheat after the [evaporator](evaporator.md).
- The **refrigerant charge**, the mass of refrigerant in the machine, sets the subcooling after the [condenser](condenser.md).

Both can be added to the cycle. The superheat and the subcooling then become results.

```@setup valve
import OptimalGshpFlow
include(joinpath(pkgdir(OptimalGshpFlow), "docs", "homepage_system.jl"))
```

## The expansion valve

The valve is a narrow opening between the high and the low pressure. The refrigerant passes it without giving or taking heat, so its enthalpy
stays the same. The flow depends on the opening ``y`` and on the two pressures:

```math
\dot m = y \, C \sqrt{\rho_l \, (p_c - p_\mathrm{suc})}
```

``C`` is the size of the valve and ``\rho_l`` the density of the liquid. In steady state, the valve must let through exactly what the
compressor draws. If it opens too far, more liquid enters the evaporator and the superheat falls; if it closes, the superheat rises. The
two types differ in how they choose the opening:

- **Electronic valve** ([`ElectronicValve`](@ref)): a controller moves the valve until the superheat has the wanted value. By default this value
  goes from 3 K at a small opening to 5 K when the valve is fully open.
- **Thermostatic valve** ([`ThermostaticValve`](@ref)): a bulb on the suction pipe feels the superheat and opens the valve. It starts to open at the
  static superheat `SS`, and is at its rated opening `OS` kelvin above it.

```@example valve
function solve_valve(model, Tb)
    valve = ExpansionValve(refrigerant = r290, model = model)
    s = heatpump_cycle(; evaporator, compressor, condenser, borehole, valve,
                       Tb = Tb, Tw_in = 303.15)
    guess = heatpump_guess(s; Te = 273.15, Tc = 310.15, T_cold = 275.0,
                           T_warm = 278.0, Tw_out = 308.15)
    return s, solve(NonlinearProblem(s, guess), TrustRegion(); abstol = 1e-9).u
end

# both sized for 6 kW, evaporating at 0 °C and condensing at 37 °C
electronic = ElectronicValve(r290, 6000.0, 273.15, 310.15)
thermostatic = ThermostaticValve(r290, 6000.0, 273.15, 310.15; SS = 2.0, OS = 3.0)

for (name, model) in (("electronic  ", electronic), ("thermostatic", thermostatic))
    for Tb in (281.15, 275.15)
        s, u = solve_valve(model, Tb)
        @assert isempty(validity_issues(s, u))  # hide
        n = physical(s, u).nodes
        superheat = n.T_suc - T_dew(r290, n.p_suc)
        println(name, "  borehole wall ", round(Int, Tb - 273.15), " °C:  superheat ",
                round(superheat, digits = 1), " K  flow ",
                round(1000 * n.m, digits = 1), " g/s")
    end
end
```

With a colder borehole the compressor draws less refrigerant. Both valves close a little, and the superheat changes only slightly.

The superheat has an upper limit: the gas cannot get warmer than the brine. A thermostatic valve that starts to open at 3 K and needs 4 K more would ask for almost
7 K here, as much as the brine can give. The evaporator then works poorly, and
[`validity_issues`](@ref) gives a warning.

## The refrigerant charge

A small heat pump often has no tank for spare refrigerant. All of it is then in the heat exchangers, the pipes and the compressor, and
the masses add up to the charge ``M``:

```math
M_\mathrm{evaporator} + M_\mathrm{condenser} + M_\mathrm{pipes} + M_\mathrm{compressor} = M
```

A [`ChargeBalance`](@ref) adds this equation to the system, with the subcooling as the new unknown. Refrigerant that is added
collects as liquid at the end of the condenser, because the other parts are already full. More charge therefore means more subcooling.

```@example valve
function solve_charge(M)
    charge = ChargeBalance(refrigerant = r290, M = M)
    s = heatpump_cycle(; evaporator, compressor, condenser, borehole, charge,
                       Tb = 281.15, Tw_in = 303.15)
    guess = heatpump_guess(s; Te = 273.15, Tc = 310.15, T_cold = 275.0,
                           T_warm = 278.0, Tw_out = 308.15, ΔTsub = 5.0)
    return s, solve(NonlinearProblem(s, guess), TrustRegion(); abstol = 1e-9).u
end

s, u = solve_charge(0.430)
c = refrigerant_charge(s, u)
grams(m) = string(round(Int, 1000 * m), " g")
println("evaporator       ", grams(c.evaporator.twophase + c.evaporator.superheat +
                                   c.evaporator.ports))
println("condenser        ", grams(c.condenser.desuperheat + c.condenser.condensation +
                                   c.condenser.subcooling + c.condenser.ports))
println("pipes            ", grams(sum(c.lines)))
println("compressor, gas  ", grams(c.compressor.shell))
println("compressor, oil  ", grams(c.compressor.oil))
println("subcooling       ", round(physical(s, u).condenser.y, digits = 1), " K")
```

A quarter of the refrigerant is dissolved in the oil of the compressor. The model assumes 1 litre of oil with 10 % refrigerant, and
typical pipes. These values can be changed in the [`ChargeModel`](@ref).

## Too little and too much

```@setup valve
using CairoMakie
function charge_curve(masses)
    s, u = solve_charge(0.40)
    points = map(masses) do M
        s = heatpump_cycle(; evaporator, compressor, condenser, borehole, Tb = 281.15, Tw_in = 303.15,
                           charge = ChargeBalance(refrigerant = r290, M = M))
        r = solve(NonlinearProblem(s, u), TrustRegion(); abstol = 1e-9)
        @assert NonlinearSolve.SciMLBase.successful_retcode(r)
        u = r.u
        y = physical(s, u)
        n = y.nodes
        cop = n.m * (n.h_dis - n.h_liq) / compressor_power(compressor, port_values(s, u, :compressor))
        (; M = 1000M, cop, sub = max(y.condenser.y, 0.0), Tc = T_dew(r290, n.pc) - 273.15)
    end
    return points
end
points = vcat(reverse(charge_curve(0.40:-0.0025:0.28)), charge_curve(0.4025:0.0025:0.52))
M = [q.M for q in points]
M0 = let i = findfirst(q -> q.sub > 0.2, points)      # charge where the subcooling starts
    M[i] - points[i].sub * (M[i + 1] - M[i]) / (points[i + 1].sub - points[i].sub)
end
fig = Figure(size = (720, 480))
ax1 = Axis(fig[1, 1], ylabel = "COP")
ax2 = Axis(fig[2, 1], xlabel = "refrigerant charge [g]", ylabel = "subcooling [K]")
for ax in (ax1, ax2)
    vspan!(ax, 275, M0, color = (:gray, 0.2))
    xlims!(ax, 275, 525)
end
lines!(ax1, M, [q.cop for q in points], linewidth = 3)
lines!(ax2, M, [q.sub for q in points], linewidth = 3)
text!(ax1, 282, 4.9, text = "gas reaches the valve")
linkxaxes!(ax1, ax2)
hidexdecorations!(ax1, grid = false)
rowsize!(fig.layout, 1, Relative(0.58))
```

```@example valve
fig # hide
```

- **Too little (grey area).** There is not enough refrigerant to condense all the gas, and some gas reaches the valve. Each kilogram gives less heat, and
  the COP falls faster and faster.
- **Too much.** The liquid fills more and more of the condenser. The condensing temperature rises, and the COP falls more slowly.
- **Best.** The COP is highest at about 445 g, but the top is flat: from 380 to 520 g it is within 1 % of the best value.

In a 5 kW propane heat pump with plate heat exchangers, Fernando [1] measured the best COP at 280 to 320 g. The evaporator held 70 to 80 g, as
here. The condenser held 100 to 130 g, less than here, and so did the compressor. How much a machine holds depends on the size of its
condenser and compressor, and the amount in the oil is only assumed here. The charge of a specific machine should therefore not be read from
this model without a check.

## What matters

| Effect | Size |
|:---|:---|
| Electronic valve with suitable settings, instead of a fixed superheat | COP −0.1 % or less |
| Electronic valve with too high settings | COP −0.6 to −1.9 % |
| Thermostatic valve | COP −0.4 to −1.4 % |
| 10 % too little refrigerant | COP −1 to −3 % |
| 30 % too little refrigerant | COP about −20 % |
| Charge calculated instead of a fixed subcooling of 3 K, at the best brine flow | COP ±0.2 % |

These come from the studies with this model, listed in the
[effect sizes](https://github.com/alblaz/OptimalGshpFlow.jl/blob/main/docs/dev/effects.md), on slightly different machines.

**For the COP, a fixed superheat and a fixed subcooling are enough**, as long as the machine is well adjusted. The valve and the charge are
needed to study a badly adjusted machine, a leak, or how much refrigerant a machine needs.

**Left out:**

- the movement of the valve: this page is about steady state, and a real valve can swing back and forth
- a tank for spare refrigerant
- the effect of gas bubbles on the flow through the valve

## References

1. Fernando (2007), *Experimental investigation of refrigerant charge minimisation of a small capacity heat pump*, doctoral
   thesis, KTH, Stockholm.
