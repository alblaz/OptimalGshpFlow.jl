# The cycle

The refrigerant goes round four steps. This page follows it through the heat pump of the
[home page](../index.md), and shows what changes when the borehole gets colder.

```@setup cycle
import OptimalGshpFlow
include(joinpath(pkgdir(OptimalGshpFlow), "docs", "homepage_system.jl"))
```

## The four steps

| Step | Component | What happens | Pressure |
|:---|:---|:---|:---|
| 1 → 2 | compressor | the gas is compressed and gets hot | rises |
| 2 → 3 | condenser | the gas cools, condenses and heats the water | constant |
| 3 → 4 | expansion valve | the liquid expands and part of it evaporates | falls |
| 4 → 1 | evaporator | the rest evaporates with heat from the brine | falls slightly |

The solution of the model holds the state at each point:

```@example cycle
x = physical(system, sol.u)
n = x.nodes
celsius(T) = round(T - 273.15, digits = 1)
bar(p) = round(p / 1e5, digits = 2)

println("suction gas       ", bar(n.p_suc), " bar, ", celsius(n.T_suc), " °C")
println("evaporating       ", celsius(T_dew(r290, n.p_suc)), " °C")
T_dis = vapour_T_ph(r290, n.pc, n.h_dis)
println("discharge gas     ", bar(n.pc), " bar, ", celsius(T_dis), " °C")
println("condensing        ", celsius(T_dew(r290, n.pc)), " °C")
println("refrigerant flow  ", round(1000 * n.m, digits = 1), " g/s")
```

## What sets the two pressures

Neither pressure is given. Each settles where the heat flows match:

- **Evaporating pressure.** The compressor always draws the same volume of gas. At a lower pressure the gas is
  thinner, so less refrigerant flows and less heat is taken up. At the same time the refrigerant is
  colder, and the brine can give more heat. The pressure settles where the two are equal.
- **Condensing pressure.** It rises until the refrigerant is warm enough to give all its heat to the water.

A warmer borehole therefore raises the evaporating pressure, and warmer heating water raises the condensing
pressure. The compressor has to lift the gas from one to the other, so the COP is best when they are close.

## The cycle in the p–h diagram

The diagram shows the pressure against the enthalpy, the energy of the refrigerant per kilogram. The length of a horizontal
line is the heat per kilogram exchanged there. Here is the same machine with a borehole wall at 8 °C and at 2 °C.
[`set_fixed`](@ref) changes the temperature, and the first solution is the guess for the second:

```@example cycle
colder = set_fixed(system; Tb = 275.15)
sol2 = solve(NonlinearProblem(colder, sol.u), TrustRegion(); abstol = 1e-9)
@assert NonlinearSolve.SciMLBase.successful_retcode(sol2) && isempty(validity_issues(colder, sol2.u))  # hide
nothing # hide
```

```@setup cycle
using CairoMakie

# corners of the cycle: enthalpy [kJ/kg] and pressure [bar]
function corners(system, u)
    n = physical(system, u).nodes
    h_suc = h_pT(r290, n.p_suc, n.T_suc; phase = :vapor)
    h = [h_suc, n.h_dis, h_dew(r290, n.pc), n.h_liq, n.h_liq, h_suc]
    p = [n.p_suc, n.pc, n.pc, n.pc, n.p_suc, n.p_suc]
    return h ./ 1e3, p ./ 1e5
end

fig = Figure(size = (720, 480))
ax = Axis(fig[1, 1], xlabel = "enthalpy [kJ/kg]", ylabel = "pressure [bar]", yscale = log10,
          yticks = [2, 3, 5, 10, 20, 40])
pcrit = critical_pressure(r290)
p = pcrit .* (1 .- 10 .^ range(log10(1 - 2e5 / pcrit), -5, length = 200))      # dense near the critical point
dome = vcat([h_bubble(r290, q) for q in p], reverse([h_dew(r290, q) for q in p])) ./ 1e3
lines!(ax, dome, vcat(p, reverse(p)) ./ 1e5, color = :gray60)
lines!(ax, corners(system, sol.u)..., linewidth = 3, label = "8 °C")
lines!(ax, corners(colder, sol2.u)..., linewidth = 3, linestyle = :dash, label = "2 °C")
h, q = corners(system, sol.u)
text!(ax, h[[1, 2, 4, 5]], q[[1, 2, 4, 5]], text = ["1", "2", "3", "4"], font = :bold,
      align = [(:left, :top), (:left, :bottom), (:right, :bottom), (:left, :bottom)],
      offset = [(8, -1), (5, 3), (-5, 3), (6, 4)])
axislegend(ax, "borehole wall", position = :lt)
```

```@example cycle
fig # hide
```

Below the grey line, the refrigerant is a mixture of liquid and gas; to the left it is liquid, to the right gas.

```@example cycle
for (Tb, s, u) in ((8, system, sol.u), (2, colder, sol2.u))
    y = physical(s, u)
    heat = y.condenser.Qd + y.condenser.Qc
    power = compressor_power(compressor, port_values(s, u, :compressor))
    println("borehole wall ", Tb, " °C:  evaporating ", celsius(T_dew(r290, y.nodes.p_suc)),
            " °C  condensing ", celsius(T_dew(r290, y.nodes.pc)), " °C  heat ",
            round(heat / 1000, digits = 2), " kW  COP ", round(heat / power, digits = 2))
end
```

With the colder borehole the evaporating pressure is lower. The compressor does more work per kilogram and moves
fewer kilograms, so both the COP and the heat output fall. The COP here counts the compressor only.

## What matters

Results from the studies with this model, mostly for R290:

| Effect | Size |
|:---|:---|
| Water inlet 8 K colder, borehole wall at 8 °C | COP +22 to +25 % |
| Subcooling the liquid by 5 K before the valve | COP +1.4 to +1.7 % |
| Superheat of 5 K instead of 3.5 K | COP −0.2 to −0.5 % |
| Assuming a fixed condensing temperature of 40 °C instead of calculating it | COP wrong by −10 to +6 % |

The last line is why the model closes the cycle: a fixed condensing temperature gives nearly the same best brine flow,
but not the right COP. All results are in the
[effect sizes](https://github.com/alblaz/OptimalGshpFlow.jl/blob/main/docs/dev/effects.md).

## In the code

[`heatpump_cycle`](@ref) connects the components, and [`heatpump_guess`](@ref) makes the first guess from a few
temperatures. An [`ExpansionValve`](@ref) or a [`ChargeBalance`](@ref) can be added to it. How the
connection works is explained in [Connecting components](connecting.md).
