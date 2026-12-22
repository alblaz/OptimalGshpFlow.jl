# The compressor

The compressor draws gas from the evaporator, raises its pressure and pushes it into the condenser. It sets the
refrigerant flow, and it uses almost all of the electricity.

```@setup compressor
import OptimalGshpFlow
include(joinpath(pkgdir(OptimalGshpFlow), "docs", "homepage_system.jl"))
```

## Where the power goes

The least work that can raise the pressure is that of an **isentropic** compression, without friction or heat
exchange. A real compressor needs more. Most of the extra work ends up as heat in the gas and reaches the water; a small part
is lost to the room. For the heat pump of the [home page](../index.md):

```@example compressor
n = physical(system, sol.u).nodes
W = compressor_power(compressor, port_values(system, sol.u, :compressor))
h_suc = h_pT(r290, n.p_suc, n.T_suc; phase = :vapor)
to_gas = n.m * (n.h_dis - h_suc)
ideal = 0.7 * to_gas                                # ηis = 0.7

println("pressure ratio       ", round(n.pc / n.p_suc, digits = 2))
println("electric power       ", round(Int, W), " W")
println("  isentropic work    ", round(Int, ideal), " W")
println("  extra heat in gas  ", round(Int, to_gas - ideal), " W")
println("  lost to the room   ", round(Int, W - to_gas), " W")
println("overall efficiency   ", round(ideal / W, digits = 3))
```

The **overall efficiency** is the isentropic work divided by the electric power. It is the number to compare with
manufacturer data.

## Two models

### Constant efficiency

[`ConstantEfficiency`](@ref) needs two numbers, the isentropic efficiency ``\eta_\mathrm{is}`` and the share ``\xi`` of the power lost to the room:

```math
h_\mathrm{dis} = h_\mathrm{suc} + \frac{h_\mathrm{is} - h_\mathrm{suc}}{\eta_\mathrm{is}}, \qquad
W = \frac{\dot m \, (h_\mathrm{dis} - h_\mathrm{suc})}{1 - \xi}, \qquad
\dot m = \rho_\mathrm{suc} \dot V_\mathrm{ref}
```

``h_\mathrm{is}`` is the enthalpy after an isentropic compression. This is the model of the home page.

### Scroll compressor

A scroll closes in a pocket of gas and shrinks it by a **fixed volume ratio** ``r_v``, whatever the pressure in the condenser.
[`ScrollCompressor`](@ref) follows this in two steps, after Winandy et al. [1]:

1. Isentropic compression to the volume ``v_i = v_\mathrm{suc} / r_v``. This gives the pressure ``p_i`` and the enthalpy ``h_i``.
2. At this volume, the pressure adjusts to the condensing pressure ``p_c`` when the pocket opens.

```math
w = (h_i - h_\mathrm{suc}) + v_i \, (p_c - p_i)
```

The electric power adds the losses, one part proportional to the work [1, 2] and one to the relative speed ``n`` [3]. The
refrigerant flow follows from the displacement ``\dot V_s``, less the leakage:

```math
W = (1 + \alpha) \, \dot m \, w + W_0 \, n, \qquad
\dot m = \rho_\mathrm{suc} \dot V_s \, n \left[ 1 - \frac{c}{n} \left( \frac{p_c}{p_\mathrm{suc}} - 1 \right) \right]
```

```@example compressor
# about the same flow as on the home page, with 3 % leakage
scroll = ScrollCompressor(Vs = ev.Vref / 0.97)
nothing # hide
```

The default ``r_v``, ``\alpha`` and ``W_0`` are those identified by Cuevas et al. [2] for a scroll with R134a; ``W_0`` is scaled
with the displacement. Two parts are our own simplifications. The leakage term is a straight line through their measured
volumetric efficiency, as their model has no leakage. The share lost to the room is a fixed 7 %, where they calculate the
heat exchange with the shell. The values of a specific compressor can be given instead.

## Efficiency and pressure ratio

```@setup compressor
using CairoMakie
function efficiency(model, pc, m)
    real = compressor_state(model, r290, n.p_suc, n.T_suc, 0.0, pc, m)
    ideal = compressor_state(ConstantEfficiency(1.0; ξ = 0.0), r290, n.p_suc, n.T_suc, 0.0, pc, m)
    return ideal.W / real.W
end
ratios = range(1.3, 8, length = 80)
scroll_flow(R) = compressor_mass_flow(scroll, r290, n.p_suc, n.T_suc, 0.0, R * n.p_suc)
fig = Figure(size = (680, 380))
ax = Axis(fig[1, 1], xlabel = "pressure ratio", ylabel = "overall efficiency", xticks = 1:8)
lines!(ax, ratios, [efficiency(scroll, R * n.p_suc, scroll_flow(R)) for R in ratios], linewidth = 3, label = "scroll")
lines!(ax, ratios, [efficiency(compressor.model, R * n.p_suc, n.m) for R in ratios], linewidth = 3, linestyle = :dash,
       label = "constant efficiency")
vlines!(ax, n.pc / n.p_suc, color = :gray50, linestyle = :dot, label = "home page heat pump")
ylims!(ax, 0, 0.8)
axislegend(ax, position = :rb)
```

```@example compressor
fig # hide
```

The scroll is best where step 1 ends close to the condensing pressure, here at a ratio a little below 3. On either side it wastes work:

- **Lower ratio:** the gas is compressed too far and expands again at the outlet. This happens with warm brine and
  low-temperature heating.
- **Higher ratio:** gas flows back from the condenser side into the pocket.

A ground-source heat pump works mostly between 2.5 and 4, where the efficiency changes little. This is why a constant efficiency is a
good approximation at full speed.

## Running slower

With an inverter, the compressor can run slower when the house needs less heat. [`with_speed`](@ref) changes the speed:

```@example compressor
function solve_speed(speed)
    c = Compressor(refrigerant = r290, model = with_speed(scroll, speed))
    s = heatpump_cycle(; evaporator, compressor = c, condenser, borehole,
                       Tb = 281.15, Tw_in = 303.15)
    u = solve(NonlinearProblem(s, sol.u), TrustRegion(); abstol = 1e-9).u
    @assert isempty(validity_issues(s, u))
    y = physical(s, u)
    power = compressor_power(c, port_values(s, u, :compressor))
    return (; heat = y.condenser.Qd + y.condenser.Qc, power,
            Te = T_dew(r290, y.nodes.p_suc) - 273.15,
            Tc = T_dew(r290, y.nodes.pc) - 273.15)
end

for speed in (1.0, 0.75, 0.5)
    r = solve_speed(speed)
    println("speed ", speed, ":  evaporating ", round(r.Te, digits = 1),
            " °C  condensing ", round(r.Tc, digits = 1), " °C  heat ",
            round(r.heat / 1000, digits = 2), " kW  COP ",
            round(r.heat / r.power, digits = 2))
end
```

The compressor itself is not more efficient at half speed. But the heat exchangers and the borehole now carry about half the heat, so the
temperature differences shrink, and the compressor has a smaller step to climb. The brine and water flows are unchanged
here, and the pumps and the losses of the inverter are not counted.

## What matters

| Effect | Size |
|:---|:---|
| Inverter instead of on/off, without start-stop losses | seasonal COP +16 to +25 % |
| Default scroll instead of one fitted to manufacturer data | seasonal COP +6 to +10 %: too optimistic |
| Fitted scroll instead of constant efficiency, R290 at full speed | COP +0.1 to +2.0 % |

These come from the studies with this model, listed in the
[effect sizes](https://github.com/alblaz/OptimalGshpFlow.jl/blob/main/docs/dev/effects.md).

The second line shows how uncertain the COP itself is. The default scroll was measured on a much larger compressor, and
small ones have relatively larger losses. **To compare two cases, use the same compressor in both. For the COP of a specific heat pump, use data of its
compressor.**

**Left out:**

- the pressure drop and heat gain in the suction pipe; a pressure drop can be given with `Δp_suction`
- the oil that circulates with the refrigerant
- the limits of the operating range, such as the highest discharge temperature

## References

1. Winandy, Saavedra, Lebrun (2002), *Experimental analysis and simplified modelling of a hermetic scroll refrigeration
   compressor*, Applied Thermal Engineering 22, 107–120.
2. Cuevas et al. (2010), *Characterization of a scroll compressor under extended operating conditions*, Applied Thermal
   Engineering 30, 605–615.
3. Dardenne et al. (2015), *Semi-empirical modelling of a variable speed scroll compressor with vapour injection*,
   International Journal of Refrigeration 54, 76–87.
