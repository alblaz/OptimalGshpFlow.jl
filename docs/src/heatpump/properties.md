# Where the fluid properties come from

Every equation of the heat pump needs properties of the refrigerant: the temperature at which it evaporates, its enthalpy, its density, and
so on. This page explains the options, and which one to choose.

```@setup properties
import OptimalGshpFlow
include(joinpath(pkgdir(OptimalGshpFlow), "docs", "homepage_system.jl"))
```

## In short

| | [`ClapeyronRefrigerant`](@ref) | [`Refrigerant`](@ref) |
|:---|:---|:---|
| **How** | solves the equation of state at each call | reads the gas from splines, made once from CoolProp |
| **Choose it for** | everything, unless speed is a problem | studies with very many solutions of one pure refrigerant |
| **Blends** | yes | no |
| **Range** | from the triple point to the critical point | 1 to 95 % of the critical pressure |

The home page uses `ClapeyronRefrigerant`. The model asks for properties by name, such as `T_dew(refrigerant, p)`, and does not depend on
the option behind them:

```@example properties
with_clapeyron = ClapeyronRefrigerant("R290")
with_splines   = Refrigerant("R290")

for r in (with_clapeyron, with_splines)
    println(T_dew(r, 5e5) - 273.15, " °C   ", h_superheated(r, 5e5, 5.0), " J/kg")
end
```

These are the evaporating temperature of propane at 5 bar, and the enthalpy of the gas 5 K above it.

## Why Clapeyron.jl

[CoolProp](http://www.coolprop.org) [1] is the usual open library for refrigerant properties. For each fluid it uses an equation of
state fitted to measurements. [Clapeyron.jl](https://github.com/ClapeyronThermo/Clapeyron.jl) [2] reads the same equations from
CoolProp's files, so both give the same values. For this model it has three advantages:

- **Derivatives.** To solve the heat pump, the solver must know how each equation reacts to each unknown. Clapeyron.jl is written in
  Julia, so these derivatives are calculated exactly together with the values. CoolProp is a compiled library: derivatives
  through it need extra calls with slightly different inputs, and are approximate.
- **Blends.** A blend evaporates over a range of temperatures, the *glide*. Clapeyron.jl calculates it for the given composition.
- **No table.** Nothing is interpolated, so there is no range to choose and no interpolation error.

A blend is given by its components and their mass fractions:

```@example properties
r454c = ClapeyronRefrigerant(["R32", "R1234yf"]; mass_fractions = [0.215, 0.785],
                             name = "R454C")
p = 5e5
println("starts to boil at  ", round(T_bubble(r454c, p) - 273.15, digits = 1), " °C")
println("all gas at         ", round(T_dew(r454c, p) - 273.15, digits = 1), " °C")
```

Not every fluid works yet. R125 cannot be loaded, and with it blends such as R410A and R407C.

## Viscosity and thermal conductivity

An equation of state does not give the viscosity or the thermal conductivity. They come from one of two sources:

- **CoolProp**, the default for pure refrigerants. It has a correlation for each fluid, fitted to measurements.
- **[EntropyScaling.jl](https://github.com/se-schmitt/EntropyScaling.jl)**, the default for blends. CoolProp has no viscosity or conductivity for
  blends. Entropy scaling calculates them from the entropy given by the equation of state [3, 4], with a few fitted numbers per
  fluid.

To see how good entropy scaling is, it can be compared with CoolProp for pure refrigerants, from −20 to 60 °C at saturation:

| | Viscosity, gas | Conductivity, gas | Viscosity, liquid | Conductivity, liquid |
|:---|:---|:---|:---|:---|
| Propane (R290) | −2 to −1 % | +13 to +18 % | −5 to −1 % | −1 to +1 % |
| Isobutane (R600a) | −6 to −1 % | −1 to +5 % | −1 to +4 % | −3 to 0 % |
| R134a | −3 to +7 % | +2 to +5 % | +4 to +7 % | +1 to +3 % |
| Ammonia (R717) | +18 to +21 % | +36 to +48 % | −1 to +1 % | −10 to +6 % |

For the heat pump of the home page, entropy scaling instead of CoolProp changes the COP by 0.2 %, although the conductivity of
the gas is 13 to 18 % too high. Only a small part of the heat passes through the gas zones. For ammonia, keep CoolProp.

### Which one is right for ammonia

The comparison above takes CoolProp as correct. For ammonia this can be checked with the newer correlations of
Monogenidou et al. [5, 6]. They are fitted to a wider set of measurements, which includes those behind the formulas in CoolProp. For the
saturated gas at 27 °C:

| | Viscosity | Conductivity |
|:---|:---|:---|
| Monogenidou et al. (2018) | 9.92 µPa s | 28.1 mW/(m K) |
| CoolProp | 9.89 µPa s | 26.4 mW/(m K) |
| Entropy scaling | 11.78 µPa s | 38.1 mW/(m K) |

CoolProp is within 6 % of the newer values, whose uncertainty is up to 5 % for the viscosity and 6.8 % for the conductivity. Entropy scaling is
19 and 35 % too high.

The entropy is not the cause. The error is there already in a very thin gas, where the model uses the kinetic theory of gases:

- **The size of the molecule.** The model describes the molecule by a size and an energy. The values used for ammonia were fitted together with
  a special formula for the collisions between molecules [6], but the model combines them with the standard formula. This makes the
  viscosity about 18 % too high, and the conductivity with it.
- **The rotation of the molecule.** Part of the heat in a gas is carried by the rotation and vibration of the molecules. The model uses the same simple
  formula for every fluid. For ammonia it gives a conductivity 21 % too high even with the right viscosity. Strongly polar gases, such as
  ammonia and water vapour, are known to conduct less heat than their viscosity suggests [7].

For propane the thin gas is right within about 4 %. There the error comes from the part that depends on the entropy.

## The splines

A spline is a smooth curve through a set of known points. [`Refrigerant`](@ref) calls CoolProp once for every point when it is created,
which takes less than 0.1 s once compiled. From then on, a gas property is read from the curve.

**What is stored:**

- **Saturated gas:** curves with the pressure as the only input, for the temperature, enthalpy, entropy, density, heat capacity, viscosity
  and conductivity.
- **Superheated gas:** surfaces with two inputs, the pressure and the superheat, for the same properties except the temperature.

The second input is the superheat, not the temperature. The edge of the table is then exactly the saturation line, at every pressure, and
no point falls in the region where liquid and gas are mixed.

**The points:**

- 100 pressures from 1 % to 95 % of the critical pressure. For propane this is 0.43 to 40 bar, or −60 to 94 °C.
- Superheat from 0 to 40 K, in steps of 1 K.

The splines stop at 95 % because some properties, such as the heat capacity, grow without limit towards the critical point.

### Why the logarithm of the pressure

The points are evenly spaced in ``\log_{10} p``, not in ``p``. There are two reasons:

1. **The curve becomes much straighter.** The slope of the saturation line is given by the Clausius–Clapeyron equation. For a gas at low
   pressure it is approximately

   ```math
   \frac{\mathrm{d} \ln p}{\mathrm{d} (1/T)} \approx - \frac{M \, (h_\mathrm{dew} - h_\mathrm{bubble})}{R}
   ```

   with the molar mass ``M`` and the gas constant ``R``. The right side changes little, so ``1/T`` is nearly a straight line in
   ``\log p``, and ``T`` only bends slightly. A spline follows such a curve with few points.

2. **The points are where they are needed.** These splines need evenly spaced points. At low pressure, a small change in pressure is a large
   change in temperature. Evenly spaced in ``p``, only 12 of the 100 points are below 5 bar, where a heat pump evaporates.
   Evenly spaced in ``\log_{10} p``, there are 54.

The figure shows both, with 15 points instead of 100 to make the difference visible:

```@setup properties
using CairoMakie
const plo, phi = OptimalGshpFlow.pressure_bounds(with_splines)
T_sat(p) = T_dew(with_clapeyron, p) - 273.15
pcurve = exp10.(range(log10(plo), log10(phi), length = 400))
nodes_p = range(plo, phi, length = 15)
nodes_l = range(log10(plo), log10(phi), length = 15)
spline_p = OptimalGshpFlow.cubic_spline_interpolation(nodes_p, T_sat.(nodes_p))
spline_l = OptimalGshpFlow.cubic_spline_interpolation(nodes_l, T_sat.(exp10.(nodes_l)))
fig = Figure(size = (760, 400))
cases = (("15 points, even in p", pcurve ./ 1e5, nodes_p ./ 1e5, T_sat.(nodes_p), spline_p.(clamp.(pcurve, plo, phi)), identity,
          [0, 10, 20, 30, 40]),
         ("15 points, even in log₁₀ p", pcurve ./ 1e5, exp10.(nodes_l) ./ 1e5, T_sat.(exp10.(nodes_l)),
          spline_l.(clamp.(log10.(pcurve), log10(plo), log10(phi))), log10, [0.5, 1, 2, 5, 10, 20, 40]))
axes = map(enumerate(cases)) do (i, (title, x, xn, Tn, Ts, scale, ticks))
    ax = Axis(fig[1, i]; title, xscale = scale, xlabel = "pressure [bar]", xticks = (ticks, string.(ticks)),
              ylabel = i == 1 ? "saturation temperature [°C]" : "")
    lines!(ax, x, T_sat.(pcurve), linewidth = 3, label = "equation of state")
    lines!(ax, x, Ts, linewidth = 2, linestyle = :dash, label = "spline")
    scatter!(ax, xn, Tn, markersize = 10, color = :black, label = "points")
    ax
end
linkyaxes!(axes...)
hideydecorations!(axes[2], grid = false)
colgap!(fig.layout, 30)
Legend(fig[2, 1:2], axes[1], orientation = :horizontal, framevisible = false)
```

```@example properties
fig # hide
```

On the left, the lowest two points are almost 50 K apart, and the spline misses the curve between them. On the right, it follows the curve
everywhere.

With all 100 points, for the saturated gas of propane:

| Largest error of the spline | Even in ``\log_{10} p`` | Even in ``p`` |
|:---|:---|:---|
| Saturation temperature, −20 to 60 °C | 0.0000001 K | 0.0008 K |
| Saturation temperature, whole range | 0.0004 K | 0.5 K |
| Heat capacity, −20 to 60 °C | 0.00006 % | 0.0002 % |
| Heat capacity, whole range | 7 % | 0.3 % |

The last row shows the price: near the critical point there are fewer points, and the heat capacity changes quickly there.
For propane the error stays below 0.03 % up to 80 °C. For carbon dioxide, whose critical point is at 31 °C, the error in the heat capacity is already 0.1 % at 25 °C.

### Limits of the splines

- **Pressure:** the solution must stay between 1 % and 95 % of the critical pressure. Outside, the values stay constant and are wrong.
- **Superheat:** the hot gas from the compressor can be more than 40 K above the condensing temperature. For ammonia between 0 and 37 °C it is
  85 K above, at 122 °C. How hot it gets is known only during the solution, so the table is not made larger in advance. Beyond 40 K,
  CoolProp is called directly. This takes about 5 µs per value, and the two agree at 40 K to better than 1 part in 10⁹.
- **Gas only.** Properties of the liquid still come from CoolProp, at each call.
- **Pure refrigerants only.**

## Brine and water

[`SecondaryFluid`](@ref) always uses splines, with the temperature as the only input: a liquid changes very little with pressure. The
values come from CoolProp, for example for the ethanol–water mixture of the home page. The range should cover all temperatures
in the system. By default it starts just above the freezing point, and [`validity_issues`](@ref) warns if the brine gets too cold.

## Speed

Measured on a laptop, with propane:

| | Clapeyron.jl | Splines |
|:---|:---|:---|
| One property of the gas | 1 to 6 µs | 0.02 to 0.03 µs |
| The heat pump of the home page, solved | 10 ms | 5 ms |
| The first solution in a new session, with compilation | 32 s | 11 s |
| COP | 4.92918 | 4.92918 |

One spline call is about 100 times faster, but the whole solution only 2 times: the properties of the gas are only a part of the
work, and the splines still need CoolProp for the liquid.

Comparing the two options is a good check of the calculation: for a new refrigerant or range, solve one case with both. It does not check
the equation of state itself, which is the same in both.

## References

1. Bell et al. (2014), *Pure and pseudo-pure fluid thermophysical property evaluation and the open-source thermophysical property library
   CoolProp*, Industrial & Engineering Chemistry Research 53, 2498–2508.
2. Walker, Yew, Riedemann (2022), *Clapeyron.jl: an extensible, open-source fluid thermodynamics toolkit*, Industrial & Engineering
   Chemistry Research 61, 7130–7153.
3. Yang et al. (2021), *Entropy scaling of thermal conductivity: application to refrigerants and their mixtures*, Industrial &
   Engineering Chemistry Research 60, 13052–13070.
4. Yang et al. (2022), *Linking viscosity to equations of state using residual entropy scaling theory*, International Journal of
   Thermophysics 43, 183.
5. Monogenidou, Assael, Huber (2018), *Reference correlation for the thermal conductivity of ammonia from the triple-point temperature to
   680 K and pressures up to 80 MPa*, Journal of Physical and Chemical Reference Data 47, 043101.
6. Monogenidou, Assael, Huber (2018), *Reference correlation for the viscosity of ammonia from the triple point to 725 K and up to 50 MPa*,
   Journal of Physical and Chemical Reference Data 47, 023102.
7. Mason, Monchick (1962), *Heat conductivity of polyatomic and polar gases*, Journal of Chemical Physics 36, 1622–1639.
