# Tutorial: the optimal brine flow

**Which brine flow gives the best COP for a given heat pump and borehole?**

More flow improves the heat transfer in the borehole and the evaporator. The refrigerant then
evaporates at a higher temperature and the compressor does less work per unit of heat. But the
circulation pump needs much more power: twice the flow takes five to eight times the power. Somewhere in
between is an optimum.

This page builds the heat pump of the [home page](../index.md), varies the flow, and finds that optimum. The
calculations run each time this page is built.

## Describe the heat pump

First size the two heat exchangers and describe the borehole. These stay the same throughout the page.

```@example flow
using OptimalGshpFlow, NonlinearSolve

const r290 = ClapeyronRefrigerant("R290")
const brine = SecondaryFluid(range(258.15, 303.15, length = 40), "INCOMP::MEA-28%")   # ethanol-water
const water = SecondaryFluid(range(278.15, 343.15, length = 40), "Water")

const ev = EvaporatorDesign(
    Q = 6000.0,                                      # heat taken from the brine [W]
    Te = 273.15, Tc = 310.15,                        # evaporating, condensing temperature [K]
    ΔTs = 3.0,                                       # cooling of the brine [K]
    refrigerant = "R290", secondaryfluid = brine)

const cd = CondenserDesign(
    Q = 7500.0,                                      # heat given to the water [W]
    Tc = 310.15,                                     # condensing temperature [K]
    Tw_in = 303.15, Tw_out = 308.15,                 # water inlet, outlet temperature [K]
    U = 1100.0,                                      # heat transfer coefficient [W/(m² K)]
    secondaryfluid = water)

const collector = SingleUPipeBorehole(
    H = 200.0, D = 4.0,                              # length, burial depth [m]
    λg = 3.0,                                        # conductivity of the filling [W/(m K)]
    pipe_position = ((0.04, 0.0), (-0.04, 0.0)))     # the two pipes, from the centre [m]

println("design flow: ", round(1000 * ev.Vs, digits = 2), " l/s")
```

The design flow is the brine flow that is cooled by 3 K at the design point. The next function builds the
heat pump for another flow, given as a multiple of it: `flow = 0.5` is half the design flow.

```@example flow
function heat_pump(flow; Tb)
    Vs = flow * ev.Vs                                # brine flow [m³/s]
    evaporator = Evaporator(
        refrigerant = r290, secondaryfluid = brine,
        plateheatexchanger = PlateHeatExchanger(A = ev.A, L = 0.5, W = 0.15),
        hei = nothing, hei_nominal = ev.hei, Vs = Vs, Vref = ev.Vref, ΔTsup = 3.5)
    compressor = Compressor(refrigerant = r290, ηis = 0.7)
    condenser = Condenser(
        refrigerant = r290, secondaryfluid = water,
        plateheatexchanger = PlateHeatExchanger(A = cd.A, L = 0.5, W = 0.15),
        Vs = cd.Vs, Qscale = 7500.0)
    borehole = BoreholeHX(borehole = collector, secondaryfluid = brine,
                          Vs = Vs, λground = 3.0)
    return heatpump_cycle(; evaporator, compressor, condenser, borehole,
                          Tb, Tw_in = 303.15)        # water enters at 30 °C
end
nothing # hide
```

`Tb` is the temperature of the borehole wall. It falls during the heating season as heat is extracted.

## What counts in the COP

The pump power follows from the pressure drop in the evaporator and in the borehole pipes. The
pump efficiency, from electricity to flow, is assumed to be 30 %.

```@example flow
function performance(system, u; η_pump = 0.3)
    x = physical(system, u)
    c = system.components
    es = evaporator_solution(c.evaporator, x.evaporator, port_values(system, u, :evaporator))
    bs = borehole_solution(c.borehole, port_values(system, u, :borehole))
    heat = x.condenser.Qd + x.condenser.Qc
    compressor = compressor_power(c.compressor, port_values(system, u, :compressor))
    pump = pumping_power(es, brine, η_pump) + pumping_power(bs, brine, η_pump)
    return (; heat, compressor, pump,
            COP = heat / (compressor + pump),
            COP_compressor = heat / compressor,
            Te = T_dew(r290, x.nodes.p_suc) - 273.15,            # evaporating [°C]
            valid = isempty(validity_issues(system, u)))
end
nothing # hide
```

## Vary the flow

[`continuation`](@ref) solves the system for each flow in turn. Each solution is the starting point for
the next, so only the first needs a guess.

```@example flow
const flows = 0.3:0.025:1.5                          # × the design flow

function sweep(Tb)
    build(flow) = heat_pump(flow; Tb)
    guess = heatpump_guess(build(first(flows)); Te = Tb - 10, Tc = 310.15,
                           T_cold = Tb - 7, T_warm = Tb - 3, Tw_out = 308.15)
    points = continuation(build, flows, guess, TrustRegion(); abstol = 1e-9)
    return [(; flow = p.λ, performance(build(p.λ), p.u)...) for p in points]
end

warm = sweep(281.15)                                 # borehole wall at 8 °C
@assert length(warm) == length(flows) && all(p -> p.valid, warm)  # hide
nothing # hide
```

```@example flow
using CairoMakie

fig = Figure(size = (720, 620))
ax1 = Axis(fig[1, 1], ylabel = "COP", title = "Borehole wall at 8 °C")
x = [p.flow for p in warm]
lines!(ax1, x, [p.COP_compressor for p in warm], label = "compressor only", linestyle = :dash)
lines!(ax1, x, [p.COP for p in warm], label = "with the brine pump", linewidth = 3)
axislegend(ax1, position = :lt)
ax2 = Axis(fig[2, 1], ylabel = "pump power [W]", xlabel = "brine flow / design flow")
lines!(ax2, x, [p.pump for p in warm], color = :black)
linkxaxes!(ax1, ax2)
hidexdecorations!(ax1, grid = false)
rowsize!(fig.layout, 2, Relative(0.35))
fig
```

Without the pump, more flow is always better. With it, the COP has a maximum, or here two:

```@example flow
best(rows) = rows[argmax([p.COP for p in rows])]
describe(p) = println("flow ", round(p.flow, digits = 2), "  COP ", round(p.COP, digits = 2),
                      "  heat ", round(p.heat / 1000, digits = 2), " kW",
                      "  pump ", round(p.pump, digits = 0), " W",
                      "  evaporating ", round(p.Te, digits = 1), " °C")

describe(best(filter(p -> p.flow < 0.85, warm)))     # first peak
describe(best(warm))                                 # second peak: the optimum
```

## Why two peaks

The flow in the borehole pipes changes from laminar to turbulent as it increases. The Reynolds
number shows where:

```@example flow
function reynolds(flow; T)
    d = 2 * collector.rpi                            # inner pipe diameter [m]
    velocity = flow * ev.Vs / (π * d^2 / 4)
    return brine.ρ(T) * velocity * d / brine.μ(T)
end
for flow in (0.75, 0.85, 1.05)
    println("flow ", flow, "  Re ", round(Int, reynolds(flow; T = 278.15)))
end
```

Up to about 2300 the flow is laminar, and the heat transfer between the pipe and the brine hardly depends
on the flow: the pump power soon outweighs the gain, which gives the first peak. Above it, turbulence
improves the heat transfer quickly. The evaporating temperature rises and the COP climbs to the second
peak, until the pump power takes over again.

## The optimum moves with the ground temperature

Later in the season the borehole is colder and the brine more viscous. Here its
wall cools from 8 to 2 °C.

```@example flow
cases = [Tb => sweep(273.15 + Tb) for Tb in (8, 5, 2)]
@assert all(c -> length(c.second) == length(flows) && all(p -> p.valid, c.second), cases)  # hide

fig = Figure(size = (720, 420))
ax = Axis(fig[1, 1], xlabel = "brine flow / design flow", ylabel = "COP with the brine pump")
for (Tb, rows) in cases
    lines!(ax, [p.flow for p in rows], [p.COP for p in rows], linewidth = 3, label = "$Tb °C")
    scatter!(ax, [best(rows).flow], [best(rows).COP], color = :black)
end
axislegend(ax, "borehole wall", position = :rt)
ylims!(ax, 3.7, 5.3)
fig
```

```@example flow
for (Tb, rows) in cases
    print("borehole wall ", lpad(Tb, 2), " °C:  ")
    describe(best(rows))
end
```

In colder brine the flow turns turbulent only at a higher flow, where the pump costs more. The turbulent
peak shrinks: at 5 °C the two peaks are almost equal, and the laminar one is just ahead. The best flow then
drops from slightly above the design flow to about 0.7 times. At 2 °C only the laminar peak is left.

How much does the right flow matter? Compare the optimum with the design flow:

```@example flow
for (Tb, rows) in cases
    design = rows[argmin([abs(p.flow - 1) for p in rows])]
    gain = 100 * (best(rows).COP / design.COP - 1)
    println("borehole wall ", lpad(Tb, 2), " °C:  COP +", round(gain, digits = 1), " %")
end
```

## What to take away

- The COP must include the pump: without it, the best flow is always the largest one.
- The curve is flat near the optimum: here the design flow is within about 1 % of the best COP.
- The best flow is not one number. When the ground gets colder it jumps from turbulent to laminar flow.

These numbers hold for this machine and borehole. The pump efficiency, the pipe diameter, the borehole
depth and the antifreeze all move the optimum. Change them in the code above and run it again: for example
`η_pump = 0.5`, or a [`SingleUPipeBorehole`](@ref) with another `H`.
