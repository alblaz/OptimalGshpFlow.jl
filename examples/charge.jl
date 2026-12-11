#= Refrigerant charge (heat pump item 7, user 2026-12-10): the R290 inventory of the closed cycle
(`refrigerant_charge`, post-processing) for the machines of `MACHINES` at the closed-cycle optimum,
against the IEC 60335-2-40 thresholds (`charge_limits`, `min_room_area`).

- Void fraction: Bhagwat–Ghajar (default, 7d) with Rouhani–Axelsson, Zivi and homogeneous as the spread.
- Parts: plate channels by zone and ports (`PlatePorts`), lines of a packaged unit (`Piping`),
  compressor shell gas and the R290 dissolved in the POE oil (`CompressorCharge`, `OilCharge`:
  10 wt %, 1 L; 5 and 15 % as a sensitivity). Line lengths, shell volume and oil charge are
  assumptions, not data.
- Machines: study plates pinch-only, Longo plates pinch-only and compact (default), each with its
  own correlations and water flow; the optimal brine flow of each (COP1) at Tb 8 / 0 / −5 °C.
- Operating point: charge against the compressor speed (scroll, inverter) at Tb 0 °C, and with 2 K
  subcooling (a critically charged unit floods the condenser end: the extra liquid it holds).

Usage:
    include("examples/charge.jl")
    r290 = ClapeyronRefrigerant("R290")
    res = charge_study(r290; log = stdout); report_charge(res)
    sens = charge_sensitivity(r290); report_sensitivity(sens)
=#
include(joinpath(@__DIR__, "cycle_optimal_flow.jl"))

const CHARGE_TBS = 273.15 .+ (8.0, 0.0, -5.0)
const VOIDS = (BhagwatGhajar(), RouhaniAxelsson(), Zivi(), Homogeneous())

# a machine's keyword arguments to `cycle_system` / `study_cycle_tb`
machine_kw(mc) = (evaporator_phx = mc.plate(mc.ne), condenser_phx = mc.plate(mc.nc), brine_htc = mc.brine_htc,
                  water_htc = mc.water_htc, water_Vs = mc.Vw)

# solve one closed cycle (default guess), nothing if it fails
function charge_solve(S, Tb)
    s = cycle_solve(S, cycle_guess(S, Tb))
    return s.ok ? s.u : nothing
end

# charge with each void model, the parts of the first; volumes of the exchangers [L]
function charge_row(S, u; kw...)
    cs = map(v -> refrigerant_charge(S, u; void = v, kw...), VOIDS)
    c = first(cs)
    return (total = c.total, totals = map(x -> x.total, cs), evaporator = sum(c.evaporator) - c.evaporator.volume,
            condenser = sum(c.condenser) - c.condenser.volume, lines = sum(c.lines), shell = c.compressor.shell,
            oil = c.compressor.oil, Ve = 1e3c.evaporator.volume, Vc = 1e3c.condenser.volume)
end

"""
    charge_study(r; machines = MACHINES, Tbs = CHARGE_TBS, log = devnull) -> Vector

For each machine (a NamedTuple of machines, as `MACHINES`) and `Tb`: the closed-cycle optimum
(COP1) and the charge there. A `map` over the NamedTuple (unrolled: each machine inferred with its
own type; a loop over `pairs` gives an abstract machine, and inference on it did not finish).
"""
charge_study(r; machines = MACHINES, Tbs = CHARGE_TBS, log = devnull) =
    reduce(vcat, collect(map((name, mc) -> charge_machine(r, name, mc, Tbs, log), keys(machines), values(machines))))

function charge_machine(r, name, mc, Tbs, log)
    _log(log, r.name, ": ", name)
    kw = machine_kw(mc)
    res = study_cycle_tb(r; Tbs = Tbs, log = log, kw...)
    out = []
    for c in res                        # `res` is a Vector{Any}: assert the numbers (concrete system below)
        Tb, Vf, COP1 = c.Tb::Float64, c.COP1.Vf::Float64, c.COP1.value::Float64
        S = cycle_system(r; Vf = Vf, Tb = Tb, kw...)
        u = charge_solve(S, Tb)
        u === nothing && (@warn "$name: no cycle at the optimum, Tb = $(Tb - 273.15)"; continue)
        push!(out, (machine = name, ne = mc.ne, nc = mc.nc, Tb = Tb, Vf = Vf, COP1 = COP1, charge_row(S, u)...))
    end
    return out
end

function report_charge(rows; LFL = 0.038)
    lim = charge_limits(; LFL = LFL)
    @printf("IEC 60335-2-40 (LFL %.3f kg/m³): m1 %.0f g, m2 %.0f g; void: %s\n", LFL, 1e3lim.m1, 1e3lim.m2, join(nameof.(typeof.(VOIDS)), " / "))
    @printf("%-14s %5s %5s %5s %6s | %5s %5s | %23s | %5s %5s %5s %5s %5s | %6s\n", "machine", "Tb", "Vf*", "COP1*", "", "Ve L", "Vc L",
            "total g (BG/RA/Z/H)", "evap", "cond", "lines", "shell", "oil", "A_min")
    for x in rows
        @printf("%-14s %5.1f %5.2f %5.3f %6s | %5.2f %5.2f | %5.0f %5.0f %5.0f %5.0f | %5.0f %5.0f %5.0f %5.0f %5.0f | %6.0f\n",
                x.machine, x.Tb - 273.15, x.Vf, x.COP1, "", x.Ve, x.Vc, (1e3 .* x.totals)..., 1e3x.evaporator, 1e3x.condenser,
                1e3x.lines, 1e3x.shell, 1e3x.oil, min_room_area(x.total; LFL = LFL))
    end
    println("A_min: floor area [m²] of an unventilated room for a floor-standing unit (h0 = 0.6 m), Bhagwat–Ghajar total")
end

"""
    charge_sensitivity(r; Tb = 273.15, speeds = (0.3, 0.6, 1.0), Vf = 0.5) -> NamedTuple

Default machine at `Tb`: charge against the scroll speed (brine flow `Vf`), with 2 K subcooling
(nominal speed), and the oil's R290 content 5 / 10 / 15 wt %. One function per point, flat
results: the first version (a `map` of closures returning nested NamedTuples or `nothing`) did not
finish inference.
"""
function charge_sensitivity(r; Tb = 273.15, speeds = (0.3, 0.6, 1.0), Vf = 0.5)
    sc = scroll_model(r)
    speed = [sensitivity_point(r, with_speed(sc, f), Tb, Vf, 0.0, 0.10) for f in speeds]
    sub = sensitivity_point(r, sc, Tb, Vf, 2.0, 0.10)
    oil = [sensitivity_point(r, sc, Tb, Vf, 0.0, w) for w in (0.05, 0.10, 0.15)]
    return (speed = speed, subcooling = sub, nominal = oil[2], oil = oil)
end

# one point: speed, heat output and the charge (Rouhani–Axelsson, oil content w); NaN if no solution
function sensitivity_point(r, sc, Tb, Vf, ΔTsub, w)
    S = cycle_system(r; Vf = Vf, Tb = Tb, compressor_model = sc, ΔTsub = ΔTsub)
    u = charge_solve(S, Tb)
    u === nothing && return (speed = sc.speed, w = w, Q1 = NaN, total = NaN, evaporator = NaN, condenser = NaN, oil = NaN)
    c = refrigerant_charge(S, u; compressor = CompressorCharge(oil = OilCharge(w = w)))
    return (speed = sc.speed, w = w, Q1 = cycle_point(S, u).Q1, total = c.total, evaporator = sum(c.evaporator) - c.evaporator.volume,
            condenser = sum(c.condenser) - c.condenser.volume, oil = c.compressor.oil)
end

function report_sensitivity(s)
    println("speed  Q1 W | total g | evap cond  oil   (Rouhani–Axelsson)")
    for x in s.speed
        @printf("%5.2f %5.0f | %7.0f | %4.0f %4.0f %4.0f\n", x.speed, x.Q1, 1e3x.total, 1e3x.evaporator, 1e3x.condenser, 1e3x.oil)
    end
    @printf("subcooling 2 K (nominal speed): %.0f g against %.0f g (condenser %.0f against %.0f g)\n",
            1e3s.subcooling.total, 1e3s.nominal.total, 1e3s.subcooling.condenser, 1e3s.nominal.condenser)
    for o in s.oil
        @printf("oil %2.0f wt %%: %.0f g (dissolved %.0f g)\n", 100o.w, 1e3o.total, 1e3o.oil)
    end
end
