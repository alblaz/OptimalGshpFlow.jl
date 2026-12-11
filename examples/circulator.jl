#= Brine circulator from catalog data (user 2026-12-11): the brine pump's electric power from the
performance curves of a speed-controlled circulator of the class built into ground-source heat
pumps, with its speed range, instead of a constant wire-to-water efficiency (ηPUMP = 0.3).

- Pump: `GenericCirculator()` (no manufacturer data: affinity laws, efficiency from the EU
  Ecodesign EEI, 0.23); also every circulator of the private data (`data_names(:circulator)`, see
  `data_dir`), when present. Duty points outside a pump's speed range are invalid ("brine pump
  below/above its minimum/maximum speed").
- (a) `circulator_tb`: closed-cycle optimum at Tb 8 / 0 / −5 °C (nominal operation), each pump.
- (b) `circulator_part_load`: the season of part_load.jl with the flow grid extended below 0.3
  (`PUMP_FLOWS`), the constant efficiency, the generic pump and the private ones.

Usage:
    include("examples/circulator.jl")
    r290 = ClapeyronRefrigerant("R290")
    tb = circulator_tb(r290); report_circulator_tb(tb)      # + the catalog pump with the private data
    pl = circulator_part_load(r290; log = stdout); report_circulator_part_load(pl)
=#
include(joinpath(@__DIR__, "part_load.jl"))

const GENERIC_PUMP = GenericCirculator()
# catalog pumps only from the private data (none when absent)
const CATALOG_PUMPS = Pair{String, CatalogCirculator{Float64}}[n => load_data(:circulator, n) for n in data_names(:circulator)]
const PUMP_FLOWS = [0.15:0.05:0.5; 0.6:0.1:1.2]
const PUMP_TBS = 273.15 .+ (8.0, 0.0, -5.0)

# one pump in the Tb study: the optimum (COP1) at each Tb, its brine pump power and setting
function tb_pump_case(r, name, pump; Tbs = PUMP_TBS)
    res = study_cycle_tb(r; Tbs = Tbs, pump = pump)
    return [(case = name, Tb = c.Tb::Float64, Vf = c.COP1.Vf::Float64, COP1 = c.COP1.value::Float64,
             Pbrine = c.COP1.row.Pbrine::Float64, setting = c.COP1.row.pump_setting::Float64,
             at_bound = c.COP1.at_bound) for c in res]
end
circulator_tb(r; Tbs = PUMP_TBS) =
    reduce(vcat, [[tb_pump_case(r, "η 0.3", BRINE_PUMP; Tbs = Tbs), tb_pump_case(r, "generic EEI 0.23", GENERIC_PUMP; Tbs = Tbs)];
                  [tb_pump_case(r, name, p; Tbs = Tbs) for (name, p) in CATALOG_PUMPS]])

function report_circulator_tb(rows)
    @printf("%-14s %5s | %5s %6s %6s %7s\n", "pump", "Tb", "Vf*", "COP1*", "P_b W", "setting")
    for x in sort(rows; by = x -> (-x.Tb, x.case))
        @printf("%-14s %5.1f | %5.2f %6.3f %6.1f %7.2f %s\n", x.case, x.Tb - 273.15, x.Vf, x.COP1, x.Pbrine, x.setting,
                x.at_bound ? "(at the end of the flows)" : "")
    end
end

"""
    circulator_part_load(r; log = devnull) -> Vector

The season of part_load.jl (inverter and on/off): constant efficiency on `PART_FLOWS` (the
studies so far), constant efficiency and the catalog pump on `PUMP_FLOWS`; the demand of the first.
One season per call of `part_load_season` (each < 30 min).
"""
function circulator_part_load(r; log = devnull, bins = read_bins(), modes = (:inverter, :onoff))
    _log(log, r.name, ": η 0.3, flows ≥ 0.3")
    p0 = part_load_season(r; bins = bins, modes = modes, log = log)
    _log(log, r.name, ": η 0.3, flows ≥ 0.15")
    p1 = part_load_season(r; bins = bins, modes = modes, flows = PUMP_FLOWS, Qd = p0.Qd, log = log)
    _log(log, r.name, ": generic EEI 0.23, flows ≥ 0.15")
    p2 = part_load_season(r; bins = bins, modes = modes, flows = PUMP_FLOWS, pump = GENERIC_PUMP, Qd = p0.Qd, log = log)
    out = Pair{String, Any}["η 0.3, flows ≥ 0.3" => p0, "η 0.3, flows ≥ 0.15" => p1, "generic EEI 0.23" => p2]
    for (name, p) in CATALOG_PUMPS                  # private data only
        _log(log, r.name, ": ", name, ", flows ≥ 0.15")
        push!(out, name => part_load_season(r; bins = bins, modes = modes, flows = PUMP_FLOWS, pump = p, Qd = p0.Qd, log = log))
    end
    return out
end

function report_circulator_part_load(res; every = 4)
    @printf("%-22s %-9s %6s %7s | %6s %6s\n", "case", "mode", "SCOP", "Δ[%]", "E kWh", "pumps")
    ref = Dict(m => _season_scop(ops) for (m, ops) in last(first(res)).modes)
    for (name, pl) in res, (mode, ops) in pl.modes
        @printf("%-22s %-9s %6.3f %+7.2f | %6.0f %6.0f\n", name, mode, _season_scop(ops), 100(_season_scop(ops) / ref[mode] - 1),
                sum(o.E * o.hours for o in ops) / 1e3, sum(o.Ep * o.hours for o in ops) / 1e3)
    end
    println("\noptimal brine flow Vf* per bin (inverter | on/off):")
    names = first.(res)
    @printf("%6s | %s\n", "TOut", join(rpad.(names, 22), " "))
    T = sort(unique(round(Int, o.TOut - 273.15) for (_, pl) in res for (_, ops) in pl.modes for o in ops))
    for t in T
        t % every == 0 || continue
        cells = map(res) do (_, pl)
            v = [only([o.Vf for o in ops if round(Int, o.TOut - 273.15) == t]) for (_, ops) in pl.modes if any(o -> round(Int, o.TOut - 273.15) == t, ops)]
            join((@sprintf("%.2f", x) for x in v), " | ")
        end
        @printf("%6d | %s\n", t, join(rpad.(cells, 22), " "))
    end
end
_season_scop(ops) = sum(o.Q * o.hours for o in ops) / sum(o.E * o.hours for o in ops)
