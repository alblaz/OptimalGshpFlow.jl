#= Expansion valves (heat pump item 6b, user 2026-12-10): the superheat at the evaporator outlet set by
the valve instead of a perfect control at ΔTSUP = 3.5 K, and its effect on the closed-cycle optimum
(optimal brine flow, COP1) of the default machine (`MACHINE`, Longo plates, compact).

Valves (catalog data, see the library docstrings):
- electronic: Danfoss ETS 6-18 (R290 fully open ≈ 10–11 kW: the 6 kW design at ≈ 55 % opening) with
  the load-defined superheat reference of the Danfoss EKD 316: factory settings (4 K closed, 6 K at
  10 %, 10 K fully open) and heat-pump settings (2 / 3 / 5 K: below the brine evaporator's temperature
  difference, as the EKD manual asks; Danfoss warns against references below 2–4 K);
- thermostatic: Danfoss TD 1 characteristic (static superheat 3 K, rated at 4 K opening superheat,
  bulb-pressure form fitted to the R290 table), scaled to rate the design duty (6 kW, dew 0 °C,
  condensing 40 °C).

Usage:
    include("examples/valve.jl")
    r290 = ClapeyronRefrigerant("R290")
    res = valve_study(r290); report_valves(res)
=#
@isdefined(study_cycle_tb) || include(joinpath(@__DIR__, "cycle_optimal_flow.jl"))   # once (part_load_valves.jl)

const VALVE_TBS = 273.15 .+ (8.0, 0.0, -5.0)

# the valve cases: name => (nothing: perfect control at ΔTSUP) or r -> ExpansionValveModel
valve_cases() = [
    "perfect control (3.5 K)" => nothing,
    "electronic, factory (4/6/10 K)" => r -> ElectronicValve(),
    "electronic, heat pump (2/3/5 K)" => r -> ElectronicValve(SH_close = 2.0, SH_min = 3.0, SH_max = 5.0),
    "thermostatic (3 + 4 K)" => r -> ThermostaticValve(scale = thermostatic_scale(r, DESIGN.Qnom, DESIGN.Te, TCOND)),
]

# one case: the optimum at each Tb (rows of a comprehension: concrete)
function valve_rows(r, name, valve; Tbs = VALVE_TBS, log = devnull)
    _log(log, r.name, ": ", name)
    # the superheat approaching the brine inlet is the valve's doing, not an invalid point
    res = study_cycle_tb(r; Tbs = Tbs, valve = valve, log = log, ignore = ("superheat pinch",))
    return [(case = name, Tb = c.Tb, Vf = c.COP1.Vf, COP1 = c.COP1.value, ΔTsup = c.COP1.row.ΔTsup, Te = c.COP1.row.Te,
             T_dew = c.COP1.row.T_dew, Q1 = c.COP1.row.Q1, W = c.COP1.row.W, issues = c.COP1.row.issues) for c in res]
end

"""
    valve_study(r; cases = valve_cases(), Tbs = VALVE_TBS, log = devnull) -> Vector

The closed-cycle optimum for each valve case at each borehole wall temperature.
"""
valve_study(r; cases = valve_cases(), Tbs = VALVE_TBS, log = devnull) =
    reduce(vcat, [valve_rows(r, name, v; Tbs = Tbs, log = log) for (name, v) in cases])

function report_valves(rows; reference = first(rows).case)
    @printf("%-32s %5s | %6s %6s %7s %7s | %6s %7s %6s %5s\n", "case", "Tb", "Vf*", "COP1*", "Δ[%]", "ΔTsup", "Te", "T_dew,c", "Q1", "W")
    ref = Dict(x.Tb => x.COP1 for x in rows if x.case == reference)
    for x in sort(rows; by = x -> (-x.Tb, x.case != reference))
        @printf("%-32s %5.1f | %6.3f %6.3f %+7.2f %7.2f | %6.2f %7.2f %6.0f %5.0f %s\n", x.case, x.Tb - 273.15, x.Vf, x.COP1,
                100(x.COP1 / ref[x.Tb] - 1), x.ΔTsup, x.Te - 273.15, x.T_dew - 273.15, x.Q1, x.W, join(x.issues, "; "))
    end
end
