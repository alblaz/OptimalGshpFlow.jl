#= Expansion valves (heat pump item 6b, user 2026-12-10): the superheat at the evaporator outlet set by
the valve instead of a perfect control at ΔTSUP = 3.5 K, and its effect on the closed-cycle optimum
(optimal brine flow, COP1) of the default machine (`MACHINE`, Longo plates, compact).

Valves (generic, sized for the design duty: 6 kW, dew 0 °C, condensing 40 °C; see the docstrings):
- electronic: `ElectronicValve(r, Q, Te, Tc)`, the duty at 60 % opening, with the load-defined
  superheat reference at heat-pump settings (2 / 3 / 5 K, below the brine evaporator's temperature
  difference) and at high settings (4 / 6 / 10 K, as generic controller defaults);
- thermostatic: `ThermostaticValve(r, Q, Te, Tc)` (static superheat 3 K, rated at 4 K opening
  superheat, bulb-pressure form);
- every valve of the private data (`data_names(:valve)`), a thermostatic one rescaled to the duty.

Usage:
    include("examples/valve.jl")
    r290 = ClapeyronRefrigerant("R290")
    res = valve_study(r290); report_valves(res)
=#
@isdefined(study_cycle_tb) || include(joinpath(@__DIR__, "cycle_optimal_flow.jl"))   # once (part_load_valves.jl)

const VALVE_TBS = 273.15 .+ (8.0, 0.0, -5.0)

# the valve cases: name => (nothing: perfect control at ΔTSUP) or r -> ExpansionValveModel
function valve_cases()
    cases = Pair{String, Any}[
        "perfect control (3.5 K)" => nothing,
        "electronic, high settings (4/6/10 K)" => r -> ElectronicValve(r, DESIGN.Qnom, DESIGN.Te, TCOND; SH_close = 4.0, SH_min = 6.0, SH_max = 10.0),
        "electronic, heat pump (2/3/5 K)" => r -> ElectronicValve(r, DESIGN.Qnom, DESIGN.Te, TCOND),
        "thermostatic (3 + 4 K)" => r -> ThermostaticValve(r, DESIGN.Qnom, DESIGN.Te, TCOND)]
    for n in data_names(:valve)                         # private data only
        push!(cases, "private: $n" => valve_case(load_data(:valve, n)))
    end
    return cases
end
# a case from a loaded valve: a function barrier (`load_data` is not inferred), so that the closure
# holds the concrete valve (a closure over an abstract one made the study's inference not finish)
valve_case(v::ThermostaticValve) = r -> rated_for_duty(r, v)
valve_case(v::ElectronicValve) = r -> v
# a thermostatic valve's characteristic rescaled to rate the design duty
rated_for_duty(r, v::ThermostaticValve) = ThermostaticValve(; k = v.k, p0 = v.p0, b = v.b, SS = v.SS, OS = v.OS,
                                                          scale = thermostatic_scale(r, DESIGN.Qnom, DESIGN.Te, TCOND; valve = v))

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
# each case through `invokelatest`: the cases have different types (a vector of `Any`), and
# inference of the whole study on them did not finish; each case is compiled for its own type
valve_study(r; cases = valve_cases(), Tbs = VALVE_TBS, log = devnull) =
    reduce(vcat, [Base.invokelatest(valve_rows, r, name, v; Tbs = Tbs, log = log) for (name, v) in cases])

function report_valves(rows; reference = first(rows).case)
    @printf("%-32s %5s | %6s %6s %7s %7s | %6s %7s %6s %5s\n", "case", "Tb", "Vf*", "COP1*", "Δ[%]", "ΔTsup", "Te", "T_dew,c", "Q1", "W")
    ref = Dict(x.Tb => x.COP1 for x in rows if x.case == reference)
    for x in sort(rows; by = x -> (-x.Tb, x.case != reference))
        @printf("%-32s %5.1f | %6.3f %6.3f %+7.2f %7.2f | %6.2f %7.2f %6.0f %5.0f %s\n", x.case, x.Tb - 273.15, x.Vf, x.COP1,
                100(x.COP1 / ref[x.Tb] - 1), x.ΔTsup, x.Te - 273.15, x.T_dew - 273.15, x.Q1, x.W, join(x.issues, "; "))
    end
end
