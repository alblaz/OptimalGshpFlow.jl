#= Effects of the parts of the heat pump model, one at a time (step 11b, user 2026-12-09).

A baseline machine and a set of single changes, each switched on alone and then all together; for
each the closed-cycle optimum (`study_cycle_tb`: optimal brine flow, COP1) at the borehole wall
temperatures `EFFECT_TBS`. The settings of a run are one NamedTuple (`BASELINE`):
- `compressor`: `ConstantEfficiency(ηIS)` (ηis 0.70, ξ 0.07) or `scroll_model(r)` (11a);
- `ΔTsub`: condenser subcooling [K] (0: saturated liquid); an input, in a machine it follows from
  the refrigerant charge;
- `water`: the water (condenser) inlet temperature: `TW_IN` (30 °C), or a heating curve through the
  season line, `SeasonHeatingCurve()`.

System boundary (user, 2026-12-09: focus on the heat pump and borehole): the building enters only
through the water inlet temperature of the condenser, a fixed node of the cycle. The heating curve is
a control law outside the heat pump model that sets it; a building model (e.g. a Modelica Buildings
FMU) could replace it at the same interface (water inlet in, heat output and outlet temperature
out). Full load at a fixed water flow: matching the heat output to the building load (on/off,
inverter) is not modelled (step 6 of the heat pump list).

Usage:
    include("examples/effects.jl")
    r290 = ClapeyronRefrigerant("R290")
    res = effects_study(r290); report_effects(res)
=#
include(joinpath(@__DIR__, "cycle_optimal_flow.jl"))

"""
    HeatingCurve(; TSup_nominal = 308.15, TRet_nominal = 303.15, TRoo = 293.15, TOut_nominal = 255.15,
                 dTOutHeaBal = 3.0, m = 1.0)

Supply and return temperature of the heating system from the outdoor temperature, as Modelica
Buildings' `Buildings.Controls.SetPoints.SupplyReturnTemperatureReset`: relative load
`q = max(0, (TRoo − dTOutHeaBal − TOut)/(TRoo − dTOutHeaBal − TOut_nominal))`, supply
`TRoo + ((TSup_nominal + TRet_nominal)/2 − TRoo) q^(1/m) + (TSup_nominal − TRet_nominal) q/2`, return
`supply − (TSup_nominal − TRet_nominal) q`. Defaults: floor heating (m = 1), 35/30 °C at the design
outdoor temperature −18 °C (Stockholm), no heating above 17 °C. `hc(TOut)` → `(; TSup, TRet, q)`.
"""
Base.@kwdef struct HeatingCurve
    TSup_nominal::Float64 = 273.15 + 35
    TRet_nominal::Float64 = 273.15 + 30
    TRoo::Float64 = 273.15 + 20
    TOut_nominal::Float64 = 273.15 - 18
    dTOutHeaBal::Float64 = 3.0
    m::Float64 = 1.0
end
function (hc::HeatingCurve)(TOut)
    q = max(0.0, (hc.TRoo - hc.dTOutHeaBal - TOut) / (hc.TRoo - hc.dTOutHeaBal - hc.TOut_nominal))
    TSup = hc.TRoo + ((hc.TSup_nominal + hc.TRet_nominal) / 2 - hc.TRoo) * q^(1 / hc.m) + (hc.TSup_nominal - hc.TRet_nominal) * q / 2
    return (TSup = TSup, TRet = TSup - (hc.TSup_nominal - hc.TRet_nominal) * q, q = q)
end

"""
    SeasonHeatingCurve(; curve = HeatingCurve(), Tb_warm = 281.15, TOut_warm = 283.15,
                       Tb_cold = 268.15, TOut_cold = 255.15)

Water inlet temperature as a function of the borehole wall temperature: the outdoor temperature from
a season line, linear in Tb from (`Tb_warm`, `TOut_warm`) (autumn: 8 °C ↔ +10 °C) to (`Tb_cold`,
`TOut_cold`) (late winter, design day: −5 °C ↔ −18 °C; the borehole lags the weather, as in the ILS
season of `season_ils.jl`), then the return temperature of the heating curve. `f(Tb)` → K.
"""
Base.@kwdef struct SeasonHeatingCurve
    curve::HeatingCurve = HeatingCurve()
    Tb_warm::Float64 = 273.15 + 8
    TOut_warm::Float64 = 273.15 + 10
    Tb_cold::Float64 = 273.15 - 5
    TOut_cold::Float64 = 273.15 - 18
end
outdoor_temperature(s::SeasonHeatingCurve, Tb) =
    s.TOut_cold + (s.TOut_warm - s.TOut_cold) * (Tb - s.Tb_cold) / (s.Tb_warm - s.Tb_cold)
(s::SeasonHeatingCurve)(Tb) = s.curve(outdoor_temperature(s, Tb)).TRet

const EFFECT_TBS = 273.15 .+ (8.0, 0.0, -5.0)

# the settings of a run; `BASELINE`: the study machine as in 10a (constant efficiency, saturated
# liquid, water in at 30 °C)
settings(; compressor = ConstantEfficiency(ηIS), ΔTsub = 0.0, water = TW_IN) =
    (compressor = compressor, ΔTsub = float(ΔTsub), water = water)
const BASELINE = settings()

"""
    effect_cases(r) -> Vector{Pair{String, NamedTuple}}

The baseline, each change alone, and all changes together: scroll compressor, subcooling 2 and
5 K, heating curve through the season line.
"""
function effect_cases(r)
    sc = scroll_model(r)
    return ["baseline" => BASELINE,
            "scroll compressor" => settings(compressor = sc),
            "subcooling 2 K" => settings(ΔTsub = 2.0),
            "subcooling 5 K" => settings(ΔTsub = 5.0),
            "heating curve" => settings(water = SeasonHeatingCurve()),
            "all (scroll, 2 K, heating curve)" => settings(compressor = sc, ΔTsub = 2.0, water = SeasonHeatingCurve())]
end

# one case: the optimum at each Tb (rows of a comprehension: concrete)
function effect_rows(r, name, st; Tbs = EFFECT_TBS, log = devnull)
    _log(log, r.name, ": ", name)
    res = study_cycle_tb(r; Tbs = Tbs, Tw_in = st.water, compressor_model = st.compressor, ΔTsub = st.ΔTsub, log = log)
    return [(case = name, Tb = c.Tb, Tw_in = water_inlet(st.water, c.Tb), Vf = c.COP1.Vf, COP1 = c.COP1.value,
             Te = c.COP1.row.Te, T_dew = c.COP1.row.T_dew, Q1 = c.COP1.row.Q1, W = c.COP1.row.W) for c in res]
end

"""
    effects_study(r; cases = effect_cases(r), Tbs = EFFECT_TBS, log = devnull) -> Vector

The closed-cycle optimum for each case (`name => settings`) at each borehole wall temperature.
"""
effects_study(r; cases = effect_cases(r), Tbs = EFFECT_TBS, log = devnull) =
    reduce(vcat, [effect_rows(r, name, st; Tbs = Tbs, log = log) for (name, st) in cases])

function report_effects(rows; baseline = "baseline")
    @printf("%-34s %5s | %6s %6s %6s %7s | %6s %7s %6s %5s\n", "case", "Tb", "Tw_in", "Vf*", "COP1*", "Δ[%]", "Te", "T_dew,c",
            "Q1", "W")
    for x in sort(rows; by = x -> (-x.Tb))
        i = findfirst(y -> y.case == baseline && y.Tb ≈ x.Tb, rows)
        @printf("%-34s %5.1f | %6.2f %6.3f %6.3f %+7.2f | %6.2f %7.2f %6.0f %5.0f\n", x.case, x.Tb - 273.15, x.Tw_in - 273.15,
                x.Vf, x.COP1, 100(x.COP1 / rows[i].COP1 - 1), x.Te - 273.15, x.T_dew - 273.15, x.Q1, x.W)
    end
end
