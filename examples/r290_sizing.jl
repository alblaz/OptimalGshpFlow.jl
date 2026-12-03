#= R290 with components sized for the refrigerant (comparison basis (b), user 2026-12-03).

The study machine has the exchangers of the model-based sizing (`examples/sizing.jl`: 21 evaporator
plates, pinch 1.5 K; 26 condenser plates, 2 K) and a superheat of `ΔTSUP` = 3.5 K. Here R290 gets
larger exchangers and other superheats: the closed-cycle optimum of COP1 (`study_cycle_tb`, same
flows, grouted borehole) for each evaporator plate count × superheat (condenser at 26 plates) and
for each condenser plate count (evaporator 21 plates, 3.5 K), at the borehole wall temperatures
`SIZING_TBS`. The water flow stays the one of the design (`CONDENSER_DESIGN.Vs`).

The superheat is a setting of the expansion valve: 2 K is at the low end of what an electronic
valve holds stably, 5 K a thermostatic valve; it is not part of the area.

Usage:
    include("examples/r290_sizing.jl")
    r290 = ClapeyronRefrigerant("R290")
    ev = evaporator_superheat_study(r290); report_sizing(ev)   # ≈ 15 × 3 flow sweeps
    cond = condenser_study(r290); report_sizing(cond)
=#
include(joinpath(@__DIR__, "cycle_optimal_flow.jl"))

const SIZING_TBS = 273.15 .+ (8.0, 0.0, -5.0)
const SIZING_EVAPORATOR_PLATES = (21, 26, 31, 41, 61)
const SIZING_SUPERHEATS = (2.0, 3.5, 5.0)
const SIZING_CONDENSER_PLATES = (26, 31, 41, 61)

# the optimum of COP1 at each Tb for one machine: one row per Tb (concrete: a comprehension)
function sizing_rows(r, ne, nc, ΔTsup; Tbs = SIZING_TBS, log = devnull)
    _log(log, r.name, ": evaporator ", ne, " plates, condenser ", nc, ", superheat ", ΔTsup, " K")
    res = study_cycle_tb(r; Tbs = Tbs, evaporator_phx = study_plates(ne), condenser_phx = study_plates(nc),
                         ΔTsup = ΔTsup, log = log)
    return [(ne = ne, nc = nc, ΔTsup = ΔTsup, Tb = c.Tb, Vf = c.COP1.Vf, COP1 = c.COP1.value, at_bound = c.COP1.at_bound,
             Te = c.COP1.row.Te, T_dew = c.COP1.row.T_dew, Q1 = c.COP1.row.Q1, W = c.COP1.row.W, Ppump = c.COP1.row.Ppump)
            for c in res]
end

"""
    evaporator_superheat_study(r; plates = SIZING_EVAPORATOR_PLATES, superheats = SIZING_SUPERHEATS,
                               nc = CONDENSER_PLATES, log = devnull) -> Vector

Optimal COP1 of the closed cycle for each evaporator plate count × superheat (condenser `nc` plates).
"""
function evaporator_superheat_study(r; plates = SIZING_EVAPORATOR_PLATES, superheats = SIZING_SUPERHEATS,
                                    nc = CONDENSER_PLATES, log = devnull)
    return reduce(vcat, [sizing_rows(r, ne, nc, ΔTsup; log = log) for ΔTsup in superheats for ne in plates])
end

"""
    condenser_study(r; plates = SIZING_CONDENSER_PLATES, ne = EVAPORATOR_PLATES, ΔTsup = ΔTSUP, log = devnull) -> Vector

Optimal COP1 of the closed cycle for each condenser plate count (evaporator `ne` plates).
"""
condenser_study(r; plates = SIZING_CONDENSER_PLATES, ne = EVAPORATOR_PLATES, ΔTsup = ΔTSUP, log = devnull) =
    reduce(vcat, [sizing_rows(r, ne, nc, ΔTsup; log = log) for nc in plates])

# table: COP1* and its change against the study machine (21 / 26 plates, 3.5 K) at the same Tb
function report_sizing(rows)
    ref(x) = findfirst(y -> y.Tb ≈ x.Tb && y.ne == EVAPORATOR_PLATES && y.nc == CONDENSER_PLATES && y.ΔTsup == ΔTSUP, rows)
    @printf("%6s %4s %4s %5s | %6s %6s %7s | %6s %7s %6s %6s %5s\n", "Tb", "ne", "nc", "ΔTsup", "Vf*", "COP1*", "Δ[%]",
            "Te", "T_dew,c", "Q1", "W", "Pp")
    for x in sort(rows; by = x -> (-x.Tb, x.ΔTsup, x.ne, x.nc))
        i = ref(x)
        d = i === nothing ? NaN : 100(x.COP1 / rows[i].COP1 - 1)
        @printf("%6.1f %4d %4d %5.1f | %6.3f %6.3f %+7.2f | %6.2f %7.2f %6.0f %6.0f %5.0f%s\n", x.Tb - 273.15, x.ne, x.nc,
                x.ΔTsup, x.Vf, x.COP1, d, x.Te - 273.15, x.T_dew - 273.15, x.Q1, x.W, x.Ppump, x.at_bound ? " (bound)" : "")
    end
end
