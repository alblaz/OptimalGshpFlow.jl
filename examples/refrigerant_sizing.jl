#= Components sized for the refrigerant (comparison basis (b), user 2026-12-03): R290 (10b), R454C (10c).

The study machine has the exchangers of the model-based sizing (`examples/sizing.jl`: 21 evaporator
plates, pinch 1.5 K; 26 condenser plates, 2 K; plates 0.5 × 0.15 m) and a superheat of `ΔTSUP` =
3.5 K. Here the refrigerant (on its own machine, `refrigerant_design`) gets larger exchangers and
other superheats: the closed-cycle optimum of COP1
(`study_cycle_tb`, same flows, grouted borehole) at the borehole wall temperatures `SIZING_TBS`.
The water flow stays the one of the design (`CONDENSER_DESIGN.Vs`).

Brazed plate exchangers are compact; enlarging one is bounded (user decisions, 2026-12-03):
- refrigerant mass flux per channel G ≥ `G_MIN` = 5 kg/(m² s) at the design point (`design_mass_flow`):
  the lower end of the data of the correlations (Amalfi 2016 database 5.5–610, Longo 2023 R290
  boiling 5–17, Longo 2010 condensation 5.3–27.9 kg/(m² s), J_H curve Re_eq ≈ 700–3500);
- plate length/width ≤ `ASPECT_MAX` = 4.5, the upper end of commercial units (≈ 2.4–4.5).
Since G = m/(n_ch W b), a minimum G fixes n_ch W: beyond the plate count it allows (30 on the
0.15 m plate; 29 for equal channel counts), more area comes only from a longer plate, A ≈ 2ϕ m L/(G_min b). Points below G_MIN at
other operating points (colder ground: lower mass flow) are computed and flagged in the report.

The superheat is a setting of the expansion valve: 2 K is at the low end of what an electronic
valve holds stably, 5 K a thermostatic valve; it is not part of the area.

The mass-flux bound depends on the refrigerant: R454C has twice the mass flow of R290 at the
design point (lower latent heat), so up to 59 plates (`max_plates`) instead of 29.

Usage:
    include("examples/refrigerant_sizing.jl")
    r290 = ClapeyronRefrigerant("R290")
    ev = evaporator_superheat_study(r290); report_sizing(ev)
    cond = condenser_study(r290); report_sizing(cond)
    both = combined_study(r290); report_sizing(both)
    r454c = ClapeyronRefrigerant(["R32", "R1234yf"]; mass_fractions = [0.215, 0.785], name = "R454C")
    x = study_machines(r454c, R454C_MACHINES); report_sizing(x; r = r454c)   # ≈ 2 min per machine
=#
include(joinpath(@__DIR__, "cycle_optimal_flow.jl"))

const G_MIN, ASPECT_MAX = 5.0, 4.5
const SIZING_TBS = 273.15 .+ (8.0, 0.0, -5.0)
const SIZING_PLATES = (21, 25, 29)
const SIZING_LENGTHS = (0.5, 0.6, 0.675)            # plate width 0.15 m: L/W 3.3, 4.0, 4.5
const SIZING_SUPERHEATS = (2.0, 3.5, 5.0)

# refrigerant mass flow at the design point (dew point `DESIGN.Te`, `ΔTSUP`, the machine's displacement)
design_mass_flow(r; design = refrigerant_design(r)) =
    ρ_pT(r, OptimalGshpFlow._p_dew(r, DESIGN.Te), DESIGN.Te + ΔTSUP; phase = :vapor) * design.Vref

# largest odd plate count (equal channel counts) of plate width `W` with G ≥ G_MIN at the design mass flow
function max_plates(r; W = 0.15)
    n_ch = floor(Int, design_mass_flow(r) / (G_MIN * W * 0.002))   # refrigerant channels, b = 2 mm
    return 2n_ch + 1
end

# a plate exchanger within the bounds: G ≥ G_MIN at the design mass flow, L/W ≤ ASPECT_MAX
function compact(phx, m_design)
    return OptimalGshpFlow.channel_mass_flux(phx, m_design) ≥ G_MIN && phx.L / phx.W ≤ ASPECT_MAX + 1e-9
end

# a machine: evaporator and condenser plates (count, length), superheat
machine(ne, Le, nc, Lc, ΔTsup) = (ne = ne, Le = Le, nc = nc, Lc = Lc, ΔTsup = ΔTsup)
const STUDY_MACHINE = machine(EVAPORATOR_PLATES, 0.5, CONDENSER_PLATES, 0.5, ΔTSUP)

# the optimum of COP1 at each Tb for one machine: one row per Tb (concrete: a comprehension), with the
# refrigerant mass flux per channel of both exchangers and the condenser's Re_eq at that optimum
function sizing_rows(r, mc; Tbs = SIZING_TBS, log = devnull)
    _log(log, r.name, ": ", mc)
    ephx, cphx = study_plates(mc.ne; L = mc.Le), study_plates(mc.nc; L = mc.Lc)
    sp = MACHINES.study_pinch                     # study plates: their correlations and water flow (10b, 10c)
    res = study_cycle_tb(r; Tbs = Tbs, evaporator_phx = ephx, condenser_phx = cphx, ΔTsup = mc.ΔTsup, log = log,
                         brine_htc = sp.brine_htc, water_htc = sp.water_htc, water_Vs = sp.Vw)
    rows = [(mc..., A = ephx.A + cphx.A, Tb = c.Tb, Vf = c.COP1.Vf, COP1 = c.COP1.value, at_bound = c.COP1.at_bound,
             Te = c.COP1.row.Te, T_dew = c.COP1.row.T_dew, Q1 = c.COP1.row.Q1, W = c.COP1.row.W, Ppump = c.COP1.row.Ppump,
             m = c.COP1.row.m) for c in res]
    return [(x..., Ge = OptimalGshpFlow.channel_mass_flux(ephx, x.m), Gc = OptimalGshpFlow.channel_mass_flux(cphx, x.m))
            for x in rows]
end

# machines within the bounds (the others are skipped, with a note)
function study_machines(r, machines; log = devnull)
    md = design_mass_flow(r)
    ok = filter(machines) do mc
        c = compact(study_plates(mc.ne; L = mc.Le), md) && compact(study_plates(mc.nc; L = mc.Lc), md)
        c || _log(log, "skipped (G < G_MIN at the design point or L/W > ASPECT_MAX): ", mc)
        c
    end
    return reduce(vcat, [sizing_rows(r, mc; log = log) for mc in ok])
end

"""
    evaporator_superheat_study(r; plates = SIZING_PLATES, lengths = SIZING_LENGTHS, superheats = SIZING_SUPERHEATS)

Optimal COP1 for each evaporator (plate count × plate length) × superheat; condenser of the study.
"""
evaporator_superheat_study(r; plates = SIZING_PLATES, lengths = SIZING_LENGTHS, superheats = SIZING_SUPERHEATS,
                           log = devnull) =
    study_machines(r, [machine(ne, L, CONDENSER_PLATES, 0.5, ΔTsup) for ΔTsup in superheats for L in lengths for ne in plates];
                   log = log)

"""
    condenser_study(r; plates = (26, 29), lengths = SIZING_LENGTHS)

Optimal COP1 for each condenser (plate count × plate length); evaporator and superheat of the study.
"""
condenser_study(r; plates = (CONDENSER_PLATES, 29), lengths = SIZING_LENGTHS, log = devnull) =
    study_machines(r, [machine(EVAPORATOR_PLATES, 0.5, nc, L, ΔTSUP) for L in lengths for nc in plates]; log = log)

"""
    combined_study(r; sizes = ((26, 0.5), (29, 0.5), (29, 0.6), (29, 0.675)), superheats = (2.0, 3.5))

Both exchangers enlarged alike (plate count, plate length), at each superheat.
"""
combined_study(r; sizes = ((26, 0.5), (29, 0.5), (29, 0.6), (29, 0.675)), superheats = (2.0, 3.5), log = devnull) =
    study_machines(r, [machine(n, L, max(n, CONDENSER_PLATES), L, ΔTsup) for ΔTsup in superheats for (n, L) in sizes];
                   log = log)

# R454C (10c): the study machine at both superheats, R290's largest machine (equal area), and up to its
# own bound (59 plates × 0.675 m)
const R454C_MACHINES = [STUDY_MACHINE, machine(21, 0.5, 26, 0.5, 2.0),
    machine(29, 0.675, 29, 0.675, 3.5), machine(29, 0.675, 29, 0.675, 2.0),
    (machine(n, 0.675, CONDENSER_PLATES, 0.5, ΔTSUP) for n in (29, 41, 59))...,
    (machine(EVAPORATOR_PLATES, 0.5, n, 0.675, ΔTSUP) for n in (29, 41, 59))...,
    (machine(n, 0.675, n, 0.675, ΔTsup) for ΔTsup in (3.5, 2.0) for n in (41, 59))...]

# table: COP1* and its change against the study machine at the same Tb (from `rows`, or computed for
# the refrigerant `r`); `*` marks a mass flux below G_MIN at that operating point
function report_sizing(rows; r = ClapeyronRefrigerant(REFRIGERANT))
    is_ref(x) = (x.ne, x.Le, x.nc, x.Lc, x.ΔTsup) == values(STUDY_MACHINE)
    refrows = any(is_ref, rows) ? filter(is_ref, rows) : sizing_rows(r, STUDY_MACHINE)
    refs = Dict(x.Tb => x.COP1 for x in refrows)
    @printf("%5s %3s %5s %3s %5s %5s %5s | %6s %6s %7s | %6s %7s %5s %5s %5s %5s\n", "Tb", "ne", "Le", "nc", "Lc", "ΔTsup",
            "A", "Vf*", "COP1*", "Δ[%]", "Te", "T_dew,c", "Q1", "W", "Ge", "Gc")
    for x in sort(rows; by = x -> (-x.Tb, x.ΔTsup, x.A, x.ne, x.Le))
        ref = get(refs, x.Tb, NaN)
        @printf("%5.1f %3d %5.3f %3d %5.3f %5.1f %5.2f | %6.3f %6.3f %+7.2f | %6.2f %7.2f %5.0f %5.0f %4.1f%s %4.1f%s%s\n",
                x.Tb - 273.15, x.ne, x.Le, x.nc, x.Lc, x.ΔTsup, x.A, x.Vf, x.COP1, 100(x.COP1 / ref - 1), x.Te - 273.15,
                x.T_dew - 273.15, x.Q1, x.W, x.Ge, x.Ge < G_MIN ? "*" : " ", x.Gc, x.Gc < G_MIN ? "*" : " ",
                x.at_bound ? " (flow bound)" : "")
    end
    println("A: evaporator + condenser [m²]; Ge, Gc: refrigerant mass flux per channel [kg/(m² s)], * below G_MIN.")
end
