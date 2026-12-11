#= Charge as an input (heat pump item 7b, user 2026-12-10): a critically charged unit (no receiver)
whose condenser subcooling follows from the refrigerant charge, or lets flash gas through when the
charge is short.

- Design charge: the installer's way, charged to a 3 K subcooling at the rating point B0/W35
  (borehole wall 0 °C, water 30 → 35 °C at the design water flow, nominal scroll speed, design
  brine flow): `design_charge` (fixed-subcooling cycle, then `refrigerant_charge`).
- (a) `charge_tb_study`: the closed-cycle optimum at Tb 8 / 0 / −5 °C, saturated liquid (the
  studies so far), a fixed 3 K, and the design charge (Bhagwat–Ghajar; homogeneous with its own
  design charge, to bracket the void model).
- (b) `charge_curve`: COP1 against the charge at the rating point (0.6 … 1.6 × the design charge).
- (c) `charge_part_load`: the season of `part_load.jl` (inverter and on/off) with the design charge,
  against a fixed 3 K and saturated liquid.
Flash gas at the condenser outlet is accepted (`CHARGE_IGNORE`): a short charge, not an invalid point.
7d: the void models of `charge_voids()` (Bhagwat–Ghajar, the default, and its plate variant;
Rouhani–Axelsson upward as in 7b and with the flow direction; falling film; homogeneous). Run each
season as its own top-level call (`part_load_season(r; charge = design_charge(r; void).M, void,
ignore = CHARGE_IGNORE, Qd)`): inside a function or a `do` block, inference of the season with the
charge keywords did not finish (Julia 1.13).

Usage:
    include("examples/charge_input.jl")
    r290 = ClapeyronRefrigerant("R290")
    d = design_charge(r290)
    tb = charge_tb_study(r290); report_charge_tb(tb)
    cc = charge_curve(r290); report_charge_curve(cc)
    pl = charge_part_load(r290; log = stdout); report_charge_part_load(pl)
=#
include(joinpath(@__DIR__, "part_load.jl"))

const RATING = (Tb = 273.15, Tw_in = TW_IN)            # B0/W35
const SUBCOOLING_TARGET = 3.0
const CHARGE_IGNORE = ("condenser outlet two-phase",)

"""
    design_charge(r; ΔTsub = SUBCOOLING_TARGET, void = BhagwatGhajar(), Vf = 1.0) -> NamedTuple

The charge [kg] that gives `ΔTsub` at the rating point (nominal-speed scroll, brine flow `Vf` ×
design), with the void model `void`; the cycle's COP1 and heat output there.
"""
function design_charge(r; ΔTsub = SUBCOOLING_TARGET, void = BhagwatGhajar(), Vf = 1.0)
    S = cycle_system(r; Vf = Vf, Tb = RATING.Tb, Tw_in = RATING.Tw_in, compressor_model = scroll_model(r), ΔTsub = ΔTsub)
    s = cycle_solve(S, cycle_guess(S, RATING.Tb))
    s.ok || error("design_charge: no cycle at the rating point")
    c = cycle_point(S, s.u)
    return (M = refrigerant_charge(S, s.u; void = void).total, COP1 = c.COP1, Q1 = c.Q1)
end

# one case of the Tb study: the closed-cycle optimum (COP1) at each Tb, the scroll at nominal speed
function tb_case(r, name; Tbs = CHARGE_TBS_IN, kw...)
    res = study_cycle_tb(r; Tbs = Tbs, compressor_model = scroll_model(r), ignore = CHARGE_IGNORE, kw...)
    return [(case = name, Tb = c.Tb::Float64, Vf = c.COP1.Vf::Float64, COP1 = c.COP1.value::Float64,
             ΔTsub = c.COP1.row.ΔTsub::Float64, x_out = c.COP1.row.x_out::Float64, Te = c.COP1.row.Te::Float64,
             T_dew = c.COP1.row.T_dew::Float64, Q1 = c.COP1.row.Q1::Float64) for c in res]
end
const CHARGE_TBS_IN = 273.15 .+ (8.0, 0.0, -5.0)

"""
    charge_tb_study(r; Tbs = CHARGE_TBS_IN) -> Vector

Optimum at each `Tb`: saturated liquid, a fixed 3 K, the design charge (Bhagwat–Ghajar), and the
homogeneous model's own design charge. One call per case (concrete keyword types).
"""
function charge_tb_study(r; Tbs = CHARGE_TBS_IN)
    dR, dH = design_charge(r), design_charge(r; void = Homogeneous())
    return [tb_case(r, "saturated (ΔTsub 0)"; Tbs = Tbs);
            tb_case(r, "fixed ΔTsub 3 K"; Tbs = Tbs, ΔTsub = SUBCOOLING_TARGET);
            tb_case(r, "charge $(round(Int, 1e3dR.M)) g (BG)"; Tbs = Tbs, charge = dR.M);
            tb_case(r, "charge $(round(Int, 1e3dH.M)) g (homogeneous)"; Tbs = Tbs, charge = dH.M, void = Homogeneous())]
end

function report_charge_tb(rows)
    @printf("%-28s %5s | %5s %6s %6s %6s | %6s %6s %6s\n", "case", "Tb", "Vf*", "COP1*", "Δ[%]", "Q1", "ΔTsub", "x_out", "T_dew")
    ref = Dict(x.Tb => x.COP1 for x in rows if x.case == first(rows).case)
    for x in sort(rows; by = x -> -x.Tb)
        @printf("%-28s %5.1f | %5.2f %6.3f %+6.2f %6.0f | %6.2f %6.3f %6.2f\n", x.case, x.Tb - 273.15, x.Vf, x.COP1,
                100(x.COP1 / ref[x.Tb] - 1), x.Q1, max(x.ΔTsub, 0.0), x.x_out, x.T_dew - 273.15)
    end
end

"""
    charge_curve(r; factors = 0.6:0.1:1.6, void = BhagwatGhajar()) -> Vector

COP1 against the charge (`factors` × the design charge) at the rating point, design brine flow,
nominal speed; warm start from the design charge outwards.
"""
function charge_curve(r; factors = 0.6:0.1:1.6, void = BhagwatGhajar())
    d = design_charge(r; void = void)
    sc = scroll_model(r)
    S1 = curve_system(r, sc, void, d.M)
    s1 = cycle_solve(S1, cycle_guess(S1, RATING.Tb))
    s1.ok || error("charge_curve: no cycle at the design charge")
    rows = []
    for fs in (sort(filter(≤(1), collect(factors)); rev = true), sort(filter(>(1), collect(factors))))
        u = s1.u
        for f in fs
            p = curve_point(r, sc, void, f, d.M, u)
            p === nothing && (@warn "charge_curve: no cycle at $f × the design charge"; break)
            push!(rows, p); u = p.u
        end
    end
    return (design = d, rows = sort(rows; by = x -> x.f))
end
curve_system(r, sc, void, M) = cycle_system(r; Vf = 1.0, Tb = RATING.Tb, Tw_in = RATING.Tw_in, compressor_model = sc, charge = M, void = void)
function curve_point(r, sc, void, f, M, u)
    S = curve_system(r, sc, void, f * M)
    s = cycle_solve(S, u)
    s.ok || return nothing
    c = cycle_point(S, s.u)
    return (f = f, M = f * M, u = s.u, COP1 = c.COP1, Q1 = c.Q1, ΔTsub = c.ΔTsub, x_out = c.x_out, T_dew = c.T_dew, Te = c.Te,
            issues = c.issues)
end

function report_charge_curve(cc)
    @printf("design charge %.0f g (3 K at B0/W35), COP1 %.3f\n", 1e3cc.design.M, cc.design.COP1)
    @printf("%5s %6s | %6s %6s %6s | %6s %6s %6s %6s\n", "f", "M g", "COP1", "Δ[%]", "Q1", "ΔTsub", "x_out", "T_dew", "Te")
    for x in cc.rows
        @printf("%5.2f %6.0f | %6.3f %+6.2f %6.0f | %6.2f %6.3f %6.2f %6.2f %s\n", x.f, 1e3x.M, x.COP1, 100(x.COP1 / cc.design.COP1 - 1),
                x.Q1, max(x.ΔTsub, 0.0), x.x_out, x.T_dew - 273.15, x.Te - 273.15, join(x.issues, "; "))
    end
end

"""
    charge_part_load(r; log = devnull) -> Vector

The season (`part_load_season`, inverter and on/off) with saturated liquid, a fixed 3 K, and the
design charge per void model (`charge_voids`); the demand of the saturated case for all.
"""
# the void models of the season (7d): the upward drift model of 7b, the drift with the flow direction
# (down-flow condenser), the falling film (gravity, never below homogeneous), homogeneous, Bhagwat–Ghajar
charge_voids() = Pair{String, Any}["Bhagwat–Ghajar" => BhagwatGhajar(), "BG, plate Re_t 200" => BhagwatGhajar(Re_t = 200),
                                   "RA, upward (7b)" => RouhaniAxelsson(), "RA, flow direction" => RouhaniAxelsson(directional = true),
                                   "falling film + RA up" => FallingFilm(), "homogeneous" => Homogeneous()]

function charge_part_load(r; log = devnull, bins = read_bins(), modes = (:inverter, :onoff), voids = charge_voids())
    _log(log, r.name, ": saturated")
    p0 = part_load_season(r; bins = bins, modes = modes, log = log)
    _log(log, r.name, ": fixed 3 K")
    p3 = part_load_season(r; bins = bins, modes = modes, ΔTsub = SUBCOOLING_TARGET, Qd = p0.Qd, log = log)
    out = Pair{String, Any}["saturated (ΔTsub 0)" => p0, "fixed ΔTsub 3 K" => p3]
    for (name, void) in voids          # each through invokelatest: the void models are of different types
        d = Base.invokelatest(design_charge, r; void = void)
        _log(log, r.name, ": charge ", round(Int, 1e3d.M), " g, ", name)
        pl = Base.invokelatest(part_load_season, r; bins = bins, modes = modes, charge = d.M, void = void, ignore = CHARGE_IGNORE,
                               Qd = p0.Qd, log = log)
        push!(out, "$(round(Int, 1e3d.M)) g, $name" => pl)
    end
    return out
end

function report_charge_part_load(res)
    @printf("%-34s %-9s %6s %7s | %6s | %7s %8s\n", "case", "mode", "SCOP", "Δ[%]", "E kWh", "flash h", "ΔTsub h̄")
    ref = Dict(m => _scop(ops) for (m, ops) in last(first(res)).modes)
    for (name, pl) in res, (mode, ops) in pl.modes
        on = [o for o in ops if o.Q > 0 && isfinite(o.ΔTsub)]
        hrs = sum(o.run * o.hours for o in on)
        flash = sum(o.run * o.hours for o in on if o.ΔTsub < -1e-3; init = 0.0)
        sub = sum(max(o.ΔTsub, 0.0) * o.run * o.hours for o in on) / hrs
        E = sum(o.E * o.hours for o in ops)
        @printf("%-34s %-9s %6.3f %+7.2f | %6.0f | %7.0f %8.2f\n", name, mode, _scop(ops), 100(_scop(ops) / ref[mode] - 1),
                E / 1e3, flash, sub)
    end
end
_scop(ops) = sum(o.Q * o.hours for o in ops) / sum(o.E * o.hours for o in ops)
