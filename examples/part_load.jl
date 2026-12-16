#= Part load and control (heat pump item 4, step 11c, user 2026-12-09): inverter vs on/off over a
Stockholm heating season, with the optimal brine flow at each operating point.

- Climate: hours per 1 K bin of the outdoor temperature, Stockholm-Observatoriekullen (SMHI
  98230), 2006–2025, T ≤ 16 °C (`examples/data/stockholm_bins.csv`).
- Each bin: the heating curve (`HeatingCurve`, `examples/effects.jl`) gives the relative load q and
  the water inlet (return) temperature; the season line gives the borehole wall temperature Tb
  (inverse of `SeasonHeatingCurve`, Tb clamped to −5…9 °C). Heat demand `q Q_design`, with `Q_design`
  the heat output of the machine at the design day (−18 °C, Tb −5 °C, water in 30 °C, nominal speed,
  design brine flow).
- Inverter: the scroll speed (`with_speed`) that delivers the demand, Newton on Q1(speed) (Q1 ≈
  proportional to the speed), within `SPEED_RANGE`; below the minimum it cycles at the minimum speed
  (run fraction), above the maximum an electric backup heater (COP 1) covers the rest.
- On/off: nominal speed, run fraction = demand / Q1; backup heater above full capacity.
- Brine flow: the best of `PART_FLOWS` for each bin and mode (energy per delivered heat). Pumps run
  with the compressor. No standby or crankcase heater (steady state). Cycling losses: `season_scop(ops;
  Cd)` (EN 14825's degradation coefficient in the bins where the machine cycles; none by default).
SCOP = heat demand / (compressor + pumps + backup) over the season; pumps: brine (borehole and
evaporator) and the condenser water side (`cycle_point`).

Usage:
    include("examples/part_load.jl")
    r290 = ClapeyronRefrigerant("R290")
    pl = part_load_season(r290); report_part_load(pl)
=#
include(joinpath(@__DIR__, "effects.jl"))

const SPEED_RANGE = (0.3, 1.2)
const PART_FLOWS = 0.3:0.1:1.4
const DRIVE_EFFICIENCY = 0.97          # frequency converter of the inverter compressor

function read_bins(path = joinpath(@__DIR__, "data", "stockholm_bins.csv"))
    rows = [split(l, ',') for l in eachline(path) if !startswith(l, '#') && !startswith(l, 'T')]
    return [(TOut = 273.15 + parse(Float64, a), hours = parse(Float64, b)) for (a, b) in rows]
end

# borehole wall temperature of the season line at the outdoor temperature (inverse of SeasonHeatingCurve)
function season_Tb(s::SeasonHeatingCurve, TOut; Tb_max = 273.15 + 9)
    Tb = s.Tb_cold + (TOut - s.TOut_cold) * (s.Tb_warm - s.Tb_cold) / (s.TOut_warm - s.TOut_cold)
    return clamp(Tb, s.Tb_cold, Tb_max)
end

# a diverging iterate can throw inside the property code (e.g. a negative base to a fractional power):
# a failed solve, as a non-converged one
function safe_solve(S, u0)
    try
        return cycle_solve(S, u0)
    catch e
        e isa InterruptException && rethrow()
        return (ok = false, u = u0, iterations = 0)
    end
end

# one closed-cycle point; warm start from `u0` (same system size), else the default guess
# `opts = (valve, ignore)`: as in `cycle_system` and `optimum` (examples/valve.jl); positional, not
# forwarded keywords: keyword splats nest the valve closure in `Pairs` types and inference of
# `bin_operation` did not finish (Julia 1.13)
const NO_VALVE = (valve = nothing, ignore = (), charge = nothing, ΔTsub = 0.0, void = BhagwatGhajar(), pump = BRINE_PUMP)
function part_point(r, sc, Tb, Tw_in, Vf, u0, opts = NO_VALVE)
    try
        return _part_point(r, sc, Tb, Tw_in, Vf, u0, opts.valve, opts.ignore, opts.charge, opts.ΔTsub, opts.void, opts.pump)
    catch e                                        # non-physical point (post-processing): no point
        e isa InterruptException && rethrow()
        return nothing
    end
end
function _part_point(r, sc, Tb, Tw_in, Vf, u0, valve, ignore, charge, ΔTsub, void, pump)
    S = cycle_system(r; Vf = Vf, Tb = Tb, Tw_in = Tw_in, compressor_model = sc, valve = valve, charge = charge, ΔTsub = ΔTsub,
                     void = void)
    s = u0 === nothing ? (ok = false, u = Float64[]) : safe_solve(S, u0)
    s.ok || (s = safe_solve(S, cycle_guess(S, Tb)))
    s.ok || return nothing
    c = cycle_point(S, s.u; pump = pump)
    ok = all(m -> any(q -> startswith(m, q), ignore), c.issues)
    return (u = s.u, Q1 = c.Q1, W = c.W, P = c.Ppump, ok = ok, ΔTsup = c.ΔTsup, Te = c.Te, y = _opening(S, s.u), ΔTsub = c.ΔTsub)
end

# electronic valve opening (NaN without one, or for a thermostatic valve)
_opening(S, u) = haskey(S.components, :valve) ? Float64(get(get(physical(S, u), :valve, (;)), :y, NaN)) : NaN

# speed delivering the demand Q (Newton on Q1 ∝ speed, ≤ 6 steps, 0.1 %), kept within `SPEED_RANGE`:
# at a bound that cannot deliver Q, that point (the caller cycles or adds backup); nothing if no
# solution. Unbounded, a small demand sent the first step far below the minimum speed (0.04 from 1 at
# 15 °C), where a cycle with the charge as an input did not solve and the bin was lost.
function speed_for(r, sc, Tb, Tw_in, Vf, Q, u0, opts = NO_VALVE; speed0 = 1.0)
    f, p = speed0, nothing
    for _ in 1:6
        p = part_point(r, with_speed(sc, f), Tb, Tw_in, Vf, u0, opts)
        p === nothing && return nothing
        u0 = p.u
        abs(p.Q1 / Q - 1) < 1e-3 && return (speed = f, p...)
        fn = clamp(f * Q / p.Q1, SPEED_RANGE...)
        fn == f && return (speed = f, p...)            # at a bound
        f = fn
    end
    return (speed = f, p...)
end

"""
    bin_operation(r, sc, bin, Qd; mode = :inverter, hc = HeatingCurve(), season = SeasonHeatingCurve())

Best operation over `PART_FLOWS` of one climate bin (`mode` `:inverter` or `:onoff`): delivered
demand, energy use per hour (compressor, brine pumps, backup), run fraction, speed, optimal flow.
"""
function bin_operation(r, sc, bin, Qd; mode = :inverter, hc = HeatingCurve(), season = SeasonHeatingCurve(), u0 = nothing,
                       valve = nothing, ignore = (), charge = nothing, ΔTsub = 0.0, void = BhagwatGhajar(), pump = BRINE_PUMP,
                       flows = PART_FLOWS)
    opts = (valve = valve, ignore = ignore, charge = charge, ΔTsub = ΔTsub, void = void, pump = pump)
    h = hc(bin.TOut)
    Q = h.q * Qd
    Tb, Tw_in = season_Tb(season, bin.TOut), h.TRet
    Q ≤ 0 && return (TOut = bin.TOut, Tb = Tb, Tw_in = Tw_in, Q = 0.0, E = 0.0, Eh = 0.0, Ep = 0.0, Eb = 0.0, run = 0.0, speed = 0.0,
                     Vf = NaN, ΔTsup = NaN, Te = NaN, y = NaN, ΔTsub = NaN, u = u0)
    fmin, fmax = SPEED_RANGE
    best = nothing
    for Vf in flows
        p = if mode === :inverter
            q = speed_for(r, sc, Tb, Tw_in, Vf, Q, u0, opts)
            q === nothing ? nothing :
            q.speed < fmin ? (s = part_point(r, with_speed(sc, fmin), Tb, Tw_in, Vf, q.u, opts); s === nothing ? nothing : (speed = fmin, s...)) :
            q.speed > fmax ? (s = part_point(r, with_speed(sc, fmax), Tb, Tw_in, Vf, q.u, opts); s === nothing ? nothing : (speed = fmax, s...)) : q
        else
            s = part_point(r, sc, Tb, Tw_in, Vf, u0, opts); s === nothing ? nothing : (speed = sc.speed, s...)
        end
        (p === nothing || !p.ok) && continue
        u0 = p.u
        run = min(1.0, Q / p.Q1)                      # run fraction (cycling below the demand)
        Eb = max(0.0, Q - p.Q1)                       # backup heater [W]
        E = run * (p.W + p.P) + Eb                    # mean electric power [W]
        (best === nothing || E < best.E) &&
            (best = (TOut = bin.TOut, Tb = Tb, Tw_in = Tw_in, Q = Q, E = E, Eh = run * p.W, Ep = run * p.P, Eb = Eb, run = run,
                     speed = p.speed, Vf = Vf, ΔTsup = p.ΔTsup, Te = p.Te, y = p.y, ΔTsub = p.ΔTsub, u = p.u))
    end
    return best
end

"""
    part_load_season(r; modes = (:inverter, :onoff), bins = read_bins(), valve = nothing, ignore = (), Qd = nothing,
                     log = devnull) -> NamedTuple

Design heat output `Qd` (nominal speed, design day; computed when `nothing`, else given, e.g. the
perfect-control machine's, so that cases share the demand) and, for each mode, the operation in
every bin. `valve`, `ignore`: as in `cycle_system` and `optimum`; `charge`: the refrigerant mass [kg]
as an input (`cycle_system`, void model `void`), else the outlet subcooled by `ΔTsub` (default 0:
saturated liquid). `scroll`: the compressor's parameters (`scroll_model`'s `base`).
"""
function part_load_season(r; modes = (:inverter, :onoff), bins = read_bins(), hc = HeatingCurve(), season = SeasonHeatingCurve(),
                          valve = nothing, ignore = (), Qd = nothing, charge = nothing, ΔTsub = 0.0, void = BhagwatGhajar(),
                          pump = BRINE_PUMP, flows = PART_FLOWS, scroll = SCROLL_BASE, log = devnull)
    sc_fixed = scroll_model(r; base = scroll)          # on/off: no frequency converter
    sc = with_drive(sc_fixed, DRIVE_EFFICIENCY)
    Tb_d, Tw_d = season.Tb_cold, hc(hc.TOut_nominal).TRet
    d = part_point(r, sc_fixed, Tb_d, Tw_d, 1.0, nothing, (valve = valve, ignore = ignore, charge = charge, ΔTsub = ΔTsub, void = void, pump = pump))
    # a new binding, not `Qd` reassigned: the per-mode closure below captures it, and a captured
    # variable that is reassigned is boxed (`Any` in the closure)
    Q_design = Qd === nothing ? d.Q1 : float(Qd)
    _log(log, r.name, ": design heat output ", round(Q_design), " W (machine: ", round(d.Q1), " W)")
    res = map(modes) do mode
        u0 = d.u
        ops = []
        for b in sort(bins; by = b -> b.TOut)          # cold to warm: warm starts follow the season
            _log(log, r.name, " ", mode, " ", b.TOut - 273.15)
            # on/off: fixed-speed compressor, no frequency converter
            o = bin_operation(r, mode === :inverter ? sc : sc_fixed, b, Q_design; mode = mode, hc = hc, season = season, u0 = u0,
                              valve = valve, ignore = ignore, charge = charge, ΔTsub = ΔTsub, void = void, pump = pump, flows = flows)
            o === nothing && (@warn "$(r.name) $mode: no operating point at $(b.TOut - 273.15) °C"; continue)
            push!(ops, (o..., hours = b.hours))
            o.u === nothing || (u0 = o.u)
        end
        mode => ops
    end
    return (name = r.name, Qd = Q_design, Qmachine = d.Q1, modes = res)
end

"""
    CycleCd(CR, ρ)

EN 14825's degradation coefficient as a function of the run fraction, from the ratio `ρ` of a periodic
cycle's COP to the steady COP at run fractions `CR` (interpolated linearly, held beyond the ends, 1 at
CR = 1): `Cd = (1 − CR/ρ)/(1 − CR)`. Interpolating the COP ratio, not Cd: with a minimum run time the
loss per cycle is bounded (one start), the COP ratio stays near its value at the smallest CR, while
the standard's formula with a constant Cd lets the loss grow as (1 − Cd)(1 − CR)/CR.
"""
struct CycleCd{V <: AbstractVector}
    CR::V
    ρ::V
end
function (c::CycleCd)(CR)
    CR >= 1 && return one(CR)
    ρ = CR <= c.CR[1] ? c.ρ[1] : CR >= c.CR[end] ? c.ρ[end] :
        (k = searchsortedlast(c.CR, CR); c.ρ[k] + (CR - c.CR[k]) * (c.ρ[k + 1] - c.ρ[k]) / (c.CR[k + 1] - c.CR[k]))
    return (1 - CR / ρ) / (1 - CR)
end

# the dynamic model's cycles (examples/cycling_cd.jl, 2026-12-16): R290 reference machine with the
# generic compressor shell, on-time fixed by a minimum run time of 10 min (CD_MODEL) or 5 min
# (CD_MODEL_5MIN), periodic state; run fraction and COP ratio by energy
const CD_MODEL = CycleCd([0.0483, 0.0969, 0.1948, 0.3432, 0.4929, 0.7443, 1.0], [0.972, 0.9739, 0.978, 0.9833, 0.9877, 0.9932, 1.0])
const CD_MODEL_5MIN = CycleCd([0.0482, 0.0966, 0.1943, 0.3424, 0.4919, 0.7426, 1.0], [0.9684, 0.9707, 0.9752, 0.981, 0.9855, 0.9909, 1.0])

"""
    season_scop(ops; Cd = 1.0)

SCOP of one mode's bins (`part_load_season(…).modes`) with EN 14825's degradation coefficient `Cd`
in the bins where the machine cycles (run fraction CR < 1): COP_cyc = COP CR/(Cd CR + 1 − Cd), the
compressor's mean power W (Cd CR + 1 − Cd) instead of W CR (the pumps' unchanged; the optimal flow
of each bin as found without the loss). `Cd = 1`: no cycling loss; the standard's default 0.9; the
dynamic model's 0.985–0.993 at the reference point (`simulate_onoff`, ROADMAP D2c-2b). `Cd` may be a
function of the run fraction CR (e.g. `CD_MODEL`, a [`CycleCd`](@ref): the model's with a minimum run time).
"""
function season_scop(ops; Cd = 1.0)
    Q = sum(o.Q * o.hours for o in ops)
    E = sum((o.run > 0 ? o.E - o.Eh + o.Eh / o.run * (_cd(Cd, o.run) * o.run + 1 - _cd(Cd, o.run)) : o.E) * o.hours for o in ops)
    return Q / E
end
_cd(Cd::Real, CR) = Cd
_cd(Cd, CR) = CR >= 1 ? one(CR) : Cd(CR)

function report_part_load(pl)
    @printf("%s: design heat output %.0f W (nominal speed, −18 °C)\n", pl.name, pl.Qd)
    for (mode, ops) in pl.modes
        Q = sum(o.Q * o.hours for o in ops); E = sum(o.E * o.hours for o in ops)
        Ep = sum(o.Ep * o.hours for o in ops); Eb = sum(o.Eb * o.hours for o in ops)
        @printf("%-9s SCOP %.3f | heat %6.0f kWh, electricity %5.0f kWh (pumps %4.0f, backup %4.0f)\n", mode, Q / E,
                Q / 1e3, E / 1e3, Ep / 1e3, Eb / 1e3)
        @printf("  %6s %6s %6s %7s %6s %5s %5s %6s %6s %6s %5s\n", "TOut", "Tb", "Tw_in", "demand", "speed", "run", "Vf*", "COP",
                "ΔTsup", "Te", "y")
        for o in ops
            round(Int, o.TOut - 273.15) % 4 == 0 || continue
            @printf("  %6.1f %6.1f %6.1f %7.0f %6.2f %5.2f %5.2f %6.2f %6.2f %6.2f %5.2f\n", o.TOut - 273.15, o.Tb - 273.15,
                    o.Tw_in - 273.15, o.Q, o.speed, o.run, o.Vf, o.E > 0 ? o.Q / o.E : NaN, o.ΔTsup, o.Te - 273.15, o.y)
        end
    end
end
