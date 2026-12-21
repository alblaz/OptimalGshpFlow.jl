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
  with the compressor. Cycling losses: `season_scop(ops; Cd)` (EN 14825's degradation coefficient in
  the bins where the machine cycles; none by default); crankcase heater and standby while the
  compressor is off: `season_scop(ops; stops = StopLosses(…))`, `report_stop_losses(pl)`.
SCOP = heat demand / (compressor + pumps + backup) over the season; pumps: brine (borehole and
evaporator) and the condenser water side (`cycle_point`).

Usage:
    include("examples/part_load.jl")
    r290 = ClapeyronRefrigerant("R290")
    pl = part_load_season(r290); report_part_load(pl)
    report_stop_losses(pl)              # crankcase heater and standby, with the model's Cd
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
    return _cd_from_ratio(CR, cop_ratio(c, CR))
end
cop_ratio(c::CycleCd, CR) = CR <= c.CR[1] ? c.ρ[1] : CR >= c.CR[end] ? c.ρ[end] :
    (k = searchsortedlast(c.CR, CR); c.ρ[k] + (CR - c.CR[k]) * (c.ρ[k + 1] - c.ρ[k]) / (c.CR[k + 1] - c.CR[k]))
_cd_from_ratio(CR, ρ) = (1 - CR / ρ) / (1 - CR)

"""
    CycleCdMap(TOut, tables)

[`CycleCd`](@ref) tables at the outdoor temperatures `TOut` [K] (ascending) of a season's bins: the
COP ratio interpolated linearly in the outdoor temperature between the tables (held beyond the
ends), then Cd as in `CycleCd`. Called as `Cd(CR, TOut)`; [`season_scop`](@ref) passes each bin's.
"""
struct CycleCdMap{V <: AbstractVector, C <: CycleCd}
    TOut::V
    tables::Vector{C}
end
function (c::CycleCdMap)(CR, TOut)
    CR >= 1 && return one(CR)
    T = c.TOut
    ρ = TOut <= T[1] ? cop_ratio(c.tables[1], CR) : TOut >= T[end] ? cop_ratio(c.tables[end], CR) :
        (k = searchsortedlast(T, TOut); w = (TOut - T[k]) / (T[k + 1] - T[k]);
         (1 - w) * cop_ratio(c.tables[k], CR) + w * cop_ratio(c.tables[k + 1], CR))
    return _cd_from_ratio(CR, ρ)
end

# the dynamic model's cycles (examples/cycling_cd.jl, 2026-12-16): R290 reference machine with the
# generic compressor shell, on-time fixed by a minimum run time of 10 min (CD_MODEL) or 5 min
# (CD_MODEL_5MIN), periodic state; run fraction and COP ratio by energy
const CD_MODEL = CycleCd([0.0483, 0.0969, 0.1948, 0.3432, 0.4929, 0.7443, 1.0], [0.972, 0.9739, 0.978, 0.9833, 0.9877, 0.9932, 1.0])
const CD_MODEL_5MIN = CycleCd([0.0482, 0.0966, 0.1943, 0.3424, 0.4919, 0.7426, 1.0], [0.9684, 0.9707, 0.9752, 0.981, 0.9855, 0.9909, 1.0])

# the same cycles at the season's cycling bins (examples/cycling_cd.jl `CD_POINTS`, 2026-12-21; 10-min
# run, superheat PI gain scheduled with the mass flow): on/off at full speed at outdoor −6 / +3 /
# +12 °C, the inverter at its minimum speed (0.3) at +6 / +12 °C (it cycles from ≈ +3 °C)
const CD_MODEL_ONOFF = CycleCdMap([267.15, 276.15, 285.15],
    [CycleCd([0.0485, 0.0972, 0.1953, 0.3438, 0.4935, 0.7448, 1.0], [0.9748, 0.9765, 0.9802, 0.985, 0.9888, 0.9938, 1.0]),
     CycleCd([0.0486, 0.0975, 0.1958, 0.3445, 0.4942, 0.7454, 1.0], [0.9779, 0.9795, 0.9828, 0.9869, 0.9903, 0.9945, 1.0]),
     CycleCd([0.0488, 0.0977, 0.1962, 0.3451, 0.4949, 0.7459, 1.0], [0.9812, 0.9826, 0.9855, 0.989, 0.9918, 0.9953, 1.0])])
const CD_MODEL_INVERTER = CycleCdMap([279.15, 285.15],
    [CycleCd([0.0493, 0.0987, 0.1976, 0.3465, 0.4959, 0.7458, 1.0], [0.9869, 0.9874, 0.9886, 0.9903, 0.9919, 0.9941, 1.0]),
     CycleCd([0.0493, 0.0987, 0.1977, 0.3467, 0.4962, 0.7461, 1.0], [0.9875, 0.988, 0.9891, 0.9908, 0.9923, 0.9944, 1.0])])
# per mode, for `report_stop_losses` and `season_scop(ops; Cd = CD_MODEL_POINTS[mode])`
const CD_MODEL_POINTS = (inverter = CD_MODEL_INVERTER, onoff = CD_MODEL_ONOFF)

#= Stop-period losses (user, 2026-12-21): EN 14825 counts, besides the cycling loss, the power drawn
while the compressor is off: crankcase heater (P_CK), standby (P_SB), thermostat-off and off modes.
Here a crankcase heater and a standby power, per hour the compressor is off.

Crankcase heater: R290 dissolves in the compressor oil; at rest refrigerant collects where the low
side is coldest, and in the oil if the shell is not warm enough (foaming, dilution at the start).
Rule of thumb (manufacturers): the shell ΔT ≈ 10 K above the low side's saturation temperature at
rest. Controls:
- `:always`: on whenever the compressor is off (simple, common), `P_heater` for the whole stop;
- `:thermostat`: off while the shell (`CompressorShell`: C, UA_amb) cools from its temperature at
  the stop to the target `Tsat + ΔT`, then the power holding it there, UA_amb (Tsat + ΔT − T_enc),
  capped at `P_heater`; zero when the enclosure is warmer than the target;
- `:none`.
The low side's saturation temperature at rest: the evaporator at the bin's borehole temperature Tb
(sides isolated at the stop, ROADMAP D2c-1; sensitivity in the ROADMAP: near the enclosure
temperature the thermostat heater costs ≤ 1.1 % SCOP at 20 °C). Cycling stops last
t_on (1 − CR)/CR (minimum run time t_on, as `CD_MODEL`); the shell's excess over the enclosure at the
start of a stop from the periodic cycles of `examples/cycling_cd.jl` (10-min run, full speed, 20 °C
enclosure: restart temperatures 21…68 °C at CR 0.05…0.75, back-extrapolated over the stop), taken
as the same excess at other enclosure temperatures (the shell's balance is linear in T_k − T_amb up
to the suction-gas term). Bins without demand: off the whole hour. `summer = true`: the hours of
the year outside the season bins with the unit powered and off (no hot water in the model), the low
side at `Tsat_summer`.
=#
const SHELL_CYCLE_CR = [0.05, 0.1, 0.2, 0.35, 0.5, 0.75]
const SHELL_RESTART_EXCESS = [1.0, 5.0, 15.0, 26.0, 36.0, 48.0]   # T_k at restart − 20 °C [K], cycling_cd 10 min
# at the minimum speed 0.3 (the inverter's cycles, `CD_POINTS` inverter_mid/warm): smaller losses into the shell
const SHELL_RESTART_EXCESS_MIN_SPEED = [0.3, 1.2, 3.5, 6.7, 9.6, 13.6]
const HOURS_YEAR = 8760.0

"""
    StopLosses(; heater = :thermostat, P_heater = 30.0, ΔT_heater = 10.0, T_enclosure = 293.15,
               P_standby = 8.0, summer = false, Tsat_summer = 282.15, shell = CompressorShell(), t_on = 600.0,
               restart_excess = SHELL_RESTART_EXCESS)

Power drawn while the compressor is off, for [`season_scop`](@ref): crankcase heater (`heater`
`:thermostat`, `:always` or `:none`, rated `P_heater` [W], target `ΔT_heater` [K] above the low side's
saturation at rest), standby `P_standby` [W] (assumption: no data), enclosure temperature
`T_enclosure` [K], shell `shell` ([`CompressorShell`](@ref): C, UA_amb), minimum run time `t_on` [s];
`restart_excess`: the shell's temperature above 20 °C at restart of the periodic cycles at
`SHELL_CYCLE_CR` (full speed `SHELL_RESTART_EXCESS`, the inverter's minimum speed
`SHELL_RESTART_EXCESS_MIN_SPEED`).
"""
struct StopLosses{T <: Real, S <: CompressorShell, V <: AbstractVector{T}}
    heater::Symbol
    P_heater::T
    ΔT_heater::T
    T_enclosure::T
    P_standby::T
    summer::Bool
    Tsat_summer::T
    shell::S
    t_on::T
    restart_excess::V
end
function StopLosses(; heater = :thermostat, P_heater = 30.0, ΔT_heater = 10.0, T_enclosure = 293.15, P_standby = 8.0,
                    summer = false, Tsat_summer = 282.15, shell = CompressorShell(), t_on = 600.0,
                    restart_excess = SHELL_RESTART_EXCESS)
    heater in (:thermostat, :always, :none) || throw(ArgumentError("StopLosses: heater :thermostat, :always or :none"))
    T = promote_type(typeof.(float.((P_heater, ΔT_heater, T_enclosure, P_standby, Tsat_summer, t_on)))...)
    length(restart_excess) == length(SHELL_CYCLE_CR) || throw(ArgumentError("StopLosses: one restart excess per SHELL_CYCLE_CR"))
    X = convert(Vector{T}, restart_excess)
    return StopLosses{T, typeof(shell), typeof(X)}(heater, P_heater, ΔT_heater, T_enclosure, P_standby, summer, Tsat_summer, shell,
                                                   t_on, X)
end

# the shell's excess over the enclosure at the start of a stop of a cycle at run fraction CR
function _shell_excess_at_stop(s::StopLosses, CR)
    τ = s.shell.C / s.shell.UA_amb
    X = [s.restart_excess[i] * exp(s.t_on * (1 - c) / c / τ) for (i, c) in enumerate(SHELL_CYCLE_CR)]
    CR <= SHELL_CYCLE_CR[1] && return X[1]
    CR >= SHELL_CYCLE_CR[end] && return X[end]
    k = searchsortedlast(SHELL_CYCLE_CR, CR)
    return X[k] + (CR - SHELL_CYCLE_CR[k]) * (X[k + 1] - X[k]) / (SHELL_CYCLE_CR[k + 1] - SHELL_CYCLE_CR[k])
end

"""
    heater_power(s::StopLosses, CR, Tsat) -> W

Mean crankcase-heater power over an hour at run fraction `CR` [W], the low side saturated at `Tsat`
[K] at rest (see `StopLosses`).
"""
function heater_power(s::StopLosses, CR, Tsat)
    (CR >= 1 || s.heater === :none) && return zero(s.P_heater)
    s.heater === :always && return s.P_heater * (1 - CR)
    Xt = Tsat + s.ΔT_heater - s.T_enclosure                       # target above the enclosure
    Xt <= 0 && return zero(s.P_heater)
    P = min(s.P_heater, s.shell.UA_amb * Xt)
    CR <= 0 && return P                                            # off the whole hour, shell cold
    t_off = s.t_on * (1 - CR) / CR
    X0 = _shell_excess_at_stop(s, CR)
    t_cool = X0 > Xt ? s.shell.C / s.shell.UA_amb * log(X0 / Xt) : zero(X0)
    return P * max(zero(t_off), t_off - t_cool) / (s.t_on + t_off)
end

"""
    stop_energy(ops, s::StopLosses) -> (heater, standby, off_hours)

Energy drawn while the compressor is off over one mode's season [Wh], with the summer hours when
`s.summer`.
"""
function stop_energy(ops, s::StopLosses)
    heater = sum(heater_power(s, o.run, o.Tb) * o.hours for o in ops)
    off = sum((1 - o.run) * o.hours for o in ops)
    if s.summer
        h = HOURS_YEAR - sum(o.hours for o in ops)
        heater += heater_power(s, 0.0, s.Tsat_summer) * h
        off += h
    end
    return (heater = heater, standby = s.P_standby * off, off_hours = off)
end

"""
    season_scop(ops; Cd = 1.0, stops = nothing)

SCOP of one mode's bins (`part_load_season(…).modes`) with EN 14825's degradation coefficient `Cd`
in the bins where the machine cycles (run fraction CR < 1): COP_cyc = COP CR/(Cd CR + 1 − Cd), the
compressor's mean power W (Cd CR + 1 − Cd) instead of W CR (the pumps' unchanged; the optimal flow
of each bin as found without the loss). `Cd = 1`: no cycling loss; the standard's default 0.9; the
dynamic model's 0.985–0.993 at the reference point (`simulate_onoff`, ROADMAP D2c-2b). `Cd` may be a
function of the run fraction CR (e.g. `CD_MODEL`, a [`CycleCd`](@ref): the model's with a minimum run time),
or a [`CycleCdMap`](@ref) of CR and the bin's outdoor temperature (`CD_MODEL_POINTS.inverter`, `.onoff`).
`stops`: a [`StopLosses`](@ref) adds the crankcase heater and standby while the compressor is off
(`nothing`: none).
"""
function season_scop(ops; Cd = 1.0, stops = nothing)
    Q = sum(o.Q * o.hours for o in ops)
    E = sum((o.run > 0 ? o.E - o.Eh + o.Eh / o.run * (_cd(Cd, o) * o.run + 1 - _cd(Cd, o)) : o.E) * o.hours for o in ops)
    if stops !== nothing
        e = stop_energy(ops, stops)
        E += e.heater + e.standby
    end
    return Q / E
end
_cd(Cd::Real, o) = Cd
_cd(Cd, o) = o.run >= 1 ? one(o.run) : _cd_call(Cd, o)
_cd_call(Cd, o) = Cd(o.run)
_cd_call(Cd::CycleCdMap, o) = Cd(o.run, o.TOut)

"""
    report_stop_losses(pl; Cd = CD_MODEL_POINTS)

SCOP of each mode without and with the stop-period losses (thermostat and always-on heater, 20 and
5 °C enclosure, 8 W standby), with the cycling loss `Cd` (a NamedTuple by mode, or one for both);
the inverter's shell restart temperatures at its minimum speed.
"""
function report_stop_losses(pl; Cd = CD_MODEL_POINTS)
    for (mode, ops) in pl.modes
        X = mode === :inverter ? SHELL_RESTART_EXCESS_MIN_SPEED : SHELL_RESTART_EXCESS
        cases = (("standby only", StopLosses(heater = :none, restart_excess = X)),
                 ("thermostat, 20 °C", StopLosses(restart_excess = X)),
                 ("thermostat, 5 °C", StopLosses(T_enclosure = 278.15, restart_excess = X)),
                 ("always on, 20 °C", StopLosses(heater = :always, restart_excess = X)),
                 ("thermostat, 5 °C, summer", StopLosses(T_enclosure = 278.15, summer = true, restart_excess = X)),
                 ("always on, summer", StopLosses(heater = :always, summer = true, restart_excess = X)))
        Cdm = Cd isa NamedTuple ? Cd[mode] : Cd
        s0 = season_scop(ops; Cd = Cdm)
        @printf("%-9s SCOP %.3f (Cd: %s), compressor off %.0f h of %.0f\n", mode, s0, Cdm isa Real ? string(Cdm) : "model",
                sum((1 - o.run) * o.hours for o in ops), sum(o.hours for o in ops))
        for (label, s) in cases
            e = stop_energy(ops, s)
            sc = season_scop(ops; Cd = Cdm, stops = s)
            @printf("  %-26s heater %6.1f kWh  standby %5.1f kWh  SCOP %.3f (%+.1f %%)\n", label, e.heater / 1e3, e.standby / 1e3,
                    sc, 100 * (sc / s0 - 1))
        end
    end
end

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
