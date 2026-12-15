#= Hunting map (user 2026-12-13): where over the operating envelope (brine inlet temperature ×
compressor speed) does the evaporator–valve loop hunt, for a given valve and its settings? Hunting
is to be avoided; the map is for choosing designs and operating conditions with minimal hunting.

At each point: the steady state (continuation from the reference point), cheap indicators (margin
of the superheat to the minimum stable superheat, the largest real part of the linearised
eigenvalues, the friction band of a sticky TXV), and the classification by simulation: a brine
inlet step of −`dT` at 60 s, hunting if the superheat still oscillates by more than `tol` K over
the second half of `T` seconds. The MSS line, the friction and the gain amplification below the
MSS are inputs to calibrate (see `docs/dev/hunting-literature.md`): without data the map shows the
*relative* risk across conditions and designs.

Usage (each configuration as one top-level call, progress in the log file):
    include("examples/hunting_map.jl")
    r = ClapeyronRefrigerant("R290")
    ref = reference_point(r; Tb = 273.15, Vf = 0.6)
    m = hunting_map(r, ref, txv_friction(r; scale = 2.0); log = "hunting_txv2.log")
The standard map (predicted MSS lines, see below and docs/dev/ROADMAP.md):
    mss_map(r, ref, pi_setting(r; Kp = 0.1); log = "mss_pi.log")
    mss_map(r, ref, txv_setting(r; scale = 2.0); log = "mss_txv2.log")
=#
include(joinpath(@__DIR__, "dynamic_evaporator.jl"))

# configurations: a valve constructor, the outlet sensing and the sensor path
txv_friction(r; scale = 1.0, τ = 20.0, Δp = 1e4, outlet = NoMist(), name = "TXV ×$(scale), friction $(Δp / 1e3) kPa") =
    (name = name, valve = () -> scaled_txv(r; scale = scale, τ = τ, friction = ValveFriction(Δp)), outlet = outlet, delay = SuctionLine())
pi_mss(r; SH_set = 3.5, Kp = 0.05, line = MSSLine(θmin = 3.0, θmax = 5.0, Qmin = 2000.0, Qmax = 5000.0), k = 2.0,
       name = "PI $(SH_set) K, MSS line") =
    (name = name, valve = () -> eev(r; SH_set = SH_set, Kp = Kp), outlet = MistOutlet(line; k = k), delay = SuctionLine())

# the reference mass flux of the mean void (`G_void`): the design point's, or (`G_VOID[]` set by
# `mss_map(...; local_void = true)`) the operating point's (the mean void follows the operating
# condition: Rasmussen et al. in Wen & Mishra 2018, ch. 4)
const G_VOID = Ref{Union{Nothing, Float64}}(nothing)
_cfg_loop(r, ref, cfg, Ts_in, speed) =
    evaporator_loop(r, ref; valve = cfg.valve(), delay = cfg.delay, outlet = cfg.outlet, Ts_in = Ts_in, speed = speed,
                    x_dryout = get(cfg, :x_dryout, 1.0), cooper = get(cfg, :cooper, 1.5), void = get(cfg, :void, BhagwatGhajar()),
                    G_void = something(G_VOID[], OptimalGshpFlow.channel_mass_flux(PHX, ref.m)),
                    void_flow_weight = get(cfg, :void_flow_weight, 0.0))

# steady state at (Ts, speed) by continuation from (Ts0, speed0) at x0, in steps of ≤ 0.1 speed, ≤ 1.5 K
function continue_to(r, ref, cfg, x0, (Ts0, sp0), (Ts, sp))
    n = max(1, ceil(Int, abs(sp - sp0) / 0.1), ceil(Int, abs(Ts - Ts0) / 1.5))
    x = x0
    for i in 1:n
        Ti, si = Ts0 + (Ts - Ts0) * i / n, sp0 + (sp - sp0) * i / n
        x = steady_state(_cfg_loop(r, ref, cfg, t -> Ti, t -> si), x)
    end
    return x
end

"""
    map_point(r, ref, cfg, Ts, speed, x; dT = 2.0, T = 1200.0, tol = 0.2) -> NamedTuple

The indicators and the simulated classification at brine inlet `Ts` [K] and relative compressor
speed `speed`, from the steady state `x` there.
"""
function map_point(r, ref, cfg, Ts, speed, x; dT = 2.0, T = 1200.0, tol = 0.2)
    L = _cfg_loop(r, ref, cfg, t -> Ts, t -> speed)
    ls = loop_state(L, x, 0.0)
    Q = ls.Qr1 + ls.Qr2
    θ = cfg.outlet isa MistOutlet ? minimum_stable_superheat(cfg.outlet.line, Q, ls.Te) : NaN
    reλ = maximum(real, linear_eigs(L, x))
    Ld = _cfg_loop(r, ref, cfg, step_input(60.0, Ts, Ts - dT), t -> speed)
    sol = simulate(Ld, x, (0.0, T); tstops = [60.0], saveat = 1.0, reltol = 1e-6, abstol = 1e-8)
    h = hunting_summary(sol; from = T / 2)
    amp = h.SH[2] - h.SH[1]
    return (Ts = Ts, speed = speed, Te = ls.Te, SH = ls.SH, Q = Q, θ_MSS = θ, margin = ls.SH - θ,
            band = friction_band(L, x), max_re = reλ, amplitude = amp, hunting = amp > tol,
            switches = h.switches,
            ok = SciMLBase.successful_retcode(sol.retcode))
end

"""
    hunting_map(r, ref, cfg; Ts = ref.Ts_in .+ (6.0, 3.0, 0.0, -3.0, -6.0), speeds = (1.2, 1.0, 0.75, 0.5), log = nothing, kw...)

The map of `cfg` over brine inlet temperatures `Ts` [K] and compressor speeds: a vector of
[`map_point`](@ref) results (one line per point appended to `log`).
"""
function hunting_map(r, ref, cfg; Ts = ref.Ts_in .+ (6.0, 3.0, 0.0, -3.0, -6.0), speeds = (1.2, 1.0, 0.75, 0.5), log = nothing, kw...)
    res = NamedTuple[]
    x0 = steady_state(_cfg_loop(r, ref, cfg, t -> ref.Ts_in, t -> 1.0), initial_state(_cfg_loop(r, ref, cfg, t -> ref.Ts_in, t -> 1.0), ref))
    for sp in speeds
        x, at = continue_to(r, ref, cfg, x0, (ref.Ts_in, 1.0), (first(Ts), sp)), (first(Ts), sp)
        for T in Ts
            line = try
                x = continue_to(r, ref, cfg, x, at, (T, sp)); at = (T, sp)
                p = map_point(r, ref, cfg, T, sp, x; kw...)
                push!(res, p)
                string(rpad(cfg.name, 28), " Ts ", round(T - 273.15, digits = 1), " °C  speed ", sp, ": Te ", round(p.Te - 273.15, digits = 1),
                       " °C  SH ", round(p.SH, digits = 2), " K  MSS margin ", round(p.margin, digits = 2), " K  band ", round(p.band, digits = 2),
                       " K  maxRe ", round(p.max_re, sigdigits = 2), "  amplitude ", round(p.amplitude, digits = 2), " K  ",
                       p.hunting ? "HUNTING" : "stable", "  switches ", p.switches)
            catch e
                string(rpad(cfg.name, 28), " Ts ", round(T - 273.15, digits = 1), " °C  speed ", sp, ": failed ", first(sprint(showerror, e), 80))
            end
            println(line)
            log === nothing || open(io -> println(io, line), log, "a")
        end
    end
    return res
end

#= The standard map: the predicted MSS line (Huelle 1972; Chen et al. 2008; Shang et al. 2015).
Procedure of the measurements, applied to the model: at a fixed operating point (brine inlet,
compressor speed) the superheat setting is lowered in steps; the minimum stable superheat (MSS) is
the lowest setting at which the superheat stays within ±0.5 K of its mean. Plotted against the
capacity at that point, the MSS values of the points form the MSS line (stable above, hunting below).

- operating points: brine inlet B−5, B0, B5, B10 (EN 14511 rating B0/W35 and the usual application
  points of brine-to-water units; the condensing side stays at the reference point) × relative
  compressor speeds 1.0, 0.75, 0.5 (part load of a variable-speed unit, EN 14825);
- settings: the PI superheat setpoint of an electronic valve, or the static superheat of a TXV;
- classification: the linearised loop (`linear_eigs`) as a pre-screen, then a simulation (brine
  inlet step of −`dT` at 60 s, `T` seconds) from the first linearly unstable setting downward until
  the fluctuation over the last `window` seconds exceeds ±`tol` K (peak to peak 2 `tol`). A linearly
  unstable loop whose limit cycle stays within ±0.5 K counts as stable, as in the measurements.

No input sets the MSS: it follows from the evaporator gain dSH/dṁ (rising at low superheat and at
low evaporating temperature), the sensor path (suction line) and the valve.
=#
# a family of configurations by setting; `s0`: a setting whose steady state the reference guess reaches
pi_setting(r; Kp = 0.05, Ti = 60.0, τs = 10.0, x_dryout = 1.0, cooper = 1.5, void = BhagwatGhajar(), void_flow_weight = 0.0) =
    (name = "PI Kp=$(Kp) Ti=$(Ti)" * (x_dryout < 1 ? " x_d=$(x_dryout)" : "") * (void isa BhagwatGhajar ? "" : " $(nameof(typeof(void)))"), s0 = 3.5,
     cfg = SH -> (name = "", valve = () -> eev(r; SH_set = SH, Kp = Kp, Ti = Ti, τs = τs), outlet = NoMist(), delay = SuctionLine(),
                  x_dryout = x_dryout, cooper = cooper, void = void, void_flow_weight = void_flow_weight))
txv_setting(r; scale = 1.0, τ = 20.0, friction = nothing, void = BhagwatGhajar()) =
    (name = "TXV ×$(scale)" * (friction === nothing ? "" : " friction $(friction.Δp / 1e3) kPa") * (void isa BhagwatGhajar ? "" : " $(nameof(typeof(void)))"),
     s0 = 3.0, cfg = SS -> (name = "", valve = () -> scaled_txv(r; scale = scale, τ = τ, SS = SS, friction = friction), outlet = NoMist(), delay = SuctionLine(),
                            void = void))

const BRINE_POINTS = 273.15 .+ (-5.0, 0.0, 5.0, 10.0)
const PART_LOAD_SPEEDS = (1.0, 0.75, 0.5)

# the superheat fluctuation (peak to peak) over the last `window` seconds after a brine step
function _fluctuation(r, ref, c, Ts, speed, x; dT, T, window)
    L = _cfg_loop(r, ref, c, step_input(60.0, Ts, Ts - dT), t -> speed)
    sol = simulate(L, x, (0.0, T); tstops = [60.0], saveat = 1.0, reltol = 1e-6, abstol = 1e-8)
    h = hunting_summary(sol; from = T - window)
    return (amp = h.SH[2] - h.SH[1], switches = h.switches, ok = SciMLBase.successful_retcode(sol.retcode))
end

"""
    mss_point(r, ref, family, Ts, speed, x; settings = 6.0:-0.5:0.5, dT = 0.5, T = 2400.0, window = 600.0, tol = 0.5)

The minimum stable setting of `family` (`pi_setting`, `txv_setting`) at brine inlet `Ts` [K] and
speed `speed`, from a steady state `x` of `family.cfg(first(settings))` there. Returns the linear
and the simulated MSS (setting and steady superheat), the capacity and the evaporating temperature
at the MSS, the rows per setting, and the state at the first setting (for continuation).
"""
function mss_point(r, ref, family, Ts, speed, x; settings = 6.0:-0.5:0.5, dT = 0.5, T = 2400.0, window = 600.0, tol = 0.5)
    rows = NamedTuple[]
    x1, xs = x, x
    for s in settings
        c = family.cfg(s)
        L = _cfg_loop(r, ref, c, t -> Ts, t -> speed)
        xs = try steady_state(L, xs) catch; break end
        s == first(settings) && (x1 = xs)
        l = loop_state(L, xs, 0.0)
        ev = linear_eigs(L, xs); i = argmax(real.(ev))
        push!(rows, (setting = s, SH = l.SH, Q = l.Qr1 + l.Qr2, Te = l.Te, re = real(ev[i]), im = abs(imag(ev[i])), x = xs, amp = NaN, sim = false))
    end
    ilin = findfirst(q -> q.re > 0, rows)
    # simulations from the first linearly unstable setting downward
    isim = nothing
    if ilin !== nothing
        for i in ilin:length(rows)
            f = try
                _fluctuation(r, ref, family.cfg(rows[i].setting), Ts, speed, rows[i].x; dT, T, window)
            catch   # a solver stage outside the property range: count as failed (hunting into it)
                (amp = Inf, ok = false)
            end
            rows[i] = merge(rows[i], (amp = f.ok ? f.amp : Inf, sim = true))
            if rows[i].amp > 2tol
                isim = i
                break
            end
        end
    end
    at(i) = i === nothing ? last(rows) : rows[max(i - 1, 1)]   # last stable setting
    ms, ml = at(isim), at(ilin)
    return (Ts = Ts, speed = speed, MSS = isim === nothing ? NaN : ms.setting, SH_MSS = isim === nothing ? NaN : ms.SH,
            MSS_lin = ilin === nothing ? NaN : ml.setting, Q = ms.Q, Te = ms.Te, Q0 = first(rows).Q, Te0 = first(rows).Te,
            rows = [Base.structdiff(q, NamedTuple{(:x,)}) for q in rows], x = x1)
end

"""
    mss_map(r, ref, family; Ts = BRINE_POINTS, speeds = PART_LOAD_SPEEDS, settings = 6.0:-0.5:0.5, log = nothing, kw...)

The MSS line of `family` over the standard operating points: one [`mss_point`](@ref) per (brine
inlet, speed), by continuation from the reference point; a line per point (and per setting) in `log`.
NaN MSS: stable down to the lowest setting.
"""
function mss_map(r, ref, family; Ts = BRINE_POINTS, speeds = PART_LOAD_SPEEDS, settings = 6.0:-0.5:0.5, log = nothing,
                 local_void = false, kw...)
    say(s) = (println(s); log === nothing || open(io -> println(io, s), log, "a"))
    c0 = family.cfg(first(settings))
    # the reference point at `s0`, then the setting stepped to the first one
    L0 = _cfg_loop(r, ref, family.cfg(family.s0), t -> ref.Ts_in, t -> 1.0)
    x = steady_state(L0, initial_state(L0, ref))
    n = ceil(Int, abs(first(settings) - family.s0) / 0.5)
    for i in 1:n
        x = steady_state(_cfg_loop(r, ref, family.cfg(family.s0 + (first(settings) - family.s0) * i / n), t -> ref.Ts_in, t -> 1.0), x)
    end
    at = (ref.Ts_in, 1.0)
    res = NamedTuple[]
    for sp in speeds, T in Ts
        try
            t0 = time()
            G_VOID[] = nothing
            x = continue_to(r, ref, c0, x, at, (T, sp)); at = (T, sp)
            if local_void                  # the mean void at the operating point's mass flux (two passes)
                for _ in 1:2
                    G_VOID[] = OptimalGshpFlow.channel_mass_flux(PHX, loop_state(_cfg_loop(r, ref, c0, t -> T, t -> sp), x, 0.0).m_out)
                    x = steady_state(_cfg_loop(r, ref, c0, t -> T, t -> sp), x)
                end
            end
            p = mss_point(r, ref, family, T, sp, x; settings, kw...)
            x = p.x
            push!(res, p)
            for q in p.rows
                say(string("    setting ", q.setting, " K: SH ", round(q.SH, digits = 2), " K  Q ", round(q.Q), " W  maxRe ", round(q.re, sigdigits = 2),
                           q.sim ? string("  fluctuation ", round(q.amp, digits = 2), " K") : ""))
            end
            say(string(rpad(family.name, 22), local_void ? " [G_void " * string(round(something(G_VOID[], NaN), digits = 1)) * "]" : "",
                       " B", round(Int, T - 273.15), " speed ", sp, ": Te ", round(p.Te0 - 273.15, digits = 1), " °C  Q ",
                       round(p.Q0), " W  MSS ", isnan(p.MSS) ? "< $(last(settings))" : p.MSS, " K (linear ",
                       isnan(p.MSS_lin) ? "< $(last(settings))" : p.MSS_lin, " K)  ", round(time() - t0), " s"))
        catch e
            say(string(rpad(family.name, 22), " B", round(Int, T - 273.15), " speed ", sp, ": failed ", first(sprint(showerror, e), 100)))
        end
    end
    G_VOID[] = nothing
    return res
end

#= Gain schedule (user 2026-12-15): hunting is a mismatch between the controller gain and the
evaporator gain (dSH/dṁ, highest at part load and low evaporating temperature, with the liquid
hold-up as a lag). For a superheat setpoint `SH_set` and integral time `Ti`, the largest PI gain
with a stable linearised loop at each operating point (bisection on Kp, the equilibrium recomputed
for each Kp; the mean void at the operating point's mass flux): Kp_crit(Ts, speed). A schedule
Kp = Kp_crit / `gm` (gain margin, 2 = 6 dB) keeps the loop stable across the map; compared with a
fixed Kp tuned at the design point. As Yang, Pollock & Wen 2015 (gain scheduling on a grid of
linearised operating points), with a PI as in commercial superheat controllers.
=#
function _maxre(r, ref, Ts, sp, SH_set, Kp, Ti, τs, x)
    c = (name = "", valve = () -> eev(r; SH_set = SH_set, Kp = Kp, Ti = Ti, τs = τs), outlet = NoMist(), delay = SuctionLine())
    L = _cfg_loop(r, ref, c, t -> Ts, t -> sp)
    x = steady_state(L, x)
    return maximum(real, linear_eigs(L, x)), x
end

"""
    kp_schedule(r, ref; SH_set = 3.0, Ti = 60.0, τs = 10.0, Ts = BRINE_POINTS, speeds = PART_LOAD_SPEEDS,
                Kp_lo = 0.005, Kp_hi = 2.0, iters = 10, log = nothing)

The critical PI gain (the lowest Kp at which the linearised loop loses stability) at each operating
point, by a log-grid scan and bisection; the mean void at the operating point's mass flux.
"""
function kp_schedule(r, ref; SH_set = 3.0, Ti = 60.0, τs = 10.0, Ts = BRINE_POINTS, speeds = PART_LOAD_SPEEDS,
                     Kp_lo = 0.005, Kp_hi = 2.0, iters = 10, log = nothing)
    say(s) = (println(s); log === nothing || open(io -> println(io, s), log, "a"))
    fam = pi_setting(r; Kp = 0.05, Ti = Ti, τs = τs)
    c0 = fam.cfg(SH_set)
    G_VOID[] = nothing
    L0 = _cfg_loop(r, ref, fam.cfg(fam.s0), t -> ref.Ts_in, t -> 1.0)
    x = steady_state(L0, initial_state(L0, ref))
    x = steady_state(_cfg_loop(r, ref, c0, t -> ref.Ts_in, t -> 1.0), x)
    at = (ref.Ts_in, 1.0)
    res = NamedTuple[]
    for sp in speeds, T in Ts
        try
            G_VOID[] = nothing
            x = continue_to(r, ref, c0, x, at, (T, sp)); at = (T, sp)
            for _ in 1:2
                G_VOID[] = OptimalGshpFlow.channel_mass_flux(PHX, loop_state(_cfg_loop(r, ref, c0, t -> T, t -> sp), x, 0.0).m_out)
                x = steady_state(_cfg_loop(r, ref, c0, t -> T, t -> sp), x)
            end
            l = loop_state(_cfg_loop(r, ref, c0, t -> T, t -> sp), x, 0.0)
            # the first loss of stability from low gain: a log grid upwards, then bisection (the
            # stability is not monotone in Kp: with an ideal valve (no stepper rate, no noise) the
            # loop can restabilise at very high gain, not a usable region)
            grid = exp.(range(Base.log(Kp_lo), Base.log(Kp_hi), length = 13))
            relo, _ = _maxre(r, ref, T, sp, SH_set, grid[1], Ti, τs, x)
            Kc = if relo >= 0
                grid[1]                             # unstable even at the lowest gain
            else
                k = findfirst(Kp -> _maxre(r, ref, T, sp, SH_set, Kp, Ti, τs, x)[1] >= 0, grid[2:end])
                if k === nothing
                    Inf                             # stable over the whole grid
                else
                    lo, hi = grid[k], grid[k + 1]
                    for _ in 1:iters
                        m = sqrt(lo * hi)
                        _maxre(r, ref, T, sp, SH_set, m, Ti, τs, x)[1] < 0 ? (lo = m) : (hi = m)
                    end
                    sqrt(lo * hi)
                end
            end
            push!(res, (Ts = T, speed = sp, Te = l.Te, Q = l.Qr1 + l.Qr2, m = l.m_out, G = G_VOID[], Kp_crit = Kc))
            say(string("Kp schedule SH ", SH_set, " K Ti ", Ti, " s: B", round(Int, T - 273.15), " speed ", sp, ": Te ", round(l.Te - 273.15, digits = 1),
                       " °C  Q ", round(l.Qr1 + l.Qr2), " W  ṁ ", round(l.m_out * 1e3, digits = 2), " g/s  Kp_crit ", round(Kc, sigdigits = 3)))
        catch e
            say(string("Kp schedule B", round(Int, T - 273.15), " speed ", sp, ": failed ", first(sprint(showerror, e), 100)))
        end
    end
    G_VOID[] = nothing
    return res
end
