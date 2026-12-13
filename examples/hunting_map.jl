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
=#
include(joinpath(@__DIR__, "dynamic_evaporator.jl"))

# configurations: a valve constructor, the outlet sensing and the sensor path
txv_friction(r; scale = 1.0, τ = 20.0, Δp = 1e4, outlet = NoMist(), name = "TXV ×$(scale), friction $(Δp / 1e3) kPa") =
    (name = name, valve = () -> scaled_txv(r; scale = scale, τ = τ, friction = ValveFriction(Δp)), outlet = outlet, delay = SuctionLine())
pi_mss(r; SH_set = 3.5, Kp = 0.05, line = MSSLine(θmin = 3.0, θmax = 5.0, Qmin = 2000.0, Qmax = 5000.0), k = 2.0,
       name = "PI $(SH_set) K, MSS line") =
    (name = name, valve = () -> eev(r; SH_set = SH_set, Kp = Kp), outlet = MistOutlet(line; k = k), delay = SuctionLine())

_cfg_loop(r, ref, cfg, Ts_in, speed) =
    evaporator_loop(r, ref; valve = cfg.valve(), delay = cfg.delay, outlet = cfg.outlet, Ts_in = Ts_in, speed = speed)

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
