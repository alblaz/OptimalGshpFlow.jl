#= Superheat at high evaporating temperature (user 2026-12-15, from manufacturers: the superheat is
larger at high evaporating temperature). Three causes, separated with the valve limits of the
dynamic loop (steady states):
1. the electronic valve fully open: the required opening ∝ ṁ/√(ρ Δp) grows with Te (more suction
   density, less pressure difference); beyond y = 1 the evaporator is starved and the superheat rises;
2. the thermostatic valve's proportional droop: SH = SS + OS × lift, the lift growing with the
   load; up to the stroke (end stop), then starved as (1);
3. the MOP: the drivers' MOP function (EEV) or a MOP bulb charge (TXV) caps the evaporating
   pressure; the superheat rises instead.
Sweep: brine inlet × condensing temperature (the valve Δp) for valve configurations; at each point
the superheat, Te, the opening (lift) and the active limit.

Usage:
    include("examples/superheat_high_te.jl")
    r = ClapeyronRefrigerant("R290"); ref = reference_point(r; Tb = 273.15, Vf = 0.6)
    rows = superheat_sweep(r, ref, eev_cfg(r); log = "sh_high_te.log")
=#
include(joinpath(@__DIR__, "hunting_map.jl"))
const OG_ = OptimalGshpFlow

# the reference point with another condensing temperature (saturated liquid at the valve)
function with_condensing(r, ref, Tc)
    pc = OG_._p_bubble(r, Tc)
    return merge(ref, (pc = pc, h_liq = h_bubble(r, pc)))
end

# valve configurations: the generic valves of examples/dynamic_evaporator.jl, resized by `size`
function eev_cfg(r; size = 1.0, SH_set = 3.5, Kp = 0.05, T_mop = Inf, name = "EEV ×$(size)" * (isfinite(T_mop) ? " MOP $(round(T_mop - 273.15, digits = 1)) °C" : ""))
    v0 = ElectronicValve(r, DESIGN.Qnom, DESIGN.Te, TCOND)
    v = ElectronicValve(C = v0.C * size, SH_close = v0.SH_close, SH_min = v0.SH_min, SH_max = v0.SH_max, y_close = v0.y_close, ε = v0.ε)
    return (name = name, valve = () -> PIValve(v; SH_set = SH_set, Kp = Kp, T_mop = T_mop), outlet = NoMist(), delay = SuctionLine(),
            kind = :eev, T_mop = T_mop)
end
function txv_cfg(r; size = 1.0, stroke = 1.5, T_mop = Inf, τ = 20.0,
                 name = "TXV ×$(size) stroke $(stroke)" * (isfinite(T_mop) ? " MOP $(round(T_mop - 273.15, digits = 1)) °C" : ""))
    v = scaled_txv(r; scale = size, τ = τ)
    return (name = name, valve = () -> BulbTXV(v.model; τ = τ, stroke = stroke, T_mop = T_mop), outlet = NoMist(), delay = SuctionLine(),
            kind = :txv, T_mop = T_mop, stroke = stroke)
end

# the active limit at a steady state
function _limit(cfg, ls, v)
    if cfg.kind === :eev
        cap = OG_._mop_cap(v, ls.Te, ls.y)
        ls.y > 0.98 && return "fully open"
        isfinite(cfg.T_mop) && cap < 0.98 && ls.y > cap - 0.02 && return "MOP"
        return "free"
    else
        m = v.model
        lift = (OG_._txv_lift(v, ls.SH_meas) - m.SS) / m.OS
        isfinite(cfg.T_mop) && ls.SH - ls.SH_meas > 0.5 && return "MOP"   # the bulb signal capped
        lift > 0.98 * cfg.stroke && return "end stop"
        return "droop"
    end
end

"""
    superheat_sweep(r, ref, cfg; Ts = 273.15 .+ (0:5:30), Tc = 273.15 .+ (30.0, 40.0, 50.0), speed = 1.0, log = nothing)

Steady states of the loop with the valve `cfg` (`eev_cfg`, `txv_cfg`) over brine inlet `Ts` and
condensing temperature `Tc` (continuation in Ts upwards from the reference point): superheat, Te,
opening (EEV) or lift (TXV) and the active limit.
"""
function superheat_sweep(r, ref, cfg; Ts = 273.15 .+ (0:5:30), Tc = 273.15 .+ (30.0, 40.0, 50.0), speed = 1.0, log = nothing)
    say(s) = (println(s); log === nothing || open(io -> println(io, s), log, "a"))
    rows = NamedTuple[]
    for tc in Tc
        refc = with_condensing(r, ref, tc)
        L0 = _cfg_loop(r, refc, cfg, t -> ref.Ts_in, t -> 1.0)
        x = try steady_state(L0, initial_state(L0, refc)) catch; steady_state(L0, initial_state(L0, ref)) end
        at = (ref.Ts_in, 1.0)
        for T in Ts
            line = try
                x = continue_to(r, refc, cfg, x, at, (T, speed)); at = (T, speed)
                L = _cfg_loop(r, refc, cfg, t -> T, t -> speed)
                ls = loop_state(L, x, 0.0)
                v = L.valve
                op = cfg.kind === :eev ? ls.y : (OG_._txv_lift(v, ls.SH_meas) - v.model.SS) / v.model.OS
                lim = _limit(cfg, ls, v)
                push!(rows, (Tc = tc, Ts = T, Te = ls.Te, SH = ls.SH, opening = op, limit = lim, Q = ls.Qr1 + ls.Qr2, m = ls.m_out, Δp = refc.pc - x[1]))
                string(rpad(cfg.name, 28), " Tc ", round(Int, tc - 273.15), " B", round(Int, T - 273.15), ": Te ", round(ls.Te - 273.15, digits = 1), " °C  SH ",
                       round(ls.SH, digits = 2), " K  ", cfg.kind === :eev ? "y " : "lift ", round(op, digits = 3), "  Δp ", round((refc.pc - x[1]) / 1e5, digits = 2),
                       " bar  Q ", round(ls.Qr1 + ls.Qr2), " W  [", lim, "]")
            catch e
                string(rpad(cfg.name, 28), " Tc ", round(Int, tc - 273.15), " B", round(Int, T - 273.15), ": failed ", first(sprint(showerror, e), 80))
            end
            say(line)
        end
    end
    return rows
end
