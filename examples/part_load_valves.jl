#= Part load with expansion valves (after 6b and 12b, user 2026-12-10): the season of `part_load.jl`
(Stockholm bins, inverter and on/off, optimal brine flow per bin) with the superheat set by the valves
of `valve.jl` instead of a perfect control at ΔTSUP = 3.5 K.

At part load the refrigerant flow falls (inverter: speed down to 0.3) and the evaporation warms: the
electronic valve's load-defined reference lowers the superheat with the opening; the thermostatic
valve follows its static characteristic (superheat set by the flow, the bulb pressure difference and
the condensing pressure). All cases share the heat demand (design output of the perfect control), so
the seasonal energies compare directly; the superheat pinch is accepted as in `valve.jl`.

Usage:
    include("examples/part_load_valves.jl")
    r290 = ClapeyronRefrigerant("R290")
    res = part_load_valves(r290; log = stdout); report_part_load_valves(res)
=#
include(joinpath(@__DIR__, "part_load.jl"))
include(joinpath(@__DIR__, "valve.jl"))

"""
    part_load_valves(r; cases = valve_cases(), modes = (:inverter, :onoff), log = devnull) -> Vector

`case => part_load_season(...)` for each valve case, the demand of the first case (perfect control).
"""
function part_load_valves(r; cases = valve_cases(), modes = (:inverter, :onoff), bins = read_bins(), log = devnull)
    out = Pair{String,Any}[]
    Qd = nothing
    for (name, valve) in cases
        _log(log, r.name, ": ", name)
        pl = Base.invokelatest(part_load_season, r; modes = modes, bins = bins, valve = valve, ignore = ("superheat pinch",), Qd = Qd,
                               log = log)                # per case: see valve_study
        Qd === nothing && (Qd = pl.Qd)
        push!(out, name => pl)
    end
    return out
end

# season totals per case and mode, then the bins of each case
function report_part_load_valves(res; bins = true)
    @printf("%-32s %-9s %6s %7s | %6s %6s %6s %6s | %8s\n", "case", "mode", "SCOP", "Δ[%]", "E kWh", "pumps", "backup", "Qmach", "ΔTsup h̄")
    ref = Dict(m => _season(ops).SCOP for (m, ops) in last(first(res)).modes)
    for (name, pl) in res, (mode, ops) in pl.modes
        s = _season(ops)
        @printf("%-32s %-9s %6.3f %+7.2f | %6.0f %6.0f %6.0f %6.0f | %8.2f\n", name, mode, s.SCOP, 100(s.SCOP / ref[mode] - 1),
                s.E / 1e3, s.Ep / 1e3, s.Eb / 1e3, pl.Qmachine, s.ΔTsup)
    end
    bins || return
    for (name, pl) in res
        println("\n", name); report_part_load(pl)
    end
end

function _season(ops)
    Q = sum(o.Q * o.hours for o in ops); E = sum(o.E * o.hours for o in ops)
    Ep = sum(o.Ep * o.hours for o in ops); Eb = sum(o.Eb * o.hours for o in ops)
    on = [o for o in ops if o.Q > 0]
    # superheat weighted by the compressor's running hours
    ΔTsup = sum(o.ΔTsup * o.run * o.hours for o in on) / sum(o.run * o.hours for o in on)
    return (SCOP = Q / E, E = E, Ep = Ep, Eb = Eb, ΔTsup = ΔTsup)
end
