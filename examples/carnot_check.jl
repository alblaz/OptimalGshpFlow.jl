#= Plausibility check of the modelled COP against the ideal cycle (user, 2026-12-22), and against
certified brine-to-water heat pumps (values and source: ROADMAP, "Season charge and Carnot check").

Two ratios, both COP/COP_ideal:
- `η_ref`: compressor only, against Carnot between the evaporating and condensing (dew) temperatures:
  compressor and cycle losses;
- `η_fluid`: against the ideal COP between the mean water and mean brine temperatures (Lorenz, arithmetic
  means), so the heat exchangers' temperature differences count too. With EN 14511's boundary
  (compressor + the pump power for the unit's own pressure drops, no borehole), to compare with
  certified COPs at 0/35: ideal COP 8.99 (brine 0/−3 °C, water 30/35 °C).

Usage:
    include("examples/carnot_check.jl")
    r290 = ClapeyronRefrigerant("R290")
    M = design_charge(r290; ΔTsub = 5.0).M
    report_carnot_rating(r290, M)
    pl = part_load_season(r290; charge = M, ignore = CHARGE_IGNORE)
    report_carnot_season(r290, pl, M)
=#
include(joinpath(@__DIR__, "charge_input.jl"))

ideal_cop(T_source, T_sink) = T_sink / (T_sink - T_source)

"""
    carnot_point(r, sc, Tb, Tw_in, Vf, M, u0 = nothing) -> NamedTuple or nothing

The charge-input cycle at one point: temperatures, COPs (compressor only; EN 14511's boundary; with
the borehole's pump power) and their ratios to the ideal COPs.
"""
function carnot_point(r, sc, Tb, Tw_in, Vf, M, u0 = nothing)
    S = cycle_system(r; Vf = Vf, Tb = Tb, Tw_in = Tw_in, compressor_model = sc, charge = M)
    s = u0 === nothing ? safe_solve(S, cycle_guess(S, Tb)) : safe_solve(S, u0)
    s.ok || (s = safe_solve(S, cycle_guess(S, Tb)))
    s.ok || return nothing
    c = cycle_point(S, s.u)
    ph = physical(S, s.u); n = ph.nodes
    es = evaporator_solution(S.components.evaporator, ph.evaporator, port_values(S, s.u, :evaporator))
    T_brine, T_water = (n.T_warm + n.T_cold) / 2, (Tw_in + n.Tw_out) / 2
    P_unit = circulator_power(BRINE_PUMP, Vf * DESIGN.Vs, pressure_drop(es, BRINE_PROPS), BRINE_PROPS.ρ(T_brine)).P1 + c.Pwater
    COP_ref, COP_fluid = ideal_cop(c.Te, c.T_dew), ideal_cop(T_brine, T_water)
    COP_comp, COP_EN = c.Q1 / c.W, c.Q1 / (c.W + P_unit)
    return (u = s.u, Q1 = c.Q1, W = c.W, Te = c.Te, Tc = c.T_dew, brine_in = n.T_warm, T_brine = T_brine, T_water = T_water,
            COP_comp = COP_comp, COP_EN = COP_EN, COP = c.COP1, COP_ref = COP_ref, COP_fluid = COP_fluid,
            η_ref = COP_comp / COP_ref, η_fluid = COP_EN / COP_fluid, η_system = c.COP1 / COP_fluid)
end

# the borehole wall temperature giving the brine inlet temperature `T_brine_in` (EN 14511: 0 °C)
function carnot_at_brine(r, sc, T_brine_in, Tw_in, Vf, M; tol = 0.01)
    Tb, u, p = T_brine_in + 3.0, nothing, nothing
    for _ in 1:8
        p = carnot_point(r, sc, Tb, Tw_in, Vf, M, u)
        p === nothing && return nothing
        abs(p.brine_in - T_brine_in) < tol && return p
        Tb += T_brine_in - p.brine_in
        u = p.u
    end
    return p
end

function report_carnot_rating(r, M; cases = (("on/off, full speed", 1.0, 1.0, 1.0), ("inverter, speed 1.0", DRIVE_EFFICIENCY, 1.0, 1.0),
                                             ("inverter, speed 0.75", DRIVE_EFFICIENCY, 0.75, 0.8), ("inverter, speed 0.5", DRIVE_EFFICIENCY, 0.5, 0.6)))
    println("brine in 0 °C, water in 30 °C (EN 14511's inlets)")
    @printf("%-22s %6s %6s %6s %6s %6s | %8s %6s | %6s %6s %7s\n", "case", "Q1", "Te", "Tc", "brine", "water", "COP comp", "COP EN",
            "η_ref", "η_flu", "ideal")
    for (name, ηd, speed, Vf) in cases
        sc = with_speed(ηd == 1 ? scroll_model(r) : with_drive(scroll_model(r), ηd), speed)
        p = carnot_at_brine(r, sc, 273.15, 303.15, Vf, M)
        p === nothing && (println(name, ": no solution"); continue)
        @printf("%-22s %6.0f %6.1f %6.1f %6.2f %6.2f | %8.2f %6.2f | %6.3f %6.3f %7.2f\n", name, p.Q1, p.Te - 273.15, p.Tc - 273.15,
                p.T_brine - 273.15, p.T_water - 273.15, p.COP_comp, p.COP_EN, p.η_ref, p.η_fluid, p.COP_fluid)
    end
end

"""
    report_carnot_season(r, pl, M)

The ratios in every bin of `pl` (`part_load_season` with the charge `M`; every 4 K printed), their
range, and the season's (ideal over actual electricity, backup and cycling losses not counted).
"""
function report_carnot_season(r, pl, M)
    for (mode, ops) in pl.modes
        sc = mode === :inverter ? with_drive(scroll_model(r), DRIVE_EFFICIENCY) : scroll_model(r)
        @printf("%s\n  %5s %5s %6s %6s %6s %6s | %6s %6s %6s\n", mode, "TOut", "speed", "Te", "Tc", "brine", "water", "η_ref", "η_flu", "η_sys")
        E, Er, Ef, Es = 0.0, 0.0, 0.0, 0.0       # compressor; ideal (refrigerant), ideal (fluids); compressor + pumps
        lo, hi = fill(Inf, 2), fill(-Inf, 2)
        for o in ops
            o.Q > 0 || continue
            p = carnot_point(r, with_speed(sc, o.speed), o.Tb, o.Tw_in, o.Vf, M, o.u)
            p === nothing && (@warn "carnot: no solution at $(o.TOut - 273.15)"; continue)
            q = min(o.Q, p.Q1) * o.hours
            E += q / p.COP_comp; Er += q / p.COP_ref; Ef += q / p.COP_fluid; Es += q / p.COP
            lo .= min.(lo, (p.η_ref, p.η_fluid)); hi .= max.(hi, (p.η_ref, p.η_fluid))
            round(Int, o.TOut - 273.15) % 4 == 0 || continue
            @printf("  %5.0f %5.2f %6.1f %6.1f %6.2f %6.2f | %6.3f %6.3f %6.3f\n", o.TOut - 273.15, o.speed, p.Te - 273.15, p.Tc - 273.15,
                    p.T_brine - 273.15, p.T_water - 273.15, p.η_ref, p.η_fluid, p.η_system)
        end
        @printf("  season: η_ref %.3f (bins %.3f–%.3f), η_fluid by bin %.3f–%.3f, with the pumps %.3f\n", Er / E, lo[1], hi[1], lo[2], hi[2], Ef / Es)
    end
end
