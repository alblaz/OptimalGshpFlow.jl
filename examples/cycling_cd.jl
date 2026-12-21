#= Cycling degradation coefficient Cd from the dynamic closed cycle (D2c-2b, user 2026-12-16): the
reference machine (R290, Te ≈ −9 °C, Tc ≈ 37 °C, `reference_point` at Tb 0 °C) with its compressor shell
(`CompressorShell`, generic), cycled with the on-time fixed by a controller's minimum run time `t_on`
and the stop `t_on (1 − CR)/CR`; the periodic cycle (the shell's start temperature settled); Cd from
EN 14825's `COP_cyc/COP_ss = CR/(Cd CR + 1 − Cd)` ([`degradation_coefficient`](@ref)).

Usage (≈ 2 min setup, ≈ 30 s per point):
    include("examples/cycling_cd.jl")
    cd_table(; t_on = 600.0)          # per point: CR (by energy), Cd, COP_ratio, T_shell at the start
Other operating points (2026-12-21): `cycling_machine(; Tb, Tw_in, Vf, speed, Kp = :schedule)`, e.g.
the season's cycling bins in `CD_POINTS` (on/off at full speed, the inverter at its minimum speed):
    p = CD_POINTS.inverter_mid
    cd_table(cycling_machine(; p..., Kp = :schedule))
The tables are in examples/part_load.jl (`CD_MODEL_ONOFF`, `CD_MODEL_INVERTER`).
=#
include(joinpath(@__DIR__, "dynamic_evaporator.jl"))

# the closed cycle at an operating point (borehole Tb, water inlet Tw_in, brine flow Vf × design,
# compressor speed), with the shell (the charge from the components' rest). Superheat PI gain
# `Kp`: given, or `:schedule`, the gain schedule of examples/hunting_map.jl (Kp = 0.0025 × ṁ [g/s],
# gain margin 2; ≈ 0.05 at the reference point): at minimum speed a fixed 0.05 would hunt
function cycling_machine(; r = ClapeyronRefrigerant("R290"), shell = CompressorShell(), Tb = 273.15, Tw_in = TW_IN, Vf = 0.6,
                         speed = 1.0, Kp = 0.05, charge_margin = 0.0)
    ref = reference_point(r; Tb = Tb, Vf = Vf, Tw_in = Tw_in, sc = with_speed(scroll_model(r), speed))
    n = physical(ref.S, ref.u).nodes
    kp = Kp === :schedule ? 0.0025 * 1e3 * ref.m : Kp
    L = evaporator_loop(r, ref; valve = eev(r; SH_set = 3.5, Kp = kp), delay = SuctionLine(), speed = t -> speed)
    xe = steady_state(L, initial_state(L, ref)); le = loop_state(L, xe, 0.0)
    dc = DynamicCondenser(refrigerant = r, secondaryfluid = WATER, plateheatexchanger = CPHX, Vs = CONDENSER_DESIGN.Vs,
                          G_void = OptimalGshpFlow.channel_mass_flux(CPHX, n.m), secondary_htc = WATER_HTC)
    hdis = OptimalGshpFlow.compressor_state(ref.sc, r, xe[1], le.Tout, 0.0, ref.pc, le.m_out).h_out
    CL = CondenserLoop(condenser = dc, m_in = t -> le.m_out, h_in = t -> hdis, m_out = t -> le.m_out, Tw_in = t -> n.Tw_in)
    hsub = ref.h_liq - cp_bubble(r, ref.pc) * 2.0
    Tsat = T_dew(r, ref.pc)
    xc = solve(NonlinearProblem((res, x, _) -> steady_residual!(res, x, CL; h_out = hsub),
                                [ref.pc, 0.15, 0.75, hsub, Tsat + 5, Tsat - 1, n.Tw_in + 1]), NEWTON_BT; abstol = 1e-10).u
    mk(valve, sh, oil = nothing) = HeatPumpLoop(evaporator = L.evaporator, condenser = dc, compressor = ref.sc, valve = valve, delay = SuctionLine(),
                                                Ts_in = t -> ref.Ts_in, Tw_in = t -> n.Tw_in, speed = t -> speed, shell = sh, oil = oil)
    H0 = mk(L.valve, nothing)
    x0 = [xe; xc; hdis; xc[4]]
    M0 = OptimalGshpFlow._inventory(H0, x0)[1]
    xs = solve(NonlinearProblem((res, x, _) -> steady_residual!(res, x, H0; M = M0), x0), NEWTON_BT; abstol = 1e-10).u
    M = (1 + charge_margin) * M0                            # the charge above the design point's (2 K subcooling)
    nc = ceil(Int, abs(charge_margin) / 0.025)
    for f in (1:nc) ./ nc                                   # continuation in the charge
        xs = solve(NonlinearProblem((res, x, _) -> steady_residual!(res, x, H0; M = M0 + f * (M - M0)), xs), NEWTON_BT; abstol = 1e-10).u
    end
    Hk = mk(L.valve, shell)
    xk = solve(NonlinearProblem((res, x, _) -> steady_residual!(res, x, Hk; M = M), [xs; 340.0]), NEWTON_BT; abstol = 1e-10).u
    lk = loop_state(Hk, xk, 0.0)
    return (mk = mk, valve = L.valve, x = xk, Q = lk.Q_h, W = lk.W, y = lk.evaporator.y, shell = shell, T_shell = xk[end],
            m = ref.m, Te = ref.Te, Kp = kp, M = M, Tc = lk.Tc, subcooling = lk.condenser.Tb - lk.condenser.T_out)
end

# the periodic cycle at the run fraction CR (on-time t_on, start opening 0.02 below the running one held 30 s)
# (`oil`: an OilSump, the machine's state `m.x` then with the dissolved mass, see examples/oil_outgassing.jl)
function cycling_cd(m, CR, t_on; n = 14, t_hold = 30.0, oil = nothing)
    t_off = t_on * (1 - CR) / CR
    v = m.valve
    valve = PIValve(v.model; SH_set = v.SH_set, Kp = v.Kp, Ti = v.Ti, τs = v.τs, y0 = v.y0, y_min = v.y_min,
                    hold = PeriodicHold(m.y - 0.02, t_hold, t_on + t_off; t0 = t_off))
    cyc, _ = simulate_onoff(m.mk(valve, m.shell, oil), m.x, t_on, t_off, n; reltol = 1e-6, abstol = 1e-8)
    c = cyc[end]
    return (degradation_coefficient(c.Q, c.W, t_on + t_off, m.Q, m.W)..., T_shell = c.T_shell, retcode = c.retcode)
end

cd_table(m = cycling_machine(); t_on = 600.0, CRs = (0.05, 0.1, 0.2, 0.35, 0.5, 0.75)) =
    [(CR = CR, cycling_cd(m, CR, t_on)...) for CR in CRs]

# operating points of the season's cycling bins (examples/part_load.jl, R290, Stockholm): the bin's
# Tb, water inlet and optimal brine flow; on/off at full speed, the inverter at its minimum speed
const CD_POINTS = (reference = (Tb = 273.15, Tw_in = 303.15, Vf = 0.6, speed = 1.0),
                   onoff_cold = (Tb = 273.75, Tw_in = 299.75, Vf = 0.5, speed = 1.0),   # outdoor −6 °C
                   onoff_mid = (Tb = 277.95, Tw_in = 297.15, Vf = 0.6, speed = 1.0),    # +3 °C
                   onoff_warm = (Tb = 282.05, Tw_in = 294.55, Vf = 0.9, speed = 1.0),   # +12 °C
                   inverter_mid = (Tb = 279.25, Tw_in = 296.25, Vf = 0.3, speed = 0.3), # +6 °C
                   inverter_warm = (Tb = 282.05, Tw_in = 294.55, Vf = 0.4, speed = 0.3)) # +12 °C
