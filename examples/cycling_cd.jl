#= Cycling degradation coefficient Cd from the dynamic closed cycle (D2c-2b, user 2026-12-16): the
reference machine (R290, Te ≈ −9 °C, Tc ≈ 37 °C, `reference_point` at Tb 0 °C) with its compressor shell
(`CompressorShell`, generic), cycled with the on-time fixed by a controller's minimum run time `t_on`
and the stop `t_on (1 − CR)/CR`; the periodic cycle (the shell's start temperature settled); Cd from
EN 14825's `COP_cyc/COP_ss = CR/(Cd CR + 1 − Cd)` ([`degradation_coefficient`](@ref)).

Usage (≈ 2 min setup, ≈ 30 s per point):
    include("examples/cycling_cd.jl")
    cd_table(; t_on = 600.0)          # per point: CR (by energy), Cd, COP_ratio, T_shell at the start
=#
include(joinpath(@__DIR__, "dynamic_evaporator.jl"))

# the closed cycle at the reference point at rest, with the shell (the charge from the components' rest)
function cycling_machine(; r = ClapeyronRefrigerant("R290"), shell = CompressorShell())
    ref = reference_point(r; Tb = 273.15, Vf = 0.6)
    n = physical(ref.S, ref.u).nodes
    L = evaporator_loop(r, ref; valve = eev(r; SH_set = 3.5, Kp = 0.05), delay = SuctionLine())
    xe = steady_state(L, initial_state(L, ref)); le = loop_state(L, xe, 0.0)
    dc = DynamicCondenser(refrigerant = r, secondaryfluid = WATER, plateheatexchanger = CPHX, Vs = CONDENSER_DESIGN.Vs,
                          G_void = OptimalGshpFlow.channel_mass_flux(CPHX, n.m), secondary_htc = WATER_HTC)
    hdis = OptimalGshpFlow.compressor_state(ref.sc, r, xe[1], le.Tout, 0.0, ref.pc, le.m_out).h_out
    CL = CondenserLoop(condenser = dc, m_in = t -> le.m_out, h_in = t -> hdis, m_out = t -> le.m_out, Tw_in = t -> n.Tw_in)
    hsub = ref.h_liq - cp_bubble(r, ref.pc) * 2.0
    Tsat = T_dew(r, ref.pc)
    xc = solve(NonlinearProblem((res, x, _) -> steady_residual!(res, x, CL; h_out = hsub),
                                [ref.pc, 0.15, 0.75, hsub, Tsat + 5, Tsat - 1, n.Tw_in + 1]), NEWTON_BT; abstol = 1e-10).u
    mk(valve, sh) = HeatPumpLoop(evaporator = L.evaporator, condenser = dc, compressor = ref.sc, valve = valve, delay = SuctionLine(),
                                 Ts_in = t -> ref.Ts_in, Tw_in = t -> n.Tw_in, speed = t -> 1.0, shell = sh)
    H0 = mk(L.valve, nothing)
    x0 = [xe; xc; hdis; xc[4]]
    M0 = OptimalGshpFlow._inventory(H0, x0)[1]
    xs = solve(NonlinearProblem((res, x, _) -> steady_residual!(res, x, H0; M = M0), x0), NEWTON_BT; abstol = 1e-10).u
    Hk = mk(L.valve, shell)
    xk = solve(NonlinearProblem((res, x, _) -> steady_residual!(res, x, Hk; M = M0), [xs; 340.0]), NEWTON_BT; abstol = 1e-10).u
    lk = loop_state(Hk, xk, 0.0)
    return (mk = mk, valve = L.valve, x = xk, Q = lk.Q_h, W = lk.W, y = lk.evaporator.y, shell = shell)
end

# the periodic cycle at the run fraction CR (on-time t_on, start opening 0.02 below the running one held 30 s)
function cycling_cd(m, CR, t_on; n = 14, t_hold = 30.0)
    t_off = t_on * (1 - CR) / CR
    v = m.valve
    valve = PIValve(v.model; SH_set = v.SH_set, Kp = v.Kp, Ti = v.Ti, τs = v.τs, y0 = v.y0, y_min = v.y_min,
                    hold = PeriodicHold(m.y - 0.02, t_hold, t_on + t_off; t0 = t_off))
    cyc, _ = simulate_onoff(m.mk(valve, m.shell), m.x, t_on, t_off, n; reltol = 1e-6, abstol = 1e-8)
    c = cyc[end]
    return (degradation_coefficient(c.Q, c.W, t_on + t_off, m.Q, m.W)..., T_shell = c.T_shell, retcode = c.retcode)
end

cd_table(m = cycling_machine(); t_on = 600.0, CRs = (0.05, 0.1, 0.2, 0.35, 0.5, 0.75)) =
    [(CR = CR, cycling_cd(m, CR, t_on)...) for CR in CRs]
