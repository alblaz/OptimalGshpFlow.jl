# Closed-cycle dynamics (D2b): the circuit at rest with a given charge, the subcooling from it;
# conservation of mass (exact) and energy (the compressor's work) along dx/dt; a compressor-speed step
@testset "closed-cycle dynamics (D2b)" begin
    OG = OptimalGshpFlow
    r = SPL_R290
    brine = SecondaryFluid(range(-15. + 273.15, 30 + 273.15, length = 40), "INCOMP::MEA-28%")
    water = SecondaryFluid(range(273.15 + 5, 273.15 + 70, length = 40), "Water")
    phx = PlateHeatExchanger(1.0, 0.5, 0.15)
    d = condenser_design(7641.0, 313.15, 303.15, 308.15, water)
    cphx = PlateHeatExchanger(d.A, 0.5, 0.15; b = 0.002, ϕ = 1.189, β = 60.)
    pc = PropsSI("P", "T", 313.15, "Q", 0, "R290")
    h_in = h_bubble(r, pc) - cp_bubble(r, pc) * 2.0
    sc = ScrollCompressor(Vs = 1.3e-3)
    de = DynamicEvaporator(refrigerant = r, secondaryfluid = brine, plateheatexchanger = phx, Vs = 3e-4, G_void = 8.0)
    eev = PIValve(ElectronicValve(r, 6000.0, 273.15, 313.15); SH_set = 4.0)
    Ts0, Tw0 = 275.15, 303.15
    # the components at rest, made consistent by iterating the condensing pressure (the evaporator
    # loop at (pc, 2 K subcooling), the condenser with its flows), then the circuit at their charge
    dc = DynamicCondenser(refrigerant = r, secondaryfluid = water, plateheatexchanger = cphx, Vs = d.Vs, G_void = 8.0)
    pe = PropsSI("P", "T", 266.0, "Q", 1, "R290")
    xe = [pe, 0.75, h_pT(r, pe, 271.0), 268.0, 273.0, 271.0, 0.0]
    xc = [pc, 0.15, 0.75, h_in, 318.0, 312.0, 306.0]
    pck = pc
    for _ in 1:4
        hk = h_bubble(r, pck) - cp_bubble(r, pck) * 2.0
        Lk = EvaporatorValveLoop(evaporator = de, compressor = sc, valve = eev, pc = pck, h_in = hk, Ts_in = t -> Ts0, speed = t -> 1.0)
        xe, _ = newton_solve((du, x) -> steady_residual!(du, x, Lk), xe; tol = 1e-12)
        lk = loop_state(Lk, xe, 0.0)
        hd = OG.compressor_state(sc, r, xe[1], lk.Tout, 0.0, pck, lk.m_out).h_out
        CLk = CondenserLoop(condenser = dc, m_in = t -> lk.m_out, h_in = t -> hd, m_out = t -> lk.m_out, Tw_in = t -> Tw0)
        xc, _ = newton_solve((du, x) -> steady_residual!(du, x, CLk; h_out = hk), [pck; xc[2:3]; hk; xc[5:7]]; tol = 1e-10)
        pck = xc[1]
    end
    HP = HeatPumpLoop(evaporator = de, condenser = dc, compressor = sc, valve = eev, Ts_in = t -> Ts0, Tw_in = t -> Tw0, speed = t -> 1.0)
    @test dynamic_state_names(HP) == (:p, :ξ, :h_out, :Tw1, :Tw2, :T_s, :I, :p_c, :ζ1, :ζ2, :h_c, :Tw1_c, :Tw2_c, :Tw3_c)
    M0 = OG._inventory(HP, [xe; xc])[1]
    x0, its0 = newton_solve((du, x) -> steady_residual!(du, x, HP; M = M0), [xe; xc]; tol = 1e-10)
    @test its0 > 0
    dx = zeros(14); dynamics!(dx, x0, HP, 0.0)
    @test maximum(abs, dx[2:end]) < 1e-6 && abs(dx[1]) < 1e-2
    ls = loop_state(HP, x0, 0.0)
    @test isapprox(ls.ΔTsub, 2.0; atol = 0.1) && isapprox(ls.Q_h, ls.evaporator.Qr1 + ls.evaporator.Qr2 + ls.m_comp * (ls.h_dis - x0[3]); rtol = 1e-6)
    # at rest in the normal configuration no switch is near: both conditions negative
    g = switch_conditions(HP, x0, CycleMode(TwoZone, Subcooled), 1e-2)
    @test g[1] < 0 && g[2] < 0
    # less charge: the subcooling falls (the circuit's rest state at the new charge)
    xm, itm = newton_solve((du, x) -> steady_residual!(du, x, HP; M = M0 - 0.005), x0; tol = 1e-10)
    @test itm > 0 && 0 < loop_state(HP, xm, 0.0).ΔTsub < ls.ΔTsub
    # conservation along dx/dt off the rest state: mass exactly, energy with the compressor's work
    xp = copy(x0); xp[2] -= 0.02; xp[9] += 0.01; xp[7] += 10.0
    dynamics!(dx, xp, HP, 0.0)
    lp = loop_state(HP, xp, 0.0)
    J = dderivative(τ -> collect(OG._inventory(HP, xp .+ τ .* dx)), 0.0)
    @test abs(J[1]) < 1e-10
    @test isapprox(J[2], lp.evaporator.Qr1 + lp.evaporator.Qr2 + lp.m_comp * (lp.h_dis - xp[3]) - sum(lp.condenser.Qr); rtol = 1e-8)
    # a compressor-speed step: the charge conserved, a new rest state with less heat
    HPs = HeatPumpLoop(evaporator = de, condenser = dc, compressor = sc, valve = eev, Ts_in = t -> Ts0, Tw_in = t -> Tw0, speed = t -> t < 10 ? 1.0 : 0.8)
    sol = simulate(HPs, x0, (0.0, 600.0); tstops = [10.0], saveat = [600.0], reltol = 1e-6, abstol = 1e-8)
    @test OrdinaryDiffEqRosenbrock.SciMLBase.successful_retcode(sol.retcode)
    @test isapprox(OG._inventory(HPs, sol.u[end], 600.0)[1], M0; rtol = 1e-6)
    l6 = loop_state(HPs, sol.u[end], 600.0)
    @test l6.Q_h < 0.9 * ls.Q_h && isapprox(l6.evaporator.SH, 4.0; atol = 0.05)
end
