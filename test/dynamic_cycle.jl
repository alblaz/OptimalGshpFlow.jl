# Closed-cycle dynamics (D2b): the circuit at rest with a given charge, the subcooling from it;
# conservation of mass (exact) and energy (the compressor's work) along dx/dt; a compressor-speed step
@testset "closed-cycle dynamics (D2b)" begin
    OG = OptimalGshpFlow
    r = SPL_R290
    brine = SecondaryFluid(range(-15. + 273.15, 30 + 273.15, length = 40), "INCOMP::MEA-28%")
    water = SecondaryFluid(range(273.15 + 5, 273.15 + 70, length = 40), "Water")
    phx = PlateHeatExchanger(1.0, 0.5, 0.15)
    d = condenser_design(7641.0, 313.15, 303.15, 308.15, water; U = 2000.)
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
    pck, hd = pc, 0.0
    for _ in 1:4
        hk = h_bubble(r, pck) - cp_bubble(r, pck) * 2.0
        Lk = EvaporatorValveLoop(evaporator = de, compressor = sc, valve = eev, pc = pck, h_in = hk, Ts_in = t -> Ts0, speed = t -> 1.0)
        xe, _ = newton_solve((du, x) -> steady_residual!(du, x, Lk), xe; tol = 1e-12)
        lk = loop_state(Lk, xe, 0.0)
        hdk = OG.compressor_state(sc, r, xe[1], lk.Tout, 0.0, pck, lk.m_out).h_out
        CLk = CondenserLoop(condenser = dc, m_in = t -> lk.m_out, h_in = t -> hdk, m_out = t -> lk.m_out, Tw_in = t -> Tw0)
        xc, _ = newton_solve((du, x) -> steady_residual!(du, x, CLk; h_out = hk), [pck; xc[2:3]; hk; xc[5:7]]; tol = 1e-10)
        pck, hd = xc[1], hdk
    end
    HP = HeatPumpLoop(evaporator = de, condenser = dc, compressor = sc, valve = eev, Ts_in = t -> Ts0, Tw_in = t -> Tw0, speed = t -> 1.0)
    @test dynamic_state_names(HP) == (:p, :ξ, :h_out, :Tw1, :Tw2, :T_s, :I, :p_c, :ζ1, :ζ2, :h_c, :Tw1_c, :Tw2_c, :Tw3_c, :h_dl, :h_ll)
    xl = [xe; xc; hd; xc[4]]                                           # the lines at the discharge and the outlet
    M0 = OG._inventory(HP, xl)[1]
    x0, its0 = newton_solve((du, x) -> steady_residual!(du, x, HP; M = M0), xl; tol = 1e-10)
    @test its0 > 0
    dx = zeros(16); dynamics!(dx, x0, HP, 0.0)
    @test maximum(abs, dx[2:14]) < 1e-4                                 # Pa/s, J/(kg s), K/s: at rest
    @test abs(dx[1]) < 1e-2
    @test maximum(abs, dx[15:16]) < 1e-2                                # the lines, J/(kg s)
    ls = loop_state(HP, x0, 0.0)
    @test isapprox(ls.ΔTsub, 2.0; atol = 0.1) && isapprox(ls.Q_h, ls.evaporator.Qr1 + ls.evaporator.Qr2 + ls.m_comp * (ls.h_dis - x0[3]); rtol = 1e-6)
    # at rest in the normal configuration no switch is near: both conditions negative
    g = switch_conditions(HP, x0, CycleMode(TwoZone, Subcooled), 1e-2)
    @test g[1] < 0 && g[2] < 0
    # less charge: the subcooling falls (the circuit's rest state at the new charge)
    xm, itm = newton_solve((du, x) -> steady_residual!(du, x, HP; M = M0 - 0.005), x0; tol = 1e-10)
    @test itm > 0 && 0 < loop_state(HP, xm, 0.0).ΔTsub < ls.ΔTsub
    # conservation along dx/dt off the rest state: mass exactly, energy with the compressor's work
    xp = copy(x0); xp[2] -= 0.02; xp[9] += 0.01; xp[7] += 10.0; xp[15] -= 5e3; xp[16] += 2e3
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
    # start-up after a long stop (D2c-1): each side with its charge at the stop, saturated at the brine
    # and water temperatures; a start opening below the running one held for 30 s, then the controller
    Me, Mc = side_charges(HP, x0)
    @test isapprox(Me + Mc, M0; rtol = 1e-12) && 0 < Me < Mc
    ys = ls.evaporator.y - 0.02
    eevh = PIValve(ElectronicValve(r, 6000.0, 273.15, 313.15); SH_set = 4.0, hold = t -> t < 30 ? ys : NaN)
    HPh = HeatPumpLoop(evaporator = de, condenser = dc, compressor = sc, valve = eevh, Ts_in = t -> Ts0, Tw_in = t -> Tw0, speed = t -> 1.0)
    xr, mdr = rest_state(HPh, Me, Mc; y_start = ys)
    lr = loop_state(HPh, xr, 0.0, mdr)
    @test isapprox(OG._inventory(HPh, xr, 0.0, mdr)[1], M0; rtol = 1e-10)
    @test isapprox(lr.Tc, Tw0; atol = 1e-6) && isapprox(lr.evaporator.Te, Ts0; atol = 1e-6) && isapprox(lr.evaporator.y, ys; atol = 1e-12)
    solh = simulate(HPh, xr, (0.0, 600.0); mode = mdr, δ = 1e-2, tstops = [30.0], saveat = [29.99, 30.01, 600.0], reltol = 1e-6, abstol = 1e-8)
    wh = solh.prob.p
    @test OrdinaryDiffEqRosenbrock.SciMLBase.successful_retcode(solh.retcode) && mode_at(wh, 600.0) == CycleMode(TwoZone, Subcooled)
    # the controller takes over without a bump (its integrator tracked the held opening)
    @test isapprox(loop_state(wh, solh.u[2], 30.01).evaporator.y, loop_state(wh, solh.u[1], 29.99).evaporator.y; atol = 2e-3)
    @test isapprox(OG._inventory(HPh, solh.u[end], 600.0)[1], M0; rtol = 3e-6)         # the integrator's error (exact along dx/dt)
    lh = loop_state(wh, solh.u[end], 600.0)
    @test isapprox(lh.Q_h, ls.Q_h; rtol = 5e-3) && isapprox(lh.evaporator.SH, 4.0; atol = 0.05)
    # the compressor's thermal mass (D2c-2): without a shell its loss to the air is the fraction ξ of
    # the shaft power; with one, at rest its balance closes (losses = suction heating + loss to the air)
    @test isapprox(ls.Q_amb, sc.ξ * ls.W; rtol = 1e-10) && isapprox(ls.W_loss - ls.Q_su, ls.Q_amb; rtol = 1e-10)
    HPk = HeatPumpLoop(evaporator = de, condenser = dc, compressor = sc, valve = eev, Ts_in = t -> Ts0, Tw_in = t -> Tw0, speed = t -> 1.0,
                       shell = CompressorShell())
    @test dynamic_state_names(HPk)[end] == :T_k
    xk, itk = newton_solve((du, x) -> steady_residual!(du, x, HPk; M = M0), [x0; 340.0]; tol = 1e-10)
    lk = loop_state(HPk, xk, 0.0)
    @test itk > 0 && xk[end] > lk.Tc && isapprox(lk.W_loss, lk.Q_su + lk.Q_amb; rtol = 1e-8)
    @test isapprox(lk.W, ls.W; rtol = 0.02) && lk.Q_h < ls.Q_h      # the same compressor, more loss to the air
    dk = zeros(17); dynamics!(dk, xk, HPk, 0.0)
    @test maximum(abs, dk[[2:7; 9:14]]) < 1e-4 && abs(dk[8]) < 1e-2 && abs(dk[17]) < 1e-6   # Pa/s for p_c
    # a cold shell after a long stop warms up, taking heat from the suction gas: the discharge line cools
    xkr, mdk = rest_state(HPk, Me, Mc; y_start = ys, T_shell = 293.15)
    @test xkr[end] == 293.15 && isapprox(OG._inventory(HPk, xkr, 0.0, mdk)[1], M0; rtol = 1e-10)
    xkc = copy(xk); xkc[end] = 293.15
    dynamics!(dk, xkc, HPk, 0.0)
    @test dk[17] > 0 && dk[15] < 0
    # on/off cycling (D2c-2b): the shell cools over a stop; a periodic start opening; the degradation coefficient
    @test isapprox(shell_after_stop(HPk, 350.0, HPk.shell.C / HPk.shell.UA_amb), 293.15 + (350.0 - 293.15) / ℯ; rtol = 1e-12)
    @test shell_after_stop(HPh, 350.0, 600.0) === nothing
    ph = PeriodicHold(0.4, 30.0, 1200.0; t0 = 600.0)
    @test ph(610.0) == 0.4 && isnan(ph(700.0)) && ph(1810.0) == 0.4 && isnan(ph(100.0))
    @test isapprox(degradation_coefficient(0.5 * 3600 * 5e3, 0.5 * 3600 * 1.25e3, 3600.0, 5e3, 1.25e3).Cd, 1.0; rtol = 1e-12)
    dg = degradation_coefficient(0.5 * 3600 * 5e3, 0.5 * 3600 * 1.25e3 / (0.5 / (0.9 * 0.5 + 0.1)), 3600.0, 5e3, 1.25e3)
    @test isapprox(dg.Cd, 0.9; rtol = 1e-12) && isapprox(dg.CR, 0.5; rtol = 1e-12)
    # one start from the rest state at the stop's charges (the held opening of the start-up above): the
    # heat and energy of the run, short of the steady values by the start-up's deficit
    cyc, solc = simulate_onoff(HPh, x0, 120.0, 0.0, 1; reltol = 1e-6, abstol = 1e-8)
    c1 = cyc[1]
    @test OrdinaryDiffEqRosenbrock.SciMLBase.successful_retcode(c1.retcode) && isapprox(c1.M_e + c1.M_c, M0; rtol = 1e-12)
    @test 0.95 * 120 * ls.Q_h < c1.Q < 120 * ls.Q_h && 0.95 * 120 * ls.W < c1.W < 1.05 * 120 * ls.W

    # refrigerant dissolved in the oil (D2c-8), the oil a thermal node: running, the oil between the suction
    # gas and the shell at its solubility (the charge with it: a fixed point on the dissolved mass); mass
    # conserved with M_d along dx/dt; a supersaturated oil desorbs into the suction and cools
    osump = OilSump()
    HPo = HeatPumpLoop(evaporator = de, condenser = dc, compressor = sc, valve = eev, Ts_in = t -> Ts0, Tw_in = t -> Tw0, speed = t -> 1.0,
                       shell = CompressorShell(C = 25 * 480), oil = osump)
    @test dynamic_state_names(HPo)[(end - 2):end] == (:T_k, :T_o, :M_d)
    To0 = (osump.UA_ko * xk[17] + osump.UA_os * lk.evaporator.Tout) / (osump.UA_ko + osump.UA_os)   # the oil's balance at the shell's point
    xo = [xk; To0; oil_equilibrium(osump, r, xk[1], To0)]
    Mo = M0
    for _ in 1:3
        Mo = M0 + xo[19]
        xo, _ = newton_solve((du, x) -> steady_residual!(du, x, HPo; M = Mo), xo; tol = 1e-10)
    end
    lo = loop_state(HPo, xo, 0.0)
    wo = xo[19] / (xo[19] + OptimalGshpFlow.oil_mass(osump.oil))
    @test lo.evaporator.Tout < xo[18] < xo[17] && 0.05 < wo < 0.15 && abs(lo.m_des) < 1e-10
    @test isapprox(lo.W_loss, lo.Q_su + lo.Q_amb; rtol = 1e-8) && lo.Q_os > 0
    @test isapprox(OG._inventory(HPo, xo)[1], Mo; rtol = 1e-9) && isapprox(Mo - xo[19], M0; rtol = 1e-2)
    xs = copy(xo); xs[19] = 2xo[19]
    do19 = zeros(19); dynamics!(do19, xs, HPo, 0.0)
    ld = loop_state(HPo, xs, 0.0)
    @test ld.m_des > 0 && do19[19] == -ld.m_des && do19[18] < 0
    @test abs(dderivative(τ -> OG._inventory(HPo, xs .+ τ .* do19)[1], 0.0)) < 1e-10
    # a stop: the shell cools to the air; the oil, no longer cooled by the gas, warms toward it and its
    # content changes slowly (quiescent); after a long stop all at the air temperature, the oil at its
    # solubility there; the rest state's default
    xor, _ = rest_state(HPo, Me, Mc; y_start = ys, T_shell = 293.15)
    Meq = oil_equilibrium(osump, r, xor[1], 293.15)
    @test xor[18] == 293.15 && xor[19] ≈ Meq && Meq > xo[19]
    M1, Tk1, To1 = oil_after_stop(HPo, xo[19], xo[17], xo[18], xor[1], 600.0)
    @test Tk1 < xo[17] && xo[18] < To1 < Tk1 && abs(M1 - xo[19]) < 1e-3
    Ml, Tkl, Tol = oil_after_stop(HPo, xo[19], xo[17], xo[18], xor[1], 1e6)   # > 7 time constants m_oil/G_rest
    @test isapprox(Tkl, 293.15; atol = 1e-4) && isapprox(Tol, 293.15; atol = 1e-4) && isapprox(Ml, Meq; rtol = 1e-2)
end
