# Dynamic evaporator with its expansion valve (D1): steady state, the steady ε-NTU heat flows,
# conservation of the refrigerant mass in a transient, return to the new steady state
using OrdinaryDiffEqRosenbrock: OrdinaryDiffEqRosenbrock

@testset "dynamic evaporator (D1)" begin
    OG = OptimalGshpFlow
    r = SPL_R290
    brine = SecondaryFluid(range(-15. + 273.15, 30 + 273.15, length = 40), "INCOMP::MEA-28%")
    phx = PlateHeatExchanger(1.0, 0.5, 0.15)
    pc = PropsSI("P", "T", 313.15, "Q", 0, "R290")
    h_in = h_bubble(r, pc)
    sc = ScrollCompressor(Vs = 1.3e-3)
    de = DynamicEvaporator(refrigerant = r, secondaryfluid = brine, plateheatexchanger = phx, Vs = 3e-4, G_void = 8.0)
    @test de.Cw ≈ plate_heat_capacity(phx) && de.V ≈ channel_volume(phx)
    Ts0 = 275.15
    loop(valve, Ts) = EvaporatorValveLoop(evaporator = de, compressor = sc, valve = valve, pc = pc, h_in = h_in, Ts_in = Ts, speed = t -> 1.0)
    txv = BulbTXV(ThermostaticValve(r, 6000.0, 273.15, 313.15); τ = 30.0)
    L = loop(txv, t -> Ts0)
    @test dynamic_state_names(L) == (:p, :ξ, :h_out, :Tw1, :Tw2, :T_bulb)
    pe = PropsSI("P", "T", 266.0, "Q", 1, "R290")
    x0 = [pe, 0.75, h_pT(r, pe, 271.0), 268.0, 273.0, 271.0]
    C6 = ForwardDiff.Chunk{6}()                                   # six states (the shared chunk is 7)
    xs, its = newton_solve((du, x) -> steady_residual!(du, x, L), x0; tol = 1e-12, chunk = C6)
    @test its > 0
    ls = @inferred loop_state(L, xs, 0.0)
    @test 0 < xs[2] < 1 && ls.SH > txv.model.SS && isapprox(ls.m_in, ls.m_out; rtol = 1e-10)
    dx = zeros(6); dynamics!(dx, xs, L, 0.0)
    @test abs(dx[1]) < 1e-3 && all(abs.(dx[2:end]) .< 1e-8)          # Pa/s; 1/s, J/(kg s), K/s
    # the steady heat flows are the steady model's ε-NTU (two-phase: 1 − e^(−NTU), brine at the zone
    # mean, Cooper at the zone's flux; superheat: counter-flow with the mean vapour capacity)
    bp(T) = (brine.ρ(T), brine.μ(T), brine.λ(T), brine.cp(T))
    Tm1 = (ls.Ts_m + ls.Ts_out) / 2
    Cb1, hb1 = brine.ρ(Tm1) * brine.cp(Tm1) * de.Vs, OG.h_plate(de.secondary_htc, de.Vs, phx, bp(Tm1))
    hr1 = OG._cooper_c(r, xs[1]) * (ls.Qr1 / (phx.A * xs[2]))^0.67
    U1 = 1 / (1 / hb1 + 1 / hr1)
    @test ls.Qr1 ≈ (1 - exp(-U1 * phx.A * xs[2] / Cb1)) * Cb1 * (ls.Ts_m - ls.Te) rtol = 1e-6   # zone-mean brine: 3 fixed-point steps
    @test isapprox(ls.Qr2, ls.m_out * (xs[3] - ls.hv); rtol = 1e-10) && isapprox(ls.Qb1, ls.Qr1; rtol = 1e-10)
    # a brine step; in the transient the mass matrix gives the balances: d(M₁ + M₂)/dt = ṁ_in − ṁ_out,
    # d(U₁ + U₂)/dt = ṁ_in h_in − ṁ_out h_out + Q_r; the loop settles at the new steady state
    Ts(t) = t < 10 ? Ts0 : Ts0 - 0.3
    Ls = loop(txv, Ts)
    sol = simulate(Ls, xs, (0.0, 400.0); tstops = [10.0], saveat = [11.0, 400.0], reltol = 1e-8, abstol = 1e-10)
    @test OrdinaryDiffEqRosenbrock.SciMLBase.successful_retcode(sol.retcode)
    x1 = sol.u[1]
    l1 = loop_state(Ls, x1, 11.0)
    dx1 = zeros(6); dynamics!(dx1, x1, Ls, 11.0)
    J = dderivative(τ -> collect(OG._inventory(Ls, [x1[1:3] .+ τ .* dx1[1:3]; x1[4:end]])), 0.0)   # along dx/dt
    @test abs(l1.m_in - l1.m_out) > 1e-5                                 # in the transient
    @test J[1] ≈ l1.m_in - l1.m_out rtol = 1e-8
    @test J[2] ≈ l1.m_in * h_in - l1.m_out * x1[3] + l1.Qr1 + l1.Qr2 rtol = 1e-8
    xn, _ = newton_solve((du, x) -> steady_residual!(du, x, Ls, 500.0), sol.u[end]; tol = 1e-12, chunk = C6)
    @test isapprox(sol.u[end][2], xn[2]; rtol = 1e-4) && isapprox(loop_state(Ls, sol.u[end], 400.0).SH, loop_state(Ls, xn, 400.0).SH; atol = 1e-3)
    @test xn[2] < xs[2]                                                   # colder brine: a shorter two-phase zone
    # electronic valve with PI control: at rest the superheat is the setpoint
    eev = PIValve(ElectronicValve(r, 6000.0, 273.15, 313.15); SH_set = 4.0)
    Le = loop(eev, t -> Ts0)
    xe, _ = newton_solve((du, x) -> steady_residual!(du, x, Le), [xs[1:5]; xs[6]; 0.0]; tol = 1e-12)
    le = loop_state(Le, xe, 0.0)
    @test isapprox(le.SH, 4.0; atol = 1e-8) && eev.model.y_close < le.y < 1
    # pressure-signal filter: a third valve state (the filtered evaporating temperature), at rest Te
    eevf = PIValve(ElectronicValve(r, 6000.0, 273.15, 313.15); SH_set = 4.0, τp = 12.0)
    Lf2 = loop(eevf, t -> Ts0)
    @test dynamic_state_names(Lf2)[end - 2:end] == (:T_s, :I, :Te_f)
    xf2, itf2 = newton_solve((du, x) -> steady_residual!(du, x, Lf2), [xe; le.Te]; tol = 1e-12)
    @test itf2 > 0 && isapprox(xf2[1:7], xe; rtol = 1e-9) && isapprox(xf2[8], le.Te; rtol = 1e-12)
    xf3 = copy(xf2); xf3[8] += 1.0                                         # the filter lagging: reads 1 K less superheat
    dxf3 = zeros(8); dynamics!(dxf3, xf3, Lf2, 0.0)
    @test isapprox(dxf3[8], -1.0 / 12.0; rtol = 1e-9) && isapprox(loop_state(Lf2, xf3, 0.0).SH_meas, le.SH_meas - 1.0; atol = 1e-9)
    # an undersized valve saturates fully open: the loop rests (anti-windup) with the superheat above
    # the setpoint; the rest conditions are those of the dynamics
    eev_s = PIValve(ElectronicValve(r, 1800.0, 273.15, 313.15); SH_set = 4.0)
    Ls = loop(eev_s, t -> Ts0)
    xs0 = [xe[1:6]; (1.3 - eev_s.y0) / eev_s.Kp * eev_s.Ti]          # start with the raw opening at 1.3
    xsat, its_s = newton_solve((du, x) -> steady_residual!(du, x, Ls), xs0; tol = 1e-10)
    lsat = loop_state(Ls, xsat, 0.0)
    dxs = zeros(7); dynamics!(dxs, xsat, Ls, 0.0)
    @test its_s > 0 && lsat.y > 0.98 && lsat.SH > 4.5 && maximum(abs, dxs[2:end]) < 1e-6
    # valve limits (options): a TXV stroke below the rated lift raises the superheat; a MOP caps the
    # evaporating temperature (EEV: the opening throttled above T_mop; TXV MOP charge: the valve closes
    # at T_mop, carrying the load below it by the opening superheat)
    mt = txv.model
    lift = (ls.SH - mt.SS) / mt.OS
    Lk = loop(BulbTXV(mt; τ = 30.0, stroke = 0.9 * lift), t -> Ts0)
    xk, itk = newton_solve((du, x) -> steady_residual!(du, x, Lk), xs; tol = 1e-10, chunk = C6)
    @test itk > 0 && loop_state(Lk, xk, 0.0).SH > ls.SH + 1
    Tm = ls.Te - 2.0
    Lm = loop(BulbTXV(mt; τ = 30.0, T_mop = Tm), t -> Ts0)
    xm0 = [PropsSI("P", "T", Tm - 0.1, "Q", 1, "R290"); xs[2:end]]
    xm, itm = newton_solve((du, x) -> steady_residual!(du, x, Lm), xm0; tol = 1e-10, chunk = C6)
    lm = loop_state(Lm, xm, 0.0)
    @test itm > 0 && Tm - mt.OS - 0.5 < lm.Te < Tm && lm.SH > ls.SH
    Tme = le.Te - 2.0
    Le2 = loop(PIValve(ElectronicValve(r, 6000.0, 273.15, 313.15); SH_set = 4.0, T_mop = Tme), t -> Ts0)
    xe2, ite2 = newton_solve((du, x) -> steady_residual!(du, x, Le2), [PropsSI("P", "T", Tme + 0.1, "Q", 1, "R290"); xe[2:end]]; tol = 1e-10)
    le2 = loop_state(Le2, xe2, 0.0)
    dxe2 = zeros(7); dynamics!(dxe2, xe2, Le2, 0.0)
    @test ite2 > 0 && Tme < le2.Te < Tme + 0.5 && le2.SH > 5 && maximum(abs, dxe2[2:end]) < 1e-6

    # zone switching: at the boundary (ξ = 1, outlet at the dew point) both configurations agree:
    # conserved quantities, compressor flow, heat
    p1, hv1 = xs[1], h_dew(r, xs[1])
    xb = [p1, 1.0, hv1, xs[4], xs[4], xs[6]]
    c2, cf = OG._inventory(L, xb, TwoZone), OG._inventory(L, xb, Flooded)
    @test isapprox(c2[1], cf[1]; rtol = 1e-12) && isapprox(c2[2], cf[2]; rtol = 1e-12)
    lt, lf = loop_state(L, xb, 0.0, TwoZone), loop_state(L, xb, 0.0, Flooded)
    @test isapprox(lt.m_out, lf.m_out; rtol = 1e-9) && isapprox(lt.Qr1, lf.Qr1; rtol = 1e-9) && lf.x_out ≈ 1
    # flooded: the mass matrix gives the balances of the one zone; the state map at a switch
    xf = [p1, 1.0, hv1 - 0.1 * (hv1 - h_bubble(r, p1)), xs[4], xs[4], xs[6]]
    dxf = zeros(6); dynamics!(dxf, xf, L, 0.0, Flooded)
    lf = loop_state(L, xf, 0.0, Flooded)
    Jf = dderivative(τ -> collect(OG._conserved_flooded(de, xf[1] + τ * dxf[1], xf[3] + τ * dxf[3], h_in)), 0.0)
    @test isapprox(Jf[1], lf.m_in - lf.m_out; rtol = 1e-8) && isapprox(Jf[2], lf.m_in * h_in - lf.m_out * xf[3] + lf.Qr1; rtol = 1e-8)
    # mean void following the flow (the valve's mass flux): the conserved quantities depend on the valve
    # states too; mass and energy stay conserved along dx/dt off the steady state, two zones and flooded
    dev = DynamicEvaporator(refrigerant = r, secondaryfluid = brine, plateheatexchanger = phx, Vs = 3e-4, G_void = 8.0, void_flow_weight = 1.0)
    Lv = EvaporatorValveLoop(evaporator = dev, compressor = sc, valve = eev, pc = pc, h_in = h_in, Ts_in = t -> Ts0, speed = t -> 1.0)
    dxv = zeros(7); dynamics!(dxv, xe, Lv, 0.0)
    @test maximum(abs, dxv[2:end]) < 1e-6                                 # at rest as with a fixed mean void
    xp = copy(xe); xp[2] -= 0.03; xp[6] += 1.0; xp[7] += 20.0              # off the steady state, valve moving
    dynamics!(dxv, xp, Lv, 0.0)
    lv = loop_state(Lv, xp, 0.0)
    @test abs(dxv[6]) > 1e-3 && abs(dxv[7]) > 1e-3
    Jv = dderivative(τ -> collect(OG._inventory(Lv, xp .+ τ .* dxv)), 0.0)
    @test isapprox(Jv[1], lv.m_in - lv.m_out; atol = 1e-10) && isapprox(Jv[2], lv.m_in * h_in - lv.m_out * xp[3] + lv.Qr1 + lv.Qr2; rtol = 1e-8)
    xvf = [xf[1:5]; xe[6] + 2.0; 30.0]
    dynamics!(dxv, xvf, Lv, 0.0, Flooded)
    lvf = loop_state(Lv, xvf, 0.0, Flooded)
    Jvf = dderivative(τ -> collect(OG._inventory(Lv, xvf .+ τ .* dxv, Flooded)), 0.0)
    @test isapprox(Jvf[1], lvf.m_in - lvf.m_out; atol = 1e-10) && isapprox(Jvf[2], lvf.m_in * h_in - lvf.m_out * xvf[3] + lvf.Qr1; rtol = 1e-8)
    @test dxf[2] == 0 && dxf[4] == dxf[5] && lf.SH == 0 && lf.x_out ≈ 0.9
    @test switch_condition(L, xf, Flooded, 1e-3) < 0 && switch_condition(L, xs, TwoZone, 1e-3) < 0
    xm = copy(xs); @test switch_mode!(xm, L, TwoZone, 1e-3) === Flooded && xm[2] == 1 && xm[5] == xm[4]
    @test switch_mode!(xm, L, Flooded, 1e-3) === TwoZone && xm[2] ≈ 1 - 2e-3 && xm[3] ≈ h_dew(r, xm[1])
    # a state that is not finite (solver stages after a switch: the previous step re-evaluated in the
    # new configuration) gives NaN derivatives, which the solver rejects, rather than an exception
    # in the property splines (BoundsError with bounds checking, as in CI)
    dxn = zeros(6)
    for m in (TwoZone, Flooded)
        dynamics!(dxn, fill(NaN, 6), L, 0.0, m)
        @test all(isnan, dxn)
        dynamics!(dxn, [-xs[1]; xs[2:end]], L, 0.0, m)           # trial stage at a negative pressure (CI)
        @test all(isnan, dxn)
    end
    # a large brine step floods the evaporator, which recovers to the new steady state
    Lf = loop(txv, t -> t < 10 ? Ts0 : Ts0 - 6.0)
    solf = simulate(Lf, xs, (0.0, 300.0); tstops = [10.0], saveat = [300.0], reltol = 1e-6, abstol = 1e-8)
    w = solf.prob.p
    @test OrdinaryDiffEqRosenbrock.SciMLBase.successful_retcode(solf.retcode)
    @test length(w.switches) >= 2 && w.switches[1][2] === Flooded && mode_at(w, 300.0) === TwoZone
    xn6, _ = newton_solve((du, x) -> steady_residual!(du, x, Lf, 500.0), solf.u[end]; tol = 1e-12, chunk = C6)
    @test isapprox(solf.u[end][2], xn6[2]; rtol = 1e-3)

    # sensor delay: n lags between the outlet and the bulb; at rest all at the outlet temperature
    Ld = EvaporatorValveLoop(evaporator = de, compressor = sc, valve = txv, pc = pc, h_in = h_in, Ts_in = t -> Ts0,
                             speed = t -> 1.0, delay = SensorDelay(10.0; n = 2))
    @test dynamic_state_names(Ld) == (:p, :ξ, :h_out, :Tw1, :Tw2, :T_d1, :T_d2, :T_bulb)
    xd = [xs[1:5]; xs[6]; xs[6]; xs[6]]
    rd = zeros(8); steady_residual!(rd, xd, Ld)
    @test maximum(abs, rd) < 1e-10
    dxd = zeros(8); xd[6] += 1.0; dynamics!(dxd, xd, Ld, 0.0)
    @test dxd[6] ≈ -1 / 5 && dxd[7] ≈ 1 / 5 && dxd[8] == 0                # lags θ/n = 5 s

    # suction line: the bulb on the pipe wall, the vapour exchanging with it (Gnielinski at the flow)
    sl = SuctionLine(n = 2)
    Lp = EvaporatorValveLoop(evaporator = de, compressor = sc, valve = txv, pc = pc, h_in = h_in, Ts_in = t -> Ts0,
                             speed = t -> 1.0, delay = sl)
    @test dynamic_state_names(Lp) == (:p, :ξ, :h_out, :Tw1, :Tw2, :T_p1, :T_p2, :T_bulb)
    xp2 = [xs[1:5]; xs[6]; xs[6]; xs[6]]
    rp = zeros(8); steady_residual!(rp, xp2, Lp)
    @test maximum(abs, rp) < 1e-10
    xp2[6] -= 1.0; xp2[7] -= 2.0
    dxp = zeros(8); dynamics!(dxp, xp2, Lp, 0.0)
    lsp = loop_state(Lp, xp2, 0.0)
    ρv, μv, λv, cpv = OG.vapour_props_pT(r, xs[1], lsp.Tout)
    hp = OG.nusselt_circularpipe(4lsp.m_out / (π * sl.D * μv), μv * cpv / λv) * λv / sl.D
    a = exp(-hp * π * sl.D * sl.L / 2 / (lsp.m_out * cpv))
    Tv1 = xp2[6] + (lsp.Tout - xp2[6]) * a
    @test dxp[6] ≈ lsp.m_out * cpv * (lsp.Tout - Tv1) / (pipe_heat_capacity(sl) / 2) rtol = 1e-10
    @test dxp[7] ≈ lsp.m_out * cpv * (Tv1 - (xp2[7] + (Tv1 - xp2[7]) * a)) / (pipe_heat_capacity(sl) / 2) rtol = 1e-10
    @test dxp[8] ≈ (xp2[7] - xp2[8]) / txv.τ && sensor_time_constant(Lp, xp2, 0.0) ≈ pipe_heat_capacity(sl) / (hp * π * sl.D * sl.L)

    # minimum stable superheat as an input; mist at the outlet below it (sensed superheat, gain 1 + k)
    ml = MSSLine(θmin = 3.0, θmax = 6.0, Qmin = 2000.0, Qmax = 5000.0)
    @test minimum_stable_superheat(ml, 1000.0) == 3.0 && minimum_stable_superheat(ml, 9000.0) == 6.0
    @test minimum_stable_superheat(ml, 3500.0) ≈ 4.5
    mlT = MSSLine(θmin = 3.0, θmax = 6.0, Qmin = 2000.0, Qmax = 5000.0, Te_ref = 268.15, dθdTe = 0.25)
    @test minimum_stable_superheat(mlT, 3500.0, 270.0) ≈ 4.5 && minimum_stable_superheat(mlT, 3500.0, 260.15) ≈ 6.5
    mo = MistOutlet(ml; k = 2.0)
    @test OG._sensed_superheat(mo, 7.0, 3500.0, 273.15) == 7.0
    @test isapprox(OG._sensed_superheat(mo, 4.0, 3500.0, 273.15), 4.0 - 2 * 0.5; atol = 1e-3)
    Lm = EvaporatorValveLoop(evaporator = de, compressor = sc, valve = txv, pc = pc, h_in = h_in, Ts_in = t -> Ts0,
                             speed = t -> 1.0, outlet = MistOutlet(MSSLine(θmin = 9.0, θmax = 9.0, Qmin = 1.0, Qmax = 2.0)))
    lm = loop_state(Lm, xs, 0.0)
    @test lm.SH < 9 && lm.Tsens < lm.Tout && lm.Tout == ls.Tout
    @test lm.Tsens - lm.Te ≈ OG._sensed_superheat(Lm.outlet, lm.SH, lm.Qr1 + lm.Qr2, lm.Te)
    # valve friction: a stem state, the friction band from the saturation slope, a dead zone
    txf = BulbTXV(txv.model; τ = 30.0, friction = ValveFriction(1e4))
    Lf2 = EvaporatorValveLoop(evaporator = de, compressor = sc, valve = txf, pc = pc, h_in = h_in, Ts_in = t -> Ts0, speed = t -> 1.0)
    @test dynamic_state_names(Lf2) == (:p, :ξ, :h_out, :Tw1, :Tw2, :T_bulb, :SH_v, :σ)
    xf2 = [xs; ls.SH; 0.0]
    rf = zeros(8); steady_residual!(rf, xf2, Lf2)
    @test maximum(abs, rf) < 1e-10
    H = friction_band(Lf2, xf2)
    Te0 = T_dew(r, xs[1])
    dpdT = 2e3 / (T_dew(r, xs[1] + 1e3) - T_dew(r, xs[1] - 1e3))
    @test isapprox(H, 1e4 / dpdT; rtol = 2e-3) && 0.5 < H < 1.5
    dxf = zeros(8)
    for (off, sgn) in ((0.5H, 0), (2H, 1), (-2H, -1))         # stem inside the band: at rest; outside: starts sliding
        dynamics!(dxf, [xs; ls.SH - off; 0.0], Lf2, 0.0)       # stuck: the stem waits for σ
        @test dxf[7] == 0 && (sgn == 0 ? abs(dxf[8]) < 0.01 : dxf[8] > 1)
        dynamics!(dxf, [xs; ls.SH - off; 1.0], Lf2, 0.0)       # sliding: follows outside the kinetic band
        @test sgn == 0 ? abs(dxf[7]) < 0.01 : sign(dxf[7]) == sgn
    end
    # stick-slip: between the kinetic and the static band a stuck stem stays, a sliding one moves
    txs = BulbTXV(txv.model; τ = 30.0, friction = ValveFriction(1e4; Δps = 2e4))
    Ls2 = EvaporatorValveLoop(evaporator = de, compressor = sc, valve = txs, pc = pc, h_in = h_in, Ts_in = t -> Ts0, speed = t -> 1.0)
    dynamics!(dxf, [xs; ls.SH - 1.5H; 0.0], Ls2, 0.0)
    @test dxf[7] == 0 && dxf[8] < 0.01
    dynamics!(dxf, [xs; ls.SH - 1.5H; 1.0], Ls2, 0.0)
    @test dxf[7] > 0.1

    # superheat zone in cells: steady state close to one zone (same ε-NTU per cell), at rest there,
    # the mass matrix's balances (total and per cell) along dx/dt away from it
    de3 = DynamicEvaporator(refrigerant = r, secondaryfluid = brine, plateheatexchanger = phx, Vs = 3e-4, G_void = 8.0, cells = 3)
    L3 = EvaporatorValveLoop(evaporator = de3, compressor = sc, valve = txv, pc = pc, h_in = h_in, Ts_in = t -> Ts0, speed = t -> 1.0)
    @test ncells(de3) == 3 && dynamic_state_names(L3) == (:p, :ξ, :h_1, :h_2, :h_out, :Tw1, :Tw2_1, :Tw2_2, :Tw2_3, :T_bulb)
    hv0 = h_dew(r, xs[1])
    x30 = [xs[1], xs[2], hv0 + (xs[3] - hv0) / 3, hv0 + 2 * (xs[3] - hv0) / 3, xs[3], xs[4], xs[5], xs[5], xs[5], xs[6]]
    x3, its3 = newton_solve((du, x) -> steady_residual!(du, x, L3), x30; tol = 1e-12)
    l3 = loop_state(L3, x3, 0.0)
    @test its3 > 0 && isapprox(l3.Qr1 + l3.Qr2, ls.Qr1 + ls.Qr2; rtol = 5e-3) && isapprox(l3.SH, ls.SH; atol = 0.2)
    @test x3[3] < x3[4] < x3[5] && x3[7] < x3[8] < x3[9]              # vapour and wall warmer towards the outlet
    dx3 = zeros(10); dynamics!(dx3, x3, L3, 0.0)
    @test maximum(abs, dx3[2:end]) < 1e-8
    xp = copy(x3); xp[2] -= 0.02; xp[7] += 0.5                          # off the steady state (ṁ_in = ṁ_out still)
    dynamics!(dx3, xp, L3, 0.0)
    lp = loop_state(L3, xp, 0.0)
    J3 = dderivative(τ -> collect(OG._inventory(L3, [xp[1:5] .+ τ .* dx3[1:5]; xp[6:end]])), 0.0)
    @test isapprox(J3[1], lp.m_in - lp.m_out; atol = 1e-10) && isapprox(J3[2], lp.m_in * h_in - lp.m_out * xp[5] + lp.Qr1 + lp.Qr2; rtol = 1e-8)
    # last cell: its energy with the flow in at h_2 and out at h_out (the flow in from the mass balance)
    cc(τ) = collect(OG._conserved(de3, xp[1] + τ * dx3[1], xp[2] + τ * dx3[2], (xp[3] + τ * dx3[3], xp[4] + τ * dx3[4], xp[5] + τ * dx3[5]), h_in))
    dc = dderivative(cc, 0.0)
    @test isapprox(dc[8] + xp[1] * dc[9], (dc[5] + lp.m_out) * xp[4] - lp.m_out * xp[5] + lp.Qr_cells[3]; rtol = 1e-8)

    # dryout: a mist part at the high-quality end of the two-phase zone carrying x_d → 1 (quasi-steady
    # quality profile); less heat than without; at rest in the loop; derivatives through the split
    ded = DynamicEvaporator(refrigerant = r, secondaryfluid = brine, plateheatexchanger = phx, Vs = 3e-4, G_void = 8.0, x_dryout = 0.9)
    Ld = EvaporatorValveLoop(evaporator = ded, compressor = sc, valve = txv, pc = pc, h_in = h_in, Ts_in = t -> Ts0, speed = t -> 1.0)
    xd, _ = newton_solve((du, x) -> steady_residual!(du, x, Ld), xs; tol = 1e-12, chunk = C6)
    ld = loop_state(Ld, xd, 0.0)
    zp = OG._zone_properties(ded, xd[1], xd[3], h_in)
    zq = OG._zone_heat(ded, zp, xd[1], xd[2], (xd[3],), xd[4], (xd[5],), Ts0, ld.m_out)
    zm = OG._mist_split(ded, zq.f_wet, zq.Ts_m, xd[1], xd[2], ld.Te, xd[4], zp.x_in, 1.0, OG._mist_htc(ded, xd[1], ld.m_out))
    @test 0 < zq.f_wet < 1 && abs(zm.R) < 1e-6 * ld.Qr1
    @test isapprox(zm.Qm / ld.Qr1, (1 - 0.9) / (1 - zp.x_in); rtol = 1e-8) && isapprox(zm.Qm + zm.Qw.Qr, ld.Qr1; rtol = 1e-10)
    @test ld.Qr1 + ld.Qr2 < ls.Qr1 + ls.Qr2 && ld.Te < ls.Te
    dxd = zeros(6); dynamics!(dxd, xd, Ld, 0.0)
    @test abs(dxd[1]) < 1e-3 && all(abs.(dxd[2:end]) .< 1e-8)
    gQ(Tw) = loop_state(Ld, [xd[1:3]; Tw; xd[5:end]], 0.0).Qr1
    @test isapprox(dderivative(gQ, xd[4]), (gQ(xd[4] + 1e-4) - gQ(xd[4] - 1e-4)) / 2e-4; rtol = 1e-5)
end
