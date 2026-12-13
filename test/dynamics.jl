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
    J = dderivative(τ -> (c = OG._conserved(de, (x1[1:3] .+ τ .* dx1[1:3])..., h_in); [c[1] + c[2], c[3] + c[4]]), 0.0)   # along dx/dt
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

    # zone switching: at the boundary (ξ = 1, outlet at the dew point) both configurations agree:
    # conserved quantities, compressor flow, heat
    p1, hv1 = xs[1], h_dew(r, xs[1])
    xb = [p1, 1.0, hv1, xs[4], xs[4], xs[6]]
    c2, cf = OG._conserved(de, p1, 1.0, hv1, h_in), OG._conserved_flooded(de, p1, hv1, h_in)
    @test isapprox(c2[1] + c2[2], cf[1]; rtol = 1e-12) && isapprox(c2[3] + c2[4], cf[2]; rtol = 1e-12)
    lt, lf = loop_state(L, xb, 0.0, TwoZone), loop_state(L, xb, 0.0, Flooded)
    @test isapprox(lt.m_out, lf.m_out; rtol = 1e-9) && isapprox(lt.Qr1, lf.Qr1; rtol = 1e-9) && lf.x_out ≈ 1
    # flooded: the mass matrix gives the balances of the one zone; the state map at a switch
    xf = [p1, 1.0, hv1 - 0.1 * (hv1 - h_bubble(r, p1)), xs[4], xs[4], xs[6]]
    dxf = zeros(6); dynamics!(dxf, xf, L, 0.0, Flooded)
    lf = loop_state(L, xf, 0.0, Flooded)
    Jf = dderivative(τ -> collect(OG._conserved_flooded(de, xf[1] + τ * dxf[1], xf[3] + τ * dxf[3], h_in)), 0.0)
    @test isapprox(Jf[1], lf.m_in - lf.m_out; rtol = 1e-8) && isapprox(Jf[2], lf.m_in * h_in - lf.m_out * xf[3] + lf.Qr1; rtol = 1e-8)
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
end
