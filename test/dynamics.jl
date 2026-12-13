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
end
