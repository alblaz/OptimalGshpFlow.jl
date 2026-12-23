# Dynamic condenser (D2a): rest state against the steady Condenser, conservation of mass and energy
# (both configurations, the inlet-enthalpy column included), the charge as the steady condition,
# switching to a two-phase outlet and back
@testset "dynamic condenser (D2a)" begin
    OG = OptimalGshpFlow
    r = SPL_R290
    water = SecondaryFluid(range(273.15 + 5, 273.15 + 70, length = 40), "Water")
    m, h_in, Q1 = 0.0221, 6.532e5, 7641.0
    d = condenser_design(Q1, 313.15, 303.15, 308.15, water; U = 2000.)
    phx = PlateHeatExchanger(d.A, 0.5, 0.15; b = 0.002, ϕ = 1.189, β = 60.)
    dc = DynamicCondenser(refrigerant = r, secondaryfluid = water, plateheatexchanger = phx, Vs = d.Vs,
                          G_void = OG.channel_mass_flux(phx, m))
    Tw_in = 303.15
    CL = CondenserLoop(condenser = dc, m_in = t -> m, h_in = t -> h_in, m_out = t -> m, Tw_in = t -> Tw_in)
    @test dynamic_state_names(CL) == (:p, :ζ1, :ζ2, :h_out, :Tw1, :Tw2, :Tw3)
    pc0 = PropsSI("P", "T", 313.15, "Q", 0, "R290")
    hout = h_bubble(r, pc0) - cp_bubble(r, pc0) * 2.0
    x0 = [pc0, 0.15, 0.75, hout, 318.0, 312.0, 306.0]
    xs, its = newton_solve((du, x) -> steady_residual!(du, x, CL; h_out = hout), x0; tol = 1e-10)
    ls = loop_state(CL, xs, 0.0)
    @test its > 0 && 0 < xs[2] && 0 < xs[3] && xs[2] + xs[3] < 1 && ls.ΔTsub > 1
    dx = zeros(7); dynamics!(dx, xs, CL, 0.0)
    @test maximum(abs, dx) < 1e-6
    # at rest the heat flows are those of the steady Condenser at the same subcooling
    cnd = Condenser(refrigerant = r, secondaryfluid = water, plateheatexchanger = phx, Vs = d.Vs, Qscale = Q1, ΔTsub = ls.ΔTsub)
    xu = (Qd = ls.Qr[1], Qc = ls.Qr[2], xd = xs[2], Tw_m = ls.Tw_water[2], Qs = ls.Qr[3], ysub = (1 - xs[2] - xs[3]) / (1 - xs[2]),
          Tw_s = ls.Tw_water[1])
    pp = (Tw_in = Tw_in, Tw_out = ls.Tw_out, m = m, h_in = h_in, pc = xs[1], h_out = xs[4])
    res = zeros(10); OG.residuals!(res, cnd, xu, pp)
    @test maximum(abs, res) < 1e-3 * Q1 * 1e-3
    # the charge as the steady condition gives the same state
    M0 = OG._inventory(CL, xs)[1]
    xm, _ = newton_solve((du, x) -> steady_residual!(du, x, CL; M = M0), xs .+ [2e3, 0.0, 0.0, -500.0, 0.0, 0.0, 0.0]; tol = 1e-10)
    @test isapprox(xm, xs; rtol = 1e-6)
    # conservation along dx/dt off the steady state (more flow out, rising discharge enthalpy)
    CLt = CondenserLoop(condenser = dc, m_in = t -> m, h_in = t -> h_in + 50t, m_out = t -> 1.05m, Tw_in = t -> Tw_in + 1, dh_in = t -> 50.0)
    xp = copy(xs); xp[2] += 0.01; xp[5] += 1.0
    dynamics!(dx, xp, CLt, 0.0)
    lt = loop_state(CLt, xp, 0.0)
    J = dderivative(τ -> collect(OG._inventory(CLt, xp .+ τ .* dx, τ)), 0.0)
    @test isapprox(J[1], lt.m_in - lt.m_out; rtol = 1e-8) && isapprox(J[2], lt.m_in * lt.h_in - lt.m_out * xp[4] - sum(lt.Qr); rtol = 1e-8)
    # two-phase outlet: the same balances
    xt = copy(xs); xt[3] = 1 - xt[2]; xt[4] = h_bubble(r, xt[1]) + 0.1 * (h_dew(r, xt[1]) - h_bubble(r, xt[1])); xt[7] = xt[6]
    dynamics!(dx, xt, CLt, 0.0, TwoPhaseOutlet)
    lp = loop_state(CLt, xt, 0.0, TwoPhaseOutlet)
    @test isapprox(lp.x_out, 0.1; atol = 1e-12) && lp.Qr[3] == 0 && dx[3] == -dx[2] && dx[7] == dx[6]
    Jt = dderivative(τ -> collect(OG._inventory(CLt, xt .+ τ .* dx, τ, TwoPhaseOutlet)), 0.0)
    @test isapprox(Jt[1], lp.m_in - lp.m_out; rtol = 1e-8) && isapprox(Jt[2], lp.m_in * lp.h_in - lp.m_out * xt[4] - sum(lp.Qr); rtol = 1e-8)
    # drain (3 % more out for 40 s, a third of the charge) then refill: the subcooling zone disappears
    # and comes back; the charge follows the mass balance up to O(δ) at the switches
    mo(t) = t < 10 ? m : t < 50 ? 1.03m : t < 90 ? 0.97m : m
    CLd = CondenserLoop(condenser = dc, m_in = t -> m, h_in = t -> h_in, m_out = mo, Tw_in = t -> Tw_in)
    sol = simulate(CLd, xs, (0.0, 400.0); tstops = [10.0, 50.0, 90.0], saveat = [400.0], reltol = 1e-7, abstol = 1e-9)
    w = sol.prob.p
    @test OrdinaryDiffEqRosenbrock.SciMLBase.successful_retcode(sol.retcode)
    @test [b for (_, b) in w.switches] == [TwoPhaseOutlet, Subcooled] && mode_at(w, 400.0) === Subcooled
    @test isapprox(OG._inventory(CLd, sol.u[end], 400.0)[1], M0; atol = 1e-3)
    @test isapprox(sol.u[end], xs; rtol = 2e-2)                        # back near the start
end
