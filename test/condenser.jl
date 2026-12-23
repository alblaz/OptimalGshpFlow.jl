# Condenser component (step 9c): desuperheating + condensation against water, counter-flow

@testset "condenser" begin
    r = SPL_R290
    water = SecondaryFluid(range(273.15 + 5, 273.15 + 70, length = 40), "Water")
    # vapour temperature from (p, h): inverse of h_pT on the vapour side
    pc0 = PropsSI("P", "T", 313.15, "Q", 0, "R290")
    Tv = 330.0
    @test vapour_T_ph(r, pc0, h_pT(r, pc0, Tv)) ≈ Tv atol = 1e-8

    # design point of the examples: R290 discharge from Te = 0 °C (ΔTsup 3.5 K, ηis 0.7) at 40 °C,
    # floor heating 30 → 35 °C
    m, h_in, Q1 = 0.0221, 6.532e5, 7641.0
    d = condenser_design(Q1, 313.15, 303.15, 308.15, water; U = 2000.)
    ΔTlm = 5 / log(10 / 5)
    @test d.A ≈ Q1 / (2000 * ΔTlm) && d.Vs ≈ Q1 / (water.ρ(305.65) * water.cp(305.65) * 5)
    phx = PlateHeatExchanger(d.A, 0.5, 0.15; b = 0.002, ϕ = 1.189, β = 60.)
    # keyword forms: the same results as the positional ones, inferred; integers accepted
    cd = @inferred CondenserDesign(; Q = Q1, Tc = 313.15, Tw_in = 303.15, Tw_out = 308.15, secondaryfluid = water, U = 2000)
    @test (; cd.A, cd.Vs) === d
    @test (@inferred PlateHeatExchanger(; A = d.A, L = 0.5, W = 0.15)) === phx
    ev_kw = @inferred EvaporatorDesign(; Q = 6000, Te = 273.15, Tc = 313.15, refrigerant = "R290", secondaryfluid = water)
    ev = EvaporatorDesign(6000.0, 273.15, 313.15, "R290", "Water")
    @test all(getfield(ev_kw, k) == getfield(ev, k) for k in fieldnames(EvaporatorDesign))
    cond = Condenser(; refrigerant = r, secondaryfluid = water, plateheatexchanger = phx, Vs = d.Vs, Qscale = Q1)
    @test keys(unknowns(cond)) == (:Qd, :Qc, :xd, :Tw_m) && keys(ports(cond)) == (:Tw_in, :Tw_out, :m, :h_in, :pc, :h_out)
    S_nodes = (Tw_in = (:condenser => :Tw_in,), Tw_out = (:condenser => :Tw_out,), m = (:condenser => :m,),
               h_in = (:condenser => :h_in,), pc = (:condenser => :pc,), h_out = (:condenser => :h_out,))
    S = ComponentSystem((condenser = cond,); nodes = S_nodes, fixed = (Tw_in = 303.15, m = m, h_in = h_in))
    u0 = initial_guess(S; condenser = (Qd = 0.15Q1, Qc = 0.85Q1, Tw_m = 307.),
                       nodes = (Tw_out = 308.15, pc = pc0, h_out = h_bubble(r, pc0)))
    # shared-tag Newton (a NonlinearProblem compiles NonlinearSolve again for this system: +4 s)
    u, its = newton_solve((du, u) -> OptimalGshpFlow.residual!(du, u, S), u0; tol = 1e-11)
    @test its > 0
    x = physical(S, u).condenser
    pv = port_values(S, u, :condenser)
    z = condenser_zones(cond, x, pv)
    # energy: refrigerant from the discharge to saturated liquid, water 30 → ≈ 35 °C
    @test x.Qd + x.Qc ≈ m * (h_in - h_bubble(r, pv.pc)) rtol = 1e-9
    @test x.Qd ≈ m * (h_in - h_dew(r, pv.pc)) rtol = 1e-9
    @test pv.h_out ≈ h_bubble(r, pv.pc) rtol = 1e-12
    @test 308.0 < pv.Tw_out < 308.3
    @test 313.15 < z.Td < 316.15                                     # sized for 40 °C at U = 2000
    @test z.Tdis > z.Td > x.Tw_m > pv.Tw_in && 0 < x.xd < 0.5
    # pure fluid: condensation zone with ε = 1 − e^{−NTU}: Td − Tw_m = (Td − Tw_in) e^{−NTU}
    @test z.Td - x.Tw_m ≈ (z.Td - pv.Tw_in) * exp(-z.condensation.NTU) rtol = 1e-8
    @test isempty(validity_issues(S, u))
    # water-side pressure drop (Martin, mean water temperature) and pump power at constant efficiency
    Δpw = pressure_drop(cond, pv)
    @test Δpw == pressure_drop_evap(d.Vs, phx, water, (pv.Tw_in + pv.Tw_out) / 2)
    @test 1e4 < Δpw < 3e4                                            # 8 plates, hard (≈ 17.5 kPa)
    @test pumping_power(cond, pv, 0.3) ≈ Δpw * d.Vs / 0.3
    # the default U sizes a condenser that reaches its design point: condensing at 37 °C, 2 K above the
    # leaving water, solved within 0.5 K (same types: nothing recompiled)
    dd = CondenserDesign(; Q = Q1, Tc = 310.15, Tw_in = 303.15, Tw_out = 308.15, secondaryfluid = water)
    phxd = PlateHeatExchanger(dd.A, 0.5, 0.15; b = 0.002, ϕ = 1.189, β = 60.)
    condd = Condenser(; refrigerant = r, secondaryfluid = water, plateheatexchanger = phxd, Vs = dd.Vs, Qscale = Q1)
    Sd = ComponentSystem((condenser = condd,); nodes = S_nodes, fixed = (Tw_in = 303.15, m = m, h_in = h_in))
    ud, itd = newton_solve((du, u) -> OptimalGshpFlow.residual!(du, u, Sd), u0; tol = 1e-11)
    @test itd > 0 && isempty(validity_issues(Sd, ud))
    @test T_dew(r, port_values(Sd, ud, :condenser).pc) ≈ 310.15 atol = 0.5
    # pinch at the refrigerant outlet when the water comes in at the bubble temperature
    @test any(i -> occursin("refrigerant outlet", i.message), validity(cond, x, merge(pv, (Tw_in = z.Tb,))))
end
