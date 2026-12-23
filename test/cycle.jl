# Closed heat-pump cycle (step 9d): evaporator + compressor + condenser + borehole
@testset "closed cycle" begin
    r = SPL_R290
    # generic compression (inside residuals) against the CoolProp one of the post-processing
    pe, pc = PropsSI("P", "T", 273.15, "Q", 1, "R290"), PropsSI("P", "T", 313.15, "Q", 0, "R290")
    c0, c1 = OptimalGshpFlow.compression(r, pe, 276.65, 0.0, pc, 0.7), compression_state(r, pe, 276.65, 0.0, pc, 0.7)
    @test c1.h_in ≈ c0.h_in rtol = 1e-6
    @test c1.h_out ≈ c0.h_out rtol = 1e-5
    @test vapour_h_ps(r, pc, s_pT(r, pc, 330.0)) ≈ h_pT(r, pc, 330.0) rtol = 1e-10

    brine = SecondaryFluid(range(-15. + 273.15, 30 + 273.15, length = 40), "INCOMP::MEA-28%")
    water = SecondaryFluid(range(273.15 + 5, 273.15 + 70, length = 40), "Water")
    ev = EvaporatorDesign(6000., 273., 273 + 40, "R290", "INCOMP::MEA-28%"; U = 2000., ΔTs = 3., ΔT_l = 1.5)
    cd = condenser_design(7641.0, 313.15, 303.15, 308.15, water; U = 2000.)
    evap = Evaporator(refrigerant = r, secondaryfluid = brine, plateheatexchanger = PlateHeatExchanger(ev.A, 0.5, 0.15),
                      hei = nothing, hei_nominal = ev.hei, Vs = ev.Vs, Vref = ev.Vref, ΔTsup = 3.5)
    @test keys(ports(evap)) == (:Ts_in, :Ts_out, :hei, :p_suc, :T_suc, :m)
    comp = Compressor(refrigerant = r, ηis = 0.7)
    cond = Condenser(refrigerant = r, secondaryfluid = water, plateheatexchanger = PlateHeatExchanger(cd.A, 0.5, 0.15),
                     Vs = cd.Vs, Qscale = 7641.0)
    bhx = BoreholeHX(borehole = SingleUPipeBorehole(H = 200., D = 4., λg = 3., pipe_position = ((0.04, 0.), (-0.04, 0.))),
                     secondaryfluid = brine, Vs = ev.Vs, λground = 3.)
    # concrete system type (mixed node transforms; abstract before B16: everything solved with it
    # was inferred on an abstract type, Clapeyron included)
    S = @inferred heatpump_cycle(evaporator = evap, compressor = comp, condenser = cond, borehole = bhx, Tb = 281.15, Tw_in = 303.15)
    @test length(S) == 19
    u0 = heatpump_guess(S; Te = 273.15, Tc = 313.15, T_cold = 275., T_warm = 278., Tw_out = 308.15)
    u, its = newton_solve((du, u) -> OptimalGshpFlow.residual!(du, u, S), u0; tol = 1e-11)
    @test its > 0
    x = physical(S, u); n = x.nodes
    pv = port_values(S, u, :compressor)
    cs = OptimalGshpFlow._compressor_state(comp, pv)
    Q2, Q1 = x.evaporator.Qe + x.evaporator.Qsup, x.condenser.Qd + x.condenser.Qc
    # closed loop: energy balance, valve isenthalpic (saturated liquid), outlet state, mass flow
    @test Q2 + n.m * (cs.h_out - cs.h_in) ≈ Q1 rtol = 1e-10
    @test n.h_liq ≈ h_bubble(r, n.pc) rtol = 1e-12
    @test n.T_suc ≈ T_dew(r, n.p_suc) + 3.5 rtol = 1e-12
    @test n.m ≈ ρ_superheated(r, n.p_suc, 3.5) * ev.Vref rtol = 1e-10
    # the open-cycle post-processing at the same state (CoolProp compression, Tc = T_bubble(pc))
    es = evaporator_solution(evap, x.evaporator, port_values(S, u, :evaporator))
    oc = compressor_condenser_power(T_bubble(r, n.pc), 0.7, es, r)
    @test compressor_power(comp, pv) ≈ oc.W rtol = 1e-5
    @test Q1 ≈ oc.Q1 rtol = 1e-5
    # condensing temperature 42.9 °C with LongoJH (lower h than the Akers branch of Longo2010 at Re_eq ≈ 1650)
    @test 270 < T_dew(r, n.p_suc) < n.T_cold < n.T_warm < 281.15 && 311 < T_dew(r, n.pc) < 318 && 307 < n.Tw_out < 309
    @test isempty(validity_issues(S, u))
    # temperature profiles: the far ends of each zone reproduce the solution; streams monotonic
    ep = evaporator_profiles(evap, x.evaporator, port_values(S, u, :evaporator); n = 20)
    cp = condenser_profiles(cond, x.condenser, port_values(S, u, :condenser); n = 20)
    @test ep.end_error < 1e-8 && cp.end_error < 1e-8
    @test length(ep.a) == length(cp.a) == 40 && issorted(ep.a) && issorted(cp.a)
    # area coordinates sorted for any zone boundary: broadcasting over the range `s` gave ranges
    # (extended precision), whose ends missed the next zone's start by an ulp (≈ 1 in 8 cases)
    pe, pc = port_values(S, u, :evaporator), port_values(S, u, :condenser)
    @test count(f -> !issorted(evaporator_profiles(evap, merge(x.evaporator, (xs = f,)), pe; n = 20).a), 0.05:0.0071:0.95) == 0
    @test count(f -> !issorted(condenser_profiles(cond, merge(x.condenser, (xd = f,)), pc; n = 20).a), 0.05:0.0071:0.95) == 0
    # monotonic up to rounding: zones meet at T_dew / Ts_m only to ~1e-13 K (flat condensation of R290)
    @test all(diff(cp.Tr) .< 1e-9) && all(diff(cp.Tw) .< 1e-9) && all(diff(ep.Ts) .> -1e-9)
    @test all(cp.Tr .> cp.Tw) && all(ep.Ts .> ep.Tr)
    @test_throws ArgumentError heatpump_cycle(evaporator = Evaporator(refrigerant = r, secondaryfluid = brine,
            plateheatexchanger = evap.plateheatexchanger, hei = ev.hei, Vs = ev.Vs, Vref = ev.Vref, ΔTsup = 3.5),
            compressor = comp, condenser = cond, borehole = bhx, Tb = 281.15, Tw_in = 303.15)
    @test_throws ArgumentError Evaporator(refrigerant = r, secondaryfluid = brine, plateheatexchanger = evap.plateheatexchanger,
                                          hei = nothing, Vs = ev.Vs, Vref = ev.Vref, ΔTsup = 3.5)

    # refrigerant charge (item 7): post-processing of this solution
    pev, pcd = n.p_suc, n.pc
    ρl, ρv, σ = ρ_bubble(r, pev), ρ_dew(r, pev), surface_tension(r, pev)
    models = (Homogeneous(), Zivi(), RouhaniAxelsson())
    @test all(m -> void_fraction(m, 0.0, ρl, ρv, 15.0, σ) == 0 && void_fraction(m, 1.0, ρl, ρv, 15.0, σ) ≈ 1, models)
    # slip lowers the void fraction; the drift term more at the low mass flux of plate channels, and
    # vanishes at high G (Rouhani–Axelsson's distribution parameter alone)
    α = [void_fraction(m, 0.3, ρl, ρv, 15.0, σ) for m in models]
    @test α[1] > α[2] > α[3]
    @test void_fraction(RouhaniAxelsson(), 0.3, ρl, ρv, 1e7, σ) ≈ (0.3 / ρv) / ((1 + 0.12 * 0.7) * (0.3 / ρv + 0.7 / ρl)) rtol = 1e-5
    # zone means: the homogeneous closed form and the quadrature of the others against a midpoint rule
    mid(m, x1, x2) = sum(OptimalGshpFlow._twophase_ρ(m, x1 + (x2 - x1) * (i - 0.5) / 4000, ρl, ρv, 15.0, σ) for i in 1:4000) / 4000
    for m in models
        @test twophase_density(m, r, pev, 0.0, 1.0, 15.0) ≈ mid(m, 0.0, 1.0) rtol = 1e-3       # quadrature 3e-4 (Zivi)
        @test twophase_density(m, r, pev, 0.25, 0.25, 15.0) ≈ mid(m, 0.25, 0.25) rtol = 1e-8
    end
    # flow direction (plate channel, b 2 mm, ϕ 1.24): directional drift and the falling film in down-flow
    μl = μ_bubble(r, pev)
    sat = (ρl, ρv, σ, μl)
    up, down = (dir = 1, b = 0.002, ϕ = 1.24), (dir = -1, b = 0.002, ϕ = 1.24)
    RAd = RouhaniAxelsson(directional = true)
    αh = void_fraction(Homogeneous(), 0.4, sat, 5.0, down)
    @test void_fraction(RAd, 0.4, sat, 5.0, down) > void_fraction(RAd, 0.4, sat, 5.0, up)
    @test void_fraction(RAd, 0.4, sat, 5.0, up) ≈ void_fraction(RouhaniAxelsson(), 0.4, ρl, ρv, 5.0, σ)       # up-flow: as before
    @test void_fraction(RAd, 0.4, sat, 5.0, down) < 1 && isapprox(void_fraction(RAd, 0.4, sat, 1e7, down), void_fraction(RAd, 0.4, sat, 1e7, up); rtol = 1e-5)
    ff = FallingFilm()
    @test void_fraction(ff, 0.4, sat, 5.0, down) ≥ αh && void_fraction(ff, 0.4, sat, 5.0, up) == void_fraction(RouhaniAxelsson(), 0.4, sat, 5.0, up)
    # at R290's density ratio the homogeneous void fraction exceeds the gravity film's (vapour drag carries the
    # liquid faster than gravity alone): homogeneous; a film where it holds less liquid (dense vapour):
    # thinner at low flow
    @test void_fraction(ff, 0.6, sat, 5.0, down) == void_fraction(Homogeneous(), 0.6, sat, 5.0, down)
    dense = (500.0, 150.0, σ, μl)
    @test void_fraction(ff, 0.6, dense, 5.0, down) > void_fraction(Homogeneous(), 0.6, dense, 5.0, down)
    @test 1 - void_fraction(ff, 0.6, dense, 2.0, down) < 1 - void_fraction(ff, 0.6, dense, 8.0, down)
    # Bhagwat–Ghajar (2014): direction-aware drift, x at equal densities (their Section 4.3), α(G) exact for AD
    BG = BhagwatGhajar()
    upB, downB = (up..., Dh = 0.004), (down..., Dh = 0.004)
    αu, αd = void_fraction(BG, 0.4, sat, 5.0, upB), void_fraction(BG, 0.4, sat, 5.0, downB)
    # the drift holds the vapour back in down-flow; the laminar distribution parameter (C_o → 2 below Re_tp ≈ 10³)
    # keeps both below homogeneous at G = 5
    @test void_fraction(BG, 0.0, sat, 5.0, upB) == 0 && 0 < αu < αd < αh
    @test void_fraction(BG, 0.4, (500.0, 500.0, σ, μl), 5.0, downB) ≈ 0.4 rtol = 1e-10
    @test void_fraction(BhagwatGhajar(Re_t = 200), 0.4, sat, 5.0, upB) > αu     # plate variant: turbulent C_o earlier
    @test isapprox(void_fraction(BG, 0.4, sat, 1e4, downB), void_fraction(BG, 0.4, sat, 1e4, upB); rtol = 0.01)   # no drift at high G
    fd = (void_fraction(BG, 0.4, sat, 5.0 + 1e-5, downB) - void_fraction(BG, 0.4, sat, 5.0 - 1e-5, downB)) / 2e-5
    @test isapprox(dderivative(G -> void_fraction(BG, 0.4, sat, G, downB), 5.0), fd; rtol = 1e-5)
    @test corrugation_froude(5.0, 0.5, ρl, ρv, 0.002) ≈ (5.0 * (0.5 / ρv + 0.5 / ρl))^2 / (9.81 * 0.004)
    phx = evap.plateheatexchanger
    @test channel_volume(phx) ≈ (phx.np - 1) / 2 * phx.b * phx.W * phx.L
    @test refrigerant_charge(S, u; void = RAd).condenser.condensation < refrigerant_charge(S, u; void = RouhaniAxelsson()).condenser.condensation
    @test refrigerant_charge(S, u).total == @inferred(refrigerant_charge(S, u; void = BG)).total   # the default
    @test refrigerant_charge(S, u; void = ff).condenser.condensation ≤ refrigerant_charge(S, u; void = Homogeneous()).condenser.condensation
    c = [@inferred(refrigerant_charge(S, u; void = m)) for m in (Homogeneous(), RouhaniAxelsson())]
    @test c[1].total < refrigerant_charge(S, u; void = Zivi()).total < c[2].total
    cR = c[2]
    @test cR.total ≈ sum(sum(getfield(cR, k)[j] for j in keys(getfield(cR, k)) if j !== :volume) for k in (:evaporator, :condenser, :lines, :compressor))
    # condensation zone between all vapour and all liquid; no subcooling zone without ΔTsub
    Vcond = (1 - x.condenser.xd) * channel_volume(cond.plateheatexchanger)
    @test Vcond * ρ_dew(r, pcd) < cR.condenser.condensation < Vcond * ρ_bubble(r, pcd) && cR.condenser.subcooling == 0
    @test cR.compressor.oil ≈ 0.96 * 0.1 / 0.9 && isapprox(cR.lines.liquid, (π / 4 * 0.0079^2 + 5e-5) * ρ_bubble(r, pcd); rtol = 2e-3)   # quality smoothed at 0
    # IEC 60335-2-40 thresholds (R290) and the room-area formula, inverted
    @test charge_limits().m1 ≈ 0.152 && charge_limits().m2 ≈ 0.988
    @test 2.5 * 0.038^(5/4) * 0.6 * sqrt(min_room_area(0.3)) ≈ 0.3
end

# Scroll compressor (semi-empirical, own displacement): the generic parameters (Cuevas et al. 2010),
# the generic built-in-volume state,
# and a closed cycle in which the compressor sets the mass flow (spline R290: cheap to compile)
@testset "scroll compressor" begin
    sc = ScrollCompressor(Vs = 5.8 / 3600)              # generic (Cuevas et al. 2010), at a small heat pump's size
    r = SPL_R290
    # the volumetric efficiency of Cuevas et al.: ≈ 1 at a pressure ratio of 1.3, 0.83 at 9.7
    @test isapprox(volumetric_efficiency(sc, 1e5, 9.7e5), 0.83; rtol = 1e-12) && volumetric_efficiency(sc, 1e5, 1.3e5) > 0.99
    # resized: the constant loss with the displacement, the rest kept, same type
    big = with_displacement(sc, 2 * sc.Vs)
    @test big.W0 ≈ 2 * sc.W0 && big.rv == sc.rv && typeof(big) == typeof(sc)
    @test sc.W0 ≈ 223.0 * 5.8 / 28.8
    # overall efficiency and discharge at a heat-pump point (dew −5 / 40 °C, 10 K superheat): plausible
    let pe = OptimalGshpFlow._p_dew(r, 268.15), pc = OptimalGshpFlow._p_dew(r, 313.15), Tsu = 278.15
        m = compressor_mass_flow(sc, r, pe, Tsu, 0.0, pc)
        st = compressor_state(sc, r, pe, Tsu, 0.0, pc, m)
        ηK = m * (vapour_h_ps(r, pc, s_pT(r, pe, Tsu; phase = :vapor)) - st.h_in) / st.W
        @test 0.6 < ηK < 0.75 && 330 < vapour_T_ph(r, pc, st.h_out) < 350
    end
    # speed (Dardenne et al. 2015): leakage independent of the speed, torque loss ∝ speed
    let pe = OptimalGshpFlow._p_dew(r, 268.15), pc = OptimalGshpFlow._p_dew(r, 308.15), half = with_speed(sc, 0.5)
        m1, mh = compressor_mass_flow(sc, r, pe, 271.65, 0.0, pc), compressor_mass_flow(half, r, pe, 271.65, 0.0, pc)
        η1, ηh = volumetric_efficiency(sc, pe, pc), volumetric_efficiency(half, pe, pc)
        @test mh / m1 ≈ 0.5 * ηh / η1 rtol = 1e-12
        @test 1 - ηh ≈ 2 * (1 - η1) rtol = 1e-12
        @test typeof(half) == typeof(sc)
        w1, wh = compressor_state(sc, r, pe, 271.65, 0.0, pc, m1).W, compressor_state(half, r, pe, 271.65, 0.0, pc, mh).W
        @test wh - sc.W0 / 2 ≈ (w1 - sc.W0) * mh / m1 rtol = 1e-10
    end
    # built-in-volume state: (T, v) Newton (Clapeyron) and (p, T) Newton (any refrigerant) agree
    cla = ClapeyronRefrigerant("R290")
    pe, pc = p_sat(cla, 268.15), p_sat(cla, 313.15)
    b1 = OptimalGshpFlow._builtin_state(cla, pe, 278.15, sc.rv)
    b2 = invoke(OptimalGshpFlow._builtin_state, Tuple{OptimalGshpFlow.AbstractRefrigerant, Any, Any, Any}, cla, pe, 278.15, sc.rv)
    @test b2.p ≈ b1.p rtol = 1e-6
    @test b2.h ≈ b1.h rtol = 1e-6

    # closed cycle, spline R290: the compressor sets the mass flow, the evaporator takes it from its port;
    # the condenser subcools by 3 K (third zone)
    brine = SecondaryFluid(range(-15. + 273.15, 30 + 273.15, length = 40), "INCOMP::MEA-28%")
    water = SecondaryFluid(range(273.15 + 5, 273.15 + 70, length = 40), "Water")
    ev = EvaporatorDesign(6000., 273., 273 + 40, "R290", "INCOMP::MEA-28%"; U = 2000., ΔTs = 3., ΔT_l = 1.5)
    cd = condenser_design(7641.0, 313.15, 303.15, 308.15, water; U = 2000.)
    evap = Evaporator(refrigerant = r, secondaryfluid = brine, plateheatexchanger = PlateHeatExchanger(ev.A, 0.5, 0.15),
                      hei = nothing, hei_nominal = ev.hei, Vs = ev.Vs, Vref = ev.Vref, ΔTsup = 3.5)
    comp = Compressor(refrigerant = r, model = ScrollCompressor(Vs = ev.Vref / 0.96))
    cond = Condenser(refrigerant = r, secondaryfluid = water, plateheatexchanger = PlateHeatExchanger(cd.A, 0.5, 0.15),
                     Vs = cd.Vs, Qscale = 7641.0, ΔTsub = 3.0)
    bhx = BoreholeHX(borehole = SingleUPipeBorehole(H = 200., D = 4., λg = 3., pipe_position = ((0.04, 0.), (-0.04, 0.))),
                     secondaryfluid = brine, Vs = ev.Vs, λground = 3.)
    S = @inferred heatpump_cycle(evaporator = evap, compressor = comp, condenser = cond, borehole = bhx, Tb = 281.15, Tw_in = 303.15)
    @test S.components.evaporator.mass_flow isa PortMassFlow
    @test length(S) == 22                                   # + Qs, ysub, Tw_s of the subcooling zone
    u0 = heatpump_guess(S; Te = 273.15, Tc = 313.15, T_cold = 275., T_warm = 278., Tw_out = 308.15)
    u, its = newton_solve((du, u) -> OptimalGshpFlow.residual!(du, u, S), u0; tol = 1e-11)
    @test its > 0
    x = physical(S, u); n = x.nodes
    pv = port_values(S, u, :compressor)
    @test n.m ≈ compressor_mass_flow(comp.model, r, n.p_suc, n.T_suc, 0.0, n.pc) rtol = 1e-10
    # energy balance: the refrigerant takes (1 − ξ) of the electric power
    W = compressor_power(comp, pv)
    @test x.evaporator.Qe + x.evaporator.Qsup + (1 - comp.model.ξ) * W ≈ x.condenser.Qd + x.condenser.Qc + x.condenser.Qs rtol = 1e-10
    @test 0.55 < n.m * (vapour_h_ps(r, n.pc, s_pT(r, n.p_suc, n.T_suc)) - h_pT(r, n.p_suc, n.T_suc)) / W < 0.72
    @test isempty(validity_issues(S, u))
    # subcooling: outlet 3 K below the bubble point, zone balance, profiles through three zones
    xc = x.condenser
    @test n.h_liq ≈ h_bubble(r, n.pc) - cp_bubble(r, n.pc) * 3.0 rtol = 1e-12
    @test xc.Qs ≈ n.m * (h_bubble(r, n.pc) - n.h_liq) rtol = 1e-10
    @test 0 < xc.ysub < 1 && n.Tw_in < xc.Tw_s < xc.Tw_m < n.Tw_out
    cp = condenser_profiles(cond, xc, port_values(S, u, :condenser); n = 20)
    @test cp.end_error < 1e-8 && length(cp.a) == 60 && issorted(cp.a) && cp.xd < cp.xsub < 1
    pc = port_values(S, u, :condenser)
    @test count(!issorted(condenser_profiles(cond, merge(xc, (xd = f, ysub = g)), pc; n = 20).a)
                for f in 0.05:0.031:0.35, g in 0.01:0.013:0.2) == 0
    @test cp.Tr[end] ≈ T_bubble(r, n.pc) - 3.0 atol = 1e-8
    @test all(cp.Tr .> cp.Tw) && all(diff(cp.Tw) .< 1e-9)

    # charge as an input (7b): charged to this point's 3 K subcooling, the cycle returns it
    M3 = refrigerant_charge(S, u).total
    # the inventory is continuous as the outlet turns two-phase (x_out → 0⁺), also at a low mass flux where
    # Bhagwat–Ghajar's down-flow drift holds vapour stagnant (α(0⁺) ≈ 0.9 in the channels): the port columns
    # are horizontal (a charge-input cycle at B0/W35 otherwise settled 1.3 K above the 3 K it was charged to)
    zc0 = OptimalGshpFlow._condenser_zones(cond, xc, pc)
    ports_mass(xo) = OptimalGshpFlow._condenser_inventory(cond, xc.xd, merge(zc0, (x_out = xo,)), n.pc, n.m / 3, ChargeModel()).hx.ports
    @test ports_mass(1e-7) ≈ ports_mass(0.0) rtol = 1e-3
    condc = Condenser(refrigerant = r, secondaryfluid = water, plateheatexchanger = cond.plateheatexchanger, Vs = cd.Vs, Qscale = 7641.0)
    Sc(M) = heatpump_cycle(evaporator = evap, compressor = comp, condenser = condc, borehole = bhx, Tb = 281.15, Tw_in = 303.15,
                           charge = ChargeBalance(refrigerant = r, M = M))
    S3 = @inferred Sc(M3)
    @test length(S3) == length(S) - 3 + 3                # Qs, ysub, Tw_s explicit; y, M_e, M_c
    solve_c(Sx) = newton_solve((du, v) -> OptimalGshpFlow.residual!(du, v, Sx),
                               heatpump_guess(Sx; Te = 273.15, Tc = 313.15, T_cold = 275., T_warm = 278., Tw_out = 308.15); tol = 1e-11)[1]
    u3 = solve_c(S3)
    x3 = physical(S3, u3); n3 = x3.nodes
    z3 = condenser_zones(S3.components.condenser, x3.condenser, port_values(S3, u3, :condenser))
    @test n3.h_liq ≈ n.h_liq rtol = 1e-5          # h_b − cp_l y, y ≈ 3 K (subcooling zone with Cw at the estimated mean: 1e-4 K)
    @test T_bubble(r, n3.pc) - z3.T_out ≈ 3.0 atol = 1e-3                    # ΔTsub = sp(y) = y + ε²/(4y) + …
    @test isapprox(z3.ysub, xc.ysub; rtol = 1e-3) && isapprox(n3.pc, n.pc; rtol = 1e-5) && z3.x_out < 1e-4
    @test refrigerant_charge(S3, u3).total ≈ M3 rtol = 1e-10                 # the balance closed by the inventory
    c3 = refrigerant_charge(S3, u3)
    # the evaporator reports its channels and ports, the two-phase and suction lines, the shell gas and the oil
    @test n3.M_e ≈ sum(c3.evaporator) - c3.evaporator.volume + c3.lines.twophase + c3.lines.suction + sum(c3.compressor) rtol = 1e-10
    @test isempty(validity_issues(S3, u3))
    # more charge: more subcooling, liquid backing up into the condenser; less: flash gas at the outlet
    zc(Sx, v) = condenser_zones(Sx.components.condenser, physical(Sx, v).condenser, port_values(Sx, v, :condenser))
    Sp, Sm = Sc(M3 + 0.03), Sc(M3 - 0.03)
    zp, zm = zc(Sp, solve_c(Sp)), zc(Sm, solve_c(Sm))
    @test zp.Tb - zp.T_out > 4 && zp.ysub > z3.ysub
    @test zm.x_out > 1e-3 && zm.ysub < 1e-3 && zm.Tb - zm.T_out < 0.01
    # oil solubility at the suction state (NRTL, R290/POE22): the same charge, more of it in the oil
    # than the default 10 % (cold sump, ΔT_sump 10 K): less subcooling; the inventory closes the balance
    cmo = ChargeModel(compressor = CompressorCharge(oil = OilCharge(solubility = R290_POE22_NRTL, lubricant = POE22, ΔT_sump = 10.0)))
    So = heatpump_cycle(evaporator = evap, compressor = comp, condenser = condc, borehole = bhx, Tb = 281.15, Tw_in = 303.15,
                        charge = ChargeBalance(refrigerant = r, M = M3, model = cmo))
    uo = solve_c(So)
    co = refrigerant_charge(So, uo; compressor = cmo.compressor)
    @test isapprox(co.total, M3; rtol = 1e-10) && co.compressor.oil > c3.compressor.oil && zc(So, uo).ysub < z3.ysub
    # with an electronic valve as well: superheat and subcooling both unknowns (construction only)
    Sv = @inferred heatpump_cycle(evaporator = evap, compressor = comp, condenser = condc, borehole = bhx, Tb = 281.15,
                                  Tw_in = 303.15, valve = ExpansionValve(refrigerant = r, model = ElectronicValve(r, 6000.0, 273.15, 313.15)),
                                  charge = ChargeBalance(refrigerant = r, M = M3))
    @test length(Sv) == length(S3) + 2 && keys(Sv.components)[end] === :charge
    @test ntu_counterflow(effectiveness_counterflow(0.7, 0.0, 3.0), 3.0) ≈ 0.7 rtol = 1e-12
    @test ntu_counterflow(effectiveness_counterflow(0.7, 0.0, 1.0), 1.0) ≈ 0.7 rtol = 1e-6
end
