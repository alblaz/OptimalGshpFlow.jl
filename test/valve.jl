# Expansion valves (heat pump item 6b): flow laws against the Danfoss catalogs, and the closed cycle
# with the superheat set by the valve

@testset "expansion valve: catalog data" begin
    r = SPL_R290
    K = 273.15
    # Danfoss ETS 6-18, fully open, R290 (data sheet AI227986437323en: 0 K subcooling and superheat)
    eev = ElectronicValve()
    for (tc, te, Q) in ((40, 0, 11.15), (35, -10, 11.24), (50, -20, 11.24), (30, 10, 9.16))
        pc, pe = OptimalGshpFlow._p_bubble(r, tc + K), OptimalGshpFlow._p_dew(r, te + K)
        m = valve_mass_flow(eev, r, pc, pe, 5.0, 1.0)
        @test m * (h_dew(r, pe) - h_bubble(r, pc)) ≈ 1e3Q rtol = 0.01
    end
    @test valve_mass_flow(eev, r, 15e5, 4.7e5, 5.0, 0.5) ≈ 0.5 * valve_mass_flow(eev, r, 15e5, 4.7e5, 5.0, 1.0)
    # Danfoss TD 1 orifice 5, R290, opening superheat 4 K above the static 3 K (data sheet
    # AI218286432213en-000601: liquid 4 K subcooled); the bulb-pressure fit within 6 % for te −30…+10 °C
    txv = ThermostaticValve()
    for (tc, te, Q) in ((35, 0, 5.45), (45, -20, 2.97), (25, -10, 4.18), (55, 10, 6.90))
        pc, pe = OptimalGshpFlow._p_bubble(r, tc + K), OptimalGshpFlow._p_dew(r, te + K)
        m = valve_mass_flow(txv, r, pc, pe, txv.SS + txv.OS)
        hl = h_bubble(r, pc) - cp_bubble(r, pc) * 4.0
        @test m * (h_dew(r, pe) - hl) ≈ 1e3Q rtol = 0.06
    end
    pc, pe = 13e5, 4.7e5
    @test valve_mass_flow(txv, r, pc, pe, txv.SS) == 0                                        # closed at the static superheat
    @test valve_mass_flow(txv, r, pc, pe, txv.SS + 2) ≈ 0.5 * valve_mass_flow(txv, r, pc, pe, txv.SS + 4)
    # bulb pressure (Newton on T_dew, generic) against CoolProp; AD through the flow
    @test OptimalGshpFlow._dew_pressure_near(r, T_dew(r, pe) + 7, pe) ≈ OptimalGshpFlow._p_dew(r, T_dew(r, pe) + 7) rtol = 1e-8
    # at a fixed superheat a higher evaporator pressure opens the valve more (bulb pressure difference)
    dm = dderivative(q -> valve_mass_flow(txv, r, pc, q, 6.0), pe)
    @test dm ≈ (valve_mass_flow(txv, r, pc, pe + 50, 6.0) - valve_mass_flow(txv, r, pc, pe - 50, 6.0)) / 100 rtol = 1e-5
    # sizing: the scaled valve's rated capacity is the duty
    sc = thermostatic_scale(r, 6000.0, 273.15, 313.15)
    v6 = ThermostaticValve(scale = sc)
    pc, pe = OptimalGshpFlow._p_bubble(r, 313.15), OptimalGshpFlow._p_dew(r, 273.15)
    @test valve_mass_flow(v6, r, pc, pe, v6.SS + v6.OS) * (h_dew(r, pe) - h_bubble(r, pc)) ≈ 6000.0 rtol = 1e-10
    # load-defined superheat reference (EKD 316 factory settings): 4 K closed, 6 K at 10 %, 10 K open
    @test superheat_reference(eev, 0.0) == 4.0 && superheat_reference(eev, 0.1) ≈ 6.0 && superheat_reference(eev, 1.0) ≈ 10.0
    @test superheat_reference(eev, 0.55) ≈ 8.0
end

@testset "expansion valve: closed cycle" begin
    r = SPL_R290
    brine = SecondaryFluid(range(-15. + 273.15, 30 + 273.15, length = 40), "INCOMP::MEA-28%")
    water = SecondaryFluid(range(273.15 + 5, 273.15 + 70, length = 40), "Water")
    ev = EvaporatorDesign(6000., 273., 273 + 40, "R290", "INCOMP::MEA-28%"; U = 2000., ΔTs = 3., ΔT_l = 1.5)
    cd = condenser_design(7641.0, 313.15, 303.15, 308.15, water)
    evap = Evaporator(refrigerant = r, secondaryfluid = brine, plateheatexchanger = PlateHeatExchanger(ev.A, 0.5, 0.15),
                      hei = nothing, hei_nominal = ev.hei, Vs = ev.Vs, Vref = ev.Vref, ΔTsup = 3.5)
    comp = Compressor(refrigerant = r, ηis = 0.7)
    cond = Condenser(refrigerant = r, secondaryfluid = water, plateheatexchanger = PlateHeatExchanger(cd.A, 0.5, 0.15),
                     Vs = cd.Vs, Qscale = 7641.0)
    bhx = BoreholeHX(borehole = SingleUPipeBorehole(H = 200., D = 4., λg = 3., pipe_position = ((0.04, 0.), (-0.04, 0.))),
                     secondaryfluid = brine, Vs = ev.Vs, λground = 3.)
    cycle(valve) = heatpump_cycle(evaporator = evap, compressor = comp, condenser = cond, borehole = bhx, Tb = 281.15,
                                  Tw_in = 303.15, valve = valve)
    function solve_cycle(S; Te = 273.15, kw...)
        u0 = heatpump_guess(S; Te = Te, Tc = 313.15, T_cold = 275., T_warm = 278., Tw_out = 308.15, kw...)
        u, its = newton_solve((du, u) -> OptimalGshpFlow.residual!(du, u, S), u0; tol = 1e-11)
        @test its > 0
        return u
    end
    # a valve without unknowns (thermostatic) has no entry in `physical`
    valve_of(S, u) = valve_state(S.components.valve, get(physical(S, u), :valve, (;)), port_values(S, u, :valve))
    messages(S, u) = [i.message for i in validity_issues(S, u)]

    # reference: perfect superheat control (ΔTsup = 3.5 K)
    S0 = cycle(nothing)
    n0 = physical(S0, solve_cycle(S0)).nodes

    # electronic valve with a fixed setpoint equal to ΔTsup: the same cycle
    fixed = ExpansionValve(refrigerant = r, model = ElectronicValve(SH_close = 3.5, SH_min = 3.5, SH_max = 3.5))
    S1 = @inferred cycle(fixed)
    @test S1.components.evaporator.superheat isa ValveSuperheat && length(S1) == length(S0) + 2   # ΔTsup and y
    u1 = solve_cycle(S1)
    n1, v1 = physical(S1, u1).nodes, valve_of(S1, u1)
    @test v1.ΔT ≈ 3.5 atol = 1e-5                     # Fischer–Burmeister smoothing: ≈ ε²/(2(1 − y)) ≈ 1e-6 K
    @test isapprox(n1.m, n0.m; rtol = 1e-6) && isapprox(n1.pc, n0.pc; rtol = 1e-6) && isapprox(n1.p_suc, n0.p_suc; rtol = 1e-6)
    @test 0.1 < v1.y < 1 && isapprox(v1.m, n1.m; rtol = 1e-9)

    # factory controller settings (6–10 K): on the reference, larger superheat, colder evaporation; the
    # brine evaporator has only ≈ 7–8 K between brine inlet and evaporation: the superheat pinches
    eev = ExpansionValve(refrigerant = r, model = ElectronicValve())
    S2 = cycle(eev)
    u2 = solve_cycle(S2)
    n2, v2 = physical(S2, u2).nodes, valve_of(S2, u2)
    @test isapprox(v2.ΔT, v2.SH_ref; atol = 1e-3) && 6 < v2.ΔT < 10 && 0.1 < v2.y < 1
    @test T_dew(r, n2.p_suc) < T_dew(r, n1.p_suc) - 1 && n2.m < n1.m
    @test n2.T_suc < n2.T_warm && messages(S2, u2) == ["superheat pinch: Ts_in - (Te + ΔTsup) below ΔTpinch"]
    # heat-pump settings (2 / 3 / 5 K, below the evaporator's temperature difference): valid
    hp = ExpansionValve(refrigerant = r, model = ElectronicValve(SH_close = 2.0, SH_min = 3.0, SH_max = 5.0))
    S2b = cycle(hp)
    u2b = solve_cycle(S2b)
    v2b = valve_of(S2b, u2b)
    @test isapprox(v2b.ΔT, v2b.SH_ref; atol = 1e-3) && 3 < v2b.ΔT < 5 && isempty(validity_issues(S2b, u2b))
    # an undersized valve (40 % of the flow coefficient): fully open, superheat above the reference
    # (capacity limit), the evaporation pulled down; started near saturation
    small = ExpansionValve(refrigerant = r, model = ElectronicValve(C = 0.4 * ElectronicValve().C))
    S3 = cycle(small)
    u3 = solve_cycle(S3; Te = 271.15, ΔTsup = 9.0, y = 0.99)
    v3 = valve_of(S3, u3)
    @test isapprox(v3.y, 1; atol = 1e-3) && v3.ΔT > 12 && T_dew(r, physical(S3, u3).nodes.p_suc) < T_dew(r, n2.p_suc) - 2

    # thermostatic valve sized for 6 kW: on its flow law, above the static superheat (3 + 4 K at the
    # rated opening: the superheat pinches as with the factory electronic settings)
    txv = ExpansionValve(refrigerant = r, model = ThermostaticValve(scale = thermostatic_scale(r, 6000.0, 273.15, 313.15)))
    S4 = @inferred cycle(txv)
    @test length(S4) == length(S0) + 1                                                          # ΔTsup
    u4 = solve_cycle(S4)
    n4, v4 = physical(S4, u4).nodes, valve_of(S4, u4)
    @test v4.ΔT > txv.model.SS && isapprox(v4.m, n4.m; rtol = 1e-9) && n4.T_suc < n4.T_warm
end
