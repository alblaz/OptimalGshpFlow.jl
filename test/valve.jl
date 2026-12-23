# Expansion valves (heat pump item 6b): generic valves sized for a duty, and the closed cycle
# with the superheat set by the valve

@testset "expansion valve: generic valves" begin
    r = SPL_R290
    K = 273.15
    # electronic valve sized for 6 kW at dew 0 °C / condensing 40 °C: the duty at 60 % opening
    eev = ElectronicValve(r, 6000.0, K, K + 40)
    pc, pe = OptimalGshpFlow._p_bubble(r, K + 40), OptimalGshpFlow._p_dew(r, K)
    @test valve_mass_flow(eev, r, pc, pe, 5.0, 0.6) * (h_dew(r, pe) - h_bubble(r, pc)) ≈ 6000.0 rtol = 1e-10
    @test valve_mass_flow(eev, r, 15e5, 4.7e5, 5.0, 0.5) ≈ 0.5 * valve_mass_flow(eev, r, 15e5, 4.7e5, 5.0, 1.0)
    # thermostatic valve sized for the same duty: rated capacity at SS + OS, closed at SS, linear opening
    txv = ThermostaticValve(r, 6000.0, K, K + 40)
    @test txv.p0 == 0 && txv.b == 0 && txv.SS == 3 && txv.OS == 4
    @test valve_mass_flow(txv, r, pc, pe, txv.SS + txv.OS) * (h_dew(r, pe) - h_bubble(r, pc)) ≈ 6000.0 rtol = 1e-10
    pc2, pe2 = 13e5, 4.7e5
    @test valve_mass_flow(txv, r, pc2, pe2, txv.SS) == 0
    @test valve_mass_flow(txv, r, pc2, pe2, txv.SS + 2) ≈ 0.5 * valve_mass_flow(txv, r, pc2, pe2, txv.SS + 4)
    # the bulb's pressure–temperature slope: less capacity at colder evaporation for the same superheat
    pe3 = OptimalGshpFlow._p_dew(r, K - 20)
    @test valve_mass_flow(txv, r, pc, pe3, 7.0) / OptimalGshpFlow._orifice(r, pc, pe3) <
          valve_mass_flow(txv, r, pc, pe, 7.0) / OptimalGshpFlow._orifice(r, pc, pe)
    # bulb pressure (Newton on T_dew, generic) against CoolProp; AD through the flow
    @test OptimalGshpFlow._dew_pressure_near(r, T_dew(r, pe2) + 7, pe2) ≈ OptimalGshpFlow._p_dew(r, T_dew(r, pe2) + 7) rtol = 1e-8
    dm = dderivative(q -> valve_mass_flow(txv, r, pc2, q, 6.0), pe2)
    @test dm ≈ (valve_mass_flow(txv, r, pc2, pe2 + 50, 6.0) - valve_mass_flow(txv, r, pc2, pe2 - 50, 6.0)) / 100 rtol = 1e-5
    # thermostatic_scale: the same characteristic for another duty
    @test thermostatic_scale(r, 9000.0, K, K + 40; valve = txv) ≈ 1.5 rtol = 1e-10
    # load-defined superheat reference: 2 K closed, 3 K at 10 %, 5 K open (generic defaults)
    @test superheat_reference(eev, 0.0) == 2.0 && superheat_reference(eev, 0.1) ≈ 3.0 && superheat_reference(eev, 1.0) ≈ 5.0
    @test superheat_reference(eev, 0.55) ≈ 4.0
end

@testset "expansion valve: closed cycle" begin
    r = SPL_R290
    brine = SecondaryFluid(range(-15. + 273.15, 30 + 273.15, length = 40), "INCOMP::MEA-28%")
    water = SecondaryFluid(range(273.15 + 5, 273.15 + 70, length = 40), "Water")
    ev = EvaporatorDesign(6000., 273., 273 + 40, "R290", "INCOMP::MEA-28%"; U = 2000., ΔTs = 3., ΔT_l = 1.5)
    cd = condenser_design(7641.0, 313.15, 303.15, 308.15, water; U = 2000.)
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
    sized(; kw...) = ElectronicValve(r, 6000.0, 273.15, 313.15; kw...)      # generic, sized for the duty
    fixed = ExpansionValve(refrigerant = r, model = sized(SH_close = 3.5, SH_min = 3.5, SH_max = 3.5))
    S1 = @inferred cycle(fixed)
    @test S1.components.evaporator.superheat isa ValveSuperheat && length(S1) == length(S0) + 2   # ΔTsup and y
    u1 = solve_cycle(S1)
    n1, v1 = physical(S1, u1).nodes, valve_of(S1, u1)
    @test v1.ΔT ≈ 3.5 atol = 1e-5                     # Fischer–Burmeister smoothing: ≈ ε²/(2(1 − y)) ≈ 1e-6 K
    @test isapprox(n1.m, n0.m; rtol = 1e-6) && isapprox(n1.pc, n0.pc; rtol = 1e-6) && isapprox(n1.p_suc, n0.p_suc; rtol = 1e-6)
    @test 0.1 < v1.y < 1 && isapprox(v1.m, n1.m; rtol = 1e-9)

    # high controller settings (4 / 6 / 10 K): on the reference, larger superheat, colder evaporation;
    # the brine evaporator has only ≈ 7–8 K between brine inlet and evaporation: the superheat pinches
    eev = ExpansionValve(refrigerant = r, model = sized(SH_close = 4.0, SH_min = 6.0, SH_max = 10.0))
    S2 = cycle(eev)
    u2 = solve_cycle(S2)
    n2, v2 = physical(S2, u2).nodes, valve_of(S2, u2)
    @test isapprox(v2.ΔT, v2.SH_ref; atol = 1e-3) && 6 < v2.ΔT < 10 && 0.1 < v2.y < 1
    @test T_dew(r, n2.p_suc) < T_dew(r, n1.p_suc) - 1 && n2.m < n1.m
    @test n2.T_suc < n2.T_warm && messages(S2, u2) == ["superheat pinch: Ts_in - (Te + ΔTsup) below ΔTpinch"]
    # heat-pump settings (2 / 3 / 5 K, below the evaporator's temperature difference): valid
    hp = ExpansionValve(refrigerant = r, model = sized())                      # the defaults 2 / 3 / 5 K
    S2b = cycle(hp)
    u2b = solve_cycle(S2b)
    v2b = valve_of(S2b, u2b)
    @test isapprox(v2b.ΔT, v2b.SH_ref; atol = 1e-3) && 3 < v2b.ΔT < 5 && isempty(validity_issues(S2b, u2b))
    # an undersized valve (≈ 4.5 kW fully open at the rating, against 6 kW): fully open, superheat
    # above the reference (capacity limit), the evaporation pulled down; started near saturation
    small = ExpansionValve(refrigerant = r, model = ElectronicValve(C = 0.45 * sized().C, SH_close = 4.0, SH_min = 6.0, SH_max = 10.0))
    S3 = cycle(small)
    u3 = solve_cycle(S3; Te = 271.15, ΔTsup = 9.0, y = 0.99)
    v3 = valve_of(S3, u3)
    @test isapprox(v3.y, 1; atol = 1e-3) && v3.ΔT > 12 && T_dew(r, physical(S3, u3).nodes.p_suc) < T_dew(r, n2.p_suc) - 2

    # thermostatic valve sized for 6 kW: on its flow law, above the static superheat (3 + 4 K at the
    # rated opening: the superheat pinches as with the high electronic settings)
    txv = ExpansionValve(refrigerant = r, model = ThermostaticValve(r, 6000.0, 273.15, 313.15))
    S4 = @inferred cycle(txv)
    @test length(S4) == length(S0) + 1                                                          # ΔTsup
    u4 = solve_cycle(S4)
    n4, v4 = physical(S4, u4).nodes, valve_of(S4, u4)
    @test v4.ΔT > txv.model.SS && isapprox(v4.m, n4.m; rtol = 1e-9) && n4.T_suc < n4.T_warm
end
