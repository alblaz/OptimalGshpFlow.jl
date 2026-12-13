# (T, v) state layer for ClapeyronRefrigerant (feature/property-interface, step 2)
using ForwardDiff

@testset "(T, v) state layer" begin
    for r in (ClapeyronRefrigerant("R290"), ClapeyronRefrigerant("R290"; transport = EntropyScalingTransport()),
              ClapeyronRefrigerant(["R32", "R1234yf"]; mass_fractions = [0.215, 0.785], name = "R454C"))
        p = 4.7e5
        for (T, phase) in ((T_dew(r, p) + 5, :vapor), (T_bubble(r, p) - 5, :liquid))
            v = volume_pT(r, p, T; phase = phase)
            # explicit (T, v) evaluations reproduce the (p, T) functions
            @test p_Tv(r, T, v) ≈ p rtol = 1e-12
            @test abs(pressure_residual(r, T, v, p)) < 1e-12
            @test h_Tv(r, T, v)  ≈ h_pT(r, p, T; phase = phase)  rtol = 1e-12
            @test s_Tv(r, T, v)  ≈ s_pT(r, p, T; phase = phase)  rtol = 1e-12
            @test cp_Tv(r, T, v) ≈ cp_pT(r, p, T; phase = phase) rtol = 1e-12
            @test ρ_Tv(r, T, v)  ≈ ρ_pT(r, p, T; phase = phase)  rtol = 1e-12
            if !(phase === :liquid && r.transport isa CoolPropTransport)   # (p, T) liquid via CoolProp: PT flash
                @test μ_Tv(r, T, v) ≈ μ_pT(r, p, T; phase = phase) rtol = 1e-10
                @test λ_Tv(r, T, v) ≈ λ_pT(r, p, T; phase = phase) rtol = 1e-10
            end
            # log-scale volume map: co-volume to ∞
            @test volume_from_R(r, volume_to_R(r, v)) ≈ v rtol = 1e-14
            @test volume_from_R(r, -20.) > r.vmin
            # AD in (T, v) agrees with central differences
            for f in (p_Tv, h_Tv, s_Tv, cp_Tv, μ_Tv, λ_Tv)
                g = dgradient(x -> f(r, x[1], x[2]), [T, v])
                @test g[1] ≈ (f(r, T + 1e-3, v) - f(r, T - 1e-3, v)) / 2e-3 rtol = 1e-5
                @test g[2] ≈ (f(r, T, v * (1 + 1e-6)) - f(r, T, v * (1 - 1e-6))) / (2e-6 * v) rtol = 1e-5
            end
        end
    end

    # a (T, v) state closed by Newton on the pressure residual, from an ideal-gas guess.
    # In a `let`: `p` is also assigned in the loop above, and a closure capturing a variable assigned
    # in two places is boxed (abstract types down into Clapeyron).
    let r = ClapeyronRefrigerant("R290"), p = 4.7e5, T = T_dew(r, p) + 5
        u = volume_to_R(r, 8.314462618 * T / p)
        for _ in 1:20
            f = pressure_residual(r, T, volume_from_R(r, u), p)
            abs(f) < 1e-13 && break
            u -= f / dderivative(x -> pressure_residual(r, T, volume_from_R(r, x), p), u)
        end
        @test volume_from_R(r, u) ≈ volume_pT(r, p, T; phase = :vapor) rtol = 1e-10

        # CoolProp transport through the cached AbstractState equals PropsSI
        @test μ_pT(r, p, T) == PropsSI("V", "P", p, "T", T, "R290")
        @test λ_dew(r, p) == PropsSI("CONDUCTIVITY", "P", p, "Q", 1, "R290")
    end
end

@testset "vapour (T, v) flashes, saturated properties" begin
    r = ClapeyronRefrigerant("R290")
    OG = OptimalGshpFlow
    pc, pe = 13.5e5, 3.9e5
    # (T, v) flash against the (p, T) functions, discharge-like states
    for T in (T_dew(r, pc) + 0.5, 340.0, 375.0)
        h, s = h_pT(r, pc, T; phase = :vapor), s_pT(r, pc, T; phase = :vapor)
        Tf, vf = OG.vapour_Tv_flash(r, pc, h, :h; n = 5)
        @test isapprox(Tf, T; rtol = 1e-12) && isapprox(vf, volume_pT(r, pc, T; phase = :vapor); rtol = 1e-10)
        @test OG.vapour_h_ps(r, pc, s) ≈ h rtol = 1e-12
    end
    # isentropic compression from a suction state: as Clapeyron's p–s flash
    s = s_pT(r, pe, 268.0; phase = :vapor)
    @test OG.vapour_h_ps(r, pc, s) ≈ h_ps(r, pc, s; phase = :vapor) rtol = 1e-11
    # below the dew point (solver iterates): linear in h with the dew cp, C¹ at the dew point
    hd, Td = h_dew(r, pc), T_dew(r, pc)
    @test OG.vapour_T_ph(r, pc, hd - 100) ≈ Td - 100 / cp_dew(r, pc) rtol = 1e-10
    @test isapprox(dderivative(h -> OG.vapour_T_ph(r, pc, h), hd - 1e-3), dderivative(h -> OG.vapour_T_ph(r, pc, h), hd + 1e-3); rtol = 1e-4)
    # AD through the flash (in h and in p) against central differences
    h = h_pT(r, pc, 345.0; phase = :vapor)
    @test isapprox(dderivative(q -> OG.vapour_T_ph(r, pc, q), h),
                   (OG.vapour_T_ph(r, pc, h + 1) - OG.vapour_T_ph(r, pc, h - 1)) / 2; rtol = 1e-6)
    @test isapprox(dderivative(q -> OG.vapour_T_ph(r, q, h), pc),
                   (OG.vapour_T_ph(r, pc + 10, h) - OG.vapour_T_ph(r, pc - 10, h)) / 20; rtol = 1e-6)
    # dew temperature: exact inversion of the superancillary, dT/dp by AD
    @test p_sat(r, T_dew(r, pc)) ≈ pc rtol = 1e-14
    @test isapprox(dderivative(q -> T_dew(r, q), pc), (T_dew(r, pc + 10) - T_dew(r, pc - 10)) / 20; rtol = 1e-6)
    # one saturation evaluation gives the separate calls
    sat = OG.saturated_props(r, pc)
    ref = (T_dew(r, pc), T_bubble(r, pc), h_dew(r, pc), h_bubble(r, pc), ρ_dew(r, pc), ρ_bubble(r, pc), cp_bubble(r, pc))
    @test all(isapprox.(values(sat), ref; rtol = 1e-12))
    # concrete for a Dual pressure (Clapeyron returns Union{Float64, Dual} volumes: Float64 NaN branch)
    pd = ForwardDiff.Dual{TT{Float64}}(pc, 1.0)
    @test (@inferred OG.saturated_props(r, pd)) isa NamedTuple
    @test (@inferred ρ_bubble(r, pd)) isa ForwardDiff.Dual
    # vapour properties from one volume solve
    @test all(isapprox.(OG.vapour_props_pT(r, pc, 340.0), (ρ_pT(r, pc, 340.0; phase = :vapor), μ_pT(r, pc, 340.0; phase = :vapor),
                                                         λ_pT(r, pc, 340.0; phase = :vapor), cp_pT(r, pc, 340.0; phase = :vapor)); rtol = 1e-10))
end

@testset "explicit saturation at T (superancillaries)" begin
    for f in ("R290", "R32", "R1234yf", "R134a")
        r = ClapeyronRefrigerant(f)
        @test r.superancillary
        pure = r.eos.pures[1]
        for T in (0.6, 0.7, 0.8, 0.9, 0.97) .* r.Tcrit
            p, vl, vv = saturation_T(r, T)
            # phase equilibrium: equal pressure and Gibbs energy of both phases
            @test p_Tv(r, T, vl) ≈ p rtol = 1e-9
            @test p_Tv(r, T, vv) ≈ p rtol = 1e-9
            @test h_Tv(r, T, vv) - T * s_Tv(r, T, vv) ≈ h_Tv(r, T, vl) - T * s_Tv(r, T, vl) atol = 1e-9 * r.Tcrit * 8.314 / r.M
            # agrees with CoolProp and with the iterative solver (fallback path)
            @test p ≈ PropsSI("P", "T", T, "Q", 1, f) rtol = 1e-9
            ps, vls, vvs = OptimalGshpFlow._saturation_solve(pure, T)
            @test p ≈ ps rtol = 1e-9
            @test vl ≈ vls rtol = 1e-9
            @test vv ≈ vvs rtol = 1e-9
            # exact AD: Clausius-Clapeyron
            @test dderivative(t -> p_sat(r, t), T) ≈ r.M * (h_Tv(r, T, vv) - h_Tv(r, T, vl)) / (T * (vv - vl)) rtol = 1e-9   # h per kg, v molar
        end
        @test isnan(p_sat(r, r.Tcrit + 1))
        @test r.Ttriple < 0.6 * r.Tcrit
    end
    # consistent with the pressure-based dew point
    r = ClapeyronRefrigerant("R290")
    p, _, vv = saturation_T(r, 268.15)
    @test T_dew(r, p) ≈ 268.15 rtol = 1e-10
    @test h_Tv(r, 268.15, vv) ≈ h_dew(r, p) rtol = 1e-9
    @test_throws ArgumentError saturation_T(ClapeyronRefrigerant(["R32", "R1234yf"]; mass_fractions = [0.215, 0.785]), 270.)
end

# R744: triple point (216.6 K) above 0.6 Tc (182 K). Superancillary detection must only sample
# inside (Ttriple, Tcrit), and the dew point at a given pressure must not be NaN
# (Clapeyron 0.6.30 saturation_temperature returns NaN for R744 at every pressure).
@testset "R744 saturation" begin
    r = ClapeyronRefrigerant("R744")
    @test r.superancillary
    for p in (6e5, 2e6, 3.5e6, 6e6)
        @test T_dew(r, p) ≈ PropsSI("T", "P", p, "Q", 1, "R744") rtol = 1e-9
        @test T_bubble(r, p) ≈ PropsSI("T", "P", p, "Q", 0, "R744") rtol = 1e-9
        @test h_dew(r, p) - h_bubble(r, p) ≈ PropsSI("H", "P", p, "Q", 1, "R744") - PropsSI("H", "P", p, "Q", 0, "R744") rtol = 1e-7
        @test dderivative(q -> T_dew(r, q), p) ≈ (T_dew(r, p + 1) - T_dew(r, p - 1)) / 2 rtol = 1e-6
    end
end
