# Refrigerant solubility in the compressor oil (feature/oil-solubility): activity models, their
# inversion (values and ForwardDiff derivatives), the generic saturation pressure, the charge term
@testset "oil solubility" begin
    r = SPL_R290
    cla = ClapeyronRefrigerant("R290")
    # generic p_sat (Newton on T_bubble) against the explicit superancillary one; on the spline R290
    @test invoke(p_sat, Tuple{OptimalGshpFlow.AbstractRefrigerant, Float64}, cla, 283.15) ≈ p_sat(cla, 283.15) rtol = 1e-10
    @test T_bubble(r, p_sat(r, 268.15)) ≈ 268.15 rtol = 1e-10
    @test @inferred(p_sat(r, 268.15)) ≈ p_sat(cla, 268.15) rtol = 2e-3

    rM = POE22.M / OptimalGshpFlow.molar_mass(r)
    fh = FloryHuggins(d0 = 0.3, d1 = 180.0, b1 = 0.2)
    T = 300.0
    for m in (R290_POE22_NRTL, R290_MO4GS_NRTL, fh), w in (0.01, 0.1, 0.3)
        a = oil_activity(m, T, w, rM)
        @test isapprox(dissolved_fraction(m, r, POE22, a * p_sat(r, T), T), w; rtol = 1e-9)   # round trip
    end
    # Flory–Huggins limits: a → w at r = 1, χ = 0 (Raoult in mass fractions); NRTL: a → x1 at τ = 0
    @test oil_activity(FloryHuggins(d0 = 0.0), T, 0.2, 1.0) ≈ 0.2
    @test oil_activity(NRTL(a12 = 0, b12 = 0, a21 = 0, b21 = 0), T, 0.2, rM) ≈ 0.2 / (0.2 + 0.8 / rM)
    # bounds: refrigerant at or above saturation → w_max; constant model passes through
    @test dissolved_fraction(R290_POE22_NRTL, r, POE22, 1.01p_sat(r, T), T) == 0.99
    @test dissolved_fraction(ConstantSolubility(0.1), r, POE22, 4e5, T) === 0.1
    # derivatives through p and T: the final Newton step carries them (implicit function theorem)
    f(x) = dissolved_fraction(R290_POE22_NRTL, r, POE22, x[1], x[2])
    x0 = [4e5, 300.0]
    g = dgradient(f, x0)
    @test isapprox(g[1], (f([4e5 + 10, 300.0]) - f([4e5 - 10, 300.0])) / 20; rtol = 1e-6)
    @test isapprox(g[2], (f([4e5, 300.01]) - f([4e5, 299.99])) / 0.02; rtol = 1e-6)
    @test g[1] > 0 && g[2] < 0                       # more soluble at higher pressure, less in warmer oil

    # Tesser et al. (1999), R134a / Icematic SW32 (547 g/mol), variant 2 (b1, b2): two points of their
    # Table 5 (examples/data) within their fit's scatter (mean 1.76 %)
    r134a = ClapeyronRefrigerant("R134a")
    sw32 = Lubricant(name = "Icematic SW32", M = 0.547)
    m2 = FloryHuggins(b1 = 0.14424, b2 = -1.17894)
    rS = sw32.M / OptimalGshpFlow.molar_mass(r134a)
    for (w, TK, p) in ((0.3767, 293.15, 4.636e5), (0.6654, 313.15, 9.624e5))
        @test isapprox(oil_activity(m2, TK, w, rS) * p_sat(r134a, TK), p; rtol = 0.05)
    end

    # the charge term: the default (constant 10 %) is the inventory's former value; the NRTL model at the
    # suction state, sump ΔT_sump above the suction gas
    @test OptimalGshpFlow.dissolved_mass(OilCharge()) ≈ 0.96 * 0.1 / 0.9
    @test dissolved_mass(OilCharge(), r, 3e5, 270.0) ≈ 0.96 * 0.1 / 0.9
    oc = OilCharge(solubility = R290_POE22_NRTL, lubricant = POE22)
    w = dissolved_fraction(R290_POE22_NRTL, r, POE22, p_sat(r, 268.15), 268.15 + 20.0)
    @test @inferred(dissolved_mass(oc, r, p_sat(r, 268.15), 268.15 + 5.0)) ≈ 0.96w / (1 - w)
    @test 0.06 < w < 0.15                            # ≈ 10 % measured in running compressors
end
