# SingleUPipeBorehole must be constructible with the default keyword values and
# give a borehole inlet coefficient k_i in (0, 1).
@testset "SingleUPipeBorehole" begin
    bh = SingleUPipeBorehole(H = 200., D = 4., λg = 3., pipe_position = ((0.04, 0.0), (-0.04, 0.0)))
    @test bh isa SingleUPipeBorehole
    @test OptimalGshpFlow.get_H(bh) == 200.

    Trange = range(-15. + 273.15, 30 + 273.15, length = 40)
    sf = SecondaryFluid(Trange, "INCOMP::MEA-28%")
    k_i = OptimalGshpFlow.uniform_Tb_coeffs(bh, 3.5, 0.5, 278.15, sf)
    @test 0 < k_i < 1
end

# Leg-to-wall resistances against pygfunction 2.x (`pipes.thermal_resistances`, line source J = 0,
# multipole J = 3): 115 mm borehole, PE 40 × 2.35 legs at ±35 mm, ground λ = 3, fluid-side 0.05 m K/W
@testset "borehole_resistance_matrix vs pygfunction" begin
    rb, rpo = 0.0575, 0.020
    x = rb - rpo - 0.0025
    Rhp = 0.05
    # λg => (R11 J0, R12 J0, Rb J3)
    refs = (0.57 => (0.304333, 0.004977, 0.142856), 1.5 => (0.193110, -0.009724, 0.091441))
    for (λg, (R11, R12, Rb3)) in refs
        bh = SingleUPipeBorehole(H = 200., D = 4., λg = λg, rb = rb, rpo = rpo, rpi = rpo * (1 - 2/17),
                                 pipe_position = ((x, 0.0), (-x, 0.0)))
        R = OptimalGshpFlow.borehole_resistance_matrix(bh, 3.0)
        @test R[1, 1] + Rhp ≈ R11 atol = 2e-6
        @test R[1, 2] ≈ R12 atol = 2e-6
        @test R[2, 2] == R[1, 1]
        # line source vs multipole: 0.3 % for grout, 8 % for stagnant water (λg 0.57)
        Rb = (R[1, 1] + Rhp + R[1, 2]) / 2
        @test isapprox(Rb, Rb3; rtol = λg > 1 ? 3e-3 : 0.09)
    end
end
