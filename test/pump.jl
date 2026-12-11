# Circulators: constant efficiency and a catalog pump (curves of a speed-controlled circulator)
@testset "circulator" begin
    p = ConstantEfficiencyPump(0.3)
    @test circulator_power(p, 5e-4, 6e4, 1040.0).P1 ≈ 5e-4 * 6e4 / 0.3
    # two curves (maximum and minimum speed): interpolation in head at the flow, power with the same weight
    c = CatalogCirculator("test", [(Q = [0.0, 1.0, 2.0], H = [8.0, 7.0, 4.0], P1 = [40.0, 60.0, 80.0]),
                                   (Q = [0.0, 1.0, 2.0], H = [2.0, 1.5, 0.0], P1 = [6.0, 8.0, 10.0])])
    ρ = 998.0
    Δp(H) = H * ρ * 9.81
    V = 1.0 / 3600
    @test circulator_power(c, V, Δp(7.0), ρ).P1 ≈ 60 && circulator_power(c, V, Δp(1.5), ρ).P1 ≈ 8
    mid = circulator_power(c, V, Δp(4.25), ρ)
    @test mid.P1 ≈ 34 && mid.setting ≈ 0.5 && mid.status === :ok
    @test circulator_power(c, V, Δp(1.0), ρ).status === :below_min_speed && circulator_power(c, V, Δp(7.5), ρ).status === :above_max_speed
    # the data file of the examples: on a catalog curve the catalog power, below the lowest curve invalid
    upm = read_circulator(joinpath(@__DIR__, "..", "examples", "data", "upm_geo_25_85.csv"))
    @test length(upm.Q) == 8 && all(issorted, upm.Q)
    q, h, w = upm.Q[3][5], upm.H[3][5], upm.P1[3][5]
    @test circulator_power(upm, q / 3600, Δp(h), ρ).P1 ≈ w rtol = 1e-9
    @test circulator_power(upm, 0.3 / 3600, Δp(0.5), ρ).status === :below_min_speed
end
