# Circulators: constant efficiency, a catalog pump (curves of a speed-controlled circulator) and the
# generic circulator (no manufacturer data: affinity laws, efficiency from the Ecodesign EEI)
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
    # generic: the EEI it was built for, the speed limits, power rising with the duty, the floor P0
    g = GenericCirculator()
    @test isapprox(circulator_eei(g), 0.23; rtol = 1e-12) && 0 < g.η_max < 1
    @test circulator_eei(GenericCirculator(EEI = 0.20)) ≈ 0.20 rtol = 1e-12
    @test circulator_power(g, 0.5 / 3600, Δp(8.6), ρ).status === :above_max_speed       # above the shut-off head
    @test circulator_power(g, 0.2 / 3600, Δp(0.5), ρ).status === :below_min_speed
    Ps = [circulator_power(g, f * 1.8 / 3600, Δp(6.3 * f^1.6), ρ).P1 for f in 0.3:0.1:1.0]   # along a system curve
    @test issorted(Ps) && Ps[1] > g.P0
    # a CSV in the catalog format (round trip)
    mktemp() do path, io
        write(io, "# test\npwm,curve,Q,H,P1\n5,1,0.0,8.0,40.0\n5,1,1.0,7.0,60.0\n5,1,2.0,4.0,80.0\n88,2,0.0,2.0,6.0\n88,2,1.0,1.5,8.0\n88,2,2.0,0.0,10.0\n")
        close(io)
        r = read_circulator(path)
        @test r.Q == c.Q && r.H == c.H && r.P1 == c.P1
    end
end
