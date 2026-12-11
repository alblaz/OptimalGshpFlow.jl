# Private data (not in the repository; `data_dir`): run only where it is present (skipped in CI)
@testset "private data" begin
    @test has_data(:circulator, "no such pump") == false
    mktempdir() do d
        withenv("OPTIMALGSHPFLOW_DATA" => d) do
            @test data_dir() == d && !has_data(:valve, "x")
            @test_throws ArgumentError load_data(:valve, "x")
            write(joinpath(d, "valves.toml"), "[x]\nmodel = \"ElectronicValve\"\nC = 1.5e-6\nsource = \"test\"\n[y]\nmodel = \"Evil\"\n")
            @test has_data(:valve, "x") && load_data(:valve, "x").C == 1.5e-6
            @test_throws ArgumentError load_data(:valve, "y")                     # only the registered models
        end
    end
    # private valve fits against their catalog capacities (checks/valve_capacities.toml)
    checks = joinpath(data_dir(), "checks", "valve_capacities.toml")
    if isfile(checks)
        r, K = SPL_R290, 273.15
        for (name, c) in OptimalGshpFlow.TOML.parsefile(checks)
            has_data(:valve, name) || continue
            v = load_data(:valve, name)
            sub = get(c, "subcooling", 0.0)
            for (tc, te, Q) in c["points"]
                pc, pe = OptimalGshpFlow._p_bubble(r, tc + K), OptimalGshpFlow._p_dew(r, te + K)
                m = v isa ElectronicValve ? valve_mass_flow(v, r, pc, pe, 5.0, 1.0) : valve_mass_flow(v, r, pc, pe, v.SS + v.OS)
                hl = h_bubble(r, pc) - cp_bubble(r, pc) * sub
                @test isapprox(m * (h_dew(r, pe) - hl), 1e3Q; rtol = c["rtol"])
            end
        end
    else
        @info "private data: no valve checks in $(data_dir()), skipped"
    end
    # private compressor fits against their manufacturer points (checks/compressor_points.toml)
    cchecks = joinpath(data_dir(), "checks", "compressor_points.toml")
    if isfile(cchecks)
        r = SPL_R290
        for (name, c) in OptimalGshpFlow.TOML.parsefile(cchecks)
            has_data(:compressor, name) || continue
            sc = load_data(:compressor, name)
            a1, a2, a3 = c["atol"]
            for (tc, te, ηK, ηS, td) in c["points"]
                pe, pc = OptimalGshpFlow._p_dew(r, 273.15 + te), OptimalGshpFlow._p_dew(r, 273.15 + tc)
                Tsu = 273.15 + te + c["superheat"]
                m = compressor_mass_flow(sc, r, pe, Tsu, 0.0, pc)
                st = compressor_state(sc, r, pe, Tsu, 0.0, pc, m)
                Δh_is = vapour_h_ps(r, pc, s_pT(r, pe, Tsu; phase = :vapor)) - st.h_in
                @test isapprox(m * Δh_is / st.W, ηK; atol = a1)
                @test isapprox(m / (ρ_pT(r, pe, Tsu; phase = :vapor) * sc.Vs), ηS; atol = a2)
                @test isapprox(vapour_T_ph(r, pc, st.h_out), 273.15 + td; atol = a3)
            end
        end
    else
        @info "private data: no compressor checks in $(data_dir()), skipped"
    end
    # every circulator of the private data: its catalog points reproduced
    names = data_names(:circulator)
    isempty(names) && @info "private data: no circulators in $(data_dir()), their tests skipped"
    for n in names
        c = load_data(:circulator, n)
        ρ = 998.0
        k = length(c.Q) ÷ 2 + 1
        q, h, w = c.Q[k][2], c.H[k][2], c.P1[k][2]
        @test isapprox(circulator_power(c, q / 3600, h * ρ * 9.81, ρ).P1, w; rtol = 1e-9)
    end
end
