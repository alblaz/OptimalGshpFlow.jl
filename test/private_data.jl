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
