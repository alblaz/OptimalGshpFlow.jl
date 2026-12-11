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
    if has_data(:circulator, "upm_geo_25_85")
        upm = load_data(:circulator, "upm_geo_25_85")
        ρ = 998.0
        q, h, w = upm.Q[3][5], upm.H[3][5], upm.P1[3][5]
        @test length(upm.Q) == 8 && isapprox(circulator_power(upm, q / 3600, h * ρ * 9.81, ρ).P1, w; rtol = 1e-9)
    else
        @info "private data: no upm_geo_25_85 circulator in $(data_dir()), its test skipped"
    end
end
