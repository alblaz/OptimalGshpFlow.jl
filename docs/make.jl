#= Documentation site (Documenter.jl). Build it in the docs/ environment (Julia ≥ 1.11, for `[sources]`):
    include("docs/make.jl")
then open docs/build/index.html. The development notes of docs/dev/ are not part of the site.
Blocks marked `@example` run at every build: only small, fast cases; long studies as stored results.
=#
using Documenter, OptimalGshpFlow
using NonlinearSolve, OrdinaryDiffEqRosenbrock      # load the package extensions

const ON_CI = get(ENV, "CI", "false") == "true"

DocMeta.setdocmeta!(OptimalGshpFlow, :DocTestSetup, :(using OptimalGshpFlow); recursive = true)

makedocs(
    sitename = "OptimalGshpFlow.jl",
    authors = "Alberto Lazzarotto",
    modules = [OptimalGshpFlow],
    repo = Remotes.GitHub("alblaz", "OptimalGshpFlow.jl"),
    format = Documenter.HTML(prettyurls = ON_CI, canonical = "https://alblaz.github.io/OptimalGshpFlow.jl", edit_link = "main",
                             size_threshold = 600 * 1024, size_threshold_warn = 400 * 1024),
    pages = [
        "Home" => "index.md",
        "Tutorial" => "tutorials/optimal_flow.md",
        "The heat pump" => [
            "heatpump/method.md",
            "heatpump/cycle.md",
            "heatpump/connecting.md",
            "heatpump/evaporator.md",
            "heatpump/compressor.md",
            "heatpump/condenser.md",
            "heatpump/valve_charge.md",
            "heatpump/properties.md",
        ],
        "API reference" => [
            "api/components.md",
            "api/correlations.md",
            "api/properties.md",
            "api/charge.md",
            "api/borehole.md",
            "api/dynamics.md",
            "api/solving.md",
        ],
    ],
    checkdocs = :exports,
)

ON_CI && deploydocs(repo = "github.com/alblaz/OptimalGshpFlow.jl.git", devbranch = "main")
