# OptimalGshpFlow

[![Build Status](https://github.com/alblaz/OptimalGshpFlow.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/alblaz/OptimalGshpFlow.jl/actions/workflows/CI.yml?query=branch%3Amain)

Steady-state simulation of a ground-source heat pump (evaporator, compressor, condenser, expansion
valve, borehole) to find the optimal brine flow. Development status and decisions:
[`docs/dev/ROADMAP.md`](docs/dev/ROADMAP.md).

## Data sources

The package uses open data and cited literature; the source documents are not distributed.

| Data | Source | Terms |
|---|---|---|
| Refrigerant, brine and water properties | [CoolProp](http://www.coolprop.org), [Clapeyron.jl](https://github.com/ClapeyronThermo/Clapeyron.jl) | MIT (dependencies) |
| Outdoor temperature bins, Stockholm (`examples/data/stockholm_bins.csv`) | SMHI open data, station 98230 | CC BY 4.0 (attribution in the file) |
| Heating curve (`examples/effects.jl`) | Modelica Buildings Library, `SupplyReturnTemperatureReset` | BSD 3-Clause, reimplemented |
| Correlations and their coefficients | published papers and handbooks, cited in the docstrings | cited |

Some default parameters are fitted to manufacturer data sheets (cited in the docstrings); they are
being replaced by generic defaults, with manufacturer-derived parameters supplied as private data.
