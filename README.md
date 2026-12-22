# OptimalGshpFlow

[![Build Status](https://github.com/alblaz/OptimalGshpFlow.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/alblaz/OptimalGshpFlow.jl/actions/workflows/CI.yml?query=branch%3Amain)

Steady-state simulation of a ground-source heat pump (evaporator, compressor, condenser, expansion
valve, borehole) to find the optimal brine flow. Development status and decisions:
[`docs/dev/ROADMAP.md`](docs/dev/ROADMAP.md).

## Data sources

The package uses open data and cited literature.

| Data | Source | Terms |
|---|---|---|
| Refrigerant, brine and water properties | [CoolProp](http://www.coolprop.org), [Clapeyron.jl](https://github.com/ClapeyronThermo/Clapeyron.jl) | MIT (dependencies) |
| Outdoor temperature bins, Stockholm (`examples/data/stockholm_bins.csv`) | SMHI open data, station 98230 | CC BY 4.0 (attribution in the file) |
| Generic circulator (`GenericCirculator`) | EU Ecodesign regulation for circulators, (EC) 641/2009 as amended by (EU) 622/2012 (EEI procedure); speed range and electronics floor assumed | EU legislation, reusable |
| Generic scroll compressor (`ScrollCompressor`) | Cuevas et al. (2010), Appl. Therm. Eng. 30, 605–615: identified parameters of a hermetic scroll | cited |
| Refrigerant solubility in oils (`examples/data/oil_solubility_*.csv`; fitted `R290_*_NRTL`) | Czubinski et al. (2020), Int. J. Refrig. 114, 79–87 (R290/POE ISO 22); Wang et al. (2021), Int. J. Refrig. 124, 13–19 (R290/mineral oils); Tesser et al. (1999), J. Fluorine Chem. 99, 29–36 (R134a, R236fa/POE; model parameters) | measured values transcribed and cited (factual data); articles not redistributed |
| Certified COP and SCOP of brine-to-water heat pumps (statistics in `docs/dev/ROADMAP.md`) | Heat Pump Keymark data via [hplib](https://github.com/FZJ-IEK3-VSA/hplib), Tjaden, Hoops, Rösken (2021), doi:10.5281/zenodo.5521597 | CC BY 4.0; derived statistics only |
| Heating curve (`examples/effects.jl`) | Modelica Buildings Library, `SupplyReturnTemperatureReset` | BSD 3-Clause, reimplemented |
| Correlations and their coefficients | published papers and handbooks, cited in the docstrings | cited |

All default parameters are generic: published values or sizing for the duty. Parameters of
specific products can be supplied as private data (below).

## Private data

Your own parameter sets (e.g. catalog curves of a specific product) can be plugged in without
putting them in the repository: they are read from `ENV["OPTIMALGSHPFLOW_DATA"]`, by default
`~/.optimalgshpflow/data` (`data_dir()`), with `has_data(kind, name)` and `load_data(kind, name)`:

```
circulators/<name>.csv    curves of a circulator (columns pwm,curve,Q,H,P1; read_circulator)
valves.toml               [<name>] model = "ElectronicValve" | "ThermostaticValve", its parameters
compressors.toml          [<name>] model = "ScrollCompressor", its parameters
```

Without them the examples use the generic models and the tests of private data are skipped.
