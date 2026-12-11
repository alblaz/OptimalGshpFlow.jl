# OptimalGshpFlow

[![Build Status](https://github.com/alblaz/OptimalGshpFlow.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/alblaz/OptimalGshpFlow.jl/actions/workflows/CI.yml?query=branch%3Amain)

Steady-state simulation of a ground-source heat pump (evaporator, compressor, condenser, expansion
valve, borehole) to find the optimal brine flow. Development status and decisions:
[`docs/dev/ROADMAP.md`](docs/dev/ROADMAP.md).

## Data sources

External data used by the package, its tests and its examples: where it comes from and on what
terms. Only factual values are included (numbers, fitted constants, digitised curves), each with its
source; the source documents (papers, data sheets, theses) are not distributed (`assets/docs/` is
not in the repository). New data are added under the same rule: source and terms stated first. Manufacturer-derived
parameter sets are moving out of the repository into private data (below); the package ships
generic models that need no manufacturer data.

| Data | Used in | Source | Terms |
|---|---|---|---|
| Refrigerant, brine and water properties | everywhere | [CoolProp](http://www.coolprop.org) and [Clapeyron.jl](https://github.com/ClapeyronThermo/Clapeyron.jl), with the equations of state and correlations they cite | open-source licences (MIT); dependencies, not redistributed here |
| Outdoor temperature bins, Stockholm | `examples/data/stockholm_bins.csv` | SMHI open data, station Stockholm-Observatoriekullen A (98230), hourly air temperature 2006–2025 | CC BY 4.0 (attribution in the file header) |
| Generic circulator (`GenericCirculator`) | `src/pump.jl`, examples | EU Ecodesign regulation for circulators, (EC) 641/2009 as amended by (EU) 622/2012 (EEI procedure, benchmark 0.23); speed range and electronics floor assumed | EU legislation (reuse permitted, Commission Decision 2011/833/EU); assumptions stated |
| Brine circulator curves, Grundfos UPM GEO 25-85 | private data only (`circulators/upm_geo_25_85.csv`) | Grundfos, data booklet *UPM2, UPM GEO, UPM2K* (2013), p. 39, digitised from the vector graphics | © Grundfos: kept out of the repository (see Private data) |
| Expansion valves: flow coefficient, bulb fit, controller settings | `src/components/valve.jl` (defaults), `test/valve.jl` (8 capacity points) | Danfoss data sheets ETS 6 (AI227986437323en), TD 1 (AI218286432213en-000601), EKD 316 manual (AI215386429656en) | © Danfoss (the website terms reserve the documents and their databases); a few cited values and constants fitted to them |
| Scroll compressor fit (Copeland ZB12KCU-TFMN, R290) | `ScrollCompressor` defaults, `test/cycle.jl` (3 points) | E. Byström, *Kartläggning av kylkompressorer*, bachelor thesis AL125X, KTH (2018; supervisor J. Claesson), tabulating Emerson's selection software (Select 8) | manufacturer software output through a thesis; fitted constants and 3 cited points |
| Heating curve | `examples/effects.jl` | Modelica Buildings Library, `Buildings.Controls.SetPoints.SupplyReturnTemperatureReset` | BSD 3-Clause; the relation reimplemented, cited |
| Correlations (heat transfer, pressure drop, void fraction, compressor, borehole, ε-NTU) and their coefficients | `src/` | published papers and handbooks, cited in the docstrings (list below) | equations and coefficients from the literature, cited; papers not distributed |
| Charge model: R290 in POE oil (≈ 10 wt %), IEC 60335-2-40 thresholds | `src/charge.jl` | literature values (see the docstrings); the thresholds from their definitions (m1 = 4 m³ × LFL, m2 = 26 m³ × LFL), the standard's text not consulted | cited values |

Literature cited in the code: Akers et al. (1959); Amalfi, Vakili-Farahani & Thome (2016), parts 1
and 2; Bell et al. (2015); Claesson & Hellström (multipole method); Cooper (pool boiling);
Dardenne et al. (2015); Gnielinski (VDI Heat Atlas, 2010/2013); Hellström (1991); Khordad (2018);
Longo & Gasparella (2007); Longo (2010, 2012); Longo et al. (2023); Martin (1996; VDI Heat Atlas);
Nusselt (1916); Qiao (2025); Rouhani & Axelsson (1970); Shah & Focke (1988); Thome & Shakir (1987);
Wanniarachchi et al. (1995); Zivi (1964). Full references in the docstrings.

## Private data

Manufacturer-derived data (catalog curves, fits to data sheets) are kept out of the repository, in
a directory of your own: `ENV["OPTIMALGSHPFLOW_DATA"]`, by default `~/.optimalgshpflow/data`
(`data_dir()`). Layout:

```
circulators/<name>.csv    catalog curves of a circulator (columns pwm,curve,Q,H,P1; read_circulator)
valves.toml               [<name>] model = "ElectronicValve" | "ThermostaticValve", its parameters
compressors.toml          [<name>] model = "ScrollCompressor", its parameters
```

`has_data(kind, name)` and `load_data(kind, name)` (`kind` `:circulator`, `:valve`, `:compressor`)
read them; only the models listed above can be built from a file. Without the data the examples
use the generic models (e.g. `GenericCirculator()`), and the tests of private data are skipped. To
keep the directory in step between computers, make it a private git repository (or a synced
folder) and clone it to the default location.
