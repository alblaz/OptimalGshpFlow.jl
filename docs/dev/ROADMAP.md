# Development roadmap and status

Last updated: 2026-12-22 (feature/season-charge).

## Goal
Upgrade the steady-state heat-pump model, one feature at a time:
- accurate refrigerant properties without spline mesh errors;
- modular, composable components;
- refrigerant glide (zeotropic mixtures, ε-NTU with glide);
- a robust moving-boundary solution.

Keep what works well: mapping bounded unknowns to ℝ (sigmoid, including pressure) so that
unconstrained solvers can be used.

## Roadmap
| # | Branch | Content | Status |
|---|--------|---------|--------|
| B1 | `fix/sigmoid-inverse` | `sigmoid_01_to_R` was not the inverse of the sigmoid | merged (#18) |
| B3 | `fix/refrigerant-pcrit-sampling` | spline sampling up to `pcrit` (CoolProp error, cp ringing), below triple point; kwargs ignored | merged (#19) |
| B5 | `fix/borehole-exp-cache` | `SingleUPipeBorehole` not constructible with ExponentialUtilities 1.37 | merged (#20) |
| B2 | `fix/borehole-mean-temperature` | borehole coefficient at `(u7 + u9/2)` instead of the mean | merged (#21) |
| B6 | `fix/nusselt-continuity` | `SmoothTransition()` (default, VDI blend) / `SharpTransition()` (original) | merged (#22) |
| 1 | `feature/clapeyron-properties` | `ClapeyronRefrigerant` | merged (#23) |
| 2 | `feature/property-interface` | refrigerant interface + (T, v) state formulation, see below | merged (#27) |
| 3 | `feature/bounded-variables` | transforms as types (`LogBox` for pressure, `Box`, `Unit`); fix the absolute `pr_min` bound (B4) | merged (#28) |
| 4 | `feature/component-core` | lightweight components (bounded unknowns + scaled residuals + ports), ComponentArrays + NonlinearSolve (ComponentArrays dropped in B8) | merged (#30) |
| 5 | `feature/glide-epsntu` | Qiao 2025 counter-flow ε-NTU with glide (eq. 56); pure fluid as the φ → 0 limit; Te := dew temperature | **raised priority** (2026-11-18): the refrigerant pressure drop gives a glide even for pure fluids, see below; R125 blocks only the zeotropic examples |
| 6 | `feature/evaporator-operating-envelope` (was `robust-moving-boundary`) | Te lower bound (spurious zero-flow root), validity reports (brine freezing, issue #14), continuation helper; PTC evaluated | merged (#31) |
| 6c | `feature/optimal-flow-components` | port of the optimal-flow study to the component API; compressor/condenser on the property interface; validated against the original (needs PR #32) | merged (#34) |
| B7 | `fix/pressure-drop-transition` | pipe friction factor jumped ×1.65 at Re = 2300 (pump power 344 → 216 W in the study); smooth blend 2300–4000, `SharpTransition()` keeps the original | merged (#36) |
| B8 | `fix/inferable-component-system` | `ComponentSystem` type not inferred → callers inferred NonlinearSolve/Clapeyron on abstract types; unknowns now a plain `Vector{Float64}` (no ComponentArrays); first call of the Clapeyron study 366 → 52 s | merged (#40) |
| T1 | `test/efficiency` | test suite 386 → 200 s (fresh session): shared ForwardDiff tag and Newton helper in `test/helpers.jl`, one spline `Refrigerant("R290")`, boxed test variables | merged (#41) |
| T2 | `test/condenser-newton` | CI runtest +60 s on Julia min after 9b/9c (331 → 390 s): condensation testset ≈ 55 s (first compile of the R454C mixture transport, partly moved from later testsets; the fix is `perf/entropyscaling-barrier`), condenser ≈ 13 s (NonlinearSolve compiled again for the condenser system): condenser test on `newton_solve` (`chunk` keyword), −3.7 s locally | merged (#67) |
| P1 | `perf/precompile-workload` | PrecompileTools workload: first call of the study 52.5 → 1.0 s, but breaks mixtures (ForwardDiff tag-count collision), see open item 1 | dropped |
| P2 | `perf/t-ps-newton` | `T_ps(…; phase = :vapor)`: Newton in T at constant p; Clapeyron's p-s flash behind an inference barrier; first `compressor_power` 17.9 → 0.2 s | merged (#43) |
| 6d | `feature/optimal-flow-vs-tb` | the optimal-flow study as a sweep over the ground temperature (`study_tb`, 9 → −5 °C) | merged (#45) |
| B9 | `fix/spline-study-compile` | spline `Refrigerant` had untyped fields (all property calls `Any`): first call of the spline study ≈ 450 → 4.9 s | merged (#46) |
| 8a | `feature/tb-port` | ground temperature `Tb` as a port of `BoreholeHX` (fixed node), `set_fixed` for new fixed values without rebuilding (step 8 groundwork) | merged (#44) |
| 6e | `feature/nusselt-gnielinski` | `GnielinskiTransition()`: Gnielinski (VDI 2013) turbulent, C¹ Hermite blend from laminar; sensitivity of the optimal flow to the transition model | merged (#48) |
| B10 | `fix/dittus-boelter-exponent` | Dittus-Boelter `mode = "heating"` used `Pr^0.3` (cooling exponent); now 0.4 | merged (#49) |
| B11 | `fix/suction-mass-balance` | with `Δp_suction ≠ 0` the compressor took ṁ = ρ(pe − Δp) Vref ≠ the evaporator's ρ(pe) Vref and h_in at (pe − Δp, T_suc): now the evaporator's ṁ and outlet enthalpy, isenthalpic suction (20 kPa: W −0.4 % → +4.7 %) | merged (#59) |
| B12 | `fix/initial-guess-inference` | `initial_guess` looped over the blocks: with four component types (closed cycle, 9d) the block widened to an abstract type and `guess` was inferred on `Any` (Clapeyron): 564 s first call; now recursion over the tuples, 0.3 s | merged (#68) |
| B14 | `fix/component-loops-inference` | same widening as B12 in `validity_issues` (loop over the blocks), `port_values` (runtime position in the block tuple) and `physical` (`_drop_empty` recursion: inference gives up from three entries): with four components (closed cycle) the post-processing of a blend was inferred on `Any` and never finished; recursion, name in the type (`Val`), generated `_drop_empty` | merged (#70) |
| B15 | `perf/entropyscaling-barrier` | EntropyScaling transport of blends inferred `Any`: through the superheat Δp (`Δp_suction`) it reached the compression, and `evaluate` of the open study (R454C) was inferred on `Any` with Clapeyron (no result in 30 min; 0.7 s with the barrier). Type assertion as `T_ph`. First blend solve unchanged (58.5 vs 59.5 s): the 70–85 s first call is not this | merged (#71) |
| B16 | `fix/node-transforms-inference` | `ComponentSystem` collected the node transforms in a `Vector` by port name: with transforms of different types (closed cycle: `LogBox`, `Linear`, `Above`, `Free`) the system built inside a function had an abstract type (`NTuple{11, Any}`), and everything called with it (`set_fixed`, Newton, post-processing) was inferred on it, Clapeyron included: `compare_cycle(r454c)` never started (9d handoff). Now a small lookup constant-propagated from the literal `nodes`, forced with `@constprop :aggressive` on the constructor (by default not propagated for the cycle) | merged (#72); not enough on Julia 1.10 (CI min): `heatpump_cycle` passes its node transforms by field access (`_with_nodetransforms`, merged in #73). To revisit when CI min > 1.10: remove `_with_nodetransforms` and the transform tuple of `heatpump_cycle` if `@inferred heatpump_cycle` (`test/cycle.jl`) passes on the new minimum without them; keep the test (constant-propagation heuristics change between versions) |
| 6f | `feature/gnielinski-default` | `GnielinskiTransition()` as the default transition model (heat transfer; friction unchanged) | merged (#50) |
| 4b | `feature/pump-power` | pump-power helper in the library: `pressure_drop`/`pumping_power` of an `EvaporatorSolution` or `BoreholeSolution` (open item 4) | merged (#51) |
| 5a | `feature/refrigerant-pressure-drop` | refrigerant-side Δp in the BPHE: Amalfi 2016 and Longo-type fits (friction), acceleration, gravity, ports, vapour zone; `surface_tension`, spline `ρ_bubble`. No model change (design: `docs/dev/glide.md`) | merged (#55) |
| 5b | `feature/epsntu-pressure-drop` | component `Evaporator`: `ϵe` eliminated (same unknowns with/without Δp), Qiao ε with the refrigerant pressure drop (default `Amalfi2016()`, `nothing` = original equations), `evaporator_pressure_drop`, compressor `Δp_suction`; `examples/evaporator_profiles.jl` (temperature profiles, compressor speed sweep) | merged (#56) |
| 5c | `feature/evaporator-zone-profiles` | `evaporator_zones` (U, capacities, NTU per zone); profiles of both zones from the model's NTUs (far ends reproduced to 1e-13 K) | merged (#57) |
| 5d | `feature/pressure-drop-studies` | effect of the refrigerant Δp on `study_tb` and `season` (COP1 −0.2 %, capacity −0.3 %, optimal flow unchanged; up to −0.5 % / −2.5 % capacity at 1.5× speed, Amalfi / Longo-type); `refrigerant_pressure_drop` kwarg and suction Δp in the examples | merged (#58) |
| 5e | `feature/blend-glide` | zeotropic glide in the two-phase zone (R454C): `T_r,in = T_ph(pe, hei)` (p-h flash), φ = C_s/C_r in Qiao's ε; `effectiveness_counterflow` finite at φ = 1; two-phase pinch against T_r,in | merged (#60) |
| 5f | `feature/blend-pressure-drop` | refrigerant Δp for blends (Amalfi default for all refrigerants): inlet at `T_ph(pe + Δp, hei)`, saturation shift in γ, glide in φ; blend surface tension (mole-fraction average) | merged (#61) |
| 5g | `feature/blend-boiling-htc` | nucleate boiling of blends: Thome & Shakir (1987) factor on Cooper (`mixture_boiling_factor`); R454C: h_ref −17…−23 %, capacity −0.6…−1.7 % | merged (#62) |
| 5h | `feature/blend-optimal-flow` | R454C in the optimal-flow study (same machine size as R290); condenser convention for blends (`:bubble`, `:midpoint` default, `:dew`) | merged (#63) |
| 9 | condenser and closed cycle | condenser on the water side (counter-flow, glide matching, as the evaporator): the fair blend comparison; plan and decisions below (9a–9d) | done |
| 9a | `feature/saturated-liquid-properties` | `cp_bubble`, `μ_bubble`, `λ_bubble` (Clapeyron pure/blend, spline via CoolProp) | merged (#64) |
| 9b | `feature/condensation-htc` | Longo 2010: Nusselt film (gravity) / Akers (forced convection), C¹ blend on Re_eq (Longo's criterion); Silver–Bell–Ghaly for blends | merged (#65) |
| 9c | `feature/condenser` | `Condenser` component: desuperheating + condensation, saturated liquid out; water side; `condenser_design`; `examples/condenser.jl` | merged (#66) |
| 9d | `feature/cycle` | closed cycle: condensing pressure an unknown, `hei` from the condenser, compressor and expansion valve as links (`heatpump_cycle`, `Compressor`); `examples/cycle.jl` | merged (#73; results below) |
| 9f | `feature/cycle-optimal-flow` | optimal brine flow with the closed cycle (`study_cycle_tb`, `compare_optimal_flow`; `examples/cycle_optimal_flow.jl`), R290 and R454C vs the open study | merged (#77) |
| 9e | `feature/longo-transition` | condensation: Longo's single J_H(Re_eq) curve (Fig. 6) as the `Condenser` default (`LongoJH`), instead of Nusselt/Akers joined over Re_eq 1500–1800 (`Longo2010`, kept): the closed cycle runs at Re_eq 1580–1840, where the jump made h fall 20 % for −4 % of mass flow | merged (#76) |
| 9g | `feature/zone-profiles` | `evaporator_profiles`, `condenser_profiles` in the library (closed form per zone, far ends reproduced to < 1e-8 K); evaporator two-phase profile with the glide linear in the heat (the 5c example had the refrigerant linear in the area: 0.10 K end error for R454C) | merged (#78) |
| 9h | `feature/cycle-figures` | overview figures of the closed cycle (CairoMakie, `examples/cycle_figures.jl`): p-h diagram, evaporator and condenser temperature profiles, energy (heat from the ground, electricity, heat to the water) per operating point; heat, power, COP and temperatures vs Tb; R290 vs R454C. Output in `examples/figures/cycle/` (gitignored): `<refrigerant>/Tb_±XXC/{ph,profiles,energy,overview}.png`, `<refrigerant>/vs_Tb.png`, `comparison/`; flow-direction arrows on the profiles (#80) | merged (#79, #80) |
| 9i | `feature/model-sizing` | model-based sizing of the evaporator and condenser by pinch (1.5 K / 2 K at the design point, integer plate counts, `examples/sizing.jl`): 21 and 26 plates instead of 14 and 8 from an assumed U; studies redone (results below) | merged (#81) |
| 10a | `feature/grouted-borehole` | study borehole grouted (λ 1.5, 2.0 sensitivity) instead of stagnant water (0.57, kept as an option); `borehole_resistance_matrix` checked against pygfunction (line source exact, multipole within 0.3 % for grout, 8 % for water); closed-cycle optimal flow redone (results below) | merged (#82) |
| 10b | `feature/r290-sizing` | R290 with components sized for the refrigerant (basis (b)) within compactness bounds (G ≥ 5 kg/(m² s) at the design point, L/W ≤ 4.5): plate count and length × superheat at the closed-cycle optimum (`examples/r290_sizing.jl`, now `refrigerant_sizing.jl`; results below) | merged (#83) |
| 10c | `feature/r454c-sizing` | R454C under basis (b), same bounds (its double mass flow allows 59 plates): equal area with R290's largest machine and up to its own bound (`examples/refrigerant_sizing.jl`; results below) | merged (#84) |
| 11a | `feature/scroll-compressor` | heat pump model, compressor: `ConstantEfficiency` (as before) and a semi-empirical `ScrollCompressor` (built-in volume ratio, losses, leakage) fitted to the R290 scroll ZB12KCU (Byström, KTH); a compressor with a displacement sets the mass flow (`PortMassFlow` evaporator) | merged (#85) |
| 11b | `feature/subcooling-heating-curve` | condenser subcooling zone (`ΔTsub`, input); heating curve (Modelica Buildings `SupplyReturnTemperatureReset`) through a season line Tb ↔ outdoor temperature; `examples/effects.jl`: each effect alone and together | merged (#86; subcooling results corrected in 11c) |
| 11c | `feature/part-load` | part load: scroll speed (Dardenne 2015: leakage and torque loss), drive efficiency; inverter vs on/off over a Stockholm season (SMHI bins), optimal brine flow per bin, SCOP; fixes B17 (CoolProp transport at the dew point) and the subcooling duty in the examples' Q1 | merged (#87) |
| 11d | `feature/water-pump` | condenser water pump in COP1: `pressure_drop(c::Condenser, p)`, `pumping_power(c::Condenser, p, η)` (water side only, constant efficiency); examples' `Ppump` = brine + water | merged (#88) |
| B18 | `fix/plate-friction-angle` | plate friction: `f_Martin` missing a square root (ξ₀² at φ = 0); one chevron-angle convention, `PlateHeatExchanger.β` from the flow direction (default 60, hard plate), Wanniarachchi takes `90 − β` (heat transfer unchanged); the pressure drops (Martin brine/water/vapour, Amalfi) had read the hard plate as a soft one: evaporator brine Δp 2.9 → 10.4 kPa at the design flow | merged (#89) |
| 12 | `feature/commercial-plate-sizing` | plate heat transfer: common interface `h_plate(model, V, phx, props)` (`Wanniarachchi` default, `MartinLeveque`, `PowerLawNusselt`/`LongoWater`), `secondary_htc` in `Evaporator`/`Condenser`; `longo_plate`; machines in the examples (`MACHINES`: study plate pinch-only, Longo plate pinch-only, Longo plate compact 3 K / 5 K = default); optimal flow redone | merged (#90) |
| 12b | `study/compact-machine` | effects (11b) and part load (11c) rerun with the compact machine (`longo_compact`, default since 12) | merged (#91) |
| 6b | `feature/expansion-valve` | expansion valves set the evaporator superheat (≥ 1 K, two zones): `ThermostaticValve` (Danfoss TD 1 R290 fit), `ElectronicValve` (ETS 6-18, EKD 316 load-defined reference, saturation); `heatpump_cycle(…; valve)`; `examples/valve.jl` | merged (#92) |
| 6c | `study/part-load-valves` | part load (11c) with the valves of 6b: `examples/part_load_valves.jl`; part-load options passed positionally (keyword splats of the valve closure hung inference) | merged (#93) |
| 7 | `feature/refrigerant-charge` | refrigerant charge as post-processing: `refrigerant_charge(S, u; void, ports, piping, compressor)` (void fractions `Homogeneous`, `Zivi`, `RouhaniAxelsson`; plate channels and ports, lines, shell gas, oil), `charge_limits`, `min_room_area` (IEC 60335-2-40); `examples/charge.jl` | merged (#94) |
| 7b | `feature/charge-input` | charge as an input: `heatpump_cycle(…; charge = ChargeBalance(refrigerant, M))`, condenser outlet state an unknown (subcooling or flash gas, smooth complementarity), evaporator and condenser report their mass (`ChargeModel`, nodes `M_e`, `M_c`); `examples/charge_input.jl` | merged (#95) |
| 7c | `perf/charge-reuse` | charge inventory without repeated property work (saturation once per pressure, condenser from its zones, lines and shell reported by the evaporator/condenser); examples' `cycle_solve`: Newton + backtracking (50) → TrustRegion | merged (#96) |
| 11e | `feature/circulator` | brine pump from catalog curves: `CatalogCirculator`, `circulator_power` (speed range: below the minimum-speed curve invalid), Grundfos UPM GEO 25-85 digitised (`examples/data/upm_geo_25_85.csv`); part-load flows down to 0.15; `examples/circulator.jl` | merged (#97) |
| D1 | `docs/data-sources` | data policy and the README's data-sources section | merged (#98) |
| D2 | `feature/private-data` | private data (`data_dir`, `data_names`, `has_data`, `load_data`), `GenericCirculator` (EU Ecodesign EEI), catalog curves out of the repository, `examples/Project.toml`; next: valves (D3), compressor (D4) | merged (#99) |
| D3 | `feature/generic-valves` | generic expansion valves sized for a duty (`ElectronicValve(r, Q, Te, Tc)`, `ThermostaticValve(r, Q, Te, Tc)`), no manufacturer defaults; product fits as private data | merged (#100) |
| D4 | `feature/generic-scroll` | generic scroll compressor (Cuevas et al. 2010 parameters), `with_displacement`; the manufacturer fit as private data; examples' `scroll_model(r; base)`, `part_load_season(…; scroll)` | merged (#101) |
| 7d | `feature/plate-void-fraction` | void fraction direction-aware: Bhagwat & Ghajar (2014) default, Rouhani–Axelsson with the drift sign of the flow, falling film as cross-checks; 7b's low-speed condenser hold-up was an artefact | merged (#102) |
| – | `docs/effect-ledger` | `docs/dev/effects.md`: every effect studied, its size, when it matters, the simplest adequate model; Next steps (2026-12-12) | merged (#103) |
| A | `perf/explicit-vapour-states` | fast Clapeyron path (explicit (T, v) vapour states, saturation once per pressure) instead of a simplified cycle: residual 143 → 46 µs, season 68 → 27 s, physics unchanged | merged (#104) |
| 10 | `feature/borehole-sizing` | borehole and collector sizing: hydraulic vs thermal optimum over borehole diameter, collector diameter/SDR and depth (larger holes and pipes for deep boreholes: lower linear losses, different Rb and flow regime), with the optimal flow; natural convection in groundwater-filled holes (Gustafsson & Westerlund; Spitler et al. 2016) | planned (user, 2026-11-20) |
| 6b | `feature/zone-switching` | zone appearance/collapse (Bell 2015 bounded-Q algorithm, Bonilla switching): needed for the condenser / R744 gas cooler or another expansion-valve control | deferred (cycle closure) |
| 7 | `spike/mtk` | how much ModelingToolkit integration is worthwhile: the simplified cycle in MTK (compile, run, robustness), most natural at the dynamic steps | low priority (user, 2026-12-12) |
| 8 | dynamic model | see Next steps (2026-12-12) and (2026-12-21): evaporator + valve (D1, 8a–8b; hunting study 8c–8m), closed cycle (D2a–D2c, on/off, Cd); dynamic rows below are labelled 8x and D2x (D1–D4 above are the data branches) | in progress |
| 8a | `feature/dynamic-evaporator` | dynamic step 1: moving-boundary evaporator (two zones, walls) with TXV bulb / PI electronic valve, `simulate` (OrdinaryDiffEqRosenbrock extension); no hunting in the linearised loops, floodback on large steps (zone switching next) | merged (#105) |
| 8b | `feature/zone-switching-dynamics` | flooded configuration (two-phase outlet, wet suction) and switching (`simulate` with callbacks, `SwitchedLoop`), `SensorDelay` (dead time as n lags): TXV hunting reproduced (oversized valve + dead time: limit cycle with floodback) | merged (#106) |
| 8c | `feature/superheat-cells` | `DynamicEvaporator(; cells = N)`: superheat zone in N moving cells; does not supply the lag behind hunting | merged (#107) |
| 8d | `feature/hunting-indicators` | `MSSLine`, `MistOutlet`, standard MSS map (`examples/hunting_map.jl`): predicted MSS rises at part load / low Te (loop gain) | merged (#108) |
| 8e | `feature/dryout-outlet` | quasi-steady dryout in the two-phase zone (`x_dryout`, Cooper): mean dryout stabilises | merged (#109) |
| 8f | `feature/distributed-outlet` | finite-volume study model of the outlet: the void model (two-phase liquid hold-up) decides the MSS; slip models agree | merged (#110) |
| 8g | `feature/local-twophase-htc` | local two-phase coefficient shape along the plate: no effect on the MSS | merged (#111) |
| 8h | `feature/fv-cell-centred` | cell-centred finite volumes: resolved dryout does not stabilise; quasi-steady `x_dryout` for capacity only | merged (#112) |
| 8i | `feature/txv-void-sensitivity` | void-model sensitivity with the thermostatic valve; mean void at the operating point's mass flux | merged (#113) |
| 8j | `feature/gain-schedule` | superheat PI gain scheduled with the mass flow (Kp ∝ ṁ) | merged (#114) |
| 8k | `feature/valve-limits` | PI rest condition = integrator rate; EEV MOP; TXV stroke / MOP options | merged (#115) |
| 8l | `feature/superheat-high-te` | superheat at high Te: EEV saturation vs MOP vs TXV droop (`examples/superheat_high_te.jl`) | merged (#116) |
| 8m | `feature/mean-void-mass-flux` | `void_flow_weight`: mean void following the flow, damps the oscillation (coupling strength uncertain); hunting study closed | merged (#117) |
| D2a | `feature/dynamic-condenser` | dynamic moving-boundary condenser | merged (#118) |
| D2b | `feature/closed-cycle-dynamics` | closed-cycle dynamics (compressor quasi-steady, charge conserved) | merged (#119) |
| D2b-2 | `feature/cycle-switching` | `CycleMode` (four configurations), wet suction, flash gas, switching in the cycle; PI pressure filter not a remedy | merged (#120) |
| D2c-1 | `feature/cycle-onoff` | start-up from rest: `rest_state`, side charges, discharge and liquid line states, PI valve hold; start-up loss 2–9 s | merged (#121) |
| D2c-2a | `feature/compressor-thermal` | `CompressorShell`: lumped shell, suction heating, loss to the enclosure air; cold start 66 s of capacity | merged (#122) |
| D2c-2b | `feature/onoff-cycles` | `simulate_onoff`, `PeriodicHold`, `degradation_coefficient`: model Cd 0.985–0.993 vs EN 14825's 0.9 | merged (#123) |
| D2c-3 | `feature/scop-cd`, `docs/season-hang-correction` | `season_scop(ops; Cd)`: on/off SCOP −21 % at Cd 0.9, −3/−4 % at the model's Cd | merged (#124, #125) |
| D2c-4 | `feature/cd-low-cr` | Cd at low run fractions with a minimum run time (`examples/cycling_cd.jl`, `CycleCd`): Cd → 1 at low CR; season on/off −1.6 % | merged (#126) |
| D2c-5 | `feature/stop-losses` | stop-period losses in the season (EN 14825's P_CK, P_SB): `StopLosses` (crankcase heater always on / thermostat on the shell's cooling, standby 8 W), `season_scop(ops; stops)`, `report_stop_losses` | merged (#128) |
| D2c-6 | `feature/cd-operating-points` | Cd(CR) at the season's cycling bins (on/off full speed at −6 / +3 / +12 °C, inverter minimum speed at +6 / +12 °C): `cycling_machine(; Tb, Tw_in, Vf, speed, Kp = :schedule)`, `CycleCdMap`, `CD_MODEL_POINTS`; shell restart at minimum speed for `StopLosses` | merged (#129) |
| D2c-7 | `feature/oil-solubility` | refrigerant dissolved in the oil at the suction state: `OilSolubility` (`ConstantSolubility` default, `FloryHuggins` (Tesser 1999), `NRTL`), `dissolved_fraction`, `Lubricant`, fitted R290 sets (POE ISO 22, mineral oils 3GS/4GS), generic `p_sat`; the oil term moves into the evaporator's inventory; `examples/oil_solubility.jl`, data in `examples/data/` | merged (#130) |
| D2c-8 | `feature/oil-outgassing` | the oil in the dynamic cycle: `OilSump` (oil thermal node between shell and suction gas, dissolved refrigerant state, desorption/absorption with running and quiescent conductances, heat of desorption), `oil_after_stop`, `oil_equilibrium`; `examples/oil_outgassing.jl` (cold start, Cd with the oil) | merged (#131) |
| D2c-9 | `docs/oil-sump-bracket`, `feature/oil-charge-margin` | the oil's running temperature bracketed (measured sumps); the oil's effect on Cd against the charge margin | merged (#132, #133) |
| D2c-10 | `feature/season-charge` | season with the charge for 5 K subcooling at B0/W35; Cd and oil at that charge; check of the COP against the ideal cycle and certified heat pumps (`examples/carnot_check.jl`) | merged (#134) |
| Doc1 | `docs/documenter-setup` | documentation site (Documenter.jl): `docs/make.jl`, home page with a runnable first heat pump, API reference from the docstrings, own workflow (`Documentation.yml`: site, `src/`, `ext/` changes only; deploys from `main`). Next: tutorial; heat pump pages; borehole and solving; dynamics and results (iterated page by page) | merged (#135), site live at https://alblaz.github.io/OptimalGshpFlow.jl/dev/ |
| U1 | `feature/keyword-design` | keyword forms of `EvaporatorDesign`, `PlateHeatExchanger` (positional forms kept); new type `CondenserDesign` (keywords, on `condenser_design`): same results, run time and allocations; home page uses them | merged (#137) |
| Doc2 | `docs/tutorial-optimal-flow` | tutorial `docs/src/tutorials/optimal_flow.md`: the brine flow with the best COP (home page machine, CairoMakie figures computed at each build). Optimum 1.05 / 0.70 / 0.65 × design flow at a borehole wall of 8 / 5 / 2 °C (coldest 1–2 °C: user, 2026-12-22), COP +0.2 / +0.7 / +1.2 % against the design flow: two peaks (turbulent best down to 6 °C, laminar from 5 °C), as 9f | merged (#138) |
| CI1 | `ci/pinned-dependencies` | CI and docs resolve with the package registry fixed at one commit (`.github/registry-commit`): new releases in the solver stack no longer recompile it in every PR (10–14 of the 22–28 min on 2026-12-22). Run with the newest registry twice a week, which proposes the new pin if the tests pass. Possible next: the dynamics tests (≈ 5 of 12 min) in a parallel job | merged (#139); with a full cache: Julia 1 14 min, 1.10 8 min, docs 2.6 min |
| Doc3 | `docs/heat-pump-pages` | section "The heat pump": method, cycle (p–h diagram), connecting components (evaporator + borehole as one system), evaporator (zones, balances, cost of superheat); all on the home page machine, solved at each build (`docs/homepage_system.jl`). | merged (#140) |
| Doc4 | `docs/compressor-condenser-valve` | pages compressor (which parts are published, which our own), condenser (zones, balances, subcooling), expansion valve and refrigerant charge. **Home page machine: condenser resized** (user, 2026-12-23): it was designed for condensing at 40 °C with U = 2000 W/(m² K) (0.53 m², solved: 42.9 °C, COP 4.25, 38 % of the ideal COP); now 37 °C, 2 K above the leaving water as in 9i, with U = 1100 (1.71 m², 23 plates, solved: 37.1 °C, U 1108, COP 4.93, 45 %; certified on/off median 51 %). Tutorial: optimum 1.08 / 0.70 / 0.65 × design flow at 8 / 5 / 2 °C, COP +0.3 / +0.8 / +1.3 % (was 1.05 / 0.70 / 0.65). Best subcooling 6 K, against 5–7 K of Corberán et al. (2011, 16 kW propane unit) and 6.1 K by their rule (condensing − water inlet at low subcooling − 1 K); 8 K with 0.3 × the area. Best charge ≈ 445 g (flat, 380–520 g within 1 %), 280–320 g measured on a 5 kW propane unit (Fernando 2007, KTH): evaporator alike (70–80 g), our condenser and compressor/oil hold more. Next: property backends | merged (#141) |
| U2 | `fix/condenser-design-u` | default `U` of `CondenserDesign` / `condenser_design` 2000 → 1100 W/(m² K): a condenser designed for 37 °C (2 K above the leaving water) condensed at 39.8 °C, now within 0.5 K. The tests that use the small condenser give `U = 2000` explicitly (results unchanged). `EvaporatorDesign` keeps 2000 (solved ≈ 1640 in the two-phase zone; evaporating within 1 K of the design, area second order there) | merged (#142) |
| Doc5 | `docs/fluid-properties` | page on the fluid properties: why Clapeyron.jl (derivatives, blends, no table), transport from CoolProp or EntropyScaling.jl, how the splines are set up and why in `log10 p`, limits, speed. Measured (2026-12-23, R290, home page machine): spline / Clapeyron 4.6 / 10.3 ms per solution, first solution in a new session 14 / 32 s, same COP to 1e-7; entropy scaling changes the COP by +0.2 %. **Found:** (a) spline refrigerant: hot gas more than 40 K above the dew point is extrapolated flat without a warning (`vapour_T_ph` for R717, 0/37 °C: 278 °C instead of 122 °C; fine with `superheating_range = 0:2.0:120.0`; propane stays inside); (b) EntropyScaling for R717 vapour: μ +21 %, λ +48 % (the docstring gives 14 and 17 %); (c) a pure fluid with `EntropyScalingTransport` has no surface tension, so the default evaporator pressure drop throws | merged (#143) |
| U3 | `fix/spline-superheat-range` | spline `Refrigerant`: gas hotter than the superheat table (40 K) was extrapolated flat without a warning (R717 hot gas 278 °C instead of 122 °C). Now CoolProp (cached state, ≈ 5 µs) beyond the table; the table is neither extended nor resampled, as the needed superheat is known only during the solution (user, 2026-12-23). Step at the end of the table ≈ 1e-10; values inside unchanged. | merged (#144) |
| U4 | `perf/spline-construction` | spline `Refrigerant` created with one CoolProp state per point for all the properties (was one `PropsSI` call per property): 3.3 → 0.034 s after compilation; first solution with splines in a new session 14 → 11 s; `test/fluidproperties.jl` 10 → 1.6 s. Spline coefficients identical (R290, R717, R134a, R1234yf, R744, R600a, R410A, R32) | merged (#145) |
| U5 | `fix/entropyscaling-pure` | EntropyScaling transport of pure fluids: `surface_tension` from CoolProp (threw, so the default evaporator did not run); R1270 could not be built (now the loaded equation of state is passed to `RefpropRES`); docstring with the measured deviations. **Ammonia vapour** (μ +21 %, λ +48 % against CoolProp): at zero density already, σ and ε/k are those of Fenghour 1995 / Monogenidou 2018, fitted with their own collision integral but used with the Lennard-Jones one (+18 %), and the internal-energy (Eucken-type) term is 21 % too high for a polar molecule. CoolProp within 0.3 % (μ) and 6 % (λ) of Monogenidou et al. 2018 at 300 K. Effect on the COP of the home page machine: R290 +0.2 %, R717 +0.3 %. Not reported upstream | PR |
| 8b | `feature/ils-ground` | first dynamic ground model: infinite line source with temporal superposition, explicit coupling over a heating season (`examples/season_ils.jl`) | merged (#52) |
| – | `docs/dev-notes`, `ci/julia-versions` | this file and CLAUDE.md; CI on Julia `1`, `lts`, `min`, `pre` | merged (#24, #25) |

B4 (fixed in step 3): the pressure was mapped onto `(pr_min, pcrit)`, i.e. the reduced pressure
`pr_min` read as Pa (1e-2 Pa) instead of a pressure.

## Next steps (2026-12-21)
Status: steady-state model complete for the study's scope; dynamic model through the closed cycle
with on/off cycling (D2c, #118–#126); hunting study closed (#107–#117: key uncertainty the
two-phase liquid hold-up). Candidates, to confirm with the user:
1. **Stop-period losses**: done (`feature/stop-losses`, results below): standby −1.0 / −1.6 %,
   heater 0 (thermostat, heated room) to −5.9 % (always on).
2. **Oil**: solubility (`feature/oil-solubility`) and outgassing in the dynamic cycle
   (`feature/oil-outgassing`) done, results below: the oil's temperature, through the charge it holds,
   matters more than the desorption rates; Cd at CR 0.2 0.995 → 0.975 on a critically charged circuit.
   The charge margin (#133) and the season's charge, 5 K subcooling at B0/W35 (`feature/season-charge`,
   results below), done. Open: the oil's temperature in a scroll, which decides whether the oil costs
   anything at low run fractions (inverter at minimum speed included).
3. **Cd at other points**: done (`feature/cd-operating-points`, results below): cycling loss
   −1.26 % on/off, −0.24 % inverter; the inverter's thermostat heater in a cold enclosure ×3.
4. Library candidates from the hunting study: mean void following the mass flux (time-varying),
   a dryout-front state.
In progress: the documentation site (Doc1 and following, item 4 of 2026-12-12).
Open from earlier plans: borehole sizing (step 10, with
natural convection in groundwater-filled holes), dynamic borehole (D4 of 2026-12-12: the ILS of 8b coupled to
the dynamic cycle), MTK spike (low priority). Housekeeping: three legacy example scripts use WGLMakie,
which is not in `examples/Project.toml` (switch them to CairoMakie or add it, later).

## Next steps (2026-12-12)
After 7d (#102). User directions (2026-12-12):
1. **Effect sizes** (`docs/effect-ledger`, this branch): `docs/dev/effects.md`, every effect studied,
   its size, when it matters and the simplest adequate model; keep it current with each branch
   (low-relevance effects too: they define what a simplified model may drop).
2. **Fast cycle** (step A, `perf/explicit-vapour-states`, done; replaces the simplified cycle, user
   2026-12-12: the measurements below showed the cost in the properties, not the structure; the
   reduced structure comes with D1). Was: **Simplified cycle** (`feature/simplified-cycle`): from the ledger, the leanest closed cycle that
   keeps the dominant effects (fixed subcooling, no refrigerant Δp, constant-efficiency pumps, no
   charge balance; scroll with speed, heating curve), checked against the full model on the
   optimal-flow study and the season (error, solve and compile time, convergence). The starting
   point of the dynamic model and of the MTK spike.
3. **Dynamic model, step by step** (user: real heat pumps show long transients; a dynamic model may
   be more robust, a smooth evolution from an initial state; start simple). The long transients
   come from the heat exchangers, where most of the mass is; the valve is the actuator; at low
   evaporating temperature units can hunt (oscillate around an operating point without settling).
   - D1 evaporator + valve: dynamic moving-boundary evaporator (refrigerant mass and energy per zone,
     wall and brine capacities; Jensen, Bonilla, Graber in `assets/docs/`) with an expansion valve:
     thermostatic (bulb lag) and electronic (PI superheat control, as controllers typically run;
     check what EKD-type controllers do); boundary conditions from the steady cycle (suction
     pressure from the compressor, condensing pressure fixed). Question: does it hunt at low
     evaporating temperature, and with which valve and settings? Check the steady limit against
     the current evaporator.
   - D2 closed cycle: condenser dynamics, compressor quasi-steady, charge redistribution (the charge
     inventory of 7/7b/7d), start-up and on/off cycling (cycling losses, not quantified yet).
   - D3 zone switching (Bonilla), D4 the dynamic borehole (ILS of 8b, already coupled explicitly).
   - Robustness has to be shown, not assumed: in step 6 `PseudoTransient` (artificial dynamics) did
     not help (0/60 with defaults); a physical model gives physical paths, to be measured against
     the steady solves.
   Tools: mass-matrix DAE (OrdinaryDiffEq, Rodas/FBDF), the residuals are already AD-generic.
4. **Documentation** (own track, one branch per part): Documenter.jl site (the package is public:
   deploy to GitHub Pages from CI), heavy on the heat pump, complete but simple (one short page per
   topic; equations, ranges and references; derivations only where no paper gives them): getting
   started (one tutorial); heat pump (components and the cycle, compressor, evaporator with moving
   boundary and ε-NTU with glide from mixtures and pressure drop, condenser, valves, heat transfer
   and pressure drop correlations, fluid properties: interface, CoolProp, Clapeyron; refrigerant
   charge); borehole and ground, heating curve; solving (bounded variables, continuation,
   validity); modelling choices (`effects.md`); API reference from the docstrings. The user's draft
   report (`assets/docs/Optimal_flow_model.pdf`) for inspiration only: check every equation
   against the code.
5. **MTK** (low priority): after the simplified cycle, starting from it.
   ModelingToolkit is symbolic, which has advantages and disadvantages (user, 2026-12-22). To test, against
   `ComponentSystem` on the same small case (evaporator + borehole, 8 equations, page "Connecting components"):
   - expected gains: `connect` instead of node lists, automatic elimination of unknowns, one model for steady
     state and dynamics, ready-made component libraries;
   - expected costs: property functions (Clapeyron, CoolProp) and iterative correlations have to be registered
     as opaque functions, so little is simplified inside them; compile time; zones that appear or disappear;
     errors that are harder to trace; a dependency that changes quickly;
   - measure: same solution, first-call and solve time, range of guesses that converge, lines of code.
Order (user, 2026-12-12): 1 → 2 → 3 (D1 first), documentation in parallel once 1 is merged; borehole
sizing (step 10) and further model refinements later.

## Next steps (2026-12-09)
Focus on the heat pump model (user, 2026-12-08; borehole sizing, step 10, postponed). Missing, in the
order agreed: (1) compressor model, done in 11a; (2) condenser subcooling and (3) the water side
(heating curve for the inlet temperature), done in 11b (water pump in COP1 still open); (4) internal heat exchanger
(suction gas / liquid line); (5) pressure drops outside the evaporator (condenser, suction and
discharge lines); (6) part load and control, done in 11c; (6b) expansion valve model with its limits
(electronic: minimum stable superheat; thermostatic: superheat rising with the load, capacity limit;
legacy systems), keeping the constant superheat as default (user, 2026-12-09); (7) refrigerant charge estimate (IEC 60335-2-40 limits for R290).
Longo 2012 (R290 vaporisation in a BPHE) is now in `assets/docs/`: candidate fit for `LONGO_FITS`.
Update (user, 2026-12-09): marginal effects are not modelled (estimate first). (5) suction line
dropped: in a packaged unit ≈ 1 K of saturation (R290 ≈ 12 kPa/K at 0 °C), 1–3 % of capacity and
COP; `Compressor(; Δp_suction)` remains for a sensitivity; the discharge line costs less
(≈ 40 kPa/K at 40 °C). (4) internal heat exchanger deferred: with the superheat fixed at the
evaporator outlet, ≈ 1–4 % COP for R290 less its vapour-side Δp; its real benefit (superheat
controlled after it, evaporator outlet near saturation) belongs with the expansion valve (6b) and
zone switching. Water pump in COP1 done (11d, constant efficiency; pump and efficiency curves
later, user). Next: (6b) expansion valve, done (6b, 6c), then (7) charge, done (7: post-processing; 7b: charge as an input). To estimate first: the optimal brine
flow with a pump efficiency falling at low hydraulic power (small circulators ≈ 10–25 %
wire-to-water at a few W; at the inverter's 0.4 × design flow η = 0.3 is optimistic).

## Next steps (2026-12-03)
After 9i (user, 2026-12-03), for future work:
- Borehole filling: the stagnant-water filling (λ 0.57, conduction only) gives Rb* 0.18–0.24 m K/W
  at the design flow, about twice typical measured values, and can mislead the optimal flow.
  (B) done in 10a: grouted borehole as the study default. (A) to do: natural convection in
  groundwater-filled holes, Spitler, Javed & Ramstad 2016 (`assets/docs/`; notes in the 10a section).
- Two comparison bases for refrigerants: (a) equal areas (a different refrigerant in the same
  machine, the current one); (b) components sized optimally for each refrigerant, with the freedom
  to enlarge the areas within reason. R454C performing worse is no reason not to improve R290.
  R290 under (b) done in 10b, R454C in 10c.

## Next steps (2026-11-21)
Step 9 (condenser, closed cycle) done. In order (user, 2026-11-21):
1. Done: NonlinearSolve on the closed cycle (`feature/cycle-nonlinearsolve`); cost of the three
   systems measured (`examples/system_timing.jl`).
2. Done: optimal brine flow with the closed cycle (`feature/cycle-optimal-flow`); it exposed the
   Longo 2010 transition jump, fixed in 9e (`LongoJH`).
3. Step 10 (borehole sizing), from the closed-cycle optimum.
Smaller: runtime dispatch in `uniform_Tb_coeffs` (keyword call of
`h_circularpipe` with an abstract `transition`); remove `_with_nodetransforms` when CI min > 1.10
(B16). Still open from the list below: Longo 2012, blend first-call compile, compressor model
(volumetric/inverter efficiency), suction line, 6b/7/8.

## Next steps (handoff 2026-11-19)
Done in the last sessions: Tb sweep and season (ILS ground, `UniformLoadHistory`), Gnielinski C¹
default, plate Δp fix, post-processing speed, refrigerant pressure drop (Amalfi default, Longo-type
fits) in the evaporator with Qiao's ε, profiles and speed sweep (`examples/evaporator_profiles.jl`;
design and results in `docs/dev/glide.md`).
Done (5d): the refrigerant pressure drop changes COP1 by only −0.2 % and capacity by −0.3 % at
design speed and leaves the optimal flow unchanged; at high compressor speed capacity drops up to
0.5 % (Amalfi) or 2.5 % (Longo-type) (`feature/pressure-drop-studies` below).
Candidates, roughly in order:
1. (was 2) Longo 2012 (R290 vaporisation, ASME J. Heat Transfer 134, 101801): the user will look for it;
   add its fit to `LONGO_FITS` and redo the Amalfi comparison (our G is only 3–13 kg/(m² s), at the
   low end of Amalfi's database).
2. Blends, next steps (5e–5h done): condenser on the water side (step 9: the COP comparison of a
   blend depends on it, see 5h); first-call compile of a blend solve (≈ 70–85 s: Clapeyron mixture
   code with Duals, EntropyScaling transport not inferable).
3. Validity: the two-phase pinch now compares the brine outlet with T_r,in (5e); a pinch inside a
   zone cannot occur (D monotonic along each zone), so this item is done.
4. Suction line (lumped Δp, L ≈ 0.3–0.5 m for packaged units), low priority, after B11.
5. The `rb` radius/diameter question of the ILS example (8b caveats); post-processing cost already
   fixed in #53 (2.2 ms → 30 µs per point).
6. Step 8 (dynamic vs steady), step 7 (MTK), 6b (zone switching), g-function ground model with
   load aggregation (Claesson & Javed) for multi-year runs.
Test pitfall to remember: in a `@testset`, a closure calling a local keyword function of the
testset (e.g. `map(...) do e; coupled(e); end`) boxes it and makes NonlinearSolve/Clapeyron infer
on abstract types (25 min); write straight-line code.
Example pitfall (5e): rows collected with `push!` into `[]` (a `Vector{Any}`) and a report function
calling model functions on their fields (`reference_error(x.S, x.u)`) infers the model, Clapeyron
included, on `Any`: 320 s of compilation, 32 GB. Build rows with a comprehension (concrete eltype).
Also put an inference barrier (type assertion) on non-inferable Clapeyron calls (`T_ph`: the p-h
flash returns `Any`).

## Refrigerants of interest
- **Priority: natural, low-GWP pure fluids** (European move away from HFCs): R290 (main case),
  R744, R717, R600a, R1270. All have superancillaries (explicit saturation, sub-step 3).
- **Reference:** R134a.
- **Glide examples (step 5):** R407C (R32/R125/R134a, glide ≈ 6.4 K at 4 bar in CoolProp) and
  R410A (R32/R125, near-azeotropic); R454C as an extra low-GWP blend.
- Blocker for step 5: Clapeyron 0.6.30 (latest in the local registry) cannot load **R125**
  ("ResidualHelmholtzLemmon2005 not supported"), so neither R407C nor R410A can be built. Options:
  implement the Lemmon–Jacobsen 2005 term type in Clapeyron (upstream PR); CoolProp HEOS mixture
  through `AbstractState` as reference (no AD); `EmpiricPseudoPure("R410A")` has no glide.
- R744: evaporator subcritical (≈ 30 bar at −5 °C, pr ≈ 0.4), but the high side is usually
  transcritical: `compressor_power`/`condenser_power` assume condensation, a gas cooler needs its
  own branch. Check the Cooper correlation in `href_e` at R744's higher reduced pressure.

## Decisions
- Glide (step 5) is not only for zeotropic blends (user, 2026-11-18): with the refrigerant-side
  pressure drop in the evaporator, the saturation temperature of a pure fluid falls along the
  two-phase zone, i.e. a glide of the opposite sign to a zeotropic one (temperature decreasing
  along the flow). The ε-NTU with glide must allow that sign; it needs a refrigerant pressure-drop
  model in the evaporator (see the old PR #12 "Pressure drop evap").
- First dynamic ground model (step 8, user, 2026-11-18): infinite line source,
  `ILS(Fo) = ½ E₁(1/(4Fo))`, `Fo = α t / r²`. Not good for multi-year dynamics, which are not the
  focus now.
- Composition framework: lightweight custom layer, not ModelingToolkit (MTK is evaluated in step 7).
- Laminar-turbulent transition: keep all models; `GnielinskiTransition()` (C¹) is the default since
  2026-11-18 (before: `SmoothTransition()`, B6). Results recorded before that date use the old default.
- Transport properties: CoolProp for pure fluids (reference values), EntropyScaling for mixtures.
- Keep the legacy code on the `legacy` branch.

## Key findings (with numbers)
- **Initial guess vs continuation** (R290 evaporator, 42 cases from 0.2 to 1.5 × design flow,
  0/5/10 °C source):
  - A fixed initial guess converges in only 24–30 of the 42 cases.
  - Continuation from the previous solution converges in all 42, in 3–5 iterations.
  - The corrected sigmoid guess speeds up only cases near the design point (5 instead of 162
    iterations).
- **Solver choice:** `TrustRegion`/`LevenbergMarquardt` stall on the coupled system because the
  residuals have very different scales (W ~ 1e3, dimensionless ε, K). `NewtonRaphson` from a
  nearby point converges in 3–5 iterations, down to −5 °C ground. Residual scaling belongs in
  step 4.
- **Laminar-turbulent transition:** the original sharp model makes the solution jump when the
  borehole Re crosses 2300. At Tb = 5 °C, going from 0.90 to 0.85 × design flow, Te drops by
  2 K and Q2 by 7%. The borehole runs at Re ≈ 2500–3200 at design flow.
- **Properties (Clapeyron, MultiFluid with CoolProp fluid files):**
  - Thermodynamics match CoolProp to ≤ 2e-9; AD works through saturation, dew/bubble and the
    p–s flash.
  - EntropyScaling vapour transport vs CoolProp: λ up to +17% (R290), μ up to 14%.
  - CoolProp cannot compute R32 saturated-vapour λ below ≈ −30 °C.
  - R454C (21.5/78.5 wt%): glide 7.9 K at 4.7 bar; agrees with CoolProp's HEOS mixture
    within 0.3 K.
- **Property speed (µs per call):**

  | Call | Time |
  |---|---|
  | `T_dew`, `h_dew` | 3.5 |
  | `h_pT`, `phase = :unknown` | 50 |
  | `h_pT`, `phase = :vapor` | 2.7 |
  | explicit `VT_enthalpy(v, T)` | 0.5 |
  | p–s flash (cold / with `T0`) | 37 / 18 |
  | R454C dew point (cold / warm `ChemPotDewTemperature`) | 118 / 72 |
  | `vol0` warm start for the volume solve | no gain |

## `feature/property-interface` (done; plan and results)
Idea: carry the thermodynamic state as **(T, v)** inside the model's nonlinear system. Each
property is then an explicit Helmholtz evaluation (`VT_*`, ≈ 0.5 µs, exact AD) with no inner
iterations. The outer Newton iteration acts as the warm start, and nothing is interpolated, so
there is no spline mesh error.

Base the branch on up-to-date `main` (all prerequisite fixes are merged).

1. **Interface (`AbstractRefrigerant`).** One set of functions used by the models:
   - saturation at p: `T_dew`, `T_bubble`, `h_dew`, `ρ_dew`, ...;
   - single phase at (p, T) with a phase hint;
   - transport.

   Implemented by the spline `Refrigerant` (wrapper around the existing interpolants) and by
   `ClapeyronRefrigerant`. Port `evaporator_model!`/`evaporatorborehole_model!` to the
   interface without changing equations or unknowns.

   Check: with the spline backend the residuals are bit-identical to `main`; with Clapeyron
   the solutions differ from the splines only by the spline error.

   **Done** (`src/properties/interface.jl`, `test/property_interface.jl`):
   - `AbstractRefrigerant` with `critical_pressure`, `molar_mass`, `pressure_bounds`, dew-point
     functions, `(p, T)` functions and `*_superheated(r, p, ΔT)` (vapour `ΔT` above the dew
     point; the spline backend interpolates in `(log10 p, ΔT)` directly, so it stays bit-exact).
   - `evaporator_model!`/`evaporatorborehole_model!` share `evaporator_residuals!`; the
     parameter structs are parametric in the refrigerant type (so `EvaporatorParameters(p;
     refrigerant = other)` cannot switch backend: build a new struct).
   - `pressure_bounds(::Refrigerant) = (pr_min, pcrit)` keeps B4 for bit-identity;
     `ClapeyronRefrigerant` uses `(0, pcrit)`.
   - Results (R290, 6 kW design, Ts_h = 278 K): spline residuals `==` the copy of main's; the
     Clapeyron solution matches the spline one to 1.6e-9 in pe, ≤ 1e-8 in the heat flows and ≤ 1e-7 K
     (also coupled to the borehole). Newton (ForwardDiff Jacobian) from the fixed design guess:
     6 iterations with either backend.
   - Cost per call: residual 8 µs (spline) vs 280 µs (Clapeyron + CoolProp transport); Jacobian
     9 µs vs 1.1 ms. Each Clapeyron residual repeats the dew-point solve 8 times and calls
     CoolProp for μ, λ with finite-difference derivatives: this is what sub-steps 2–3 target.
   - Not ported: `compressor_power`/`condenser_power` (still CoolProp by name, `::Refrigerant`).
2. **(T, v) state layer** for `ClapeyronRefrigerant`:
   - `state = (T, v)` with `p_Tv`, `h_Tv`, `s_Tv`, `cp_Tv`, `ρ_Tv`;
   - transport from (ρ, T). To verify: EntropyScaling density-based methods without Unitful;
     CoolProp via `PropsSI(..., "D", ρ, "T", T, ...)`;
   - the residual `p_Tv(T, v)/p - 1`, scaled from the start;
   - the molar volume as a bounded unknown on a log scale (from the co-volume to ∞), in line
     with the pressure mapping.
   **Done** (`src/properties/tv_state.jl`, `test/tv_state.jl`):
   - `p_Tv`, `h_Tv`, `s_Tv`, `cp_Tv`, `ρ_Tv`, `μ_Tv`, `λ_Tv` (v molar [m³/mol], outputs per kg),
     `pressure_residual`, `volume_pT` (for initial guesses), `volume_to_R`/`volume_from_R`
     (`v = vmin (1 + eᵘ)`, `vmin` = co-volume, a new field, independent of T for MultiFluid).
   - They reproduce the (p, T) functions to ≤ 1e-12 (vapour and liquid, R290 and R454C) and AD
     matches central differences.
   - Transport from (ρ, T): EntropyScaling has an unexported, unitless
     `VT_viscosity(model, V, T, z)` / `VT_thermal_conductivity` (the density method is
     Unitful-only). CoolProp: `PropsSI` costs ≈ 100 µs per call for any input pair, so
     `CoolPropTransport` now uses a cached low-level `AbstractState` (`CoolPropState`, with a
     lock), ≈ 2–3 µs, values `==` PropsSI. CoolProp has no analytic transport derivatives
     (`get_dT_drho[viscosity] is invalid`), so Duals still use central differences.
   - Cost per call: `p_Tv` 0.3 µs, `h_Tv` 0.45, `cp_Tv` 0.57, `μ_Tv` 0.6 (EntropyScaling) /
     1.8 (CoolProp); with Duals in (T, v): 0.5, 0.8, –, 1.0 / 11 µs. Compare `h_pT(:vapor)` 2.3,
     `T_dew` 2.7, `h_superheated` 6.4 µs.
   - Side effect on the existing models (CoolProp transport): evaporator residual 280 → 41 µs,
     Jacobian 1.1 ms → 115 µs (EntropyScaling transport: 69 / 163 µs).
   - Benchmark note: hand-made Dual tags (`Dual{Nothing}`) break Clapeyron's nested AD
     ("Cannot determine ordering of Dual tags"); use `ForwardDiff.Tag(f, Float64)`.

3. **Saturation without inner iterations** (pure fluids). Options:
   - Clapeyron superancillaries, if available for `MultiFluid`. To verify: `SuperAncSaturation`
     may only cover cubic/SAFT models;
   - otherwise (T, v_l, v_v) as extra unknowns with equal pressure and Gibbs energy, 2–3
     equations per saturation state.

   Mixture dew/bubble points (n + 2 unknowns each) go to the glide branch (step 5).
   **Done** (`saturation_T`, `p_sat` in `src/properties/tv_state.jl`; tests in `test/tv_state.jl`):
   - `SuperAncSaturation` covers only cubics (and PC-SAFT via EoSSuperancillaries), **but** when a
     CoolProp fluid file has a `SUPERANCILLARY` block Clapeyron loads it as the fluid's ancillary
     equations (`x0_psat`, `x0_sat_pure`). These are Bell's Chebyshev superancillaries: p, v_l,
     v_v explicit in T, phase equilibrium satisfied to ≤ 2e-11 (0.6–0.98 Tc), p within 1e-11 of
     CoolProp, exact AD (Clausius–Clapeyron to 7e-14). `NaN` outside (Ttriple, Tc).
   - Every CoolProp refrigerant tried has them (R290, R32, R1234yf, R134a, R600a, R1270, R744,
     R717, R1234ze(E)/(Z), R1233zd(E), R245fa, R152a, R143a, ...; R125 does not load in
     Clapeyron at all). `ClapeyronRefrigerant` checks them at construction (`superancillary`
     field); without them `saturation_T` falls back to `Clapeyron.saturation_pressure`.
   - Cost: `saturation_T` 0.2 µs (Dual 1.4 µs) vs 3.5 µs for the solver and 4 µs for `T_dew(p)`;
     dew-point state from T (`saturation_T` + `h_Tv`) 0.6 µs vs `h_dew(p)` 2.9 µs.
   - Consequence: for pure fluids the extra unknowns (T, v_l, v_v) with equal-p/equal-g residuals
     are not needed. Use the **saturation temperature** as the unknown instead of the pressure:
     p, v_l, v_v follow explicitly. The superancillaries are in T only, so keeping p as the unknown
     would still need an inner iteration (or a residual `p_sat(T)/p − 1`).

4. **Augmented evaporator**, behind an option. Add the superheat-outlet state (and optionally
   the saturation state) as unknowns with the residuals above. Compare with the nested
   formulation (properties solved inside the residual) on:
   - the 42-case sweep: success rate and iterations, from a fixed guess and with continuation;
   - cost per residual evaluation and per solve;
   - Jacobian conditioning.

   Report the results. Adopt the formulation in `component-core` only if it pays off.

   Benchmark fluids: R290, R744, R717 (and R134a as reference).
   Plan after sub-step 3: unknowns `Te` (sigmoid on (Ttriple, Tcrit), replacing `pme`) and the
   superheat-outlet volume `u_v = volume_to_R(v_sup)` with residual
   `pressure_residual(r, Te + ΔTsup, v_sup, p_sat(Te))`; transport at the mean superheat state from
   (T, v) as well (one more volume unknown at `Te + ΔTsup/2`, or interpolate the volume). Compare
   with the nested formulation (sub-step 1 port on `ClapeyronRefrigerant`).

   **Done** (`src/evaporator_formulations.jl`; tests in `test/property_interface.jl`; benchmark
   `examples/formulations_benchmark.jl`). `evaporator_model!(du, u, p, F)` / `evaporatorborehole_model!`
   take a `PropertyFormulation`: `NestedPressure()` (default, unknown pe, all backends),
   `SaturationTemperature()` (unknown Te, explicit saturation, 2 inner volume solves) and
   `ExplicitTv()` (Te + 2 volume unknowns, no inner iteration). Helpers: `evaporator_unknowns`
   (guess from physical values), `nested_unknowns` (for post-processing). The heat balances are
   shared, so all three give the same root (Te within 5e-11 K, Q within 1.4e-12).

   Sweep (6 kW design, 14 flows 0.2–1.5 × Vs, sources 0/5/10 °C; evaporator and evaporator +
   borehole; NonlinearSolve `NewtonRaphson`/`TrustRegion`, AutoForwardDiff; CoolProp transport):

   | | R290 | R744 | R717 | R134a |
   |---|---|---|---|---|
   | design guess, unshifted (R290 only) | 17/42 | | | |
   | guess = design state shifted to the source T, Newton | 32/42 | 34/42 | 30/42 | 30/42 |
   | continuation from it (up and down from the design flow) | 42/42 | 42/42 | 42/42 | 42/42 |
   | median Newton iterations (continuation) | 4 | 4 | 4 | 4 |
   | median time per solve, Nested / SatT / ExplicitTv [ms] | 3.5 / 1.3 / 1.3 | 7.1 / 2.9 / 3.4 | 4.2 / 1.2 / 1.2 | 3.6 / 1.3 / 1.3 |
   | residual [µs], Nested / SatT / ExplicitTv | 36 / 18 / 11 | 61 / 27 / 19 | 42 / 11 / 9 | 37 / 12 / 9 |
   | Jacobian [µs], Nested / SatT / ExplicitTv | 112 / 119 / 63 | 203 / 100 / 69 | 108 / 35 / 36 | 106 / 43 / 34 |
   | cond(row-scaled J), Nested / SatT / ExplicitTv | 1.3e4 / 3.2e4 / 3.5e4 | 7.3e3 / 7.3e3 / 2.1e4 | 1.3e4 / 2.6e4 / 3.0e4 | 1.2e4 / 2.8e4 / 3.1e4 |

   - **Convergence is the same for all three formulations, case by case** (also with the spline
     backend): failures are set by the model and the initial guess, not by the properties. The
     unshifted design guess puts Te above the secondary fluid for a 0 °C source. From the shifted
     guess only the low flows (≤ 0.4–0.5 × Vs) fail; continuation solves everything.
   - R744 runs with a subcritical stand-in for the high side (condensing at 25 °C for `hei`).
   - **Speed: ≈ 2.5–3× per solve** with Te as the unknown; `ExplicitTv` adds little over
     `SaturationTemperature` (Clapeyron's warm volume solve is cheap), at the price of two
     unknowns and a 2× worse conditioning than nested.
   - **R744** exposed two bugs (fixed in this branch): superancillary detection sampled below the
     triple point (0.6 Tc < Ttriple), and Clapeyron 0.6.30 `saturation_temperature` returns NaN for
     R744 at every pressure (upstream bug, to report). `T_dew(p)` for pure fluids now inverts the
     superancillary instead.
   - Recommendation for `component-core`: **use Te (dew temperature) as the unknown with explicit
     saturation (`SaturationTemperature`)**; keep `ExplicitTv` available but not as default. The
     robustness work belongs to step 6 (initial guesses from the source temperature,
     continuation in flow), plus residual scaling (step 4 of the roadmap).

Out of scope for this branch: residual scaling of the existing equations (step 4 of the
roadmap), glide (step 5) and new components.

## `feature/bounded-variables` (done)
1. **B4** (failing test, then fix): the spline `Refrigerant` stores its sampled pressure range
   (`pmin`, `pmax` fields) and `pressure_bounds` returns it (was `(pr_min, pcrit)` with `pr_min`
   read as Pa). Outside that range the splines extrapolate flat, so the Jacobian is singular there.
2. **Transforms as types** (`src/transforms.jl`): `VariableTransform` with `from_R(t, u)`,
   `to_R(t, x)`, `bounds(t)`; `Free()`, `Unit()` (0, 1), `Box(lo, hi)`, `LogBox(lo, hi)` (sigmoid
   in log x), `Above(lo, scale)` ((lo, ∞), `lo + scale·eᵘ`). The old `sigmoid_*`/`tanhmap_*`
   helpers stay exported.
3. **Models ported**: `pressure_transform(r) = LogBox(pressure_bounds(r)...)` (the pressure is now
   on a log scale), `temperature_transform(r) = Box(Ttriple, Tcrit)`, `volume_transform(r) =
   Above(vmin)`; `ϵe`, `ϵsup`, `xs` use `Unit()`. `evaporator_transforms(F, r; borehole)` lists the
   transforms of all unknowns (a first step towards the component unknowns of step 4), and
   `evaporator_unknowns` maps physical values with it. `ClapeyronRefrigerant` gets a `ptriple`
   field and `pressure_bounds = (ptriple, pcrit)` (LogBox needs `pmin > 0`; lowest component
   value for a mixture).
   **Breaking for scripts:** a pressure unknown built with `sigmoid_ab_to_R(pe, pressure_bounds(r)...)`
   is now wrong; use `to_R(pressure_transform(r), pe)` (examples and tests updated). To make old
   scripts fail instead of silently mis-mapping, `pressure_bounds` is no longer exported (read the
   interval with `bounds(pressure_transform(r))`).

Effect of the log-scale pressure on the sweep (`examples/formulations_benchmark.jl`, `sweep` +
`sweep2`, 4 fluids × evaporator / evaporator + borehole × Newton / TrustRegion, Clapeyron
backend; "cont" = 87 continuation solves):
- Same roots: |ΔTe| ≤ 4e-11 K wherever both converge.
- `NestedPressure` success rate unchanged within ±1 case almost everywhere; better with
  TrustRegion + continuation on the coupled system (R290 84 → 87/87, R717 82 → 87/87) and
  fixed guess (R290 22 → 24/42, median iterations 106 → 66); one regression (R290 evaporator,
  Newton, continuation, 73 → 71/87). Median iterations unchanged.
- `SaturationTemperature` identical case by case; `ExplicitTv` identical up to one iteration count
  (rounding of `vmin + vmin·eᵘ` vs `vmin(1 + eᵘ)`).
- Conclusion: the log map is neutral to slightly positive. Robustness is set by the initial guess and
  the residual scales, as found in step 2, and belongs in steps 4 and 6.

## `feature/component-core` (done)
Scope (decided 2026-11-13): **the evaporator first**, standalone (given secondary-fluid inlet
temperature) and coupled to the borehole. Compressor and condenser stay post-processing; the
design must allow closing the cycle later (e.g. `hei` becoming a port instead of a parameter).
The old API (`evaporator_model!`, `evaporatorborehole_model!`, `*Parameters`) stays unchanged;
tests check that the components give the same roots.

Design:
- **Component** (`AbstractComponent`): declares its internal unknowns (name → transform,
  physical values), its ports (name → transform), its residuals with a nominal scale each, and
  `residuals!(r, c, x, ports)` on **physical** values. The system does all the `from_R` mapping.
- **Ports as shared node variables:** a node joins ports of different components (e.g. the
  evaporator secondary outlet and the borehole inlet) into one unknown, or fixes them to a value
  (e.g. a given source temperature). No connection equations: the evaporator alone stays 8 × 8 and
  evaporator + borehole 9 × 9, as today.
- **System:** unknowns in a `ComponentVector` (`u.evaporator.Qe`, `u.nodes.T_cold`, ...; a plain
  `Vector{Float64}` since B8, names through `physical`), square
  check, `residual!(du, u, sys)`, `initial_guess(sys; ...)` from physical values and
  `physical(sys, u)` back. Generic in the number type (ForwardDiff).
- **Scaling:** unknowns through the transforms (new `Linear(x0, scale)`, e.g. heat flows in units
  of a nominal duty); residuals divided by their nominal scale (W → duty, K → 1, ε → 1). Newton is
  invariant to this, TrustRegion/LevenbergMarquardt are not: that is the measurement.
- **Formulation:** `SaturationTemperature()` by default for a pure `ClapeyronRefrigerant` with
  superancillaries (step 2 recommendation), `NestedPressure()` otherwise.
- **NonlinearSolve** as a package extension: `NonlinearProblem(sys, u0)` when it is loaded.

Implemented: `src/components/core.jl` (`AbstractComponent`, `ComponentSystem`, `residual!`,
`initial_guess`, `physical`, `port_values`), `src/components/evaporator.jl` (`Evaporator`,
`BoreholeHX`, `default_formulation`, `nominal_duty`, post-processing to `EvaporatorSolution` /
`BoreholeSolution`), `ext/OptimalGshpFlowNonlinearSolveExt.jl` (`NonlinearProblem(sys, u0)`),
`Linear(x0, scale)` in `src/transforms.jl`. The residual functions of the original models now
work on physical values (`refrigerant_state!`, `evaporator_balances!`), with the old functions
as wrappers (bit for bit). Tests: `test/components.jl`.

Checks (R290 design case):
- Evaporator alone: exactly the root of `evaporator_model!` (all three formulations, both
  backends); scaled residuals × scales == original residuals to 1e-12.
- Evaporator + borehole: root of `evaporatorborehole_model!` within 4.4e-6 K / 1.4e-7 relative
  in Qe (density, see below).
- Cost per residual / ForwardDiff Jacobian: the same as the original models (SatT 12 / 42 µs,
  ExplicitTv 10 / 38, Nested 38 / 86, spline 4 / 8).

**Scaling** (`examples/components_benchmark.jl`; default formulation `SaturationTemperature`,
CoolProp transport; 14 flows × 3 source temperatures; "unscaled" = `Qscale = 1`, i.e. the
original unknowns and residuals). Converged / 42 from the guess shifted to the source temperature:

| | R290 | R744 | R717 | R134a |
|---|---|---|---|---|
| Newton, unscaled → scaled (evap / evap+bh) | 32 → 32 / 32 → 32 | 34 → 34 / 34 → 34 | 30 → 30 / 30 → 30 | 30 → 30 / 30 → 30 |
| TrustRegion, unscaled → scaled | 29 → **42** / 29 → **42** | 36 → **42** / 33 → **42** | 26 → **42** / 26 → **41** | 28 → **41** / 29 → **42** |
| LevenbergMarquardt, unscaled → scaled | 10 → **42** / 6 → **42** | 6 → **42** / 3 → **42** | 8 → **42** / 8 → **42** | 8 → **42** / 10 → **41** |

- With continuation in flow everything converges with Newton and TrustRegion (scaled or not);
  LevenbergMarquardt needs the scaling (3–12/42 unscaled, 42/42 scaled).
- Newton is unchanged, as expected (affine invariance); its failures from the shifted guess are
  the low flows.
- Scaled TrustRegion: median iterations as Newton (4–8), maximum ≤ 48 (unscaled up to 196);
  scaled LevenbergMarquardt: median 12–28 iterations (unscaled 24–96).
- All variants reach the same root (|ΔTe| ≤ 6.5e-7 K).
- **Recommendation:** scaled system + `TrustRegion` as the default solve: it converges from a
  guess derived from the source temperature without continuation. Continuation remains the tool
  for zone appearance/collapse (step 6).

Known difference: the borehole component evaluates the fluid density at its own mean temperature
`(Tin + Tout)/2`, as `borehole_model!` does; `evaporatorborehole_model!` uses the evaporator
two-phase mean `(Ts_l + Ts_m)/2`, which a separate component cannot see. Roots differ by the
density change over ≈ 1 K (≈ 1e-4 relative).

## `feature/evaporator-operating-envelope` (done)
Planned as `robust-moving-boundary`; renamed after mapping the failures (2026-11-13, agreed with
the user). Map: R290 (then R744, R717, R134a), flows 0.05–5 × design, sources −5…15 °C, evaporator
alone and with the borehole, scaled `TrustRegion` from the shifted guess.

Findings:
- **No zone collapses in this evaporator model.** With fixed superheat ΔTsup and compressor volume
  flow, Te adjusts: at high flow `Te → Ts_in − ΔTsup` (superheat pinch), at low flow `xs → 0.98`.
  Zone switching (Bell et al. 2015: bounded solve for Q in (0, Q_max) from a pinch analysis;
  Bonilla et al.: switching moving-boundary models) matters only for other components or controls
  (condenser, R744 gas cooler, fixed orifice / flooded outlet): deferred to the cycle closure (6b).
- **Spurious zero-flow root.** As `Te → Ttriple` the vapour density at the compressor inlet, hence
  the refrigerant mass flow and every heat flow, vanish: a true root of the equations (Te = 86 K,
  Q ≈ 0, all brine temperatures = ground). TrustRegion reached it once (R290, borehole, −5 °C,
  0.3 × flow) because Te was only bounded by (Ttriple, Tcrit).
- **Brine freezing (issue #14).** At 0.05–0.2 × flow the brine leaves at −27 °C (MEA-28 % freezes at
  −18.2 °C) and Te reaches −28 °C; the brine splines covered −15…30 °C and extrapolated flat.

Implemented:
- `Evaporator(...; Te_min = default_Te_min(r))`: the first unknown is mapped on `(Te_min, Tcrit)`
  (or the pressure from the dew pressure at `Te_min`); default: dew temperature at pr = 0.01, or
  just above the triple point (R290 −60 °C, R744 −56.5 °C, R717 −31 °C, R134a −44 °C). The
  spurious root is out of reach: the case above now fails honestly from the fixed guess and
  converges with continuation (Te = −15.3 °C).
- `SecondaryFluid`: fields `Tmin`, `Tmax` (table range), `Tfreeze` (`freezing_point`, CoolProp
  `T_freeze`); `SecondaryFluid(name)` tabulates from just above the freezing point to 30 °C.
- **Validity reports (reported only, the solver is not constrained):** `validity(c, x, p)` per
  component, `validity_issues(sys, u)` for a system: brine below freezing or outside its table,
  Te at `Te_min`, two-phase and superheat pinch (0.1 K), a zone almost vanished (`xs` within 1e-3
  of 0 or 1).
- `continuation(build, λs, u0, alg; secant, max_halvings)` (NonlinearSolve extension): solves
  `build(λ)` along `λs` from the previous solution with a secant predictor, halving failed steps.

Results (480 cases = 4 fluids × 2 systems × 12 flows × 5 sources, scaled systems):
- Continuation in flow (TrustRegion, from the design flow up and down): **480/480**, median 4
  iterations per step. Reported issues: superheat pinch at high flow (4–22 cases per fluid and
  system), brine below freezing (3–12) or outside its table at low flow.
- Fixed (shifted) guess, no continuation: LevenbergMarquardt 477/480 (median 13–29 iterations),
  TrustRegion 462/480 (median 8–20; R717 is the hardest, 52–53/60), no wrong roots.
  `PseudoTransient()` does not help: 0/60 with the default initial step (and with α = 1), 56/60
  (R290) and 46/60 (R717) with α = 10, below TrustRegion and LevenbergMarquardt: not adopted.
- Recommendation: continuation for sweeps (what the optimal-flow study does anyway); for single
  points from a guess, LevenbergMarquardt (most robust) or TrustRegion (faster). Then check
  `validity_issues`.

## Warm starts for a dynamic coupling (measured 2026-11-13, for step 8)
Use case: the steady-state evaporator solved at every time step of a dynamic model (e.g. a dynamic
borehole whose wall temperature `Tb` changes slowly). Measured on R290, evaporator + borehole,
design flow, scaled system, after a change ΔTb of the ground temperature:

| ΔTb per step | cold start (TrustRegion, shifted guess) | warm start (Newton, previous `u`) | warm start + tangent predictor |
|---|---|---|---|
| 0.01 K | 6 it, 2.2 ms | 2 it, 0.95 ms | 1 it, 0.64 ms + 0.1 ms |
| 0.1 K | 6 it, 2.2 ms | 2 it, 0.95 ms | 1 it, 0.64 ms + 0.1 ms |
| 1 K | 5 it, 1.9 ms | 3 it, 1.3 ms | 2 it, 0.95 ms + 0.1 ms |

- Tangent predictor: `du/dTb = −J⁻¹ ∂F/∂Tb` at the previous solution (implicit function theorem;
  one ForwardDiff Jacobian and one derivative, 0.1 ms).
- One Newton iteration costs ≈ 60 µs (residual 12 µs + Jacobian 42 µs); the rest of the 0.64 ms
  is NonlinearSolve's per-call setup. Building the `ComponentSystem` costs 24 µs.
- Order of magnitude: hourly steps over 20 years ≈ 175 000 solves: ≈ 6 min cold, ≈ 3 min warm,
  < 30 s with a lean warm-started Newton. The evaporator is unlikely to be the bottleneck of a
  dynamic simulation (g-function convolutions of a dynamic borehole model probably are).

Decisions for step 8:
- No caching layer now: the warm start is "keep the last `u`" (what `continuation` does).
- Make the ground temperature `Tb` a **port** of `BoreholeHX` (connected to a node) instead of a
  field, so that a dynamic borehole component can provide it and a time step changes a node value
  instead of rebuilding the system. **Done** (8a: `set_fixed`).
- Only if profiling shows the solver overhead matters: reuse the solver cache (`init`/`reinit!`)
  or a small dedicated Newton loop (≈ 0.1–0.2 ms per step), and/or the tangent predictor.

## `feature/optimal-flow-components` (results 2026-11-13)
Goal (agreed 2026-11-13): port `examples/heatpumpborehole_optimalflowrate.jl` (the study the package
is named after: COP vs brine flow, evaporator + borehole, R290, ground −5 °C, ΔTsup 3.5 K) to the
component API, validate it against the original pipeline, and fix the gaps it exposes.

Purpose of the study (user, 2026-11-16): how the optimal brine flow changes over the heating
season. The ground temperature `Tb` is highest at the start of the season and decreases during
extraction; this moves the heat-pump operating point (evaporation temperature, capacity) and the
brine viscosity, hence the flow regime, the heat transfer and the hydraulic performance. So the
study is a sweep over a range of `Tb`, not one value: the −5 °C of the original script is one end
(undisturbed ground is ≈ 8–9 °C in e.g. Stockholm; designs keep the brine ≥ 0 °C over the
lifetime). Next step: optimal flow vs `Tb` (e.g. 9 → −5 °C) with `set_fixed` (8a) and warm starts.

Content:
- `src/compressor.jl`: `compressor_power` / `condenser_power` accept any `AbstractRefrigerant`
  (`compression(r, pe, Tsuc, pc, ηis)`; spline backend keeps the original CoolProp-by-name calls,
  `ClapeyronRefrigerant` uses `h_pT`/`s_pT`/`h_ps`/`h_bubble`; condensing pressure = bubble pressure,
  subcritical only). Tests: `test/compressor.jl`.
- `examples/optimalflow_components.jl`: `study(r)` (continuation in flow 2 → 0.1 × design,
  post-processing, `validity_issues` per point), `report(rows)`, `original()`, `compare(new, old)`.

Gap found: **compile hangs** (the "~20 min at 100 % CPU" of the handoff was type inference, not the
solver). Fixed in `fix/concrete-solution-types` (PR #32, merged into this branch), found with JET
`@report_opt` and `Core.Box` checks of lowered code: untyped solution/parameter structs and
`SecondaryFluid` splines, abstract `NamedTuple[]` continuation results, non-inferable
`physical`, transport type and default formulation (now purity in the `ClapeyronRefrigerant`
type). Inference with an abstract refrigerant still blows up inside Clapeyron: keep refrigerants
and components concretely typed (beware Julia boxing a captured local keyword function, or a
variable assigned in an inner `@testset`, which is a closure).

Results (R290, MEA-28 %, Tb = −5 °C, Tc = 40 °C, ηis 0.7, ηpump 0.3; 39 flows 2 → 0.1 × design):

| variant | first call (compile) | sweep | max ΔTe vs original | max rel ΔCOP1 vs original |
|---|---|---|---|---|
| components, ClapeyronRefrigerant | 366 s | 1.2 s | 6.1e-5 K | 1.3e-6 |
| components, spline `Refrigerant` | 14 s | 0.3 s | 6.2e-5 K | 1.2e-6 |
| `original()` (old API) | 7.7 s total | | — | — |

- Clapeyron vs spline: |ΔTe| ≤ 7e-7 K, rel ΔCOP1 ≤ 1e-8. The residual difference to `original()`
  is the borehole density at its own mean temperature (B2). `original()` fails at the first point
  (2.0 × design, its hand-written guess) and recovers from 1.95; the component API converges at all.
- **COP optimum**: COP1 = 3.209 at 0.55 × design flow (0.27 l/s); COP2 = 2.302 at 0.65 ×. Both lie
  in the valid region: the brine leaves its table at 0.15 × and drops below its freezing point
  only at 0.10 × design flow.
- Jump between 1.65 and 1.60 × design flow (Te −0.8 K, Q2 −115 W, pump power 352 → 211 W),
  checked on a 0.01 grid (2026-11-14, `fix/pressure-drop-transition`):
  - pump power: real discontinuity, `fDarcy` switched from 64/Re to the turbulent fit at
    Re = 2300 (×1.65). Fixed: linear blend in Re from 2300 to 4000 (`SmoothTransition()`, the
    `NusseltTransition` types now also select the friction model; `SharpTransition()` keeps
    the original). Pump power now 225.5 → 219.6 → 215.9 W across the crossing; optimum unchanged.
  - Te: continuous but steep (−0.26 K and −0.42 K per 0.01 × design flow at 1.64 → 1.62): the
    linear Nusselt blend goes from 3.66 at Re 2300 to Dittus-Boelter at 1e4 (≈ 100 for this
    brine's Pr), so h rises very fast just above 2300 and has a kink there. It makes a small
    spurious local COP1 maximum at 1.64 × (2.968, vs 2.941 at 1.62 ×). Not a bug; a smoother
    Nu model (e.g. Gnielinski 2013 with a C¹ blend) would remove it if it matters.
  - `f_Martin` (plate HX friction) also switches at Re = 2000, but the plate Re is only 3–56
    in this study.

Open:
1. First-call compile of the Clapeyron study (366 s) vs spline (14 s). **Main cause found and
   fixed (B8, 2026-11-16):** the `ComponentSystem` constructor was not inferable (port-node tuples
   from a generator, offsets in boxed captured variables, `ComponentVector(::NamedTuple)` which
   ComponentArrays cannot infer), so inside `study` the system, `u0` and everything downstream
   (`continuation` → `_solve` → NonlinearSolve, `evaporator_solution` → Clapeyron) were inferred on
   abstract types: ≈ 330 s of compilation for a 2-point study, although inference proper was only
   40 s (SnoopCompile) and each stage compiled at top level took < 25 s. JET `@report_opt` on the
   `study` body pointed at it directly. After the fix: first call 52.5 s, second 0.1 s (was 1.2 s).
   Remaining first-call costs (fresh session, stage by stage): `ClapeyronRefrigerant("R290")`
   22.5 s, `compressor_power` (`T_ps`) 17.9 s, first `solve` 7.8 s. A PrecompileTools workload
   was tried and dropped (P1, below).

   **`T_ps` (P2, 2026-11-16).** SnoopCompile on the first `compressor_power`: 15.8 of its 17.6 s
   of inference were `Clapeyron.PS.temperature`, and its result inferred as `Any`, so `T_ps`,
   `h_pT` and `compressor_power` were abstract too. Now: with `phase = :vapor` and a subcritical
   vapour state (`s ≥ s_dew(p)`), Newton in T at constant p (`ds = cp dT/T`, guess from the dew
   point with constant cp; iterations on primal values, final step with the Duals: exact
   derivatives). Other states (wet, supercritical, `:unknown`) still use the flash, called
   through `Base.inferencebarrier` (compiled only if used) with its result converted and asserted
   to the promoted number type. Note: a branch that is never taken is still inferred and compiled
   when its call is concrete; an inference barrier is the way to keep a heavy fallback out.
   First `compressor_power` after a solve: 17.9 → 0.2 s; `h_ps(:vapor)` 58 → 53 µs; Newton =
   flash within 6e-14 K; CoolProp agreement 1e-9 (R290, R134a, R32, R744).
   Pitfall seen while measuring: a closure capturing a non-`const` global refrigerant makes the
   same blow-up (515 s for `continuation`).

   **Precompile workload (P1, 2026-11-16, dropped).** PrecompileTools workload in the package
   (`ClapeyronRefrigerant("R290")`, saturation and single-phase properties, `T_ps`/`h_ps`,
   compression, the residual of an evaporator + borehole system) and in the NonlinearSolve
   extension (one `NewtonRaphson` and one `TrustRegion` solve, post-processing). Measured (Julia
   1.13, native CPU target):

   | | without | with workload |
   |---|---|---|
   | precompile, package + extension | 4.7 + 4.6 s | 40.2 + 12.8 s |
   | load of the example | 12.0 s | 5.3 s |
   | first call of the study (39 points) | 52.5 s | 1.0 s |
   | test suite | 190 s | ≈ 105 s (partly; tests failed) |

   **Why dropped:** it breaks every mixture. ForwardDiff orders the tags of nested Duals with
   `tagcount`, a `@generated` function that bakes the value of a global counter (`TAGCOUNT`,
   ForwardDiff 1.4.7 `src/config.jl`) into the compiled code. The counter restarts at 0 in every
   session, and the values baked into our package image during precompilation collide with tags
   created at runtime. Clapeyron's mixture critical point (`mixture_critical_constraint`: a Hessian
   nested in a gradient) then throws `DualMismatchError: Cannot determine ordering of Dual tags`, so
   constructing any mixture `ClapeyronRefrigerant` fails (8 tests). Pure fluids passed, no silently
   wrong value was seen. No safe fix on our side: it would mean changing ForwardDiff's internal
   counter, and Clapeyron uses ForwardDiff almost everywhere, so the workload cannot avoid baking
   tags. Possible later: (a) an upstream ForwardDiff fix (tag counts that do not restart per
   session; report it with a minimal reproducer), after which the workload can come back;
   (b) for fast first calls in one's own studies, a local PackageCompiler sysimage (a single
   image also stores the counter, so no collision expected; untested). The experiment was commit
   ae3fe2f on a local branch, not pushed.
2. ~~Pressure-drop continuity at the laminar–turbulent transition~~ (fixed, B7, see above).
3. ~~Test-suite time~~ (T1, 2026-11-16): 386 → 200 s in a fresh session (compile 354 → 185 s).
   Main cause: `ForwardDiff.derivative/gradient/jacobian` tag the Duals with the closure type, so
   every throwaway closure recompiled the model and Clapeyron for a new Dual type (≈ 0.8 s per
   closure for one property, much more for a model Jacobian). `test/helpers.jl` gives one tag
   (`dderivative`, `dgradient`, `djacobian`, `newton_solve`; fixed chunk 8) and one spline
   `SPL_R290` (3.3 s per construction, built 7 times). Boxed variables fixed (`u` in
   property_interface, `p` in tv_state). Per file: property_interface 131 → 37 s, components
   60 → 16 s, tv_state 35 → 9 s. Remaining: `properties_clapeyron.jl` ≈ 105 s, the first use of
   Clapeyron's code paths (same type for all pure fluids, nothing duplicated): a package
   precompile workload would cut it (≈ 102 → 42 s) but was dropped (P1, item 1). Rule for new tests:
   differentiate through the helpers, not `ForwardDiff.*` on closures.
4. ~~Pump-power helper in the library~~ (4b, 2026-11-18): `pressure_drop(es_or_bs, sf)` and
   `pumping_power(es_or_bs, sf, η)` for an `EvaporatorSolution` (plates, Martin, mean brine
   temperature) or a `BoreholeSolution` (U-pipe 2H, its `transition`); the example sums the two,
   same values as before. ~~`Tb` as a port~~ (8a, 2026-11-16):
   `BoreholeHX` has ports `Tin`, `Tout`, `Tb`; `Tb` is usually a fixed node
   (`T_ground = (:borehole => :Tb,)`, `fixed = (T_ground = …,)`), and `set_fixed(sys; T_ground = …)`
   returns a copy of the same type (≈ 1.6 µs, no allocation, nothing recompiled). Time steps with
   ΔTb = -0.1 K, warm start from the previous `u`: 1.3 ms and 3 Newton iterations per step (R290,
   NewtonRaphson). `BoreholeHX(…; Tb)` now throws an `ArgumentError` pointing to the node.

## `feature/optimal-flow-vs-tb` (results 2026-11-16)
`examples/optimalflow_components.jl`: `study_tb(r; Tbs = 9 → −5 °C)` runs the flow sweep of `study`
(2 → 0.1 × design) at each ground temperature. A continuation in `Tb` at the first flow gives the
warm start of each sweep. `optimum(rows, :COP1)` refines the best grid point with a parabola through
its neighbours (no extra solves; valid points only). `report_tb` prints the table. Shared
post-processing (`postprocess`) now also gives the borehole Reynolds number.

Results (spline R290, same settings as the study; 15 Tb × 39 flows, 1.7 s after compilation):

| Tb [°C] | Vf* COP1 | COP1* | Re at opt. | Te [°C] | Vf* COP2 | COP2* |
|---|---|---|---|---|---|---|
| 9 | 0.97 | 4.374 | 2940 | 0.3 | 1.00 | 3.478 |
| 5 | 1.07 | 3.972 | 2670 | −3.2 | 1.10 | 3.082 |
| 1 | 1.24 | 3.586 | 2610 | −6.5 | 1.26 | 2.714 |
| 0 | 0.67 | 3.515 | 1190 | −9.3 | 1.32 | 2.625 |
| −1 | 0.65 | 3.451 | 1130 | −10.1 | 0.72 | 2.543 |
| −5 | 0.57 | 3.209 | 770 | −13.7 | 0.64 | 2.302 |

- Two local COP maxima: one just above the laminar–turbulent transition (Re ≈ 2600–2900, the
  extra heat transfer pays for the pumping) and one in laminar flow (Re < 1200). In warm ground
  the transitional one wins and the optimal flow *rises* as the ground cools (0.97 → 1.24 ×
  design from 9 to 1 °C: the brine gets more viscous, so more flow is needed to stay above the
  transition). Between 1 and 0 °C (COP1) or 0 and −1 °C (COP2) the laminar maximum takes over and
  the optimal flow jumps down to ≈ 0.65–0.7 × design, then falls slowly (0.57 × at −5 °C).
- At −5 °C it reproduces `study` (COP1 = 3.209 at 0.570 ×, grid point 0.55 ×).
- The transitional maximum sits where the Nusselt blend (linear in Re from 2300) is steep, so its
  position depends on the transition model (see the Te kink of B7); a C¹ Nusselt blend (Gnielinski)
  is worth checking before drawing design conclusions.

Regression found here: the first call of the spline `study` took ≈ 445 s in a fresh session
(pre-existing on main); fixed in B9 (#46), see `fix/spline-study-compile` below.
## `fix/spline-study-compile` (2026-11-18)
First call of `study(Refrigerant("R290"))` (spline backend, fresh session, Julia 1.13.3): ≈ 450 s,
same on main 669de5b; the 14 s of the table above was measured earlier (probably on another Julia
version, not checked). Every stage compiled at top level took < 2 s (7 s in total), and
SnoopCompile counted only 20 s of inference, so the time was not in inference proper: a profile
put ≈ 210 of the 390 s of compilation in `store_backedges → _typename_add_backedge`, the
backedges Julia 1.13 registers for calls inferred on abstract types. Cause: `Refrigerant`,
`RefrigerantSaturatedVapor` and `RefrigerantSuperHeatedVapor` had untyped fields, so `T_dew`,
`h_pT`, … on a spline refrigerant inferred as `Any` and the whole study downstream was abstract.
JET `@report_opt` on the study did not finish in 15 min, which is itself a hint of this.
Fix: type parameters for the splines, `Float64` scalars. First call 4.9 s, second 0.11 s, results
unchanged (COP1 3.209 at 0.55 × design flow). Clapeyron study first call unchanged (36 s).
Test: `test/solutiontypes.jl` (concrete fields, `@inferred` `T_dew` / `h_pT`).
Side effect found by the tests: `initial_guess` named each block by searching `sys.blocks` with
`===`. With the refrigerant now stored inline in the (large, immutable) evaporator block, that
search returned `nothing` on Julia 1.13 although `b === b` was true (not pinned down; probably
egal on a copied inline struct). Now the names and blocks are zipped (same order by construction).

## `feature/nusselt-gnielinski` (2026-11-18)
Question from #45: is the jump of the optimal flow (transitional → laminar COP maximum) a product of
the linear Nusselt blend, which has a kink at Re = 2300?

New model `GnielinskiTransition()`: Gnielinski (VDI Heat Atlas, 2013 form, fully developed) for
`Re ≥ 1e4`, joined to the laminar 3.657 by a cubic Hermite blend in Re (value and slope continuous
at 2300 and 1e4, flat on the laminar side). Friction: same blend as `SmoothTransition`. The example
takes `bh = SingleUPipeBorehole(BOREHOLE; transition = …)`; pump power and Re use the borehole of
the solution.

Also found: `nusselt_dittusboelter(…; mode = "heating")` uses `Pr^0.3`. Dittus-Boelter uses 0.4 for a
fluid being heated (the brine in the borehole) and 0.3 for cooling, so the code looks reversed (the
test locks it). For the brine (Pr ≈ 30) the turbulent end of `SmoothTransition` is ≈ 30 % low:
Nu(1e4, Pr 32) = 103 vs 146 with `Pr^0.4`, 151 with Gnielinski. Fixed in B10 (below).

Optimal flow vs Tb (spline R290, 15 Tb × 39 flows, grid 0.05 × design), three transition models;
COP1 local maxima (flow × design, COP1, borehole Re):

| Tb [°C] | linear, DB `Pr^0.3` (current default) | linear, DB `Pr^0.4` | Gnielinski C¹ |
|---|---|---|---|
| 9 | 0.95, 4.374, Re 2940 | 0.95, 4.396 | 1.10, 4.305, Re 3380 |
| 5 | 0.80, 3.872 / **1.05, 3.970** | 0.80, 3.872 / **1.05, 3.995** | 0.80, 3.872 / **1.20, 3.877** |
| 3 | 0.75, 3.723 / **1.15, 3.778** | 0.75, 3.723 / **1.10, 3.802** | **0.75, 3.723** / 1.25, 3.675 |
| 1 | 0.70, 3.582 / **1.25, 3.586** | 0.70, 3.582 / **1.20, 3.612** | **0.70, 3.582** (only one) |
| −5 | **0.55, 3.209** / 1.65, 2.967 (Re 2444) | **0.55, 3.209** / 1.65, 2.989 | **0.55, 3.209** (only one) |

(bold: global maximum)
- **The two-branch structure is robust**: in all three models there is a laminar maximum (Re < 2200)
  and, in warm ground, a transitional one (Re ≈ 2500–3400); the optimal flow jumps from one to the
  other as the ground cools. The laminar branch is identical in all models (same laminar Nu and
  friction).
- **Where the jump happens is not**: COP1 between 1 and 0 °C (linear blends), between 5 and 4 °C
  (Gnielinski C¹); COP2 between 0/−1 °C, −1/−2 °C and 4/3 °C. The C¹ blend makes h rise slowly
  just above 2300, so the transitional optimum moves to higher Re (≈ 3000–3400, 1.1–1.2 × design)
  and is worth less.
- **The cold-ground transitional maximum of the linear blends is an artefact** of the kink at
  Re = 2300 (e.g. 1.65 × at −5 °C, Re 2444, the spurious maximum noted in #36): with the C¹ blend it
  is gone below 3 °C.
- **COP is flat between the branches near the switch**: e.g. 3.877 vs 3.872 at 5 °C (Gnielinski),
  3.586 vs 3.582 at 1 °C (linear): < 0.2 %. In practice, from ≈ 5 °C down the laminar flow
  (≈ 0.7–0.8 × design, lower pump power) costs almost nothing; the exact switch temperature is
  within the uncertainty of the transition heat transfer (± 4 K here).
- Grid 0.05 × design; a finer grid would sharpen the switch temperatures, not change the picture.

## `fix/dittus-boelter-exponent` (B10, 2026-11-18)
`nusselt_dittusboelter(…; mode = "heating")` used `Pr^0.3`; Dittus-Boelter uses 0.4 when the fluid
is heated (the default, and the borehole brine in heat extraction) and 0.3 when it is cooled. Now
0.4 / 0.3. Affects `SmoothTransition` (the default: its blend ends at Dittus-Boelter at Re = 1e4) and
every model above Re = 1e4 except `GnielinskiTransition`. Effect on the optimal-flow study = the
"linear, DB `Pr^0.4`" column above: laminar branch and cold-ground results unchanged; warm ground
COP1 +0.5 % (4.374 → 4.396 at 9 °C), optimal flow −0.02…−0.05 × design; COP1 switch still between
1 and 0 °C, COP2 switch moves from 0/−1 to −1/−2 °C.

## `feature/gnielinski-default` (6f, 2026-11-18)
Default `transition` of `SingleUPipeBorehole`, `nusselt_circularpipe`, `h_circularpipe`, `fDarcy`,
`pressure_drop` and `pumping_power`: `SmoothTransition()` → `GnielinskiTransition()`. The friction
factor is the same for both, so only the borehole heat transfer changes (Re ≥ 2300). The study
results under the new default are the "Gnielinski C¹" column of #48: COP1 optimum 1.10 × design
(4.305) at 9 °C, switch to the laminar branch between 5 and 4 °C, unchanged below ≈ 2 °C
(−5 °C: 0.55 ×, 3.209). The tables of #45 and B7 above were computed with `SmoothTransition()`.

## `feature/ils-ground` (8b, 2026-11-18)
`src/ground.jl`: `ILS(Fo)`, `ILS(t, r, α)` (SpecialFunctions `expint`, new direct dependency, already
in the manifest through Clapeyron), `InfiniteLineSource(; λ, α, rb, Tg)` and
`borehole_wall_temperature(g, tq, q, t)`: temporal superposition of piecewise-constant extraction
steps `q` [W/m] (O(steps) per call, no load aggregation). The wall temperature is the `Tb` port of
`BoreholeHX` (Hellström gives the fluid-to-wall part).

`examples/season_ils.jl`: `season(r; flow, days = 180, dt = 1 h)`. Explicit coupling: `Tb` at the
start of a step from the loads before it, `set_fixed(S; T_ground = Tb)`, Newton from the previous
`u`; the extraction `Qb/H` of the solution is the load of the step. `flow` fixed, or `:optimal`
(COP1 optimum of the flow sweep once a day, grid 0.05 × design).

Results (spline R290, continuous full-load operation, λ = 3, α = 1e-6 m²/s, rb = 0.115 m,
Tg = 8 °C, GnielinskiTransition):

| | fixed 1.0 × design | daily optimal flow |
|---|---|---|
| seasonal COP1 | 3.740 | 3.761 (+0.6 %) |
| heat delivered | 28 164 kWh | 27 960 kWh (−0.7 %) |
| electricity (compressor + pumps) | 7 531 kWh | 7 434 kWh |
| pump energy | 229 kWh | 143 kWh |
| Tb after 180 days | 2.89 °C | 2.94 °C |
| time (first run includes compilation) | 18 s | 32 s |

- Cost (season, compiled 10 s): superposition 0.1 s with `expint` at every step (9.3 M calls),
  0.008 s with the tabulated responses of `UniformLoadHistory` (uniform step: the response depends
  only on n − i; `ILS(k dt)` computed once, each step a dot product, same result to 1e-13).
  20 years hourly (175 200 steps): 13.6 s tabulated (≈ 165 s with the general method, O(n²)).
  Load aggregation (Claesson & Javed 2012, as in pygfunction; Bernier's MLAA) would make it
  ≈ O(n log n) and allow variable steps: postponed to the long-term (g-function) model.
  The rest of the 10 s is post-processing (2.2 ms per step, mostly outside the solve): to fix
  separately.
- Tb falls 2 K on the first day, 4 K in the first month, then slowly (≈ log t), 25–29 W/m.
- The optimal flow starts on the transitional branch (1.1–1.2 × design) and switches to the
  laminar one (0.8 → 0.75 ×) on day 7, at Tb ≈ 4.7 °C, as in the static Tb sweep (5 → 4 °C).
- No validity issues (brine stays above its freezing point).
- Caveats: continuous full-load operation (no load profile or on/off cycling); explicit coupling
  (one-step lag); `rb = 0.115` in the example is used as a radius, but 0.115 m is a typical
  borehole *diameter* (the package default is `rb = 0.115/2`), to check.

## `feature/pressure-drop-studies` (5d, 2026-11-19)
Examples only. `study`, `study_tb`, `postprocess`, `season`, `optimal_point` take
`refrigerant_pressure_drop` (default `default_refrigerant_pressure_drop(r)`, Amalfi 2016 for a pure
fluid; `nothing` = original equations). Shared `evaluate(S, u, r, sf)`: with a Δp model the
superheat-zone Δp now lowers the compressor suction pressure (`Δp_suction`; before, the examples
left it at 0). Rows carry `Δp`, `Δp_sup`, `Tr_in`. `pressure_drop_tb(r)` / `report_pressure_drop_tb`
compare the two cases; `pressure_drop_grid` / `report_pressure_drop_grid`: capacity and COP1 over
Tb × compressor speed × brine flow for none / Amalfi / Longo-type.

Tb sweep (Clapeyron R290, 15 Tb × 39 flows, 7.6 s for both cases after compilation):

| Tb [°C] | Vf* without | COP1* without | Vf* with | COP1* with | Δp two-phase | T_r,in − Te | ΔCOP1* |
|---|---|---|---|---|---|---|---|
| 9 | 1.082 | 4.298 | 1.082 | 4.287 | 3.36 kPa | 0.23 K | −0.25 % |
| 5 | 0.769 | 3.868 | 1.187 | 3.860 | 2.96 kPa | 0.22 K | −0.20 % |
| 0 | 0.662 | 3.512 | 0.664 | 3.505 | 2.61 kPa | 0.22 K | −0.20 % |
| −5 | 0.561 | 3.206 | 0.562 | 3.200 | 2.29 kPa | 0.22 K | −0.18 % |

- The dew temperature at the evaporator outlet drops ≈ 0.09 K. The two-phase inlet is ≈ 0.22 K warmer
  (smaller mean ΔT to the brine), so COP1 falls by 0.16–0.25 % at every Tb and flow.
- The optimal flow does not move (≤ 0.003 × design). At 5 °C the transitional and laminar maxima
  are tied (COP1 3.8677 vs 3.8677 without, 3.8597 vs 3.8591 with): the jump 0.77 → 1.19 is a
  tie-break, not an effect of the pressure drop.
- Suction Δp of the superheat zone: 13 Pa (Tb 0 °C, design flow), no effect on W.
- Capacity (evaporator duty Q2 = ṁ Δh, ṁ = ρ_suction V_ref, user's point 2026-11-19): at design
  flow −0.29/−0.30 % at every Tb, i.e. about 1.5× the COP1 change. ρ_suction follows the dew
  pressure: ≈ 3.3 %/K of Te against ≈ 2.3 %/K for COP1 (W falls too). Over the whole flow grid
  −0.14 % (Vf 2, Tb −5) to −0.37 % (Vf 0.25, Tb −5): the low brine flows lose most.

Capacity vs compressor speed × brine flow (`pressure_drop_grid`, spline R290, 1.6 s; changes
relative to no refrigerant Δp; Longo-type = the upper estimate of Δp):

| Tb | speed | Vf | Q2 (no Δp) | Amalfi Δp | ΔQ2 / ΔCOP1 Amalfi | Longo-type Δp | ΔQ2 / ΔCOP1 Longo |
|---|---|---|---|---|---|---|---|
| −5 | 0.5 | 0.25 | 2015 W | 1.2 kPa | −0.19 / −0.11 % | 2.1 kPa | −0.33 / −0.18 % |
| −5 | 0.5 | 1.0 | 2109 W | 0.8 kPa | −0.01 / −0.01 % | 1.3 kPa | −0.01 / −0.01 % |
| −5 | 1.0 | 0.25 | 3449 W | 2.2 kPa | −0.37 / −0.19 % | 7.4 kPa | −1.23 / −0.62 % |
| −5 | 1.0 | 1.0 | 3849 W | 2.2 kPa | −0.29 / −0.16 % | 7.4 kPa | −0.98 / −0.53 % |
| −5 | 1.5 | 0.25 | 4557 W | 3.1 kPa | −0.52 / −0.24 % | 15.0 kPa | −2.54 / −1.17 % |
| −5 | 1.5 | 1.0 | 5269 W | 3.2 kPa | −0.46 / −0.24 % | 16.0 kPa | −2.30 / −1.16 % |
| 9 | 1.0 | 1.0 | 6006 W | 3.3 kPa | −0.30 / −0.24 % | 10.7 kPa | −0.97 / −0.76 % |
| 9 | 1.5 | 0.25 | 6536 W | 4.2 kPa | −0.51 / −0.30 % | 20.1 kPa | −2.40 / −1.43 % |
| 9 | 1.5 | 2.0 | 8923 W | 4.9 kPa | −0.44 / −0.34 % | 23.4 kPa | −2.14 / −1.62 % |

- Capacity loses about twice as much as COP1. The loss grows with compressor speed (G, Δp) and
  at low brine flow. With Amalfi it stays ≤ 0.5 %. With the Longo-type fit (Δp ∝ G²) it reaches
  2.5 % at 1.5× speed, so the choice of correlation (Longo 2012 R290 data) matters for capacity at
  high speed.
- At half speed and design flow or more, the capacity barely changes (≤ 0.01 %) despite
  0.5–1.5 kPa. Likely cause, not checked: the moving boundary gives the two-phase zone more area
  from an oversized superheat zone.
- Not modelled: the suction line between evaporator and compressor; it would lower ρ_suction
  (capacity) directly. Packaged units ≤ 10 kW have short lines (user, 2026-11-19: take the lower
  end, ≈ 0.3–0.5 m, a few bends). Estimate (R290, −10 °C, ṁ ≈ 0.015 kg/s, 1 m + 4 bends): 5/8" tube
  ≈ 1.5 kPa (0.12 K, capacity ≈ −0.4 %), 1/2" ≈ 4.4 kPa (0.37 K, ≈ −1.2 %); strongly dependent on
  D (friction ∝ D⁻⁵, fittings ∝ D⁻⁴). Same order as the two-phase Δp, not larger. The pressure
  drop inside a hermetic compressor belongs to its measured efficiencies (do not count it twice).
  Plan: B11 first (below), then optionally a lumped `(f L/D + ΣK) ρv²/2` line, off by default.
- B11 (found here): with `Δp_suction ≠ 0` the compressor took ṁ = ρ(pe − Δp, T_suc) Vref while the
  evaporator delivers ρ(pe, T_suc) Vref (mass not conserved), and its inlet enthalpy at (pe − Δp,
  T_suc) instead of the evaporator outlet enthalpy. Fix in `fix/suction-mass-balance`.

Season (spline R290, 180 days hourly, as 8b):

| | fixed 1.0 without | fixed 1.0 with | daily optimal without | daily optimal with |
|---|---|---|---|---|
| seasonal COP1 | 3.733 | 3.726 (−0.17 %) | 3.757 | 3.750 (−0.19 %) |
| heat delivered | 28 164 kWh | 28 104 kWh | 27 938 kWh | 27 881 kWh |
| electricity | 7 545 kWh | 7 542 kWh | 7 436 kWh | 7 435 kWh |
| pump energy | 244 kWh | 244 kWh | 145 kWh | 147 kWh |
| Tb after 180 days | 2.890 °C | 2.904 °C | 2.957 °C | 2.960 °C |

- The gain of the daily optimal flow is the same with and without (+0.65 %); switch to the laminar
  branch on day 5 in both.
- The "without" column differs from the 8b table (3.740, pumps 229 kWh, switch on day 7): changes
  merged since 8b, probably the plate Δp fix (pump energy); not investigated, the 8b numbers are outdated.
- Conclusion: for R290 at these mass fluxes (G ≈ 3–13 kg/(m² s)) the refrigerant pressure drop is a
  second-order effect on the optimal-flow question; it matters more for blends (glide) and higher G.

## `feature/blend-glide` (5e, 2026-11-19)
Zeotropic glide in the two-phase zone of the component `Evaporator` (design: `docs/dev/glide.md`,
item 6 of "Consequences"). R454C (R32/R1234yf 21.5/78.5 %, ≈ 8 K bubble–dew glide) as the case.
- `T_ph(r, p, h)`: Clapeyron p-h flash, with an inference barrier (`::float(promote_type(p, h))`;
  without it everything downstream inferred `Any`). ≈ 0.5–0.7 ms per call (Float64 or Dual).
- Two-phase zone: refrigerant enters at `T_r,in = T_ph(pe, hei)` (below `Te = T_dew(pe)`), linear
  temperature along the zone, pseudo capacity `C_r = ṁ (h_dew − hei)/(Te − T_r,in)`, `φ = C_s/C_r` in
  `effectiveness_counterflow`. Pure fluids: φ = 0 exactly, no flash (dispatch on the type).
  Decision (user, 2026-11-19): exact flash for T_r,in rather than linear bubble–dew interpolation
  (0.25 K too warm at the inlet for R454C, x_in ≈ 0.4).
- `effectiveness_counterflow` was 0/0 = NaN at φ = 1 (balanced counter-flow, crossed by a blend in a
  brine-flow sweep); now `ε = [E + γ G]/(1/NTU + φ E)` with series near `a = (1 − φ) NTU = 0`
  (test commit, then fix).
- `evaporator_solution`: ϵe referred to the coldest refrigerant temperature (≤ 1). `validity`: the
  two-phase pinch compares the brine outlet with `T_r,in` (blend: brine may leave below Te; pure
  fluid with Δp: slightly stricter than before). `evaporator_zones` reports `φ`.
- Cost (R454C residual 0.79 ms before): + one flash ≈ 0.7 ms (×1.9 residual). First call of a blend
  solve ≈ 85 s of compilation (pre-existing mixture cost dominates); the blend test is Float64 only
  (+7 s in the suite).

Results (`examples/blend_glide.jl`, standalone evaporator, brine in 5 °C, ΔTsup 3.5 K, design
Vref of the R290 example, sweep 2 → 0.3 × design brine flow, 0.9 s after compilation):

| Vf | Te | T_r,in | glide | φ | Qe | Ts,out | ΔQe exact profile |
|---|---|---|---|---|---|---|---|
| 2.0 | 1.44 °C | −3.97 °C | 5.40 K | 3.66 | 5909 W | 3.48 °C | −1.06 % |
| 1.0 | 1.04 | −4.35 | 5.39 | 1.85 | 5823 | 2.01 | −1.24 % |
| 0.5 | −0.65 | −5.99 | 5.33 | 0.98 | 5469 | −0.61 | −1.43 % |
| 0.3 | −3.00 | −8.25 | 5.25 | 0.63 | 5008 | −3.57 | −1.56 % |

- The zone glide is ≈ 5.4 K (inlet quality ≈ 0.4 of the 8 K bubble–dew glide). φ passes through 1
  near 0.49 × design flow, smoothly.
- The brine leaves below the dew temperature at design flow and below (Ts,out < Te): only possible
  with the glide; the pinch check uses T_r,in.
- Exact T(h) (flash at every RK4 step, `reference_error`) vs the linear profile: the exact curve is
  concave (T rises faster near the inlet), the refrigerant is warmer in mid-zone, so the linear
  model overestimates the two-phase duty by 1.1–1.6 % (brine end temperature off by ≤ 0.13 K).
  A two-segment linearisation would reduce it, if it matters.
- Superheat pinch at Vf ≥ 1.7: Te + ΔTsup reaches the 5 °C brine inlet (operating point, not a
  model issue).

## `feature/blend-pressure-drop` (5f, 2026-11-19)
- `surface_tension` of a blend: mole-fraction average of the pure components (CoolProp, cached
  states) at `T_bubble(p)`; neither Clapeyron nor CoolProp has a mixture surface tension. R454C at
  4 bar: R32 0.0131, R1234yf 0.0111 N/m, mix 0.0119 (mass-fraction average 0.0116). Amalfi depends
  on σ^0.22, so the mixing rule matters < 1 % in Δp. Amalfi needs no viscosity.
- Two-phase zone with both effects: `p_in = pe + Δp`, `T_r,in = T_ph(p_in, hei)`; saturation shift
  `Te − T_dew(p_in)` in γ, glide `T_dew(p_in) − T_r,in` in φ (`C_r = ṁ (h_dew − hei)/glide`). Pure
  fluids unchanged. `default_refrigerant_pressure_drop` is `Amalfi2016()` for every refrigerant.
- Cost: blend residual 1.2 ms (glide only) → 1.6 ms (with Δp: bubble state, σ, `T_dew(p_in)`).
- Check of the mixing rule (2026-11-20, paper from the user: Khordad 2018, Int. J. Refrig. 86, 73,
  `assets/docs/`): its Table 15 has measured σ of R32 + R1234yf (mole fractions 0.519/0.481,
  293–343 K, Zhao 2014). The mole-fraction average of the CoolProp pure values overestimates them
  by 7–10 % (real blends lie below the linear average: the lower-σ component enriches the
  surface). Effect: Δp ∝ σ^0.22, so ≈ +2 % in Δp and ≈ 0.01 % in capacity: negligible, kept.
  The paper's own method (Ornstein–Zernike/HNC with a Stockmayer potential) is not worth
  implementing: numerically heavy and less accurate for the pure fluids than CoolProp (R1234yf
  +17 %). If σ ever matters: Di Nicola & Pierantozzi 2013 (correlation for refrigerant binaries)
  or the corresponding-states model of Rice & Teja 1982 (≈ 0.3 mN/m mean deviation, their Table 18).

R454C, `examples/blend_glide.jl` (`pressure_drop_effect`), brine in 5 °C, ΔTsup 3.5 K:

| Vf | Δp | γ | T_r,in shift | ΔTe | ΔQe |
|---|---|---|---|---|---|
| 2.0 | 3.5 kPa | 0.025 | +0.21 K | −0.008 K | −0.03 % |
| 1.0 | 5.0 kPa | 0.035 | +0.24 K | −0.068 K | −0.25 % |
| 0.3 | 5.5 kPa | 0.031 | +0.23 K | −0.148 K | −0.56 % |

- Same order as R290 (5d: −0.3 % capacity at design): the pressure drop is a small correction for
  the blend too; the glide (5.2–5.4 K over the zone) dominates.
- The exact-T(h) reference with the pressure linear along the zone gives the same linear-profile
  error as without Δp (+1.1–1.6 % duty).

## `feature/blend-boiling-htc` (5g, 2026-11-20)
The refrigerant side of the two-phase zone is Cooper's nucleate pool-boiling correlation (×1.5),
with the mixture's reduced pressure and molar mass for a blend: the "ideal" coefficient. For a
zeotropic blend the light component evaporates first, the liquid at the bubble interface is
enriched in the heavy one and its local boiling point rises (mass-transfer resistance):
`mixture_boiling_factor` = Thome & Shakir (1987),
`F = [1 + (h_ideal/q) ΔT_bp (1 − exp(−B q/(ρ_l Δh_lv β_L)))]⁻¹`, `ΔT_bp = T_dew − T_bubble`,
`β_L = 0.0003 m/s`, `B = 1`; 1 for pure fluids (dispatch, no cost). Silver–Bell–Ghaly is the
correction for convective (flow-boiling/condensation) correlations, not for Cooper.
- Cost: one bubble and one dew state per residual (blends only).

R454C, `examples/blend_glide.jl` (`glide_sweep`, with Δp), brine in 5 °C, ΔTsup 3.5 K:

| Vf | q | h_ideal | F | h_ref | U | ΔTe vs 5f | ΔQe vs 5f |
|---|---|---|---|---|---|---|---|
| 2.0 | 8.2 kW/m² | 2783 | 0.767 | 2135 | 1536 | −0.17 K | −0.6 % |
| 1.0 | 6.5 | 2372 | 0.793 | 1881 | 1209 | −0.42 K | −1.6 % |
| 0.5 | 5.5 | 2067 | 0.815 | 1685 | 928 | −0.45 K | −1.7 % |
| 0.3 | 4.8 | 1846 | 0.833 | 1537 | 738 | −0.37 K | −1.4 % |

- The largest single correction for the blend so far (Δp: −0.03…−0.56 %). F rises towards 1 at
  low heat flux (`h_ideal/q` falls as `q^−0.33`, the exponential term as `q`).
- Not validated against blend data in a plate exchanger (none at hand); β_L = 0.0003 m/s is
  Thome's generic value. Cooper itself (pure, ×1.5) is the original model's choice; a flow-boiling
  plate correlation (e.g. Amalfi 2016 part 2, Longo) would be a separate step for all fluids.

## `feature/blend-optimal-flow` (5h, 2026-11-20)
`examples/optimalflow_components.jl`: `refrigerant_design(r; condenser)` gives `(hei, Vref, Tc)`.
Pure fluids: the R290 design of the example. Blend: the same machine size (nominal two-phase duty
`DESIGN.Qnom` at the design dew temperature, same exchanger, brine, borehole), liquid at the
condenser bubble point. `condenser_bubble_T(r, condenser)`: the condenser is fixed at 40 °C as
the bubble point (`:bubble`), the mean of bubble and dew (`:midpoint`, default) or the dew point
(`:dew`); R454C condenser glide 6.7 K → bubble 40.0 / 36.6 / 33.05 °C, `Vref` 2.29 / 2.20 / 2.11 l/s
(R290: 2.17). `design` is threaded through `heatpump`, `postprocess`, `study`, `study_tb`;
`evaluate`/`performance` default to `condenser_bubble_T(r)` (consistent with the default design).
`report_refrigerants_tb(pairs...)` prints the optima side by side.

COP1 optimum (valid points), R454C (Clapeyron, Δp, glide, Thome–Shakir) vs R290:

| Tb | R290 Vf* / COP1* | R454C bubble | R454C midpoint | R454C dew |
|---|---|---|---|---|
| 9 °C | 1.082 / 4.287 | 1.087 / 3.679 | 1.083 / 3.975 (−7.3 %) | 1.079 / 4.331 |
| 5 °C | 1.187 / 3.860 | 0.677 / 3.364 | 0.666 / 3.616 (−6.3 %) | 0.655 / 3.915 |
| 0 °C | 0.664 / 3.505 | 0.588 / 3.092 | 0.578 / 3.305 (−5.7 %) | 0.569 / 3.555 |
| −5 °C | 0.562 / 3.200 | 0.504 / 2.852 | 0.496 / 3.033 (−5.2 %) | 0.488 / 3.244 |

- The COP comparison is set by the condenser convention: R454C −14…−11 % (bubble), −7…−5 %
  (midpoint), +1…+1.4 % (dew). The evaporator side (5e–5g) moves Te by < 0.1 K between them. Only a
  condenser on the water side (step 9) decides it.
- Independent of the convention: on the laminar branch the optimal brine flow of R454C is
  8–13 % lower (0.58 vs 0.66 × design at 0 °C); the laminar maximum takes over at 5 °C (R290: 4 °C;
  6 °C with `:dew`); the dew temperature is 0.6–1.1 K higher (the glide follows the brine); Q2 within
  ±2 % (same nominal duty).
- Cost: R454C `study_tb` 116 s first call (70 s compilation), R290 11 s.

## Step 9: condenser and closed cycle (plan, 2026-11-20)
Decisions (user, 2026-11-20):
- Refrigerant-side condensation: Longo 2010 (Int. J. Refrig. 33, 944; `assets/docs/`), R290/R600a/
  R1270 in a BPHE (65°, b = 2 mm, the plate of `LONGO_FITS`; the condensation Δp fit ζ = 1900 is
  already there). Two regimes, transition at Re_eq ≈ 1600–1700 (G ≈ 15–18 kg/(m² s)): Nusselt film
  condensation × Φ (gravity controlled; explicit in the heat flux, h ∝ q^−1/3; 14.8 % mean
  deviation) and Akers × Φ (forced convection, local in x; 21 %). Joined by Longo's criterion (Re_eq
  at the mean quality, C¹ blend 1500–1800; a smooth maximum was tried and rejected, see 9b). Our G
  (3–13) is in the gravity regime. Blends: Silver–Bell–Ghaly
  (1/h = 1/h_film + Z_g/h_g, Z_g = x cp_g dT/dh).
- Zones: desuperheating + condensation, saturated liquid at the outlet (as the current cycle);
  subcooling later with zone switching (6b).
- Closed cycle: the condenser is a component, the condensing pressure an unknown set by the water
  side, `hei` from the condenser outlet. Expansion valve: isenthalpic, superheat set by `ΔTsup`
  (as now). Compressor: fixed displacement and isentropic efficiency (as now); a better compressor
  model is of interest, later: volumetric efficiency (mass flow below ρ_suc × displacement), and
  for speed-modulating compressors the inverter efficiency (user, 2026-11-20).
- Water side: floor heating 30 → 35 °C at design (for now); Wanniarachchi. Geometry: the plate
  type of the evaporator, area from a condenser analogue of `EvaporatorDesign`.
Tools checked: saturated-liquid ρ, h available; μ_L, λ_L, cp_L work (CoolProp for pure fluids,
exact; EntropyScaling for blends) and enter the interface in 9a. Desuperheating: the vapour
correlation of the evaporator superheat zone; the spline covers 40 K of superheat (discharge
25–35 K above condensation; configurable).
Found in 9a: EntropyScaling transport (blends: `μ_pT`, `μ_dew`, `μ_bubble`, …) infers `Any`
(`_transport` passes EntropyScaling's result through without a barrier). An assertion as in
`T_ph` would fix it, and may cut the 70–85 s first-call compile of a blend solve: separate branch
(`perf/entropyscaling-barrier`), to measure.

## `feature/condensation-htc` (9b, 2026-11-20)
`src/condensation.jl`: `nusselt_film_htc` (written with the heat flux: `h = [0.943⁴ λ³ρ²gΔh_lv/(μ L q)]^⅓`),
`akers_htc` (mean over the quality in closed form: Re_eq linear in x), `reynolds_equivalent`,
`condensation_htc(Longo2010(), r, phx, m, p, x_in, x_out, q; L)` → `(; h, gravity, forced, Re_eq)`.
h and q refer to the actual area `A` (as the evaporator); Longo's projected-area values are Φ × h,
Φ × q (so Φ drops out of his formulas here). `d_h = 2b` as Longo. Blends: Silver–Bell–Ghaly with
the vapour alone (Wanniarachchi) at the mean quality.

Check against Longo's data (his BPHE, x 1 → 0, h × Φ; reference = my reading of his Figs. 3–5):

| fluid | Tsat | G = 6 | G = 10 | G = 15 | G = 20 | G = 28 |
|---|---|---|---|---|---|---|
| R290 | 25 °C | +6 % | −11 % | +42 % | +32 % | +13 % |
| R290 | 40 °C | 0 % | −16 % | +30 % | +21 % | +4 % |
| R600a | 25 °C | −18 % | −31 % | +23 % | +33 % | +29 % |
| R1270 | 25 °C | +15 % | −3 % | +35 % | +33 % | +19 % |

- Gravity regime (G ≤ 10, Nusselt): within Longo's 14.8 % mean deviation for R290 and R1270, R600a
  −20…−30 % (the data are flat in G, Nusselt falls with q ∝ G). Forced (G ≥ 20, Akers): +4…+33 %
  (Longo: 21 %, Akers over-predicts). Just above the transition (G 15–20) Akers jumps while the
  data rise gradually: +16…+42 %.
- First version: the smooth maximum (p-norm, n = 4) of the two: +22…+41 % at G = 6–15 (adds them
  where they coincide; takes Akers below the transition). Replaced by Longo's Re_eq criterion.
- Our condenser (the evaporator's mass flow, G ≈ 3–13) is in the Nusselt regime. If the transition
  matters (high compressor speed): Longo's J_H(Re_eq) curve (his Fig. 6, read off the figure).

## `feature/condenser` (9c, 2026-11-20)
Done:
- `src/components/condenser.jl`: `Condenser(; refrigerant, secondaryfluid, plateheatexchanger, Vs,
  Qscale, condensation = Longo2010())`. Ports `Tw_in`, `Tw_out`, `m`, `h_in` (refrigerant mass flow
  and inlet enthalpy: from the compressor in 9d; fixed nodes standalone). Unknowns `pc` (LogBox),
  `Qd`, `Qc`, `xd`, `Tw_m`. Six residuals: refrigerant and water balance and counter-flow ε-NTU per
  zone (`effectiveness_counterflow`; desuperheat with φ = C_w/C_vapour, condensation with φ for a
  blend's glide). U: Longo condensation (over the zone length, q = Qc/A_zone floored at 1e-3 Qscale)
  ‖ water (Wanniarachchi); desuperheat: vapour ‖ water (Wanniarachchi). `vapour_T_ph` (Newton on
  h_pT, no flash), `condenser_zones`, `validity` (pinches at both ends and at the boundary),
  `condenser_design(Q, Tc, Tw_in, Tw_out, water; U)`. Zones inferred concretely (spline, Clapeyron).
- `test/condenser.jl` (12 tests, spline R290, < 1 s after compilation): converges at the design
  point, energy balances, Td − Tw_m = (Td − Tw_in) e^−NTU, validity. Full suite passes (247 s, fresh session).
- R290 design point (discharge from Te 0 °C, ΔTsup 3.5 K, ηis 0.7; Q1 7641 W; A 0.530 m², water
  0.368 l/s, 30 → 35 °C): Td 41.38 °C (sized for 40 at U 2000; actual U 1724), Tw_out 34.94 °C,
  T_dis 58.4 °C, xd 0.184, Qd 836 W (11 %); condensation h_ref 2044, U 1724; desuperheat h_ref 669
  (vapour side limits), U 632.
- Note: G = 21 kg/(m² s) in this condenser (smaller area than the evaporator: fewer channels), i.e.
  in Longo's transition/forced region where Akers over-predicts (~ +13 % at G = 21 vs his curve).
  The J_H(Re_eq) fit of his Fig. 6 would fix it if needed.
- `examples/condenser.jl` (written, first run was compiling at handoff): `report_condenser([R290,
  R454C])` (R454C in the R290-sized condenser at its own design discharge: where bubble, dew and
  mean temperature fall against the 30 → 35 °C water, vs the 5h conventions) and `water_sweep`.
  Results (first run 57 s, sweep 6 s): R290-sized condenser (A 0.528 m², water 0.366 l/s):
  | | pc | T_bubble | T_dew | mean | Tdis | Q | h_ref cond. | U cond. | G |
  |---|---|---|---|---|---|---|---|---|---|
  | R290 | 14.14 bar | 41.40 | 41.40 | 41.40 °C | 58.5 °C | 7521 W | 2041 | 1721 | 20.9 |
  | R454C | 17.07 bar | 39.79 | 46.45 | 43.12 °C | 65.1 °C | 7621 W | 1556 | 1363 | 41.9 |
  The water side puts R454C at bubble ≈ 40 °C: the `:bubble` convention of 5h (the least
  favourable, COP −11…−14 % vs R290), not the midpoint: a 6.7 K glide against a 5 K water rise
  does not match, and its condensation coefficient is lower (twice the mass flux, lower latent heat,
  Silver–Bell–Ghaly). `water_sweep` (Tw_in 25 → 40 °C): T_bubble − Tw_out ≈ 4.6–4.9 K throughout,
  xd 0.155–0.167. To be confirmed in the closed cycle (9d).

Next: 9d (closed cycle: evaporator +
compressor link + condenser + borehole; `hei` from the condenser outlet, pc from the water side;
node scaling for `m`, `h_in` ports, now `Free()`); then `perf/entropyscaling-barrier`.

## `fix/borehole-groundwater` (B13, 2026-11-20)
The study borehole (`examples/optimalflow_components.jl`) had three geometry errors: `rb = 0.115`
(the 115 mm diameter as the radius: a 230 mm borehole), `rpi = 0.04 (1 − 1/17)/2` (SDR 17 wall halved:
ID 37.6 instead of 35.3 mm) and no `rpo` (struct default 0.0223, a 44.6 mm OD). Found from the
effective borehole resistance, 0.193 m K/W (user: far too large). Now `borehole(; Db = 0.115,
Dpo = 0.040, SDR = 17, λfill = 0.57, H = 200., gap = 0.0025)`: the Swedish reference, 115 mm
groundwater-filled (user, 2026-11-20; stagnant water, conduction only), PE 40 × 2.4, legs 2.5 mm
from the wall (±35 mm). `ORIGINAL_BOREHOLE` keeps the old geometry for `original()`/`compare`.
Naming (user): `Tb` borehole wall, `Tg` undisturbed ground (as `InfiniteLineSource`); the node
`T_ground` of examples, tests and docstrings is now `Tb`. `season_ils` takes `rb` from `BOREHOLE`:
the ILS radius item of 8b is fixed with it.

`study_tb(R290)`, optimum of COP1 (old geometry → reference borehole):

| Tb [°C] | Vf* | Vs* [l/s] | COP1* | Te [°C] |
|---|---|---|---|---|
| 9 | 1.082 → 1.008 | 0.531 → 0.495 | 4.287 → 4.221 | 0.32 → −0.28 |
| 5 | 1.187 → 0.698 (laminar) | 0.582 → 0.343 | 3.860 → 3.823 | −3.39 → −5.41 |
| 0 | 0.664 → 0.600 | 0.326 → 0.294 | 3.505 → 3.477 | −9.37 → −9.69 |
| −5 | 0.562 → 0.508 | 0.276 → 0.249 | 3.200 → 3.178 | −13.79 → −14.10 |

- COP1 −0.7…−1.5 %, optimal flow −7…−10 %; the laminar optimum takes over at 5 °C (was 4 °C).
- The corrections cancel only partly: the smaller borehole lowers the filling resistance, but
  stagnant water (0.57) conducts less than the grout (2), and the smaller ID raises the pump power
  (Re +7 % at the same flow helps the heat transfer). Natural convection in the groundwater would
  lower Rb: a candidate for step 10 (borehole sizing).

## `feature/cycle` (9d, 2026-11-20)
Closed cycle as one `ComponentSystem` (design agreed with the user, 2026-11-20): links are ports
with residuals in the component that computes them; the isenthalpic valve is a shared node.
- `src/components/cycle.jl`: `CyclePorts(r)` (transforms of the refrigerant-loop ports, the same in
  every component of a refrigerant: pressure `LogBox` over `pressure_bounds`, enthalpy
  `Linear(h_bubble, Δh_lv)` at 0 °C, mass flow `Above(0, 1)` (log scale); residual scales);
  `Compressor(; refrigerant, ηis, ξ, Δp_suction)` (ports `p_suc`, `T_suc`, `m`, `pc`, `h_dis`; one
  residual), `compression_state` (property interface, AD-able; spline: `vapour_h_ps`, Newton on
  `s_pT`), `compressor_power(c::Compressor, p)`.
- `Evaporator(…; hei = nothing, hei_nominal)`: ports `hei` (in), `p_suc`, `T_suc`, `m` (out, three
  residuals). Dispatch on the `cycleports` field: a method on `Evaporator{…, Nothing}` was not taken
  as more specific than `ports(::Evaporator)` (constrained type variable `H <: Union{Nothing, T}`).
- `Condenser`: `pc` is now a port (was an internal unknown), new port `h_out` (`h_bubble(pc)`).
- `src/components/heatpump.jl`: `heatpump_cycle(; evaporator, compressor, condenser, borehole,
  Tb, Tw_in)` (nodes `T_cold`, `T_warm`, `Tb`, `p_suc`, `T_suc`, `m`, `pc`, `h_dis`,
  `h_liq`, `Tw_in`, `Tw_out`; 19 unknowns), `heatpump_guess(sys; Te, Tc, T_cold, T_warm, Tw_out)`.
- `test/cycle.jl` (16 tests, spline R290, `newton_solve`): energy balance to 1e-10, W and Q1 equal the
  open-cycle post-processing (`compressor_condenser_power`, CoolProp compression) within 1e-7.
- R290 spline, old study borehole (before B13), Tb 8 °C, water 30 °C in: Te −1.37 °C, condensation 41.1 °C, Tdis 59.7 °C, water out
  34.80 °C, Q2 5703 W, W 1753 W, Q1 7334 W, COP1 (no pumps) 4.18. 6 Newton steps from the guess;
  residual 19 µs, second solve 5 ms; `residual!` inferred, JET clean except a pre-existing runtime
  dispatch in `uniform_Tb_coeffs` (keyword call of `h_circularpipe` with an abstract `transition`):
  separate fix.
- `heatpump_guess` first call took 564 s (Clapeyron R290): `initial_guess` inferred `guess` on
  `Any` with four component types; fixed in B12 (#68), now 0.3 s; first closed-cycle solve 19 s.

### 9d handoff (2026-11-21)
State: `feature/cycle` pushed (not a PR). It contains the 9d work and merges of the open PRs #70 (B14)
and #71 (B15); after they are merged into main, merge main into it.
- Closed cycle works for R290 and R454C (`cycle_newton` in `examples/cycle.jl`: plain Newton, fixed
  ForwardDiff tag; R454C 5 iterations, 77 s first call incl. compilation). `cycle_point` R454C 0.07 s.
- R290 results (reference borehole, water 30 °C in, design brine flow), closed vs open (Tc = 40 °C):
  | Tb | Te | T_cond | Tdis | Tw_out | Q1 | W | COP1 closed | open |
  |---|---|---|---|---|---|---|---|---|
  | 8 | −1.25 | 41.20 | 59.8 | 34.83 | 7356 | 1757 | 4.006 | 4.110 (+2.6 %) |
  | 0 | −9.05 | 39.49 | 61.5 | 33.93 | 5976 | 1645 | 3.452 | 3.418 (−1.0 %) |
  | −5 | −13.20 | 39.75 | 64.0 | 33.48 | 5304 | 1601 | 3.093 | 3.079 (−0.5 %) |
  To check: T_cond rises from 0 to −5 °C while Q1 falls (Longo gravity/forced transition at lower G?).
- Resolved (2026-11-21): `compare_cycle(r454c)` hung in inference for two reasons. (1) B16 (#72):
  the closed-cycle system type was abstract when built inside a function (node transforms in a
  `Vector`), so `set_fixed`, `cycle_newton` and `cycle_point` were inferred on it; fixed in
  `ComponentSystem` (`@constprop :aggressive`; on Julia 1.10 constant propagation still fails, so
  `heatpump_cycle` passes its transforms with `_with_nodetransforms`), locked by `@inferred
  heatpump_cycle` in `test/cycle.jl` (checked on 1.10 and 1.13). (2) `open_point` passed `sol.u` of `solve(NonlinearProblem…)` (not inferred) to
  `evaluate`/`performance`: inference of `open_point(R454C)` > 13 min, 4.8 s with a
  `convert(Vector{Float64}, sol.u)::Vector{Float64}` barrier (as the extension's `_solve`).
  `refrigerant_design` was fine. The 30-min `solve` of the blend closed cycle (reason for
  `cycle_newton`) was B16 too: NonlinearSolve works now, `cycle_newton` replaced by `cycle_solve`
  (`feature/cycle-nonlinearsolve`, below).
- Results with `Longo2010` (superseded: redone with `LongoJH` in `feature/cycle-optimal-flow`, below)
  (`compare_cycle`, R290 31 s, R454C 135 s incl. compilation; open cycle COP1 and Δ vs closed):
  | | Tb | Te | T_bub | T_dew | Tdis | Tw_out | Q1 | W | COP1 closed | bubble | midpoint | dew |
  |---|---|---|---|---|---|---|---|---|---|---|---|---|
  | R290 | 8 | −1.25 | 41.20 | 41.20 | 59.8 | 34.83 | 7356 | 1757 | 4.006 | | 4.110 (+2.6 %) | |
  | R290 | 0 | −9.05 | 39.49 | 39.49 | 61.5 | 33.93 | 5976 | 1645 | 3.452 | | 3.418 (−1.0 %) | |
  | R290 | −5 | −13.20 | 39.75 | 39.75 | 64.0 | 33.48 | 5304 | 1601 | 3.093 | | 3.079 (−0.5 %) | |
  | R454C | 8 | −0.40 | 39.84 | 46.50 | 67.3 | 35.04 | 7671 | 2064 | 3.579 | 3.547 (−0.9 %) | 3.823 (+6.8 %) | 4.151 (+16.0 %) |
  | R454C | 0 | −8.18 | 37.77 | 44.52 | 68.6 | 34.02 | 6114 | 1861 | 3.142 | 3.011 (−4.2 %) | 3.209 (+2.1 %) | 3.439 (+9.4 %) |
  | R454C | −5 | −12.42 | 36.76 | 43.55 | 69.6 | 33.53 | 5371 | 1742 | 2.895 | 2.741 (−5.3 %) | 2.902 (+0.3 %) | 3.088 (+6.7 %) |
  Open-cycle Tc: bubble 40.00, midpoint 36.60, dew 33.05 °C. Closed cycle R454C vs R290: COP1
  −10.7 / −9.0 / −6.4 %, Q1 +4.3 / +2.3 / +1.3 % (Tb 8 / 0 / −5 °C).
  - With the water side, R454C condenses with bubble 37–40 °C, dew 44–46 °C. No fixed convention
    fits the whole range: bubble is closest at 8 °C (−0.9 %) and drifts to −5.3 % at −5 °C, midpoint
    goes from +6.8 % to +0.3 %, dew overestimates throughout (+7 to +16 %). The open-study
    blend comparison (5h, midpoint) favoured R454C by up to 7 % at warm ground; in the closed cycle
    R454C is 6–11 % below R290 in COP1.
  - Still to check: T_cond (R290) rises from 0 to −5 °C while Q1 falls (also the R454C bubble from
    0 to −5 °C falls only 1 K): Longo gravity/forced transition at lower G?
- Lessons (inference with 4 components / blends): B12, B14, B15, B16 were all "abstract type reaches
  Clapeyron mixture code" (minutes to hours of compilation, looks like a hang). Before a long run,
  check the entry points with `Base.return_types`/`@inferred`; log progress to a file
  (`compare_cycle(r; log = io)`) and follow it with a monitor (never delete a file Julia has open).
  Stopping an MCP call does not stop Julia: `julia_restart` the session (or the process keeps running).
  Open the log in its own call: `open(log) do io … end` around the runs compiles the whole closure
  first, and the log stays empty during compilation (looks like a hang).

## `feature/cycle-nonlinearsolve` (2026-11-21)
NonlinearSolve solves the closed cycle for both refrigerants (`TrustRegion` and `NewtonRaphson`):
the 30-min hang that motivated the plain Newton of `examples/cycle.jl` was B16. `cycle_newton`
replaced by `cycle_solve` (NonlinearSolve, results through barriers: `solve` is inferred as `Any`,
and its `u` passed on would infer the post-processing on it); `compare_cycle` results identical
(R290 29 s, R454C 141 s, fresh session, compilation included).

Cost of the three systems (`examples/system_timing.jl`; Tb −5 °C, design brine flow, standalone
evaporator at the warm brine of the evaporator + borehole solution; Clapeyron properties,
`TrustRegion` from the example guesses, Julia 1.13, Apple silicon). First call in this order, in a
fresh session per refrigerant: each row includes only the compilation not done by the rows above.
| | system | n | its | first call (s) | residual | warm solve |
|---|---|---|---|---|---|---|
| R290 | evaporator | 7 | 11 | 7.9 | 26 µs | 3.2 ms |
| R290 | evaporator + borehole | 8 | 6 | 3.5 | 26 µs | 3.1 ms |
| R290 | closed cycle | 19 | 8 | 11.8 | 146 µs | 24 ms |
| R290 | closed cycle, `NewtonRaphson` | 19 | 8 | 8.0 | 144 µs | 24 ms |
| R454C | evaporator | 7 | 17 | 40.6 | 1.56 ms | 238 ms |
| R454C | evaporator + borehole | 8 | 7 | 10.4 | 1.58 ms | 154 ms |
| R454C | closed cycle | 19 | 8 | 39.2 | 3.97 ms | 674 ms |
| R454C | closed cycle, `NewtonRaphson` | 19 | 7 | 31.0 | 4.12 ms | 569 ms |
- Closed cycle vs the study's evaporator + borehole: residual ×5.7 (R290) / ×2.5 (R454C), warm
  solve ×8 / ×4.4 (19 unknowns instead of 8: compressor and condenser).
- The blend costs ×60 (evaporator) / ×27 (cycle) per residual (Clapeyron mixture properties): it
  dominates. A closed-cycle optimal-flow grid (39 flows × 15 Tb, warm starts) ≈ 15 s for R290,
  ≈ 7 min for R454C.
- From the evaporator guess at Tb −5 °C `NewtonRaphson` diverged (42 iterations), `TrustRegion`
  converged: keep `TrustRegion` as the default.

## `feature/longo-transition` (9e, 2026-11-21)
Found in the closed-cycle optimal-flow study: the condenser runs at G ≈ 13–15.5 kg/(m² s), Re_eq
1580–1840 (not G 3–13 as assumed in 9b), inside the 1500–1800 blend of `Longo2010` (Nusselt ≈ 1000,
Akers ≈ 1800 W/(m² K) there). At Tb −5 °C, −4 % of refrigerant mass flow → h −20 % → condensing
temperature rising as Q1 falls (the 9d puzzle) and a closed-cycle optimal flow rising again below
Tb −2 °C (0.54 → 0.60 × design; with Akers only it keeps falling, 0.53 → 0.48).
- `LongoJH` (user decision, 2026-11-21): Longo's heat transfer factor J_H = Nu/Pr_l^⅓ vs Re_eq at the
  mean quality, one curve for R600a, R290, R1270 (and his HFC data): not specific to R290, but to
  his plate (65°, b = 2 mm) and Re_eq ≈ 700–3500. No equation in the paper: read off Fig. 6 by a
  pixel trace (axes from the gridlines; columns where the fitted line is clear of markers): plateau
  55.8 (Re_eq 1000–1600), 76.9 at 3000, 82.2 at 3400, transition line at 1648. Power law through the
  two upper anchors: exponent 0.535, meets the plateau at 1648. Longo's text says 0.3–0.4, but his
  h ∝ G^0.65–0.7 above the transition (Fig. 4) supports the trace. C¹ fillet in log-log over
  ±0.1 in ln Re_eq (≤ 1.3 %). h per actual area = J λ Pr^⅓ / (2b Φ), Φ = 1.24 (his plate).
- Longo's BPHE, R290 30 °C (Φ h, W/(m² K); Fig. 4 data ≈ 1750 to G 15, ≈ 2000 at 18–20, ≈ 2300 at
  24, 2600–2700 at 28):
  | G | 6 | 10 | 15 | 18 | 20 | 24 | 28 |
  |---|---|---|---|---|---|---|---|
  | `LongoJH` | 1799 | 1799 | 1889 | 2082 | 2203 | 2428 | 2637 |
  | `Longo2010` | 1814 | 1530 | 2407 | 2558 | 2649 | 2815 | 2964 |
- h no longer depends on q or the plate length (Nusselt did: h ∝ (L q)^−⅓, low on our 0.5 m plate).
- `test/cycle.jl`: condensing temperature 42.9 °C (bound 316 → 318 K). The 9d results (closed vs
  open cycle) were computed with `Longo2010`: to be redone (`feature/cycle-optimal-flow`).

## `feature/cycle-optimal-flow` (9f, 2026-11-21)
`examples/cycle_optimal_flow.jl`: `study_tb` redone on the closed cycle (`study_cycle_tb`: same grids
`FLOWS` × `TBS`, same machine `refrigerant_design(r)`, continuation in Tb then in the flow;
`optimum` and `report_tb` reused), `compare_optimal_flow(closed, open)`. Water in 30 °C, fixed water
flow; COP1 = Q1/(W + Ppump), brine pumps only. Condensation `LongoJH` (9e). Cost: R290 27 s,
R454C 289 s (open study: 7 s; R454C 63 s midpoint, 44 s bubble).

R290 (closed vs open, Tc 40 °C):
| Tb | Vf* closed | COP1* closed | Vf* open | COP1* open | ΔCOP1 open vs closed |
|---|---|---|---|---|---|
| 9 | 0.975 | 3.979 | 1.008 | 4.221 | +6.1 % |
| 7 | 0.689 | 3.818 | 1.055 | 4.006 | +4.9 % |
| 5 | 0.652 | 3.700 | 0.698 | 3.823 | +3.3 % |
| 0 | 0.562 | 3.426 | 0.600 | 3.477 | +1.5 % |
| −5 | 0.466 | 3.187 | 0.508 | 3.178 | −0.3 % |
R454C (closed; open with the midpoint / bubble convention):
| Tb | Vf* closed | COP1* closed | Vf* mid | ΔCOP1 mid | Vf* bubble | ΔCOP1 bubble |
|---|---|---|---|---|---|---|
| 9 | 0.968 | 3.579 | 1.011 | +9.6 % | 1.015 | +1.5 % |
| 8 | 0.610 | 3.515 | 1.034 | +8.8 % | 1.038 | +1.0 % |
| 5 | 0.565 | 3.373 | 0.607 | +6.4 % | 0.617 | −1.0 % |
| 0 | 0.493 | 3.153 | 0.526 | +4.1 % | 0.535 | −2.5 % |
| −5 | 0.423 | 2.950 | 0.452 | +2.3 % | 0.459 | −3.8 % |
- Optimal flow: the same two optima as the open study (turbulent ≈ 1.0 × design at warm ground,
  laminar 0.4–0.7 below), but in the closed cycle the laminar one takes over 2 K earlier (R290 at
  7 °C vs 5 °C; R454C at 8 °C vs 6 °C), and in the laminar range the closed optimum is 0.03–0.05 ×
  design lower (6–9 %). Running the closed cycle at the open optimum costs ≤ 0.15 % COP1 (≤ 0.65 %
  at the Tb where the two optima swap): the open study's optimal flow stands.
- COP level: the open cycle's error depends on Tb (fixed Tc = 40 °C against a condensing
  temperature that falls with Q1): R290 +6 % at 9 °C to −0.3 % at −5 °C. For R454C midpoint
  overestimates throughout (+2…+10 %), bubble goes from +1.5 % to −3.8 %.
- R454C vs R290, closed cycle at each optimum: COP1* −10.0 % (9 °C) to −7.4 % (−5 °C).
- Before 9e (`Longo2010`), the closed optimum rose again below Tb −2 °C (R290 0.54 → 0.60): the
  transition jump of the condensation model; with `LongoJH` it falls smoothly (0.545 → 0.466).
- `compare_cycle` with `LongoJH` (replaces the 9d table; design flow): R290 Tb 8 / 0 / −5 °C:
  T_cond 42.48 / 40.93 / 40.08 °C (now falls with Q1: 9d puzzle resolved), COP1 3.898 / 3.361 /
  3.075, open midpoint +5.4 / +1.7 / +0.1 %. R454C: bubble 40.76 / 38.95 / 38.04, dew 47.37 / 45.64
  / 44.77 °C, COP1 3.514 / 3.078 / 2.835; open bubble +0.9 / −2.1 / −3.3 %, midpoint +8.8 / +4.3 /
  +2.4 %, dew +18.1 / +11.7 / +8.9 %. R454C / R290 COP1 −9.8 / −8.4 / −7.8 %, Q1 +4.3 / +2.2 / +0.9 %.
- Assumptions to revisit: water in fixed at 30 °C (a heating curve would lower it in mild weather,
  when the ground is warm), fixed compressor speed and isentropic efficiency.

## `feature/model-sizing` (9i, 2026-12-03)
`examples/sizing.jl`: each exchanger gets the smallest number of plates (0.5 × 0.15 m, ϕ 1.189,
`study_plates(np)`: A = (np − 2) L W ϕ) for which the solved component reaches the target pinch (the
minimum temperature difference along `evaporator_profiles` / `condenser_profiles`) at the design
point: 1.5 K in the evaporator (standalone, R290, brine in `DESIGN.Thh`, `DESIGN.Vs`), 2 K in the
condenser (compressor + condenser at the design suction state, water 30 → 35 °C, water flow from a
fixed point on Q1). Results stored as constants (`EVAPORATOR_PLATES`, `CONDENSER_PLATES`,
`CONDENSER_VS`, `CONDENSER_Q1`), so including the examples solves nothing; `check_sizing()` re-derives
them. `cycle_system(...; evaporator_phx)` takes another evaporator for plate sweeps.
Why: the areas came from A = Q/(U ΔT_lm) with an assumed U = 2000 W/(m² K); the model reaches less
(condenser UA 58 % of the assumed one, desuperheating ignored), so the approaches were larger than
intended (condenser 7.6 K at the dew point).

| | before | now | at the design point |
|---|---|---|---|
| evaporator | 14 plates, 1.10 m² | 21 plates, 1.694 m² | pinch 1.45 K, Te −0.60 °C, Qe 5803 W |
| condenser | 8 plates, 0.53 m² | 26 plates, 2.140 m² | pinch 1.92 K (dew point), T_dew 36.41 °C, Q1 7711 W (Qd 799 W) |

Studies redone with the new sizes (they replace the 9f numbers):
- R290 closed-cycle optimum COP1* 4.646 (Tb 9 °C) … 3.560 (−5 °C); the open study (Tc 40 °C) now
  underestimates it by 8.2–10.0 % (the condensing temperature is 34–36 °C, not 40).
- Optimal flow closed − open −0.010…−0.029 × design; the laminar optimum takes over at 6 °C
  (open: 5 °C); running the closed cycle at the open optimum costs ≤ 0.52 % COP1.
- R454C COP1* 4.213 … 3.330; open midpoint −5.6…−8.3 %, bubble −12.6…−13.8 %; R454C / R290
  −9.3 … −6.5 %.
- `compare_cycle` (design flow, Tb 8 / 0 / −5 °C): R290 T_cond 36.21 / 34.97 / 34.38 °C, COP1 4.531 /
  3.806 / 3.432, open midpoint −8.4 / −9.4 / −9.5 %. R454C T_bubble 33.75 / 32.38 / 31.78, T_dew
  40.67 / 39.36 / 38.78 °C, COP1 4.115 / 3.500 / 3.171; the dew convention is now the closest open
  one (+2.2 / −1.0 / −2.1 %).

Pinches in the closed cycle (design flow, Tb 8 / 0 / −5 °C): R290 evaporator 1.53 / 1.00 / 0.77 K
(superheat end), condenser 1.87 / 1.51 / 1.34 K (dew point); R454C evaporator 0.40 / 0.14 / 0.07 K
(superheat end), condenser 3.75 / 2.38 / 1.78 K (liquid outlet).

Evaporator, R290 vs R454C (same 21 plates and brine flow; Tb 8 / 0 °C):
| | superheat zone, % of area | approach cold end | at the dew point | warm end |
|---|---|---|---|---|
| R290 | 11 / 13 | 1.87 / 2.02 K | 4.96 / 4.45 K | 1.53 / 1.00 K |
| R454C | 25 / 33 | 6.37 / 6.70 K | 3.83 / 3.58 K | 0.40 / 0.14 K |
The small approach of R454C at the outlet is not a better evaporator: its evaporating glide
(≈ 5.6 K) exceeds the brine drop (3 K), the profiles diverge towards the refrigerant inlet, and the
outlet is pinned by dew point + ΔTsup, with the superheat zone taking a quarter to a third of the
area. Sizing R454C to the same 1.5 K pinch would give it fewer plates.

Evaporator plate sweep (R290 closed cycle, design flow): Tb 0 °C, 21 → 41 plates Te −8.97 → −8.46 °C,
COP1 3.806 → 3.849 (+1.1 %), 101 plates −8.11 °C, 3.880 (+1.9 %, superheat end pinched); Tb −5 °C
+1.1 % at 41 plates, ≤ +1.5 %. About +2 % COP1 per K of Te; capped by the 3.5 K superheat.

Borehole (R290, design flow; stagnant-water filling): Tb − T_out 4.27 / 4.47 / 3.88 K at Tb 8 / 0 /
−5 °C, q' 30 / 23 / 20 W/m, Rb* 0.19 / 0.24 / 0.24 m K/W (Re 2971 / 1905 / 1455). Parts at Tb 8 °C:
filling 0.106, pipe walls 0.024, convection 0.049 (0.108 at 0 °C, laminar; 0.005 at 2 × design
flow). With λ_fill = 2 (an effective value with convection) Rb* ≈ 0.11. At Tb ≤ 0 °C the water in
the hole would freeze (ice λ ≈ 2.2). See Next steps (2026-12-03).

## `feature/grouted-borehole` (10a, 2026-12-03)
User decision (2026-12-03): the study borehole is grouted, λ = 1.5 W/(m K), 2.0 as a sensitivity
(`λFILL_SENSITIVITY`); stagnant water (`λWATER_STAGNANT` = 0.57) kept for comparison. Same geometry
(115 mm, PE 40 × 2.4, legs at ±35 mm). `borehole_resistance_matrix(bh, λ)` (src/borehole.jl,
extracted from `uniform_Tb_coeffs`): line-source leg-to-wall resistances. `cycle_system` and
`study_cycle_tb` take `bh`; `cycle_row` records `Rbstar` and the borehole outlet `Tb_out`.

Check against pygfunction 2.x (`pipes.SingleUTube`, ground λ 3, test in `test/borehole.jl`): our
resistances equal its line source (J = 0) to 1e-6; against the multipole (J = 3), local Rb and
Rb* (m cp = 1900 W/K) differ by +3.2 / −0.8 / −1.5 % for grout 1.5 (fluid-side 0 / 0.098 / 0.216
m K/W per leg), +1.5 / −1.1 / −1.3 % for grout 2.0, and +15 / +4.3 / +0.2 % for stagnant water. The
line source is adequate for grout; for water it overestimates Rb at turbulent flow.

Closed-cycle optimal flow, R290 (`study_cycle_tb`, design flow columns at Vf = 1):
| Tb | grout 1.5: Vf* | COP1* | Rb* at Vf* | Tb − T_out design | grout 2.0: COP1* | water: Vf* | COP1* | Tb − T_out design |
|---|---|---|---|---|---|---|---|---|
| 9 | 0.964 | 4.877 | 0.114 | 1.82 K | 4.915 | 1.002 | 4.646 | 4.06 K |
| 8 | 0.986 | 4.755 | 0.111 | 1.97 K | 4.791 | 1.025 | 4.533 | 4.27 K |
| 5 | 1.061 | 4.399 | 0.131 | 2.85 K | 4.432 | 0.667 | 4.251 | 4.99 K |
| 4 | 0.702 | 4.302 | 0.183 | 3.20 K | 4.323 | 0.649 | 4.174 | 4.97 K |
| 0 | 0.622 | 3.985 | 0.187 | 3.14 K | 4.002 | 0.576 | 3.884 | 4.47 K |
| −5 | 0.528 | 3.636 | 0.190 | 2.73 K | 3.648 | 0.491 | 3.560 | 3.88 K |
- Grout 1.5 vs stagnant water: COP1* +5.0 % (9 °C) … +2.1 % (−5 °C); the gap Tb − T_out at the
  design flow falls from 3.9–5.0 K to 1.8–3.4 K. Grout 2.0 adds +0.8 … +0.3 %.
- The switch to the laminar optimum moves from 6 °C (water) to 4 °C (grout 1.5 and 2.0); in the
  laminar range the optimum is 0.04 × design higher (0.53–0.70 vs 0.49–0.69).
- In the laminar range Rb* stays ≈ 0.18–0.19 even with grout: the fluid-side resistance (≈ 0.11)
  dominates; the optimum accepts it for the pump power.
- Open study (grout 1.5): optimal flow closed − open −0.011 … −0.028 (−0.40 at 4 °C, where the
  closed cycle has already switched to laminar); running the closed cycle at the open optimum costs
  ≤ 0.06 % COP1 (0.46 % at 4 °C). Open COP1* −7.9 … −10.0 % (Tc 40 °C).
- R454C, grout 1.5: COP1* 4.414 (9 °C) … 3.395 (−5 °C), +4.8 … +2.0 % vs stagnant water; laminar
  from 5 °C; R454C / R290 −9.5 … −6.6 % (water: −9.3 … −6.5 %): the comparison is unchanged.
- Figures regenerated (`examples/figures/cycle/`): brine from the borehole at Tb − 1.97 / 3.14 /
  2.73 K (R290, Tb 8 / 0 / −5 °C, design flow).
Driver pitfall (again): `Dict(λ => study_cycle_tb(r; bh = borehole(λfill = λ)) for λ in fills)` at
top level captures non-const globals: inference on `Any` into Clapeyron, > 30 min. One call per case.

Notes for (A), Spitler, Javed & Ramstad 2016 (Applied Energy 164, 352): Nu = C Ra*^0.25 with the
annulus hydraulic diameter D_H = 4π(rb² − N rpo²)/(2π(rb + N rpo)) as the length scale and the
modified Rayleigh number Ra* = gβq''D_H⁴/(kνα) on the heat flux at the outer pipe wall; C = 0.14
(annulus, Nu_ann = U_ann D_H/(k A_po), 1.3e6 < Ra < 4e7), 0.30 (outer pipe wall, 1.8e6–4.1e7), 0.20
(borehole wall, 5.4e5–2.9e7). Properties at the annulus temperature (film temperatures for the
walls). Measured Rb 0.047–0.098 m K/W; heat extraction near 0 °C (TRT 5, annulus 1.4–2.8 °C):
0.082–0.091, so convection persists below the 4 °C density maximum. Provisional (one borehole;
later work found it inaccurate elsewhere). Freezing below 0 °C not covered.

## `feature/r290-sizing` (10b, 2026-12-03)
`examples/r290_sizing.jl` (renamed `refrigerant_sizing.jl` in 10c): closed-cycle optimum of COP1 (`study_cycle_tb`, grouted borehole λ 1.5,
water flow of the design) at Tb 8 / 0 / −5 °C for R290 with larger exchangers and other superheats.
`cycle_system` and `study_cycle_tb` take `evaporator_phx`, `condenser_phx`, `ΔTsup`;
`study_plates(np; L = 0.5, W = 0.15)` takes the plate size.

Compactness bounds (user decisions, 2026-12-03): brazed plate exchangers are compact, so the
enlargement is bounded by
- refrigerant mass flux per channel G ≥ 5 kg/(m² s) at the design point (`design_mass_flow`, 0.0220
  kg/s): the lower end of the correlations' data (Amalfi 2016 database G 5.5–610; Longo 2023 R290
  boiling 5–17; Longo 2010 condensation 5.3–27.9, J_H curve Re_eq ≈ 700–3500);
- plate length/width ≤ 4.5, the upper end of commercial units (SWEP B10T 289 × 119 mm, Alfa Laval
  CB30 313 × 113, CB110 616 × 191, B26/CB60 class ≈ 527 × 113–119: L/W ≈ 2.4–4.5; pack ≈ 2.2–2.3 mm
  per plate).
G = m/(n_ch W b): a minimum G fixes n_ch W, i.e. at most 30 plates on the 0.15 m plate (29 for equal
channel counts); beyond, area comes only from a longer plate (A ≈ 2ϕ m L/(G_min b)): up to 0.675 m at
L/W = 4.5. A first sweep by plate count only (41 and 61 plates: G 2–3 kg/(m² s), packs up to 150 mm
deep) is discarded.

The study machine is itself at the edge at cold ground (lower mass flow): evaporator G 7.5 / 5.8 /
5.1 at Tb 8 / 0 / −5 °C; the 9i condenser (26 plates) G 6.0 / 4.7 / 4.1, Re_eq 721 / 558 / 487, below
Longo's data at Tb ≤ 0 °C. There the J_H curve is in its gravity plateau (h independent of G), so the
extrapolation is a constant; the report flags G < 5 with `*`.

COP1* change against the study machine (evaporator 21 × 0.5 m, condenser 26 × 0.5 m, 3.5 K; COP1*
4.755 / 3.985 / 3.636; area evaporator + condenser 3.83 m²):
| machine | area [m²] | Tb 8 °C | 0 °C | −5 °C |
|---|---|---|---|---|
| evaporator 29 plates × 0.5 m | 4.55 | +0.76 % | +0.67 % | +0.65 % |
| evaporator 21 × 0.675 m | 4.43 | +0.94 % | +0.86 % | +0.81 % |
| evaporator 29 × 0.675 m | 5.39 | +1.60 % | +1.42 % | +1.35 % |
| condenser 29 × 0.5 m | 4.10 | +0.76 % | +0.50 % | +0.41 % |
| condenser 26 × 0.675 m | 4.58 | +2.27 % | +1.50 % | +1.21 % |
| condenser 29 × 0.675 m | 4.94 | +2.79 % | +1.83 % | +1.48 % |
| both 29 × 0.5 m | 4.82 | +1.54 % | +1.19 % | +1.07 % |
| both 29 × 0.6 m | 5.78 | +3.49 % | +2.60 % | +2.28 % |
| both 29 × 0.675 m (largest within the bounds) | 6.50 | +4.53 % | +3.35 % | +2.91 % |
- A longer plate is worth more than more plates for the same area: it adds area without lowering
  G (h of boiling and condensation fall with G). Condenser 26 × 0.675 m (+0.75 m² of area): +2.3 % at
  8 °C, against +0.8 % for 29 × 0.5 m (+0.27 m²); evaporator 21 × 0.675 vs 29 × 0.5 (similar area):
  +0.9 vs +0.8 %.
- Per m² the condenser is worth more than the evaporator, most at warm ground (high Q1).
- The largest machine within the bounds (both 29 × 0.675 m, 6.50 m²) gives +4.5 / +3.4 / +2.9 %, more
  than the discarded 41 / 41 plates × 0.5 m (6.96 m², +4.2 / +3.1 / +2.7 %) on less area.
- Superheat: 2 K instead of 3.5 K ≤ +0.1 %; 5 K −0.15…−0.46 % on the study machine, and with long
  evaporators at Tb 8 °C the superheat end pinches at the turbulent flows (`validity_issues`), which
  pushes the valid optimum to lower flows (29 × 0.675 m: Vf* 0.71, −0.68 %). A larger evaporator wants
  a smaller superheat (electronic valve).
- The optimal brine flow hardly depends on the exchangers (±0.01 × design).
- Mass flux at cold ground: with 29 plates the evaporator runs at G 4.2 (0 °C) and 3.6 (−5 °C), below
  the data; only the length keeps G (21 × 0.675 m: 5.8 / 5.0).
- Against R454C on the study machine (10a: COP1* 4.311 / 3.696 / 3.395), R290 with both 29 × 0.675 m
  leads by 15 / 11 / 10 %; R454C sized for itself: 10c.
Cost: 27 + 6 + 8 machines × 3 Tb in 60 s after the first call.

## `feature/r454c-sizing` (10c, 2026-12-04)
`examples/refrigerant_sizing.jl` (was `r290_sizing.jl`): any refrigerant on its own machine
(`refrigerant_design`); `design_mass_flow(r)` from the machine's displacement, `max_plates(r)`;
`R454C_MACHINES`; `report_sizing` takes the reference from the rows. Same bounds as 10b (G ≥ 5
kg/(m² s) at the design point, L/W ≤ 4.5). R454C has twice the mass flow of R290 at the design point
(0.0440 vs 0.0220 kg/s: lower latent heat, same 6 kW), so its bound is 59 plates on the 0.15 m plate
(pack ≈ 136 mm) instead of 29. Cost: 14 machines × 3 Tb in ≈ 30 min.

R454C, COP1* (change against its study machine, 21 / 26 plates × 0.5 m, 3.5 K: 4.311 / 3.696 / 3.395):
| machine | area [m²] | ΔTsup | Tb 8 °C | 0 °C | −5 °C |
|---|---|---|---|---|---|
| study | 3.83 | 2.0 | 4.342 (+0.7 %) | 3.708 (+0.3 %) | 3.405 (+0.3 %) |
| evaporator 29 × 0.675 | 5.39 | 3.5 | 4.349 (+0.9 %) | 3.772 (+2.1 %) | 3.461 (+2.0 %) |
| evaporator 59 × 0.675 | 9.00 | 3.5 | 4.409 (+2.3 %)ᵇ | 3.819 (+3.3 %)ᵇ | 3.503 (+3.2 %)ᵇ |
| condenser 29 × 0.675 | 4.94 | 3.5 | 4.497 (+4.3 %) | 3.794 (+2.7 %) | 3.463 (+2.0 %) |
| condenser 59 × 0.675 | 8.56 | 3.5 | 4.659 (+8.1 %) | 3.867 (+4.6 %) | 3.507 (+3.3 %) |
| both 29 × 0.675 | 6.50 | 3.5 | 4.531 (+5.1 %) | 3.880 (+5.0 %) | 3.536 (+4.1 %) |
| both 29 × 0.675 | 6.50 | 2.0 | 4.643 (+7.7 %) | 3.896 (+5.4 %) | 3.549 (+4.5 %) |
| both 41 × 0.675 | 9.39 | 2.0 | 4.787 (+11.0 %) | 3.981 (+7.7 %) | 3.612 (+6.4 %) |
| both 59 × 0.675 | 13.72 | 2.0 | 4.802 (+11.4 %) | 4.048 (+9.5 %)* | 3.660 (+7.8 %)* |
ᵇ optimum at the edge of the valid flows; * G < 5 at that point.
- R454C gains more from area than R290, mostly in the condenser: its glide matches the water's rise,
  so a larger condenser lowers the dew-point pressure a lot (59 × 0.675 m: T_dew 41.1 → 38.1 °C at
  8 °C, against R290's 1 K for 29 × 0.675 m).
- The evaporator is limited by the superheat end at 3.5 K: with larger evaporators the valid optimum
  moves to low flows (Vf* 0.35–0.57, at the edge of the valid range at high flows: superheat pinch),
  so evaporator area alone gives little. A lower superheat lifts the limit: 2 K is worth +2.5 % at
  8 °C on both 29 × 0.675 m (R290: ≤ 0.1 %), and Vf* returns to ≈ 1.0. R454C needs a small superheat
  (electronic valve) to use its evaporator.
- R454C / R290 (COP1*, Tb 8 / 0 / −5 °C):
  | basis | R454C | R290 | R454C / R290 |
  |---|---|---|---|
  | study machine, 3.83 m², 3.5 K (10a) | 4.311 / 3.696 / 3.395 | 4.755 / 3.985 / 3.636 | −9.3 / −7.3 / −6.6 % |
  | both 29 × 0.675 m, 6.50 m², best superheat | 4.643 / 3.896 / 3.549 | 4.970 / 4.119 / 3.741 | −6.6 / −5.4 / −5.1 % |
  | each at its own bound (R454C 59 × 0.675 m, 13.72 m², 2 K; R290 29 × 0.675 m, 6.50 m²) | 4.802 / 4.048 / 3.660 | 4.970 / 4.119 / 3.741 | −3.4 / −1.7 / −2.2 % |
  R290 stays ahead on every basis; the gap narrows from 7–9 % to 5–7 % at equal area, and to 2–3 %
  only with twice R290's area (and below the data range at cold ground).

## `feature/scroll-compressor` (11a, 2026-12-09)
Source: E. Byström, *Kartläggning av kylkompressorer* (KTH bachelor thesis 2018, supervisor J. Claesson; the data from Emerson's Select 8 and Danfoss' Coolselector 2; `assets/docs/`), tabulated
manufacturer data (Danfoss Coolselector, Emerson Select) for R744, R290 and R134a scroll and piston
compressors: overall (electric) isentropic efficiency, volumetric efficiency, discharge temperature
and specific work on a grid of condensing (30–60 °C) × evaporating (−25…10 °C) temperatures, 5 and
10 K superheat. Note: the "isentropic" efficiency of Select 8 for hermetic compressors is the overall
one (electric power), the same quantity as `ηis (1 − ξ)` of the constant model (0.70 × 0.93 = 0.651).

Model (`src/components/cycle.jl`): `CompressorModel` with
- `ConstantEfficiency(ηis; ξ)`: the previous model, no displacement; the evaporator imposes
  `m = ρ_sup Vref` (`ImposedMassFlow`). Results unchanged (closed-cycle test identical).
- `ScrollCompressor(; Vs, rv, α, W0, c_leak, n_leak, ξ)` (Winandy 2002 / Lemort 2009 type):
  isentropic compression to the built-in volume `v_su/rv`, then at constant volume to `pc`
  (under/over-compression), `W = (1 + α) m w + W0`, discharge `h_su + (1 − ξ) W/m`,
  `m = ρ_su Vs η_vol`, `η_vol = 1 − c_leak (pc/p_su − 1)^n_leak`. Built-in state: `(T, v)` Newton for
  `ClapeyronRefrigerant` (`cv_Tv`, new), `(p, T)` Newton on the property interface otherwise.
  The compressor sets the mass flow: `heatpump_cycle` switches the evaporator to `PortMassFlow`
  (`with_mass_flow`, `cycle_mass_flow_mode`: dispatch on the model), the evaporator's mass-flow
  residual moves to the compressor (residual count unchanged).
Fit to ZB12KCU-TFMN (Copeland, R290, 5.8 m³/h; 29 points at 10 K superheat; least squares on the
overall efficiency, η_vol and the discharge temperature): rv 3.08 (internal pressure ratio ≈ 4),
α 0.343, W0 118 W (scaled with Vs), c_leak 0.0144, n_leak 1.22, ξ 0.069; rms 0.005 in the overall
efficiency, 0.011 in η_vol (≤ 0.014 for evaporation ≥ −15 °C; at the same pressure ratio η_vol is
lower at low suction pressure, which neither a ratio, an orifice nor a suction-heating form captures
fully), 0.34 K in the discharge temperature. Tests: data points (spline R290), the two built-in
routes agree, a closed cycle with the scroll setting the mass flow (+33 s of test time locally,
mostly compiling the new cycle type).

Example: `scroll_model(r)` (`examples/cycle.jl`): displacement such that the volume flow at the design
point (dew 0 °C, 3.5 K superheat, condensing 40 °C) is the machine's `Vref`; `cycle_system` and
`study_cycle_tb` take `compressor_model`. Closed-cycle optimum (grouted borehole), COP1*:
| Tb | R290 constant | R290 scroll | R454C constant | R454C scroll | R454C / R290 constant | scroll |
|---|---|---|---|---|---|---|
| 9 | 4.877 | 4.881 (+0.1 %) | 4.414 | 4.541 (+2.9 %) | −9.5 % | −7.0 % |
| 8 | 4.755 | 4.775 (+0.4 %) | 4.311 | 4.435 (+2.9 %) | −9.3 % | −7.1 % |
| 5 | 4.399 | 4.451 (+1.2 %) | 4.032 | 4.129 (+2.4 %) | −8.3 % | −7.2 % |
| 0 | 3.985 | 4.044 (+1.5 %) | 3.696 | 3.736 (+1.1 %) | −7.3 % | −7.6 % |
| −5 | 3.636 | 3.658 (+0.6 %) | 3.395 | 3.362 (−1.0 %) | −6.6 % | −8.1 % |
At the design flow (Tb 8 / 0 / −5 °C): R290 pressure ratio 2.60 / 3.28 / 3.72, overall efficiency
0.655 / 0.662 / 0.655 (constant 0.651), η_vol 0.974 / 0.961 / 0.951; R454C ratio 3.09 / 3.99 / 4.60,
efficiency 0.676 / 0.658 / 0.638, η_vol 0.965 / 0.945 / 0.931.
- For R290 the constant model was a good approximation: its pressure ratios sit around the scroll's
  peak (≈ 3–3.5); COP1* +0.1…+1.6 %, the laminar optimum takes over at 5 °C (constant: 4 °C).
- R454C runs at higher pressure ratios (glide: the dew pressure at the condenser): better than the
  constant model on warm ground, worse on cold ground. The R454C / R290 gap now widens towards cold
  ground (−7.0 → −8.1 %) instead of narrowing (−9.5 → −6.6 %).
- Caveat: R454C uses the R290 scroll's geometry and losses (rv, α, W0, leakage); a scroll designed for
  R454C would have its own built-in ratio. Only one compressor (ZB12KCU) fitted; ZB37KCU (17.1 m³/h)
  in the same report is ≈ 0.03 more efficient: size dependence not modelled beyond W0 ∝ Vs.
## `feature/subcooling-heating-curve` (11b, 2026-12-09)
User decisions (2026-12-09): subcooling as a fixed input; floor-heating curve 35/30 °C at −18 °C;
a season line linking the borehole wall and the outdoor temperature. Keep the system boundary
contained (focus: heat pump and borehole); the building enters only through the condenser water
inlet temperature, so a building model (Modelica Buildings FMU) can replace the heating curve later
at the same interface (water inlet in; heat output and outlet temperature out). Effects switchable
one at a time.

Library: `Condenser(…; ΔTsub = 0)`. `ΔTsub > 0` adds a counter-flow subcooling zone at the outlet
(unknowns `Qs`, `ysub` (share of the area after desuperheating), `Tw_s`; liquid capacity `m cp_l`,
liquid-side Wanniarachchi), outlet `h_bubble − cp_l ΔTsub`; `ΔTsub = 0` keeps the two-zone condenser
(type parameter: results and tests unchanged). The number of zones is fixed by the type: no zone
switching inside a solve. How the subcooling arises in a machine: the expansion valve controls the
superheat; the subcooling follows from the refrigerant charge (with a liquid receiver ≈ 0–2 K;
critically charged, no receiver, typical of small R290 units: surplus liquid floods the end of the
condenser, more at low load). A charge-based subcooling needs the charge (heat pump item 7) and zone
switching (6b). Limit of a fixed ΔTsub: it needs `T_bubble − ΔTsub > Tw_in`; the condensing pressure
rises to make room.

Examples (`examples/effects.jl`): `HeatingCurve` (formula of Modelica Buildings'
`SupplyReturnTemperatureReset`: m = 1, 35/30 °C at −18 °C, room 20 °C, no heating above 17 °C),
`SeasonHeatingCurve` (outdoor temperature linear in Tb from 8 °C ↔ +10 °C to −5 °C ↔ −18 °C, water
inlet = return: 22.0 / 26.9 / 30.0 °C at Tb 8 / 0 / −5 °C, load 0.20 / 0.69 / 1.00), `settings`,
`effect_cases`, `effects_study`, `report_effects`; `study_cycle_tb(…; Tw_in)` takes a number or a
function of Tb (`water_inlet`), and `ΔTsub`.

R290, closed-cycle optimum (grouted borehole), COP1* (change against the baseline: constant
efficiency, saturated liquid, water in at 30 °C):
| case | Tb 8 °C | 0 °C | −5 °C | Vf* (8 / 0 / −5) |
|---|---|---|---|---|
| baseline | 4.755 | 3.985 | 3.636 | 0.986 / 0.622 / 0.528 |
| scroll compressor | +0.4 % | +1.5 % | +0.6 % | 0.970 / 0.624 / 0.546 |
| subcooling 2 K | +0.9 % | +0.9 % | +1.0 % | 0.990 / 0.623 / 0.530 |
| subcooling 5 K | +1.7 % | +1.7 % | +1.5 % | 0.996 / 0.632 / 0.543 |
| heating curve | +24.9 % | +6.9 % | 0.0 % | 1.002 / 0.625 / 0.528 |
| all (scroll, 2 K, heating curve) | +18.8 % | +8.8 % | +1.6 % | 0.978 / 0.622 / 0.548 |
- The water inlet temperature (the building side) dominates: −8 K of water inlet at mild weather
  gives +25 % COP1 (condensing 36.6 → 28.7 °C). At the design day the heating curve meets the 30 °C
  of the baseline: no effect.
- Subcooling raises COP1 slightly (+0.9 % for 2 K, +1.5–1.7 % for 5 K): the subcooled liquid gives
  more heat per kg (Q1 +1–3 %); the flooded zone takes area from condensation and raises the
  condensing temperature (+0.2 K for 2 K, +0.6–0.9 K for 5 K), which costs less. (Corrected in 11c:
  the first version of this table took Q1 = Qd + Qc without the subcooling duty and showed a loss.)
- Interaction: with the heating curve the pressure ratio at mild weather is low (≈ 2), where the
  scroll over-compresses (built-in ratio ≈ 4): "all" gains +19 % at 8 °C against +25 % for the
  heating curve alone. Effects do not add; the compressor's built-in ratio matters at low lift.
- The optimal brine flow hardly moves with any of these condenser-side effects (±0.03 × design): the
  heat pump–borehole result (optimal flow) is robust to them; they shift the COP level.
- Caveats: full load at a fixed water flow (at mild weather the heat output exceeds the load: on/off
  or inverter, item 6); R454C not run yet. Cost: 719 s, almost all compilation: each combination of
  compressor model and condenser type (ΔTsub 0 or > 0) is a new system type (≈ 3 min each with
  Clapeyron); run cases in one session and reuse it.
## `feature/part-load` (11c, 2026-12-09)
User decisions: speed dependence from the literature (Dardenne et al. 2015, Cuevas et al. 2010 in
`assets/docs/`), SMHI climate data, inverter and on/off.

Library: `ScrollCompressor(…; speed = 1, η_drive = 1)`, `with_speed` (same type: nothing
recompiled). As Dardenne et al. 2015 (measured 40–100 Hz scroll): leakage through a fixed area,
independent of the speed (`η_vol = 1 − c (π − 1)^n / speed`), torque loss ∝ speed
(`W = ((1 + α) m w + W0 speed)/η_drive`), displacement ∝ speed. Fixes: B17 (CoolProp transport of a
vapour at its dew point threw: the phase is now imposed, `specify_phase`, when `phase` is given;
test first), and a non-finite CoolProp input returns NaN (a solver iterate) instead of an error.
Examples: `condenser_duty` in `examples/cycle.jl` (Q1 with the subcooling duty: fixes the 11b table).

Climate: `examples/data/stockholm_bins.csv`, hours per 1 K bin, Stockholm-Observatoriekullen (SMHI
98230), 2006–2025, T ≤ 16 °C: 7196 h/year, minimum −21 °C (SMHI open data, CC BY 4.0).

`examples/part_load.jl`: each bin → heating curve (load q, water inlet = return) and season line
(Tb, clamped −5…9 °C); demand `q Q_design`, `Q_design` = heat output at the design day (−18 °C, Tb
−5 °C, water 30 °C, nominal speed, design brine flow) = 5487 W. Inverter (η_drive 0.97): speed for
the demand (Newton on Q1), 0.3–1.2, cycling at 0.3 below; on/off: nominal speed, run fraction.
Brine flow: the best of 0.3:0.1:1.4 per bin and mode; pumps run with the compressor; no cycling
losses, no standby. A solve or post-processing that throws (diverging iterate) counts as a failed
point (`safe_solve`, `part_point`). Cost ≈ 10 min (R290).

R290, Stockholm season (12 748 kWh of heat):
| mode | SCOP | electricity | brine pumps | backup |
|---|---|---|---|---|
| inverter | 5.71 | 2232 kWh | 47 kWh | 0 |
| on/off | 4.92 | 2591 kWh | 78 kWh | ≈ 0 |

| outdoor °C | Tb | water in | demand W | inverter speed / run / Vf* / COP | on/off run / Vf* / COP |
|---|---|---|---|---|---|
| −20 | −5.0 | 30.6 | 5801 | 1.09 / 1 / 0.6 / 3.45 | 1 / 0.9 / 3.09 |
| −8 | −0.4 | 27.1 | 3920 | 0.61 / 1 / 0.5 / 4.54 | 0.64 / 0.6 / 4.25 |
| 0 | 3.4 | 24.9 | 2665 | 0.35 / 1 / 0.4 / 5.57 | 0.39 / 0.7 / 4.78 |
| 8 | 7.1 | 22.6 | 1411 | 0.30 / 0.54 / 0.4 / 6.49 | 0.18 / 1.0 / 5.42 |
- Inverter +16 % SCOP over on/off (steady state, no cycling losses: the real gap is larger). At part
  speed the exchangers run at smaller temperature differences (warmer evaporation, colder
  condensation), which outweighs the larger relative leakage and the drive loss.
- Brine flow: with the inverter the optimal flow follows the speed (0.6 → 0.4 × design: less heat
  extracted, so a lower flow, laminar most of the season); seasonal pump energy 47 kWh against
  78 kWh on/off (optimal 0.6–1.0 at full speed). The optimal brine flow depends on the control: with
  an inverter it should be modulated with the speed.
- Caveats: steady state; no cycling losses (EN 14825 degradation factor), standby or defrost; the
  speed dependence is the literature form, not fitted to a variable-speed R290 compressor; the flow
  grid's lower end (0.3) is close to the inverter optimum (0.4); R454C not run.
## `feature/water-pump` (11d, 2026-12-09)
User decisions: constant pump efficiency (pump and efficiency curves possibly later); same η for
all pumps (`ηPUMP` = 0.3 in the examples, also EN 14511's conventional value).

Library: `pressure_drop(c::Condenser, p)` (water side, `pressure_drop_evap` (Martin) at `c.Vs` and
the mean water temperature of the port values) and `pumping_power(c::Condenser, p, η)`. Only the
condenser: the building circuit is outside the system boundary (EN 14511 likewise counts the pump
power for the unit's internal resistance). Examples: `cycle_point` returns `Pbrine`, `Pwater` and
`Ppump` = their sum, used in COP1/COP2 (`cycle_optimal_flow.jl`, `effects.jl`, `part_load.jl`,
`refrigerant_sizing.jl` through it); `cycle_figures.jl` shows the water pump in the energy bars.

R290 closed cycle (design brine flow, water 30 °C in, 26-plate condenser of 9i): water Δp 190 Pa,
Pwater 0.24 W against Pbrine 82 / 78 / 105 W at Tb 8 / 0 / −5 °C; COP1 4.753 / 3.923 / 3.527, −0.01…−0.02 %
against brine pumps only. Negligible as modelled. Caveat: the 9i condenser has many plates (low
channel velocity) and Martin's correlation here includes no separate port loss;
a real unit's internal water circuit (ports, piping, valves) is more likely 5–20 kPa, i.e. 6–25 W at
η = 0.3: COP1 −0.4…−1.5 %. Earlier results (11a–11c) are not changed by this branch beyond that.
## `fix/plate-friction-angle` (B18, 2026-12-09)
Found while checking the water pump of 11d (the user noticed a condenser Δp far below commercial
units). Two bugs in the plate pressure drop:
- `f_Martin` (Martin 1996, VDI Heat Atlas: `1/√ξ = cos φ/√(0.18 tan φ + 0.36 sin φ + ξ₀/cos φ) +
  (1 − cos φ)/√(3.8 ξ₁)`) lacked the square root of the first term: ξ₀² instead of ξ₀ for straight
  channels (φ = 0). Test: the limits ξ₀ (φ = 0) and 3.8 ξ₁ (φ = 90°).
- Angle convention: Wanniarachchi (heat transfer) measures the chevron angle from the direction
  perpendicular to the flow (h and f fall with it); Martin and Amalfi from the flow direction (rise
  with it; the original scripts had a comment "chevron angle vs. reverse chev. ang."). The same
  `β = 30` was a hard plate for the heat transfer and a soft one for every pressure drop (Martin on
  brine, water and vapour; Amalfi's `C = 2.125 (β/70)^9.993 + 0.955`: 0.955 instead of 1.41), while
  the Longo test plate was given as 65 (flow direction). Now one convention: `β` from the flow
  direction, default 60 (the study plates, `β = 30.` before, are now `β = 60.`: the same plate, heat
  transfer unchanged), Wanniarachchi takes `90 − β`.

Design flow (study plates): evaporator brine Δp 2.9 → 10.4 kPa (Re ≈ 90, laminar), condenser
water 0.19 → 1.8 kPa (still low: 26 plates, 0.10 m/s; sizing vs commercial units is the next item).
For comparison, the 8-plate condenser of `test/condenser.jl` (sized with an assumed U = 2000 W/(m² K),
0.53 m², same flow) gives 17.5 kPa: plate count, not the correlation, sets the low value of the 9i
condenser (2.14 m²).
R290 closed-cycle optimum (constant efficiency, water 30 °C; after: with the 11d water pump,
≈ 2.2 W):
| Tb | Vf* before → after | COP1* before → after |
|---|---|---|
| 8 | 0.986 → 0.975 | 4.755 → 4.714 (−0.9 %) |
| 0 | 0.622 → 0.590 | 3.985 → 3.969 (−0.4 %) |
| −5 | 0.528 → 0.509 | 3.636 → 3.626 (−0.3 %) |
The optimal flow falls by 0.01–0.03 × design (higher evaporator brine Δp); COP1 falls by the pump
power and the larger refrigerant Δp in the evaporator (Amalfi C ×1.48). Results recorded before this
fix (5a–11d) used the inconsistent pressure drops and were not rerun; expect changes of this size
(the refrigerant Δp effects of 5d scale with Amalfi's C, ≈ ×1.5 on the friction part).

Next (user, 2026-12-09): plate heat exchanger sizing against commercial units (water/brine Δp at
the nominal flow, plate count and size of a 6–8 kW R290 heat pump), then a Δp or velocity bound in
the sizing (as G ≥ 5 on the refrigerant side). Still to check: Wanniarachchi as implemented has no
surface-enlargement factors (φ^0.661 laminar, φ^(1−m) turbulent in the paper).
CI of #89 (Linux, Julia 1 and 1.10) failed in the scroll-compressor cycle test (passes on macOS):
`issorted(cp.a)` of `condenser_profiles` with subcooling. Pre-existing (9g/11b): the profiles broadcast
over `s = range(0, 1, n)`, which gives ranges in extended precision (`StepRangeLen`/`TwicePrecision`);
their last point can exceed the next zone's start by an ulp (12.7 % of random zone boundaries).
B18 changed the solution's last bits and the CI platform hit such a case. Fixed with `s` a `Vector`
(`evaporator_profiles`, `condenser_profiles`); test: sorted coordinates over a grid of zone boundaries.

## `feature/commercial-plate-sizing` (12, 2026-12-09)
Started from the user's remark that the condenser Δp of 11d (0.2 kPa, 1.8 after B18) is far below
commercial units: the 9i sizing (pinch only) is not compatible with commercial heat exchangers.
Published data (user: look for manufacturer data):
- Alfa Laval CB30 leaflet: ports 250 mm apart, plate 113 mm wide, pitch 2.31 mm per plate,
  0.054 l per channel (≈ 0.25 × 0.11 m, ≈ 0.03 m² per plate); floor-heating selections in the
  Alfa Laval shop with "Max. Pressure Drop" 10–20 kPa per side.
- ORNL propane hydronic heat pump, 11 kW (Shen et al. 2023, IIR ICR 2023-0687): water side 0.83 bar
  at 0.39 kg/s, 2/3 in the BPHE (≈ 55 kPa); our 9i condenser: 1.8 kPa at 0.37 kg/s.
- Longo 2010/2012 (`assets/docs`): his plate (L 278 mm, W 72 mm, β 65°, b 2 mm, ϕ 1.24) and water
  calibration `Nu = 0.277 Re^0.766 Pr^0.333` (d_h = 2b, 200 < Re < 1200, projected area).
  At the 9i condenser (Re 520) it gives h_w 1.58 × Wanniarachchi; Martin–Lévêque ≈ Wanniarachchi on
  water (+3 %), +23 % on brine (Re ≈ 110, Pr ≈ 60).
Not reachable: the UPV thesis on R290 brine-to-water heat pumps (download refused), the Purdue paper
(403).

Library: `PlateHeatTransfer` with one interface, `h_plate(model, V, phx, (ρ, μ, λ, cp))` (per area
`phx.A`); parameters of a correlation are fields of its type (user: a common interface although the
correlations need different parameters): `Wanniarachchi()` (default, results unchanged),
`MartinLeveque(; c, q)` (Lévêque with `f_Martin`: heat transfer consistent with the pressure drop),
`PowerLawNusselt(C, m, n; Re_range)` (calibrated fits) and `LongoWater()` (its instance for Longo's
plate). `Evaporator`, `Condenser`, `EvaporatorParameters` take `secondary_htc`. `longo_plate(np)`,
`plate_reynolds`. The refrigerant-side single-phase coefficients stay Wanniarachchi.

Sizing (`examples/sizing.jl`, user decisions): criteria `PinchTarget(K)` and `PressureDropLimit(Pa)`;
plate and correlations as options; `size_machines()` → `MACHINES` (`optimalflow_components.jl`),
`MACHINE` = the one the studies use (default `longo_compact`; `cycle_system`/`study_cycle_tb` take
`brine_htc`, `water_htc`, `water_Vs`):
| machine | evaporator plates / A / pinch / brine Δp | condenser plates / A / pinch / water Δp |
|---|---|---|
| `study_pinch` (9i, Wanniarachchi) | 21 / 1.69 m² / 1.48 K / 10.0 kPa | 26 / 2.14 m² / 1.92 K / 1.8 kPa |
| `longo_pinch` (Martin brine, Longo water) | 65 / 1.56 m² / 1.49 K / 4.8 kPa | 90 / 2.18 m² / 1.99 K / 0.6 kPa |
| `longo_compact` (3 K / 5 K) | 25 / 0.57 m² / 2.97 K / 17.7 kPa | 44 / 1.04 m² / 4.90 K / 2.0 kPa |
- The pinch targets need about the same area on either plate: the refrigerant side and the small
  temperature differences set it. The pinch-only option shows the size the thermal targets ask for:
  2.7 × (evaporator) and 2.1 × (condenser) the compact machine.
- A Δp limit alone is not a design criterion with a fixed plate: 20 kPa on Longo's plate gives a
  13-plate condenser condensing at 49 °C (pinch 15 K; Re 2145, outside Longo's range). Commercial
  condensers reach 10–55 kPa at a reasonable approach with longer, narrower channels (a geometry
  outside the plate of the refrigerant correlations). Hence the compact machine on commercial-practice
  approaches (3 K evaporator, 5 K condenser: user decision, not from a source), Δp as a check: the
  evaporator brine Δp (17.7 kPa) is in the commercial range, the condenser water Δp stays ≈ 2 kPa
  (water pump negligible).

R290 closed-cycle optimum (constant efficiency, water 30 °C, grouted borehole; COP1 with all pumps):
| Tb | study_pinch Vf* / COP1* | longo_pinch | longo_compact | compact vs study |
|---|---|---|---|---|
| 8 | 0.975 / 4.714 | 0.975 / 4.730 | 0.936 / 4.226 | −0.04, −10.4 % |
| 0 | 0.590 / 3.969 | 0.567 / 4.000 | 0.520 / 3.687 | −0.07, −7.1 % |
| −5 | 0.509 / 3.626 | 0.485 / 3.663 | 0.445 / 3.413 | −0.06, −5.9 % |
At Tb 0 °C the compact machine evaporates at −9.86 °C (study −8.49) and condenses at 37.15 °C (35.05):
compressor +3.4 %, heat −4.5 %. Its optimal brine flow is lower (0.04–0.07 × design); the brine pump
power at the optimum is similar (25–89 W against 30–78 W). Why the optimum moves (larger approach, higher
evaporator Δp per flow) is not analysed yet. Results up to 11d (study plate) are the `study_pinch` machine; the new default changes the
level of every study: rerun the ones that matter (part load, effects) with `longo_compact`.

## `study/compact-machine` (12b, 2026-12-10)
The studies of 11b (`effects_study`) and 11c (`part_load_season`) rerun with the default machine of 12
(`longo_compact`: Longo plates 25 / 44, Martin–Lévêque brine, Longo water), no code change; 15 min for
both in one session (R290). Before: the study machine (`study_pinch`) and, for 11b/11c, before B18
(plate friction) and the water pump of 11d.

Effects, closed-cycle optimum, COP1* and change against each machine's baseline (Tb 8 / 0 / −5 °C):
| case | study machine (11b) | compact machine | Vf* compact |
|---|---|---|---|
| baseline | 4.755 / 3.985 / 3.636 | 4.226 / 3.687 / 3.413 | 0.936 / 0.520 / 0.445 |
| scroll compressor | +0.4 / +1.5 / +0.6 % | +2.0 / +1.5 / +0.2 % | 0.927 / 0.532 / 0.466 |
| subcooling 2 K | +0.9 / +0.9 / +1.0 % | +0.7 / +0.8 / +0.8 % | 0.939 / 0.521 / 0.446 |
| subcooling 5 K | +1.7 / +1.7 / +1.5 % | +1.4 / +1.5 / +1.6 % | 0.945 / 0.524 / 0.450 |
| heating curve | +24.9 / +6.9 / 0.0 % | +21.6 / +6.4 / 0.0 % | 0.952 / 0.523 / 0.445 |
| all (scroll, 2 K, heating curve) | +18.8 / +8.8 / +1.6 % | +20.1 / +8.6 / +1.0 % | 0.935 / 0.531 / 0.468 |
- The ranking of the effects is unchanged: the water inlet temperature dominates, subcooling and the
  compressor model give 1–2 %. The scroll gains more at warm ground on the compact machine (+2.0 %
  against +0.4 %): its condensing temperature is higher (39.2 against 36.5 °C) and its evaporation
  colder, so the pressure ratio is likely nearer the scroll's built-in one (≈ 4; not checked).
- The optimal brine flow stays insensitive to the condenser-side effects (±0.02 × design).

Part load, Stockholm season (SMHI bins):
| | study machine (11c) | compact machine |
|---|---|---|
| design heat output (−18 °C) | 5487 W | 5264 W |
| season heat (demand ∝ design output) | 12 748 kWh | 12 230 kWh |
| inverter SCOP / electricity / pumps | 5.71 / 2232 / 47 kWh | 5.43 (−5.0 %) / 2254 / 54 kWh |
| on/off SCOP / electricity / pumps | 4.92 / 2591 / 78 kWh | 4.50 (−8.5 %) / 2717 / 66 kWh |
| inverter over on/off | +16 % | +21 % |
- The compact machine loses less with the inverter (−5 %) than on/off (−8.5 %), so the inverter gain
  grows (+21 %); likely because part speed relieves the smaller exchangers' temperature differences
  more (the mechanism of 11c), not analysed further.
- Inverter brine flow: optimum 0.6 × design at −20 °C, 0.5 down to −8 °C, 0.4 near 0 °C, and at
  the lower end of the grid (0.3) at 4–8 °C: extend `PART_FLOWS` below 0.3 to resolve it (pump energy
  54 kWh/year, small). On/off: 0.5–0.6 most of the season (0.8 on the design day, 0.9 above 12 °C where
  it runs 2–10 % of the time).
- The season heat is scaled to each machine's design output (the building is sized to the machine):
  compare SCOPs, not energies.

## `feature/expansion-valve` (6b, 2026-12-10)
User decisions: thermostatic and electronic valves, catalog data, superheat ≥ 1 K (two zones; below,
zone switching, a separate step). The constant superheat stays the default (no valve).

Data (Danfoss, downloaded data sheets):
- ETS 6 (electric, AI227986437323en): R290 capacity tables per orifice, fully open, 0 K subcooling and
  superheat, te +10…−30 °C, tc 30…50 °C. `C = m/√(ρ_l Δp)` (ρ_l saturated at pc) is constant within
  0.1 % over the 42 points of the ETS 6-18: Danfoss rates with the orifice law; its subcooling
  correction (R290 1.04 at 4 K) is the enthalpy gain only. Capacity control range 10–100 %, opening
  taken linear (the data sheet gives capacity against pulses only as a chart). ETS 6-18: 10–11 kW
  fully open for R290 in our range (the 6 kW design at ≈ 55 %; the ETS 6-14, 6.0–6.4 kW, has no margin).
- EKD 316 (superheat controller, AI215386429656en): load-defined reference through three points,
  factory 4 K (loads < 10 %), 6 K (Min SH), 10 K (Max SH); the curve to lie between the MSS curve and
  the evaporator's mean temperature difference; references below ≈ 2–4 K risk liquid carry-over. An
  adaptive MSS mode exists, but no published MSS curve for plates: not modelled.
- TD 1 (thermostatic, AI218286432213en-000601): R290 capacities at opening superheat 4 K, orifices
  0–5, te −40…+15 °C, tc 25…55 °C, liquid 4 K subcooled; static superheat 3 K (store listing).
  Capacity falls steeply at low te (orifice 5, tc 35 °C: 5.45 kW at 0 °C, 3.15 kW at −20 °C): the
  bulb's pressure–temperature slope. Fit `C_r = k (p_sat(te + 7 K) − p_sat(te) − p0)(1 − b (pc − 12 bar))`
  (k 1.082e-11 m²/Pa, p0 16 kPa, b 1.85e-7 /Pa) within ±5.5 % for te −30…+10 °C; orifice 5 gives only
  ≈ 5.4 kW at our design point: the characteristic is scaled to rate the design duty
  (`thermostatic_scale`, factor 1.11 for the test machine).

Library: `SuperheatMode` (`FixedSuperheat` default, `ValveSuperheat`: ΔTsup an unknown, `Above(1, 1)`),
`with_superheat`; `ExpansionValve` component (ports `pc`, `p_suc`, `T_suc`, `m`; thermostatic: flow
residual; electronic: opening `y` and a Fischer–Burmeister complementarity between `1 − y ≥ 0` and
`ΔT − SH_ref(y) ≥ 0`, so a saturated valve needs no regime switch); `heatpump_cycle(…; valve)` (its own
method with literal nodes: concrete on Julia 1.10); `valve_mass_flow`, `valve_state`,
`superheat_reference`, `rated_coefficient`, `thermostatic_scale`. Bulb pressure in the residuals by
Newton on `T_dew` (`_dew_pressure_near`; the spline's `_p_dew` is CoolProp, not AD). Tests (33):
catalog points (ETS 1 %, TD 1 6 %), an electronic valve with a fixed 3.5 K setpoint reproduces the
no-valve cycle (1e-6), factory settings, heat-pump settings, a saturated valve, the thermostatic
valve. JET: no new runtime dispatch in `residual!` (only the known `uniform_Tb_coeffs`).

Finding: the catalog superheats are generic. A brine evaporator has only ≈ 7–8 K between the brine
inlet and the evaporation, so the factory EKD curve (6–10 K) and the TD 1 (3 + 4 K) put the superheat
at the brine inlet (superheat pinch, a validity issue: accepted in the valve study, `optimum(…; ignore)`)
and pull the evaporation down. Heat-pump settings (2 / 3 / 5 K) avoid it.

`examples/valve.jl`, default machine (compact Longo plates), closed-cycle optimum, COP1* against a
perfect control at 3.5 K:
| case | Tb 8 °C: Vf* / COP1* / ΔTsup / Te | Tb 0 °C | Tb −5 °C |
|---|---|---|---|
| perfect control (3.5 K) | 0.936 / 4.226 / 3.50 / −0.79 | 0.520 / 3.687 / 3.50 / −9.86 | 0.445 / 3.413 / 3.50 / −14.17 |
| electronic, factory (4/6/10 K) | 0.554 / −1.8 % / 7.60 / −3.89 | 0.456 / −0.8 % / 7.18 / −10.67 | 0.397 / −0.6 % / 6.96 / −14.95 |
| electronic, heat pump (2/3/5 K) | 0.935 / −0.1 % / 3.93 / −0.85 | 0.519 / −0.0 % / 3.63 / −9.87 | 0.445 / −0.0 % / 3.51 / −14.18 |
| thermostatic (3 + 4 K) | 0.915 / −1.4 % / 6.82 / −2.05 | 0.474 / −0.6 % / 6.59 / −10.52 | 0.409 / −0.5 % / 6.51 / −14.83 |
- Generic superheat settings cost 0.5–1.8 % COP1, most at warm ground (Te up to 3.1 K lower); tuned
  heat-pump settings recover it (within 0.1 % of the perfect control, whose 3.5 K they bracket).
- The optimal brine flow falls with the higher superheats (−0.04…−0.06 × design at 0 and −5 °C).
  At Tb 8 °C COP1(Vf) has two nearly equal maxima, ≈ 0.6 and ≈ 0.9 × design, on either side of the
  borehole's laminar–turbulent dip at ≈ 0.8 (perfect control: 4.222 at 0.9 against 4.196 at 0.6;
  factory valve: 4.133 against 4.148): the jump of Vf* to 0.55 is the choice between the two maxima,
  not a valve effect; the optimum is ill-defined there.
- Caveats: steady state (no hunting); MSS not modelled (adaptive mode); one valve size each; the TXV
  characteristic scaled from a smaller valve; bulb charge = the system refrigerant; part load: see 6c.

## `study/part-load-valves` (6c, 2026-12-10)
The season of 11c (`part_load_season`: Stockholm bins, inverter and on/off, best brine flow of
`PART_FLOWS` per bin) with the valve cases of 6b (`valve_cases`), default machine (compact Longo).
`examples/part_load_valves.jl` (`part_load_valves`, `report_part_load_valves`); `part_load_season`
takes `valve`, `ignore` (superheat pinch accepted, as in 6b) and `Qd`: all cases share the demand
of the perfect control (design output 5264 W), so energies compare directly. 6.2 min for the four
cases (R290, one session).

Inference hang: forwarding `valve` through keyword splats (`bin_operation` → `speed_for(…; kw...)`
→ `part_point(…; kw...)`) left `bin_operation` in inference for > 25 min on Julia 1.13 (samples in
`typeinf`/`_limit_type_size`; `valve = nothing` compiled in 5 s, each callee alone in seconds). The
options now go as one positional NamedTuple (`opts`, default `NO_VALVE`): 1.7 s.

| case | inverter SCOP | on/off SCOP | inverter over on/off | ΔTsup (run-weighted) inv / on-off | design output |
|---|---|---|---|---|---|
| perfect control (3.5 K) | 5.426 | 4.501 | +20.6 % | 3.50 / 3.50 | 5264 W |
| electronic, factory (4/6/10 K) | 5.286 (−2.6 %) | 4.449 (−1.2 %) | +18.8 % | 6.46 / 7.53 | 5048 W |
| electronic, heat pump (2/3/5 K) | 5.430 (+0.1 %) | 4.499 (−0.0 %) | +20.7 % | 3.25 / 3.82 | 5264 W |
| thermostatic (3 + 4 K) | 5.402 (−0.4 %) | 4.463 (−0.9 %) | +21.0 % | 4.54 / 6.87 | 5105 W |
- Electronic, factory: the inverter loses most (−2.6 %). At low speed the ETS 6-18 runs at 18–34 %
  opening, where the EKD reference is still 6–6.5 K (Min SH 6 K at 10 %): the superheat does not
  follow the load down, while the evaporator's temperature difference shrinks; Te 1.1–1.6 K below
  the perfect control in most bins. On/off runs at full flow (opening 0.31–0.55, 7–8 K).
- Thermostatic: the opposite. Its superheat follows the flow toward the static 3 K, 4.4–4.6 K at
  the minimum speed (the season's bulk, 0 to 16 °C) against 6.4–7.3 K on/off; so it costs only 0.4 %
  with the inverter and the inverter gain grows slightly (+21.0 %).
- Heat-pump settings: within 0.1 % of the perfect control in both modes (the reference falls with
  the opening: 3.2–3.6 K at the inverter's 0.2–0.35, 3.5–4.2 K on/off).
- Lower capacity at the design day with the factory electronic valve and the thermostatic valve
  (−4 / −3 %); backup heat stays ≈ 0 (hardly any hours below −17 °C).
- Optimal brine flow: with the factory electronic valve the inverter's optimum moves down by
  0.1 × design (0.3–0.4 from −12 to 0 °C against 0.4–0.5): a colder evaporation favours less pump;
  pump energy 44 against 54 kWh. The lower grid end 0.3 still binds above 0 °C (as in 12b).
- Caveats: steady state (no hunting, valve stability at small openings not modelled: the EKD's
  10 % lower bound is respected, opening ≥ 0.18); the TXV characteristic and bulb as in 6b.

## `feature/refrigerant-charge` (7, 2026-12-10)
User decisions: charge as post-processing first (charge as an input, setting the subcooling of a
critically charged unit, a later step if it matters); Rouhani–Axelsson void fraction with
homogeneous and Zivi as options (the spread = model uncertainty); count the plate channels and ports,
the lines, the compressor shell and the oil; report against IEC 60335-2-40; compare the machines.

Library (`src/charge.jl`): `VoidFraction` (`void_fraction(model, x, ρl, ρv, G, σ)`), `twophase_density`
(zone mean, quality linear along the zone: 8-point Gauss–Legendre, closed form for homogeneous, whose
quadrature missed by 1 % from x = 0), `channel_volume` (`(np − 1)/2 b W L`, the channels of the
pressure drop), `PlatePorts` (d 20 mm through the stack, pitch b + 0.4 mm), `Piping` (3/8″ liquid
1 m + 0.05 L drier, 3/8″ two-phase 0.3 m, 5/8″ suction 1 m, 1/2″ discharge 0.7 m), `CompressorCharge`
(shell 2.5 L at the suction state, low-side scroll) with `OilCharge` (1 L POE, 10 wt % R290);
`refrigerant_charge(S, u; …)` by part; `charge_limits(; LFL)` (m1 = 4 m³ LFL 152 g, m2 = 26 m³ LFL
988 g, m3 130 m³ LFL for R290) and `min_room_area(m; LFL, h0)` from `m_max = 2.5 LFL^(5/4) h0 √A`
(Annex GG up to edition 6, EN 378-1; edition 7's alternatives, enhanced tightness and ventilation, not
modelled; thresholds from the standard's definitions, not checked against the edition 7 text).
Data: R290 in POE VG68 ≈ 10 wt % sampled in running scroll compressors, 11 % in a rotary study,
5–60 % over the literature; Copeland's R290 scrolls use POE; no oil charge found for the ZB*KCU
(nameplate): 1 L, small-scroll typical. Lines, shell volume, port diameter: assumptions.
Tests (in the closed-cycle testset, its solution reused): void-fraction limits and ordering, the
drift term vanishing at high G, zone means against a midpoint rule, the inventory's sum, bounds of
the condensation zone, oil and liquid line, the thresholds and the room formula; `@inferred`.

`examples/charge.jl` (`charge_study`, `charge_sensitivity`), each machine at its closed-cycle
optimum (COP1), R290 [g], Rouhani–Axelsson / Zivi / homogeneous:
| machine | refrigerant side evap + cond [L] | Tb 8 °C | Tb 0 °C | Tb −5 °C | COP1* 8 / 0 / −5 |
|---|---|---|---|---|---|
| study plates, pinch-only | 1.53 + 1.91 | 671 / 448 / 356 | 676 / 423 / 337 | 680 / 412 / 329 | 4.714 / 3.969 / 3.626 |
| Longo, pinch-only | 1.38 + 1.92 | 728 / 451 / 368 | 732 / 428 / 350 | 735 / 418 / 343 | 4.730 / 4.000 / 3.663 |
| Longo, compact (default) | 0.52 + 0.93 | 385 / 309 / 271 | 383 / 295 / 260 | 383 / 289 / 255 | 4.226 / 3.687 / 3.413 |
- Compact machine, Rouhani–Axelsson, Tb 0 °C: condenser 175 g (46 %; condensation zone 154 g,
  liquid port 16 g), oil 107 g (28 %), lines 51 g (liquid 46 g), evaporator 32 g, shell 19 g. The
  condenser and the oil hold three quarters.
- The pinch-only machines carry 1.75–1.9 × the charge of the compact one (evaporator 4 ×, condenser
  2.1–2.4 ×) for +8–12 % COP1 (Tb 8 °C: +11.5 %, −5 °C: +6–7 %).
- The void model dominates the uncertainty: Rouhani–Axelsson gives 1.3–1.5 × Zivi and 1.4–2.1 ×
  homogeneous; its drift term is large at plate-channel mass fluxes (G ≈ 9.5 evaporator, 5.3 condenser kg/(m² s) at Tb 0 °C), at the
  low end of its validation; no plate-specific void data used.
- Limits: all machines are above m1 (152 g) and below m2 (988 g). An unventilated room for a
  floor-standing unit (h0 0.6 m) needs ≈ 230 m² (compact) to 850 m² (Longo pinch): indoor units in
  this range need the standard's other measures (enclosure ventilation, enhanced tightness; edition 7)
  or an outdoor placement; below m1 only with a much smaller condenser and less oil (the oil alone,
  107 g, is 70 % of m1).
- Sensitivity (compact, Tb 0 °C, 0.5 × design brine flow, Rouhani–Axelsson): speed 1.0 / 0.6 / 0.3:
  384 / 415 / 459 g (condenser 176 / 194 / 223 g): the needed charge rises at part load, the lower
  mass flux raising the drift term (G ≈ 2–3 kg/(m² s) at 0.3, outside the model's data). A unit charged
  at the nominal point runs short at part load: a reason to make the charge an input. Subcooling 2 K:
  +10 g. Oil 5 / 10 / 15 wt %: 328 / 384 / 447 g.
- Compile and run: 75 s for the three machines (study included), 17 s for the sensitivity. Two
  inference hangs on the way, both in the example: a loop over `pairs(MACHINES)` (abstract machine;
  a `map` over the NamedTuple unrolls it), and a `map` of closures returning nested NamedTuples or
  `nothing` (one function per point with flat results).

## `feature/charge-input` (7b, 2026-12-10)
User decisions: the charge sets the condenser outlet of a critically charged unit (no receiver),
with undercharge (flash gas) handled from the start by a complementarity; charged to 3 K subcooling
at B0/W35 (nominal speed, design brine flow), then held; mode on the condenser plus a component
for the balance; Rouhani–Axelsson with homogeneous as the bracket; studies (a) Tb, (b) COP against
the charge, (c) the part-load season.

Library: `with_charge(condenser, model; ε = 0.05)`: one unknown `y` [K], `h_out = h_b − cp_l y`;
`ΔTsub = sp(y)`, `x_out = cp_l sp(−y)/(h_d − h_b)` with `sp(y) = (y + √(y² + ε²))/2` (`sp(y) − sp(−y) = y`:
the outlet enthalpy exact, `ΔTsub x_out ≈ ε²/4`); the subcooling zone explicit (duty `ṁ cp_l ΔTsub`,
water heated by it, area from the inverted counter-flow ε-NTU, `ntu_counterflow`), so it shrinks to
zero without an unknown at a bound (`Qs`, `ysub`, `Tw_s` no longer unknowns); the condensation zone
ends at `x_out`. `with_charge(evaporator, model)`: its mass on a port `M`. `ChargeBalance(refrigerant,
M; model, piping, compressor)`: ports `M_e`, `M_c` and the cycle nodes, residual
`M_e + M_c + lines + compressor − M`. `heatpump_cycle(…; charge)` (with or without a valve, literal
nodes). The inventory (`_evaporator_charge`, `_condenser_charge`, `_lines_charge`) is shared by the
residuals and `refrigerant_charge`; the liquid line goes through the void model at the (smoothed)
quality of `h_liq`, i.e. two-phase with flash gas (−0.1 % on saturated liquid). Validity: flash gas
(`x_out > 1e-3`) and a condenser full of liquid. Tests (scroll testset, its 3 K solution reused):
charged to that point the cycle returns 3 K (1e-4 K: `Cw` at the estimated mean), the inventory
closes the balance, +30 g subcools > 4 K, −30 g lets flash gas through; inverse ε-NTU; the valve +
charge system builds and infers. JET: no new runtime dispatch. Compile: +20 s in the tests (one new
system type). Run: same iterations as a fixed subcooling, residual 2 × (324 against 157 µs: the
inventory, CoolProp σ by central differences under ForwardDiff), solve 1.7–2.1 ×.
Example fix: `cycle_point` took Q1 as `Qd + Qc + Qs` of the unknowns (the explicit subcooling duty
was missed); now `ṁ (h_dis − h_liq)`, the same to solver tolerance for the other studies.

`examples/charge_input.jl`, scroll at nominal speed, default machine. Design charge (3 K at B0/W35):
399 g Rouhani–Axelsson, 282 g homogeneous (COP1 3.671).
(b) COP1 against the charge at B0/W35 (Rouhani–Axelsson; homogeneous alike in relative terms):
| × design | 0.6 | 0.8 | 0.9 | 0.95 | 1.0 | 1.05 | 1.1 | 1.2 | 1.3 | 1.35 |
|---|---|---|---|---|---|---|---|---|---|---|
| COP1 [%] | −34.4 | −10.2 | −3.5 | −1.5 | 0 | +0.5 | +0.3 | −1.7 | −6.7 | −12.3 |
| outlet | x 0.48 | x 0.15 | x 0.04 | x 0.006 | 3.0 K | 5.7 K | 7.5 K | 10.7 K | 15.4 K | 21 K, pinch |
- The classic charge curve: optimum ≈ 1.05 × (5–6 K), flat from 1.0 to 1.15; undercharge costs
  steeply (flash gas: less condensation area at once and a colder evaporation, Te −8.9 → −5.7 °C at
  0.6 × through the lower mass flow), overcharge mildly until the liquid fills the condenser (≈ +30 %:
  condensing 37.7 → 45.6 °C; no solution at 1.4 ×, the subcooling bounded by Tw_in).
(a) Closed-cycle optimum at Tb 8 / 0 / −5 °C (Tw_in 30 °C): the design charge keeps 2.6–2.8 K (RA) or
1.8–3.3 K (homogeneous); COP1 within 0.2 % of a fixed 3 K, +0.7–1.2 % against saturated liquid;
optimal brine flow unchanged.
(c) Season (demand of the saturated case, inverter and on/off):
| case | inverter SCOP | on/off SCOP | inverter mean ΔTsub / flash run-hours |
|---|---|---|---|
| saturated liquid | 5.426 | 4.501 | 0 |
| fixed 3 K | 5.485 (+1.1 %) | 4.546 (+1.0 %) | 3.0 K |
| design charge, Rouhani–Axelsson | 5.008 (−7.7 %) | 4.545 (+1.0 %) | flash gas 4862 run-hours (from ≈ −8 °C up) |
| design charge, homogeneous | 5.466 (+0.7 %) | 4.549 (+1.1 %) | 1.55 K (1.3–1.6 K at minimum speed) |
- On/off (nominal speed, the rating mass flux) behaves as at the rating point with either model.
- With the inverter the void model decides. Rouhani–Axelsson's drift term grows as the mass flux
  falls (G ≈ 2–3 kg/(m² s) at speed 0.3), the condenser's two-phase zone holds more liquid, the
  charge runs short: flash gas from −8 °C upwards (outlet ≈ 15 K "below" saturation in enthalpy,
  x_out ≈ 0.13 at minimum speed), SCOP −7.7 %. Homogeneous: holdup independent of G, the subcooling
  only falls to 1.3–1.6 K, SCOP −0.3 % against a fixed 3 K. Rouhani–Axelsson is a tube correlation
  used far below its data at these mass fluxes; no plate-specific void data in the model. Which of
  the two is right decides whether a receiver-less inverter unit needs a larger charge (or a
  receiver) for part load: plate void-fraction data (or a measured charge curve at part load) needed.
- The 16 °C bin of the inverter season found no point with either charge model (323 h, 150 W
  demand: < 0.5 % of the heat, left out of those SCOPs). Run: 16 min for the four seasons.

## `perf/charge-reuse` (7c, 2026-12-11)
Why the charge-input season (7b) took 3.4 × a fixed-subcooling one (user question). Measured at a
part-load point (minimum of repeated runs): CoolProp's surface tension is not the cost (0.9 µs,
2.8 µs with Duals, as any Clapeyron saturation property; homogeneous, without σ, only 7 % cheaper
per residual). The inventory repeated work: saturated properties at the same two pressures in every
two-phase density, `vapour_T_ph(pc, h_dis)` three times per residual. User decisions: skip a σ
correlation (Mulero 2012, the one CoolProp uses: possible later, ForwardDiff-native), do the reuse.

Library: `saturation_props(void, r, p)` → `(ρl, ρv, σ)` once per pressure (σ only for
Rouhani–Axelsson), `twophase_density(void, sat, x1, x2, G)`; `_condenser_inventory` from the zone
quantities (`Tdis`, `x_out`, `ysub`); the evaporator reports its channels and ports with the
two-phase and suction lines and the shell gas, the condenser with the discharge and liquid lines
(`ChargeModel` carries `piping`, `compressor`); `ChargeBalance(; refrigerant, M, model)` is
`M_e + M_c + oil − M` with no cycle ports. `refrigerant_charge` keeps its breakdown (same functions).
The liquid line now at the condenser's `x_out` (exactly 0 with a fixed subcooling). Residual
258 → 164 µs (fixed subcooling 124–133 µs), Jacobian ≈ 760–810 against 680 µs.

The rest was the solver. A season with the charge: the same number of solves as with a fixed
subcooling, but 28 iterations per solve against 11, and 29 failed solves taking 188 s (≈ 700
iterations each): `TrustRegion` creeps (successful solves up to 911 iterations, median 7). A cap
(100) halves the time but loses solves that would converge. 278 recorded problems (both seasons,
weighted to the slow and failed ones), 300 iterations, against the recorded solutions:
| solver | fixed: ok / its median, 90 % / time | charge: ok / its median, 90 % / time |
|---|---|---|
| TrustRegion (default) | 120/129, 26, 69, 23.6 s | 118/149, 24, 71, 68.9 s |
| TrustRegion NLsolve / Hei / NocedalWright | 120 / 119 / 118, ≈ 30, 70–90 | 116 / 112 / 121, ≈ 22, 60–80, 66–103 s |
| TrustRegion Yuan / Bastin / Fan | 53 / 110 / 97 (lose many) | 85 / 104 / 101 |
| Newton + BackTracking | 118 (−3), 10, 18, 30.6 s | 135 (+17), 10, 17, 27.5 s |
| LevenbergMarquardt | 115 (−11), 25, 72 | 130 (+11), 25, 77 |
| RobustMultiNewton | 127 (+7), 29, 89, 89.6 s | 136 (+17), 27, 485, 401.8 s |
| Broyden | 0 | 0 |
| Newton + BackTracking (50) → TrustRegion | 121 (+1, −0), 10, 19, 12.6 s | 136 (+17, −1), 10, 17, 28.3 s |
Solutions the same within 1e-9 (relative) where both converge. `examples/cycle.jl` `cycle_solve`:
Newton with backtracking at most 50 iterations, then TrustRegion from the same start (`alg`
for a single algorithm). The continuation of `study_cycle_tb` (package extension) keeps
TrustRegion.

Whole seasons (run only, compile excluded): fixed 3 K 107 → 99 s (SCOP 5.4774 / 4.5462 unchanged);
charge (Rouhani–Axelsson) 360 → 147 s, and the 16 °C bin that both earlier solvers missed is now
found (inverter SCOP 5.007 → 5.009 with it; on/off 4.5445). A charge-input season now costs
1.5 × a fixed-subcooling one (3.4 × before). The charge curve: identical, 5.7 → 2.1 s.

## `feature/circulator` (11e, 2026-12-11)
Question (user): the brine pump at low flow. Its efficiency was a constant 0.3 and the part-load
optimum sat at the lowest flow of the grid (0.3 × design) from 4 °C up; real circulators do not run
below a minimum speed (user), and their wire-to-water efficiency falls at low power.

Data: Grundfos UPM GEO 25-85 180 (data booklet UPM2/UPM GEO/UPM2K, 2013, p. 39), the brine pump of
ground-source units of this size (Nibe, Ecoforest): P1 5.7–87 W, EEI ≤ 0.23, eight curves (PWM 5 % =
maximum … 88 % = minimum speed; PWM profile p. 8: variable 10–84 %, minimum speed to 91 %, standby
above 95 %). The curves digitised exactly from the PDF's vector graphics (`pdftocairo -svg`, axes
from the gridlines; checks: P1 at the ends 5.6 and 88.9 W against 5.7 and 87 W), resampled to 15
points per curve (`examples/data/upm_geo_25_85.csv`). Shut-off heads 8.73 … 1.00 m: minimum speed
≈ 0.34 of the maximum (affinity).

Library (`src/pump.jl`): `Circulator`, `ConstantEfficiencyPump(η)`, `CatalogCirculator(name, curves)`
(`read_circulator(path)`), `circulator_power(pump, V, Δp, ρ)` → `(P1, status, setting, η)`: head
interpolated between the neighbouring curves at the flow, power with the same weight; `status`
`:below_min_speed` / `:above_max_speed` outside. Catalog P1 for water (brine +5 % on the hydraulic
part, not modelled). Tests (7): interpolation, the limits, the data file on a catalog point.
Examples: `cycle_point(S, u; pump = BRINE_PUMP)` (the constant 0.3 by default: earlier results
unchanged), the brine pump at the loop's total pressure drop (borehole + evaporator), issues
"brine pump below its minimum speed" / "above its maximum speed" (invalid points); `pump` in
`study_cycle_tb` and `part_load_season`, `flows` in `part_load_season` (`PUMP_FLOWS` 0.15–1.2).

Along the loop's system curve (Tb 0 °C, half speed), UPM GEO against η = 0.3:
| flow × design | 1.2 | 1.0 | 0.6 | 0.5 | 0.4 | 0.3 | 0.2 | 0.15 |
|---|---|---|---|---|---|---|---|---|
| head [m] | 9.4 | 6.3 | 3.5 | 2.9 | 2.3 | 1.7 | 1.2 | 0.9 |
| η = 0.3 [W] | 175 | 97 | 33 | 23 | 14 | 8.0 | 3.6 | 2.1 |
| UPM GEO [W] (efficiency) | above max | 74 (0.39) | 31 (0.32) | 24 (0.29) | 18 (0.25) | 12 (0.20) | 7.9 (0.14) | below min |
The pump covers ≈ 0.17 … 1.1 × the design flow in this loop; the constant 0.3 overestimates the
power at high flow and underestimates it at low flow (× 1.5 at 0.3, × 2.2 at 0.2).

(a) Closed-cycle optimum (nominal), η 0.3 → UPM GEO: Vf* 0.94 → 0.97 / 0.52 → 0.58 / 0.44 → 0.48 at
Tb 8 / 0 / −5 °C, COP1 +1.1 / 0.0 / −0.2 %.
(b) Season (Stockholm bins, demand of the first case; 5.2 min for the three):
| case | inverter SCOP | on/off SCOP | pump energy inv / on-off |
|---|---|---|---|
| η 0.3, flows ≥ 0.3 (as before) | 5.426 | 4.501 | 54 / 66 kWh |
| η 0.3, flows ≥ 0.15 | 5.429 (+0.04 %) | 4.501 | 55 / 66 kWh |
| UPM GEO 25-85, flows ≥ 0.15 | 5.397 (−0.54 %) | 4.517 (+0.35 %) | 74 / 89 kWh |
- The minimum speed never binds: the optimal flow stays at ≥ 0.35 × design in every bin with either
  pump (minimum ≈ 0.17). The grid's 0.3 was nearly not binding either: with the constant efficiency
  the optimum in the warm bins is 0.35.
- The catalog pump's poor efficiency at low power raises the inverter's optimal flow by ≈ 0.05
  (0.35–0.6 × design over the season) and costs ≈ 20 kWh/year (−0.5 % SCOP); on/off gains (+0.35 %)
  from the cheaper pump at high flow (optimum 0.6–0.7, 1.0 at 8 °C on a flat optimum).
- Practical reading: at part load the brine pump runs at 0.35–0.6 × the design flow, near but above
  its minimum speed (setting ≈ 0.55–0.8 between the maximum- and minimum-speed curves, Tb 0 °C); the optimal-flow result of the study
  holds with a real circulator, shifted up by ≈ 0.05.
- Caveats: one pump (sized for this loop: design flow at setting 0.19); the water-side pump keeps
  the constant efficiency; catalog P1 for water.

## Data policy (`docs/data-sources`, 2026-12-11)
User decision: be careful with the terms of every external data source. Before adding external
data, check its terms; commit only open data and cited factual values; never documents, figures or
text; no extraction from manufacturer databases. Manufacturer-derived parameters go to private
data (`feature/private-data`), with generic defaults in the package. The details of private
sources are kept with the private data, not in the repository.

## `feature/private-data` (D2, 2026-12-11)
User decisions: manufacturer-derived parameters out of the repository (history left as is), all of
them (circulator, valves, compressor), private data under `ENV["OPTIMALGSHPFLOW_DATA"]` (default
`~/.optimalgshpflow/data`), generic models that need no manufacturer data; few details on private
sources in the public repository (they are documented in the private directory).
Library: `src/data.jl` (`data_dir`, `data_names`, `has_data`, `load_data`: circulator CSVs, valve
and compressor TOML tables; only registered model types are built from a file; stdlib TOML).
`GenericCirculator(; H0, Qmax, n_min, P0, EEI)`: affinity laws on `H = H0 (1 − (Q/Qmax)²)`,
`P1 = P0 + ρ g Q H / η`, `η = η_max (1 − (q/q_b − 1)²)` at `q = Q/(n Qmax)`, `q_b = 1/√3`; `η_max` in
closed form from the EEI of the EU Ecodesign regulation for circulators (641/2009 as amended by
622/2012: load profile 100/75/50/25 % weighted 0.06/0.15/0.35/0.44 on the reference control curve,
`P_ref = 1.7 P_hyd + 17 (1 − e^{−0.3 P_hyd})`, C20% = 0.49; `circulator_eei`). Defaults H0 8.5 m,
Qmax 6 m³/h, n_min 0.35, P0 4 W (assumptions typical of small EC circulators), EEI 0.23 →
η_max 0.48. Against the catalog pump of the private data along this loop: 10–13 % more power, the
same minimum-flow limit; closed-cycle optimum Vf* within 0.02, COP1 within 0.3 %; season SCOP
5.389 / 4.508 against 5.397 / 4.517 (inverter / on/off), the optimal flow per bin the same (two bins
± 0.1). The examples use the generic pump, and every circulator of the private data when present.
Tests: the generic pump (EEI reproduced, limits, monotonic along a system curve), a CSV round trip,
the loader (registered models only); tests on private data run only where it exists.
`examples/Project.toml`: the examples' environment (the package by `[sources]` path).

## `feature/generic-valves` (D3, 2026-12-11)
The valve models keep their physics (orifice law; load-defined superheat reference with the
saturation complementarity; bulb-pressure thermostatic characteristic); their defaults no longer
come from data sheets. `ElectronicValve(; C, SH_close = 2, SH_min = 3, SH_max = 5, …)`: `C` required;
`ElectronicValve(r, Q, Te, Tc; opening = 0.6, kw...)` sizes it so the duty passes at 60 % opening
(assumption). `ThermostaticValve(; k, p0 = 0, b = 0, SS = 3, OS = 4, scale = 1)`: `k` required;
`ThermostaticValve(r, Q, Te, Tc)` sizes it for the rated duty (typical SS 3 K, OS 4 K; no spring
offset or inlet-pressure term). `thermostatic_scale(…; valve)` needs the valve. Product parameters as
private data (`load_data(:valve, name)`), with catalog checks there (`checks/valve_capacities.toml`,
run by test/private_data.jl only where present). Tests: the generic valves (sizing, closing at SS,
linear opening, bulb slope, AD); the closed cycle with sized generic valves (the undersized case at
≈ 4.5 kW fully open). Examples: `valve_cases()` the generic valves (heat-pump and high settings,
thermostatic) and every private valve (a thermostatic one rescaled to the duty); each case through
`invokelatest` (the cases have different types: a closure over a valve from `load_data`, not
inferred, made the study's inference not finish; `valve_case` builds the closures behind a function
barrier).

Results, generic against the private fits (which reproduce 6b and 6c exactly):
- closed-cycle optimum, COP1* against the perfect control at Tb 8 / 0 / −5 °C: electronic high
  settings −1.94 / −0.88 / −0.70 % (fits −1.82 / −0.80 / −0.64 %), heat-pump settings −0.11 / −0.02 /
  −0.01 %, thermostatic −1.37 / −0.55 / −0.44 % (−1.37 / −0.58 / −0.49 %); superheats and Vf* alike;
- season SCOP (inverter / on/off) against the perfect control: high settings −2.77 / −1.28 %
  (−2.59 / −1.17 %), heat-pump settings +0.05 / −0.07 %, thermostatic −0.50 / −0.88 % (−0.45 / −0.86 %):
  the conclusions of 6b and 6c hold with generic valves (the thermostatic valve's lower superheat at
  part load comes from the bulb physics, not from the fitted constants).

## `feature/generic-scroll` (D4, 2026-12-11)
User decision: the generic scroll compressor from the parameters identified by Cuevas et al.
(2010, Appl. Therm. Eng. 30, 605–615) for a hermetic R134a scroll of 28.8 m³/h: built-in volume
ratio 2.609, proportional loss 0.347, constant loss 223 W (scaled with the displacement:
`with_displacement`); leakage from their volumetric efficiency, linear from ≈ 1 at a pressure ratio
of 1.3 to 0.83 at 9.7 (`c_leak = 0.17/8.7`, `n_leak = 1`); `ξ = 0.07` assumed. Alternatives considered:
Dardenne et al. (2015; R410A vapour-injection scroll of 5.3 m³/h: volume ratio 3.34, losses 0.0596 and
386 W) is 4–12 % less efficient than the manufacturer fit at our size; an interpolation between the
two would not be a published set.
At 5.8 m³/h, R290, against the manufacturer fit (private data): overall efficiency 0.69–0.71
against 0.65–0.68 in the heat-pump range (0.66 against 0.58 at a pressure ratio of 2), volumetric
efficiency within 0.006. Season (Stockholm bins, perfect superheat control, saturated liquid, η 0.3
pumps): inverter SCOP 5.984 against 5.430 (+10.2 %), on/off 4.769 against 4.501 (+6.0 %); inverter over
on/off +25 % against +21 %: the constant (torque) loss, scaled down to a small size (≈ 45 W against
≈ 120–130 W), weighs least at low speed. Absolute COPs with the generic compressor are optimistic;
comparisons at the same compressor hold (valves, pumps, charge, optimal flow). The manufacturer fit:
private `compressors.toml` (with its Vs), its points checked by test/private_data.jl where present.
Examples: `scroll_model(r; base = SCROLL_BASE)` resizes any scroll to the machine,
`part_load_season(…; scroll)` (on/off without, inverter with the drive efficiency: `with_drive`).
Tests: the generic scroll (Cuevas' volumetric efficiency, `with_displacement`, a plausible overall
efficiency); the private fit's three manufacturer points only where present.

## `feature/plate-void-fraction` (7d, 2026-12-11)
Question: 7b's inverter result (charge as an input: Rouhani–Axelsson −7.7 % SCOP, homogeneous
+0.7 %) rests on the void fraction at low mass flux. Finding: 7b applied Rouhani–Axelsson's
*upward* drift to the *down-flow* condenser; in down-flow buoyancy holds the vapour back, and the
condenser's rising holdup at low speed (176 → 223 g) was an artefact. User decisions: (1) Bhagwat &
Ghajar (2014) as the new default (direction-aware, any inclination); (2) Rouhani–Axelsson with the
drift sign of the flow direction and (3) a falling-film model as cross-checks; (4) BG as published,
a plate variant as a cross-check.
Literature: Buscher 2021 (Exp. Therm. Fluid Sci. 126, 110380): corrugation Froude number
Fr = c²/(g 2a): Fr > 1 swirl dominates, homogeneous up to α_hom 0.7; Fr < 1 buoyancy and flow
direction matter. Our condenser Fr ≈ 0.2 (x 0.5) – 0.65 (x 0.9) at design, lower at part load;
evaporator Fr ≈ 5. Asano et al. (neutron radiography, plate exchangers, up-flow): void below
homogeneous. Dickes et al. 2017 (ECOS, ORC BPHEs, measured charge): Hughmark best,
homogeneous/Zivi lowest. Will, Schnabel & Köhler GL2022/GL2024 (R290 BPHE charge; paywalled).
Code: `void_fraction(model, x, sat, G, flow)`, `sat = (ρl, ρv, σ, μl)` (`saturation_props`),
`flow = (dir, b, ϕ, Dh)` (`plate_flow`: Dh = 2b; `line_flow`: Dh = D; `UPFLOW`); evaporator up-flow,
condenser down-flow, lines up-flow. `RouhaniAxelsson(; directional = false)`; `FallingFilm(; upflow)`
(Nusselt film, never below homogeneous: at R290's density ratio it reduces to homogeneous in
down-flow); `corrugation_froude`. `BhagwatGhajar(; Re_t = 1000)` (Int. J. Multiphase Flow 59,
186–205, Eqs. 1, 8–20; the default of `ChargeModel`, `refrigerant_charge` and the examples): θ from
the flow direction (±90°), C₁ 0.4 for a plate gap, 0.2 for pipes; implicit in α (bracket, then two
Newton steps: exact AD derivatives). `Re_t`: the Reynolds scale of C_o's laminar–turbulent blend
(1000 in the paper); `Re_t = 200` a plate variant (assumption: chevron channels mix from Re
100–400, no parabolic profile).
BG in our plates: Re_tp ≈ 10³ (G 5–15, Dh 4 mm), in the blend, C_o 1.3–2 (laminar pipe profile).
Up-flow (evaporator) far below homogeneous (0 °C, G 5, x 0.1/0.5/0.9: 0.32/0.75/0.93 against
0.85/0.98/1.00), against Buscher's Fr > 1 (≈ homogeneous); down-flow (condenser, 40 °C, G 5): above
homogeneous at low quality (0.83 against 0.63 at x 0.1), slightly below above x ≈ 0.3 (0.90 against
0.94 at 0.5). α rises with G in down-flow (C_o falls with Re faster than the drift fades).
Season bug fixed: `speed_for`'s first Newton step went far below the minimum speed (0.04 from 1 at
15 °C); with the charge as an input the cycle did not solve there and the 15–16 °C inverter bins
(≈ 670 h) were lost. Now kept within `SPEED_RANGE`; the saturated reference unchanged, every season
38/38 bins (the earlier handoff figures may have lacked them).
Inventory bug fixed (test first): the plate ports took the channels' flow direction. In down-flow at
low G a drift model holds vapour stagnant as `x → 0⁺` (BG: α(0⁺) ≈ 0.89 at G 5.3, |U_gm| > C_o U_m;
physical in the channels, a drained film like `FallingFilm`'s 0.90), so the outlet port jumped from
liquid to 89 % vapour as the outlet turned two-phase: the charge-input cycle at the BG design charge
settled at 4.33 K instead of 3 K. The port columns are horizontal (`port_flow`: dir 0, Dh the port
diameter, the mass flux at the port mouth); every model now returns its 3 K at the design charge.
Results (after both fixes): design charge (3 K at B0/W35) and season SCOP (generic scroll,
Stockholm bins, perfect superheat control) against saturated liquid (inverter 5.984, on/off 4.769):

| case | charge g | inverter | on/off | flash gas h (inv.) | mean ΔTsub K (inv./on-off) |
|---|---|---|---|---|---|
| fixed ΔTsub 3 K | – | +0.90 % | +0.81 % | 0 | 3.00 / 3.00 |
| Bhagwat–Ghajar | 299 | −0.99 % | +0.68 % | 3829 | 0.15 / 2.36 |
| BG plate, Re_t 200 | 280 | +0.22 % | +0.67 % | 2402 | 0.41 / 2.35 |
| RA upward (7b) | 399 | −6.89 % | +0.76 % | 4920 | 0.00 / 2.76 |
| RA flow direction | 271 | −0.65 % | +0.75 % | 4048 | 0.12 / 2.67 |
| falling film (RA up in the evaporator) | 287 | −0.71 % | +0.73 % | 3820 | 0.14 / 2.61 |
| homogeneous | 282 | +0.76 % | +0.85 % | 0 | 1.51 / 3.19 |

Closed-cycle optimum (`tb_case`, nominal speed) at Tb 8 / 0 / −5 °C, COP1* against saturated:
fixed 3 K +0.96 / +0.93 / +0.94 %; every design charge +0.55 … +0.89 / +0.89 … +0.95 / +0.88 …
+1.00 % (subcooling 1.6–2.7 / 2.8–3.1 / 2.7–3.3 K): at full speed the void model hardly matters.
Charge curve at B0/W35 (COP1 against the design charge's, 0.6 … 1.6 ×): all models alike, flash gas
below 0.9 × (−1.2 … −3.0 % at 0.9, −4 … −9 % at 0.8), the optimum at ≈ 1.1 × (+0.3 %), −0.6 … −1.3 %
at 1.3 × (RA upward −9 %, no cycle from 1.4 ×: its condenser floods), −5 … −9 % at 1.6 ×.
Conclusion: 7b's −6.9 % inverter penalty comes from the upward drift in the down-flow condenser.
With every direction-aware model the critically charged unit is within −1.0 … +0.8 % of saturated
liquid (inverter) and +0.7 … +0.9 % (on/off); design charge 271–299 g (399 g with 7b's model). The
spread follows the evaporator's holdup at part load (models that hold more liquid there at low G
leave the condenser short: flash gas). BG as published (laminar C_o in the evaporator) is the most
pessimistic of them; its plate variant is close to homogeneous.
Tests: Bhagwat–Ghajar (direction, equal densities, AD), the plate variant, the inventory continuous as the outlet turns two-phase; `@inferred` on the default.

## `perf/explicit-vapour-states` (step A, 2026-12-12)
Question: what a simplified cycle would save. Measured (closed cycle, R290, Tb 0 °C, 19 unknowns):
residual 143 µs (Clapeyron), 15.5 µs with the spline backend at the same COP1 (to 1e-7; vapour
density 2e-8, dew enthalpy 5e-5 J/kg; also at Tb 8 / −5 °C and minimum speed); without the
refrigerant Δp 128 µs (−11 %). The cost was in the properties: two thirds in the condenser, the
rest mostly the compressor, in composite property operations. User decision: speed up the
Clapeyron path without changing the physics, keep Clapeyron as the reference for the spline
backend; then D1 from the standalone evaporator.

Library (pure-fluid `ClapeyronRefrigerant`; blends keep the previous path):
- `vapour_Tv_flash(r, p, y, :h | :s; n)`: superheated vapour at (p, h) or (p, s) by Newton in
  (T, ln v) on Clapeyron's `∂2f` (Helmholtz energy, gradient, Hessian: p, h, s and their partials,
  0.5 µs), from the saturated vapour; machine precision in 4–5 steps; below the dew point (solver
  iterates) linear along the isobar with the dew cp (C¹; was a clamp at T_dew). Used by
  `vapour_T_ph` (condenser discharge temperature: 26.6 → 6 µs) and `vapour_h_ps` (isentropic
  compression: Clapeyron's p–s flash 30.8 → 5.4 µs).
- `saturated_props(r, p)` → `(Td, Tb, hd, hb, ρd, ρb, cpb)` from one saturation evaluation (the
  separate calls each solved it again): condenser zones, subcooling zone, `LongoJH`/`Longo2010`.
- `vapour_props_pT(r, p, T)` → `(ρ, μ, λ, cp)` from one volume solve (desuperheating zone).
- `_T_sat_superanc` (dew/bubble temperature at a pressure): Newton in 1/T, value and slope from
  one dual evaluation, the triple-point guess from `ptriple`: 2.75 → 0.96 µs, exact (p_sat(T_dew)/p − 1
  ≤ 1e-15), AD derivative unchanged.
- `compression_state` used two Newton steps for the suction pressure drop also when Δp = 0 (four
  property calls): now `_suction_state` (shortcut at Δp = 0, the same steps otherwise).
Results: residual 143 → 46 µs (evaporator 15.6, compressor 9.5, condenser 20.8; spline 17.7), solve
from a nearby point 14.7 → 6.7 ms, COP1 unchanged (to 1e-15); season (Stockholm bins, Clapeyron,
run without compilation) ≈ 68 → 27 s, SCOP 5.984 / 4.769 unchanged. Left: CoolProp transport
(μ, λ ≈ 1.5–2.5 µs each), the evaporator's two volume solves and its pressure-drop correlation.
Tests: the flashes against the (p, T) functions and Clapeyron's p–s flash, the continuation below
the dew point (C¹), AD in h and p against central differences, the dew temperature (exact, dT/dp),
`saturated_props` and `vapour_props_pT` against the separate calls. JET: the new functions clean with
Float64 and Dual arguments. Test suite 290 → 299 s.

## `feature/dynamic-evaporator` (D1, 2026-12-13)
Library (`src/dynamics/evaporator.jl`; solver in the extension `OptimalGshpFlowOrdinaryDiffEqExt`,
weak dependency `OrdinaryDiffEqRosenbrock`: `simulate`, Rodas5P with a finite-difference Jacobian):
`DynamicEvaporator` (moving boundary, two zones, pure fluid, no refrigerant Δp; void model at a
reference mass flux, Jensen's invariant mean void), `BulbTXV` (bulb lag τ), `PIValve` (PI on a
lagged superheat sensor, smooth clamp, back-calculation anti-windup), `EvaporatorValveLoop`
(scroll compressor at `speed(t)`, fixed `pc` and liquid `h_in`, brine `Ts_in(t)`), `dynamics!`
(refrigerant mass matrix from the ForwardDiff Jacobian of the zones' conserved quantities; walls
exchanged at the mean temperature as the boundary moves), `steady_residual!`, `loop_state`.
Heat transfer: each zone's steady ε-NTU resistance split between brine–wall and wall–refrigerant
by 1/h; brine quasi-steady, its properties at the zone mean (fixed point). At steady state the heat
flows equal the steady `Evaporator` without refrigerant Δp: two-phase 0.005 %, superheat (after
matching its density convention) the same; brine outlet 1e-4 K.
Example `examples/dynamic_evaporator.jl` (`reference_point`: steady cycle without refrigerant Δp,
`evaporator_loop`, `steady_state`, `step_response`, `linear_eigs`). Default machine, Tb 0 °C, 0.6 ×
design brine flow:
- TXV (generic, 3 + 4 K): steady superheat 6.45 K, Te −9.96 °C. Brine step −0.3 K: superheat dips
  0.56 K, settles in ≈ 100 s (0.3 s of computing for 15 min). Brine step −2 K: the evaporating
  pressure falls at once while the bulb lags, the valve opens (bulb superheat up), liquid floods the
  evaporator: ξ → 1, superheat 0 within 4 s: the two-zone model ends (zone switching, D3, needed for
  large transients).
- Linearised stability (eigenvalues of `dynamics!`): TXV τ 20 / 40 / 80 s, brine inlet −2.3 …
  −10.3 °C (Te down to −17 °C): stable everywhere (τ 20 s: a damped oscillation, period 70–230 s;
  40–80 s: real, slowest 13–40 s). PI valve (Kp 0.02–0.2 /K, Ti 60 s, τs 10 s, setpoint 3.5 and
  2 K, same brine range): stable everywhere, oscillatory mode period 9–30 s, ζ 0.35–0.5.
  No hunting in the model as built.
- Inference: a closure around a reassigned Newton variable left `_twophase_heat` un-inferred, the
  first eigenvalue scan with the PI valve hung (39 min); now top-level helpers (Float64 Newton, one
  final step in the argument type). Run scans per case at top level, logged.
Tests (`test/dynamics.jl`, spline R290): steady state (Newton), dx/dt = 0 there, the steady ε-NTU
identity, the mass matrix's balances in a transient (mass and energy, 1e-8), settling at the new
steady state after a brine step, PI valve at its setpoint; `@inferred loop_state`. 18 s locally
(fresh session after tv_state); full suite 318 s.
JET: Clapeyron's superancillary saturation returned `Union{Float64, Dual}` for a Dual pressure
(Float64 NaN branch), so the mass matrix (ForwardDiff through `_conserved`) dispatched at runtime;
`saturation_T` and the non-superancillary fallback now convert to the argument type (test in
`test/tv_state.jl`). `dynamics!`, `loop_state`, `steady_residual!` clean for both valves.
Next (user, 2026-12-13): zone switching (superheat zone collapse / reappearance, floodback cycles of
the TXV) and a sensor dead time, in a new branch; then rerun the steps and the low-Te cases for
hunting. MSS gain law and the closed-cycle dynamics (D2) after.

## `feature/zone-switching-dynamics` (2026-12-13)
Library: `EvaporatorMode` (`TwoZone`, `Flooded`); flooded = one two-phase zone over the plate,
outlet quality `x_out` (state `h_out` below the dew enthalpy; the mean density extended C¹ above
x = 1 for trial steps), compressor on the homogeneous suction density; `ξ ≡ 1`, `Tw2` follows `Tw1`
(constant state vector). `switch_condition` / `switch_mode!`: to flooded at ξ = 1 − δ, back at
x_out = 1 with a superheat zone 2δ (hysteresis); inventory error per switch O(δ) (0.09 / 0.18 % at
δ = 1e-3; limit cycle unchanged at δ = 1e-4). `simulate` (extension) switches with a
ContinuousCallback; `sol.prob.p` is the `SwitchedLoop` (switch times, `mode_at`, `loop_state`).
`SensorDelay(θ; n = 4)`: n first-order lags (Erlang dead time) before the bulb or sensor.
Results (example machine, Tb 0 °C, 0.6 × design flow; inventory 31 g, evaporation ≈ 15 g/s):
- TXV, brine step −2 K: floods 4 s (x_out ≥ 0.98), recovers; −5 K: floods 21 s (x_out 0.70),
  recovers, no oscillation (the bulb superheat never falls below the static superheat).
- Without delay the loops cannot hunt: lumped zones respond as first order (TXV stable for any
  valve size; larger valves are *more* damped). The delay supplies the phase lag of the distributed
  superheat response.
- TXV with delay (τ 20 s), linear: unstable from θ 20 s at 2× size, θ 10 s at 4× (period 40–100 s).
  Nonlinear (2×, θ 20 s, 0.3 K brine step): limit cycle, period 67 s, floodback 11 s per cycle,
  SH 0 ↔ 7.9 K, Te −11.0 ↔ −9.2 °C, Q 4.19 ↔ 4.49 kW: hunting.
- PI valve (Ti 60 s, τs 10 s): any θ ≥ 5 s destabilises Kp 0.05; stable up to Kp 0.02 (θ 10 s),
  0.01 (θ 20 s).
- Brine inlet −2 → −10 °C at fixed θ: TXV margins *grow* (the bulb gain falls at low Te), PI margin
  shrinks (Re −0.0024 → −0.0005 /s, still stable).
- The hunting results are conditional on θ, a parameter. Where the dead time comes from: fluid
  transport (superheat zone + suction line) is < 1 s here; the main part is the distributed wall
  and vapour along the superheat zone (cells of capacity / conductance in series), which two lumped
  zones collapse into one lag; the bulb/sensor itself is τ. Its growth at low load follows the
  heat-transfer coefficients (boiling with the flux, vapour with the flow), not simply 1/ṁ.
  Next (user, 2026-12-13): let it emerge: superheat zone (wall and vapour) in n cells moving with the
  boundary; identify first order + dead time from step responses at several brine temperatures
  (against a finer discretisation, the literature on evaporator superheat FOPDT fits, and data if
  available); `SensorDelay` then only the sensor line. MSS gain law after.
Tests: boundary continuity of the two configurations (conserved quantities, flow, heat), flooded
mass-matrix balances, state map, a −6 K step floods and recovers to the steady state, delay chain
(27 tests, 21 s). JET clean (switched and plain loops, both valves, with and without delay).

## `feature/superheat-cells` (2026-12-13, merged #107)
Library: `DynamicEvaporator(; cells = N)`: superheat zone in N equal cells moving with the boundary
(states h_1 … h_out, Tw2_1 … Tw2_N; per-cell energy with the inter-cell flows eliminated from the
outlet, ε-NTU per cell from its refrigerant inlet, walls exchanged at the moving cell boundaries).
N = 1 is the previous model exactly (all earlier tests unchanged).
Result (example machine, TXV ×2, τ 20 s, no `SensorDelay`): the distributed superheat zone does
**not** supply the lag. Least-damped eigenvalue −0.217 / −0.219 / −0.220 / −0.221 s⁻¹ for N = 1 /
2 / 4 / 8; open-loop superheat after a 5 % speed step (valve frozen): t10 1.0–1.25 s, t63 3.75 s,
t90 7.25 s for N = 1 and 8 alike. Each cell's wall is fed by the brine in parallel, and the vapour
transport in series is ≪ 1 s, so cells in series add no delay: the plate evaporator's own superheat
response is ≈ 1 s + 4 s here. One zone is adequate (an effect for the ledger: N > 1 changes
nothing). The 10–20 s dead time that makes the loops hunt must come from outside the plate model:
candidates the suction pipe wall between evaporator and bulb (series thermal lag, τ = C_pipe/(h A),
h ∝ ṁ^0.8: computable and flow-dependent), the bulb, and the lumped two-phase zone (front over the
wall). Tests: 3-cell steady state, at rest there, total and per-cell mass-matrix balances (33 tests,
31 s: + 10 s for the N = 3 compile).
Suction line (`SuctionLine`, same branch): the bulb or sensor on the suction pipe wall (1/2" copper,
0.3 m; insulated; n wall segments; vapour quasi-steady, Gnielinski at the current flow);
`sensor_time_constant` = C/(hA). Results (example machine, default PI τs 10 s):
- τ_pipe 5.4 s at the reference point (C 31 J/K); grows at low flow: 5.3 → 7.5 s for brine inlet
  −2.3 → −14.3 °C (Te −9 → −20 °C, ṁ −31 %).
- Linear: all stable. TXV ×1–8, τ 20/40 s: least-damped −0.051 … −0.079 s⁻¹ (without the pipe
  ≈ −0.2), periods 27–107 s; PI Kp 0.02–0.2: stable (slowest mode real, −0.015 s⁻¹). At low Te the
  TXV margin shrinks (×8, τ 20: −0.051 → −0.041 s⁻¹ from −2.3 to −14.3 °C brine): the trend of
  the observation, not the instability.
- Nonlinear: TXV ×8, τ 20, brine −14.3 °C, step −3 K: floods 24 s (x_out 0.55), settles, no limit
  cycle.
So the physical lags in the model (evaporator ≈ 1 + 4 s, pipe 5–8 s, bulb or sensor) give stable,
less damped loops; hunting needs a dead time of 10–20 s or a mechanism not modelled: the minimum
stable superheat (gain rising sharply at low superheat, droplets at the outlet), the two-phase zone
(one lumped wall), the closed cycle (condensing pressure, D2). Tests: suction-line rates against the
hand formula, at rest, time constant (38 tests, 25 s).

## `feature/hunting-indicators` (2026-12-13, merged #108)
Robust approach after the literature check (`docs/dev/hunting-literature.md`): the MSS as an input,
generic nonlinearities, no committed mechanism.
- `MSSLine(; θmin, θmax, Qmin, Qmax)`, `minimum_stable_superheat` (Chen 2008 piecewise line, to
  calibrate). `MistOutlet(line; k)`: below the MSS the temperature reaching the sensor path is not
  in equilibrium, SH_s = SH − k (θ − SH) (smooth floor at 0): the valve-to-sensed gain × (1 + k)
  below the line; energy unchanged. `Tsens` in `loop_state`; delay, suction line, bulb/sensor and
  rest conditions use it.
- `ValveFriction(Δp; τv, w)` on `BulbTXV(…; friction)`: stem state `SH_v` (play operator, smooth
  dead zone), friction band ΔT = Δp / (dp_sat/dT) (Clausius–Clapeyron): 0.87 K at Te −10 °C and
  1.05 K at −17 °C for 10 kPa; `friction_band`.
Results (example machine, suction line):
- PI (Kp 0.05, setpoint 3.5 K), MSS 3 K: stable. MSS 4.5 K: k = 2 hunting (SH 2.95–5.54 K, linear
  mode +0.022 s⁻¹, period 21 s), k = 1 marginal (3.42–4.54 K), k ≤ 0.5 stable.
- TXV with friction 10 kPa (band ≈ 0.9 K), τ 20 s, −2 K brine step: ×1 valve settles (also at
  brine −10 °C); ×2 hunts (SH 1.2–7.8 K; 1.7–7.1 K at −10 °C); ×4 hunts with repeated floodback
  (SH 0–8 K). Without friction ×4 settles. Small steps (0.3 K) inside the band: the stem sticks, no
  hunting (a play operator without integrator).
- Hysteresis is non-smooth: linearised eigenvalues do not see it (zero valve gain inside the band);
  hunting from friction is found by simulation (or a describing function), not by `linear_eigs`.
Tests: MSS line, sensed superheat law, loop with mist, friction band vs dp/dT, dead zone (54 tests).
Next: hunting map over the operating envelope (brine temperature × compressor speed × valve size
and settings), classification by simulation (amplitude of the last half), MSS margin and linear
margin as cheap indicators; stick-slip (static > kinetic friction) if the play operator proves too
mild.

### Low-load hunting with a TXV: first-principles check (2026-12-13)
User's experience: a lab rig with a TXV and an electric heater on the brine setting the load;
hunting below nominal capacity, i.e. at low evaporating temperature (fixed compressor). Literature
in line: Mithraratne & Wijeysundera 2002 (water-heated, TEV: amplitude grows with decreasing load);
Danfoss (TXV unstable below ≈ 70 % of capacity); Elliott & Rasmussen 2010 (measured flow-to-
superheat gain ≈ 5× higher at low flow). Checks in the model (default machine, speed 1, brine flow
0.6 × design, suction line, TXV ×1, bulb τ 20 s):
- Loop gain: evaporator gain dSH/dṁ 5.7 → 7.2 K/(g/s) (ṁ 18.8 → 11.6 g/s, brine +3.7 → −12.3 °C;
  ∝ ṁ^−0.5, much weaker than Elliott's measurement); the TXV gain falls 5.0 → 3.85 g/s/K with the
  bulb slope dp_sat/dT: the product stays ≈ 28. Linear margin −0.082 → −0.069 s⁻¹, period 48 →
  102 s. The "valve oversized at part load" argument does not hold at the linear level for a TXV.
- Friction: a friction force is a constant band in flow units (ΔT ∝ 1/(dp/dT), valve gain ∝ dp/dT)
  while the flow falls: relative hysteresis ∝ 1/ṁ. Threshold for hunting after a −2 K brine step
  (play operator): Δp between 40 and 80 kPa at brine +3.7 °C, between 20 and 40 kPa at −14.3 °C;
  at the onset the band is ≈ 80–160 % of the flow in both. Mithraratne's measured TEV loop is
  ≈ 0.4 bar wide (their Fig. 9, read roughly), i.e. ±20 kPa: near the low-load threshold.
  Supports friction-relative-to-flow as a first-principles low-load mechanism; amplitudes with a
  play operator are small (0.2–0.6 K) — stick-slip (static > kinetic friction, Mithraratne's
  "snap") is the next refinement.
- The PI + MSS(Q, Te) map only reproduces its input (hunting where SH < MSS): an MSS dependence on
  Te is a calibration, not an explanation.

### Stick-slip, plant gain, a first-principles MSS (2026-12-14)
- `ValveFriction(Δp; Δps)`: static (breakaway) and kinetic friction, a sliding state σ: the stem
  snaps by H_s − H_k at breakaway. Result: no stronger hunting — TXV ×1, kinetic 10–20 kPa, static
  2–3 ×, brine +3.7 / −14.3 °C, −2 K step: all settle. A stuck valve lets the evaporator settle
  and the snap stops inside the band; sustained stick-slip cycles need integral action (PI + sticky
  valve), which a TXV has not. Friction hunts a TXV only where its loop gain is already high (×2).
- Evaporator gain along a superheat sweep (fixed compressor speed, brine): dSH/dṁ rises ≈ 4× as
  the superheat falls (brine −2.3 °C: 7.4 K/(g/s) at 2–3 K, 1.9 above 9 K): the short superheat
  zone. Near low superheat the gain is ≈ 1.7× higher at cold brine (−14.3 °C: 11.3 at 1–2 K,
  +3.7 °C: 6.7). (Elliott & Rasmussen's measured trend with flow is not comparable: their valve
  sweep changed the flow 2.25×, ours ≈ 25 % at fixed compressor speed.)
- First-principles MSS (no MSS input): PI (Kp 0.05, Ti 60 s, τs 10 s), suction line, linear
  margin vs setpoint: the margin shrinks below ≈ 2.5 K, more at cold brine; unstable only at brine
  −14.3 °C (Te −20.6 °C, 2.8 kW) for setpoints ≤ 1.5 K (warm brine stable down to 1 K). The trend
  of practice (hunting at low evaporating temperature) from the plant gain alone; absolute values
  low against measured MSS (3–14 K): the two-zone model has no mist / distributed dryout near zero
  superheat, which would raise the outlet sensitivity further.

### The standard map: predicted MSS lines (2026-12-14)
`examples/hunting_map.jl`: `mss_map(r, ref, family)` — at brine inlet B−5/B0/B5/B10 × relative
compressor speed 1.0/0.75/0.5 (condensing side at the reference point), the setting is lowered
6 → 0.5 K in 0.5 K steps (Chen 2008 / Shang 2015 procedure); linear pre-screen (`linear_eigs`),
then simulation (−0.5 K brine step, 2400 s) from the first linearly unstable setting down until the
superheat leaves ±0.5 K (last 600 s). Families: `pi_setting(r; Kp, Ti, τs)` (EEV setpoint),
`txv_setting(r; scale, τ, friction)` (TXV static superheat). No MSS input: suction line, `NoMist`.
Minimum stable setting [K] (EEV, Ti 60 s, τs 10 s; "–": stable down to 0.5 K):

| Kp | speed | B−5 | B0 | B5 | B10 |
|---|---|---|---|---|---|
| 0.05 | 1.0 | – | – | – | – |
| 0.05 | 0.75 | 2.0 | 1.5 | – | – |
| 0.05 | 0.5 | 2.5 | 2.5 | 2.0 | 2.0 |
| 0.1 | 1.0 | 1.5 | – | – | – |
| 0.1 | 0.75 | 2.5 | 2.0 | 2.0 | 1.5 |
| 0.1 | 0.5 | 2.5 | 2.5 | 2.5 | 2.5 |
| 0.15 | 1.0 | 1.5 | 1.5 | – | – |
| 0.15 | 0.75 | 2.0 | 2.0 | 2.0 | 2.0 |
| 0.15 | 0.5 | 2.5 | 2.5 | 2.5 | 2.5 |

TXV (τ 20 s): ×1 stable down to static superheat 0.5 K everywhere (superheat 2.2 K at B−5, 50 %;
margin shrinking toward low setting and low Te); ×2 hunts at B−5, 50 % speed below static 1.0 K
(superheat 1.85 K, fluctuation 2.5 K p-p), stable elsewhere.
- The linear pre-screen agrees with the simulation at all but two points (Kp 0.1 B0 and Kp 0.15
  B5 at full speed: linearly unstable at 1.0 / 0.5 K but limit cycles within ±0.5 K): simulations
  are needed only near the linear boundary.
- **Trend:** the MSS rises at part load (lower speed) and at low brine / evaporating temperature,
  and with the controller gain: the mechanism is the loop gain — the evaporator gain dSH/dṁ rises
  at low superheat, low flow and low Te, the valve gain per unit opening is fixed (EEV) or falls
  less than the plant gain rises. Agrees with Mithraratne 2002 (TEV hunting grows with decreasing
  load and static superheat), the Danfoss turndown rule (TXV unstable below ≈ 70 % capacity) and
  the user's rig (TXV, hunting below nominal capacity at low Te).
- **Opposite to the measured MSS lines** of Chen 2008 (MSS rising with load, 3.2 → 6.5 K),
  Shang 2015 (lower at part load) and Will 2025 (8–14 K, highest at high speed): those are set by the outlet two-phase fluctuations near
  zero superheat (mist, dryout front), which grow with heat flux, and are absent from a two-zone
  model. Two mechanisms with opposite load dependence; the model predicts the loop-gain one, the
  outlet one needs a mist/dryout outlet model or a measured MSS line (`MistOutlet`, calibrated).
  Absolute levels (0.5–2.5 K) are below the measured ones for the same reason.
- Rig finding (TXV friction): the friction band is a pressure, constant in flow units, so it is a
  larger fraction of the flow at low load (threshold for hunting ≈ halves from brine +3.7 to
  −14.3 °C, see above); with linear margins also shrinking at low Te both point the same way.
Next: open the PR; then the outlet mechanism (a distributed dryout / mist outlet, or a Huelle-type
fluctuation input scaled with heat flux) so that both branches of the MSS line are predicted.

### Dryout in the two-phase zone, quasi-steady (2026-12-14, `feature/dryout-outlet`)
Literature (docs/dev/hunting-literature.md): Gruhle & Isermann 1985 (α(x) drop at dryout as a switch:
outlet fluctuations), Claesson 2005 (plate, R134a: mist zone inferred, x_dryout(Bo X_LM); at R290
boiling numbers x_dryout ≈ 1), Kim & Mudawar 2013 (tubes, 0.80–0.84 extrapolated): uncertain, hence
a parameter. `DynamicEvaporator(; x_dryout, cooper)`: below x_dryout a mist part at the
high-quality end of the two-phase zone with the saturated-vapour coefficient, its share from the
quasi-steady quality profile (no new state; inventory unchanged; x_dryout = 1: the previous model).
Results (PI 3.5 K, brine −2.3 °C): x_d 0.95 / 0.9 / 0.85 / 0.8 → wetted share of the zone 0.74 /
0.53 / 0.38 / 0.27, Te −0.7 / −1.6 / −2.6 / −3.8 K, capacity −3 / −6 / −10 / −14 %. Map (PI Kp 0.1):
**the mean dryout stabilises**: x_d 0.9 MSS < 0.5 K everywhere (linear 1.0 K at B−5/B0, 50 %, the
limit cycle within ±0.5 K), x_d 0.8 linearly stable down to 0.5 K everywhere (B−5, 50 %: maxRe
−0.0082 at 0.5 K, against +0.0026 at x_d 0.9 and an MSS of 2.5 K without dryout). Mechanism: near
the outlet the mist part and the superheat zone have similar (gas) coefficients, so the flow shifts
the high-α boiling front upstream, not at the outlet: the outlet temperature becomes less sensitive
to the flow (and lowering the setting gains little capacity: +0.9 % from 3 to 0.5 K at x_d 0.8,
+8.5 % without dryout). Consequence: the destabilising outlet branch of the measured MSS lines
cannot come from the *mean* dryout; it must come from the fluctuating dryout front (Huelle; Gruhle &
Isermann's switch), which an averaged moving-boundary model cannot have.
Next: a distributed outlet (finite volumes over the high-quality end and the superheat zone with
α(x) dropping at dryout) to test whether a self-sustained fluctuation of the dryout front appears,
its dependence on the discretisation (an artefact check), and its amplitude at the sensor.

### Distributed outlet: finite-volume study model (2026-12-14, `feature/distributed-outlet`)
`examples/distributed_outlet.jl` (a study model for the hunting mechanism, not a system component):
the plate channel in n finite volumes (uniform pressure, upwind cell enthalpies, cell inventories
from the void model over each cell's quality interval as `DynamicEvaporator`, Cooper boiling →
vapour coefficient over a quality width w at x_d, walls per cell, quasi-steady counter-flow brine,
suction-line node, PI valve); FBDF with a wall-clock limit (Rodas5P too slow through floodback).
Results at B−5, 50 % speed, PI Kp 0.1 (the moving-boundary MSS: 2.5 K):
- Steady states agree with the moving-boundary model (brine −2.3 °C, 3.5 K: Te −9.38 / −9.33 °C,
  Q 4440 / 4450 W, dew point 0.896 / ξ 0.893; with x_d 0.9: Te −10.96 / −10.93 °C, Q 4180 / 4185 W).
- **The void model decides the hunting**: with homogeneous density (no slip) the finite-volume loop
  and the moving-boundary loop are both stable down to 2.0 K (oscillatory mode −0.056 / −0.062 1/s);
  with the slip model (Bhagwat–Ghajar) both hunt: linear boundary 2.5–3.0 K (finite volumes; maxRe at
  3.0 K: −0.012 / −0.003 / −0.0035 for n = 10 / 20 / 40, at 2.5 K: +0.0028 / +0.013 for n = 10 / 20;
  period ≈ 45 s), moving boundary ≈ 2.5 K. The liquid hold-up of the two-phase zone (slip) is the
  physical input that sets the loop-gain MSS, more than the discretisation.
- Limit cycle at 2.5 K (n = 20): outlet superheat 0–4.2 K, sensed 2.1 K p-p, the dew point reaching
  the outlet (floodback); n = 10: 0.64 K (sensed 0.30 K) — the amplitude follows the linear growth
  rate near the boundary; n = 40 aborted in the floodback (step size collapse).
- With the dew-point switch only (x_d = 1, w = 0.02) no self-sustained fluctuation at stable
  settings (n = 10/20/40). Dryout (x_d 0.9, w 0.02 / 0.005) in the closed loop: the integration
  breaks down ≈ 30–60 s after switching it on (all rates NaN): with slip, the cell capacity
  ∂U/∂h − h ∂M/∂h of a cell whose quality interval reaches the dew point can vanish (the inventory
  jumps from two-phase to vapour density inside the cell): the upwind-enthalpy formulation is
  ill-posed there. Open: a formulation with cell-mean states (or a smoothed inventory at the dew
  point) before the dryout-front question can be answered with this model.

### Void-model sensitivity of the MSS map (2026-12-14)
`pi_setting(r; void)`; moving-boundary map, PI Kp 0.1. Two-phase zone at the reference point (PI
3.5 K, brine −2.3 °C, ξ 0.893): mean void / mean density / two-phase charge — Homogeneous 0.990 /
13 kg/m³ / 5.6 g; Zivi 0.962 / 28 kg/m³ / 12.1 g; Rouhani–Axelsson 0.890 / 66 kg/m³ / 28.4 g;
Bhagwat–Ghajar 0.891 / 66 kg/m³ / 28.4 g. Minimum stable setting [K] ("–": < 0.5 K):

| void model | speed 1.0 (B−5…B10) | speed 0.75 | speed 0.5 |
|---|---|---|---|
| Homogeneous | – – – – | – – – – | – – – – |
| Zivi | – – – – | – – – – | 1.0 1.0 1.0 – |
| Rouhani–Axelsson | 1.5 – – – | 2.0 2.0 2.0 1.5 | 2.5 2.5 2.5 2.5 |
| Bhagwat–Ghajar | 1.5 – – – | 2.5 2.0 2.0 1.5 | 2.5 2.5 2.5 2.5 |

The MSS rises monotonically with the liquid hold-up of the two-phase zone (5.6 → 12 → 28 g):
the inventory is a storage between the valve flow and the dew-point position (a change of the inlet
flow first fills or drains the liquid before the boundary moves), a lag in the loop that a PI
controller tuned on the gain alone does not see. Rouhani–Axelsson and Bhagwat–Ghajar (both slip
models in common use) give the same hold-up here and the same map; the drift-flux/slip models are
the physically appropriate class, so the prediction is robust within it, but a measured evaporator
charge (or a plate-specific void correlation) is the calibration point that matters most for the
absolute MSS. Next: the hold-up as the named uncertainty of the map; the finite-volume dryout fix only
if the outlet branch is needed.

### Local two-phase coefficient along the plate (2026-12-15, `feature/local-twophase-htc`)
Question (user): the two-phase zone is one zone with a coefficient fitted on zone-averaged data; can
the variation of the local coefficient within it shape the hunting? The finite-volume study model
applies Cooper locally (per cell, at the local wall superheat; Claesson 2005 Part IV found local plate
coefficients best correlated by nucleate boiling, Cooper or Tran); `fv_loop(...; phi)` multiplies it
by a quality shape φ(x) (mean 1 over x = 0.2–1, same capacity): `phi_amalfi` (rise to a peak at
x = 0.1, then down to 40 % of it at x = 1: the local IR data of Amalfi et al. 2016, R245fa plate,
about half the peak at x ≈ 0.2–0.45) and `phi_convective` (increasing, as the convective term of
averaged plate correlations). B−5, 50 % speed, PI Kp 0.1, n = 20, simulated (−0.5 K brine step,
fluctuation over the last 400 of 900 s):

| shape | 3.5 K | 3.0 K | 2.5 K | 2.0 K |
|---|---|---|---|---|
| Cooper | stable | stable (0.03 K sensed) | hunting (2.02 K, floodback) | hunting (2.02 K) |
| Amalfi-like | stable | stable (0.02 K) | hunting (1.99 K) | hunting (2.00 K) |
| convective | stable | stable (0.09 K) | hunting (2.06 K) | hunting (2.04 K) |

The MSS (2.5–3.0 K), the amplitude and the steady state (Te within 0.05 K, dew point 0.797–0.798)
do not depend on the shape. Why: the boiling coefficient (≈ 1800–3600 W/m²K along the zone) is in
series with the brine (≈ 3200) and self-regulating (Cooper, h ∝ q^0.67: where it is lower the wall
superheat and the flux rise); the outlet dynamics are set by the liquid hold-up and by the contrast
at the dew point (boiling vs vapour ≈ 144 W/m²K, 10–25 ×), which every shape keeps. Only a drop
to vapour-like values *before* x = 1 (dryout) changes the picture (mean dryout: stabilising).
Conclusion: the zone-averaged coefficient of the moving-boundary model is adequate for the hunting
prediction; local variation within the wetted two-phase region is a second-order effect.
Local BPHE data at our conditions (Longo et al. 2022, R32/R410A, T_sat 10 °C, G 10–39 kg/m²s): the
coefficient *rises* with quality (the `phi_convective` shape: no effect on the MSS) up to dryout
inception at x ≈ 0.9–0.95 (earlier at lower mass velocity), then drops steeply. This supports a
dryout quality ≈ 0.9 at our low mass fluxes (G 4.5–13) — the case the quasi-steady split predicts
to be stabilising; the moving dryout front itself remains the open question.

### Finite volumes, cell-centred (2026-12-15, `feature/fv-cell-centred`): dryout resolved
Reformulation of `examples/distributed_outlet.jl`: cell-centred enthalpies with the *local* void
fraction at the cell's quality (instead of the mean over each cell's quality interval), blended to
the vapour over ±0.5 % of the latent heat at the dew point: the energy capacity
∂U/∂h − h ∂M/∂h = α′(x)[ρv(1 − x) + ρl x]/(hv − hl) > 0 for any void model (well posed); equilibria
now by Newton continuation in the setting (0.25 K steps), linear margins at each. B−5, 50 % speed,
PI Kp 0.1, slip (Bhagwat–Ghajar):
- **No dryout (Cooper)**: linear boundary n = 10: ≈ 2.0 K; n = 20: 2.75–2.5 K; n = 40: 2.75–2.25 K,
  not monotonic in the setting: the margin depends on where the dew point sits relative to the cell
  faces (staircase of the finite volumes, ±0.25 K); consistent with the moving boundary (2.5 K).
- **Dryout resolved (x_d 0.92, drop width w 0.04; Cooper or `phi_longo`; n = 20 and 40)**: boundary
  2.5–2.75 K, and below it larger growth rates than without dryout (2.0 K: +0.03 / +0.04 1/s against
  +0.002). The moving-boundary quasi-steady split at the same point: stable down to 2.0 K
  (−0.011). **Correction: the "mean dryout stabilises" result of `feature/dryout-outlet` is an
  artefact of the quasi-steady split** (mist part without wall storage, its share algebraic in the
  state); resolved in space and time, dryout does not stabilise, it slightly destabilises at low
  settings. The coefficient shape before dryout (Cooper vs Longo) makes no difference.
- **Sharp drop (w = 0.01 < a cell's quality span ≈ 0.04)**: irregular linear margins (3.0 K
  unstable, 2.75 / 2.5 K stable) and a sustained fluctuation at 3.0 K after a brine step, the dryout
  front jumping between cells: n = 20: outlet 1.00 K p-p, sensed 0.41 K, front 0.852–0.910; n = 40:
  outlet 0.66 K, sensed 0.27 K, front 0.873–0.908. The amplitude shrinks with the cell size (front
  excursion ≈ 1.2–1.4 cells): the signature of a discretisation artefact, as feared for Gruhle &
  Isermann's fluctuation (their 5 Hz cycle in lumped sections). A finer mesh (n = 80) would confirm
  the trend; in any case it stays below the ±0.5 K criterion at the sensor. A physical outlet
  fluctuation (Huelle: droplets, intermittent dry patches) is outside a 1D equilibrium model.
Consequences: (1) the `x_dryout` option of `DynamicEvaporator` (quasi-steady) must not be used to
predict stability (steady capacity only) until it gets a dryout-front state; (2) with dryout at
x ≈ 0.9 (Longo 2022 at our mass fluxes) the predicted MSS stays at ≈ 2.5 K here, set by the liquid
hold-up; (3) the remaining outlet branch (MSS rising with load) is not produced by deterministic
1D physics with sharp α at dryout once the mesh is refined.

### Void-model sensitivity for the thermostatic valve (2026-12-15, `feature/txv-void-sensitivity`)
`txv_setting(r; scale, void)`; TXV ×2 (τ 20 s, the oversized valve that hunts with Bhagwat–Ghajar),
moving-boundary map (static superheat lowered 6 → 0.5 K, B−5…B10 × speed 1.0/0.75/0.5). Only B−5,
50 % speed is ever unstable; linear margin there at static superheat 0.5 K (superheat 1.35 K) / the
minimum stable static superheat:

| void model (two-phase charge) | margin at SS 0.5 K | MSS (static) |
|---|---|---|
| Homogeneous (5.6 g) | −0.053 1/s | < 0.5 K |
| Zivi (12 g) | −0.025 | < 0.5 K |
| Rouhani–Axelsson (28 g) | +0.0022 | 1.0 K (fluctuation 2.5 K p-p) |
| Bhagwat–Ghajar (28 g) | +0.0018 | 1.0 K |

All other points stable for every model. Same ordering as the electronic valve: the liquid hold-up
of the two-phase zone is the destabilising storage for the TXV too; the TXV (proportional, bulb
lag) is less prone than the PI valve (Kp 0.1: MSS up to 2.5 K with the slip models) and hunts only
when oversized, at the lowest load and brine temperature. The finite-volume checks (mesh, resolved
dryout) were done with the PI valve only.

### Mean void at the operating point's mass flux (2026-12-15)
Prompted by Rasmussen et al. (Wen & Mishra 2018, ch. 4: the charge depends strongly on the void
fraction; over a wide range evaluate it at the condition): `DynamicEvaporator` evaluates the mean
void at a fixed `G_void` (the design point, ≈ 9–10 kg/m²s); `mss_map(...; local_void = true)` uses
the operating point's channel mass flux instead (4.0–13 kg/m²s; Bhagwat–Ghajar). Lower mass flux,
more slip, more liquid hold-up at part load. Minimum stable setting [K] (B−5 / B0 / B5 / B10):

| | speed 1.0 | 0.75 | 0.5 |
|---|---|---|---|
| PI Kp 0.1, fixed G_void | 1.5 – – – | 2.5 2.0 2.0 1.5 | 2.5 2.5 2.5 2.5 |
| PI Kp 0.1, local G_void | 1.5 – – – | 2.5 **2.5** 2.0 1.5 | 2.5 2.5 2.5 2.5 |
| TXV ×2, fixed G_void (static SH) | – – – – | – – – – | 1.0 – – – |
| TXV ×2, local G_void | – – – – | – – – – | **1.5 1.0 1.0** – |

The part-load hunting region grows (for the TXV from one point to three at 50 % speed): the
load dependence of the hold-up reinforces the low-load trend (and the user's TXV rig observation).
A modest correction; for the system model the mean void should follow the mass flux (a
time-varying mean void, or at least per operating point) — a candidate library change.

### Gain schedule for the superheat PI (2026-12-15, `feature/gain-schedule`)
`kp_schedule(r, ref; SH_set, Ti, τs)` in `examples/hunting_map.jl`: at each operating point (mean
void at its mass flux) the critical PI gain, the lowest Kp at which the linearised loop loses
stability (log-grid scan 0.005–2, then bisection). Stability is *not* monotone in Kp: at B−5, 50 %,
2.0 K the loop is unstable for Kp ≈ 0.04–2 and restabilises only at very high gain (an ideal valve,
no stepper rate or sensor noise: not a usable region). Ti 60 s, τs 10 s:
- SH 3.0 K: stable for every Kp up to 2 at all 12 points.
- SH 2.0 K: full speed stable for every Kp; 75 %: Kp_crit 0.058 (B−5), 0.089 (B0), ∞ (B5, B10);
  50 %: 0.038 / 0.043 / 0.050 / 0.062 (B−5 … B10).
- **Kp_crit ∝ refrigerant mass flow**: Kp_crit/ṁ ≈ 0.0048–0.0050 per g/s at the unstable points
  (0.0065 at B0 75 %). Physical reason: the evaporator gain dSH/dṁ grows as 1/ṁ at low flow, the
  valve gain per opening is fixed, so a Kp proportional to ṁ keeps the loop gain constant.
- Schedule **Kp = 0.0025 × ṁ [g/s]** (gain margin 2; ṁ ≈ compressor speed × suction density × η_vol,
  known to the unit controller). Simulated (−0.5 K brine step, 2400 s): B−5 50 % 2.0 K: fixed Kp
  0.1 hunts (3.6 K p-p), scheduled 0.020 stable, settles in 300 s; B−5 full speed 2.0 K: fixed 0.1
  stable but underdamped (settling 410 s), scheduled 0.038 settles in 154 s; B10 50 %: scheduled
  0.031 stable (210 s). The schedule removes the part-load hunting and speeds up full-load
  settling. In practice: commercial EEV drivers use self-tuning/adaptive superheat control (Danfoss
  adaptive control since 1987, Sporlan "Auto"); an explicit schedule on compressor speed is
  natural for heat-pump makers who write the unit controller (feed-forward/scheduling in Will et
  al. 2025, Rasmussen & Alleyne 2010).

### Valve limits: saturation and MOP (2026-12-15, `feature/valve-limits`)
Question (user, from manufacturers): why is the superheat larger at high evaporating temperature?
Model sweep (R290, pc 12.8 bar, full speed, PI 3.5 K, valve sized at the design point): the opening
rises 0.39 → 0.92 from B−5 to B20 (mass flow ×1.95, valve Δp ×0.69: opening ∝ ṁ/√(ρΔp) ×2.3); at
B25 fully open. TXV ×1: superheat 6.3 → 8.3 K from B−5 to B25 (proportional droop, no limit).
Causes: (1) EEV fully open (starved evaporator), (2) TXV droop, (3) MOP and load-dependent setpoints
in the drivers.
- Fix: the PI valve's rest condition is the integrator rate with back-calculation,
  e + (y − y_raw)/Kp = 0, not SH = setpoint: a valve limited (fully open, closed, MOP) now has a
  steady state with the superheat off the setpoint (test first: an undersized valve). The smooth
  clamp of the opening now has exponential tails (the algebraic smooth plus left ≈ 1 mK of
  superheat offset at rest through the anti-windup term).
- Options: `PIValve(...; T_mop, K_mop = 10)`: the opening capped as y_min + (1 − y_min)
  e^(−K_mop (Te − T_mop)⁺) (Te held ≈ 0.1–0.2 K above T_mop; superheat rises above the setpoint);
  `BulbTXV(...; stroke, T_mop)`: the lift (SH − SS)/OS at most `stroke` (rated lift 1), and a MOP
  bulb charge (the bulb pressure capped at p_sat(T_mop + SS): the valve closes as Te reaches T_mop;
  carrying the load, Te settles below T_mop by the opening-superheat share, ≈ OS × lift).
  Defaults Inf: the previous models. Tests: stroke (superheat +), TXV MOP (Te below T_mop), EEV MOP
  (Te just above T_mop, SH above the setpoint, at rest). JET clean.

### Superheat at high evaporating temperature: the three causes (2026-12-15, `feature/superheat-high-te`)
`examples/superheat_high_te.jl`: `superheat_sweep(r, ref, cfg; Ts, Tc)`, steady states of the loop
over brine inlet B0…B30 × condensing temperature 30/40/50 °C (full speed, R290 example machine),
valves `eev_cfg(r; size, T_mop)` (PI 3.5 K), `txv_cfg(r; size, stroke, T_mop)`; the active limit
reported. Results:
- **EEV fully open** (×1, sized at the design point): SH held at 3.5 K up to y = 1, then the
  evaporator is starved: Tc 30 °C from B20 (SH 8.7 K, 20.3 K at B30), Tc 40 °C from B25 (6.2 K;
  14.6 K at B30), Tc 50 °C at B30 (5.4 K). A 0.8 × valve: 5 K of brine earlier. Te keeps creeping
  up (8.1 → 9.3 °C at Tc 30), the capacity levels off. Strongly dependent on the condensing
  temperature (valve Δp): mild weather with a low flow temperature is the critical case.
- **MOP, EEV** (T_mop 8 °C): Te flat at 7.4–8.0 °C from B20 for every Tc, SH rising ≈ 5–6 K per
  5 K of brine, opening below 1 and falling. **MOP charge, TXV** (8 °C): Te flat at 3–4.7 °C (below
  the MOP by the opening-superheat share), from B15, SH rising likewise.
- **TXV droop** (stroke 1.5): SH rising gradually from B0: 7.0 → 8.6 K (Tc 30), 6.4 → 8.4 K (40),
  6.0 → 7.5 K (50); the lift 0.74–1.4; the end stop only at Tc 30 °C from B25 (then starved).
- Fingerprints in manufacturer data: valve fully open — y = 100 %, superheat flat then rising,
  onset moving with the condensing temperature; MOP — Te flat at a fixed value independent of the
  condensing temperature, opening below 100 %; TXV droop — a gradual rise from low Te. In the
  starved regimes the superheat rises about one for one with the brine temperature (Te fixed,
  the outlet approaching the brine inlet).

### Mean void following the mass flux (2026-12-15, `feature/mean-void-mass-flux`)
`DynamicEvaporator(...; void_flow_weight = w, G_void_min)`: the mean void at the mass flux
G_void + w (G(ṁ_in) − G_void), G(ṁ_in) the channel mass flux of the valve's flow, smoothly floored
at `G_void_min` (default 0.2 G_void). The valve flow depends on p and the valve states only, so the
conserved quantities stay functions of the state (exact conservation; tests along dx/dt off the
steady state, two zones and flooded); the valve-state columns of their Jacobian enter the mass
matrix times the valve rates, known explicitly. w = 0: the previous fixed mean void (default).
The steady states do not depend on the void model (the balances at rest are flow balances): the
option changes the dynamics and the stability only. Cost: ≈ 90 µs per `dynamics!` call either way.
**Finding**: the coupling damps the superheat oscillation strongly. B−5, 50 % speed, PI Kp 0.1, the
oscillatory mode (G_void at the operating point, 4.5 kg/m²s, then w):

| setting | w = 0 | 0.25 | 0.5 | 1 |
|---|---|---|---|---|
| 3.0 K | −0.014 | −0.019 | −0.024 | −0.034 1/s |
| 2.5 K | −0.0032 | −0.0099 | −0.016 | −0.029 |
| 2.0 K | +0.0062 | −0.0021 | −0.010 | −0.026 |

Mechanism: more inlet flow → higher mass flux → less slip → a larger mean void → less liquid held
up, the opposite of the inventory lag that destabilises the loop. With w = 1 the oscillation is
damped at every setting tried (2.0 K included, where every fixed-void version hunts). How fast and
how fully the in-situ void follows a flow change is not known: w = 1 (the whole zone at the inlet
flow, instantly) is an upper bound; the kinematic waves cross the zone in seconds and the zone's
mean flux lies between inlet and outlet flow, so w ≈ 0.5 is plausible. **The void–flow coupling
is therefore a first-order uncertainty of the predicted MSS, next to the static hold-up**: the
fixed-void maps are the conservative (pessimistic) end. A measurement that separates them: the
superheat response to a valve step at part load (damping of the first overshoot).

### D2a: dynamic condenser (2026-12-15, `feature/dynamic-condenser`)
`src/dynamics/condenser.jl`: `DynamicCondenser` (moving boundary, three zones: desuperheating,
condensation, subcooling; pure fluid, no refrigerant Δp), `CondenserLoop` (inputs ṁ_in, h_in and its
rate, ṁ_out, water inlet, as functions of time), `CondenserMode` (`Subcooled`, `TwoPhaseOutlet`:
no subcooling zone, flash gas to the valve), `dynamics!`, `loop_state`, `steady_residual!` (with the
charge `M` or the outlet enthalpy `h_out`), `switch_condition`, `switch_mode!`, `simulate` (the
switching integrator of the evaporator, `SwitchedLoop` now generic in loop and mode). States
(p, ζ₁, ζ₂, h_out, Tw₁…₃); conserved quantities per zone with the interface flows eliminated
(Rasmussen et al. in Wen & Mishra 2018, Eqs. 4.8–4.16); zone 1 at the mean of discharge and dew
enthalpy (the inlet-enthalpy column times `dh_in`), zone 2 at the mean void over x 1 → 0 (or x_out →
1), zone 3 incompressible at the saturated-liquid density. Water quasi-steady, counter-flow, the
steady `Condenser`'s ε-NTU per zone (LongoJH, Wanniarachchi vapour/liquid, water at the zone mean)
split at the wall.
- At rest the steady `Condenser` equations hold exactly (residuals ≤ 4e-5 W of 5.9 kW at the
  reference point, 2 K subcooling: p 12.90 bar, Q 5.9 kW, charge 180 g, R290 example machine).
- Conservation exact along the trajectory in both configurations (tests with a rising discharge
  enthalpy); across the switches O(δ) (0.1–0.4 g of 180 g at δ = 10⁻³).
- Drain–refill (outflow +5 % for 120 s, then −5 %): the subcooling zone disappears after 13 s, the
  outlet quality rises to 0.63 and the pressure falls to 11.5 bar (the condenser lost ≈ 100 g), back
  to subcooled at 237 s and to the initial state.
- Not covered: a fully drained condenser (superheated outlet), blends (glide), the water loop's own
  dynamics. JET clean; tests ≈ 20 s.
Next: D2b, the closed cycle (evaporator loop + compressor + condenser; the valve inlet from the
condenser outlet, flash gas included; total charge conserved, subcooling emergent).

### D2b: closed-cycle dynamics (2026-12-15, `feature/closed-cycle-dynamics`)
`src/dynamics/cycle.jl`: `HeatPumpLoop` (evaporator + valve + sensor path, scroll compressor
quasi-steady, `DynamicCondenser`; inputs brine and water inlet, compressor speed), `dynamics!`,
`steady_residual!(…; M)` (rest state at the total charge), `loop_state` (evaporator and condenser
quantities, discharge enthalpy, power, heating capacity, COP, condensing temperature, subcooling),
`simulate` (no switching yet). The evaporator part is evaluated as an `EvaporatorValveLoop` at the
condenser's pressure and outlet enthalpy (all D1 code reused); one refrigerant mass matrix for both
components from the Jacobian of all the conserved quantities in all the refrigerant states (the
evaporator inventory depends on h_c, the condenser's desuperheating zone on the discharge enthalpy,
hence on p_e, the suction state and p_c). The speed's explicit effect on the discharge enthalpy is
not in the inventory (a speed step: tenths of a gram in the desuperheating zone).
- Example machine (R290, PI 3.5 K, brine −2.3 °C, water 30 °C), charge 210 g: Te −9.42 °C, Tc 37.41
  °C, subcooling 2.36 K (emergent), Qe 4.53 kW, Qh 5.90 kW, W 1.48 kW, COP 4.00; the condenser alone
  with the steady cycle's flows and zero subcooling reproduces its 12.80 bar exactly.
- Compressor speed 1.0 → 0.8: Te −9.42 → −8.47 °C, Tc 37.41 → 36.09 °C, Qh 5.90 → 4.82 kW, COP 4.00 →
  4.24, superheat dip to 2.66 K and back, settled in ≈ 300 s; the charge conserved to 10⁻⁶ g over
  1500 s (31 s of computation with Clapeyron).
- Tests: rest state from the components' (made consistent by iterating p_c) at their charge; less
  charge → less subcooling; mass exactly and energy (with the compressor's work) along dx/dt; a
  speed step conserving the charge. JET clean.
Next (D2b-2): switching in the closed cycle (floodback × flash gas: the valve with a two-phase
inlet), a mean void following the flow in the closed cycle; then D2c (start-up, on/off cycling).

### D2b-2: switching in the closed cycle (2026-12-15, `feature/cycle-switching`, merged #120)
`CycleMode(evaporator, condenser)` (four configurations), active refrigerant unknowns per
configuration in one mass matrix, wet suction (homogeneous density, discharge enthalpy lowered by
the liquid part), flash gas at the valve (flow × √(ρ_in/ρ_l)), `switch_conditions` / `switch_mode!`
per component, a vector callback in `simulate`; hysteresis on both sides at the evaporator outlet in
the cycle (back from flooded at x = 1 + δ). Normal-configuration results unchanged (speed steps
0.8 / 1.5: no switch; all tests pass).
Brine −8 K step at the reference point (δ = 10⁻²): the PI valve opens 0.43 → 0.68 (valve 21–25 g/s
against 14–16 g/s at the compressor), the condenser drains, the evaporator floods (suction quality
0.91 within 0.4 s); wet compression lowers the discharge enthalpy 653 → 620 kJ/kg, the
desuperheating zone grows 0.21 → 0.53 of the condenser in 0.5 s and squeezes the condensation zone
out (ζ₂ 0.74 → 0.14): a condenser configuration without a condensation zone (vapour on subcooled
liquid) that is not modelled; the integration stops at t ≈ 60.9 s. With δ = 10⁻³ and no return
hysteresis the evaporator chattered between configurations (sliding along x_out = 1). An instant
8 K drop of the brine is an extreme case (9 % liquid at the compressor).
Option 3 (user): a clean stop when the condenser's condensation zone vanishes (`simulate` warns and
terminates; −8 K step: stops at 60.9 s), return hysteresis for the condenser too (back to subcooled
at x = −δ). Realistic disturbance, brine −3 K step: the evaporator alone (fixed p_c) also floods
for 17 s (61–78 s) and recovers — the fast pressure and the slow temperature sensor: Te falls 1.3 K
in 0.5 s, the measured superheat rises (4.8 K against 0.5 K true), the PI opens the valve (a
known overfeeding mechanism of EEV superheat control). In the closed cycle the same event goes
further: flash gas reaches the valve (x_c 0.09), the valve chokes (13 g/s against 18 g/s at the
compressor) while the evaporator floods deeper (suction quality 0.85 at 63 s), and the integration
fails at 63.2 s in the flooded / two-phase-outlet configuration (steps collapse; the Jacobian of the
rates in the condenser's ζ₁ ≈ 10¹⁹). Open: the robustness of the coupled configurations (a
near-singular mass matrix there, or deep floodback beyond the model's assumptions).
Then (user: option 2, then 1):
- **Pressure-signal filter** (`PIValve(...; τp)`, a third valve state `Te_f`): the evaporator loop
  alone, brine −3 K step: τp none → one floodback (17 s), measured superheat peak 5.1 K, opening 0.51;
  τp 5 s → two floodbacks; τp 10–20 s → a sustained floodback cycle every ≈ 27 s (hunting): the filter
  lags the pressure path, itself part of the loop. Not a remedy: the floodback after an instant
  step comes from the plant (capacity falls at once, the valve keeps feeding liquid, more with the
  larger Δp) faster than any superheat feedback through a 10 s sensor. The option stays (off by
  default), documented.
- **Realistic disturbances**: the same 3 K as a ramp — evaporator alone: 300 s or 60 s no switch
  (SH 3.2–3.5 / 1.7–3.8 K), 20 s floods; closed cycle: 300 s and 60 s no switch, SH 3.2–3.5 / 1.8–3.8
  K, subcooling 1.9–3.0 K, the charge drifting < 10⁻⁴ g; end Te −12.1 °C, Tc 37.0 °C, Qh 5.49 kW,
  COP 3.77. Borehole brine does not change in seconds: the closed cycle runs the realistic cases.
- **Diagnosis of the instant-step failures**: the configuration's mass matrix stays well conditioned
  (scaled σ_min/σ_max 0.08 → 0.03); the failures come from the compressor: below a suction quality
  ≈ 0.9 wet compression brings the discharge below the dew point (−3 K step: discharge superheat 1.6
  → −0.9 → −13.9 K between 62.8 and 63.2 s), the desuperheating zone cannot exist and its heat flow
  turns negative (−8 K step: the same wet compression first squeezed out the condensation zone).
  Beyond the quasi-steady compressor's range (10–15 % liquid at suction, a real unit's protection
  would trip): `simulate` now stops with a warning when the discharge reaches the dew point too
  (−3 K step: at 62.8 s).
Limits recorded: a two-phase discharge and a condenser without a condensation zone are not modelled;
deep floodback needs a compressor model with liquid ingestion if it is to be followed.

### D2c-1: start-up from rest (2026-12-16, `feature/cycle-onoff`)
Choices (user): at a stop the electronic valve closes with the compressor and a discharge check
valve holds the high side (sides isolated, Li & Alleyne 2010 case I; `assets/docs/`); brine pump
stopped with the compressor (pre-run at start), heating circulator running; after a long stop each
side a closed vessel at its secondary fluid's temperature; the off period itself and on/off cycles in
D2c-2.
- `side_charges(s, x)`: the charge of each side at the stop (reference point: 29.5 g low side,
  180.4 g high side of 209.9 g). `rest_state(s, M_e, M_c)`: each side saturated at the brine / water
  inlet temperature, mapped to a configuration with its mass conserved exactly: evaporator 61.5 kg/m³
  against 83.8 kg/m³ for a full two-phase zone → two-zone (ξ = 0.70, saturated vapour above; dry
  suction at the start); condenser 210 kg/m³ against 230 kg/m³ for a full condensation zone →
  subcooled configuration with saturated liquid in a short last zone (no switch at the start; a
  two-phase outlet there switched at once with an O(δ) charge error, 1 % in the test), the vapour
  zone holding the rest. The sensor pipe at `T_pipe` (default the brine temperature).
- **The PI from the start floods the evaporator in < 1 s**: the suction pressure falls (−2.3 →
  −7.5 °C in 1 s) while the sensor still reads the pipe at rest, the measured superheat jumps to 5 K
  and the controller opens 0.50 → 0.76 (valve 28 g/s against 18 g/s at the compressor). EEV drivers
  hold a start opening for a start-up time for this reason: `PIValve(...; hold = t -> …)`, an opening
  held (NaN: controller), the integrator tracking it (0.1 s) for a bumpless handover.
- **A near-singular mass matrix with a flooded evaporator** (the stalls of the first runs, and
  likely part of D2b-2's failures): the condenser's vapour zone inventory followed the evaporator
  outlet (through the discharge enthalpy) and the evaporator's void the condenser outlet, at the
  same instant; with wet suction a combination of both components' states changed no inventory
  (scaled conditioning 10⁻⁶–10⁻⁹, the components' blocks alone 0.015–0.044). Fixed with the
  **discharge and liquid lines** as fixed-mass mixing volumes (`M_dis` 4 g, `M_liq` 25 g: 1 m of
  1/2" and 3/8" tube; τ ≈ 0.2 s and 1.2 s): the coupling through states with explicit rates, the
  mass matrix block-diagonal. Steady results unchanged (Te −9.42 °C, Qh 5.90 kW, COP 4.00); 1.3 s of
  start-up now 70 steps instead of a stall at dt 10⁻¹² s.
- **Start-up at the reference point** (running opening 0.425; 600 s; wall 1–2 s per run):

  | start opening, held | Qh 90 / 95 % | superheat ±0.5 K | deficit (s at full Qh) | COP ratio |
  |---|---|---|---|---|
  | 0.40, 30 s | 3 / 4 s | 149 s | 2.7 | 0.995 |
  | 0.40, 60 s | 3 / 4 s | 179 s | 3.2 | 0.994 |
  | 0.43, 60 s | 3 / 4 s | 113 s | 2.0 | 0.996 |
  | 0.35, 60 s | 3 / 5 s | 230 s | 9.2 | 0.985 |
  | 0.50, 60 s | floods at 2.6 s, fails at 4.4 s | | | |

  A start opening at or below the running one: no switch, superheat up to 7–11 K and back to the
  setpoint in 2–4 min, the charge conserved. Above it: flooding within seconds, then the condenser's
  vapour zone grows 0.19 → 0.61 in 0.4 s as wet suction lowers the discharge (the zone's mean
  enthalpy (h_in + h_v)/2 follows the inlet at once: the fictitious energy goes into the zone length)
  and the run stops (a known limit of the lumped desuperheating zone; Li & Alleyne add a first-order
  compressor flow lag, τ = 40 s, tuned).
- **The capacity builds up in 3–5 s** and the start-up loss is 2–9 s of full capacity, ≪ the
  EN 14825 default Cd = 0.9 (10 % of the output lost at cycling). The heat exchangers are light
  (brazed plates) and the water side is quasi-steady; the slow parts of a real start are not in the
  model: the compressor shell and oil (several kg of steel warming to the discharge temperature),
  the pipes' walls, the water volume of the heating circuit up to the measured outlet, and the
  refrigerant migration during long stops (case (b), a TXV or no check valve). D2c-2 should add the
  compressor's thermal mass (first principles: shell mass and area) before quantifying Cd.
- Inference: the closed cycle's `dynamics!` dispatched at run time since D2b-2 (the number of
  active unknowns, hence the Jacobian's size, depended on the configuration, a run-time value): a
  function barrier per configuration with the index tuple's length known to the compiler; JET clean
  on `dynamics!`, `rest_state`, `side_charges`.

### D2c-2a: the compressor's thermal mass (2026-12-16, `feature/compressor-thermal`)

User choice (option A′, 2026-12-16): an optional `CompressorShell(; C, UA_amb, UA_su, m_ref, T_amb)` on
`HeatPumpLoop`, its wall temperature `T_k` the last state. One lumped wall (the fictitious isothermal
wall of Winandy 2002 / Dardenne 2015) for shell, motor, scrolls and oil:
`C dT_k/dt = W_loss − Q_su − UA_amb (T_k − T_amb)`, `W_loss = α ṁ w + W0` (the scroll model's
electromechanical losses), `Q_su = UA_su (ṁ/m_ref)^0.8 (T_k − T_su)` (low-side shell: the suction gas
cools the motor). The heating enters the refrigerant's energy only, `h_dis = h_su + w + Q_su/ṁ`: the
mass flow and the internal work stay the fitted model's (Cuevas' leakage was identified with the
steady suction heating included). The shell's loss to the air replaces ξ; without a shell nothing
changes (`Q_amb = ξ W_sh`). Rejected: full suction heating (A: −3–4 % mass flow, undoes the fit),
exchange with the discharge gas (B: with published conductances the wall ≈ 100 °C, 17 % lost).

Parameters (generic, assumptions; no data of a specific compressor): 25 kg steel (480 J/(kg K)) +
0.9 kg oil (2000 J/(kg K)), C ≈ 13.8 kJ/K; 0.3 m² at ≈ 10 W/(m² K) still air, UA_amb = 3 W/K (Cuevas
2010: 18 W/K = 36 W/(m² K) on 0.5 m², calorimeter with forced air); UA_su = 6.88 W/K at 0.045 kg/s
(Dardenne 2015, identified). T_amb = 20 °C: the air inside the heat-pump enclosure (user: a good
approximation; colder where the unit stands in an unheated space).

Results at the reference point (Te −9.4 °C, Tc 37.4 °C):
- Steady: shell 77 °C (discharge 55 °C; UA_su only 3.3 W/K at 16 g/s), loss to the air 172 W
  (11.7 % of the power, against ξ = 7 %: 103 W), suction heating 255 W of the 427 W of losses;
  Q_h 5.82 kW (−1.3 %), COP 3.95 (−1.1 %), power unchanged.
- Start-up (held opening 0.40 for 30 s, then PI; 1 h): with the shell at its running temperature the
  deficit is 2.2 s of full capacity (as D2c-1); from a cold shell (20 °C) 66 s in the first hour,
  COP over the hour −1.5 %, Q_h 5.56 kW at 10 s, 5.67 kW at 10 min, 5.78 kW at 1 h, the shell at
  33 °C after 10 min and 65 °C after 1 h (time constant C/(UA_su + UA_amb) ≈ 37 min). Cold-start
  energy ≈ C ΔT ≈ 790 kJ, recovered over hours.
- Off: the shell cools with C/UA_amb ≈ 77 min, ≈ 12 % of its excess in a 10-min stop (≈ 90 kJ to
  repay at the start): of the order of a third of what Cd = 0.9 implies at 50 % on-time with 10-min
  cycles (≈ 320 kJ). Quantified in D2c-2b (on/off cycles, off period as lumped vessels).
- Open: the shell's temperature depends on UA_su, uncertain at a small compressor's flow; the
  refrigerant dissolved in the oil (≈ 107 g of R290, 28 % of the charge in the charge model) leaves
  it at a start (foaming): not modelled, a candidate after D2c-2b.
- Tests: steady balance of the shell, its rest, a cold shell cooling the discharge line; the
  closed-cycle test file 64 → 66 s (one more loop type). JET clean with a shell (`dynamics!`,
  `steady_residual!`, `loop_state`).

### D2c-2b: on/off cycles and Cd (2026-12-16, `feature/onoff-cycles`)

`simulate_onoff(s, x0, t_on, t_off, n)` (extension): from a running state stopped at t = 0, `n` cycles of
a stop and a run. A stop carries over only the side charges (`side_charges` at the stop) and the
shell's temperature (`shell_after_stop`: exponential to the air, C/UA_amb ≈ 77 min); each start from
`rest_state`. The sides at rest at each start: the condenser against the flowing water (circulator
on) settles in seconds (plate ≈ kJ/K against ≈ 10³ W/K), the evaporator after the brine pump's
pre-run. `PeriodicHold(y, t_hold, period; t0)`: the start opening at each start.
`degradation_coefficient(Q, W, period, Q_ss, W_ss)`: EN 14825's `COP_cyc/COP_ss = CR/(Cd CR + 1 − Cd)`
solved for Cd.

Reference point (Te −9.4 °C, Tc 37.4 °C, Q_ss 5.82 kW with the shell), start opening 0.40 for 30 s;
periodic state (8–16 cycles; the shell's temperature at the start settles over ≈ 10 cycles):

| on / off [min] | shell at start | deficit per start | CR | Cd |
|---|---|---|---|---|
| 10 / 10, no shell | – | 1.6 s | 0.499 | 0.9975 |
| 5 / 5 | 58 °C | 5.0 s | 0.492 | 0.986 |
| 10 / 10 | 56 °C | 8.5 s | 0.493 | 0.988 |
| 20 / 20 | 53 °C | 15.3 s | 0.494 | 0.989 |
| 30 / 10 | 66 °C | 10.4 s | 0.746 | 0.985 |
| 10 / 30 | 39 °C | 14.1 s | 0.244 | 0.993 |

- The model's cycling loss is 1–1.5 % (Cd 0.985–0.993) against EN 14825's default Cd = 0.9 (≈ 9 % at
  CR = 0.5). The shell is the main part (×5 the loss without it); the refrigerant side's start-up is
  seconds.
- Not counted (outside the model or the assumptions): the power during the stop (controls standby, a
  crankcase heater: 30 W over a 10-min stop ≈ 0.5 % of the cycle's heat), the pumps' run-on and
  pre-run, the heat the high side gives to the water during the stop (a gain, kJ), the water
  volume between the condenser and the measurement, the refrigerant dissolved in the oil leaving at
  the start, refrigerant migration (sides isolated by assumption). The default 0.9 is a conservative
  value for when Cd is not measured; the model suggests a well-isolated machine cycling a few times per
  hour loses far less.
- Next candidates: a season SCOP with the model's Cd against 0.9 (the bins below the minimum
  capacity), a crankcase heater in the stop (P_ch in the shell's balance), the oil's refrigerant.
- Tests: `PeriodicHold`, `shell_after_stop`, `degradation_coefficient` (Cd = 1 and 0.9 recovered), one
  run of `simulate_onoff` (charges, heat and energy); the closed-cycle file unchanged (67 s: no new
  loop type).

### Season SCOP with the cycling loss (2026-12-16, `feature/scop-cd`)

`season_scop(ops; Cd)` (examples/part_load.jl): EN 14825's degradation coefficient in the bins where
the machine cycles (CR < 1), the compressor's mean power W (Cd CR + 1 − Cd) instead of W CR, applied
to the season of `part_load_season` (Stockholm bins, R290, design output 5.23 kW; each bin's optimal
brine flow as found without the loss).

| mode | heat in cycling bins | heat-weighted CR there | SCOP Cd = 1 | 0.99 | 0.985 | 0.9 |
|---|---|---|---|---|---|---|
| on/off | 99.9 % | 0.35 | 4.77 | 4.64 (−2.6 %) | 4.58 (−3.9 %) | 3.75 (−21 %) |
| inverter (min speed 0.3) | 47 % (≥ 3 °C) | 0.64 | 5.98 | 5.96 (−0.4 %) | 5.95 (−0.6 %) | 5.75 (−3.9 %) |

- The default Cd = 0.9 changes the on/off machine's SCOP by −21 % (the formula's loss grows as
  (1 − Cd)(1 − CR)/CR: × 1.5 at CR 0.2, × 5.9 at CR 0.02), the model's Cd by −3 to −4 %; the
  inverter's gap to the on/off machine (+25 % at Cd = 1) becomes +53 % with the default, +28–30 %
  with the model's.
- Limits: the model's Cd is from the reference point at CR 0.25–0.75 and cycles of 10–40 min; at
  small CR (warm bins) a controller's minimum run and stop times make long stops, the shell cools
  more (towards a cold start: 66 s of capacity per start) and a constant Cd underestimates the loss
  there; standby and crankcase-heater power during the stops not counted (both examples' seasons).
- (Corrected 2026-12-16.) `part_load_season` compiles and runs: 66 s for both seasons in a fresh
  session (30 s once compiled), the same SCOPs as above. The hang reported here came from the calling
  script, not the example: the call sat in a closure (`open(io -> part_load_season(r290; log = io), …)`,
  a helper function) over the non-constant global `r290`, so inference analysed the season with an
  abstract refrigerant down into Clapeyron. Call it at top level or pass the refrigerant as an
  argument. `Qd`, reassigned and captured by the per-mode closure, was boxed: a new binding now
  (compile 66 → 62 s, within noise).

### Cd at low run fractions (2026-12-16, `feature/cd-low-cr`)

The on-time fixed by a controller's minimum run time `t_on` (10 or 5 min), the stop `t_on (1 − CR)/CR`,
periodic cycles (14) at the reference point with the shell (`examples/cycling_cd.jl`):

| CR | stop (10-min run) | shell at start | COP ratio 10 min | Cd 10 min | COP ratio 5 min | Cd 5 min |
|---|---|---|---|---|---|---|
| 0.05 | 190 min | 21 °C | 0.972 | 0.9985 | 0.968 | 0.9983 |
| 0.10 | 90 min | 25 °C | 0.974 | 0.9971 | 0.971 | 0.9968 |
| 0.20 | 40 min | 35 °C | 0.978 | 0.9946 | 0.975 | 0.9939 |
| 0.35 | 19 min | 46 °C | 0.983 | 0.9911 | 0.981 | 0.9899 |
| 0.50 | 10 min | 56 °C | 0.988 | 0.9879 | 0.986 | 0.9858 |
| 0.75 | 3 min | 68 °C | 0.993 | 0.9801 | 0.991 | 0.9735 |

- With a minimum run the loss per cycle is bounded: at most one start from a cold shell (≈ 20 s of
  capacity per 10-min run), so the cycle's COP ratio stays at 0.97–0.99 down to CR 0.05. EN 14825's
  formula with a constant Cd makes the loss grow as (1 − Cd)(1 − CR)/CR; the Cd fitting the model
  rises towards 1 at low CR. The note in "Season SCOP with the cycling loss" that a constant Cd
  underestimates the loss at small CR was wrong: it overestimates it.
- `CycleCd(CR, ρ)` (examples/part_load.jl): Cd(CR) from the interpolated COP ratio (held beyond the
  table, 1 at CR = 1); `CD_MODEL` (10 min), `CD_MODEL_5MIN`; `season_scop(ops; Cd)` takes a function.

Season SCOP (Stockholm, R290):

| mode | Cd = 1 | model Cd(CR), 10 min | 5 min | constant 0.988 | 0.9 |
|---|---|---|---|---|---|
| on/off | 4.769 | 4.692 (−1.6 %) | 4.681 (−1.8 %) | 4.618 (−3.2 %) | 3.749 (−21 %) |
| inverter | 5.984 | 5.962 (−0.4 %) | 5.958 (−0.4 %) | 5.955 (−0.5 %) | 5.753 (−3.9 %) |

- Limits: the table is from one operating point (Te −9 °C, Tc 37 °C) at full speed, applied to every
  bin and to the inverter at its minimum speed (lower flow, the shell's suction cooling smaller);
  standby and crankcase heater not counted (a 30 W heater over the long stops of the warm bins would
  add more than the cycling loss itself: candidate 2).

### Stop-period losses: crankcase heater and standby (2026-12-21, `feature/stop-losses`)

EN 14825's SCOP counts the power drawn while the compressor is off (crankcase heater P_CK, standby
P_SB, thermostat-off, off mode); the seasons so far did not. Estimate first (user's rule), then
`StopLosses` in `examples/part_load.jl` (no library change):
- Heater controls: `:always` (on for the whole stop), `:thermostat` (keeps the shell ΔT = 10 K above
  the low side's saturation at rest, a manufacturers' rule of thumb; off while the shell cools to it,
  then UA_amb (Tsat + ΔT − T_enc) ≤ P), `:none`. The low side at rest saturated at the bin's Tb (sides
  isolated, D2c-1). The shell (`CompressorShell`: C 13.8 kJ/K, UA_amb 3 W/K, τ 77 min) starts each stop
  at the excess over the enclosure of the periodic cycles (cycling_cd, 10-min run: 12–50 K at CR
  0.05–0.75), the same excess at other enclosure temperatures.
- Standby 8 W (user, 2026-12-21: assumption, no data) over the off-hours.
- `season_scop(ops; Cd, stops = StopLosses(…))`, `stop_energy`, `heater_power`, `report_stop_losses(pl)`.

Season (Stockholm, R290, 7196 h; compressor off 2470 h inverter, 5328 h on/off), with the model's
Cd(CR) (SCOP 5.962 / 4.692):

| case | inverter heater / standby kWh | SCOP | on/off heater / standby kWh | SCOP |
|---|---|---|---|---|
| standby only | 0 / 19.8 | 5.905 (−1.0 %) | 0 / 42.6 | 4.616 (−1.6 %) |
| thermostat, enclosure 20 °C | 0 / 19.8 | 5.905 (−1.0 %) | 0 / 42.6 | 4.616 (−1.6 %) |
| thermostat, 5 °C | 18.2 / 19.8 | 5.853 (−1.8 %) | 55.7 / 42.6 | 4.521 (−3.7 %) |
| always on, 20 °C | 74.1 / 19.8 | 5.700 (−4.4 %) | 159.8 / 42.6 | 4.352 (−7.3 %) |
| thermostat, 5 °C, summer powered | 65.1 / 32.3 | 5.691 (−4.6 %) | 102.6 / 55.1 | 4.423 (−5.7 %) |
| always on, summer powered | 121.0 / 32.3 | 5.545 (−7.0 %) | 206.7 / 55.1 | 4.261 (−9.2 %) |

- The heater's cost is set by its control: always on, 2–4 × the cycling loss; with a thermostat it is
  never needed in a heated room (the shell stays above Tb + 10 K ≤ 19 °C at 20 °C). Sensitivity to the
  low side's temperature at rest (enclosure 20 °C, thermostat): Tb + 5 K −0.1 / −0.3 %, enclosure − 2 K
  −0.4 / −1.1 % (inverter / on/off).
- Standby alone (8 W) is about the cycling loss (on/off) or larger (inverter): rated SCOPs include it.
- With the heater in a cold enclosure the shell restarts at ≈ Tsat + 10 K instead of the enclosure's
  temperature: a slightly warmer start than D2c's cycles, second order; not coupled to Cd.
- Limits: the 10 K margin is a rule of thumb, not R290 oil solubility; the inverter's stops take the
  full-speed cycle's shell excess (at minimum speed the shell runs cooler: its thermostat figures
  slightly low; corrected in `feature/cd-operating-points`: ×3, see there); UA_amb and the 30 W rating are D2c's generic assumptions; summer = space heating only.
- Checks (session, examples not in the test suite): no stop terms gives the previous SCOP exactly
  (both modes, Cd 1 and model); heater power by hand at CR 0.05 / 0.2 / 0, always-on, the enclosure
  above the target; `@inferred` on `heater_power`, `stop_energy`, `season_scop` with concrete inputs.
  `part_load_season` returns its bins as `Vector{Any}` (pre-existing: `ops = []`), so sums over them
  infer `Any`; cheap here (report 0.4 s).

### Cd at the season's operating points (2026-12-21, `feature/cd-operating-points`)

The Cd(CR) table (D2c-4) came from one point (Tb 0 °C, water in 30 °C, Te −9.4 °C) at full speed and
was applied to every bin and to the inverter at its minimum speed. Now the same periodic cycles
(10-min run, `examples/cycling_cd.jl`) at the season's cycling bins: `cycling_machine(; Tb, Tw_in, Vf,
speed, Kp)` (`reference_point` takes `Tw_in`), points `CD_POINTS` from `part_load_season` (the bin's
Tb, water inlet, optimal brine flow). Superheat PI gain from the schedule of `feature/gain-schedule`
(`Kp = :schedule`, 0.0025 × ṁ [g/s]: 0.016–0.055); at the reference point the scheduled 0.041 and
the previous 0.05 give the same COP ratios (0.9720 / 0.9834 / 0.9932 at CR 0.05 / 0.35 / 0.75).

| point | outdoor | Tb / water in | brine | speed | Te | COP | COP ratio CR 0.05 / 0.35 / 0.75 | shell running / restart at CR 0.05–0.75 |
|---|---|---|---|---|---|---|---|---|
| reference | – | 0 / 30 °C | 0.6 | 1.0 | −9.3 | 3.95 | 0.972 / 0.983 / 0.993 | 77 / 21–68 °C |
| on/off cold | −6 °C | 0.6 / 26.6 | 0.5 | 1.0 | −9.4 | 4.30 | 0.975 / 0.985 / 0.994 | 73 / 21–65 |
| on/off mid | +3 °C | 4.8 / 24.0 | 0.6 | 1.0 | −5.9 | 4.99 | 0.978 / 0.987 / 0.995 | 69 / 21–62 |
| on/off warm | +12 °C | 8.9 / 21.4 | 0.9 | 1.0 | −0.8 | 6.02 | 0.981 / 0.989 / 0.995 | 66 / 21–59 |
| inverter mid | +6 °C | 6.1 / 23.1 | 0.3 | 0.3 | 0.4 | 7.09 | 0.987 / 0.990 / 0.994 | 37 / 20–34 |
| inverter warm | +12 °C | 8.9 / 21.4 | 0.4 | 0.3 | 3.2 | 8.08 | 0.988 / 0.991 / 0.994 | 37 / 20–34 |

- The loss per cycle falls at warmer points (higher COP: the start-up deficit is a smaller share of
  the cycle's heat; the shell runs cooler, 77 → 66 °C, so less of the stop's heat loss is re-paid)
  and most at minimum speed: the shell runs at 37 °C (losses ∝ speed), the stop costs little.
- Library-free tables in `examples/part_load.jl`: `CycleCdMap(TOut, tables)` (COP ratio interpolated
  in the outdoor temperature, held beyond the ends), `CD_MODEL_ONOFF`, `CD_MODEL_INVERTER`,
  `CD_MODEL_POINTS` (per mode); `season_scop` passes each bin's outdoor temperature.

Season SCOP (Stockholm, R290):

| mode | Cd = 1 | reference table (D2c-4) | per-point tables | 0.9 |
|---|---|---|---|---|
| inverter | 5.984 | 5.962 (−0.36 %) | 5.970 (−0.24 %) | 5.753 (−3.9 %) |
| on/off | 4.769 | 4.692 (−1.61 %) | 4.709 (−1.26 %) | 3.749 (−21 %) |

- The single reference point overstated the cycling loss by ≈ 30 % (on/off) and 50 % (inverter); the
  conclusion (≈ 1 % against EN 14825's −21 % at 0.9) holds.
- Shell at minimum speed (`SHELL_RESTART_EXCESS_MIN_SPEED`, `StopLosses(; restart_excess)`;
  `report_stop_losses` uses it for the inverter): the shell starts each stop only 0.3–14 K above the
  enclosure, so a thermostat heater switches on soon. Inverter, thermostat, 5 °C enclosure: 61.4 kWh
  (was 18.2 with the full-speed shell), SCOP −3.8 % with standby (was −1.8 %), close to always-on
  (−4.4 %); with summer −6.5 % (was −4.6 %). At 20 °C unchanged (0); on/off unchanged.
- Limits: two inverter points (it cycles from ≈ +3 °C; held below +6 °C); 10-min minimum run only;
  the bins' Vf from the season without cycling loss; generic shell (C, UA) as before.
- Checks (session): the map equals each table at its temperature and holds beyond; `CycleCd`
  unchanged by the refactor; one bin by hand; previous SCOP (4.692) and heater energy (55.7 kWh)
  with the previous tables; `@inferred` on the map, `season_scop` with map and stops. Cost: ≈ 2 min
  per point (setup 20 s, 6 run fractions × 18 s).

### Refrigerant solubility in the oil (2026-12-21, `feature/oil-solubility`)
User request: oil outgassing, R290 first but usable for other refrigerants, with a simplified fallback
where data are missing. This branch is the equilibrium part; the dynamics come next.
- Model: the refrigerant's activity a = p/p_sat(T_oil) as a function of its mass fraction w in the
  oil, inverted for w (`dissolved_fraction`: safeguarded Newton on values, one final Newton step in
  the input number type, so ForwardDiff derivatives are exact; ≈ 1 µs per call; JET clean).
  `FloryHuggins` (Tesser et al. 1999, χ = (d0 + d1/T + d2 ln T)(1 + b1 φ + b2 φ²), r = M_oil/M_ref),
  `NRTL` (mole fractions from the molar masses), `ConstantSolubility` (default: results unchanged).
  Fallbacks: no data → `FloryHuggins(d0 = 0)` (athermal: an upper bound, ≈ 2× the measured w for R290)
  or a constant fraction; blends as one pseudo-component at the bubble pressure (generic `p_sat`).
- Inventory: `OilCharge(; solubility, lubricant, ΔT_sump = 15)`, w at the suction pressure and the
  sump at T_suc + ΔT_sump (assumption: low-side shell, sump between suction gas and motor); the term
  is now part of the evaporator's `held_charge` (`M_e`), not of `ChargeBalance`.
- Data (`examples/data/`, factual values cited in the headers): Czubinski et al. 2020 (R290/POE ISO 22,
  20 points, 283–353 K), Wang et al. 2021 (R290 in mineral oils 3GS, 4GS, 2 × 83 points, 253–343 K),
  Tesser et al. 1999 (R134a, R236fa with POE SW32).
- Checks: Tesser's R134a/SW32 parameters reproduce their errors (AAD 1.35 / 2.11 / 2.22 % against
  1.51 / 1.76 / 2.61 %); Czubinski's PC-SAFT (Clapeyron, k_ij 0.04) 6.52 % against 6.56 %.
- Fits (pressure AAD / max): POE 22 NRTL 10.3 / 22 % (FH χ(T) 12.5 / 38 %; PC-SAFT 6.5 / 16 %;
  every model is +9…+14 % at the 11 wt % points: likely a composition offset in that series);
  3GS NRTL 2.5 / 10 %, 4GS NRTL 2.0 / 6 % (FH χ(T) 3.5, 3.2 %). Athermal FH: −50 % bias (R290 is
  less soluble than ideal). Fits have local minima (multi-start in the example).
- NRTL over FH: FH with χ(T) saturates near a = 1 (26–47 wt % at a = 0.95) where PC-SAFT and NRTL
  give ≈ 60 %; FH with χ(φ) fits POE to 2 % but splits the liquid spuriously below ≈ 0 °C. NRTL:
  monotone from −30 to 100 °C, within 1–3 wt % of PC-SAFT up to a = 0.95.
- R290 in 0.96 kg of POE: running (suction at Te −10…+5 °C, sump 10–30 K above the suction gas)
  75–185 g dissolved, against the constant default's 107 g. At rest the oil is miscible: 2 K warmer
  than the coldest point it would hold 1.3–1.5 kg, more than the charge (384 g): the rest state is
  set by the charge and the temperatures, not by the solubility alone (next branch).
- Charge-input cycle (test): same charge with NRTL and ΔT_sump 10 K: more in the oil, less subcooling.
- Not modelled: the dissolved refrigerant's effect on the oil's density and volume, the composition
  of a blend's dissolved part, foaming. PC-SAFT is the cross-check only (≈ 45 s compile in Clapeyron).

### Refrigerant outgassing from the oil in the dynamic cycle (2026-12-21, `feature/oil-outgassing`)
Literature read: Fortkamp et al. 2012 (R134a/POE ISO 10 depressurized: desorption with foaming, the
liquid supersaturated for over a minute; ≈ 0.8 kg/(m² s) per unit supersaturation), Qiao & Laughman
2022 (oil transport in the cycle at equilibrium; the crankcase/flooded start named as future work).
Thermal networks with an oil node are common for hermetic reciprocating compressors (UFSC/Embraco,
≈ 60 nodes); scroll models (Winandy 2002, Dardenne 2015) lump one isothermal wall. No published model
couples the sump's temperature, solubility and start-up: this one is a two-node reduction.
- Model: `OilSump` in `HeatPumpLoop` (needs a `CompressorShell`): states T_o (oil, C_o = 2000 J/(kg K)
  × m_oil) and M_d (dissolved). Oil ↔ shell `UA_ko`, oil ↔ suction gas `UA_os (ṁ/m_ref)^0.8` (part of the
  gas heating); ṁ_des = G (w − w_eq(p_e, T_o)), G_run = k_run A while running (Fortkamp: k ≈ 0.8, A
  0.015 m², τ ≈ 80 s), G_rest = 1e-5 kg/s at rest (diffusion: τ ≈ 1 day); the desorbed vapour joins the
  suction (the evaporator delivers ṁ − ṁ_des), its heat (dissolved liquid at T_o → suction state) from
  the oil. Over a stop shell and oil cool together and the oil exchanges with the low side
  (`oil_after_stop`, RK4); `simulate_onoff` carries M_d, T_o. Mass conserved with M_d (test, exact
  along dx/dt); JET clean.
- First version with the oil at the shell's lumped T_k (≈ 77 °C): 2.5 wt % running (≈ 10 % measured)
  and Cd at CR 0.2 0.961 / COP ratio 0.830, independent of the desorption rates: the oil following T_k
  over the cycles took charge from the circuit. Hence the oil node (user decision 2026-12-21).
- Calibration (assumption): UA_ko 4, UA_os 10 W/K (ratio: the running oil ≈ 30 % of the way from the
  suction gas to the shell, ≈ 9 wt % aimed; sum: τ_o ≈ 140 s). Reference point: T_k 55.9 °C (77 without
  the oil node: the oil carries 130 W of the shell's heat to the gas), T_o 23.4 °C, 68 g dissolved
  (6.6 wt %); Q 5897 W against 5823 (COP 3.99 against 3.95): less shell loss to the air.
- Cold start after a long stop (shell and oil at 20 °C, the oil at equilibrium with the low side:
  112 g, the 44 g above its running content taken from the high side — the sides' equalization over a
  long stop is not modelled): first 20 min heat deficit 957 kJ against 209 kJ without the oil, COP 3.54
  against 3.85 (steady 3.99 / 3.95), Te down to −17.8 °C (−10.3). Desorption only ≈ 0.46 g/s for a
  minute (12 g); then the suction gas cools the oil to ≈ 12 °C and it reabsorbs: ≈ 100–106 g stay
  dissolved for the 20 min while the shell warms (+1 K/min): the circuit short of ≈ 40 g.
- Cd (t_on 600 s, periodic): CR 0.2 0.995 → 0.975 (COP ratio 0.978 → 0.896); variants k_run/3 0.975,
  UA/3 0.981, UA×3 0.985, G_rest×30 0.979. CR 0.5 0.988 → 0.992 (no loss). At low CR the long stops
  cool the shell, the oil runs colder and holds more: the circuit undercharged through the run.
- The oil's running temperature, bracketed (2026-12-21, `docs/oil-sump-bracket`): measured sumps of
  hermetic reciprocating compressors sit at the shell's temperature, not near the suction gas —
  Sanvezzo Jr & Deschamps 2012: sump 65.1 / 69.4 / 87.1 °C against outer shell 63.8 / 68.2 / 84.8 °C,
  suction chamber gas 46.6–57 °C; Pizarro 2009 (quoted there): sump ≈ 80 % of the stator temperature;
  Posch et al. 2016: sump 54.7 °C between the shell's inner (51.6) and outer surfaces. There the suction
  gas goes nearly straight to the cylinder; in low-side scrolls it sweeps the shell and motor, so a
  cooler sump is plausible but not measured in the sources at hand. Variant "near shell" (UA_ko 12,
  UA_os 3 W/K, ≈ 80 % of the way): running T_k 63.6, T_o 56.6 °C, 33 g dissolved (3.4 wt %); Cd CR 0.2
  0.963 (COP ratio 0.839), CR 0.5 0.985. Bracket at CR 0.2: Cd 0.963–0.975 (default at the favourable
  end), against 0.995 without the oil. Aardoom et al. 2021 (hybrid thermal model, oil as in Sanvezzo
  Jr & Deschamps) and Leclercq's thesis (oil through the scroll's compression chamber, OCR) bring no
  sump data. To narrow it: a sump temperature measured on a heat-pump scroll.
- Charge margin (2026-12-21, `feature/oil-charge-margin`; `cycling_machine(; charge_margin)`,
  `oil_margin_table` in `examples/oil_outgassing.jl`; no receiver, so the extra charge subcools the
  condenser; the oil's running content added on top of the circuit's charge in each case). CR 0.2,
  t_on 600 s:

  | margin | charge | subcooling | Q, COP steady | Cd no oil | Cd default oil | Cd oil near shell |
  |---|---|---|---|---|---|---|
  | 0 | 210 g | 2.1 K | 5823 W, 3.951 | 0.995 | 0.975 | 0.963 |
  | +5 % | 220 g | 3.8 K | 5885 W, 3.968 | 0.995 | 0.987 | 0.975 |
  | +10 % | 231 g | 5.2 K | 5932 W, 3.974 | 0.995 | 0.996 | 0.994 |

  With 5 K of subcooling at the design point the oil's effect on Cd vanishes (the condenser's liquid
  buffers the ≈ 40 g the cold oil holds); with 2 K it costs 2–3 % of Cd. The design charge of 2 K
  subcooling is also below the steady optimum (+10 %: +1.9 % heat, +0.6 % COP). The oil's effect is
  thus a property of an undercharged circuit, not of the oil alone; the season should use a charge
  with a realistic margin (decision pending), and then the oil can stay off (`oil = nothing`).
- Reading: the oil's effect works through the charge (≈ 0.3 % of heat per gram short, this circuit:
  210 g in evaporator and condenser, 2 K subcooling, no receiver: critically charged); the desorption
  rates hardly matter, the oil's temperature does. With a charge margin the effect shrinks: to be
  quantified before the season uses it. Rig of `test/dynamic_cycle.jl`: its start after a stop of
  minutes fails as its evaporator fills, with or without the oil (pre-existing; not used by the study).

### Season charge and Carnot check (2026-12-22, `feature/season-charge`)
**Charge.** Season of `part_load_season` (Stockholm, R290, perfect superheat control, no cycling or
standby losses), the charge set for a subcooling at B0/W35 (borehole wall 0 °C):

| charge set for | charge | SCOP inverter | SCOP on/off | mean subcooling inv. / on-off | inverter flash gas |
|---|---|---|---|---|---|
| saturated liquid (reference) | – | 5.984 | 4.769 | 0 / 0 K | 0 |
| 3 K (7d) | 299 g | 5.925 | 4.801 | 0.15 / 2.4 K | 3829 h |
| **5 K** | 320 g | 6.016 | 4.818 | 0.8 / 4.7 K | 390 h |
| 7 K | 348 g | 6.043 | 4.806 | 2.3 / 7.0 K | 0 |
| 5 K, homogeneous void | 302 g | 6.044 | 4.818 | 2.4 / 5.3 K | 0 |

- 5 K: +1.5 % (inverter) and +0.35 % (on/off) against the 3 K charge; 7 K adds 0.4 % for the inverter
  (void-model dependent), −0.25 % on/off, for 28 g more. With the model's Cd (no oil) and 8 W standby: 5.94 / 4.68.
- A fixed 5 K is not feasible for the inverter from ≈ −2 °C outdoors up: at low speed the condensing
  temperature is only 2.8–3.5 K above the return water.
- Cd with the charge at the season's level (`cycling_machine(; charge_margin)`, 10-min runs), COP ratio
  of the cycle at CR 0.2 / 0.5:

  | point | subcooling | no oil | oil, default | oil, near shell |
  |---|---|---|---|---|
  | on/off +3 °C | 4.7 K | 0.984 / 0.990 | 0.984 / 0.993 | 0.924 / 0.990 |
  | inverter +6 °C, speed 0.3 | 2.1 K | 0.989 / 0.992 | 0.989 / 0.994 | 0.926 / 0.990 |
  | inverter +6 °C, speed 0.3 | 1.2 K | 0.989 / 0.992 | 0.958 / 0.994 | 0.906 / 0.953 |

  Without the oil Cd hardly depends on the charge: the `CD_MODEL_POINTS` tables stay valid. With it, "no
  effect at 5 K" (D2c-9, reference point) does not hold generally: an oil near the shell's temperature
  still costs 6–9 % at CR 0.2. The inverter's season charge leaves less subcooling at minimum speed
  (≈ 0.3 K and less) than the cases above: not run, probably worse.

**Cd against measurements.** EN 14825's Cd for water-based units counts the compressor-off power only,
Cd = 1 − P_off/P_on; restart losses are taken as negligible. Its default 0.9 thus stands for a standby
of 10 % of the compressor's power, not for a cycling loss, and must not be combined with
`StopLosses` (no derivation of the 0.9 found). Corberán et al. 2013 (27 kW R410A water-to-water, scroll,
solenoid valve closed at the stop, 100 L tank): start-up losses negligible, standby 60 W, Cd 0.991.
The model at their cycles (140/870, 285/241, 454/150 s on/off): −3.3, −1.4, −0.7 % COP; their COP
uncertainty is ≈ 2.4 %. Fuentes et al. 2016 (REHVA J.; 40.5 kW): significant start-up losses with a 50 L
tank (1 − 0.22 (1 − CR)), small with 1000 L. So the model's small loss needs isolated sides and enough
water: a 10-min run with a 5 K deadband takes ≈ 80 L at CR 0.5, up to ≈ 170 L at CR → 0.

**Carnot check** (user, 2026-12-22; `examples/carnot_check.jl`). η_ref: compressor-only COP over Carnot
between Te and Tc. η_fluid: COP with EN 14511's boundary (compressor + pump power of the unit's own
pressure drops) over the ideal COP between the mean water and mean brine temperatures.

| brine in 0 °C, water in 30 °C | Q1 | Te / Tc | COP (EN) | η_ref | η_fluid |
|---|---|---|---|---|---|
| on/off, full speed | 6.6 kW | −6.3 / 38.6 °C | 4.22 | 0.62 | 0.46 |
| inverter, speed 1.0 | 6.6 kW | −6.3 / 38.6 °C | 4.10 | 0.60 | 0.45 |
| inverter, speed 0.75 | 5.0 kW | −5.7 / 36.5 °C | 4.38 | 0.61 | 0.47 |
| inverter, speed 0.5 | 3.3 kW | −4.8 / 34.3 °C | 4.70 | 0.61 | 0.50 |

The water leaves at 32–34 °C, not 35 °C: compare η_fluid, not the COP. Over the season η_ref is 0.55–0.62
(inverter) and 0.59–0.65 (on/off) in every bin; η_fluid 0.39–0.49 and 0.38–0.48.

Certified brine-to-water heat pumps ≤ 20 kW, 0/35 (Heat Pump Keymark, via the hplib database, Tjaden et
al., CC BY 4.0, state 2024-10; 132 distinct ratings, 19 manufacturers; variants of one machine may count
more than once); η_fluid = COP/8.99 (brine 0/−3 °C, water 30/35 °C):

| group (certification year) | n | COP p10 / median / p90 | η_fluid median (p90) | SCOP 35 °C, average climate, median (p90) |
|---|---|---|---|---|
| on/off, all | 64 | 4.13 / 4.54 / 4.82 | 0.51 (0.54) | 4.90 (5.26) |
| on/off 2019–2020 | 25 | 4.16 / 4.60 / 4.86 | 0.51 (0.54) | 5.15 (5.31) |
| on/off 2023–2024 | 12 | 4.29 / 4.58 / 4.79 | 0.51 (0.53) | 4.72 (5.09) |
| inverter, all | 68 | 4.29 / 4.71 / 5.00 | 0.52 (0.56) | 5.25 (5.75) |
| inverter 2019–2020 | 28 | 4.23 / 4.66 / 4.91 | 0.52 (0.55) | 5.26 (5.64) |
| inverter 2023–2024 | 19 | 4.19 / 4.78 / 5.15 | 0.53 (0.57) | 5.45 (6.06) |

- Best: 5.33 (η 0.59, SCOP 6.5–6.7; 6 kW, R32, 2024). One manufacturer's inverter series: COP 4.72–4.87,
  SCOP 5.2 (2017, R407C) → 5.05–5.10, 5.7–5.9 (2023, R454B). The progress is in the inverter machines, more in the
  SCOP than at 0/35; on/off units are flat. The year is that of the certificate, not of the design.
- The model's machine is not optimistic: η_fluid 0.46 (on/off) is at the 11th percentile of the certified
  on/off units, 0.50 (inverter, half speed) at the 22nd of the inverters; the speed of the certified
  ratings is not given. A state-of-the-art inverter would reach 0.55–0.59, 10–20 % more COP.
- The season's SCOP is high because of the temperatures (heat-weighted, inverter: brine in 3.5 °C, water
  24/26 °C, Te/Tc −1.7/27.6 °C). With the brine entering at 0 °C in every bin, as EN 14825: 5.5 inverter,
  4.7 on/off (before cycling and standby; Stockholm bins, not EN 14825's). The check does not test the
  temperatures: the borehole line and the heating curve stay the main assumptions of the absolute SCOP.
