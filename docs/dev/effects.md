# Effect sizes: what matters, when, and the simplest adequate model

A ledger of the effects studied so far (details and runs in `ROADMAP.md`, branch in the last
column). Purpose: decide what a simplified model can leave out, and under which conditions it
cannot (user, 2026-12-12). Numbers are R290 unless stated; they come from different machines and
baselines (study plates before 12, compact Longo machine after; constant-efficiency or scroll
compressor), so read them as orders of magnitude for the conditions given, not as one consistent
set. COP1 = Q1/(W + pumps) at the closed-cycle optimum of the brine flow unless stated; SCOP over
the Stockholm season (inverter / on/off).

Size classes: **dominant** (≥ 5 %), **first order** (1–5 %), **second order** (0.2–1 %),
**negligible** (< 0.2 %), each for the quantity named.

## Building side and operation

| effect | size | when it matters | simplest adequate model | source |
|---|---|---|---|---|
| condenser water inlet temperature (heating curve) | dominant: COP1 +22…+25 % at Tb 8 °C (−8 K water), 0 on the design day | any COP level or season figure | heating curve (water inlet = return); the building only through this interface | 11b, 12b |
| inverter vs on/off | dominant: SCOP +16…+25 % (steady state, no cycling losses) | seasons | speed in the scroll model; on/off as a run fraction | 11c, 12b, D4 |
| cycling loss (on/off, minimum run 10 min) | first order on/off: SCOP −1.3 % (Cd(CR) at the season's points, COP ratio 0.975–0.995; −1.6 % from the cold reference point alone); inverter −0.24 % (minimum speed: shell at 37 °C); EN 14825's default Cd 0.9 gives −21 % / −3.9 %, but it stands for the compressor-off power, not for restarts: do not add standby to it | on/off machines, cold bins (lower COP, hotter shell); short runs with little water (measured up to ≈ −18 % at CR 0.2 with 50 L on 40 kW, Fuentes 2016; negligible with 100 L on 27 kW, Corberán 2013) | `season_scop(ops; Cd = CD_MODEL_POINTS[mode])`; one table per mode is within 0.4 % SCOP; the compressor shell's thermal mass is most of it | D2c-2b, D2c-4, D2c-6, D2c-10 |
| crankcase heater during stops | depends on the control, not on physics: always on (30 W) −3.5 % inverter / −5.9 % on/off, −5.6 / −7.5 % if powered in summer; thermostat (shell 10 K above the low side's saturation at rest) 0 in a 20 °C enclosure; at 5 °C −2.1 % on/off, −2.8 % inverter (its shell runs cool at minimum speed, so the heater is on for most of each stop) | always-on control, cold enclosures, units powered all year | `StopLosses` in `season_scop`: off-hours × power; for a thermostat the shell's cooling (C, UA_amb) | stop-losses |
| standby power (8 W assumed) | first order: SCOP −1.0 % inverter, −1.6 % on/off (season off-hours); −1.6 / −2.1 % all year | season and rated SCOP comparisons | a constant over the off-hours | stop-losses |
| optimal vs fixed brine flow | second order: seasonal COP1 +0.6 % (continuous full load); at part load the optimum follows the speed (0.35–0.6 × design) | pump energy, the optimal-flow question itself | flow grid per bin, or daily optimum | 8b, 11c, 11e |

## Ground and borehole

| effect | size | when it matters | simplest adequate model | source |
|---|---|---|---|---|
| borehole laminar–turbulent heat transfer | a kink (sharp or linear blend) moves Te by 2 K and Q2 by 7 % across Re 2300; with a C¹ blend the optimal flow switches branch at a Tb uncertain by ± 4 K, COP1 flat between the branches (< 0.2 %) | Re 2300–1e4 (design flow ≈ 2500–3200); which branch the optimal flow takes | `GnielinskiTransition` (C¹: needed for smooth solves); the COP level does not depend on the branch | B6, B7, 6f, #48 |
| filling: grout 1.5 vs stagnant water | first order: COP1* +2.1…+5.0 %; grout 2.0 another +0.3…+0.8 % | borehole design; laminar range: the fluid side (≈ 0.11 of Rb* ≈ 0.19 m K/W) dominates anyway | λ of the filling | B13, 10a |
| line source vs multipole Rb | grout: ≤ 3.2 % in Rb; stagnant water: +15 % at turbulent flow | water-filled holes at turbulent flow | line source (with grout) | 10a |
| natural convection in groundwater-filled holes | not modelled; measured Rb 0.05–0.10 against 0.19 conduction-only (Spitler 2016) | water-filled holes (Swedish practice) | open (step 10) | B13, 10a notes |
| ground response (ILS) vs fixed Tb | Tb −2 K in the first day, −4 K in the first month of continuous full load, then ≈ log t | seasons, sizing | ILS with uniform steps (0.008 s per season); g-functions for multi-year | 8b |
| brine pump efficiency: constant 0.3 vs catalog/generic curve | COP1 +1.1 / 0 / −0.2 % (Tb 8 / 0 / −5 °C); SCOP −0.5 % inverter, +0.35 % on/off; optimal flow +0.03…+0.06 | part-load optimal flow (low hydraulic power, poor small-pump efficiency) | constant η for COP levels; `GenericCirculator` for part-load flows (within 0.2 % SCOP of a catalog pump); minimum speed never binds | 11e, D2 |

## Evaporator

| effect | size | when it matters | simplest adequate model | source |
|---|---|---|---|---|
| refrigerant pressure drop (pure fluid) | second order: COP1 −0.16…−0.25 %, capacity −0.3 % at design speed; optimal flow unchanged; capacity −2.5 % at 1.5 × speed with a G²-type fit (≤ 0.5 % Amalfi); friction ×1.5 after B18 | high mass flux (high speed); blends | none, or Amalfi with ε-NTU with glide | 5d, B18 |
| zeotropic glide (R454C ≈ 5–8 K) | dominant for blends: glide larger than the brine drop sets the outlet pinch and the superheat zone (25–33 % of the area) | blends | ε-NTU with glide (Qiao); a linear glide overestimates the duty by 1.1–1.6 % | 5e, 9i |
| mixture boiling degradation (Thome–Shakir) | first order for blends: Te −0.2…−0.45 K, capacity −0.6…−1.7 % | blends | factor on the pool-boiling coefficient | 5g |
| mixture surface tension rule | negligible: Δp +2 %, capacity 0.01 % | — | linear mixing | 5f |
| superheat setpoint | R290: 2 K vs 3.5 K ≤ +0.1 %, 5 K −0.15…−0.46 %; R454C on a large evaporator: 2 K +2.5 % | large evaporators, blends (superheat end pinches) | fixed superheat | 10b, 10c |
| evaporator area | ≈ +2 % COP1 per K of Te; 21 → 41 plates +1.1 % | sizing | — | 9i, 10b |

## Condenser

| effect | size | when it matters | simplest adequate model | source |
|---|---|---|---|---|
| open cycle (fixed condensing temperature) vs closed cycle | COP level off by −0.3…+6 % (9f) to −8…−10 % (9i: the real condensing temperature is 34–36 °C, not 40); optimal flow within 0.01–0.05 × design (except at the Tb where the closed cycle has already switched to the laminar branch: 0.40 at 4 °C in 10a), running the closed cycle at the open optimum costs ≤ 0.15–0.52 % (0.46–0.65 % at the switch) | open cycle fine for the **optimal brine flow**, not for COP levels; blends need the closed cycle (no fixed convention fits: −5…+18 %) | open cycle for flow optimisation of pure fluids | 9d, 9f, 9i, 10a |
| condensation coefficient: transition gravity → forced | a jump of h (−20 % at −4 % mass flow) made the optimal flow rise spuriously below Tb −2 °C | G near the transition (13–20 kg/(m² s)) | a smooth curve (`LongoJH`) | 9e |
| subcooling (fixed) | first order: 2 K +0.7…+0.9 %, 5 K +1.4…+1.7 %; optimal flow ± 0.02 | COP level | fixed ΔTsub | 11b, 12b |
| water pump (condenser) | negligible as modelled (0.01–0.02 %); a real unit's internal circuit (5–20 kPa) −0.4…−1.5 % | COP level of a real unit | constant η on the plate Δp | 11d |

## Compressor

| effect | size | when it matters | simplest adequate model | source |
|---|---|---|---|---|
| constant efficiency vs scroll (built-in ratio, leakage) | R290: COP1 +0.1…+2.0 %; R454C ± 3 % | low lift with a heating curve (over-compression: +19 % instead of +25 % at 8 °C), blends (high pressure ratios), part load | constant efficiency at full speed near the design ratio; scroll for part load and low lift | 11a, 11b, 12b |
| generic (Cuevas) vs manufacturer scroll | dominant for absolute levels: SCOP +10 % inverter, +6 % on/off | absolute COPs only; comparisons at the same compressor hold | generic scroll | D4 |
| suction line Δp and heat gain | first order (estimate): ≈ 1 K of saturation, 1–3 % capacity and COP | long lines | dropped; `Δp_suction` for a sensitivity | 2026-12-09 decision |
| internal heat exchanger | first order (estimate): ≈ 1–4 % COP for R290 less its Δp | with valve control after it | deferred | 2026-12-09 decision |

## Expansion valve and control

| effect | size | when it matters | simplest adequate model | source |
|---|---|---|---|---|
| valve vs perfect superheat control | heat-pump settings ≤ 0.1 %; high (factory) settings COP1 −0.6…−1.9 %, SCOP −2.6…−2.8 % inverter, −1.2…−1.3 % on/off (the reference does not follow the load down); thermostatic COP1 −0.4…−1.4 %, SCOP −0.4…−0.5 % inverter, −0.9 % on/off | generic superheat settings, part load | fixed superheat (≈ tuned electronic valve) | 6b, 6c, D3 |
| valve dynamics, hunting, MSS | not modelled (steady state) | low evaporating temperature, small openings | open: dynamic model (D-steps) | 6b caveats |

## Refrigerant charge

| effect | size | when it matters | simplest adequate model | source |
|---|---|---|---|---|
| void-fraction model | on the charge: dominant (271–399 g design charge; Rouhani–Axelsson 1.4–2.1 × homogeneous as post-processing); on COP at fixed subcooling: none (post-processing) | charge estimates, charge as an input at part load | homogeneous in the condenser down-flow is within the direction-aware group | 7, 7d |
| charge as an input vs fixed 3 K | at the optimum (full speed) ± 0.2 %; season with any direction-aware void model −1.0…+0.8 % (inverter), +0.7…+0.9 % (on/off) against saturated liquid; −6.9 % only with an upward drift in the down-flow condenser (wrong physics) | inverter units without a receiver; charge curve (−1…−3 % at 0.9 ×, −20 % at 0.7 ×) | fixed subcooling (≈ 3 K) for COP studies; the charge balance for charge questions | 7b, 7d |
| oil (dissolved refrigerant) | 28 % of the charge; 5 / 15 wt % → −15 / +16 % of the charge; running 75–185 g with the suction state and sump temperature (NRTL, R290/POE); at rest more than the charge | charge limits (IEC m1 = 152 g), start-up | constant fraction (default) or solubility at the suction state | 7, D2c-7 |
| oil in the dynamic cycle (outgassing, the oil's temperature) | cold start after a long stop: 20-min heat deficit 957 vs 209 kJ; Cd at CR 0.2 0.995 → 0.963–0.975 (COP ratio −8 to −14 %; the oil's running temperature, suction-side to shell-side, brackets it), CR 0.5 none; through the charge the oil holds, desorption rates secondary; with +10 % charge (5 K subcooling) none at the reference point (Cd 0.994–0.996), but COP ratio still −6 % at CR 0.2 at +3 °C with the oil near the shell's temperature | critically charged circuits (≈ 2 K subcooling, no receiver), low CR, long stops (crankcase heater off) | `OilSump` (oil node, dissolved state) | D2c-8, D2c-9, D2c-10 |
| charge level, season | first order for the inverter: 5 K at B0/W35 against 3 K +1.5 % SCOP, 7 K +2.0 %; second order on/off: +0.35 / +0.1 % | inverter without a receiver (flash gas at low speed) | the charge for ≈ 5 K at B0/W35 with the charge balance | D2c-10 |

## Reading for a simplified model

- **Optimal brine flow** (the original question): an open cycle (fixed condensing temperature) with
  a constant-efficiency compressor, no refrigerant pressure drop, a fixed superheat and a C¹
  borehole transition gets the flow within ≈ 0.05 × design (not at the branch switch, where COP is flat
  anyway); condenser-side effects move it by ≤ 0.03. Needed: the borehole (Hellström, filling λ) and the pump power.
- **COP level and seasons**: the closed cycle with the water inlet from the heating curve, the
  scroll with its speed, and a fixed subcooling; pressure drops, valves with tuned settings, the
  charge balance and pump curves are each ≤ 1 %.
- **Blends**: glide, mixture boiling and the closed cycle cannot be left out.
- **Seasons against rated SCOPs**: cycling (with a minimum run time), standby and the crankcase
  heater's control together −1…−9 %; each a few lines of accounting over the off-hours, no dynamics.
- **Not yet quantified**: natural convection in water-filled holes,
  transients (hunting), defrost (not relevant for brine), size dependence of the scroll losses.
