# Hunting: literature check (2026-12-13)

Goal (user, 2026-12-13): hunting is to be avoided, but the model must predict *when* it occurs, so
that operating conditions can be chosen with minimal hunting time. Our dynamic model so far
(D1 + zone switching + superheat cells + suction line, branches 8a/8b and `feature/superheat-cells`)
gives stable loops with the physical lags; it hunts only with an imposed 10–20 s dead time.

First pass from abstracts and citing documents; the second section below is from the full texts
the user added to `assets/docs/` (gitignored).

## What the literature says
1. **Linear valve + evaporator models do not hunt; the valve's nonlinearity does.** Mithraratne &
   Wijeysundera (IJR 25(7), 2002), TXV-controlled dry evaporator, experiments and a distributed
   model: a linear TXV model with the distributed evaporator predicts the stable responses well but
   *fails to reproduce the hunting* observed under some conditions; with the experimentally
   determined (hysteretic) TXV input–output characteristic the distributed model reproduces the main
   features of the hunting. Amplitude and frequency depend mainly on the static superheat setting,
   the heat load and the bulb time constant. This matches our finding.
2. **Minimum stable superheat (MSS, Huelle 1967/1972).** Below a load-dependent minimum superheat the
   evaporator outlet signal becomes unstable (two-phase fluctuations reaching the outlet and the
   bulb): the evaporator, not the valve, sets the least possible superheat. The MSS line (MSS vs
   load) separates stable and unstable operation. Shown also for electronic valves (Chen et al.,
   IJR 2002). Shang, Wu & Fang (IJR 59, 2015): an MSS model for a variable-speed system from a
   critical condition on the evaporator outlet (bubble dynamics), a modified MSS line with a maximum
   and a minimum, optimal superheat vs compressor speed. Danfoss's MSS controller (1987) searches
   the boundary on line (lower the setpoint until the signal becomes unstable, then back off).
3. **Static criterion (vendor):** instability is a risk where the valve characteristic is steeper
   than the evaporator characteristic at the operating point (Alfa Laval refrigeration manual);
   too little superheat makes the evaporator unstable; the minimum stable signal depends on the
   valve, the evaporator and the bulb position (SWEP handbook).
4. **Plate evaporators are more prone:** an ORC study found a plate evaporator unstable below ≈ 10 K
   exit superheat where a shell-and-tube one was stable from 0 to 17 K (Energies 7, 2014; ORC, not
   a heat pump). A TXV turndown below ≈ 70 % of capacity leads to instability (Danfoss, process
   cooling).
5. **Electronic valves:** the superheat loop is identified as first order plus dead time (gain, time
   constant, delay from step tests; 63 % rule); the parameters change with evaporating temperature
   and compressor speed, hence on-line auto-tuning PI. The dead time is attributed to the refrigerant
   transit through the evaporator. No numbers found in the abstracts.
6. Illinois ACRC report (Lenger, Jacobi & Hrnjak, 1998; *not read*, snippets only): a TXV model with
   an evaporator, steady and transient superheat for different valve designs; a snippet mentions a
   plate evaporator with water in which suction-pressure fluctuations and valve geometry drove the
   hunting without superheat feedback. To read if the PDF can be obtained.

## From the full texts (papers added to `assets/docs/`, 2026-12-13)
- **Mithraratne & Wijeysundera 2002** (TEV, R134a, counter-flow tube-in-tube with water; Danfoss
  TEN2): hunting set by the static superheat setting and the load; a linear TEV model with a
  distributed evaporator reproduces the stable and under-damped responses but not hunting. The
  measured TEV input (bulb − evaporator pressure) / output (flow) loop shows **stiction**: the valve
  stays open while the pressure difference falls, then closes rapidly when the spring overcomes the
  friction ("flat" flow peaks). With this hysteresis loop the model reproduces the hunting; "even a
  small amount of hysteresis" makes a stable system hunt; amplitude grows with the hysteresis, with
  decreasing load and decreasing static superheat; a larger bulb time constant reduces it (bulb
  time constant 20 s assumed, Broersen). Periods ≈ 100–120 s (figures).
- **Andersen et al. 2002** (Danfoss radiator TRV, grey box): first-principles force balance on the
  stem with a Dahl friction model driven by the bulb temperature rate, dF/dt = σ v (1 − F/F_max
  sgn v), v = dT_g/dt: an ODE form of the hysteresis, parameters identified from data.
- **Lenger, Jacobi & Hrnjak 1998** (ACRC TR-138; concentric-tube, *not* plate): forced suction
  pressure oscillations give large superheat responses in a band of periods 50–100 s. Literature
  review: Stoecker (Bode) transport lag destabilises, tube thermal time constant < 5 s or > 2 min
  for stability; Najork: stable if the valve temperature gain < critical gain = time constant /
  dead time; de Bruijn et al.: measured hunting period ≈ 145 s; Tassou & Al-Nizari: TEV superheat
  oscillations 1–12 K at 0.008 Hz (cold start), 6–10 K at 0.006 Hz; Hewitt et al. (PHE + TEV):
  instabilities at both high and low superheat, short liquid bursts at the outlet, recommend a
  longer distance from the PHE outlet to the bulb; Schoen: valve oversizing magnifies but rarely
  causes hunting; Broersen: a larger bulb resistance damps hunting (slower start-up).
- **Chen et al. 2008** (9.9 kW DX A/C, variable-speed, TEV and EEV in parallel): measured MSS rises
  with load, piecewise: TEV 3.2 K (≤ 5.8 kW) → 6.5 K (≥ 8.4 kW); EEV 4.2 → 6.1 K. Hunting criterion
  ±0.5 K. Speed increases can move a fixed setting into the unstable region (sustained hunting);
  large speed decreases cross the MSS line in the transient (temporary hunting); smaller steps avoid
  it.
- **Shang, Wu & Fang 2015** (R22 chiller, double-pipe, EEV): physical MSS criterion: nucleate
  boiling stops when the evaporator heat flux falls below the onset-of-nucleate-boiling flux
  q_ONB = 2σ T_sat α_conv / (r_crit ρ_v h_lv) (Steiner & Taborek; r_crit = 0.3 µm, α_conv liquid
  Dittus–Boelter); then the heat transfer deteriorates, superheat drops, the controller over-closes
  and the loop hunts (simulated, their Fig. 6); MSS predicted within 5 % (3.2–5 K for 18–30 kW).
  MSS falls with the heat flux (part load): superheat setting along the MSS line +1–7 % COP.
- **Huang et al. 2019** (R32 chiller, plate evaporator and condenser, EEV): two mechanisms. Near
  0 K superheat the evaporator outlet alternates between superheated and mist flow (random,
  seconds, suction temperature only: Huelle's explanation confirmed). A cycle-wide self-excited
  oscillation (period 8–21 min, shorter at higher compressor speed, ±0.5 K Te) arises where the
  flow pattern after the EEV alternates (separated / bubbly), an abrupt change of the valve's
  discharge coefficient: a closed-cycle mechanism (D2).
- **Gruhle & Isermann 1985** (ACC; air coil, R12-era tube evaporator 19.3 m, n lumped sections
  with an x-dependent wall-to-fluid coefficient from Chawla: rising to ≈ 9 kW/m²K near x ≈ 0.8,
  falling to the vapour value at x = 1): (a) with constant inputs the dryout point fluctuates
  (14.0–15.2 m, ≈ 5 Hz, simulated) — the steep drop of α at dryout acts "almost as a switch":
  a first-principles origin of Huelle's outlet fluctuations (the frequency may depend on the
  section discretisation; not validated against measurements in the paper); (b) the superheat
  response to the valve is nonlinear and asymmetric (±0.2 of 20 turns); air-side disturbances
  are slow (wall capacity), compressor speed fast; (c) TXV hunting explained as **too high
  proportional gain** (fixed by M_max and the opening superheat at valve selection): simulated
  period ≈ 12 s, liquid leaving the evaporator; measured ≈ 25 s, 2–5 K; static superheat 5 and
  7 K flood, 9 K does not (−3.5 % capacity); (d) a PI valve with lower gain (setpoint 7 K, gain
  doubled when closing below 4 K) is stable and gives +2…8 % evaporator capacity.
- **Will et al. 2025** (R290 air-to-water heat pump, 8 kW, EEV): measured MSS 8–14 K over compressor
  speed and condensing pressure (highest at high speed); MSS-based feed-forward + PI beats PI
  (IAE −31 %, COP up to +8 %).

## Check in our model (2026-12-13)
Shang's criterion with our steady loop states (TXV, example machine, 0.6 × design brine flow,
r_crit 0.3 µm, α_conv Wanniarachchi with saturated liquid at the total flow): two-phase zone flux
q₁ = Q_r1/(A ξ) over q_ONB = 2.82 / 2.43 / 2.11 / 1.84 at Te −10.0 / −13.5 / −17.0 / −20.6 °C
(q₁ 10.2 → 7.5 kW/m², q_ONB 3.6 → 4.1 kW/m²): the margin to the onset of nucleate boiling shrinks
at low evaporating temperature, as hunting is observed there (user). Lower load and lower
superheat (ξ → 1) shrink it further.

## Assessment of the ONB hypothesis (Chen 2002, Shang 2015) (2026-12-13)
The user recalls a professor unconvinced by Shang's assumption. Checked against the other papers:
- **The existence of an MSS is well established** (Huelle 1967/72; Chen 2002 with the valve fixed;
  Chen 2008 TEV and EEV; Shang 2015; Will 2025 R290 heat pump 8–14 K). Its **mechanism is not
  settled**: Chen 2002 and Lenger 1998 state there is no verdict; three explanations coexist:
  (a) dryout / mist flow and the random motion of the transition point near the outlet (Huelle,
  Wedekind, Yasuda's HTC switch at the bulb, Gruhle & Isermann; Huang 2019 *observed* the
  superheated / mist alternation at the outlet of a plate evaporator); (b) loss of nucleate boiling
  (Chen 2002 hypothesis, Shang 2015 model); (c) valve and control nonlinearity (Mithraratne 2002
  hysteresis; Elliott & Rasmussen 2010: valve-to-superheat gain varies > 10× with flow; Huang 2019:
  flow-pattern change after the valve).
- **Evidence for (b) is indirect.** Chen 2002 saw a sudden superheat drop at fixed valve opening
  below ≈ 4 K and *inferred* a loss of nucleate boiling from temperature differences, supported by
  pool-boiling hysteresis data (R22 on a nickel tube), not flow-boiling measurements. Shang 2015
  turns it into a criterion, but:
  1. q_ONB (Steiner–Taborek) is the flux needed to *start* nucleation; below it heat transfer is
     convective evaporation, which at high quality in annular flow is not necessarily poor (flow
     boiling: nucleate boiling is suppressed at high quality anyway, the convective term dominates;
     the abrupt HTC drop near the outlet is dryout). The onset of boiling in forced convection is
     itself "a matter of judgment" (Bergles & Rohsenow).
  2. The flux in the criterion is the *average* Q/S over the whole evaporator, while nucleation is
     local; the flux varies strongly along the exchanger and near the dryout point.
  3. The superheat does not appear in the criterion: q = q_ONB fixes an evaporating condition and
     the MSS follows from the cycle model (compressor, condenser) at that condition; the bubble
     radius r_crit = 0.3 µm (extruded tubes) is a tuning constant. Agreement within 5 % over
     3.2–5 K on one rig with fitted compressor maps is weak evidence for the mechanism.
  4. The dynamic illustration (their Fig. 6) shows the controller cycling across q_ONB in their
     model, not a measured switch of heat-transfer regime.
- **Conclusion:** do not base hunting predictions on the ONB criterion alone. The q₁/q_ONB margin
  computed above is one indicator, flagged as a hypothesis. Robust ingredients: the MSS as an
  input (an MSS line from data or literature, to calibrate), the linear stability margins of the
  dynamic model, the static valve-vs-evaporator slope criterion, valve hysteresis, and a generic
  low-superheat nonlinearity at the outlet (HTC or signal), whose form can be compared between (a)
  and (b).

## Load dependence of the MSS: two mechanisms (2026-12-14)
The predicted MSS lines of the model (ROADMAP, "The standard map") rise at part load and at low
evaporating temperature: the loop-gain mechanism (evaporator gain dSH/dṁ high at low superheat,
low flow, low Te). The literature has both load trends:
- **rising at low load:** Mithraratne & Wijeysundera 2002 (TEV hunting amplitude grows with
  decreasing load and static superheat), Danfoss (TXV turndown below ≈ 70 % unstable), the user's
  rig;
- **rising at high load:** Chen et al. 2008 (TEV 3.2 → 6.5 K, EEV 4.2 → 6.1 K with load),
  Will et al. 2025 (highest MSS at high compressor speed), Shang et al. 2015 (lower MSS at part
  load, via the unsettled ONB criterion), Huelle's original line: the outlet
  two-phase fluctuations (mist, dryout front), stronger at high heat flux.
A complete MSS line may need both: the loop-gain branch (predicted from first principles here) and
the outlet-fluctuation branch (needs a dryout/mist outlet model, or data via `MistOutlet`).

## Dryout in plate evaporators: literature and a first check (2026-12-14)
- No dryout-quality correlation for plate heat exchangers could be read (Claesson 2005, cited in the
  ASHRAE RP-1352 review as x_dryout(Bo, NTU_sp), not accessible; publisher pages blocked). Plate
  data are mixed: some show the coefficient still rising above x ≈ 0.7, an IR study of R32/R410A in
  a BPHE (Longo et al., Appl. Therm. Eng. 2022: thermocouples, not IR; read in full later, see
  below — the "peak at x ≈ 0.45–0.6" of the search snippet was wrong: it rises to x ≈ 0.9). A three-zone (two-phase, liquid
  deficient, superheat) brazed evaporator model found the mean coefficient sensitive to the dryout
  quality but the total duty not.
- Kim & Mudawar 2013 (IJHMT 64, 1226–1238; 997 points, 26 sources, MAE 12.5 %):
  x_di = 1.4 We_fo^0.03 P_R^0.08 − 15.0 (Bo P_H/P_F)^0.15 Ca^0.35 (ρ_g/ρ_f)^0.06,
  We_fo = G² D_h/(ρ_f σ), Ca = μ_f G/(ρ_f σ), Bo = q''_H/(G h_fg), P_R = p/p_crit;
  range D_h 0.51–6 mm, G 29–2303 kg/m²s, Bo (0.31–44.3)·10⁻⁴, P_R 0.005–0.78.
- Our plate evaporator (D_h = 2b/ϕ = 3.2 mm, PI 3.5 K, brine B−5…B10 × speed 1.0/0.75/0.5):
  G = 4.5–13 kg/m²s (**below the range**: plate evaporators run at low channel mass flux),
  q'' = 4.5–12 kW/m², Bo ≈ (23–27)·10⁻⁴, x_di = 0.80–0.84: nearly constant, since q'' and G scale
  together with the load; slightly lower at full speed and cold brine. Extrapolated: to be used as
  a parameter with a sensitivity range, not as a prediction.
- Gruhle & Isermann 1985 used a Chawla α(x) with the drop between x ≈ 0.8 and 1 (tube).
- **Claesson 2005** (KTH PhD thesis, CBE with R134a/R22, domestic heat pump rig; full text read):
  the TLC-measured "superheat" area was larger than single-phase correlations require; after
  ruling out other causes he attributes it to dryout + mist flow (single-phase gas coefficient
  assumed in the mist zone), and correlates the estimated dryout quality (local, eq. 222):
  x_dryout = 1.00 − 313.8 (Bo X_LM) + 118554 (Bo X_LM)², X_LM² = (Δp/L)_l/(Δp/L)_g;
  range q'' 5.5–15 kW/m², ΔT_sup 0.5–10 K, G 8.0–23.6 kg/m²s, Bo 0.005–0.025, X_LM 6.7e-4–0.047,
  one-side heated channel. Dryout occurs earlier with higher mass and heat flux. Caveats in the
  thesis itself: "no hard evidence that mist flow does occur"; swirl flow may re-wet the walls
  (Pelletier 2002 saw a distinct wet → dry transition without droplets); the change of view came
  late in the project. The quadratic has its minimum x = 0.79 at Bo X = 1.3e-3.
- Our R290 evaporator: G 4.5–13 kg/m²s (in range), Bo = (2.1–2.7)·10⁻³ (**below**: the latent
  heat of R290 is ≈ 2 × that of R134a). With X_LM ≈ X_tt (manufacturer friction law unknown),
  eq. 222 gives x_dryout ≈ 1 (no mist zone) at our Bo; 0.999 at Bo 0.01, 0.79 at 0.025.
  Kim & Mudawar (tubes, G outside range) gives 0.80–0.84: the two disagree.
- First-principles remark: in a DX evaporator the mean boiling number of the two-phase zone is
  Bo = q''/(G h_fg) ≈ (1 − x_in) A_flow/(ξ A_heat): set by geometry and inlet quality, nearly
  independent of the load (0.0021–0.0027 over all map points). A load dependence of dryout must
  come from the local heat flux near the outlet end (warm brine side in counter flow), not from
  the mean.
- Wu & Webb 2002 (brazed aluminium plate-fin evaporator, three zones: two-phase, liquid deficient,
  superheat; x_d = 0.7–0.9 after Pierre and Sthapak): the mean coefficient is sensitive to x_d,
  the duty is not. Will et al. 2023 (R290 BPHE, IR method): no separate low-α zones visible
  (condenser mode); a method paper, no evaporator dryout result.

- **Amalfi, Thome, Solotych & Kim 2016** (IJHMT 103; R245fa, prototype plate 1 mm pressing depth,
  β 65°, electrically heated, high-resolution IR; G 10–85 kg/m²s, q 0.2–4.1 kW/m², T_sat 19–35 °C,
  x 0.05–0.90): quasi-local coefficients 1250–4800 W/m²K, rising with x up to ≈ 0.05–0.1, then
  falling (≈ half at x 0.2–0.45 for G 15–35); strongly heat-flux dependent at low quality (nucleate
  boiling), not at high quality; a sudden drop near the outlet port attributed to partial dryout from
  maldistribution, less with higher mass flux. Notes that averaged data over large quality changes
  are not useful for local methods.

- **Longo, Mancin, Righetti & Zilio 2022** (Appl. Therm. Eng. 215, 118930,
  doi:10.1016/j.applthermaleng.2022.118930; R32 and R410A, BPHE test section with one refrigerant and
  two water channels, counter flow, up-flow, 36 thermocouples in thick plates: local coefficient in 9
  sections; T_sat ≈ 10 °C, G 10–39 kg/m²s, q 0.6–37 kW/m², x_in 0.28–0.38 → x_out ≈ 1.00, the
  operating condition of real evaporators): the coefficient is lower in section 1 (inlet
  distribution), **rises with quality** from ≈ 2000–5000 W/m²K at x ≈ 0.4 to ≈ 4000–8000 at
  x ≈ 0.85–0.95, then **drops steeply from dryout inception in sections 8–9** (to near zero at x = 1);
  dryout starts **earlier at lower mass velocity** (≈ 0.9 at 10–15 kg/m²s, ≈ 0.95 at 30–39). Nucleate
  boiling governs (Cooper MAPE 14 / 12 %, Longo 2015 model 12 / 9 %, Amalfi 2016 correlation 6.5 /
  10 %); mass velocity and heat flux vary together in the tests (constant quality change), so their
  effects cannot be separated. Compared with Claesson's dryout correlation (x_dryout ≈ 1 at R290
  boiling numbers, dryout earlier at *higher* mass flux) this points the other way: at our low
  channel mass fluxes (4.5–13 kg/m²s) dryout inception around x ≈ 0.9 is plausible.

- **Wen & Mishra (eds.) 2018, *Intelligent Building Control Systems*, Springer** (book added
  2026-12-15). Ch. 4 (Rasmussen et al., *HVAC system modeling and control: vapor compression
  systems*), a review: finite-volume and moving-boundary heat exchanger models give only small
  differences when initialised alike (response speed, steady values) — as our cross-check;
  switched moving-boundary models for phases appearing/disappearing (our zone switching); dynamic
  pressure drop not critical; **the mean void fraction is the universal MB closure, usually
  time-invariant around one operating point, but "the predicted amount of refrigerant charge is
  strongly correlated to the assumed void fraction", so over a wide operating range a void
  correlation evaluated at the condition (or a time-varying mean void) is more appropriate** — our
  key uncertainty; TEV: bulb as a first-order lag (as `BulbTXV`), hunting from the evaporator–TEV
  interaction off design or poor valve selection, TEV models rarely validated and the technology
  being replaced by EEVs; EEV control mostly PID, gain scheduling (Rasmussen & Alleyne 2010),
  cascaded superheat control (Elliott et al. 2011); hunting identification and elimination in HVAC
  loops (Chintala et al. 2015, ASHRAE Trans. 121). Ch. 5 (Burns et al., MERL, MPC of multi-zone VRF
  systems): the plant is nonlinear and high order, but in the 0.001–0.1 rad/s band (1–60 min) well
  approximated by low-order linear models identified at a few loads (50–85 % capacity) — our
  hunting periods (≈ 45 s, 0.14 rad/s) lie just above that band; their MPC does not regulate
  evaporator superheat but the compressor discharge temperature (energy-optimal reference, a
  lower bound on the discharge superheat), which sidesteps the MSS problem — a design alternative
  for the hunting map.

- **Yang, Pollock & Wen 2015** (Control Eng. Pract. 39, 67–89; gain-scheduled H∞ control of a VCC
  for electronics cooling, R134a, EEV + variable-speed compressor; overfed evaporator, the outlet
  two-phase near the critical quality): lumped single-zone heat exchangers plus a state for the
  **wall temperature at the evaporator end**, whose coefficient drops near dryout,
  H = c₁ e^{c₂(x_crit − x_out)} (c₁ 2300 W/m²K, c₂ 20, fitted to transition-boiling data): the
  wall storage at the dryout region is a state — what the quasi-steady split of `DynamicEvaporator`
  lacks and the finite volumes have (where dryout did not stabilise). Method: Jacobian
  linearisation on a 4-D grid of operating points, the linear models clustered (by heat load, or
  better by condenser pressure and end-wall superheat), local robust controllers, scheduled between
  clusters. Literature review: a fixed linear controller tuned at the design point oscillates away
  from it (Qi & Deng 2009; Schurt, Hermes & Trofino Neto 2010, household refrigeration with a brine
  evaporator, who searched the closed-loop stability boundary with brine temperature and flow steps
  — the procedure of our map); EEV opening → superheat is non-minimum phase (Pollock 2012);
  gain-scheduled superheat PI (Catano et al. 2013; Rasmussen & Alleyne 2010).
  Consequence for us: the hunting map is a map of loop gain vs plant gain; a Kp scheduled with the
  operating point (compressor speed, Te) can keep the MSS low across the map.

## Consequences for the model
- Our negative results are consistent with (1): with linear valves and physical lags the loop is
  stable. The missing ingredients are nonlinear: **valve hysteresis/friction** (TXV: bulb–diaphragm–
  spring with stem friction; first-principles TXV with friction: Andersen et al., IFAC 2002, Dahl
  model; Eames et al., IJR 2014; EEV: stepper deadband/quantisation, describing function with
  hysteresis: Prsić et al.) and the **MSS** of the evaporator (stochastic two-phase carry-over at
  low superheat, load dependent).
- A hunting prediction can then be framed as (a) a static check (valve slope vs evaporator slope,
  superheat setpoint vs MSS(load)) and (b) dynamic limit cycles with the valve nonlinearity
  (describing function or simulation), mapped over the operating envelope (brine temperature,
  compressor speed, valve size and setting).

## Sources
- Mithraratne & Wijeysundera 2002: https://www.researchgate.net/publication/223608683 ; https://iifiir.org/en/fridoc/an-experimental-and-numerical-study-of-hunting-in-119396
- Chen et al. 2002 (MSS control, EEV): https://www.sciencedirect.com/science/article/abs/pii/S0140700701001074
- Shang, Wu & Fang 2015: https://www.sciencedirect.com/science/article/abs/pii/S0140700715002352
- Instability of expansion valve–dry evaporator systems (ATE 2020): https://www.sciencedirect.com/science/article/abs/pii/S1359431119323257
- Danfoss, evaporator injection algorithm (MSS): https://www.danfoss.com/en/about-danfoss/articles/dcs/evaporator-injection-algorithm/
- Danfoss, superheat control for process cooling: https://www.danfoss.com/en/about-danfoss/news/dcs/how-to-optimize-superheat-control-for-process-cooling/
- Alfa Laval, PHE for refrigeration, technical reference manual: https://www.alfalaval.com/globalassets/documents/microsites/heating-and-cooling-hub/technical-reference-manual-refrigeration.pdf
- SWEP refrigerant handbook, TEVs: https://www.swep.net/refrigerant-handbook/4.-expansion-valves/adf6/
- ORC plate vs shell-and-tube (Energies 7, 2014): https://doi.org/10.3390/en7042436
- EEV FOPDT / auto-tuning: https://www.sciencedirect.com/science/article/abs/pii/S0140700710002896 ; https://ieeexplore.ieee.org/document/8244137/ ; https://docs.lib.purdue.edu/cgi/viewcontent.cgi?article=2108&context=iracc
- TXV models with friction/hysteresis: https://skoge.folk.ntnu.no/prost/proceedings/ifac2002/data/content/02986/2986.pdf (Andersen et al.); https://www.sciencedirect.com/science/article/abs/pii/S0140700713001576 (Eames et al.); https://scidar.kg.ac.rs/bitstream/123456789/18865/1/saum2016_prsic.pdf (EEV describing function)
- Lenger, Jacobi & Hrnjak 1998, ACRC: https://www.ideals.illinois.edu/items/11892 (PDF not accessible)
