# Hunting: literature check (2026-12-13)

Goal (user, 2026-12-13): hunting is to be avoided, but the model must predict *when* it occurs, so
that operating conditions can be chosen with minimal hunting time. Our dynamic model so far
(D1 + zone switching + superheat cells + suction line, branches 8a/8b and `feature/superheat-cells`)
gives stable loops with the physical lags; it hunts only with an imposed 10–20 s dead time.

Most full texts were not accessible (paywalls; the Illinois ACRC report returned 403): the points
below rest on abstracts, citing papers and vendor documents. To verify against the papers.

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
