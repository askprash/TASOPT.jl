# TASOPT.jl aerodynamics vs the NASA Common Research Model

**Question.** How close is TASOPT's drag model to independent data for a modern transport wing? The reference is the NASA CRM wing-body-tail at its design point (M 0.85, CL 0.5). It has wind-tunnel data (NTF Test 197) and CFD from the AIAA Drag Prediction Workshops (DPW-4/5/6).

**Setup.**
* **Geometry.** The CRM was built in TASOPT from the published geometry:
  * span 58.76 m, AR 9, quarter-chord sweep 35°, Yehudi break at η 0.37;
  * chords 11.90 / 7.26 / 2.73 m at the side of body, break and tip;
  * fuselage 62.75 m long and 6.2 m wide;
  * horizontal tail 92.9 m², 37° sweep;
  * no nacelles and no vertical tail, matching the test articles.
* **Evaluation.** Only TASOPT's own routines were evaluated: `aircraft_drag!`, `fuselage_drag!` and the Trefftz-plane `induced_drag!`. Coefficients use the CRM Sref of 383.69 m². The tail is unloaded (≈ WBT0, tail at 0°).
* **Reynolds number.** Runs use Re 5M (tunnel and DPW), 30M (highest NTF Re) and 40M (CRM design).
* **Units.** 1 count = 0.0001 in CD.

## Design point: M 0.85, CL 0.5

| | TASOPT | NTF exp. (classical / TWICS) | DPW CFD median | TASOPT − exp. |
|---|---:|---:|---:|---:|
| CD, WBT0, Re 5M | 0.02908 | 0.02751 / 0.02681 | 0.0272 (DPW-4, σ 6) | **+16 / +23** |
| CD, WB, Re 5M | 0.02706 | 0.02560 / 0.02493 | 0.0257 (DPW-6, σ 4) | +15 / +21 |
| CD, WBT0, Re 30M | 0.02468 | 0.02445 / 0.02385 | – | **+2 / +8** |
| CD, WB, Re 30M | 0.02313 | 0.02305 / 0.02250 | – | +1 / +6 |
| skin friction / pressure, WBT0, Re 5M | 153 / 138 | – | 125 / 148 (DPW-4) | +28 / −10 vs CFD |
| ΔCD from Re 5M to 30M, WBT0 | −44 | −31 / −30 | – | 45% steeper |
| L/D, WBT0, Re 5M | 17.2 | 18.2 / 18.6 | 18.4 | −1.0 |
| Trefftz e (polar-slope factor, CL 0.3–0.5) | 0.891 (0.83) | – (0.72 WBT0, 0.76 WB) | – | – |
| Mdd (CD 20 counts above M 0.70), WBT0 | **0.888** | 0.852 / 0.853 | ≈ 0.85 (stated), 0.856 (plot) | **+0.035** |

![Drag polar and Reynolds-number trend](fig_drag_polar.png)

*Figure 1.* (a) Drag polar at M 0.85, Re 5M. TASOPT points below CL 0.3 are omitted: the root section cl there falls below the range of the C.air table (0.4–0.9), so they are extrapolations. (b) CD at CL 0.5 against Reynolds number. NTF runs at Re 5M used boundary-layer trips; the 20M and 30M runs had free transition.

![Drag breakdown](fig_drag_breakdown.png)

*Figure 2.* Friction/pressure split at the design point. TASOPT's "pressure" includes its Trefftz induced drag (hatched). The arrow marks TASOPT's wing centre-section drag (see the third bullet below).

![Drag rise](fig_drag_rise.png)

*Figure 3.* (a) CD against Mach at CL 0.5, Re 5M. (b) The same, relative to M 0.70. The dotted line is TASOPT with the outboard t/c raised by 0.02. The DPW-4 band was read off a plot and is approximate.

![Span loading](fig_span_loading.png)

*Figure 4.* TASOPT's Trefftz loading at CL 0.5. It uses the default wide-body `cls_clo`/`clt_clo`, because no CRM spanload is published as a table.

## Conclusions

* **Cruise drag level: good.**
  * At Re 30M (the closest data to flight), TASOPT's CRM drag is within **2 counts** (classical corrections) or **8 counts** (TWICS) of the NTF measurement. Both WB and WBT0 agree to that level. That is 1–3% of total drag.
  * At the tunnel Re of 5M, TASOPT is **16–23 counts high** (6–8%). This is above the CFD scatter (σ ≈ 6 counts).
  * TASOPT's tail drag (20 counts) matches the measured tail-on increment, WBT0 − WB = 19 counts.
* **Reynolds-number scaling is too steep.** TASOPT's drag falls 44 counts from Re 5M to 30M; the NTF drag falls 30–31. TASOPT scales the whole section cd, pressure part included, as Re^−0.15 (`Reynolds_scaling`), so the 5M and 30M results cannot both be right. The two errors happen to cancel near flight Re.
  * The measured drop is, if anything, inflated: trip-dot drag at 5M and laminar runs at 30M both make it bigger. A fully turbulent comparison would differ more.
* **Friction too high, pressure about right.** TASOPT's skin friction is 28 counts above DPW-4 CFD; its pressure drag is 10 counts below. Two modelling conventions explain most of the friction excess:
  * **About 17 counts (13 at 30M): wing centre-section drag.** `wing_profiledrag_direct` averages section cd over the exposed wing, then applies it to the full reference area S, which includes the centre rectangle under the fuselage. So the fuselage-covered part of the wing is charged profile drag, on top of the fuselage's own wetted area. Fortran `surfcd2` does the same, which is why parity with Fortran did not show it.
  * **About 4 counts:** the excrescence factors (1.02 wing, 1.03 fuselage).
* **Compressibility onset is the main disagreement.** TASOPT's drag rise at CL 0.5 comes **0.035 Mach late**: Mdd 0.888 against 0.852 measured and about 0.85 from CFD. Below M 0.85 it also shows only 2–4 counts of drag creep, against 6–9 measured.
  * The same cause appears in the CL direction. TASOPT's polar-slope factor is 0.83 against 0.72–0.76 measured, and its polar crosses the data near CL 0.55.
  * It is not a t/c mapping artefact: adding 0.02 to the outboard t/c moves Mdd by only 0.011 (Fig. 3b).
  * Likely causes:
    * The C.air sections are Drela's MSES-designed "best transonic technology" airfoils.
    * The wing uses simple sweep theory (M⊥ = M cos Λ, cl⊥ = cl / cos²Λ), with no 3-D root, tip or junction effects on the shock.
    * The CRM is not the most aggressive possible design.
* **Induced drag cannot be checked directly.** No CRM span efficiency has been published.
  * TASOPT gives e = 0.891 with the default loading shape. That is plausible, but more triangular than the CRM loading, which DPW-4 describes as "closer to elliptic".
  * Changing the loading toward elliptic (e 0.96) cuts CDi by 7 counts, but the higher tip cl adds profile drag, so total CD falls only 5 counts. Loading shape is a ≤ 5-count effect here.

## Airfoil database choice

The CRM case was re-run with each database in `src/airfoil_data/` (`crm_airfoil_sensitivity.jl`). All three cover t/c 0.09–0.145 and are tabulated at Re 20M.

| Database | CD, WBT0, Re 5M (vs NTF) | CD, WBT0, Re 30M (vs NTF) | Mdd (vs NTF 0.852) |
|---|---:|---:|---:|
| C.air (default) | 0.02908 (+16) | 0.02468 (+2) | 0.888 (+0.037) |
| Cl.air (laminar lower surface to ~60% chord) | 0.02724 (−3) | 0.02327 (−12) | 0.889 (+0.038) |
| E.air (deeper aft undercamber) | 0.02938 (+19) | 0.02491 (+5) | 0.901 (+0.049) |

![Airfoil database sensitivity](fig_airfoil_sensitivity.png)

*Figure 5.* TASOPT on the CRM with each airfoil database, against NTF WBT0 at Re 5M: (a) drag polar; (b) drag rise relative to M 0.70.

* **The database moves the drag level by up to 18 counts, but the drag rise by at most 0.013 Mach.** None of the three closes the 0.035 Mach gap.
* **Cl.air.** Its lower drag comes from laminar flow that the CRM does not have: the tunnel model is tripped at 5M, and the DPW CFD is fully turbulent. Its near-match at 5M is a coincidence, and it is 12 counts low at 30M.
* **E.air.** It is the worst choice for this check. Its drag rise comes 0.013 Mach later still, and it carries 3 counts more drag. Its only gain is a more realistic drag creep: 6 counts from M 0.70 to 0.83, against 7–8 measured, compared with 3 counts for C.air.
* **Conclusion.** C.air remains the right default. The late drag rise comes from how TASOPT applies section data to a swept wing (simple sweep theory, no 3-D shock effects), not from which section family is chosen.

## Context: the optimized 737-800-class design

The design is the BOBYQA optimum from `parity/opt_analytic` (start 3), re-sized here and evaluated trimmed, with nacelles and vertical tail.

| | TASOPT CRM (WBT0, Re 40M) | CRM NTF (WBT0, Re 30M) | TASOPT 737 optimum |
|---|---:|---:|---:|
| M / CL / Re_MAC | 0.85 / 0.50 / 40M | 0.85 / 0.50 / 30M | 0.80 / 0.568 / 26M |
| AR / sweep | 9.0 / 35° | 9.0 / 35° | 10.6 / 27.1° |
| CD | 0.0241 | 0.0245 | 0.0329 |
| Trefftz e | 0.891 | – | 0.913 |
| CDp ideal = CD − CL²/(πAR) | 0.0152 | 0.0156 | 0.0232 (includes nacelles and VT) |
| L/D (ML/D) | 20.8 (17.6) | 20.4 (17.4) | 17.3 (13.8) |
| Mdd at cruise CL (TASOPT) / cruise M − Mdd | 0.893 / −0.043 | 0.852 / −0.002 | 0.815 / **−0.015** |

**What this means for the optimized results.**
* **Absolute drag.** The optimum's Re (26M) is close to the 30M at which TASOPT matched NTF, so its cruise drag level should be accurate to a few percent.
* **Fuel burn.** The induced and profile shares look normal for the class.
* **Compressibility is the risk.** The optimizer placed the cruise Mach 0.015 below TASOPT's own drag-rise Mach, sitting on the knee. If TASOPT's drag rise is late by as much for the 737 wing as for the CRM, the design would cruise past its real Mdd.
  * At the fixed design, shifting its drag rise by 0.037 raises cruise CD from 0.0329 to 0.043. This is an upper bound: a re-optimization would trade it back with more sweep, thinner sections and lower CL.
  * The 0.04% agreement with Fortran does not test this, because both codes share C.air and the same sweep model.
* **Next step.** Re-optimize with the compressibility onset recalibrated, for example M⊥ shifted so that the CRM Mdd matches. That would put a number on the effect on the optimum's sweep, t/c and fuel burn.

## Caveats

* **Geometry mapping.** TASOPT's planform is a centre rectangle plus two straight-tapered panels, so the TASOPT area is 406.8 m² against the CRM Sref of 383.69 m². All coefficients are converted to Sref.
* **Root thickness.** The CRM root t/c (0.138 streamwise, 0.168 normal to the spar) is above the C.air range and was clipped to 0.145. TASOPT's t/c is defined normal to the spar (`wing_weights.jl` uses c·cosΛ).
* **Not represented.** TASOPT does not model:
  * the CRM's twist (8° washout); a prescribed cl-ratio loading stands in for it;
  * the actual supercritical sections;
  * the wing-body fairing;
  * the fuselage's upswept tail;
  * the tunnel model's aeroelastic deflection.
* **Fuselage geometry.** The nose and tail-cone breakpoints are not published; they were scaled from `default_wide.toml`.
* **Wind-tunnel data.** The NTF data have no sting correction. CFD gives the sting effect as −42 counts at fixed α, but DPW CFD without a sting is within about 3 counts of NTF at fixed CL. The classical and TWICS wall corrections differ by 6–7 counts.
* **No flight-Re data.** No public data at 40M exist, so the 40M column is TASOPT only.
* **Plot-read data.** The DPW drag-rise and polar bands were read off plots (±1–3 counts). All other experimental values come from tabulated NTF point data.
* **TASOPT issues found.** Two small issues turned up along the way; neither changes the results:
  * `induced_drag!` returns NaN on the second call made with tail CL exactly 0: `scale_circulation!` zeroes the stored tail circulation in place.
  * `check_engine_convergence_failure` calls an undefined `warn` (`src/engine/turbofan/tfcalc.jl:682`).

## Sources

The data, with page and table locations, are in `data/` (`SOURCES.md`).
* NTF Test 197 point data, `NTF197Data.zip`, from commonresearchmodel.larc.nasa.gov.
* Vassberg et al., AIAA 2008-6919: CRM geometry, Tables 1–2.
* Vassberg et al., AIAA 2010-4547 / J. Aircraft 51(4), 2014 (DPW-4): Table II, Mdd, drag rise (Fig. 20).
* Morrison, AIAA 2010-4673: DPW-4 statistics and components.
* Levy et al., AIAA 2013-0046 (DPW-5), and Morrison 2013: DPW-5 statistics.
* Tinoco et al., AIAA 2017-1208 / J. Aircraft 55(4), 2018 (DPW-6), and Derlaga & Morrison 2017: DPW-6 statistics.
* Rivers & Hunter, AIAA 2012-707: support-system effects.
* Rivers & Dittberner, AIAA 2011-1126: test description.
* DPW-4 WBT0 IGES file: fuselage and tail extents.

## Reproduce

From the repository root:

```
julia --project=test/optimizer_bench test/crm_comparison/crm_tasopt_aero.jl   # TASOPT CRM sweeps -> tasopt/
julia --project=test/optimizer_bench test/crm_comparison/opt737_aero.jl       # 737 optimum -> tasopt/
julia --project=test/optimizer_bench test/crm_comparison/crm_airfoil_sensitivity.jl  # C / Cl / E databases -> tasopt/
python3 test/crm_comparison/plot_crm_comparison.py                            # figures and tables (numpy, pandas, matplotlib)
```

Full tables: `comparison_table.csv` and `context_737_table.csv`.
