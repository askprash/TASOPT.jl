# NASA CRM reference data: sources and provenance

These files hold public aerodynamic data for the NASA Common Research Model (CRM). The data is meant for comparison with TASOPT near the design point (M = 0.85, CL = 0.5). Sources were collected on 2026-10-22.

The `approx` column in every CSV means:

- `approx = 0`: the value is printed in a table or text, or it was computed by this study from tabulated data. Computed rows say "derived by this study" in `notes`.
- `approx = 1`: the value was read by eye from a plot, or it is a derived quantity with stated uncertainty.

Units are drag coefficient unless a column says otherwise (1 count = 0.0001). The reference quantities are Sref = 594,720 in², cref = 275.80 in, b = 2313.5 in and AR = 9.0. The moment reference is Xref = 1325.9 in, Zref = 177.95 in (full scale).

## Cite keys

| key | reference |
|---|---|
| Vassberg2008 | Vassberg, J. C., DeHaan, M. A., Rivers, S. M., Wahls, R. A., "Development of a Common Research Model for Applied CFD Validation Studies," AIAA Paper 2008-6919, 26th AIAA Applied Aerodynamics Conf., Honolulu, Aug. 2008. NTRS 20080034653: https://ntrs.nasa.gov/citations/20080034653 |
| DPW4-summary | Vassberg, J. C., Tinoco, E. N., Mani, M., Rider, B., Zickuhr, T., Levy, D. W., Brodersen, O. P., Eisfeld, B., Crippa, S., Wahls, R. A., Morrison, J. H., Mavriplis, D. J., Murayama, M., "Summary of the Fourth AIAA CFD Drag Prediction Workshop," AIAA Paper 2010-4547, June 2010; also J. Aircraft 51(4):1070-1089, 2014, doi:10.2514/1.C032418. NTRS 20100025833: https://ntrs.nasa.gov/citations/20100025833 |
| Morrison2010-DPW4stats | Morrison, J. H., "Statistical Analysis of CFD Solutions from the Fourth AIAA Drag Prediction Workshop," AIAA Paper 2010-4673, June 2010. NTRS 20100025032: https://ntrs.nasa.gov/citations/20100025032 |
| DPW5-summary | Levy, D. W., Laflin, K. R., Tinoco, E. N., Vassberg, J. C., Mani, M., Rider, B., Rumsey, C., Wahls, R. A., Morrison, J. H., Brodersen, O. P., Crippa, S., Mavriplis, D. J., Murayama, M., "Summary of Data from the Fifth AIAA CFD Drag Prediction Workshop," AIAA Paper 2013-0046, Jan. 2013; also J. Aircraft 51(4):1194-1213, 2014. NTRS 20130003313: https://ntrs.nasa.gov/citations/20130003313 |
| Morrison2013-DPW5stats | Morrison, J. H., "Statistical Analysis of CFD Solutions from the Fifth AIAA Drag Prediction Workshop," AIAA Paper, 51st AIAA ASM, Jan. 2013. NTRS 20130003238: https://ntrs.nasa.gov/citations/20130003238 |
| DPW6-summary | Tinoco, E. N., Brodersen, O. P., Keye, S., Laflin, K. R., et al., "Summary of Data from the Sixth AIAA CFD Drag Prediction Workshop: CRM Cases 2 to 5," AIAA Paper 2017-1208, Jan. 2017; journal version "Summary Data from the Sixth AIAA CFD Drag Prediction Workshop: CRM Cases," J. Aircraft 55(4):1352-1379, 2018, doi:10.2514/1.C034409. NTRS 20170001397: https://ntrs.nasa.gov/citations/20170001397 |
| DerlagaMorrison2017-DPW6stats | Derlaga, J. M., Morrison, J. H., "Statistical Analysis of CFD Solutions from the 6th AIAA CFD Drag Prediction Workshop," AIAA SciTech, Jan. 2017. NTRS 20170001316: https://ntrs.nasa.gov/citations/20170001316 |
| Rivers2011 | Rivers, M. B., Dittberner, A., "Experimental Investigations of the NASA Common Research Model in the NASA Langley National Transonic Facility and NASA Ames 11-Ft Transonic Wind Tunnel (Invited)," AIAA Paper 2011-1126, Jan. 2011. NTRS 20110003168. Used for test descriptions only; its data appear only in plots. |
| RiversHunter2012 | Rivers, M. B., Hunter, C. A., "Support System Effects on the NASA Common Research Model," AIAA Paper 2012-707, Jan. 2012. NTRS 20120001333: https://ntrs.nasa.gov/citations/20120001333 |
| Rivers2020 | Rivers, M. B., "NASA Common Research Model: A History and Future Plans," NTRS 20200002395. Used for test descriptions and the high/low-q definitions; its data appear only in plots. |
| NTF197-data | NASA CRM website, NTF Test 197 (Jan-Feb 2010) force and moment data: `NTF197Data.zip` (https://commonresearchmodel.larc.nasa.gov/wp-content/uploads/sites/7/2017/06/NTF197Data.zip), with folders `ClassicalCorr/` and `TWICSCorr/`. Also the run log (`T197-Run-Log-final.pdf`) and variable definitions (`NTFT197VarNames.v2.xls`). Pages: https://commonresearchmodel.larc.nasa.gov/experimental-data/ and .../test-conditions/langley-national-transonic-facility/ |
| CRMweb-model | https://commonresearchmodel.larc.nasa.gov/home-2/high-speed-crm/experimental-approach/model-description/ |
| IGES-DPW4-WBT0 | `DPW4_wbt_ihp0_v03.igs` (full scale, inches), CRM website IGES page: https://commonresearchmodel.larc.nasa.gov/geometry/iges-files/ |

A key with `(derived)` appended means this study computed the value from that source's tabulated content.

## How the values were obtained, and how reliable they are

### Wind tunnel (NTF Test 197). This is the main experimental source.

- The model is a 2.7%-scale full-span model on an upper-swept-blade sting. It was tested at Rec = 5M (air, 120 °F, trip dots, q ≈ 1386 psf), at 19.8M in two states and at 30M (cryogenic, free transition, q ≈ 1986 psf). The two 19.8M states are:
  - "high q" (≈1985 psf, −182 °F), with the same q/E as the 5M condition, so the aeroelastic shape matches;
  - "low q" (≈1312 psf, −250 °F).
- There are no NTF data at the design Re of 40M. No flight-Re data at 40M exist in the public sources found.
- The data were downloaded as point-by-point CSV, so they are tabulated values, not plot reads.
- Two wall-correction sets are given:
  - `classical`: the WC* columns in `ClassicalCorr/`. This set reproduces DPW-4 Table II exactly; for example, run 44 gives CD = 0.02556, CM = −0.06433, α = 2.782.
  - `TWICS`: the *WALL columns in `TWICSCorr/`. The CRM website calls these the "fully corrected" data.
  - The two sets differ by about 6–7 counts in CD at M = 0.85, CL = 0.5. TWICS is lower, and it also lowers the corrected Mach from about 0.851 to 0.849.
- The CL = 0.5 values are interpolated by this study with the DPW-4 procedure: α and CM linear in CL, CD linear in CL². The interpolation uses points between the two bracketing points, with α between −1° and 4.5°. The repeatability of the repeat runs is σ ≈ 0.4–1.1 count.
- None of the data have a sting/support tare correction. RiversHunter2012 (CFD) shows that at α = 2.5° the blade support changes the result by:
  - ΔCD ≈ −42 counts
  - ΔCL ≈ −0.027
  - ΔCm ≈ +0.047

  This is at fixed α, not at fixed CL. Note the typo in that paper's Table 1, where the with-support CD is listed as 0.01252. The measured CM, especially tail-on, is dominated by this support interference.
- At 5M the wind-tunnel drag includes trip-dot drag and short laminar runs. CFD is fully turbulent.
- Runs 238/242/244 (WB 19.8M repeats) had yaw-moment balance alarms in the run log. Their CD at CL = 0.5 still agrees with run 159 to within 1 count.

### DPW CFD

All DPW CFD is RANS at M = 0.85 and Re = 5M, fully turbulent, in free air. No DPW case has a tail-on drag at flight Re. DPW-4 Case 3 is a 20M increment only.

- **DPW-4** (WBH = WBT0, iH = 0°, rigid 1g wing):
  - Table IV gives continuum (Richardson) estimates. The median is computed by this study from the per-block values. The set matches the paper's own statistics: 27 blocks for CD, with mean 0.02701 and σ 0.00081 reproduced.
  - Morrison2010 gives core medians on the coarse, medium and fine grids, and the wing / fuselage / H-tail component medians (Table 5).
  - The DPW-4 "Case 1b" is the downwash/trim study (alpha sweeps WB and WBH). The drag-rise study is **Case 2**: M = 0.70–0.87 at CL = 0.40/0.45/0.50. The drag-rise values are available only as plots (Fig. 20) and were read by eye (approx = 1).
  - Fig. 20 shows medium-grid values. The structured-grid curves all come from one code (CFL3D, Boeing; blocks L, N with SA and M, O with SST).
  - The stated Mdd is ≈ 0.85 (ΔCD = 20 counts relative to M = 0.70).
- **DPW-5** (WB only, rigid 1g shape, common grid family): continuum median 0.02496 and mean 0.02516. Morrison2013 gives core medians for grids L1–L6, with CDpr/CDsf.
- **DPW-6** (WB and WBNP; the wing is deformed to the ETW-measured aeroelastic shape at α = 2.75°): medians for grids L2–L5 and WBNP − WB increments (Derlaga & Morrison). Because the wing is deformed, the WB drag is about 7 counts higher than DPW-5's rigid wing (257 vs 250 counts). The summary paper has no numeric median tables; it gives the experimental ΔCD(WBNP − WB) = 22.8 ± 1.2 counts.
- **Idealized profile drag** CDp = CD − CL²/(π·AR), with AR = 9. At CL = 0.5 the subtracted ideal induced drag is 0.0088419. The DPW-5 and DPW-6 PDFs' nomenclature shows "CD − CL²/AR"; the π is lost in text extraction. DPW-4 Eq. (2) shows the π explicitly.

### Geometry

- `Vassberg2008` Table 2 (the 21 wing defining stations: twist, chord, t/c, camber, TE thickness) is an image in the PDF. It was transcribed from a high-resolution render and spot-checked.
- Sweeps, planform areas, and the horizontal-tail root/tip chords and arm are derived by this study from Table 2 and the text. The H-tail chords come from S = 1000 ft², b = 840 in, λ = 0.35. They reproduce the stated MAC of 184.7 in, which confirms that the inputs are consistent.
- The fuselage length (2470.4 in = 62.75 m) and barrel width/height (about 244 in) are **derived** from B-spline control-net bounding boxes in the DPW-4 IGES file. They are marked approx = 1. They are not published numbers.
- Vassberg2008 gives a H-tail tip twist of 3°. DPW4-summary says 2.5°. Both are recorded.
- The CRM website says "leading edge sweep 35 deg". This conflicts with Table 2, which gives an LE sweep of about 37.2°; 35° is the quarter-chord sweep.

### Plot readings (approx = 1)

- DPW-4 Fig. 15 (Case 1b idealized-profile-drag polars, medium grids). This is the core-band centre and edges at CL = 0.35–0.50. The reading uncertainty is about ±3 counts.
- DPW-4 Fig. 20 (Case 2 drag rise at CL = 0.5). The reading uncertainty is ±1 count for the structured curves and ±2 counts for the unstructured band.
- Vassberg2008 Figs. 14–16 have no absolute CD or L/D scale; the values were deliberately withheld before DPW-4. Only qualitative statements are used from them.

## Data that could NOT be found

- **Pressure vs. friction split at flight Re, and any experimental split.** The NTF data give total drag only.
- **DPW tail-on (WBT0) drag at flight Re.** Only the DPW-4 Case 3 increment (Re 5 → 20M) is available, and only as a plot plus text: SA ≈ −31, SST ≈ −35, NTF −22.3 counts.
- **Tabulated DPW drag polars.** The DPW-4/5/6 CL–CD polars are published only as spaghetti plots. The DPW website (aiaa-dpw.larc.nasa.gov), which hosts the participant data sets, did not resolve (DNS failure) during this session. So the raw per-participant polar and drag-rise data were not obtained.
- **ETW (ESWIRP) CRM data.** The CRM website links to https://w3.onera.fr/eswirp-tna-etw-crm-2014/en, which returned 404.
- **Ames 11-ft data.** The data are on the CRM site only through an interactive search form, and were not retrieved. Rivers2011 states that the Ames–NTF differences are about 7 counts at M = 0.85, CL = 0.5.
- **NTF Tests 215 and 229.** Only a few runs are posted (T215: WBNP at 19.8M, runs 224–232). They were downloaded but not used.
- **Spanload and span efficiency.** No tabulated sectional cl·c/cref spanload and no Trefftz-plane span efficiency (e) for the CRM was found. The only published characterization is qualitative: the spanload is "closer to elliptic than typical aircraft designs" (DPW4-summary).
  - `crm_span_loading.csv` gives instead the measured wind-on twist and bending deflections at CL = 0.5. It also gives a polar-slope factor 1/(π·AR·dCD/dCL²) fitted to NTF polars, ≈ 0.75–0.81. That factor lumps viscous and wave drag due to lift, so it is not a span efficiency.
  - The NTF CSVs contain wing Cp at 9 stations. The mid-span stations lack upper-surface taps between x/c = 0.1 and 0.7 (taps are split between the left and right wings). For that reason no spanload was integrated from them.
- **Absolute CD/L/D from the Vassberg 2008 design study** (Re 40M, OVERFLOW). It was not published.
- **Published wetted areas, fuselage dimensions, vertical-tail and nacelle dimensions.** None were found. The vertical tail exists only as CAD on the CRM website.

## Files

- `crm_drag_polar.csv` contains:
  - NTF point-by-point polars at M ≈ 0.85 for 10 runs × 2 correction sets: WB, WBNP, WBT0, WBT±2 at 5M; WB at 19.8M and 30M; WBT0 at 19.8M high-q, 19.8M low-q and 30M;
  - the CL = 0.5 interpolations and repeat-run statistics;
  - the published DPW-4 Table II;
  - the DPW-4/5/6 CFD statistics and the DPW-4 Fig. 15 bands.
- `crm_drag_breakdown.csv` contains CD total / pressure / friction, CDi_ideal and CDp_ideal; the DPW-4 component medians (wing / fuselage / H-tail); the DPW-6 nacelle increments; the NTF totals and increments; and the support-system increment.
- `crm_drag_rise.csv` contains NTF CD(M) at CL = 0.5 for all configurations and Re, the derived Mdd (ΔCD = 20 counts relative to M = 0.70; full Mach sweeps only), the DPW-4 Case 2 plot bands, and the design statements.
- `crm_lift_moment.csv` contains NTF α, CM, CLα and dCM/dCL at CL = 0.5, and the DPW-4 CFD lift and moment statements.
- `crm_span_loading.csv` contains the spanload statement, the e = 1 reference, the NTF aeroelastic twist and bending, the polar-slope factors, and the not-found note.
- `crm_geometry.csv` contains the reference quantities, the 21-station wing table, derived sweeps and areas, the H-tail, the fuselage (IGES-derived) and the wind-tunnel model data.

The scripts that generated these files (`build_crm_csv.py`, `build_crm_csv2.py`) were kept in the session scratchpad. They are not part of the repo.
