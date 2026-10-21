# Design-point parity: TASOPT.jl vs Fortran TASOPT 2.16

**Question.** If Julia uses the same analytic compressor maps as Fortran 2.16, do the two codes give the same numbers at the same design point? If so, any remaining difference between the optimized designs could be attributed to the compressor-map modelling.

**Answer.**

* **Analytic maps alone: no, not to the thermo-data level.** With analytic maps, the engine and aerodynamics agree with Fortran to about 0.1%. The sized aircraft does not: WMTO is −0.76% and fuel −0.69%. The wing is −3.8%, the tails −3.8%, and the fuselage bending material +14%. These residuals come from four airframe-model differences, not from the compressor maps.
* **Analytic maps plus Fortran behaviour for those four items: yes.** Every quantity then agrees to ≤0.1%, apart from takeoff thrust (−0.25%) and BFL (+0.28%). The four items were switched to Fortran behaviour with a scratch-only patch; `src` is not changed.
  * Remaining TSFC difference: +0.07%, which is the IdealGasThermo property-data shift.
  * With the legacy gas tables as well, the fuel, WMTO and structural weights agree to ≤0.05%, and TSFC to 0.01%.
* **Optimizer.** With the same model, NLopt BOBYQA reaches **199 725 N** from all 4 starts. Fortran simpop reaches **199 644 N** (+0.04%). Every design variable is within 0.02%, except Tt4 (within 0.13%).
* **Default Julia (tabulated maps).** It optimizes to 207 009 N (+3.7%).
* **Where the default Julia vs Fortran gap comes from:**
  * About +4.4% from the compressor maps.
  * About −0.7% from the four airframe differences.
  * About +0.08% from the thermo data.

All numbers below are for the 737-800 case `runs/737/737_opt_compare.tas` with `Lopt = F`, i.e. the optimizer starting point of `test/benchmark_optimizers_fair.jl`. Relative differences are (Julia − Fortran)/Fortran.

## 1. Fortran build and reference run

* **Build.** I built from a copy of `~/codes/tasopt2.16_clean` with the stock Makefile (`FC = gfortran`, `-O -fdefault-real-8 -fdollar-ok`). gfortran 16.1 (Homebrew) from `/opt/homebrew/bin` is on PATH.
  * Nothing in the Makefile needed changing.
  * The final `install -s tasopt ./bin/` step fails because `./bin/` does not exist. The binary `src/tasopt` is used directly.
* **Run file.** `fortran_737_parity.tas` is `737_opt_compare.tas` with three edits: `Lopt = F`, `Litprint = T` (to print the weight iterations), and the title. Its output is `fortran_737_parity.out` and its log is `fortran_737_parity.log`.
  * This sizing reproduces the first point of the Fortran optimization log exactly: Wfuel 47 544.28 lb and Fobj 55 048.64 lb = 244 868 N.
* **Fortran optimization.** For step 6, `737_opt_3000.tas` was re-run in the same build (59 s). The output is `fortran_737_opt_3000.out` and the log tail is `fortran_737_opt_3000_tail.log`.

## 2. Compressor and turbine maps

* **Julia default: tabulated maps.** These are the pyCycle HBTF maps, not an E3 table: `FanMap`, `LPCMap`, `HPCMap` in `src/engine/turbomachinery/{Fan,LPC,HPC}Map.jl`.
  * They are interpolated by `calculate_compressor_speed_and_efficiency` (`map_functions.jl`).
  * Since commit 713a52c3 (Apr 2025), `tfsize!` and `tfoper!` use them for the fan, LPC and HPC efficiency and corrected speed.
  * Commit 537d3b60 removed the fan efficiency slope (`FPR0`, `Kf_polyeff`).
* **Fortran 2.16: analytic maps.** It uses `ecmap` (efficiency) and `Ncmap` (speed) from `tfmap.f`, with the `data` lines in `tfmap.inc`:
  * calls in `tfsize.f:346,368,382` and `tfoper.f:646,747,820,1576-1588`;
  * fan slope `epf0 + epfK*(pf - pifK)`, with FPRo = 1.685 and K_epf = −0.077 from the .tas file.
* **Turbines.** Both codes use `etmap` with `Tmap = [0.15, 0.15]` for the HPT and LPT, and the code is identical.
* **There was no switch, so I added one** (commit 0da4eaab):
  * `[Propulsion.Turbomachinery] compressor_maps = "tabulated" | "analytic"` (default `"tabulated"`, so behaviour is unchanged), plus `FPR0` and `Kf_polyeff`.
  * The choice is stored in `TurbofanModel.compressor_maps`.
  * `"analytic"` calls `ecmap`/`Ncmap` with new constants `Cmapf/l/h_TASOPT216`, which equal the active `tfmap.inc` set.
  * Test: `test/unit_test_compressor_maps.jl`.

Map coefficients (`a b k mo da c d C D`):

| set | fan | LPC | HPC |
|---|---|---|---|
| Fortran 2.16 `tfmap.inc` (active) | 3.50 0.80 0.03 **0.95** −0.50 3.0 6.0 2.5 15.0 | **1.90** 1.00 0.03 **0.95** −0.20 3.0 5.5 **0.5** 6.0 | 1.75 2.00 0.03 **0.95** −0.35 3.0 5.0 10.5 3.0 |
| Julia `Cmap*_TASOPT216` (new, analytic option) | identical | identical | identical |
| Julia `Cmapf/l/h` in `maps.jl` (pyCycle fit; used only by the ducted-fan `Ncmap` call) | 3.311 0.778 0.0309 0.570 −0.817 6.24 15.43 2.96 0.618 | 2.760 1.017 0.0163 0.703 −0.118 4.18 10.73 2.27 7.39 | 1.612 3.017 0.0115 1.116 −0.248 3.27 10.29 12.65 0.717 |
| Julia commented "alternative" set (`maps.jl:27-29`, the Fortran `ccc` line) | 3.50 0.80 0.03 0.75 −0.50 3.0 6.0 2.5 15.0 | 2.50 1.00 0.03 0.75 −0.20 3.0 5.5 4.0 6.0 | 1.5 5.0 0.03 0.75 −0.35 3.0 5.0 10.5 3.0 |

* **None of the pre-existing Julia sets equals the active Fortran set.**
* **The functions themselves are identical.** Julia's `ecmap`/`Ncmap` reproduce the compiled Fortran routines to all 16 printed digits; the reference values are in the unit test.
* **Ncmap failure mode.** `Ncmap` now returns its last iterate after 20 iterations, as `tfmap.f` does; before, it returned `nothing`.

## 3. Input reconciliation

I compared `example/737_compare_input.toml` against `737_opt_compare.tas` line by line, and also against the Fortran code where Julia derives an input. The study copy is `example/737_parity_input.toml`; the original file is unchanged.

| item | 737_compare_input.toml | Fortran (.tas / code) | parity input |
|---|---|---|---|
| tail profile cd `cdpt` | 0.0035 | 0.0030 | 0.0030 |
| combustor efficiency `etab` | 0.98 | 0.985 | 0.985 |
| LPC offtake per pax | 0.0063 | 0.008 | 0.008 |
| LPC offtake per kg MTO | 0.0 | 0.0085e-3 | 0.0085e-3 |
| LS power offtake per kg MTO | 1.8 | 0.5 | 0.5 |
| Wpax | 215 lbf = 956.36 N | 215·4.45 = 956.75 N | 956.75 N |
| Wfix | 3000 lbf = 13 344.7 N | 3000·4.45 = 13 350 N | 13 350 N |
| Vne | 280 kt = 144.04 m/s | 280·0.514 = 143.92 m/s | 143.92 m/s |
| CMVf1 | 2390 ft³ = 67.677 m³ | 2390·0.0283 = 67.637 m³ | 67.637 m³ |
| σcap, σbend (= floor σ) | YTS/1.1/1.5 = 206.85 MPa | 30 ksi/0.000145 = 206.90 MPa | safety factor 1.499652 |
| τweb | USS/1.1/1.5 = 137.89 MPa | 20 ksi/0.000145 = 137.93 MPa | safety factor 1.499568 |
| σskin | YTS/1.1/3 = 103.42 MPa | 15 ksi/0.000145 = 103.45 MPa | safety factor 2.999303 |
| cone τ | USS/1.1/2 = 103.42 MPa | `taucone = sigskin` (fusew.f:34) = 103.45 MPa | safety factor 1.999424 |
| floor τ | USS/1.1/1.5 = 137.89 MPa | `taufloor = sigbend` (fusew.f:40) = 206.90 MPa | set in script (`fortran_allowables!`) |
| tail σcap/τweb | default alloy (no TOML key) | wing values (wsize.f:273-281) | set in script |
| fan efficiency slope FPR0, Kf | none | 1.685, −0.077 | 1.685, −0.077 |
| compressor maps | tabulated | analytic | per case |
| HT sweep | 26° | .tas says 25°, but `getparm.f:587` overwrites it with the wing sweep, so 26° | 26° (unchanged) |
| E, G of the Al alloy | 68.95 GPa, 24.0 GPa | 68.97 GPa, E/2.6 = 26.53 GPa | unchanged: stiffness outputs only, no strut |

Everything else matches:

* mission, payload, range and altitudes;
* takeoff constants;
* geometry (fuselage, wing, tails, positions);
* weight fractions;
* aero constants and the airfoil database (`C.air` is byte-identical);
* Tt4 (1833/1587 K, fTt4CL 0.2/0.2) and the turbine cooling inputs;
* OPR, FPR, BPR, pilc, the pressure ratios and polytropic efficiencies;
* M2/M25, spool losses, nozzle area factors and nacelle factors;
* the engine weight model (iengwgt 1 = `fitzgerald_basic`);
* fuel (C14H30, 817 kg/m³, 280 K).

Other things that were checked and are the same:

* Trefftz grid: 20/6/3 and 10/0/2 panels, ktip 16, bunch 0.5, root contraction 0.2/1.0.
* Atmosphere formulas.
* gee = 9.81, Tref/pref.

## 4. Side-by-side results at the design point

**Cases:**

* (a) tabulated maps;
* (b) analytic maps;
* (c) analytic maps with the legacy gas tables. Case (c) is the pre-port tree `3542834d` with the same switch patch applied, run in a scratch worktree.

**Columns:** Δ is the relative difference to Fortran. All values are SI: N, m, m², K, 1/h for TSFC, kJ/kg-km for PFEI. Cruise quantities are at the start of cruise (Fortran "C1").

| quantity | Fortran 2.16 | (a) tabulated | Δ(a) | (b) analytic | Δ(b) | (c) analytic + legacy tables | Δ(c) |
|---|---:|---:|---:|---:|---:|---:|---:|
| WMTO | 781 108 | 785 268 | +0.53% | 775 212 | **−0.76%** | 774 928 | −0.79% |
| Wfuel | 211 488 | 215 744 | +2.01% | 210 037 | **−0.69%** | 209 837 | −0.78% |
| Wpay | 172 215 | 172 215 | 0.00% | 172 215 | 0.00% | 172 215 | 0.00% |
| Wwing | 106 037 | 102 946 | −2.92% | 101 985 | **−3.82%** | 101 946 | −3.86% |
| Wfuse | 164 855 | 166 583 | +1.05% | 166 141 | **+0.78%** | 166 126 | +0.77% |
| Whtail | 11 715.7 | 11 473.3 | −2.07% | 11 275.9 | **−3.75%** | 11 267.6 | −3.83% |
| Wvtail | 7 898.7 | 7 726.1 | −2.19% | 7 597.6 | **−3.81%** | 7 592.1 | −3.88% |
| Weng | 56 126.8 | 57 538.6 | +2.52% | 55 571.6 | **−0.99%** | 55 574.5 | −0.98% |
| span | 35.551 | 35.583 | +0.09% | 35.417 | −0.38% | 35.411 | −0.40% |
| AR | 10.1 | 10.1 | 0 | 10.1 | 0 | 10.1 | 0 |
| sweep [deg] | 26 | 26 | 0 | 26 | 0 | 26 | 0 |
| PFEI (Fortran definition) | 7.8585 | 8.0128 | +1.96% | 7.8010 | **−0.73%** | 7.7972 | −0.78% |
| design Tt4 (cruise / TO) | 1587 / 1833 | 1587 / 1833 | 0 | 1587 / 1833 | 0 | 1587 / 1833 | 0 |
| OPR / BPR / FPR (cruise) | 30 / 5.1 / 1.685 | same | 0 | same | 0 | same | 0 |
| cruise TSFC | 0.63707 | 0.64587 | +1.38% | 0.63750 | +0.07% | 0.63701 | −0.01% |
| cruise L/D | 17.247 | 17.273 | +0.15% | 17.254 | +0.04% | 17.252 | +0.03% |
| cruise CL | 0.570 | 0.570 | 0 | 0.570 | 0 | 0.570 | 0 |
| CD | 0.03305 | 0.033000 | −0.15% | 0.033037 | −0.04% | 0.033040 | −0.03% |
| CDi | 0.01117 | 0.011175 | +0.04% | 0.011174 | +0.04% | 0.011174 | +0.04% |
| CDfuse | 0.00759 | 0.007577 | −0.17% | 0.007648 | **+0.77%** | 0.007651 | +0.80% |
| CDwing | 0.00832 | 0.008302 | −0.22% | 0.008314 | −0.07% | 0.008315 | −0.07% |
| CDhtail | 0.00240 | 0.002360 | −1.66% | 0.002356 | **−1.82%** | 0.002356 | −1.83% |
| CDvtail | 0.00163 | 0.001603 | −1.66% | 0.001601 | **−1.76%** | 0.001601 | −1.77% |
| CDnace | 0.00194 | 0.001984 | +2.25% | 0.001942 | +0.12% | 0.001943 | +0.17% |
| balanced field length [m] | 2568.0 | 2559.6 | −0.33% | 2574.9 | +0.27% | 2574.6 | +0.26% |
| takeoff thrust F_TO | 231 039 | 233 494 | +1.06% | 228 715 | **−1.01%** | 228 661 | −1.03% |
| weight iterations | 18 | 16 | | 16 | | 16 | |

**Engine across the mission (TSFC):**

| point | Δ(a) tabulated | Δ(b) analytic | Δ(c) analytic + legacy tables |
|---|---:|---:|---:|
| climb (B1–B5) | +0.7 to +6.7% | +0.09 to +0.11% | 0.00 to +0.02% |
| cruise (C1, C2) | +1.4 to +1.7% | +0.07% | −0.01% |
| descent (D1–D5) | −17 to +8% | −0.26 to +0.21% | −0.28 to +0.14% |
| static | +1.0% | +0.12% | +0.02% |

* **Station temperatures, case (b).** Tt3 −0.12%, Tt41 0.00%, Tt45 +0.06%, Tt49 +0.13%.
* **Full per-quantity tables.** `compare_tabulated.md` and `compare_analytic.md`. Case (c): `legacy_thermo/compare_*_legacythermo.md`. Raw values: `*.tsv`.

## 5. Causes of every case-(b) difference above 0.5%

The four model differences (D1–D4) and the engine residual below were confirmed by switching each Fortran behaviour on alone, using `test/parity/fortran_equivalence.patch` and `test/parity/parity_attribution.jl`.

* **The switches are environment-variable guards in a scratch checkout. They are not applied to `src`.**
* Results: `attribution_idealgasthermo/attribution.md`, and with the legacy tables `legacy_thermo/attribution.md`.

Relative difference to Fortran (%), analytic maps, IdealGasThermo:

| quantity | (b) | +D1 wing load | +D2 engine x | +D4 insulation | +D3 shell inertia | all four | all four, T0TO = 288.2 |
|---|---:|---:|---:|---:|---:|---:|---:|
| WMTO | −0.755 | +0.218 | −0.496 | −0.838 | −1.143 | **+0.011** | +0.040 |
| Wfuel | −0.686 | +0.064 | −0.308 | −0.750 | −0.986 | **+0.086** | +0.097 |
| Wwing | −3.822 | +0.245 | −3.386 | −3.940 | −4.378 | **+0.005** | +0.046 |
| Wfuse | +0.780 | +1.048 | +0.691 | +0.611 | −0.009 | **+0.002** | +0.010 |
| Whtail | −3.754 | −1.902 | −0.998 | −3.909 | −4.503 | **+0.026** | +0.084 |
| Wvtail | −3.812 | −2.016 | −0.974 | −3.963 | −4.540 | **+0.023** | +0.079 |
| Weng | −0.989 | −0.260 | −0.582 | −1.051 | −1.281 | **−0.198** | +0.010 |
| Whbend | +14.053 | +16.452 | +11.186 | +13.817 | +0.704 | **+0.001** | +0.076 |
| Winsul | +4.993 | +4.993 | +4.993 | −0.004 | +4.993 | **−0.004** | −0.004 |
| Sh | −2.455 | −1.241 | −0.651 | −2.557 | −2.948 | **+0.015** | +0.052 |
| xwbox | −1.460 | −1.732 | +0.126 | −1.436 | −1.363 | **+0.012** | +0.002 |
| PFEI | −0.732 | +0.018 | −0.354 | −0.796 | −1.032 | **+0.039** | +0.050 |
| cruise TSFC | +0.068 | +0.067 | +0.067 | +0.068 | +0.068 | **+0.067** | +0.075 |
| lBF | +0.268 | +0.542 | +0.140 | +0.244 | +0.159 | **+0.280** | +0.247 |
| F_TO | −1.006 | −0.311 | −0.616 | −1.065 | −1.284 | **−0.250** | −0.113 |

The same with the legacy gas tables (case (c) plus all four):

* WMTO −0.027%, Wfuel −0.011%, Wwing −0.039%, Whtail −0.053%, TSFC −0.011%.
* With T0TO = 288.2: WMTO +0.002%, Wfuel 0.000%, every weight within ±0.013%, TSFC −0.002%.

### D1. Wing bending load uses cruise weight

* **Julia** `size_aircraft.jl:341`: `po = wing_loading(..., Nlift, BW, Lhtail)`, where `BW = WMTO*fracW(cruise1) + WbuoyCR` (`size_aircraft.jl:318`). This was introduced in 962140de (2023, "Change wingpo calc to use BW instead of W").
* **Fortran** `wsize.f:913-916`: `wingpo(..., Nlift, WMTO, Lhtail, ...)`.
* **Effect.** The root moment is about 4% lower (So −3.8%, Mo −4.0%), so the wing box is −3.8%.
* **Classification.** A deliberate Julia model change. It is arguably unconservative, because the Nlift = 3 sizing load at MTOW is the usual definition.

### D2. Engine moves with the wing box

* **Julia** `balance.jl:664-666`: `parg[igxeng] = xwbox - dxeng2wbox` (2beaa3ab, "balance() now moves the engine as well").
* **Fortran.** `xeng` is input-only; no routine writes `parg(igxeng)` (`balance.f:109,189,418,526`).
* **Effect.**
  * The engine ends about 1.3 m further forward than in Fortran (14.58 m vs 15.85 m). The aft CG moves forward and the nacelle NP term moves aft, so the min-static-margin solve puts the wing box 1.46% (0.24 m) further forward.
  * The longer tail arms give Sh −2.5% and Sv −2.6%, and with them Whtail −3.8%, Wvtail −3.8% and Wcone −3.8% (Wcone ∝ Sv^1.5).
  * Tail drag (CDhtail/CDvtail −1.8%) follows the smaller tail areas.
* **Classification.** A deliberate Julia model change.

### D3. Fuselage shell bending inertia drops a term

* **Julia.** `SingleBubble` returns `n_webs = 0` (`layout.jl:63-64`). That removes the `8*n_webs*cosθ*(ΔR/2)*R` term of `Ihshell` (`fuseW.jl:134-137`).
* **Fortran.** `getparm.f:620` hard-codes `nfweb = 1`, so the term stays (`fusew.f:186-190`). With wfb = 0 this is the only place nfweb matters.
* **Effect.**
  * The parity point was instrumented in both codes. Ihshell = 0.0343 in Julia against 0.0426 in Fortran (−20%), and A0 = −0.00744 against −0.00925.
  * As a result, Whbend is +14% (+1.3 kN) and Wfuse +0.8%.
* **Classification.** Very likely a Julia bug.
  * Julia's own `get_perimeter(::SingleBubble)` includes the 2ΔR side walls. For that "stretched circle" the second moment of area contains the arc-offset cross term 4·ΔR·R²·t, which does not depend on webs.
  * The term was lost when `n_webs` was tied to 0 for single bubbles (d40f5f4b, 2024).

### D4. Insulation area includes the side walls

* **Julia** `fuselage_geometry.jl:232-234`: `0.55*W''*(perimeter*lshell + Snose + Sbulk)` with `perimeter = 2πR + 2ΔR`.
* **Fortran** `fusew.f:105-106`: `W''*((1.1π + 2θ)R*lshell + 0.55*(Snose+Sbulk))`.
* **Effect.** Winsul +5.0% (+240 N).
* **Classification.** A model difference; Julia is geometrically consistent with its own perimeter.

### Not active here

* The zero clamps on the bending-material areas (`fuseW.jl:158-159,199-201` vs `fusew.f:206-207,243-245`) change nothing at this point.
* Takeoff altitude points and the VT root-span convention (`bov = 2*yov` in Fortran vs `root_span = halfspan` in Julia) are latent differences with zero effect, because altTO = 0 and yov = 0.

### Thermo property data (IdealGasThermo NASA-9 vs the legacy tables)

* Cruise TSFC +0.08%, fuel LHV −0.047%, Tt49 +0.06%.
* At fixed airframe: Wfuel +0.09%, WMTO +0.04% (IdealGasThermo column vs legacy column).

### Atmosphere treatment

* **Julia** applies ISA+ΔT, with ΔT = T0TO − Tstd = −0.2 K, at every mission point (`size_aircraft.jl:46-49`, `mission_iteration.jl:54ff`).
* **Fortran** applies T0TO only at takeoff, climb start and descent end (`mission.f:106-189`).
* **Effect.** Bounded by the T0TO = 288.2 column: ≤0.03% on weights and fuel.

### Remaining engine-cycle residual (untraced, below 0.5%)

* With all four items, legacy tables and the same T0TO, the cruise design point still has core mass flow −0.14%, Tt3 −0.6 K and cooling fraction −0.10%.
* This carries through to Weng −0.2%, takeoff thrust −0.14 to −0.28%, and BFL +0.24 to +0.27%.
* I did not trace it further. It is below the 0.5% threshold and does not affect fuel or WMTO by more than 0.03%.

### Differences in output only

* **PFEI.** Julia's `parm[imPFEI]` is `Wburn/g · fuelLHV(298 K)/(Wpay·R)` (`mission_iteration.jl:807`). Fortran's is `Wburn·hfuel/(Wpay·R)` (`mission.f:979`). The tables use the Fortran definition; Julia's own value is in the tsv as `PFEI_julia`.
* **CDfuse +0.77%.** The fuselage drag area CDfuse·S is equal in both codes (0.9498 m² vs 0.9499 m²). The coefficient differs only because S is 0.76% smaller in Julia.
* **Fortran prints the tail CDs to 3 significant figures (±0.2%).**
* **Takeoff (V2) and cutback engine points.** Fortran computes them for noise and printout. Julia does not run the engine there, so these points are left out.
* **Weight iterations 16 vs 18.** The convergence tolerance is 1e-8 in Julia (`size_aircraft.jl:37`) and 1e-9 in Fortran (`wsize.f:68`).

## 6. Conclusion (step 5)

**(b) Analytic maps: no agreement at the thermo-data level.** The engine and aerodynamics agree to about 0.1%:

* TSFC +0.07% at cruise and +0.1% in climb;
* station temperatures within 0.13%;
* L/D +0.04%, CDi +0.04%.

The airframe does not agree: WMTO −0.76%, Wfuel −0.69%, wing −3.8%, tails −3.8%, fuselage bending material +14%. That gap is four identified airframe-model differences (D1–D4), not the compressor maps.

**With D1–D4 also at Fortran behaviour, Julia matches Fortran to ≤0.1% at the design point,** except takeoff thrust (−0.25%) and BFL (+0.28%):

* WMTO +0.01%, Wfuel +0.09%, structural weights ≤0.03%, PFEI +0.04%.
* The +0.07% TSFC is the thermo-data shift.
* With the legacy tables, WMTO and fuel agree to ≤0.03% and TSFC to −0.01%.

**Attribution of the default-Julia vs Fortran difference at this design point:**

| source | Wfuel | WMTO | cruise TSFC | how measured |
|---|---:|---:|---:|---|
| (i) compressor maps (tabulated vs analytic) | +2.7% | +1.3% | +1.3% | (a) vs (b) |
| (ii) thermo property data | +0.09% | +0.04% | +0.08% | (b) vs (c) |
| (iii) airframe model differences D1–D4 | −0.8% | −0.8% | 0 | (b) vs (b)+D1–D4 |
| residual: engine-cycle (core flow −0.14%) | ≤0.03% | ≤0.03% | 0 | legacy + D1–D4 |

* **(iii) splits into:** D1 (wing load, deliberate change), D2 (engine moves with the wing, deliberate change), D3 (shell inertia term, likely bug) and D4 (insulation area, model choice).

## 7. Optimizer rerun (step 6)

**Setup.**

* Optimizer: NLopt BOBYQA (scaled box, ftol_rel 1e-9, xtol_rel 1e-7), 4 starts, same harness and objective as `test/benchmark_optimizers_fair.jl` (fobj.f penalties, 11 variables).
* Input: `example/737_parity_input.toml`, with the Fortran allowables applied.
* Results in `opt_tabulated/`, `opt_analytic/` and `opt_analytic_fortraneq/`.
* The last case ran in the scratch checkout with all five `PF_*` switches on.
* The three runs were executed concurrently, so their wall times are not comparable with the earlier benchmark.

**Reference.** Fortran simpop on `737_opt_3000.tas`: Fobj = 44 881.70 lb = **199 643.7 N**, Wfuel 199 291 N, span violation +0.23%, BFL violation +1.42%.

| model | start objective [N] | best objective, 4 starts [N] | Δ vs Fortran | Wfuel [N] | span viol. | BFL viol. |
|---|---:|---:|---:|---:|---:|---:|
| Fortran 2.16 simpop | 244 868 | 199 643.7 | | 199 291 | +0.23% | +1.42% |
| Julia, 737_compare_input (earlier benchmark, tabulated) | 263 200 | 210 096 | +5.2% | 209 557 | +0.31% | +2.10% |
| Julia tabulated, parity input | 254 614 | 207 008.6 – 207 018.9 | +3.69% | 206 545 | +0.32% | +1.88% |
| Julia analytic, parity input | 244 327 | 198 311.5 – 198 312.0 | −0.67% | 197 974 | +0.28% | +1.44% |
| Julia analytic + D1–D4 (+clamp), parity input | 245 616 | 199 725.1 – 199 726.1 | **+0.041%** | 199 372 | +0.23% | +1.43% |

Optimized design variables (start 0; the other starts agree to within the last digit shown):

| variable | Fortran simpop | Julia tabulated | Julia analytic | Julia analytic + D1–D4 |
|---|---:|---:|---:|---:|
| CL | 0.5658 | 0.5727 (+1.23%) | 0.5685 (+0.48%) | 0.5658 (−0.01%) |
| AR | 10.545 | 10.35 (−1.89%) | 10.58 (+0.29%) | 10.54 (−0.01%) |
| sweep [deg] | 27.07 | 26.86 (−0.79%) | 27.09 (+0.05%) | 27.08 (+0.02%) |
| hboxo | 0.1488 | 0.1486 (−0.15%) | 0.1487 (−0.06%) | 0.1488 (0.00%) |
| hboxs | 0.1276 | 0.1253 (−1.75%) | 0.1272 (−0.33%) | 0.1276 (+0.02%) |
| lambdat | 0.1440 | 0.1447 (+0.47%) | 0.1447 (+0.48%) | 0.1440 (+0.02%) |
| rcls | 1.329 | 1.344 (+1.08%) | 1.336 (+0.51%) | 1.329 (−0.02%) |
| rclt | 1.285 | 1.322 (+2.91%) | 1.307 (+1.73%) | 1.285 (−0.01%) |
| cruise altitude [m] | 10 606 | 10 780 (+1.60%) | 10 641 (+0.33%) | 10 606 (0.00%) |
| Tt4 cruise [K] | 1405.0 | 1437 (+2.29%) | 1400 (−0.33%) | 1403 (−0.13%) |
| Tt4 takeoff [K] | 1649.7 | 1672 (+1.35%) | 1646 (−0.21%) | 1649 (−0.05%) |

* **Same model, same design.** With the same model (analytic maps plus D1–D4), BOBYQA and simpop find the same design to within about 0.02%, and the same objective to within 0.04%. The constraint state is also the same: span and BFL violated by the same amounts.
* **Start objectives.** The starting objectives differ more than the sized weights do, because the start point carries a 33 kN fuel-volume penalty that amplifies small differences in Wfmax.
* **The default-Julia vs Fortran gap of +3.69%:**
  * The compressor maps account for **+4.4%** (tabulated 207 009 N vs analytic 198 312 N).
  * The airframe differences D1–D4 account for **−0.7%** (198 312 vs 199 725 N).
* **The earlier benchmark's +5.2%** also includes the six input mismatches listed in section 3, which add a further 1.5%.

## Files

* `example/737_parity_input.toml`: the reconciled input.
* `test/parity/parity_designpoint.jl`: Julia cases, Fortran `.out` parser, and the `compare_*.md` tables.
* `test/parity/parity_attribution.jl` and `test/parity/fortran_equivalence.patch`: attribution switches, applied in a scratch checkout only.
* `test/benchmark_optimizers_fair.jl`: new `TASOPT_BENCH_INPUT`, `TASOPT_BENCH_MAPS` and `TASOPT_BENCH_FORTRAN_ALLOWABLES` options.
* This folder:
  * Fortran reference: `fortran_737_parity.{tas,out,log}`, `fortran_737_opt_3000.out`, `fortran_737_opt_3000_tail.log`.
  * Julia results: `compare_*.md`, `julia_*.tsv`, `fortran.tsv`, `attribution_idealgasthermo/`, `legacy_thermo/`.
  * Optimizer runs: `opt_*/`.

**Reproduce.**

* From the repository root: `julia --project=test/optimizer_bench test/parity/parity_designpoint.jl`.
* For the attribution, follow the header of `parity_attribution.jl`.
* For case (c): `git worktree add --detach <dir> 3542834d`, then apply the compressor-map commit `0da4eaab` to that tree; `git diff 4cac37f3 0da4eaab -- src example/defaults` applies cleanly. Then run the same scripts there.
