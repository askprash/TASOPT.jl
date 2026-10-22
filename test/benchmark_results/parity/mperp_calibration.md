# Effect of TASOPT's late compressibility onset on the optimized 737

**Question.** On the NASA CRM, TASOPT's drag rise comes 0.035 Mach too late: Mdd 0.888 against 0.852 measured (`../crm_comparison/summary.md`). The optimized 737 cruises at M 0.80, only 0.015 below its own TASOPT Mdd. If the drag-rise Mach were right, how would the optimum change?

## 1. Calibration

`wing_profiledrag_direct` looks up section drag at the sweep-normal Mach

  M⊥ = (M cosⁿΛ + ΔM)(1 + fdu),

* `ΔM` is `Wing.Mperp_offset`, read from `[Wing.Aero] Mperp_offset`.
* `n` is `Wing.Mperp_sweep_exponent`, read from `[Wing.Aero] Mperp_sweep_exponent`.
* The defaults, 0 and 1, are simple sweep theory as in TASOPT 2.16, so existing results are unchanged. The baseline optimizer rerun reproduces all four stored `opt_analytic` objectives to every printed digit.
* Only the Mach passed to `airfun` changes. Section cl (cl/cos²Λ) and the cdp sweep factors stay as they were.

Each knob was fitted on its own to the NTF 197 target:
* configuration WBT0, CL 0.5, Re 5M, classical wall corrections;
* Mdd = 0.852, defined as CD 20 counts above CD(M 0.70).

The script is `test/crm_comparison/crm_mperp_calibration.jl`. Its output is in `../crm_comparison/tasopt/tasopt_crm_mperp_calibration.csv` and `tasopt_crm_dragrise_CL050_Re5M_mperp.csv`.

| CRM, CL 0.5, Re 5M | Mdd | CD(0.70) | creep at M 0.75 / 0.80 / 0.83 [counts] | ΔCD at 0.85 [counts] |
|---|---:|---:|---:|---:|
| TASOPT baseline | 0.8885 | 0.02868 | 0.8 / 2.1 / 3.2 | 4.1 |
| offset, **ΔM = +0.0304** | 0.8520 | 0.02874 | 1.2 / 2.9 / 4.4 | 17.1 |
| exponent, **n = 0.787** | 0.8520 | 0.02873 | 1.2 / 2.9 / 4.4 | 17.0 |
| NTF WBT0, classical (TWICS) | 0.852 (0.853) | – | 2.2 / 6.5 / 7.6 (1.4 / 4.5 / 4.3) | 19.7 at 0.851 (14.6 at 0.849) |

* **Drag below the drag rise is not distorted.** Between M 0.70 and 0.83, both calibrations change CD by at most 1.2 counts. CD at M 0.70 moves by +0.6 counts. The small drag creep moves slightly toward the data but is still below it.
* **The two forms are identical at 35° sweep and diverge at lower sweep.** A single CRM point cannot tell them apart.
  * On the 737's 27° wing at M 0.80, the offset raises M⊥ by 0.030.
  * The exponent raises it by only 0.018, because cos^0.787 Λ / cos Λ shrinks as the sweep falls.
  * The two runs therefore bracket the effect.
* **Switching airfoil databases is not a calibration.** Commit 3653d3d1 on `claude/agitated-snyder-469687` shows that Cl.air and E.air give Mdd 0.889 and 0.901. C.air is kept here.

## 2. Re-optimization

**Setup.** Same harness and settings as `opt_analytic`:
* `test/benchmark_optimizers_fair.jl` with NLopt BOBYQA (scaled box, ftol_rel 1e-9, xtol_rel 1e-7);
* the same 4 starts, the same 11 variables and the same fobj.f penalties;
* `example/737_parity_input.toml` with analytic maps and the Fortran allowables;
* cruise Mach fixed at 0.80.

**Results.** In `opt_analytic_mperp_offset/` and `opt_analytic_mperp_exponent/`.
* Best objectives across the 4 starts:
  * baseline: 198 311.5 – 198 312.0 N;
  * offset: 210 866 – 210 883 N;
  * exponent: 206 606 – 206 613 N.
* Starts agree to ≤ 0.008%.

**Re-evaluation.** Each best design was re-sized and evaluated at the start of cruise by `test/crm_comparison/opt737_mperp.jl`, which writes `opt_mperp_comparison.csv`.
* Mdd here is the 737's own drag rise at its cruise CL, with trimmed CLh held: CD 20 counts above CD(M 0.70), the same definition as `opt737_aero.jl`.
* Each design's Mdd is computed with its own calibration.

| | baseline (opt_analytic) | calibrated, offset ΔM 0.0304 | calibrated, exponent n 0.787 |
|---|---:|---:|---:|
| **fuel burn Wfuel [N]** | 197 976 | 210 361 (**+6.3%**) | 206 194 (**+4.2%**) |
| WMTO [N] | 760 411 | 795 599 (+4.6%) | 784 638 (+3.2%) |
| **sweep [deg]** | 27.09 | 31.08 (**+4.0°**) | 29.47 (**+2.4°**) |
| **t/c root / break** | 0.1487 / 0.1271 | 0.1471 / 0.1233 (−0.0016 / −0.0038) | 0.1479 / 0.1217 (−0.0008 / −0.0055) |
| **cruise CL** | 0.568 | 0.539 (−0.030) | 0.548 (−0.020) |
| **AR** | 10.57 | 9.97 (−0.61) | 10.13 (−0.45) |
| span [m] / S [m²] | 35.91 / 122.0 | 35.85 / 129.0 | 35.87 / 127.0 |
| **cruise altitude [m]** | 10 641 | 10 345 (−295) | 10 455 (−186) |
| Tt4 cruise / takeoff [K] | 1401 / 1647 | 1435 / 1737 | 1422 / 1700 |
| cruise CD / L/D | 0.03290 / 17.28 | 0.03156 / 17.07 | 0.03196 / 17.15 |
| wing pressure cd (on S) | 0.00319 | 0.00296 | 0.00304 |
| M⊥ at cruise, no fdu (M cosⁿΛ + ΔM) | 0.712 | 0.715 | 0.717 |
| **Mdd at cruise CL (own model)** | 0.8155 | 0.8151 | 0.8135 |
| **cruise M − Mdd** | **−0.0155** | **−0.0151** | **−0.0135** |
| span / BFL / fuel-volume violation | +0.28% / +1.44% / +0.74% | +0.11% / +2.05% / +0.34% | +0.15% / +1.69% / +0.59% |

**Cost of not re-optimizing.** The baseline optimum, re-sized with each calibration on and the design held fixed:

| | offset calibration | exponent calibration |
|---|---:|---:|
| Wfuel | 274 615 N (+38.7%) | 221 893 N (+12.1%) |
| Mdd / cruise M − Mdd | 0.783 / **+0.017** | 0.796 / **+0.004** |
| wing pressure cd | 0.0108 (3.4×) | 0.0060 (1.9×) |
| constraint violations | span +10.6%, fuel volume +4.5% | span +3.5%, fuel volume +2.7% |

## 3. Conclusions

* **Fuel burn rises 4–6%.** Making the onset as early as the CRM data say raises the optimum's fuel burn by **4.2% (exponent form) to 6.3% (offset form)**. MTOW rises 3–5%.
  * That is larger than every model difference in the Fortran parity study. The compressor maps were the largest of those, at 4.4%.
  * The late onset is therefore the dominant aerodynamic uncertainty in the optimized design.
* **The optimizer buys the drag rise back with sweep.** The design moves to:
  * **+2.4° to +4.0° sweep**, from 27.1° to 29.5–31.1°;
  * a thinner outboard section (t/c −0.004 to −0.005);
  * lower CL (−0.02 to −0.03), which means a larger wing (+4–6% area);
  * lower AR (−0.45 to −0.6), with span held at the gate limit;
  * cruise 190–300 m lower;
  * hotter Tt4 for the heavier aircraft.
  * Together these bring M⊥ back to the baseline value of about 0.71–0.72.
* **The Mdd margin barely moves.** Measured against its own model's drag rise, each optimum still cruises 0.013–0.015 below Mdd. The margin is set by the trade between drag creep and structural weight, not by the drag-rise level.
  * The baseline's −0.015 margin is therefore not a margin to real drag divergence: its real Mdd is about 0.03 lower.
  * With the calibration on, the baseline design cruises **past** its Mdd, by +0.017 (offset) or +0.004 (exponent). Without a re-optimization it would burn 12–39% more fuel; most of that comes from the sizing snowball and constraint violations.
* **The calibration form matters by a factor of 1.5.** The two forms agree on the CRM at 35° and differ at 27°.
  * The offset form, a constant ΔM⊥, gives the larger effect.
  * Telling them apart needs a second, less-swept validation case, for example a 737-class wing with known Mdd.
* **Caveat.** The calibration is fitted at one point (CL 0.5) of one wing. It also inherits the CRM mapping caveats: the root t/c is clipped and twist is replaced by a prescribed loading. The BFL violation of the calibrated optima grows from 1.4% to 1.7–2.1%; the penalty is in the objective but not in Wfuel.

## Reproduce

From the repository root:

```
julia --project=test/optimizer_bench test/crm_comparison/crm_mperp_calibration.jl
# common settings (opt_analytic):
export TASOPT_BENCH_INPUT=example/737_parity_input.toml TASOPT_BENCH_MAPS=analytic TASOPT_BENCH_FORTRAN_ALLOWABLES=1 TASOPT_BENCH_OPTS=NLopt_BOBYQA
TASOPT_BENCH_OUT=test/benchmark_results/parity/opt_analytic_mperp_offset TASOPT_BENCH_MPERP_OFFSET=0.0304 \
  julia --project=test/optimizer_bench test/benchmark_optimizers_fair.jl
TASOPT_BENCH_OUT=test/benchmark_results/parity/opt_analytic_mperp_exponent TASOPT_BENCH_MPERP_EXPONENT=0.7869 \
  julia --project=test/optimizer_bench test/benchmark_optimizers_fair.jl
julia --project=test/optimizer_bench test/crm_comparison/opt737_mperp.jl
```

The runs were made concurrently, so their wall times are not comparable with the earlier benchmarks.
