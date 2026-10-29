# Panel-updated wing-body factors for TASOPT.jl

**Question.** TASOPT.jl sets the wing-body interaction through hand-set factors:
* fuselage overspeed at the wing, $f_{du}$;
* lift carryover $f_{L_o}$ and tip rolloff $f_{L_t}$;
* tail downwash $d\epsilon/d\alpha$;
* fuselage moment $C_{MV_{f1}}$, $C_{L_{M_f0}}$.

Can a 3-D panel model of fuselage + wing + tail, run rarely, update a cheap reduced-order model (ROM) of these factors so that it stays consistent as the design moves? The ROM needs a measurable error indicator, good sizing convergence, and no large slowdown.

**Answer.**
* **The update loop works.** A trust-region ROM tracks the panel model along an optimizer-like path to a median 8×10⁻⁶ in PFEI (max 8×10⁻⁴), with 0.7 panel solves per sizing. Its gradients match the fully converged answer, and the sizing loop converges at the same rate.
* **Overhead (Section 2a).** A sizing inside the trust region costs +3 ms (+5 %); each panel re-solve costs +1.35 s. A finite-difference SLSQP optimization took 14.8–16.9 s against 7.2 s (+106–135 %).
* **The panel physics is not good enough to replace the calibrated factors.** Linear (Prandtl–Glauert) potential flow misses the transonic lift-slope rise of the CRM at M 0.85 by 22 % and underpredicts its tail downwash. The near-field lift carryover does not converge with the mesh. Taken at face value, the panel values would lower the default aircraft's PFEI by about 5 %, and the two largest contributions point *away* from the wind-tunnel evidence.

**Recommendation: worth pursuing, in calibrated form.**
* Keep calibrated factor values at a reference design (hand-set, CFD or test).
* Let the panel model supply only how they *change* with geometry (`calibrate!` in this prototype).
* On the test path, the fixed inputs miss geometry dependence worth up to 3.9 % PFEI, and it moves the optimum aspect ratio.

Before the panel's absolute values are used, it needs a transonic correction and a proper wing-body junction (next steps below).

The research log with every step, red test run and correction is [`research_log.md`](research_log.md). Methods are cited there. The work was reviewed adversarially at the midpoint, and the review changed several conclusions (log, Entry 10).

All numbers here are measured on the branch rebased onto upstream `main` (b562a25d), log Entry 18. The solver's theory, derivations and validation are in [`solver_details.md`](solver_details.md).

![Method](figs/fig_method.png)

---

## 1. Which factors matter

Each hand-set factor was replaced by its panel value on the default aircraft, and the aircraft re-sized ([`panel_vs_default.csv`](panel_vs_default.csv)):

| Panel value substituted | ΔPFEI | Mechanism |
|---|---:|---|
| $d\epsilon/d\alpha$ 0.60 → 0.43 | −1.4 % | tail area −10 % |
| overspeeds 0.018/0.014/0.0045 → 0.0092/0.0083/0.0048 | −1.1 % | lower $M_\perp$ on the drag-rise knee; −2.3 counts wing CD |
| $f_{L_o}$ −0.30 → −0.19 … −0.04 (bookkeeping band) | −0.9 … −1.9 % | root loading, so root $c_l$ and wing-box weight (−3 … −8 %) |
| $f_{L_t}$ −0.05 → −0.47 … −0.34 (fit-range band) | −0.9 … −0.6 % | tip point load, so wing weight −4 … −6 % |
| $C_{MV_{f1}}$ 67.7 → 53.1 m³ | −0.3 % | tail area |
| $C_{L_{M_f0}}$ 0.185 → 1.20 (assumes a level fuselage at cruise) | +0.9 % | trim load, +3.3 counts |
| all eight | **−4.8 … −5.8 %** | |

* The takeoff and landing $c_l$ ratios and all section $c_m$ inputs change PFEI by less than the 0.05 % re-sizing noise (log, Entry 3).
* An earlier range-based ranking put overspeed first. Its ranges were my own guesses and overstated it; that ranking is kept in the log with a correction note.

## 2. Solver options and measured cost

| Option | Fuselage | Compressibility | AD | Speed | Verdict |
|---|---|---|---|---|---|
| FLOWPanel.jl (MIT, v2.0, 2026-07) | yes | no | ForwardDiff, ReverseDiff, ImplicitAD | 22–24 k panels: 90–100 s (published) | too slow, no Mach |
| VortexLattice.jl (MIT, v1.0.3, 2026-10) | no | no | ForwardDiff/ReverseDiff tested | – | no fuselage |
| **In-house** (`src/aero/panel3d.jl`, ~450 lines, no new dependencies) | source panels | Goethert / Prandtl–Glauert | generic types; ForwardDiff tested | see below | built |

The in-house model uses Hess–Smith source quadrilaterals on the fuselage, a horseshoe vortex lattice continued through the body (constant-circulation carry-through), and symmetry images. It is validated against analytic results:
* sphere surface speed;
* spheroid overspeed, incompressible and Goethert-compressible;
* incompressible and compressible Munk moment;
* elliptic-wing lift slope;
* the Prandtl–Glauert identity;
* slender wing-body interference factors.

The tests are in `test/unit_test_panel3d.jl` (55 checks). It also agrees with FLOWPanel.jl and VortexLattice.jl: in a standalone comparison kept outside the repository, bodies match to discretisation error and lattices to round-off (research log, Entry 19).

Measured on one core:

| Operation | Time |
|---|---:|
| default `size_aircraft!` (warm; unchanged by this branch: 62.0–62.6 ms against 62.4–63.6 ms on `main`) | 0.06 s |
| one ROM update (wing-body + wing-body-tail + overspeed, ≈900 unknowns each) | ≈1.3–1.4 s (E2: 34 s over 26 solves, sizing time removed) |
| all factors with diagnostics, default mesh | ≈2 s |
| all factors, finest mesh (3452 unknowns) | 33 s |
| sizing with the trust-region ROM, along an optimizer path | ≈1.0 s per sizing (15×) |
| sizing with a panel solve every iteration | ≈23 s per sizing (≈330×) |

Calls per sizing:
* `:every`: 16 panel solves;
* `:outer`: one solve per pass, 3–4 passes;
* `:trust`: 2 for a fresh design, then 0.7 per sizing along a path.

## 2a. Overhead against today's baseline, and what each choice costs

Measured on one core ([`overhead.jl`](../../wingbody_rom/overhead.jl); data in [`overhead_components_sizing.csv`](overhead_components_sizing.csv) and [`overhead_optimization.csv`](overhead_optimization.csv)). The baseline is today's TASOPT with input factors: **0.059 s per sizing** (warm, including the `deepcopy` an optimizer does).

The absolute times below come from a quiet machine before the rebase. On the rebased branch a quiet sizing takes 60.7 ms against 59 ms.

The study was repeated on the rebased branch, but other processes outside this work were loading the machine (load average 5–7). Absolute times there were inflated about 1.5×, so they are kept separately ([`overhead_optimization_newbase_loaded.csv`](overhead_optimization_newbase_loaded.csv)). Ratios to the baseline hold up:

| Ratio | Quiet, before the rebase | Loaded, after the rebase |
|---|---:|---:|
| one panel update, in plain sizings | 23 | 24 |
| SLSQP: trust ROM / calibrated | +135 % / +106 % | +191 % / +75 % |
| BOBYQA: trust ROM / calibrated | +787 % / +221 % | +772 % / +252 % |
| one solve per sizing | +2 300–2 600 % | +2 400–2 800 % |

![Overhead](figs/fig_overhead.png)

**Cost of each design choice**

| Choice | Option | Cost |
|---|---|---|
| Panel count (one update = all 8 factors) | coarse, 440 unknowns | 0.28 s (= 5 sizings), but see the warning below |
| | **default, 888 unknowns** | **1.35 s (= 23 sizings)**: body-alone 0.30, wing-body 0.37, wing-body-tail 0.42, fit and loads 0.25 |
| | fine, 1960 unknowns | 6.5 s (= 110 sizings) |
| ROM update between solves | prediction + apply, per sizing iteration | 0.9 µs. With the 1–2 extra weight iterations it adds about 3 ms per sizing (+5 %). |
| How often the panel re-runs | every sizing iteration | 16 solves, **21.7 s per sizing (+36 800 %)** |
| | outer fixed point, consistent to 2×10⁻⁵ | 4 solves, 5.6 s (+9 400 %) |
| | once per sizing (lagged) | 1 solve, 1.41 s (+2 300 %) |
| | **trust ROM**, design inside the trust radius (e.g. FD probes, 2 % AR moves) | 0 solves, **0.062 s (+5 %)** |
| | trust ROM, design outside the radius (10 % AR move) | 1 solve, 1.33 s (+2 200 %) |
| | trust ROM, first sizing of a fresh ROM | 2 solves, 2.8 s (+4 600 %) |

So the overhead is $T \approx T_\mathrm{base}\,(1.05) + N_\mathrm{solves}\, t_\mathrm{solve}$. For the trust ROM, $N_\mathrm{solves}$ grows with how far the design travels, not with the number of evaluations. This model reproduces the measured optimization times to within about 1 s.

**Optimizations** over AR, sweep and cruise $C_L$ (bounds AR 9–11.5, sweep 24–30°, $C_L$ 0.53–0.60), default mesh:

| Optimizer | Strategy | Wall time | Overhead | Sizings | Panel solves | Optimum PFEI |
|---|---|---:|---:|---:|---:|---:|
| SLSQP, central-FD gradients (as in the gradient-based example) | baseline (input factors) | 7.2 s | – | 119 | 0 | 0.9293 |
| | trust ROM, calibrated | 14.8 s | **+7.6 s (+106 %)** | 108 | 7 | 0.9261 |
| | trust ROM | 16.9 s | **+9.7 s (+135 %)** | 78 | 9 | 0.8827 |
| | one solve per sizing | 175.9 s | +168.7 s (+2 344 %) | 238 | 119 | 0.8825 |
| BOBYQA, derivative-free | baseline | 1.9 s | – | 31 | 0 | 0.9293 |
| | trust ROM, calibrated | 6.2 s | +4.3 s (+221 %) | 35 | 4 | 0.9261 |
| | trust ROM | 17.1 s | +15.2 s (+787 %) | 35 | 11 | 0.8827 |
| | one solve per sizing | 51.2 s | +49.2 s (+2 556 %) | 70 | 35 | 0.8825 |

How to read these numbers:
* **Percentages are large because these optimizations are short.** The baseline runs take 2–7 s, and the ROM's cost is mostly a fixed 4–11 solves (5–15 s). A run of the `example_opt.jl` kind (Nelder–Mead, about 2400 sizings, about 140 s baseline) would see roughly +20–40 % if the design travels as far as on the E2 path (20–40 solves) *(est., not measured)*.
* **The trust ROM and the converged answer agree** (PFEI 0.8827 against 0.8825, same AR within 0.06).
* **The calibrated ROM costs less** (fewer re-anchors) and keeps the input-factor level, as intended.
* **The coarse mesh is cheap but not safe.** With it the trust ROM produced 35 sizings that hit the 35-iteration weight-loop cap in BOBYQA, plus 23 tail-trim non-convergences in SLSQP, and a different optimum (AR 11.07 against 11.28). The default mesh produced none. Do not pick the coarse mesh without first fixing that.

**Ways to cut the cost further** (estimates from the breakdown, not implemented):
* **Reuse the fuselage self-influence block across the three models of one update.** It is assembled three times: body-alone, wing-body and wing-body-tail. Reusing it would cut an update from 1.35 to about 0.75 s (−45 %).
* **Thread the assembly.** About ×(number of cores) on the remaining time.
* **Use a larger trust-radius floor.** Fewer re-solves, at some accuracy cost; this is a tunable trade-off.

## 3. The update loop and its convergence

![ROM logic](figs/fig_rom.png)

**What the ROM holds.**
* The eight factors at the last panel solve.
* A Jacobian with respect to a dimensionless geometry vector of 16 entries: AR, sweep, $\eta_o$, $\eta_s$, tapers, wing height and position, tail volume and arm, fuselage fineness, $M$, $C_L$ and the spanload ratios. The Jacobian is learnt by Broyden updates from successive solves.

**When it re-solves.** Only when a *settled* sizing iterate leaves the trust radius. `size_aircraft!` restarts from initial weights, so its first iterates are far from the final design; re-solving on them wasted 8 solves per sizing in the first version.

**Error indicator.** $e=\sum_i w_i|F_i^\mathrm{panel}-F_i^\mathrm{ROM}|$, with $w_i = |\partial\mathrm{PFEI}/\partial F_i|/\mathrm{PFEI}$, so $e$ reads as a PFEI fraction. It is measured at every re-anchoring and adapts the radius: halve if $e>2\times10^{-4}$, double if $e<5\times10^{-5}$, floor 0.01.

**Derivatives.**
* Finite differences through the ROM are accurate once the factors are smooth in geometry (below).
* ForwardDiff passes through the mesh, assembly, LU and velocity evaluation; it matches central differences to 10⁻⁵ (tested).
* An exact Jacobian is possible: forward-mode over the 16 geometry entries, or implicit differentiation of $A(g)\,x=b(g)$, which costs one adjoint per factor. Either can replace Broyden; neither is implemented yet.

Two results, from an optimizer-like path (12 steps in AR 8 → 12 and sweep 22° → 32°, with ±1 % AR finite-difference probes, 36 sizings) and from one design:

![E2](figs/fig_rom_e2.png)

| Strategy | median / max \|PFEI error\| | Panel solves | AR optimum |
|---|---|---:|---:|
| converged panel (truth) | – | 165 | 10.58 |
| input factors | 5.7 % / 9.5 % | 0 | 10.27 |
| frozen at the first design | 0.85 % / 2.7 % | 1 | 10.46 |
| one solve per evaluation | 0.023 % / 0.13 % | 36 | 10.59 |
| **trust-region ROM** | **0.0008 % / 0.08 %** | **26** | **10.58** |

* **Fixed point.** The outer loop contracts about 10× per pass (3.7×10⁻³ → 2.9×10⁻⁴ → 1.9×10⁻⁵).
* **Sizing convergence.** The weight iteration converges at the same rate with factors changing inside the loop ([`figs/fig_rom_e1.png`](figs/fig_rom_e1.png)).
* **Smoothness is the precondition.** The first fuselage mesh added and dropped stations as the wing moved. The factors then wobbled by 6×10⁻⁴ in PFEI terms, the trust radius collapsed and one gradient changed sign. A fixed-topology mesh fixed it, and a smoothness test now guards it.

## 4. Prototype factors against the defaults and the CRM

| Factor | Default (737-class) | Panel (737-class) | Default (wide-body) | Panel (wide-body) | Status |
|---|---:|---:|---:|---:|---|
| $f_{du,o}$ | 0.018 | 0.0092 | 0.019 | 0.0064 | converged (1 %); isolated-body definition |
| $f_{du,s}$ | 0.014 | 0.0083 | 0.014 | 0.0060 | converged |
| $f_{L_o}$ | −0.30 | −0.19 (far field −0.04) | −0.30 | −0.23 (−0.05) | **not converged near field**; band ±0.1 |
| $f_{L_t}$ | −0.05 | −0.40 (−0.47 … −0.34) | −0.05 | −0.72 | depends on the fit range |
| $d\epsilon/d\alpha$ (equivalent) | 0.60 | 0.43 | 0.60 | 0.43 | converged; linear theory |
| $C_{MV_{f1}}$ (m³) | 67.7 | 53.1 | 211.5 | 256 | converged (2 %); ±20 % from the inputs |

![Spanload](figs/fig_spanload.png) ![Convergence](figs/fig_convergence.png)

**CRM at M 0.85, $C_L$ 0.5**, against NTF Test 197 ([`crm_panel.csv`](crm_panel.csv)):

![CRM](figs/fig_crm.png)

| | NTF 197 | TASOPT default | Panel |
|---|---:|---:|---:|
| WB $C_{L_\alpha}$ (/deg) | 0.1451 | – | 0.1132 (−22 %) |
| tail $\Delta(dC_M/dC_L)$ | −0.150 | −0.261 | −0.317 |
| implied $d\epsilon/d\alpha$ | 0.64 ± 0.06 | 0.60 | 0.43 |
| overspeed root/break | – | 0.019/0.014 | 0.0084/0.0079 |

* **Downwash.** The hand-set downwash is closer to the data than linear theory. The panel's deficit comes partly from the missing transonic lift-slope rise and partly from its 14 % higher tail effectiveness (no tail dynamic-pressure loss).
* **Overspeed and the late drag rise.** The isolated-body overspeed is about half TASOPT's defaults. So TASOPT's 0.035-Mach-late drag rise on the CRM is not explained by an overspeed that is too *small*. Junction, thickness and sweep effects remain candidates; this model does not represent them.

## 5. Limitations

* **Physics.** Linear potential flow with a first-order Goethert mapping. There is no wing thickness, camber, dihedral, nacelles, vertical tail, aft-body upsweep, viscous effects or transonic effects.
* **Junction.** The carry-through vortex pierces the body. Body carryover is 9–20 % above slender-body theory, and the near-field body lift does not converge.
* **Conventions.** $C_{L_{M_f0}}$ depends on an assumed cruise attitude (fuselage level). $f_{L_t}$ depends on the spanload fit range.
* **Experiments.** All ROM experiments use the default aircraft and one path in (AR, sweep). The overspeeds are taken at cruise Mach and applied at every mission point, as TASOPT's inputs are.

## 6. What next

1. **Transonic awareness.**
   * First, scale the lattice lift slope (and hence downwash) with a section-data or Karman–Tsien correction, and check against the CRM's 0.145/deg.
   * Then consider a transonic small-disturbance ROM.
2. **A proper wing-body junction.** A thick wing and a doublet (lifting) fuselage with the wing wake attached to the body, so $f_{L_o}$ converges and the junction overspeed is captured.
3. **Exact ROM Jacobian.** ForwardDiff over the 16 geometry entries, or implicit differentiation of the panel solve, in place of Broyden.
4. **Speed.**
   * The fuselage self-influence block is about 60 % of the influence evaluations *(est.)* and is unchanged in most wing optimizations, so cache it.
   * Thread the assembly.
   * Expected about 3–5× faster *(est.)*, which would bring the ROM to about 5× a default sizing.
5. **A real optimization.** Run `example/example_gradient_based_opt.jl` with the calibrated ROM, and compare the optimum and its fuel burn with the input-factor optimum.

## Code and how to reproduce

| File | Purpose |
|---|---|
| `src/aero/panel3d.jl` | panel and lattice kernels, assembly, Goethert mapping, forces (theory: [`solver_details.md`](solver_details.md)) |
| `src/aero/wingbody_factors.jl` | TASOPT geometry → panel model → factors |
| `src/sizing/wingbody_rom.jl` | `WingBodyROM` (`:every`, `:outer`, `:trust`), `calibrate!`, `size_aircraft_wingbody!` |
| `src/sizing/size_aircraft.jl`, `src/TASOPT.jl` | optional `aero_update!` hook (default `nothing`) |
| `test/unit_test_panel3d.jl`, `unit_test_wingbody_factors.jl`, `unit_test_wingbody_rom.jl` | 55 + 14 + 8 checks |
| `test/wingbody_rom/*.jl`, `plot_figures.py` | studies and figures |

To reproduce, run from the repository root:

```bash
julia --project=. test/wingbody_rom/factor_sensitivity.jl
```

```bash
julia --project=. test/wingbody_rom/panel_vs_default.jl
```

```bash
julia --project=. test/wingbody_rom/crm_panel.jl
```

```bash
julia --project=. test/wingbody_rom/rom_convergence.jl
```

```bash
uv run --with matplotlib --with pandas python test/wingbody_rom/plot_figures.py
```

Usage:

```julia
rom = TASOPT.WingBodyROM(mode = :trust)
TASOPT.calibrate!(rom, ac)          # optional: keep ac's factors at this design
size_aircraft!(ac; aero_update! = rom)
```
