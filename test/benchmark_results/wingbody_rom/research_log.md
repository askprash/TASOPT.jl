# Research log: panel-updated wing-body factors for TASOPT.jl

Branch `claude/wingbody-panel-rom-10fadc`. Entries are newest last. Numbers are measured unless marked *(est.)*. References are in [the list at the end](#references).

---

## 2026-10-29 · Entry 1: question and plan

**Question.** TASOPT.jl sets the wing-body interaction through about a dozen hand-set factors (fuselage overspeed at the wing, lift carryover, tip rolloff, tail downwash, fuselage pitching moment). Can a full 3-D potential-flow solve of fuselage + wing + tail, run rarely, keep cheap versions of those factors consistent with the design as it moves? The checks are:
- a measurable error indicator;
- good convergence of the sizing loop;
- no large slowdown.

**Plan.**
1. Map where each factor enters the code.
2. Rank the factors by their fuel-burn sensitivity.
3. Build a validated 3-D panel model, extract the factors, and compare them with the defaults and with the NASA Common Research Model (CRM) data.
4. Test the update loop (the reduced-order model, ROM) for consistency and convergence.

![Method overview](figs/fig_method.png)

*Figure 1.* Planned update loop. The panel solve runs only when the error indicator trips. Between solves, all inner-loop calls use the factors held by the ROM. Script: [`figs/fig_method.py`](figs/fig_method.py).

---

## 2026-10-29 · Entry 2: where the factors enter TASOPT.jl

| Factor | Input name (`default_input.toml`) | Default | Used in |
|---|---|---|---|
| $f_{du,o}, f_{du,s}, f_{du,t}$, fuselage overspeed at wing root, break and tip | `wingroot/wingbreak/wingtip_fuse_overspeed` | 0.018, 0.014, 0.0045 | `wing_profiledrag_direct` (`src/aero/wing_drag.jl:83-147`): $c_{l\perp}/(1+f_{du})^2$, $M_\perp = M\cos\Lambda\,(1+f_{du})$, $c_d (1+f_{du})^3$; `wing_section_cls` |
| $f_{L_o}$, fuselage lift carryover | `fuselage_lift_carryover_loss_factor` | −0.3 | loading factor $K_p$ in `wing_loading`, `wing_section_cls`, `wing_profiledrag_direct`, `wing_CM`; hence wing bending weight and $c_{l\perp}$ |
| $f_{L_t}$, tip lift rolloff | `wing_tip_lift_rolloff_factor` | −0.05 | same as $f_{L_o}$, plus the tip point load in `wing_weights.jl:111` |
| $d\epsilon/d\alpha$, tail downwash | `Stabilizers.Htail.downwash_factor` | 0.60 | $dC_{L_h}/dC_L$ in `size_aircraft.jl:405-416`, hence neutral point and tail area |
| $C_{MV_{f1}}$, fuselage moment slope $d(M_f/q)/dC_L$ | `pitching_moment_volume` | 2390 ft³ (67.7 m³) | `balance.jl` trim and neutral point |
| $C_{L_{M_f0}}$, $C_L$ at zero fuselage moment | `CL_zero_fuse_moment` | 0.185 | `balance.jl` trim |
| $r_{c_{l,s}}, r_{c_{l,t}}$, section $c_l$ ratios | `cls_clo`, `clt_clo` per phase | 1.238, 0.90 cruise | loading shape everywhere $K_p$ appears |
| $c_{m,o}, c_{m,s}, c_{m,t}$, section $c_m$ | `cm_o`, `cm_s`, `cm_t` per phase | −0.06 cruise | `wing_CM` → trim |

Three couplings matter for what follows:
- **Overspeed.** It is the only factor that raises the wing's normal Mach, so it moves drag rise directly.
- **Carryover and rolloff.** They change the root loading $p_o$ at fixed total lift, so they move both the section $c_l$ and the wing-box weight.
- **Downwash and fuselage moment.** They act only through trim and tail sizing.

---

## 2026-10-29 · Entry 3: fuel-burn sensitivity ranking

Method:
- Re-size the default aircraft (`load_default_model()`, PFEI 0.94576) with each factor set to the low and to the high end of a plausible range (my judgement, shown in brackets).
- Also take the local derivative with `TASOPT.get_sensitivity` (central difference, relative step $10^{-5}$).
- Script: [`test/wingbody_rom/factor_sensitivity.jl`](../../wingbody_rom/factor_sensitivity.jl). Data: [`factor_sensitivity.csv`](factor_sensitivity.csv).

![Sensitivity](figs/fig_sensitivity.png)

*Figure 2.* PFEI change when each factor is moved to the end of its range. The grey band is the scatter from re-sizing a converged design (about ±0.05 %).

| Rank | Factor | PFEI swing over range | Elasticity $\partial\ln\mathrm{PFEI}/\partial\ln x$ | Mechanism |
|---|---|---:|---:|---|
| 1 | $f_{du,s}$ break overspeed [0, 0.03] | **5.5 %** | 0.024 | break station sits on the drag-rise knee; +7.6 counts of wing CD at 0.03 |
| 2 | $d\epsilon/d\alpha$ [0.3, 0.7] | 3.6 % | 0.097 | tail area −16 % / +9 % |
| 3 | $f_{L_o}$ [−0.5, −0.1] | 3.6 % | 0.026 | root loading, so root $c_l$ and box weight |
| 4 | $f_{du,o}$ root overspeed [0, 0.04] | 2.2 % | 0.009 | as $f_{du,s}$, inboard |
| 5 | $C_{MV_{f1}}$ [±50 %] | 1.4 % | 0.014 | tail area ±3 % |
| 6 | $r_{c_{l,s}}$ cruise [±0.1] | 1.2 % | −0.24 | loading shape |
| 7 | $f_{du,t}$, $f_{L_t}$ | 0.6 % each | < 0.003 | |
| – | $C_{L_{M_f0}}$, all takeoff and landing $r_{c_l}$, all $c_m$ | < 0.1 % (noise) | < 0.006 | trim only |

**Findings.**
* **The overspeed factors are the most important group: 8 % of PFEI between none and the high ends.**
  * The response is strongly one-sided. Raising $f_{du,s}$ from 0.014 to 0.03 costs 3.8 %, but zeroing it saves only 1.7 %.
  * The local elasticity understates this. It is the drag-rise knee seen from the sizing loop.
  * This is the factor that bears directly on the CRM finding (TASOPT's drag rise 0.035 Mach late).
* **Tail downwash and lift carryover come next, at about 3.6 % each.**
* **Six of the hand-set input groups could be dropped without measurable effect**: $C_{L_{M_f0}}$, the takeoff and landing $c_l$ ratios, and every $c_m$. Their swings are inside the noise floor.
  * Computing them from a 3-D panel model would therefore be a modelling-consistency gain, not a fuel-burn one, for this aircraft.
* **Priority for the prototype:** overspeed first, then $d\epsilon/d\alpha$ and $f_{L_o}$, then $C_{MV_{f1}}$.

> **Correction (Entry 10).** The ranges above were my judgement, and the review showed they drive the ranking. Three problems:
> * The overspeed upper ends (0.03–0.04) are 3–4× the potential-flow values found later.
> * The panel values of $f_{L_t}$ (−0.39) and $C_{L_{M_f0}}$ (1.18) lie outside the ranges studied.
> * So "overspeed first" and "$C_{L_{M_f0}}$ has no effect" do not follow.
>
> Entry 10 replaces this ranking with a one-at-a-time substitution of the panel values.

---

## 2026-10-29 · Entry 4: options for the 3-D solve

A subagent surveyed the two maintained Julia packages from the BYU FLOW Lab on 2026-10-29. Facts come from their repositories and docs.

| | FLOWPanel.jl | VortexLattice.jl | In-house (this branch) |
|---|---|---|---|
| Licence | MIT | MIT | MIT (TASOPT) |
| Latest release | v2.0.0, 2026-07 | v1.0.3, 2026-10 | – |
| Thick fuselage | yes (source / vortex-ring panels) | **no** | yes (source panels) |
| Lifting surfaces + wake | yes, rigid wake from user-defined trailing edges | yes | yes (horseshoe lattice) |
| Compressibility | **no** ("incompressible") | **no** | Goethert / Prandtl-Glauert |
| Symmetry plane | not documented | yes | yes |
| Stability derivatives | lifting-line module only | yes | from extra right-hand sides |
| AD | ForwardDiff, ReverseDiff, ImplicitAD | ForwardDiff/ReverseDiff tested (fixes 2026-10) | generic number types (ForwardDiff) |
| Heavy dependencies | DataFrames, NonlinearSolve, Krylov, WriteVTK, … | CCBlade, JLD2, WriteVTK, VSPGeom | none beyond TASOPT's |
| Published speed | 22–24 k panels: 90–100 s (laptop, dense) | not published | see Entry 6 |

**Decision.**
* Neither package covers fuselage + lattice + compressibility on its own.
* FLOWPanel's cost at its tutorial resolution is out of reach for a per-design solve.
* So I wrote a compact in-house model, about 450 lines with no new dependencies. A body-source plus lattice formulation is the classical choice for conceptual wing-body work [1, 2, 6].

---

## 2026-10-29 · Entry 5: the panel model and its validation

**Formulation** (`src/aero/panel3d.jl`).
* **Fuselage.** Constant-strength source quadrilaterals with flow tangency at the centroids [1].
  * Normal influence: the panel's signed solid angle, computed with the Van Oosterom–Strackee triangle formula.
  * In-plane influence: the edge-logarithm terms of [2, Sec. 10.4.1].
* **Wing and tail.** Planar horseshoe vortex lattice: bound vortex at the panel quarter-chord, control point at three-quarter chord, and flat trailing legs to $x=+\infty$ [2, Secs. 10.4.7, 12.1; 6].
  * The lattice is continued through the body to the symmetry plane.
  * The carry-through strips copy the circulation of the junction strip (*constant-Γ carry-through*), so the body sheds no trailing vorticity.
* **Compressibility.** Goethert's rule [4]. Solve the incompressible problem on the geometry stretched by $x' = x/\beta$, with $\beta=\sqrt{1-M_\infty^2}$ and onset $(1, 0, \beta\tan\alpha)$. Then map back:
$$u = \frac{u'}{\beta^2},\qquad (v,w) = \frac{(v',w')}{\beta},\qquad \frac{L}{q} = \frac{1}{\beta}\frac{L'}{q'},\qquad \frac{M}{q} = \frac{M'}{q'}.$$
* **Forces.**
  * Body: exact-Bernoulli pressure in the stretched frame, $C_p' = 1-|\mathbf V'|^2/|\mathbf V'_\infty|^2$.
  * Lattice: Kutta–Joukowski, $\mathbf F = \rho\Gamma\,\mathbf V\times\mathbf l$, with the local velocity at each bound-vortex midpoint.
  * Far-field lift: $L/q = (2/V_\infty)\int\Gamma\,dy$.
* **Linear system.** One LU, with right-hand sides for $\alpha$ and for each incidence mode. All routines are generic in the number type.

**Validation.** Tests are in [`test/unit_test_panel3d.jl`](../../unit_test_panel3d.jl). They ran red first, then green.

| Case | Reference | Result | Test tolerance |
|---|---|---|---|
| Source quad far field | point source | agrees to < 0.1 % at 20–25 panel sizes | 0.2 % |
| Sphere surface speed | $1.5\sin\theta$ | max error 2.3 % → 1.2 % → 0.6 % for 20×10, 40×20, 80×24 panels (worst at the poles); rms 0.4 % at 40×20 | max 1.5 %, rms 0.5 % |
| Prolate spheroid, fineness 10, equator overspeed | $u_{max} = 2/(2-\alpha_0) = 1+k_1$, with $\alpha_0$ from [9] | 0.02051 vs 0.02071 (60×12), 0.02075 (120×16) | 2 % |
| Same at $M=0.8$ (Goethert) | analytic on the stretched spheroid, divided by $\beta^2$ | 0.02492 / 0.02535 vs 0.02544 | 3 % |
| Spheroid Munk moment at 4° | $M/q = \mathcal V (k_2-k_1)\sin 2\alpha$ [8, 9] | within 3 % | 3 % |
| Elliptic wing, AR 8 | Helmbold $C_{L_\alpha} = 2\pi A/(2+\sqrt{A^2+4})$ [7] | 4.83 (2 % below Helmbold, converged in both directions); span efficiency 1.009 (60×12) | 3 % |
| Prandtl-Glauert identity | $C_L(M)$ = incompressible $C_L$ of the stretched wing ÷ β | equal to $10^{-8}$ | $10^{-8}$ |
| Slender wing-body, τ = R/s = 0.3, AR 0.2 | Pitts–Nielsen–Kaattari [5]: $K_{W(B)} = 1.253$, $K_{W(B)}+K_{B(W)} = (1+\tau)^2 = 1.690$ | $K_{W(B)} = 1.251$; sum 1.728–1.774 depending on chordwise resolution | 1 %, 5 % |

**Red runs that taught something.**
1. **Solid-angle sign.** My first source kernel had the solid-angle sign reversed. The point-source far-field test caught it: the normal velocity had the right magnitude and the wrong sign.
2. **Two failures were test errors, not solver errors.**
   * The sphere check used an unnormalised centroid angle.
   * The spheroid check evaluated an off-body point one-ten-thousandth of a radius from the surface. A first-order panel method is not accurate within about one panel size of the surface.
   * Both tests now compare surface (centroid) velocities.
3. **The wing-body carry-through needed a real choice.**
   * **First attempt.** I compared the far-field lift behind a closed afterbody (0.960 of the wing alone) with a slender-body target of 0.918.
     * That target is Spreiter's wing-on-cylinder lift [3, Eqs. 37–38], $L/(q\alpha) = 2\pi s^2(1-R^2/s^2)^2$, plus the slender-body lift of the nose, $2\pi R^2$.
     * A citation check later showed I had written the sum as if it were Spreiter's formula alone. The number was right for the test geometry, but the attribution was not.
   * **Why it was the wrong comparison.** Slender theory gives the near-field lift up to the trailing-edge station, not the far-field lift behind a closing afterbody.
   * **The correct comparison** uses the interference factors $K_{W(B)}$ and $K_{B(W)}$ of [5, Eqs. 14 and 21], which exclude the nose lift. Results:
   * **Constant-Γ carry-through:** $K_{W(B)}$ agrees to 0.1 %. $K_{B(W)}$ is 9–20 % high (0.476–0.52 against 0.437).
   * **Tangency-condition carry-through:** worse on both.
   * **Near field against far field:** they differ by 4–5 % in total lift for this extreme case, with the body radius 30 % of the semispan. For a transport (τ ≈ 0.1) this should be smaller. That is checked in Entry 6.
   * **Decision:** use constant-Γ carry-through and near-field forces as the primary result, and report the far-field split as an uncertainty band on $f_{L_o}$.

**Next.** Build the TASOPT geometry (fuselage profile, wing and tail planforms), extract the factors, and measure solve time.

---

## 2026-10-29 · Entry 6: TASOPT geometry, factor definitions and first values

**Geometry** (`src/aero/wingbody_factors.jl`).
* **Fuselage.** The body is TASOPT's own: a hyperelliptic nose, a cylinder, and a power-law tail cone, as in `_axisymm_flow`. The cross-section is the true single bubble with its downward extension $\Delta R$. Stations are cosine-clustered at the nose and tail and refined over the wing root.
* **Wing and tail.** The planforms are TASOPT's, at the current sizing iterate:
  * a constant-chord centre section to $b_o/2$;
  * then straight-tapered panels swept about the spar-box axis at $x/c = X_\mathrm{axis}$, which passes through `box_x`.
* **Not modelled.** No dihedral, camber, nacelles or vertical tail.

**Factor definitions.** These are chosen so that TASOPT's lumped model *reproduces* the panel solution.
* **Overspeed $f_{du}$.** The chord-averaged axial perturbation velocity of the isolated fuselage at $\alpha=0$, at the cruise Mach number. It is evaluated at three stations: $\eta_o$ (or just outside the body if that is wider), $\eta_s$ and the tip.
* **Twist and incidence.** The fuselage is set to zero angle of attack. The wing incidence and the break and tip twists are then chosen by equality-constrained least squares, so that:
  * the exposed circulation fits TASOPT's trapezoid ($r_{c_{l,s}}, r_{c_{l,t}}$) up to $\eta = 0.9$;
  * the wing-body lift equals $(C_L - C_{L_h}S_h/S)\,S$.
* **$p_o$, $f_{L_o}$, $f_{L_t}$.** With $p_o$ the trapezoid amplitude fitted to the Kutta–Joukowski spanload, the factors are defined by
$$f_{L_o} = \frac{L_\mathrm{body} + L_{|y|<b_o/2} + \left(L_\mathrm{inner} - \int_\mathrm{inner} p_\mathrm{trap}\right)}{p_o\, b_o} - 1,\qquad f_{L_t} = \frac{L_\mathrm{outer} - \int_\mathrm{outer} p_\mathrm{trap}}{2\, p_t\, c_t}.$$
  With these, TASOPT's $L = p_o\, b\, K_p$ equals the panel wing + body lift to machine precision. This is tested.
* **Tail terms.** The tail enters as a build-up increment, WBT − WB, as in a wind tunnel. Its lift therefore includes what it carries onto the tail cone.
  * $dC_{L_h}/dC_L$ comes from the $\alpha$ derivative.
  * The reported $d\epsilon/d\alpha$ is the value that makes TASOPT's tail-slope formula (`size_aircraft.jl:405`) return the panel $dC_{L_h}/dC_L$. This is tested.
  * The physical downwash gradient, $1 - (dL_t/d\alpha)_\mathrm{WBT-WB}/(dL_t/d\alpha)_\mathrm{BT-B}$, is reported alongside.
* **Fuselage moment.** $C_{MV_{f1}} = d(M_\mathrm{body}/q)/dC_L$, with the body pressure moment taken about the root quarter-chord. That is where `wing_CM` places the centre-section lift [13].

**Process note.** I wrote this extraction before its tests, which breaks the red-first rule. The tests were then written before the code was first run, and their first run was red twice:
1. **Tail-lift check.** It compared near-field exposed lift with far-field lift that includes the tail carry-through. The cruise tail lift is tiny ($C_{L_h}=0.0068$), so the relative test was meaningless. It was dropped.
2. **Fuselage moment slope.** It came out negative (−3.3 m³). A moment-distribution plot showed −126 m³/rad at $x = 34$–36 m: the *tail's* lift carried onto the tail cone, which TASOPT credits to the tail. The WB/WBT build-up fixed this.

One more red run exposed a real bug. The incidence basis used `tan(1 rad)`, so the modes did not superpose. The right-hand side is now small-angle $\beta\theta$, consistent with linear lattice theory.

![Spanload](figs/fig_spanload.png)

*Figure 3.* Default aircraft at start of cruise ($M$ 0.80, $C_L$ 0.57). The panel spanload with the fitted twist (wing incidence 9.0°, break −2.9°, tip −6.8°, relative to the fuselage axis) follows TASOPT's trapezoid out to $\eta\approx0.85$. It then rolls off to zero, which TASOPT models with $f_{L_t}$.

| Factor | TASOPT default | Panel (default aircraft; final mesh, Entry 10) | Comment |
|---|---:|---:|---|
| $f_{du,o}$ | 0.018 | **0.0093** | about half the default |
| $f_{du,s}$ | 0.014 | **0.0083** | |
| $f_{du,t}$ | 0.0045 | 0.0048 | |
| $f_{L_o}$ | −0.30 | **−0.19** (far-field booking −0.04) | the body carries 9.1 % of the wing-body lift; the near-field value does not converge with the mesh (Figure 4b) |
| $f_{L_t}$ | −0.05 | **−0.41** (−0.47 to −0.34 for $\eta_\mathrm{fit}$ 0.85–0.95) | tip rolloff over the last 10–15 % of span; depends on the fit range |
| $dC_{L_h}/dC_L$ | 0.342 | **0.489** | |
| equivalent $d\epsilon/d\alpha$ | 0.60 | **0.43** | physical downwash gradient 0.37 |
| $C_{MV_{f1}}$ | 67.7 m³ | **52.8 m³** | −22 %; the wide-body gives +20 % (Entry 10) |
| $C_{L_{M_f0}}$ | 0.185 | 1.21 | depends on the assumed cruise attitude (fuselage level); +1.0 % PFEI on its own (Entry 10), not negligible |

**Mesh convergence** (final fixed-topology mesh, Entry 10). Four levels from 440 to 3452 unknowns ([`factor_convergence.csv`](factor_convergence.csv)). From the default (888 unknowns) to the finest:
* overspeeds move 1 %, $dC_{L_h}/dC_L$ 0.6 % and $C_{MV_{f1}}$ 0.4 %;
* $f_{L_t}$ moves 7 %;
* near-field $f_{L_o}$ keeps drifting (−0.178, −0.192, −0.201, −0.234), while $f_{L_o}^{far}$ converges (−0.048, −0.043, −0.039, −0.037).

The near-field body lift falls from 7.48 to 6.85 m² with refinement: the carry-through bound vortex pierces the body surface, and the pressures on the panels next to it do not converge. An earlier mesh (first version of this entry) happened to show 2 % agreement for $f_{L_o}$ between two levels; that was luck.

![Convergence](figs/fig_convergence.png)

*Figure 4.* (a) Factor change against mesh size, relative to the finest mesh. The top axis is the wall time for all factors on one core; the first level includes compilation. (b) Lift carryover under the two bookings.

**Cost.** On one core, at the default mesh:
* all factors including diagnostics take **about 2 s**: four assemblies (WB, WBT, BT, B) plus a body-alone solve;
* the ROM's update (WB + WBT + overspeed, no diagnostics) takes **about 1.4 s**.

For comparison, a warm `size_aircraft!` takes 0.06 s. One panel update therefore costs about 20 warm sizings. That is inside the "< 100×" budget per sizing pass, but not per sizing iteration (Entry 11).

---

## 2026-10-29 · Entry 7: CRM comparison

Script: [`test/wingbody_rom/crm_panel.jl`](../../wingbody_rom/crm_panel.jl). Data: [`crm_panel.csv`](crm_panel.csv).

**Setup.**
* **Geometry.** The CRM mapped onto TASOPT's planform, as on branch `claude/amazing-tu-f7dab6` [10]. Inputs and data were copied into `test/wingbody_rom/crm/`.
* **Wing height.** The side-of-body chord at $y$ = 115.7 in, on a 3.10 m fuselage radius, puts the wing 0.98 m below the fuselage axis.
* **Tail height.** On the axis (assumed), with sensitivity runs at ±1 m.
* **Comparison data.** The NTF Test 197 data [11] are at Re 5M with classical wall corrections. "Implied downwash" applies the same formula to the NTF data and to the panel model:
$$1-\frac{d\epsilon}{d\alpha} = \frac{\Delta\left(dC_M/dC_L\right)_\mathrm{WBT0-WB}\; C_{L_\alpha}}{\partial C_M/\partial i_h\,|_{C_L}}.$$
  * The tail dynamic-pressure ratio cancels in this formula.
  * $\partial C_M/\partial i_h$ comes from WBT+2 and WBT−2.

![CRM comparison](figs/fig_crm.png)

*Figure 5.* CRM at M 0.85, $C_L$ 0.5. Left: wing-body lift-curve slope. Centre: the tail's contribution to $dC_M/dC_L$ (about $X_\mathrm{ref}$, on $c_\mathrm{ref}$). Right: the downwash gradient implied by the formula above. "TASOPT default" uses the wide-body input factors in TASOPT's lumped moment model.

| Quantity, M 0.85 | NTF 197 | TASOPT default factors | Panel |
|---|---:|---:|---:|
| $f_{du,o}, f_{du,s}, f_{du,t}$ | – | 0.019, 0.014, 0.004 | **0.0084, 0.0079, 0.0049** |
| $C_{MV_{f1}}$ (m³) | – | 211.5 (input for a 73.8 m fuselage) | 200.5 on the final mesh (211.7 on the first; the earlier agreement was coincidental) |
| WB $C_{L_\alpha}$ (/deg, on $S_\mathrm{ref}$) | 0.1451 | – | 0.1132 (−22 %) |
| $\partial C_M/\partial i_h$ (/deg) | −0.0599 | – | −0.0684 (+14 %) |
| tail $\Delta(dC_M/dC_L)$ | −0.150 | −0.261 | −0.317 |
| implied $d\epsilon/d\alpha$ | **0.64** | 0.60 (input) | 0.43 (0.37–0.43 for tail height ±1 m) |
| WB $dC_M/dC_L$ | −0.138 | +0.139 | −0.010 |

**What this says** (revised after the adversarial review, Entry 10).
1. ~~The fuselage moment slope is right.~~ **Retracted.** The 0.1 % agreement with the wide-body input is a coincidence.
   * That input belongs to `default_wide.toml`'s 73.8 m fuselage; the CRM fuselage here is 62.75 m long, with about 15 % less volume.
   * On TASOPT's own wide-body geometry the panel gives 262 m³ against the 211.5 m³ input (+24 %). On the 737-class default it gives 53.6 against 67.7 m³ (−21 %).
   * So panel and hand-set values differ by about ±20 % with no consistent sign. The panel does not reproduce Drela's inputs.
2. **Overspeed is about half the defaults** at the root and break of both aircraft, measured at $\eta_o$ and also right at the low-wing junction (0.0093 against 0.0093, Entry 10). This is the overspeed of the isolated fuselage.
   * The lattice has no thickness, so junction and channel interaction, nacelle and pylon effects, and body displacement are outside the model.
   * The data therefore show only that *isolated-body* overspeed cannot move TASOPT's drag rise earlier. Where the CRM's 0.035 Mach lag comes from (sweep model, section data, or junction effects) is not settled here.
3. **Linear theory misses the transonic lift slope.**
   * The measured WB lift slope is 28 % above the Prandtl–Glauert panel value. The panel agrees with the Helmbold–Prandtl–Glauert estimate (≈0.11/deg), so the gap is missing physics: supercritical lift augmentation and aeroelasticity.
   * The panel's implied downwash (0.43) is below the NTF-implied 0.64. Scaling 0.43 by the lift-slope ratio gives only about 0.55.
   * The rest of the gap is consistent with the panel's 14 % higher tail effectiveness ($\eta_h = 1$, no wake or boundary-layer dynamic-pressure loss).
   * The NTF value has a sizeable error bar. The WBT0 lift slope (0.1429/deg) is *below* the WB slope (0.1451/deg), although a lifting tail should add about 0.011/deg (panel). That puts the slope uncertainty at about 0.01/deg (≈7 %), and the implied downwash at roughly 0.64 ± 0.06.
   * The qualitative conclusion stands: TASOPT's hand-set 0.60 is closer to the data than linear theory at M 0.85.
4. **WB $dC_M/dC_L$ is not a clean test** (sting interference, aeroelastic washout).
   * Both models put the WB aerodynamic centre ahead of the measured one: the panel by 0.13 $c_\mathrm{ref}$, TASOPT's lumped model by 0.28 $c_\mathrm{ref}$.
   * The "TASOPT default" column uses the copied wide-body inputs, not a CRM calibration.

**Consequence for the ROM design.** The panel solve should own the factors it gets right:
* the overspeed;
* the fuselage moment;
* lift carryover;
* the spanload rolloff.

The tail downwash should be scaled by a measured or transonic-corrected wing lift slope, or left at the calibrated input. Plain linear potential flow at M 0.85 would be "fast and wrong" for the tail.

---

## 2026-10-29 · Entry 8: citation check

A subagent checked every reference against Crossref, NTRS, archive.org and the PDFs.

**Corrections made:**
* **Spreiter [3].** The formula I first quoted was the wing-on-cylinder result plus the nose lift (Entry 5). The coded test was already right.
* **Pitts et al. [5].** Year given as 1957 (printed 1959).
* **Helmbold [7].** Attributed via DeVoria and Mohseni's Eq. 4.22; the 1942 original was not accessible.
* **Katz and Plotkin [2].** Section numbers refined.
* **TASOPT [13].** Cited as Appendix A of NASA CR-2010-216794 Vol. 2.
* **Trust-region claim [12].** Worded as convergence to a *first-order critical point* of the high-fidelity problem, not "the optimum".

**Not verified:** page numbers for [7], [8] and [14], and a primary source for the spheroid surface-speed formula $1+k_1$. I checked the latter against the sphere limit only.

---

## 2026-10-29 · Entry 9: the update loop (ROM) and how it enters sizing

**Hook.** `size_aircraft!(ac; aero_update! = f)` calls `f(ac, iter)` at the start of every weight iteration. The default is `nothing`.
* The regression test is unchanged: 5875 of 5875 checks pass.
* Default sizing time is unchanged. Warm medians of 60 runs, in two interleaved rounds: 63.6 and 62.4 ms on `main`, 62.6 and 62.0 ms on this branch.

**Strategies** (`src/sizing/wingbody_rom.jl`). All of them write the same eight factors:
$f_{du,o}, f_{du,s}, f_{du,t}, f_{L_o}, f_{L_t}, d\epsilon/d\alpha, C_{MV_{f1}}, C_{L_{M_f0}}$.

| Strategy | Panel solves | Idea |
|---|---|---|
| `:every` | each sizing iteration | reference: factors always consistent with the current iterate |
| `:outer` | 1 per sizing pass, plus 1 check | size with frozen factors, re-solve at the result, repeat until consistent within $\epsilon$ |
| `:trust` | only on *settled* iterates outside the trust radius | ROM $F(g) = F_0 + J(g-g_0)$; $J$ learnt by Broyden updates from successive solves; the radius adapts to the measured prediction error |

![ROM logic](figs/fig_rom.png)

*Figure 6.* Trust-region update. Script: [`figs/fig_rom.py`](figs/fig_rom.py).

**Error indicator.** The ROM's error is measured, not assumed. At every re-anchoring solve the new panel factors are compared with the ROM's prediction at that geometry. The difference is weighted by fuel-burn sensitivity:
$$e = \sum_i w_i\,|F_i^{\,\mathrm{panel}} - F_i^{\,\mathrm{ROM}}|,\qquad w_i = \frac{|\partial\,\mathrm{PFEI}/\partial F_i|}{\mathrm{PFEI}},$$
so $e$ is, to first order, the fractional PFEI error the ROM would have caused. The weights come from Entry 3.
* If $e > \epsilon$ the trust radius $r$ halves; if $e < \epsilon/4$ it doubles. Here $\epsilon = 2\times10^{-4}$, below the ±0.05 % re-sizing noise.
* This is the standard trust-region model-management loop [12]. The geometry vector $g$ is the dimensionless shape (AR, sweep, $\eta_o$, $\eta_s$, tapers, wing height and position, tail volume and arm, fuselage fineness), plus $M$, $C_L$ and the spanload ratios.

**A finding from the red run.** The first version re-solved 8 times when re-sizing an unchanged design. `size_aircraft!` always restarts from initial weights: at iteration 1 the wing area is zero, and the next iterates run $S$ = 113 → 131 → 141 m². These transient iterates leave any sensible trust region, yet the factors only matter at the converged design. The ROM now *predicts* through the transient and re-anchors only once the iterate has settled (moved less than $r/5$ since the previous iteration).

---

## 2026-10-29 · Entry 10: adversarial review and what changed

At this checkpoint a separate agent (Fable model) reviewed the code, tests and this log with minimal context. Its brief was to find what is wrong or overclaimed. It confirmed the kernels, symmetry images, Goethert mapping and force normalisations analytically. Its findings, and the response to each:

| # | Finding | Response |
|---|---|---|
| 1 | The CRM $C_{MV_{f1}}$ "0.1 % match" compares bodies of different length (73.8 m vs 62.75 m) and is a coincidence | **Retracted** in Entry 7. Re-checked on TASOPT's own wide-body geometry (see below). |
| 2 | $f_{L_o}$ depends on near- vs far-field bookkeeping by as much as its default-vs-panel difference; the 3 % lift test hid this | The twist fit now holds the *near-field* lift (test tightened to 0.2 %, red then green). `fLo_far` books the gap on the centre section. A refinement study then showed the near-field body lift **does not converge**, because the carry-through vortex pierces the body; $f_{L_o}^{far}$ does converge (Figure 4b). |
| 3 | $f_{L_t}$ depends on the fit range $\eta_\mathrm{fit}$ and is outside the range studied in Entry 3 | Band reported below. Its PFEI effect is now measured directly. |
| 4 | The sensitivity ranking is an artefact of self-chosen ranges | Replaced by a one-at-a-time substitution of the panel values (below). Entry 3 carries a correction note. |
| 5 | The slender wing-body sum test passed at 4.97 % against a 5 % tolerance | Replaced. $K_{W(B)}$ stays at 1 %, and the known $K_{B(W)}$ overestimate is pinned explicitly (ratio in [1.0, 1.25]). |
| 6 | The NTF-implied downwash has no error bar, and the attribution did not add up | Error bar ±0.06 added; the 14 % tail-effectiveness excess ($\eta_h=1$) named as the rest of the gap (Entry 7). |
| 7 | "Overspeed cannot explain the late drag rise" was stated as fact | Narrowed to the isolated-body overspeed. Junction value measured: 0.0093 at the junction against 0.0093 at $\eta_o$. |
| 8 | Two tests are algebraic identities, and physics tests were missing | Identities relabelled as bookkeeping tests. Added: compressible Munk moment against Lamb and Goethert; incidence-α equivalence (would have caught the `tan(1 rad)` bug); moment transfer for body and wing at M 0.7; ForwardDiff against central differences. These four passed on first run, so they guard the code rather than having driven it. |
| 9 | Second-order Goethert inconsistencies (Kutta–Joukowski uses $1+u'$, not $1+u'/\beta^2$) | Accepted and documented; not changed. |

**Replacing each default by its panel value, one at a time** (default aircraft, re-sized; script [`panel_vs_default.jl`](../../wingbody_rom/panel_vs_default.jl), data [`panel_vs_default.csv`](panel_vs_default.csv)). This replaces the range-based ranking of Entry 3.

| Panel value substituted | PFEI | Wing weight | Tail area | Wing CD (counts) |
|---|---:|---:|---:|---:|
| $d\epsilon/d\alpha$ 0.60 → 0.43 | **−1.48 %** | −2.1 % | −10.2 % | −1.6 |
| overspeeds (0.018, 0.014, 0.0045) → (0.0093, 0.0083, 0.0048) | **−1.14 %** | −0.8 % | −0.8 % | −2.3 |
| $f_{L_o}$ −0.30 → −0.19 (near field) / −0.04 (far field) | **−0.88 / −1.95 %** | −3.3 / −7.6 % | −0.7 / −1.6 % | −0.7 / −1.4 |
| $f_{L_t}$ −0.05 → −0.47 … −0.34 ($\eta_\mathrm{fit}$ 0.85–0.95) | −0.88 … −0.61 % | −5.9 … −4.0 % | ≈ −0.9 % | +0.9 … +0.6 |
| $C_{MV_{f1}}$ 67.7 → 52.8 m³ | −0.30 % | −0.4 % | −1.4 % | 0.0 |
| $C_{L_{M_f0}}$ 0.185 → 1.21 | **+0.96 %** | +0.7 % | +0.8 % | +3.5 |
| **all eight** (near-field / far-field $f_{L_o}$) | **−4.9 / −5.9 %** | −11 / −15 % | −14 % | −2.4 / −3.1 |

Overspeed at the actual low-wing junction (0.1 m outside the body side, $y$ = 1.47 m) is 0.0093, the same as at $\eta_o$.

**Wide-body check of $C_{MV_{f1}}$** (TASOPT's own `default_wide.toml` geometry, sized). The panel gives **253 m³** against the 211.5 m³ input (+20 %). On the 737-class default it gave 52.8 against 67.7 m³ (−22 %). The panel therefore does not reproduce Drela's inputs, and the differences have opposite signs. On the wide-body:
* the overspeeds are 0.0064, 0.0059 and 0.0037, against inputs of 0.019, 0.014 and 0.004;
* $f_{L_o}$ = −0.23 (far-field booking −0.05);
* $f_{L_t}$ = −0.72;
* $d\epsilon/d\alpha$ = 0.43.

**What survives the review.**
* The overspeeds, $dC_{L_h}/dC_L$ and $C_{MV_{f1}}$ are numerically converged and smooth in geometry.
* $f_{L_o}$ and $f_{L_t}$ are not determined by this model to better than about ±0.1. The causes are mesh dependence at the junction, near/far-field bookkeeping, and the fit range.
* Taken at face value, the panel values move PFEI by about −5 %. But the two largest single moves, downwash and overspeed, go *against* what the CRM data suggest (Entry 7).

**A second problem the review did not name.** The first ROM run (Entry 11) showed the factors were *not smooth in geometry*. Moving the wing 0.4 m aft in 0.05 m steps made $f_{L_o}$ wobble by ±0.004, $f_{L_t}$ by ±0.01 and $C_{MV_{f1}}$ by ±0.4 m³. The PFEI-weighted noise was ≈6×10⁻⁴, three times the ROM tolerance.
* **Cause.** The fuselage mesh merged root-refinement stations into its grid, so stations appeared and disappeared as the wing moved.
* **Effect.** It collapsed the trust radius and flipped the sign of one finite-difference gradient.
* **Fix.** A smoothness test (midpoint deviation < 2×10⁻⁵, red at 2.5×10⁻⁴) drove a fixed-topology mesh whose stations move with the wing root. Smoothness in geometry is a precondition for any ROM or gradient, and it is easy to lose in a panel code.

---

## 2026-10-29 · Entry 11: does the ROM stay consistent as the design moves?

Script: [`rom_convergence.jl`](../../wingbody_rom/rom_convergence.jl). Data: `rom_e1*.csv`, `rom_e2*.csv`. All runs use the final mesh and the same panel model for the ROM and for "truth", so the errors below are ROM errors, not panel-model errors.

**E1 — one design** (default aircraft, sized from scratch).

| Strategy | PFEI | Panel solves | Sizing passes | Wall time | Factor error at the end |
|---|---:|---:|---:|---:|---:|
| input factors | 0.94576 | 0 | 1 | 0.57 s | 0.062 (the factors are not the panel's) |
| `:every` | 0.89925 | 16 | 1 | 23.0 s | 0 |
| `:trust` | 0.89921 | **2** | 1 | **2.9 s** | 2.3×10⁻⁴ |
| `:outer` | 0.89933 | 4 | 3 | 6.2 s | 2.0×10⁻⁵ |

* **Agreement.** The three panel strategies agree to 0.01 % of PFEI, below the re-sizing noise.
* **Fixed point.** The outer loop contracts about 10× per pass: consistency error 3.8×10⁻³, then 3.0×10⁻⁴, then 2.0×10⁻⁵. It converged in 3–4 passes at 35 of the 36 E2 designs and in 5 at the other.
* **Sizing convergence is not degraded.** With factors changing inside the loop, the weight iteration converges at the same rate and needs one extra iteration (Figure 7).

![E1](figs/fig_rom_e1.png)

*Figure 7.* Weight convergence of `size_aircraft!` with fixed input factors, with a panel solve every iteration, and with the trust-region ROM.

**E2 — a moving design.**
* **Path.** 12 steps along a smooth path with AR from 8 to 12 and sweep from 22° to 32°, imitating an optimizer.
* **Sizings.** At every step: the point itself plus two finite-difference probes in AR (±1 %), 36 sizings in all.
* **Truth.** The `:outer` fixed point, converged to 2×10⁻⁵, at each of the 36 designs.

| Strategy over 36 sizings | median / max \|PFEI error\| | Panel solves | Wall time | AR at which $d\mathrm{PFEI}/dAR = 0$ |
|---|---|---:|---:|---:|
| truth (`:outer`, tight) | – | 166 | – | **10.54** |
| input factors | 5.8 % / 10.2 % | 0 | 2.5 s | 10.22 |
| frozen at the first design | 0.90 % / 2.9 % | 1 | 2.8 s | 10.41 |
| one solve per evaluation (lagged) | 0.025 % / 0.11 % | 36 | 54.6 s | 10.54 |
| **trust-region ROM** | **0.0008 % / 0.08 %** | **26** | **36.5 s** | **10.54** |

![E2](figs/fig_rom_e2.png)

*Figure 8.* (a) PFEI error against the converged panel answer. (b) Cumulative panel solves. (c) The finite-difference gradient an optimizer would see. (d) The ROM's measured prediction error at each re-anchoring solve, with the trust radius.

**Answers to the research question.**
1. **Can the ROM be kept consistent with the panel model as the design moves?** Yes.
   * The trust-region ROM tracks the panel model to a median 8×10⁻⁶ in PFEI, with 0.72 panel solves per sizing.
   * Its gradients match the converged-panel gradients to about 10⁻⁴ (median absolute error 1.3×10⁻⁴ in $d\mathrm{PFEI}/dAR$), except at the first step, where the Jacobian is still zero.
   * Frozen factors drift by up to 3 % and shift the optimum AR by 0.13. Input factors shift it by 0.3.
2. **Is there a measurable error indicator?** Yes.
   * The PFEI-weighted prediction error is measured at each re-anchoring (Figure 8d).
     * It is 4.3–4.4×10⁻³ at the first two re-anchors, while the Jacobian is still being learnt.
     * After that it lies between 3×10⁻⁵ and 1.4×10⁻³, and exceeds the 2×10⁻⁴ tolerance at 13 of 23 re-anchors. That keeps the radius near its 0.01 floor.
   * This matches the size of the true factor error at the sized designs (median 7.6×10⁻⁵, max 6.6×10⁻⁴).
   * So the indicator is honest in magnitude. It is an a-posteriori check, consistent with trust-region model management [12].
3. **Does the sizing loop still converge well?** Yes: same rate, one extra iteration. Two conditions had to hold:
   * the ROM must not re-anchor on the transient iterates (Entry 9);
   * the panel factors must be smooth in geometry (Entry 10).
4. **What does it cost?** About 1.0 s per sizing for the trust-region ROM, against 0.07 s without. That is about 15× the default path, inside the "< 100×" budget the owner set. Solving at every iteration costs about 330×.

**The calibrated variant** (`calibrate!`). It keeps the hand-set factors at the first design and adds only the panel-predicted change with geometry.
* Along the path it changes PFEI relative to input-only sizing by a median 1.1 % (max 4.3 %).
* It moves the AR optimum from 10.22 to 10.36.

That is the part of the factors' geometry dependence that the fixed inputs miss, independent of whether the panel's absolute values are right.

---

## 2026-10-29 · Entry 12: conclusions and recommendation

The concise report is [`summary.md`](summary.md). In short:
* **The ROM idea works.** The linear panel model's absolute factor values are not trustworthy enough to replace calibrated ones at transonic cruise.
* **Recommended form.** A calibrated trust-region ROM: keep calibrated factors at a reference design and let the panel model supply their smooth geometric change.
* **What it needs next.** The panel model must be made transonic-aware and must handle the junction properly before its absolute values are used.

---

## 2026-10-29 · Entry 13: wall-time overhead and the cost of each choice

The owner's clarification: some slowdown is acceptable, but not a major one. So the cost has to be stated against today's baseline, in seconds and percent, for each design choice. Script: [`overhead.jl`](../../wingbody_rom/overhead.jl). The tables are in [`summary.md`](summary.md), Section 2a.

* **Components.** One panel update takes 0.28, 1.35 and 6.5 s for 440, 888 and 1960 unknowns. The ROM call costs 0.9 µs per sizing iteration.
  * The breakdown shows the fuselage self-influence block is assembled three times per update. Reusing it should save about 45 % *(est.)*.
* **One sizing** (baseline 0.059 s).
  * Trust ROM inside its radius: +3 ms (+5 %).
  * One re-solve: +1.3 s.
  * Fresh ROM: +2.7 s.
  * Once per sizing: +1.35 s.
  * Outer fixed point: +5.5 s.
  * Every iteration: +21.7 s.
* **Optimizations.**
  * SLSQP with FD gradients: +7.6 s (+106 %, calibrated) and +9.7 s (+135 %, uncalibrated) over a 7.2 s baseline.
  * BOBYQA: +4.3 s (+221 %) and +15.2 s (+787 %) over a 1.9 s baseline.
  * One solve per sizing: +2300–2600 %.
  * The model $T \approx 1.05\,T_\mathrm{base} + N_\mathrm{solves}\times1.35$ s reproduces the measurements to within about 1 s.
* **The coarse mesh is unsafe.** It caused 35 weight-loop non-convergences and 23 tail-trim non-convergences in the ROM-driven optimizations, and moved the optimum. The default mesh caused none.
* **A pre-existing bug found on the way.** `size_htail` threw while logging its non-convergence warning (`src/balance/balance.jl:655` used `dxw` and `dSh` outside the loop that defines them). It had already been fixed upstream in MIT-LAE/TASOPT.jl b562a25d, which this branch did not yet include; see Entry 14.

---

## 2026-10-29 · Entry 14: rebased onto upstream main

**The rebase.** The branch had been cut from b9be1deb. It is now rebased onto MIT-LAE/TASOPT.jl `main` at b562a25d, which brings in six upstream commits:
* the wing engine bending-relief moment arm;
* the wing fuel balance moment, with a refreshed regression baseline;
* two plotting and mission-iteration fixes;
* the `size_htail` warning-scope fix.

The rebase had no conflicts. The pre-rebase tip is kept as `backup/wingbody-pre-rebase-1d7bb829`. The full suite passes: 7280 of 7280.

**Effect on the numbers.** Measured on the new base:

| Quantity | Before (tables in this log) | After rebase |
|---|---:|---:|
| default PFEI, input factors | 0.94576 | 0.94023 |
| warm sizing time | 59 ms | 60.7 ms |
| panel factors $f_{du,o..t}$, $f_{L_o}$, $f_{L_t}$, $d\epsilon/d\alpha$, $C_{MV_{f1}}$, $C_{L_{M_f0}}$ | 0.0093, 0.0083, 0.0048, −0.192, −0.405, 0.429, 52.8, 1.211 | 0.0092, 0.0083, 0.0048, −0.193, −0.405, 0.428, 53.1, 1.202 |
| PFEI change with panel factors (trust ROM) | −4.9 % | −4.8 % |

The factors move by less than 0.7 % (most by under 0.1 %), and the panel-factor effect on PFEI by 0.1 point. The tables in Entries 3–13 and in `summary.md` were measured on the old base. Their conclusions and relative results are unaffected; absolute PFEI values are about 0.6 % lower on the new base.

---

## 2026-10-29 · Entry 15: plan for the rebased branch

The owner asked for three things.
1. **Re-run every study on the rebased branch.** That means sensitivity, convergence, factors, substitution, CRM, ROM experiments and overhead, refreshing all tables and figures. The timing-sensitive overhead study runs last and alone.
2. **Cross-check against established 3-D panel codes.** FLOWPanel.jl handles bodies and VortexLattice.jl handles lifting surfaces.
   * Per the owner, these codes must not enter TASOPT at all: no dependency and no files in the repository.
   * The cross-check is therefore a standalone test in its own folder outside the repository (`/Users/prashanth/codes/wingbody-crosscheck/`). It uses this branch's TASOPT read-only, by path.
   * Only a short report of its results is recorded here.
3. **A solver-theory document** (`solver_details.md`). It covers the equations, the derivations, and the evidence that each part is right, with checked citations.

---

## 2026-10-29 · Entry 16: solver theory document (draft)

[`solver_details.md`](solver_details.md) sets out the solver in full: governing equation, Goethert transformation, integral representation, source-quad and Biot–Savart kernels with derivations, lattice and Kutta condition, carry-through and symmetry images, linear system, force and moment mapping, the TASOPT factor definitions (with the proof that $p_o b K_p$ reproduces the panel lift), and the ROM (Broyden update, trust region, implicit-differentiation formula). Each part points to its validation evidence.

Two independent checks are running on the draft:
* a citation check of the four new references (Glauert 1928, Drela 2014, Van Oosterom & Strackee 1983, Broyden 1965) and of every section and equation pointer;
* an adversarial review (Fable model) of the mathematics against the code.

Their findings, and the comparison with external codes, will be recorded in later entries.

---

## 2026-10-29 · Entry 17: review of the solver document

**Adversarial review (Fable model).**
* **Equations.** It re-derived every equation (Goethert mapping, source-quad kernels with signs, Biot–Savart, image signs, Kutta–Joukowski and Trefftz normalisations, KKT system, the $K_p$ identity, downwash inversion, Broyden, adjoint) and confirmed each matches the code. It also checked the solid-angle sign numerically.
* **Claims corrected.**
  * I had written that lattice lift is linear in $\alpha$. The near-field Kutta–Joukowski loads use the full local velocity and are quadratic in $\Gamma$ (−0.49 % at 2α), and the onset carries $\tan\alpha$.
  * The ROM section omitted $\mathsf J_0 = 0$, the rank limitation, the 13-of-23 tolerance exceedances, the radius at its floor, and the fact that there is no step acceptance (it is only a re-solve trigger).
  * The validation table mixed measured errors with tolerances. It now has separate columns with re-measured values, and the self-consistency checks are labelled as such.
  * Smaller additions: the normalisation by $|\mathbf V'_\infty|^2$, the dropped $zF_x$ term in the lattice moment, the opposite sign convention of [18], the exactness condition for leg cancellation, the error indicator being an upper bound, the pre-rebase weights, the true cost of an adjoint, and the clamp on the mesh block.
* **No equation was wrong.**

**Citation check.**
* Munk's moment formula is Eq. 19 of [8], not Eq. 18. Fixed here and in the references.
* The sphere result is Lamb Art. 92.
* Katz–Plotkin pointers refined: Sec. 2.12 and 10.4.5 for Biot–Savart, Sec. 5.5 for the lumped-vortex rule, Sec. 12.1 for the horseshoe lattice, Sec. 4.8 for linearised compressible flow. Katz–Plotkin's printed source-panel signs correspond to clockwise vertex order; the document's counter-clockwise form was confirmed by brute-force integration.
* Added Drela 2014's ISBN and section pointers.
* Glauert 1928, Van Oosterom–Strackee 1983 and Broyden 1965 were confirmed bibliographically. Their full texts were not reachable, so their content was confirmed through secondary sources; the document says so.

---

## 2026-10-29 · Entry 18: all studies re-run on the rebased branch

**What was re-run.** Every study except the overhead timing: sensitivity, convergence, factors, substitution, wide-body, CRM, and E1/E2. They ran on the branch rebased onto b562a25d, and the figures were regenerated from the new data. `summary.md` now quotes these numbers.

**Timings are unusable.** The external-code cross-check was running at the same time, so wall times in these runs are inflated two- to three-fold (for example E1's `:every` took 61 s against 22 s before). The overhead study is re-run alone afterwards (Entry 19).

| Quantity | Old base | New base |
|---|---:|---:|
| default PFEI, input factors | 0.94576 | 0.94023 |
| sensitivity swings $f_{du,s}$ / $d\epsilon/d\alpha$ / $f_{L_o}$ / $f_{du,o}$ | 5.5 / 3.6 / 3.6 / 2.2 % | 5.4 / 3.3 / 3.5 / 2.2 % |
| panel $f_{du,o}$, $f_{du,s}$, $f_{du,t}$ | 0.0093, 0.0083, 0.0048 | 0.0092, 0.0083, 0.0048 |
| panel $f_{L_o}$ (far-field booking), $f_{L_t}$ | −0.192 (−0.043), −0.405 | −0.193 (−0.043), −0.405 |
| panel $d\epsilon/d\alpha$, $C_{MV_{f1}}$, $C_{L_{M_f0}}$ | 0.429, 52.8 m³, 1.211 | 0.428, 53.1 m³, 1.202 |
| wide-body $C_{MV_{f1}}$ (input 211.5 m³) | 253 m³ | 256 m³ |
| all panel factors substituted | −4.9 … −5.9 % | −4.8 … −5.8 % |
| E1 trust / `:every` / `:outer` PFEI | 0.89921 / 0.89925 / 0.89933 | 0.89488 / 0.89492 / 0.89500 |
| E1 outer contraction per pass | 3.8e-3 → 3.0e-4 → 2.0e-5 | 3.7e-3 → 2.9e-4 → 1.9e-5 |
| E2 trust median / max PFEI error, solves | 0.0008 / 0.08 %, 26 | 0.0008 / 0.08 %, 26 |
| E2 AR optimum: truth / trust / input / frozen | 10.54 / 10.54 / 10.22 / 10.41 | 10.58 / 10.58 / 10.27 / 10.46 |
| E2 re-anchors above tolerance (after the first two) | 13 of 23 | 13 of 23 |

**The CRM study is unchanged.** It builds its own geometry, and the upstream fixes do not touch the aerodynamics.

**Conclusion.** Every conclusion stands. The aspect-ratio optimum moves by about +0.05 for all strategies alike.

---

## 2026-10-29 · Entry 19: cross-check against FLOWPanel.jl and VortexLattice.jl

**Setup.** A subagent built a standalone comparison in `/Users/prashanth/codes/wingbody-crosscheck/`, a separate git repository (commit 6d69706). It uses FLOWPanel 2.0.0 and VortexLattice 1.0.3, and this branch's TASOPT read-only, by path. Nothing from it enters TASOPT.

**The test.** `runtests_crosscheck.jl` passes 25 of 25 in about 3 minutes:

```bash
cd /Users/prashanth/codes/wingbody-crosscheck && julia --project=. runtests_crosscheck.jl
```

**Results.**
* **Bodies.** On identical triangle meshes the two codes agree to 10⁻⁷ in surface speed and 10⁻⁹ in off-body $u$. That verifies the source kernel, images, assembly and solve.
* **Production meshes.** On the production quadrilateral meshes the differences are within discretisation error (rms 0.0007–0.003, falling with refinement). The overspeed factors at TASOPT's root, break and tip differ by 0.3–0.6 %, inside the 1 % mesh change.
* **Lifting surfaces.** Against VortexLattice they agree to round-off (10⁻⁸–10⁻⁹): the TASOPT wing, wing + tail including $d\epsilon/d\alpha$ and $dC_{L_h}/dC_L$, and Prandtl–Glauert through the stretched wing. Both codes solve the same discrete problem, so this verifies implementation, not the lattice model.
* **Wing-body.** Body lift under the wing agrees to 0.25 %, and exposed circulation to 1.5 %. The afterbody does *not* agree: FLOWPanel −0.35 against +0.006, body/wing ratio 0.068 against 0.148, slender theory 0.128.
  * FLOWPanel's fuselage is closed and sheds no wake, so the root vortex runs along the body side and the afterbody returns about half the carried lift.
  * The constant-circulation carry-through keeps all of it.
  * This is the modelling question behind $f_{L_o}$'s uncertainty. It confirms the "±0.1" band of Entries 10 and 12, and it locates the cause in the afterbody/wake model, not the panel numerics.
  * A like-for-like FLOWPanel run with a body wake needs a conforming wing-fuselage mesh, which was not attempted.

**Red first.** The lifting assertions first failed at 10⁻⁴. The cause was a convention: lift goes as $\sin2\alpha/2$ here and as $\sin\alpha$ in VortexLattice. They pass at $\alpha = 10^{-4}$ rad.

**A robustness bug.** The in-house source kernel throws `DomainError` when a collocation point lies exactly on another panel's edge, because the logarithm's argument rounds to −10⁻¹⁷. Production meshes never place a point there, but the kernel should not throw. It is fixed test-first in Entry 20.

`solver_details.md` Section 9 now carries the comparison table.

---

## 2026-10-29 · Entry 20: overhead re-run on the rebased branch, and the edge fix

**Overhead.** The overhead study ran alone, but other processes outside this work (two `node` processes at about 340 % CPU, load average 5–7) slowed the machine. The baseline sizing took 89 ms against 59 ms quietly, and one component time came out negative from noise.
* The absolute times are kept separately (`overhead_*_newbase_loaded.csv`). The quiet pre-rebase CSVs remain the reference.
* The ratios agree:
  * one panel update costs 24 sizings (23 before);
  * SLSQP overhead +191 % and +75 % (trust ROM, calibrated), against +135 % and +106 %;
  * BOBYQA +772 % and +252 %, against +787 % and +221 %.
* On the rebased design the SLSQP trust-ROM run stopped at its 25-iteration limit instead of on tolerance.
* Absolute numbers should be re-measured on a quiet machine before they are quoted outside this report.

**Edge fix (red, then green).** The cross-check found that `source_quad_velocity` throws when the point lies exactly on a panel edge.
* **Red.** A new test of 32 points on the edges of two skewed quadrilaterals reproduced both failure modes: −Inf, and `DomainError` at −9.2×10⁻¹⁷.
* **Fix.** The logarithm's argument is now floored at $10^{-12}(r_i+r_j+d)$.
* **Green.** All 32 pass, all earlier tests are unchanged, and the default aircraft's eight factors are identical to six significant figures.

**Final checks on 5389dee5.**
* The full TASOPT suite passes, 7312 of 7312.
* The external cross-check was re-run against this commit (the sibling checkout was fast-forwarded to it) and passes 25 of 25 (`results/test_green_after_rebase_and_edge_fix.log` in the cross-check repository).

---

## References

Checked on 2026-10-29 by a subagent against Crossref, NTRS, archive.org and the PDFs. Notes on what was and was not verified are in Entry 8.

1. J. L. Hess and A. M. O. Smith, "Calculation of potential flow about arbitrary bodies," *Progress in Aerospace Sciences* 8, 1–138 (1967). [doi:10.1016/0376-0421(67)90003-6](https://doi.org/10.1016/0376-0421(67)90003-6)
2. J. Katz and A. Plotkin, *Low-Speed Aerodynamics*, 2nd ed., Cambridge University Press (2001). Sec. 10.4.1 (quadrilateral source), 10.4.7 (horseshoe vortex), 12.1/12.3 (lattice methods). [doi:10.1017/CBO9780511810329](https://doi.org/10.1017/CBO9780511810329)
3. J. R. Spreiter, "The aerodynamic forces on slender plane- and cruciform-wing and body combinations," NACA Report 962 (1950). [NTRS 19930092025](https://ntrs.nasa.gov/citations/19930092025)
4. B. Göthert, "Plane and three-dimensional flow at high subsonic speeds (extension of the Prandtl rule)," NACA TM 1105 (1946). [NTRS 20050010179](https://ntrs.nasa.gov/citations/20050010179)
5. W. C. Pitts, J. N. Nielsen and G. E. Kaattari, "Lift and center of pressure of wing-body-tail combinations at subsonic, transonic, and supersonic speeds," NACA Report 1307 (1957; printed 1959). [NTRS 19930091008](https://ntrs.nasa.gov/citations/19930091008)
6. R. J. Margason and J. E. Lamar, "Vortex-lattice FORTRAN program for estimating subsonic aerodynamic characteristics of complex planforms," NASA TN D-6142 (1971). [NTRS 19710007949](https://ntrs.nasa.gov/citations/19710007949)
7. H. B. Helmbold, "Der unverwundene Ellipsenflügel als tragende Fläche," *Jahrbuch 1942 der deutschen Luftfahrtforschung* (1942). Original not checked; the formula is as quoted in J. M. DeVoria and K. Mohseni, *Proc. R. Soc. A* 473, 20160760 (2017), Eq. 4.22. [doi:10.1098/rspa.2016.0760](https://doi.org/10.1098/rspa.2016.0760)
8. M. M. Munk, "The aerodynamic forces on airship hulls," NACA Report 184 (1924), Eq. 19. [NTRS 19930091249](https://ntrs.nasa.gov/citations/19930091249)
9. H. Lamb, *Hydrodynamics*, 6th ed., Cambridge University Press (1932), Art. 114 (prolate-spheroid potentials and apparent masses). [archive.org](https://archive.org/details/dli.ernet.3284)
10. J. C. Vassberg, M. A. DeHaan, S. M. Rivers and R. A. Wahls, "Development of a Common Research Model for applied CFD validation studies," AIAA Paper 2008-6919 (2008). [NTRS 20080034653](https://ntrs.nasa.gov/citations/20080034653)
11. M. B. Rivers and A. Dittberner, "Experimental investigation of the NASA Common Research Model (Invited)," AIAA Paper 2010-4218 (2010). NTF Test 197: WB, WBT0 and WBT±2. [NTRS 20100025544](https://ntrs.nasa.gov/citations/20100025544)
12. N. M. Alexandrov, J. E. Dennis Jr., R. M. Lewis and V. Torczon, "A trust-region framework for managing the use of approximation models in optimization," *Structural Optimization* 15, 16–23 (1998). [doi:10.1007/BF01197433](https://doi.org/10.1007/BF01197433)
13. M. Drela, "TASOPT 2.00: Transport Aircraft System OPTimization, technical description," Appendix A of E. M. Greitzer et al., "N+3 aircraft concept designs and trade studies, final report," NASA/CR-2010-216794/VOL2 (2010). [NTRS 20100042398](https://ntrs.nasa.gov/citations/20100042398)
14. H. Multhopp, "Aerodynamics of the fuselage," NACA TM 1036 (1942). [NTRS 20000004246](https://ntrs.nasa.gov/citations/20000004246)
15. D. E. Hoak, R. D. Finck et al., *USAF Stability and Control DATCOM*, rev. 1978, Sec. 4.4.1. [archive.org DTIC ADB072483](https://archive.org/details/DTIC_ADB072483)
