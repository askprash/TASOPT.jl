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
  * TASOPT 3.0's plan to compute them is therefore a modelling-consistency gain, not a fuel-burn one, for this aircraft.
* **Priority for the prototype:** overspeed first, then $d\epsilon/d\alpha$ and $f_{L_o}$, then $C_{MV_{f1}}$.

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

*Figure 3.* Default aircraft at start of cruise ($M$ 0.80, $C_L$ 0.57). The panel spanload with the fitted twist (wing incidence 8.8°, break −2.9°, tip −6.7°, relative to the fuselage axis) follows TASOPT's trapezoid out to $\eta\approx0.85$. It then rolls off to zero, which TASOPT models with $f_{L_t}$.

| Factor | TASOPT default | Panel (default aircraft) | Comment |
|---|---:|---:|---|
| $f_{du,o}$ | 0.018 | **0.0093** | about half the default |
| $f_{du,s}$ | 0.014 | **0.0083** | |
| $f_{du,t}$ | 0.0045 | 0.0048 | |
| $f_{L_o}$ | −0.30 | **−0.18** | the body carries 9.3 % of the wing-body lift |
| $f_{L_t}$ | −0.05 | **−0.39** | tip rolloff over the last 10–15 % of span; mesh-sensitive (±10 %) |
| $dC_{L_h}/dC_L$ | 0.342 | **0.489** | |
| equivalent $d\epsilon/d\alpha$ | 0.60 | **0.43** | physical downwash gradient 0.37 |
| $C_{MV_{f1}}$ | 67.7 m³ | **53.6 m³** | |
| $C_{L_{M_f0}}$ | 0.185 | 1.18 | depends on the assumed wing incidence; no fuel-burn effect (Entry 3) |

**Mesh convergence.** Four levels from 536 to 3644 unknowns ([`factor_convergence.csv`](factor_convergence.csv)). From the default mesh (1032 unknowns) to the finest:
* overspeeds move < 1 %, $dC_{L_h}/dC_L$ 0.4 %, $C_{MV_{f1}}$ 2 % and $f_{L_o}$ 2 %;
* $f_{L_t}$ moves 10 %. It is set by the tip resolution.

![Convergence](figs/fig_convergence.png)

*Figure 4.* Factor change against mesh size, relative to the finest mesh. The top axis is the wall time for all factors on one core. The first level's time includes compilation.

**Cost.** The default mesh takes **2.6–2.7 s for all factors** on one core: four assemblies (WB, WBT, BT, B) plus one body-alone solve. The WB assembly alone takes 0.6 s. For comparison, a warm `size_aircraft!` takes 0.06 s. So one panel evaluation costs about 40 warm sizings. That is inside the "< 100×" budget per sizing pass, but not per sizing iteration.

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
| $C_{MV_{f1}}$ (m³) | – | 211.5 | **211.7** |
| WB $C_{L_\alpha}$ (/deg, on $S_\mathrm{ref}$) | 0.1451 | – | 0.1135 (−22 %) |
| $\partial C_M/\partial i_h$ (/deg) | −0.0599 | – | −0.0685 (+14 %) |
| tail $\Delta(dC_M/dC_L)$ | −0.150 | −0.261 | −0.316 |
| implied $d\epsilon/d\alpha$ | **0.64** | 0.60 (input) | 0.43 (0.37–0.43 for tail height ±1 m) |
| WB $dC_M/dC_L$ | −0.138 | +0.139 | −0.009 |

**What this says.**
1. **The fuselage moment slope is right.** The panel $C_{MV_{f1}}$ for the CRM equals TASOPT's wide-body input to 0.1 %. That input was presumably set by an offline 3-D panel analysis (see the comment at `size_aircraft.jl:425-428`). This is an independent check that the body-moment physics and the bookkeeping (moment about the root quarter-chord, tail excluded) are what TASOPT expects.
2. **The overspeed defaults are about twice the potential-flow value at the root and break.** This holds on both aircraft. Using panel overspeeds would move TASOPT's drag rise *later*, not earlier. So the CRM finding (drag rise 0.035 Mach late) is **not** explained by $f_{du}$. It must come from the sweep model or the section data.
3. **Linear theory fails at M 0.85 where the wing is transonic.**
   * The measured WB lift slope is 28 % above the Prandtl–Glauert panel value. The panel agrees with the Helmbold–Prandtl–Glauert estimate (≈0.11/deg), so this is physics the model leaves out, not a numerical error. Supercritical lift augmentation and aeroelastic effects are both outside the model.
   * Downwash scales with the wing lift slope, so the linear panel underpredicts the downwash gradient (0.43 against 0.64) and doubles the tail's stabilising contribution.
   * TASOPT's hand-set $d\epsilon/d\alpha = 0.60$ is closer to the data. For the tail terms, the panel model is **not** an improvement at transonic cruise unless its wing lift slope is corrected.
4. **WB $dC_M/dC_L$ is not a clean test.** The NTF value includes uncorrected sting interference [11] and wing aeroelastic washout. Both models put the WB aerodynamic centre ahead of the measured one, the panel by 0.13 $c_\mathrm{ref}$ and TASOPT by 0.28 $c_\mathrm{ref}$.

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

## References

Checked on 2026-10-29 by a subagent against Crossref, NTRS, archive.org and the PDFs. Notes on what was and was not verified are in Entry 8.

1. J. L. Hess and A. M. O. Smith, "Calculation of potential flow about arbitrary bodies," *Progress in Aerospace Sciences* 8, 1–138 (1967). [doi:10.1016/0376-0421(67)90003-6](https://doi.org/10.1016/0376-0421(67)90003-6)
2. J. Katz and A. Plotkin, *Low-Speed Aerodynamics*, 2nd ed., Cambridge University Press (2001). Sec. 10.4.1 (quadrilateral source), 10.4.7 (horseshoe vortex), 12.1/12.3 (lattice methods). [doi:10.1017/CBO9780511810329](https://doi.org/10.1017/CBO9780511810329)
3. J. R. Spreiter, "The aerodynamic forces on slender plane- and cruciform-wing and body combinations," NACA Report 962 (1950). [NTRS 19930092025](https://ntrs.nasa.gov/citations/19930092025)
4. B. Göthert, "Plane and three-dimensional flow at high subsonic speeds (extension of the Prandtl rule)," NACA TM 1105 (1946). [NTRS 20050010179](https://ntrs.nasa.gov/citations/20050010179)
5. W. C. Pitts, J. N. Nielsen and G. E. Kaattari, "Lift and center of pressure of wing-body-tail combinations at subsonic, transonic, and supersonic speeds," NACA Report 1307 (1957; printed 1959). [NTRS 19930091008](https://ntrs.nasa.gov/citations/19930091008)
6. R. J. Margason and J. E. Lamar, "Vortex-lattice FORTRAN program for estimating subsonic aerodynamic characteristics of complex planforms," NASA TN D-6142 (1971). [NTRS 19710007949](https://ntrs.nasa.gov/citations/19710007949)
7. H. B. Helmbold, "Der unverwundene Ellipsenflügel als tragende Fläche," *Jahrbuch 1942 der deutschen Luftfahrtforschung* (1942). Original not checked; the formula is as quoted in J. M. DeVoria and K. Mohseni, *Proc. R. Soc. A* 473, 20160760 (2017), Eq. 4.22. [doi:10.1098/rspa.2016.0760](https://doi.org/10.1098/rspa.2016.0760)
8. M. M. Munk, "The aerodynamic forces on airship hulls," NACA Report 184 (1924), Eq. 18. [NTRS 19930091249](https://ntrs.nasa.gov/citations/19930091249)
9. H. Lamb, *Hydrodynamics*, 6th ed., Cambridge University Press (1932), Art. 114 (prolate-spheroid potentials and apparent masses). [archive.org](https://archive.org/details/dli.ernet.3284)
10. J. C. Vassberg, M. A. DeHaan, S. M. Rivers and R. A. Wahls, "Development of a Common Research Model for applied CFD validation studies," AIAA Paper 2008-6919 (2008). [NTRS 20080034653](https://ntrs.nasa.gov/citations/20080034653)
11. M. B. Rivers and A. Dittberner, "Experimental investigation of the NASA Common Research Model (Invited)," AIAA Paper 2010-4218 (2010). NTF Test 197: WB, WBT0 and WBT±2. [NTRS 20100025544](https://ntrs.nasa.gov/citations/20100025544)
12. N. M. Alexandrov, J. E. Dennis Jr., R. M. Lewis and V. Torczon, "A trust-region framework for managing the use of approximation models in optimization," *Structural Optimization* 15, 16–23 (1998). [doi:10.1007/BF01197433](https://doi.org/10.1007/BF01197433)
13. M. Drela, "TASOPT 2.00: Transport Aircraft System OPTimization, technical description," Appendix A of E. M. Greitzer et al., "N+3 aircraft concept designs and trade studies, final report," NASA/CR-2010-216794/VOL2 (2010). [NTRS 20100042398](https://ntrs.nasa.gov/citations/20100042398)
14. H. Multhopp, "Aerodynamics of the fuselage," NACA TM 1036 (1942). [NTRS 20000004246](https://ntrs.nasa.gov/citations/20000004246)
15. D. E. Hoak, R. D. Finck et al., *USAF Stability and Control DATCOM*, rev. 1978, Sec. 4.4.1. [archive.org DTIC ADB072483](https://archive.org/details/DTIC_ADB072483)
