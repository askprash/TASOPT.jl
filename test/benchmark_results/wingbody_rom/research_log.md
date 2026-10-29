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
  * In-plane influence: the edge-logarithm terms of [2, §10.4].
* **Wing and tail.** Planar horseshoe vortex lattice: bound vortex at the panel quarter-chord, control point at three-quarter chord, and flat trailing legs to $x=+\infty$ [2, 6].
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
| Prolate spheroid, fineness 10, equator overspeed | $u_{max} = 2/(2-\alpha_0)$ [3, 5] | 0.02051 vs 0.02071 (60×12), 0.02075 (120×16) | 2 % |
| Same at $M=0.8$ (Goethert) | analytic on the stretched spheroid, divided by $\beta^2$ | 0.02492 / 0.02535 vs 0.02544 | 3 % |
| Spheroid Munk moment at 4° | $M/q = \mathcal V (k_2-k_1)\sin 2\alpha$ [3] | within 3 % | 3 % |
| Elliptic wing, AR 8 | Helmbold $C_{L_\alpha} = 2\pi A/(2+\sqrt{A^2+4})$ [7] | 4.83 (2 % below Helmbold, converged in both directions); span efficiency 1.009 (60×12) | 3 % |
| Prandtl-Glauert identity | $C_L(M)$ = incompressible $C_L$ of the stretched wing ÷ β | equal to $10^{-8}$ | $10^{-8}$ |
| Slender wing-body, τ = R/s = 0.3, AR 0.2 | Pitts–Nielsen–Kaattari [5]: $K_{W(B)} = 1.253$, $K_{W(B)}+K_{B(W)} = (1+\tau)^2 = 1.690$ | $K_{W(B)} = 1.251$; sum 1.728–1.774 depending on chordwise resolution | 1 %, 5 % |

**Red runs that taught something.**
1. **Solid-angle sign.** My first source kernel had the solid-angle sign reversed. The point-source far-field test caught it: the normal velocity had the right magnitude and the wrong sign.
2. **Two failures were test errors, not solver errors.**
   * The sphere check used an unnormalised centroid angle.
   * The spheroid check evaluated an off-body point one-ten-thousandth of a radius from the surface. A first-order panel method is not accurate within about one panel size of the surface.
   * Both tests now compare surface (centroid) velocities.
3. **The wing-body carry-through needed a real choice.** I first compared the far-field lift behind a closed afterbody with Spreiter's slender result [3] and got 0.960 against 0.918. That comparison was wrong: slender theory gives the near-field lift up to the trailing-edge station. The correct comparison uses the interference factors $K_{W(B)}$ and $K_{B(W)}$ of [5]:
   * **Constant-Γ carry-through:** $K_{W(B)}$ agrees to 0.1 %. $K_{B(W)}$ is 9–20 % high (0.476–0.52 against 0.437).
   * **Tangency-condition carry-through:** worse on both.
   * **Near field against far field:** they differ by 4–5 % in total lift for this extreme case, with the body radius 30 % of the semispan. For a transport (τ ≈ 0.1) this should be smaller. That is checked in Entry 6.
   * **Decision:** use constant-Γ carry-through and near-field forces as the primary result, and report the far-field split as an uncertainty band on $f_{L_o}$.

**Next.** Build the TASOPT geometry (fuselage profile, wing and tail planforms), extract the factors, and measure solve time.

---

## References

1. J. L. Hess and A. M. O. Smith, "Calculation of potential flow about arbitrary bodies," *Progress in Aerospace Sciences* 8, 1–138 (1967).
2. J. Katz and A. Plotkin, *Low-Speed Aerodynamics*, 2nd ed., Cambridge University Press (2001).
3. J. R. Spreiter, "The aerodynamic forces on slender plane- and cruciform-wing and body combinations," NACA Report 962 (1950).
4. B. H. Göthert, "Plane and three-dimensional flow at high subsonic speeds," NACA TM 1105 (1946).
5. W. C. Pitts, J. N. Nielsen and G. E. Kaattari, "Lift and center of pressure of wing-body-tail combinations at subsonic, transonic, and supersonic speeds," NACA Report 1307 (1957).
6. R. J. Margason and J. E. Lamar, "Vortex-lattice FORTRAN program for estimating subsonic aerodynamic characteristics of complex planforms," NASA TN D-6142 (1971).
7. H. B. Helmbold, "Der unverwundene Ellipsenflügel als tragende Fläche," *Jahrbuch 1942 der Deutschen Luftfahrtforschung*, I113–I116 (1942).
