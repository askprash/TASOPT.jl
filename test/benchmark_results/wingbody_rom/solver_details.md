# The wing-body potential-flow solver and its reduced-order model: theory, derivations and evidence

This document describes the solver in `src/aero/panel3d.jl`, its coupling to TASOPT in `src/aero/wingbody_factors.jl`, and the reduced-order model (ROM) in `src/sizing/wingbody_rom.jl`. For each part it gives:
* the equations that are solved;
* how the discrete formulas follow from them;
* the evidence that the code implements them correctly.

Equation numbers are local to this document. References are listed at the end. The research log ([`research_log.md`](research_log.md)) records how the code reached its present form.

**Contents**

1. Problem statement
2. Compressibility: the Goethert transformation
3. Integral representation
4. Body elements: the constant-source quadrilateral
5. Lifting-surface elements: the horseshoe vortex lattice
6. Wing-body coupling: carry-through and symmetry
7. The linear system
8. Forces and moments
9. Evidence that the solver is right
10. Coupling to TASOPT: geometry and factor definitions
11. The reduced-order model
12. Known limitations

**Notation.**
* Coordinates: $x$ points aft, $y$ to starboard, $z$ up.
* The axial component of the freestream is taken as 1, and density $\rho$ as 1. The onset velocity is then $(1,0,\tan\alpha)$; in the stretched frame it is $(1,0,\beta\tan\alpha)$.
* Pressures and Kutta–Joukowski forces are normalised by $\tfrac12|\mathbf V'_\infty|^2 = \tfrac12(1+\beta^2\tan^2\alpha)$. This differs from $q_\infty$ by a term of order $\beta^2\alpha^2$, which is neglected.
* Forces and moments are quoted divided by $q_\infty$ (units of m² and m³).
* Primed quantities belong to the stretched, incompressible problem of Section 2.
* $\beta = \sqrt{1-M_\infty^2}$.

---

## 1. Problem statement

The flow about the fuselage, wing and horizontal tail at cruise is modelled as steady, inviscid, irrotational and subsonic. Write the velocity as $V_\infty(\hat{\mathbf x}\cos\alpha + \hat{\mathbf z}\sin\alpha) + \nabla\phi$. For small perturbations, the perturbation potential $\phi$ obeys the linearised compressible potential equation [2, Sec. 4.8, Eq. 4.73; 16; 17, Secs. 8.5–8.6]
$$
\beta^2\,\phi_{xx} + \phi_{yy} + \phi_{zz} = 0 . \tag{1.1}
$$
It has four conditions attached:
1. **Flow tangency** on the body surface $S_B$ and on the lifting surfaces $S_W$:
$$(\mathbf V_\infty + \nabla\phi)\cdot\mathbf n = 0 .$$
2. **The Kutta condition** at every trailing edge: the flow leaves the trailing edge smoothly, and the circulation shed into the wake equals the bound circulation there.
3. **Decay**: $\nabla\phi \to 0$ far upstream and far to the side.
4. **Force-free wake**: the wake carries no load. Here it is taken flat and aligned with $+x$ (Section 5.3).

The singularity strengths are linear in $\tan\alpha$ and in the wing incidences. Two kinds of load are not linear:
* body pressures, which keep the quadratic velocity terms (Section 8.1);
* the near-field Kutta–Joukowski lattice loads, which use the full local velocity (Section 8.2) and are therefore quadratic in $\Gamma$.

On the elliptic-wing test, doubling $\alpha$ from 2° changes the near-field lift by $-0.49$ % relative to linear. The far-field lift changes by $+0.24$ %, the $\tan$ effect.

## 2. Compressibility: the Goethert transformation

**The transformation.** Stretch the axial coordinate and rescale the potential:
$$
x' = \frac{x}{\beta},\qquad y' = y,\qquad z' = z,\qquad \phi(x,y,z) = \frac{1}{\beta}\,\phi'(x',y',z'). \tag{2.1}
$$
Since $\partial_x = \beta^{-1}\partial_{x'}$, we get $\beta^2\phi_{xx} = \beta^{-1}\phi'_{x'x'}$, while $\phi_{yy} = \beta^{-1}\phi'_{y'y'}$ and $\phi_{zz} = \beta^{-1}\phi'_{z'z'}$. So (1.1) becomes Laplace's equation for $\phi'$:
$$
\phi'_{x'x'} + \phi'_{y'y'} + \phi'_{z'z'} = 0 . \tag{2.2}
$$
The compressible flow about a configuration is therefore an incompressible flow about the configuration stretched by $1/\beta$ in $x$. This is Goethert's rule [4]. Goethert writes the equivalent form $\beta y_c = y_{ic}$, $\beta z_c = z_{ic}$; the two differ only by a uniform scaling.

**Perturbation velocities.** Differentiating (2.1),
$$
u = \phi_x = \frac{u'}{\beta^2},\qquad v = \frac{v'}{\beta},\qquad w = \frac{w'}{\beta}. \tag{2.3}
$$

**Onset flow and incidence.** Take a thin surface $z = h(x,y)$ with local incidence $\theta$. The linearised tangency condition is $w = V_\infty(h_x - \alpha)$.
* In the stretched frame the surface is $z' = h(\beta x', y')$, so its slope is $h'_{x'} = \beta h_x$.
* With $V'_\infty = 1$ there, tangency reads $w' = h'_{x'} - \alpha'$.
* Using (2.3), $w = w'/\beta = h_x - \alpha'/\beta$, which reproduces the physical condition if
$$
\alpha' = \beta\alpha ,\qquad \theta' = \beta\theta . \tag{2.4}
$$

The code therefore solves the stretched problem with onset $\mathbf V'_\infty = (1,\,0,\,\beta\tan\alpha)$ and lattice incidences $\beta\theta$ (`rhs` in `panel3d.jl`).

**Circulation.** Circulation is a jump in potential, so $\Gamma = \Gamma'/\beta$.

**Forces and moments.** Goethert's pressure rule is the linearised one: $C_p = -2u/V_\infty = C_p'/\beta^2$. To map forces, use oriented surface elements. The components of $\mathbf n\,dA$ are the projected areas $(dy\,dz,\ dz\,dx,\ dx\,dy)$. Under (2.1) the first is unchanged and the other two gain a factor $\beta$:
$$
\mathbf n\,dA = \bigl(n'_x\,dA',\ \beta\,n'_y\,dA',\ \beta\,n'_z\,dA'\bigr). \tag{2.5}
$$
With $\mathbf F/q_\infty = -\int C_p\,\mathbf n\,dA$:
$$
\frac{F_x}{q_\infty} = \frac{1}{\beta^2}\frac{F'_x}{q'_\infty},\qquad
\frac{F_z}{q_\infty} = \frac{1}{\beta}\frac{F'_z}{q'_\infty},\qquad
\frac{M_y}{q_\infty} = \sum \frac{z\,dF'_x}{\beta^2\,q'_\infty} - \sum (x' - x'_r)\frac{dF'_z}{q'_\infty}. \tag{2.6}
$$
* The moment uses $M_y = \int [z\,dF_x - (x-x_r)\,dF_z]$, positive nose-up with $x$ aft.
* The arm $x - x_r = \beta(x'-x'_r)$ cancels the $1/\beta$ on $F_z$, so the dominant term of the pitching moment is invariant.
* Two checks: in two dimensions (2.4) and (2.6) give $c_l = 2\pi\alpha/\beta$; for a lifting surface they reproduce the Prandtl–Glauert lift-curve slope (Section 9).

*Approximations.* All of the above is first-order theory. Two choices in the code differ from it at second order:
* tangency on the body is imposed exactly in the stretched frame;
* body pressures use the exact incompressible Bernoulli equation in that frame before the $1/\beta^2$ scaling (Section 8.1).

These choices are what make the Munk moment of a body come out right (Section 9). Three more second-order differences:
* the Kutta–Joukowski loads use the stretched-frame axial velocity $1+u'$ rather than $1+u'/\beta^2$;
* the onset and the right-hand side carry $\tan\alpha$ rather than $\alpha$;
* the normalisation by $|\mathbf V'_\infty|^2$ noted above.

## 3. Integral representation

Green's third identity [1, 2] lets a harmonic $\phi'$ outside closed surfaces be written as surface distributions of sources $\sigma$ and doublets $\mu$, plus a doublet sheet on each wake.
* **Non-lifting body.** Sources alone, with strengths fixed by the tangency condition, are a complete representation [1]. This is the Hess–Smith method.
* **Lifting surfaces.** A thin surface of zero thickness is represented by a vortex (doublet) sheet on its mean surface. Its strength is set by tangency at control points, and the Kutta condition sets the wake strength [2, 6].
* **This solver** combines the two: sources on the fuselage surface, and a vortex lattice on the planar mean surfaces of the wing and tail. The lattice is continued through the fuselage interior to the plane of symmetry (Section 6).

## 4. Body elements: the constant-source quadrilateral

**Potential.** Take a planar panel $S$ with unit outward normal $\mathbf n$, vertices $\mathbf v_1..\mathbf v_4$ ordered counter-clockwise about $\mathbf n$, and uniform source strength $\sigma$. Its potential and velocity at a field point $\mathbf P$ are
$$
\phi(\mathbf P) = -\frac{\sigma}{4\pi}\int_S \frac{dA_Q}{R},\qquad R = |\mathbf P-\mathbf Q|,\qquad
\mathbf V = \nabla_P\phi = -\frac{\sigma}{4\pi}\int_S \nabla_P\frac{1}{R}\,dA_Q . \tag{4.1}
$$

**Normal component.** Let $h = (\mathbf P-\mathbf Q)\cdot\mathbf n$, the height of $\mathbf P$ above the panel plane. Then $\partial_{P,n}(1/R) = -h/R^3$, and
$$
V_n = \frac{\sigma}{4\pi}\int_S \frac{h}{R^3}\,dA = \frac{\sigma}{4\pi}\,\Omega(\mathbf P), \tag{4.2}
$$
where $\Omega$ is the solid angle the panel subtends at $\mathbf P$. It is positive on the side $\mathbf n$ points to. The code splits the quadrilateral into the triangles $(1,2,3)$ and $(1,3,4)$. For each triangle it uses the formula of Van Oosterom and Strackee [18], with $\mathbf a_k = \mathbf P - \mathbf v_k$:
$$
\tan\frac{\Omega_\triangle}{2} = \frac{\mathbf a_1\cdot(\mathbf a_2\times\mathbf a_3)}{a_1a_2a_3 + (\mathbf a_1\cdot\mathbf a_2)\,a_3 + (\mathbf a_1\cdot\mathbf a_3)\,a_2 + (\mathbf a_2\cdot\mathbf a_3)\,a_1} . \tag{4.3}
$$
It is evaluated with the two-argument arctangent, so it holds on both sides of the panel and is exact for any position of $\mathbf P$. Note the sign convention: [18] uses vectors from the field point to the vertices ($\mathbf v_k-\mathbf P$), which flips the sign of the numerator. With $\mathbf a_k = \mathbf P-\mathbf v_k$ as here, $\Omega>0$ on the side $\mathbf n$ points to (checked: $V_n = \pm\sigma/2$ just above and below a panel).
* As $\mathbf P$ approaches the panel from the outside, $\Omega \to 2\pi$ and $V_n \to \sigma/2$. That limit is used directly for a panel's influence on its own centroid (`self = true`).

**Tangential components.** $\nabla_P(1/R) = -\nabla_Q(1/R)$. The in-plane gradient theorem $\int_S\nabla_\parallel f\,dA = \oint_{\partial S} f\,\boldsymbol\nu\,ds$, with $\boldsymbol\nu$ the outward in-plane edge normal, then gives
$$
\mathbf V_\parallel = \frac{\sigma}{4\pi}\oint_{\partial S}\frac{\boldsymbol\nu}{R}\,ds
= \frac{\sigma}{4\pi}\sum_{k=1}^{4}\frac{\mathbf n\times\mathbf e_k}{d_k}\,\ln\frac{r_k + r_{k+1} - d_k}{r_k + r_{k+1} + d_k}, \tag{4.4}
$$
* $\mathbf e_k = \mathbf v_{k+1}-\mathbf v_k$, $d_k = |\mathbf e_k|$ and $r_k = |\mathbf P-\mathbf v_k|$.
* $\boldsymbol\nu_k = \mathbf e_k\times\mathbf n/d_k$ for counter-clockwise vertices.
* The edge integral is $\int ds/R = \ln[(r_k+r_{k+1}+d_k)/(r_k+r_{k+1}-d_k)]$.

Equation (4.4) is the vector form of [2, Sec. 10.4.1, Eqs. 10.95–10.96].

A reader comparing line by line will see a sign flip, because the printed signs there correspond to the opposite (clockwise) vertex order. The form above, for counter-clockwise vertices, was checked against brute-force numerical integration of (4.1) by the citation check: $u = 0.012513$ from both for a unit square at $\mathbf P = (5, 0.3, 0.7)$. The normal component is given in [2] with arctangents rather than as a solid angle. Edges of zero length, at the closed nose and tail of the fuselage, are skipped.

**Regularisation on an edge.** On an edge itself, $r_k+r_{k+1} = d_k$ and the in-plane velocity is logarithmically singular. The logarithm's argument is therefore floored at $10^{-12}(r_k+r_{k+1}+d_k)$, which also stops round-off from making it negative. Production meshes never place a collocation point on another panel's edge, so this changes no result; a test checks that the kernel stays finite there.

**The mesh.** The fuselage mesh is a surface of revolution with a non-circular section (Section 10.1), in the half space $y \ge 0$. Each panel's normal is computed as
$$\mathbf n = \frac{(\mathbf v_3-\mathbf v_1)\times(\mathbf v_4-\mathbf v_2)}{|\cdots|}.$$
Its area is half the magnitude of that cross product. Its centroid, used as the collocation point, is the area-weighted mean of the centroids of its two triangles.

## 5. Lifting-surface elements: the horseshoe vortex lattice

### 5.1 Vortex segments

**Finite segment.** A straight vortex segment from $\mathbf A$ to $\mathbf B$ with unit circulation induces, by the Biot–Savart law [2, Sec. 2.12, Eq. 2.72; Sec. 10.4.5, Eq. 10.115],
$$
\mathbf V = \frac{1}{4\pi}\,\frac{\mathbf r_1\times\mathbf r_2}{|\mathbf r_1\times\mathbf r_2|^2}\;\mathbf r_0\cdot\Bigl(\frac{\mathbf r_1}{r_1} - \frac{\mathbf r_2}{r_2}\Bigr),\qquad
\mathbf r_1 = \mathbf P-\mathbf A,\ \mathbf r_2 = \mathbf P-\mathbf B,\ \mathbf r_0 = \mathbf B-\mathbf A . \tag{5.1}
$$
The code returns zero when $|\mathbf r_1\times\mathbf r_2|^2 < 10^{-12}\,r_0^4$, that is, on the segment's own line. That removes a segment's self-influence at its own midpoint.

**Semi-infinite segment.** Put $\mathbf B = \mathbf A + \ell\hat{\mathbf d}$ and $\mathbf r = \mathbf P - \mathbf A$, and let $\ell\to\infty$. Then $\mathbf r_1\times\mathbf r_2 = \ell\,\hat{\mathbf d}\times\mathbf r$ and $\mathbf r_2/r_2 \to -\hat{\mathbf d}$, so
$$
\mathbf V = \frac{1}{4\pi}\,\frac{\hat{\mathbf d}\times\mathbf r}{|\hat{\mathbf d}\times\mathbf r|^2}\Bigl(1 + \frac{\hat{\mathbf d}\cdot\mathbf r}{r}\Bigr). \tag{5.2}
$$

### 5.2 The lattice

**Layout.** Each lifting surface is a set of spanwise strips with straight leading and trailing edges. Each strip is divided into $n_c$ equal chordwise panels. Panel $i$ of strip $j$ (chord fraction $f_0 = (i-1)/n_c$, width $\Delta f = 1/n_c$) carries a horseshoe vortex of circulation $\Gamma_{ij}$:
* **bound segment** along the panel's quarter-chord line, from $\mathbf A$ at $(f_0+\Delta f/4,\ y_j)$ to $\mathbf B$ at $(f_0+\Delta f/4,\ y_{j+1})$;
* **trailing legs** along the strip edges to the trailing edge $\mathbf T_A$, $\mathbf T_B$, then semi-infinite in $+x$. The circuit is $\infty\to\mathbf T_A\to\mathbf A\to\mathbf B\to\mathbf T_B\to\infty$;
* **control point** at the panel's three-quarter-chord point, on the strip's mid-span.

**Why this placement.** The quarter/three-quarter rule makes a single vortex reproduce the thin-airfoil lift of a flat plate exactly [2, Sec. 5.5, Eqs. 5.98–5.99]. The three-dimensional horseshoe lattice built on it is [2, Sec. 12.1; 6]. For a flat plate of chord $c$, a vortex $\Gamma$ at $c/4$ induces downwash $\Gamma/(\pi c)$ at $3c/4$. Tangency then requires $\Gamma = \pi c V_\infty\alpha$, which is the exact thin-airfoil circulation. The rule also enforces the Kutta condition without imposing it explicitly. It is exact for flat-plate lift, not for cambered sections or for the chordwise load distribution.

**Lift sign.** The bound segment runs in $+y$, so the Kutta–Joukowski force $\rho\Gamma\,\mathbf V\times\mathbf l$ is in $+z$ for $\Gamma>0$.

### 5.3 The wake

The trailing legs leave the trailing edge in $+x$ and stay in the plane of the surface. This is the classical fixed planar wake of linear lattice theory [6]. It ignores wake displacement and roll-up, which matter for a tail close to the wake (Section 12).

## 6. Wing-body coupling: carry-through and symmetry

### 6.1 Carry-through

The lattice continues from the body side to the symmetry plane. The strips with mid-span inside the body, $y < y_j$, form the *carry-through*. Two closures are implemented:
* **Constant circulation (`carry = :constant`, default).** Each carry-through panel takes the circulation of the corresponding panel of the first exposed strip: $\Gamma_{i,\mathrm{carry}} = \Gamma_{i,\mathrm{junction}}$. The trailing legs of neighbouring strips then cancel exactly, so no vorticity is shed inside the body. Exactness requires the carry-through strips to share the junction strip's chord and leading edge, which holds when $y_j \le b_o/2$ (true for both aircraft studied). If the junction lay beyond the constant-chord centre section, the legs would follow different tapered edges and cancel only approximately. The carry-through panels have no control points. In the far wake the circulation is constant across $|y|<y_j$.
* **Tangency (`carry = :tangency`).** The carry-through panels are free unknowns with control points inside the body.

The constant closure reproduces the slender-body interference factor $K_{W(B)}$ to 0.1 % (Section 9). It overpredicts the body's carry-over lift $K_{B(W)}$ by 9–20 %. The tangency closure is worse on both counts.

### 6.2 Symmetry

Only $y \ge 0$ is panelled. For symmetric flight, every element has an image under $\mathcal R(x,y,z) = (x,-y,z)$:
* **Sources.** A source image has the same strength. Its vertices are listed in reverse order, $\mathcal R\mathbf v_4..\mathcal R\mathbf v_1$, so they stay counter-clockwise about the reflected normal $\mathcal R\mathbf n$.
* **Vortices.** Reflection reverses a vortex's sense of rotation. The image of a horseshoe with endpoints $\mathcal R\mathbf A$, $\mathcal R\mathbf B$, $\mathcal R\mathbf T_A$, $\mathcal R\mathbf T_B$, traversed in the same order, therefore carries $-\Gamma$. The port-wing bound vortex then also runs in $+y$, as symmetric lift requires.

## 7. The linear system

**Unknowns.** $\mathbf x = (\sigma_1..\sigma_{N_b},\ \Gamma_1..\Gamma_{N_\ell})$, where the $\Gamma$ are the free (non-carry-through) lattice panels. Each element's influence, with its image, is summed into the column of its unknown; a carry-through panel adds to the column of its junction panel.

**Equations.** One per body panel $i$ and one per free lattice panel $k$:
$$
\mathbf n'_i\cdot\Bigl(\mathbf V'_\infty + \sum_j \mathbf V'_{ij}\,x_j\Bigr) = 0,\qquad
\hat{\mathbf z}\cdot\sum_j \mathbf V'_{kj}\,x_j = -\beta\tan\alpha - \beta\,\theta_k . \tag{7.1}
$$
* **Body rows** impose exact tangency on the stretched body.
* **Lattice rows** impose linearised tangency on the planar mean surface, with the incidence $\theta_k$ of strip $k$ entering the right-hand side through (2.4). It is kept linear in $\theta$ (not $\tan\theta$), so that solutions for separate incidence modes superpose exactly. That linearity is tested (Section 9).

**Solution.** The dense matrix is factorised once by LU. Each flight condition, twist mode or angle of attack is one more right-hand side.

**Precomputed velocities.** The velocity matrices at the body centroids, $\mathsf V^{B}\in\mathbb R^{3\times N_b\times N}$, and at the bound-vortex midpoints, $\mathsf V^{M}$, are stored. Forces then cost $O(N^2)$ per solution.

**Types.** All routines are generic in the number type. A ForwardDiff test confirms that dual numbers propagate exactly through mesh generation, assembly, LU, solve and off-body velocity. The factor extraction of Section 10 (KKT solve, rescaling loop) is written generically but has not been tested with dual numbers.

## 8. Forces and moments

### 8.1 Body pressure forces

The stretched-frame velocity at body centroid $i$ is $\mathbf V'_i = \mathbf V'_\infty + \sum_j\mathsf V^B_{ij}x_j$. Pressure uses the exact incompressible Bernoulli equation in that frame, followed by (2.6):
$$
C'_{p,i} = 1 - \frac{|\mathbf V'_i|^2}{|\mathbf V'_\infty|^2},\qquad
\frac{\mathbf F'}{q'_\infty} = -\sum_i C'_{p,i}\,A'_i\,\mathbf n'_i,\qquad
\frac{L_B}{q_\infty} = \frac{2}{\beta}\frac{F'_z}{q'_\infty}. \tag{8.1}
$$
The factor 2 accounts for the image half. The pitching moment follows (2.6). Keeping the quadratic velocity terms is what produces the Munk moment of a closed body at incidence [8], which is checked against the exact spheroid result (Section 9).

### 8.2 Lattice loads (Kutta–Joukowski)

Let $\mathbf V'_m$ be the local stretched-frame velocity at the midpoint of a bound segment $\mathbf l' = \mathbf B-\mathbf A$; it includes everything except the segment's self-influence. Then
$$
\frac{\mathbf F'}{q'_\infty} = \frac{2\,\Gamma'\,(\mathbf V'_m\times\mathbf l')}{|\mathbf V'_\infty|^2},\qquad
\frac{F_z}{q_\infty} = \frac{1}{\beta}\frac{F'_z}{q'_\infty}. \tag{8.2}
$$
* **Strip loading.** The strip's lift per unit span is $\ell_j = \sum_i F_{z,ij}/\Delta y_j$.
* **Exposed lift.** $L_W$ sums the exposed strips only. The carry-through segments lie inside the body, so their Kutta–Joukowski force is not a force on any physical surface. Their effect appears in the body pressures instead.
* **Moments.** These use the bound-segment midpoints as arms. Unlike the body moment (2.6), the lattice moment keeps only the $x$-arm term $-(x'-x'_r)F'_z$ and drops $z\,F_x$. That is small for surfaces near the moment-reference height, but not zero for a low wing.

### 8.3 Far-field lift and span efficiency

**Far-field lift.** Over the wake, $L = \rho V_\infty\int\Gamma\,dy$. In coefficient form, summed over every panel including the carry-through,
$$
\frac{L_\mathrm{ff}}{q_\infty} = \frac{1}{\beta}\sum_{\text{panels}} 2\cdot 2\,\Gamma'\,\Delta y' . \tag{8.3}
$$
The factors are 2 for $\rho V/q$ and 2 for the image.

**Span efficiency.** In the Trefftz plane, the trailing legs are point vortices of strength $\pm\Gamma$ at $(y,z)$, together with their images. The two-dimensional Biot–Savart law gives the downwash $w$ at each strip centre. Then $D_i = -\tfrac{\rho}{2}\int\Gamma\,w\,dy$ and $e = (L/q)^2/[\pi b^2 (D_i/q)]$ [2, Sec. 8.4; 17, Secs. 5.6.3, 5.8]. This is used only in tests.

**Near field against far field.** For the transport geometry the near-field and far-field lifts differ by about 2 %. Section 10.4 explains why that matters for $f_{L_o}$.

## 9. Evidence that the solver is right

**Analytic and limit cases.** Tests: `test/unit_test_panel3d.jl`, 55 checks, including 32 that keep the kernel finite on panel edges. The "Measured" column is the error on the test's own mesh, re-measured independently by the reviewer of this document. The "Tolerance" column is the test's pass threshold. Rows marked *self-consistency* compare the code with itself (mapping, linearity, transfer) rather than with an independent result.

| Check | Reference | What it exercises | Measured | Tolerance |
|---|---|---|---:|---:|
| Source quad far field | point source $\mathbf V = A\,\mathbf r/(4\pi r^3)$ | (4.2)–(4.4), signs | < 0.1 % | 0.2 % |
| $V_n$ just above a panel | limit $\sigma/2$ | (4.3) sign and branch | $10^{-7}$ | $10^{-4}$ |
| Sphere surface speed, 40×20 | $\tfrac32\sin\theta$ [9, Art. 92] | body assembly, images, LU | max 1.2 %, rms 0.4 % | 1.5 %, 0.5 % |
| Prolate spheroid overspeed, fineness 10, 60×12 | $u_{\max} = k_1 = \alpha_0/(2-\alpha_0)$, with $\alpha_0 = \frac{2(1-e^2)}{e^3}\bigl(\tfrac12\ln\tfrac{1+e}{1-e}-e\bigr)$ [9, Art. 114] | axial perturbation | −1.0 % | 2 % |
| Same at $M=0.8$ | Goethert: analytic $u'$ of the stretched spheroid, ÷β² [4, 9] | (2.1)–(2.3) | −2.0 % | 3 % |
| Munk moment, $\alpha = 4°$ | $M/q = \mathcal V(k_2-k_1)\sin 2\alpha$ [8, Eq. 19], with $k_{1,2}$ from [9, Art. 114] | (8.1) with quadratic terms | 0.9 % | 3 % |
| Munk moment at $M=0.7$ | the same on the stretched spheroid at $\alpha'$ | (2.4), (2.6) | 0.16 % | 3 % |
| Elliptic wing, AR 8 | Helmbold $C_{L_\alpha} = 2\pi A/(2+\sqrt{A^2+4})$ [7] (approximate formula) | lattice, Kutta condition | −1.6 % | 3 % |
| Lifting-line bound | $C_{L_\alpha} < 2\pi A/(A+2)$ | lattice | holds | – |
| Near-field = far-field lift, lone wing | Kutta–Joukowski theorem | (8.2) against (8.3) | 0.12 % | 1 % |
| Span efficiency of elliptic wing | $e = 1$ | Trefftz plane | 1.020 | 0.98–1.03 |
| Prandtl–Glauert identity | *self-consistency*: $C_L(M)$ equals $C_L$ of the wing built stretched, at $\beta\alpha$, ÷β | `_stretch`, the β factors of (2.3)–(2.6) | $10^{-8}$ | $10^{-8}$ |
| $\alpha$/incidence equivalence, linearity | *self-consistency*: $L(\theta{=}a) = L(\alpha{=}a)$; $L(2\theta) = 2L(\theta)$ | (7.1) right-hand side | $<10^{-6}$ | $10^{-6}$, $10^{-12}$ |
| Moment transfer, body and wing, $M = 0.7$ | *self-consistency*: $M(x_1) = M(0) + x_1L$ | (2.6), (8.2) | $<10^{-10}$ | $10^{-10}$ |
| Slender wing-body $K_{W(B)}$, $\tau = 0.3$ | $\frac{2}{\pi}\frac{(1+\tau^4)[\frac12\tan^{-1}\frac12(\frac1\tau-\tau)+\frac\pi4]-\tau^2[(\frac1\tau-\tau)+2\tan^{-1}\tau]}{(1-\tau)^2}$ [5, Eq. 14] | wing in presence of body | −0.03 % | 1 % |
| Slender wing-body $K_{B(W)}$ | $(1+\tau)^2 - K_{W(B)}$ [5, Eq. 21] | body carry-over | +11 % (known bias) | ratio in $[1, 1.25]$ |
| ForwardDiff through mesh, assembly, LU | central difference | differentiability | $<10^{-5}$ | $10^{-5}$ |

**Mesh convergence on the TASOPT aircraft** (440 to 3452 unknowns, research log Entry 10).
* Overspeeds and $dC_{L_h}/dC_L$ converge within 1 %.
* $C_{MV_{f1}}$ stays within 2 %, but not monotonically: 53.1, 52.4, 53.3 m³ over the three finest levels.
* The tip rolloff moves 7.7 % from the default to the finest mesh.
* The near-field lift carryover does not converge (Section 12).

**Smoothness in geometry.** Factors move smoothly as the wing translates: the midpoint deviation is below $2\times10^{-5}$ in PFEI-weighted units (`unit_test_wingbody_factors.jl`). The fuselage mesh keeps a fixed topology to make this hold (Section 10.1).

**Comparison with established codes.** FLOWPanel.jl v2.0.0 (panels) and VortexLattice.jl v1.0.3 (lattices), both from the BYU FLOW Lab, were run against this solver. The comparison is a standalone test of 25 checks, kept outside the TASOPT repository so neither code becomes a TASOPT dependency. Full report: `CROSSCHECK.md` in that folder; summary in research log Entry 19.

| Comparison | Result | What it verifies |
|---|---|---|
| Bodies on *identical* triangle meshes (sphere, spheroid, TASOPT fuselage) | surface speed agrees to 2×10⁻⁸ – 3×10⁻⁷; off-body $u$ to 3×10⁻⁹ | source kernel (4.2)–(4.4), images, assembly, solve, Bernoulli |
| Bodies, production quads against FLOWPanel triangles | rms speed difference 0.0007–0.003; it falls with refinement and is 5–7× smaller than either code's error against the exact answer | discretisation only |
| Overspeed factors (root, break, tip) | differ by 0.3–0.6 %, against a 1 % change from 48×16 to 96×32 | the quantity TASOPT uses |
| Lifting surfaces (TASOPT wing; wing + tail; $M=0.8$ through the Goethert-stretched wing) | $C_{L_\alpha}$, spanload, tail slope, $d\epsilon/d\alpha$, $dC_{L_h}/dC_L$ and downwash agree to 10⁻⁸–10⁻⁹ | lattice geometry, Biot–Savart, images, multi-surface coupling, Goethert mapping. Both codes solve the *same* discrete problem (rings telescope into horseshoes), so the lattice model itself is not tested here |
| Wing-body (mid wing, TASOPT fuselage) | body lift ahead of the root trailing edge agrees to 0.25 %; exposed circulation to 1.5 % (root to mid-span) | the coupled body-lattice solution under the wing |
| Wing-body afterbody | FLOWPanel's closed, wake-free afterbody carries −0.35 (lift slope per rad) against +0.006 here; body/wing lift ratio 0.068 against 0.148 (slender theory 0.128) | **modelling, not numerics.** FLOWPanel sheds the root vortex along the body side; the constant-circulation carry-through keeps it inside the body. This is the open question for $f_{L_o}$ (Section 12) |

The first lifting-surface run failed at the 10⁻⁴ level. The cause was a convention difference, not a bug: with onset $(1,0,\tan\alpha)$ normalised by $|\mathbf V'_\infty|^2$, lift goes as $\sin 2\alpha/2$ here and as $\sin\alpha$ in VortexLattice. Slopes are therefore compared at $\alpha = 10^{-4}$ rad.

## 10. Coupling to TASOPT: geometry and factor definitions

### 10.1 Geometry

**Fuselage profile.** TASOPT's radius scale [13] (as in `_axisymm_flow`) has a hyperelliptic nose, a cylinder and a power-law tail cone:
$$
\frac{r(x)}{R} = \begin{cases}
\bigl(1-\xi_n^{\,a}\bigr)^{1/a}, & \xi_n = \dfrac{x_1-x}{x_1-x_n},\ x_n<x<x_1,\\[4pt]
1, & x_1\le x\le x_2,\\[4pt]
1-\xi_t^{\,b}, & \xi_t = \dfrac{x-x_2}{x_e-x_2},\ x_2<x<x_e .
\end{cases} \tag{10.1}
$$

**Cross-section.** A single bubble with downward extension $\Delta R$: an upper semicircle about $z=0$, flat sides down to $z=-\Delta R$, and a lower semicircle about $z=-\Delta R$. It is parametrised by arc length and scaled by $r/R$ about the axis $z=-\Delta R/2$.

**Fuselage mesh.** Stations are grouped into fixed-count blocks:
* a cosine-clustered nose block;
* three cylinder blocks — ahead of, over and behind the wing root. The middle one covers $[x_{LE}-0.2c_o,\ x_{LE}+1.2c_o]$, clamped to $[x_1+0.05\ell_c,\ x_2-0.05\ell_c]$ with $\ell_c = x_2-x_1$, so that every block keeps a positive length;
* a cosine-clustered tail block.

Station *counts* never change with geometry; only positions move. That keeps the factors differentiable.

**Wing and tail planforms** [13]. A constant-chord centre section out to $b_o/2$, then straight-tapered panels swept by $\Lambda$ about the spar-box axis at $x/c = X_\mathrm{axis}$. That axis passes through `box_x` at the root:
$$
c(y) = \begin{cases} c_o, & y\le b_o/2\\ c_o\bigl[1+(\lambda_s-1)\tfrac{y-b_o/2}{b_s/2-b_o/2}\bigr], & b_o/2<y\le b_s/2\\ c_o\bigl[\lambda_s+(\lambda_t-\lambda_s)\tfrac{y-b_s/2}{b/2-b_s/2}\bigr], & y>b_s/2\end{cases},\qquad
x_{LE}(y) = x_\mathrm{box} + \tan\Lambda\,\max(y-\tfrac{b_o}{2},0) - X_\mathrm{axis}\,c(y). \tag{10.2}
$$

**Junction.** The junction $y_j$ is the fuselage half-width at the wing height, at mid root chord.

### 10.2 Overspeed $f_{du}$

The fuselage alone is solved at $\alpha = 0$ and the cruise Mach number. The overspeed at each station is the chord-averaged physical axial perturbation velocity (2.3) in the wing plane:
$$
f_{du}(y) = \frac19\sum_{k=1}^{9} u\bigl(x_{LE}(y)+f_k\,c(y),\ y,\ z_w\bigr),\qquad f_k\in\{0.05,\dots,0.95\}. \tag{10.3}
$$
It is evaluated at $y = \max(b_o/2,\ y_j + 0.05c_o)$ (root), $b_s/2$ (break) and $b/2$ (tip). TASOPT applies it as $M_\perp = M\cos\Lambda(1+f_{du})$, $c_{l\perp}/(1+f_{du})^2$ and $c_d(1+f_{du})^3$ (`wing_drag.jl`).

### 10.3 Wing twist and incidence fitted to TASOPT's spanload

TASOPT prescribes the spanload shape $p(\eta)/p_o$ as a trapezoid through 1 at $\eta_o$, $\gamma_s = \lambda_s r_{c_{l,s}}$ at $\eta_s$ and $\gamma_t = \lambda_t r_{c_{l,t}}$ at the tip. The panel model has no twist of its own, so twist is chosen to match that shape.

**Modes.** With the fuselage at $\alpha = 0$, there are three incidence modes on the wing strips: uniform incidence, a hat function peaking at the break, and a ramp from the break to the tip.

**Linearity.** By (7.1) the strip circulations are linear in the mode amplitudes $\mathbf p\in\mathbb R^3$: $\mathbf G(\mathbf p) = \mathbf G_0 + \mathsf X\mathbf p$. Here $\mathbf G_0$ is the thickness-only solution.

**The fit.** Over the exposed strips with $\eta_o<\eta\le\eta_\mathrm{fit} = 0.9$, choose $\mathbf p$ and an amplitude $a$ to solve
$$
\min_{\mathbf p,\,a}\ \sum_j w_j^2\bigl(G_j(\mathbf p) - a\,P_j\bigr)^2\quad\text{s.t.}\quad L_\mathrm{ff}(\mathbf p) = L^\star \equiv \Bigl(C_L - C_{L_h}\tfrac{S_h}{S}\Bigr)S . \tag{10.4}
$$
* $P_j$ is the trapezoid at strip $j$, and $w_j^2 = \Delta y_j$.
* The far-field lift $L_\mathrm{ff}$ is linear in $\mathbf p$.

Write the residual as $\mathsf A\mathbf z - \mathbf r_0$, with $\mathbf z = (\mathbf p, a)$, and the constraint as $\mathsf C\mathbf z = d$. The Karush–Kuhn–Tucker system is
$$
\begin{pmatrix} 2\mathsf A^{\mathsf T}\mathsf A & \mathsf C^{\mathsf T}\\ \mathsf C & 0\end{pmatrix}\begin{pmatrix}\mathbf z\\ \lambda\end{pmatrix} = \begin{pmatrix}2\mathsf A^{\mathsf T}\mathbf r_0\\ d\end{pmatrix}. \tag{10.5}
$$

Note that $p_o$ (Section 10.4) is also fitted only over $\eta\le\eta_\mathrm{fit}$. Both choices drive the sensitivity of $f_{L_t}$ to $\eta_\mathrm{fit}$ (Section 12).

**Near-field rescaling.** The factors are built from *near-field* loads (Section 10.4), which differ from the far-field lift by about 2 %. So the incidences are then rescaled. The scalar update
$$k = \frac{L^\star - L_\mathrm{nf}(\mathbf 0)}{L_\mathrm{nf}(\mathbf p) - L_\mathrm{nf}(\mathbf 0)},\qquad \mathbf p \leftarrow k\,\mathbf p,$$
is applied three times, so that $L_\mathrm{nf} = L_B + L_W = L^\star$; the test tolerance is 0.2 %.

### 10.4 Lift carryover $f_{L_o}$ and tip rolloff $f_{L_t}$

TASOPT's loading model [13] gives the wing-plus-body lift as $L = p_o\,b\,K_p$, with
$$
K_p = \eta_o(1+f_{L_o}) + \tfrac12(1+\gamma_s)(\eta_s-\eta_o) + \tfrac12(\gamma_s+\gamma_t)(1-\eta_s) + 2f_{L_t}K_o\gamma_t\lambda_t,\qquad K_o = \frac{c_o}{b}. \tag{10.6}
$$
($K_o = 1/(\mathrm{AR}\,K_c) = c_o/b$, because $S = c_o b K_c$.)

**Panel quantities.**
* $p_o$: the least-squares trapezoid amplitude of the Kutta–Joukowski spanload, $p_o = \sum w_j^2\ell_jP_j/\sum w_j^2P_j^2$.
* $L_\mathrm{trap,in} = p_o\,\tfrac{b_s-b_o}{2}(1+\gamma_s)$ and $L_\mathrm{trap,out} = p_o\,\tfrac{b-b_s}{2}(\gamma_s+\gamma_t)$: the exact trapezoid integrals over both halves.
* $L_\mathrm{c}$: the body lift plus the exposed lift with $|y| < b_o/2$.
* $L_\mathrm{in}$, $L_\mathrm{out}$: the exposed lift on the inner and outer panels.

**Definitions.**
$$
f_{L_o} = \frac{L_\mathrm{c} + L_\mathrm{in} - L_\mathrm{trap,in}}{p_o\,b_o} - 1,\qquad
f_{L_t} = \frac{L_\mathrm{out} - L_\mathrm{trap,out}}{2\,p_o\gamma_t\,c_o\lambda_t}. \tag{10.7}
$$

**Consistency.** Substituting (10.7) into (10.6):
* $p_o b\,\eta_o(1+f_{L_o}) = L_\mathrm{c}+L_\mathrm{in}-L_\mathrm{trap,in}$;
* the two trapezoid terms give $L_\mathrm{trap,in}+L_\mathrm{trap,out}$;
* the tip term gives $L_\mathrm{out}-L_\mathrm{trap,out}$.

Hence $p_o b K_p = L_\mathrm{c}+L_\mathrm{in}+L_\mathrm{out} = L_B + L_W$ identically. TASOPT's loading model reproduces the panel lift by construction; this is a bookkeeping identity, tested to $10^{-10}$.

**The alternative booking.** $f_{L_o}^{\,far} = f_{L_o} + (L_\mathrm{ff} - L_B - L_W)/(p_o b_o)$ books the near/far-field difference on the centre section instead. Its mesh behaviour, and why it matters, are in Section 12.

### 10.5 Tail: build-up increment, $dC_{L_h}/dC_L$ and equivalent downwash

The tail is treated as a wind-tunnel build-up. Its lift is the increment between the wing-body-tail (WBT) and wing-body (WB) models:
$$\Delta L_t(\alpha) = L_\mathrm{WBT}(\alpha) - L_\mathrm{WB}(\alpha),$$
which includes the lift the tail carries onto the tail cone. Derivatives are central differences with $\delta\alpha = 0.5°$, taken about the cruise solution. The singularity strengths are linear in $\tan\alpha$, but the near-field loads are quadratic (Section 1), so these are finite-difference derivatives of the near-field loads, accurate to $O(\delta\alpha^2)$. Then
$$
\frac{dC_{L_h}}{dC_L} = \frac{\bigl(d\Delta L_t/d\alpha\bigr)/S_h}{\bigl(dL_\mathrm{WBT}/d\alpha\bigr)/S}. \tag{10.8}
$$

**Equivalent downwash.** TASOPT computes $dC_{L_h}/dC_L = \mathcal R\,(1-\epsilon_\alpha)$, with the lift-slope ratio [13]
$$\mathcal R = \frac{\beta+2/\mathrm{AR}}{\beta+2/\mathrm{AR}_h}\,\frac{\sqrt{\beta^2+\tan^2\Lambda}}{\sqrt{\beta^2+\tan^2\Lambda_h}}$$
(`size_aircraft.jl`). The equivalent downwash factor that reproduces (10.8) is therefore
$$
\epsilon_\alpha^{\,\mathrm{equiv}} = 1 - \frac{1}{\mathcal R}\frac{dC_{L_h}}{dC_L}. \tag{10.9}
$$

**Physical downwash.** The physical downwash gradient compares the tail increment with and without the wing:
$$\epsilon_\alpha^{\,\mathrm{phys}} = 1 - \frac{(d\Delta L_t/d\alpha)_\mathrm{WBT-WB}}{(d\Delta L_t/d\alpha)_\mathrm{BT-B}}.$$

### 10.6 Fuselage moment $C_{MV_{f1}}$, $C_{L_{M_f0}}$

TASOPT models the fuselage moment as $M_f/q = C_{MV_{f1}}(C_L - C_{L_{M_f0}})$, and places the centre-section lift at the root quarter-chord (`wing_CM`) [13]. With $M_f$ the body pressure moment from the WB model about $x_r = x_{LE,\mathrm{root}} + c_o/4$:
$$
C_{MV_{f1}} = \frac{dM_f/d\alpha}{dC_L/d\alpha},\qquad C_{L_{M_f0}} = C_L - \frac{M_f}{C_{MV_{f1}}} . \tag{10.10}
$$
The second depends on the assumed cruise attitude (fuselage level, Section 12).

## 11. The reduced-order model

**State.** The ROM holds:
* the factor vector $\mathbf F\in\mathbb R^8$: $f_{du,o..t}$, $f_{L_o}$, $f_{L_t}$, $\epsilon_\alpha$, $C_{MV_{f1}}$, $C_{L_{M_f0}}$;
* as a function of a dimensionless geometry and flight-condition vector $\mathbf g\in\mathbb R^{16}$: AR, $\Lambda$, $\eta_o$, $\eta_s$, $\lambda_s$, $\lambda_t$, $z_w/R$, $x_{LE}/L_f$, $S_h/S$, tail arm $/b$, $\mathrm{AR}_h$, $M$, $C_L$, $R/L_f$, $r_{c_{l,s}}$ and $r_{c_{l,t}}$, each scaled to order one.

**Model.**
$$
\mathbf F(\mathbf g) \approx \mathbf F_0 + \mathsf J\,(\mathbf g-\mathbf g_0) + \mathbf o, \tag{11.1}
$$
* $(\mathbf g_0,\mathbf F_0)$ is the last panel solution (the anchor).
* $\mathbf o$ is an optional calibration offset, zero by default (see Calibration below).

**Error indicator.** The ROM's error is measured, not assumed. At every re-anchoring solve at $\mathbf g$, the prediction is compared with the new panel factors. The error is weighted by fuel-burn sensitivity:
$$
e = \sum_i w_i\,\bigl|F_i^\mathrm{panel}(\mathbf g) - F_i^\mathrm{ROM}(\mathbf g)\bigr|,\qquad w_i = \frac{|\partial\,\mathrm{PFEI}/\partial F_i|}{\mathrm{PFEI}}, \tag{11.2}
$$
so $e$ is a first-order *upper bound* on the fractional PFEI error the ROM would have caused, because the absolute values ignore cancellation. The weights in `wingbody_rom.jl` come from the sensitivity run on the pre-rebase design; on the rebased design they differ by about 2.5 %, which is immaterial for an indicator.

**Jacobian update.** The Jacobian is learnt from successive solves by Broyden's rank-one update, his first ("good") method [19]:
$$
\mathsf J \leftarrow \mathsf J + \frac{\bigl(\mathbf F^\mathrm{panel} - \mathbf F^\mathrm{ROM}\bigr)\,\mathbf s^{\mathsf T}}{\mathbf s^{\mathsf T}\mathbf s},\qquad \mathbf s = \mathbf g - \mathbf g_0, \tag{11.3}
$$
It is the smallest change, in the Frobenius norm, that makes the model exact at the newest point (the least-change property; not checked against [19]'s text). The Jacobian starts at $\mathsf J_0 = 0$. After $k$ anchors it has rank at most $k$ in a 16-dimensional space, so early predictions are zero-order. On the E2 path this made the first step's finite-difference gradient equal to that of frozen factors.

**Trust region.** In the ∞-norm, with radius $r$:
* if $e>\epsilon$, then $r \leftarrow \max(r/2,\ r_\mathrm{min})$;
* if $e<\epsilon/4$, then $r\leftarrow\min(2r,\ 0.4)$.

The defaults are $\epsilon = 2\times10^{-4}$ (below the ±0.05 % re-sizing noise), $r_0=0.05$ and $r_\mathrm{min}=0.01$.

The scheme borrows the radius logic of trust-region model management [12], but it is only a *re-solve trigger*: there is no step acceptance or rejection, because the optimizer is outside the ROM. Two further consequences:
* (11.1) is first-order consistent only to the extent that $\mathsf J$ is accurate, so the convergence guarantees of [12] are not claimed;
* an iterate that has not settled is extrapolated by (11.1) without bound, however far it lies from the anchor.

On the E2 path, after the first two anchors $e$ exceeded $\epsilon$ at 13 of 23 re-anchors, so the radius sat at its floor most of the time (research log, Entry 11).

**When to re-solve.** `size_aircraft!` restarts from initial weights, so its first iterates are far from the final design. A panel solve is triggered only when the iterate has *settled* and has left the trust region:
$$\|\mathbf g_k-\mathbf g_{k-1}\|_\infty < r/5 \quad\text{and}\quad \|\mathbf g_k-\mathbf g_0\|_\infty > r.$$
Between solves, (11.1) costs about 1 µs.

**Calibration.** `calibrate!` sets $\mathbf o = \mathbf F^\mathrm{input} - \mathbf F^\mathrm{panel}(\mathbf g_\mathrm{ref})$. Calibrated factors (hand-set, CFD or test) then hold at a reference design, and the panel supplies only their change with geometry.

**Derivatives.** Finite differences through the ROM are consistent, because probes stay inside the trust region. Exact sensitivities of the panel solve are available in two ways:
* forward-mode AD over $\mathbf g$ (tested on the core);
* implicit differentiation of $\mathsf A(\mathbf g)\,\mathbf x = \mathbf b(\mathbf g)$:
$$
\frac{d\mathbf x}{d\mathbf g} = \mathsf A^{-1}\Bigl(\frac{\partial\mathbf b}{\partial\mathbf g} - \frac{\partial\mathsf A}{\partial\mathbf g}\mathbf x\Bigr),\qquad
\frac{dJ}{d\mathbf g} = \frac{\partial J}{\partial\mathbf g} + \boldsymbol\lambda^{\mathsf T}\Bigl(\frac{\partial\mathbf b}{\partial\mathbf g} - \frac{\partial\mathsf A}{\partial\mathbf g}\mathbf x\Bigr),\quad \mathsf A^{\mathsf T}\boldsymbol\lambda = \frac{\partial J}{\partial\mathbf x}, \tag{11.4}
$$
  The adjoint form needs one extra transposed solve per output, reusing the LU factors, plus the assembly derivative $\partial\mathsf A/\partial\mathbf g\,\mathbf x$ for each of the 16 geometry entries (an $O(N^2)$ term each). The factors are not single solves, either: they pass through the KKT fit, the rescaling loop, finite differences in $\alpha$, and two models (WB and WBT). A full adjoint would have to chain through all of those. Neither form replaces (11.3) in the code yet.

**Measured behaviour** (research log Entries 11 and 13).
* The outer fixed point contracts about 10× per pass.
* Along a 36-sizing optimizer-like path, the trust ROM tracks the converged panel answer to a median $8\times10^{-6}$ in PFEI (max $8\times10^{-4}$), with 0.7 panel solves per sizing, and gives the converged answer's optimum.
* Its gradient is wrong at the first step ($\mathsf J_0=0$), and the radius sits at its floor (above).

## 12. Known limitations

1. **First-order compressibility.** Prandtl–Glauert/Goethert misses the transonic lift-slope rise: the CRM's wing-body $C_{L_\alpha}$ at M 0.85 is underpredicted by 22 %. That propagates into downwash and tail effectiveness.
2. **The junction.** The carry-through bound vortex pierces the body surface. Pressures on neighbouring body panels see a near-singular field. As a result:
   * the near-field body lift does not converge with the mesh ($f_{L_o}$ drifts from −0.18 to −0.23);
   * slender-body checks show the constant-circulation closure overpredicts body carry-over by 9–20 %;
   * $f_{L_o}$ is therefore determined only to about ±0.1.

   A doublet (lifting-body) fuselage with the wing wake attached to it would remove the piercing.

   The FLOWPanel comparison shows that the afterbody/wake model, not the panel numerics, decides how much carry-over lift the fuselage keeps: under the wing the two codes agree to 0.25 %. A closed doublet body without a wake gives back about half of it, and the constant-circulation carry-through keeps all of it.
3. **No wing thickness, camber or dihedral; planar fixed wake; no nacelles or vertical tail.**
   * The overspeed is that of the isolated fuselage, without junction thickness interaction.
   * The tail sits in a flat, undisplaced wake.
4. **Second-order inconsistencies.** Two places differ from a strictly first-order Goethert mapping (Section 2): the Kutta–Joukowski loads use $1+u'$ rather than $1+u'/\beta^2$, and body tangency is exact in the stretched frame.
5. **Conventions.** $C_{L_{M_f0}}$ assumes the fuselage is level at cruise. $f_{L_t}$ depends on the fit range $\eta_\mathrm{fit}$: −0.47 to −0.34 for 0.85–0.95.

---

## References

Numbers 1–15 match the research log. 16–19 are added here.

1. J. L. Hess and A. M. O. Smith, "Calculation of potential flow about arbitrary bodies," *Progress in Aerospace Sciences* 8, 1–138 (1967). [doi:10.1016/0376-0421(67)90003-6](https://doi.org/10.1016/0376-0421(67)90003-6)
2. J. Katz and A. Plotkin, *Low-Speed Aerodynamics*, 2nd ed., Cambridge University Press (2001). [doi:10.1017/CBO9780511810329](https://doi.org/10.1017/CBO9780511810329)
3. J. R. Spreiter, "The aerodynamic forces on slender plane- and cruciform-wing and body combinations," NACA Report 962 (1950). [NTRS 19930092025](https://ntrs.nasa.gov/citations/19930092025)
4. B. Göthert, "Plane and three-dimensional flow at high subsonic speeds (extension of the Prandtl rule)," NACA TM 1105 (1946). [NTRS 20050010179](https://ntrs.nasa.gov/citations/20050010179)
5. W. C. Pitts, J. N. Nielsen and G. E. Kaattari, "Lift and center of pressure of wing-body-tail combinations at subsonic, transonic, and supersonic speeds," NACA Report 1307 (1957; printed 1959). [NTRS 19930091008](https://ntrs.nasa.gov/citations/19930091008)
6. R. J. Margason and J. E. Lamar, "Vortex-lattice FORTRAN program for estimating subsonic aerodynamic characteristics of complex planforms," NASA TN D-6142 (1971). [NTRS 19710007949](https://ntrs.nasa.gov/citations/19710007949)
7. H. B. Helmbold (1942), as quoted in J. M. DeVoria and K. Mohseni, *Proc. R. Soc. A* 473, 20160760 (2017), Eq. 4.22. [doi:10.1098/rspa.2016.0760](https://doi.org/10.1098/rspa.2016.0760)
8. M. M. Munk, "The aerodynamic forces on airship hulls," NACA Report 184 (1924). [NTRS 19930091249](https://ntrs.nasa.gov/citations/19930091249)
9. H. Lamb, *Hydrodynamics*, 6th ed., Cambridge University Press (1932), Art. 92 (sphere) and Art. 114 (ellipsoids). [archive.org](https://archive.org/details/dli.ernet.3284)
12. N. M. Alexandrov, J. E. Dennis Jr., R. M. Lewis and V. Torczon, "A trust-region framework for managing the use of approximation models in optimization," *Structural Optimization* 15, 16–23 (1998). [doi:10.1007/BF01197433](https://doi.org/10.1007/BF01197433)
13. M. Drela, "TASOPT 2.00: Transport Aircraft System OPTimization, technical description," App. A of NASA/CR-2010-216794/VOL2 (2010). [NTRS 20100042398](https://ntrs.nasa.gov/citations/20100042398)
16. H. Glauert, "The effect of compressibility on the lift of an aerofoil," *Proc. R. Soc. Lond. A* 118, 113–119 (1928). [doi:10.1098/rspa.1928.0039](https://doi.org/10.1098/rspa.1928.0039)
17. M. Drela, *Flight Vehicle Aerodynamics*, MIT Press (2014), ISBN 978-0-262-52644-9.
18. A. van Oosterom and J. Strackee, "The solid angle of a plane triangle," *IEEE Trans. Biomed. Eng.* BME-30(2), 125–126 (1983). [doi:10.1109/TBME.1983.325207](https://doi.org/10.1109/TBME.1983.325207)
19. C. G. Broyden, "A class of methods for solving nonlinear simultaneous equations," *Math. Comp.* 19, 577–593 (1965). [doi:10.1090/S0025-5718-1965-0198670-6](https://doi.org/10.1090/S0025-5718-1965-0198670-6)

Citations were checked on 2026-10-29 against Crossref, NTRS, archive.org and the Katz–Plotkin text. The full texts of [16], [18] and [19] were not reachable; their formulas and attributions were confirmed through secondary sources.

(References 10, 11, 14 and 15 of the research log concern the CRM data and the downwash and fuselage methods. They are not needed here.)
