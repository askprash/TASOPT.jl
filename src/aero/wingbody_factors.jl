# Wing-body interaction factors of TASOPT's lumped aero model, computed from a
# 3-D panel solve (`panel3d.jl`) of the current fuselage, wing and tail.
#
# The factors are defined so that TASOPT's own loading model reproduces the
# panel solution:
#   * overspeed f_du: chord-averaged axial perturbation velocity of the
#     fuselage alone (alpha = 0) at the wing root (eta_o), break and tip;
#   * f_Lo, f_Lt: with p_o the root loading of the trapezoid fitted to the
#     exposed panel loading, TASOPT's  L = p_o b K_p  equals the panel
#     wing + body lift, with the centre (body + |y| < b_o/2) and inner-panel
#     residual lumped into f_Lo and the outer-panel residual into f_Lt;
#   * dCLh/dCL from the alpha derivative of the coupled solution, and the
#     equivalent d(epsilon)/d(alpha) that makes TASOPT's formula return it;
#   * CMVf1 = d(M_fuse/q)/dCL with M_fuse the body pressure moment about the
#     root quarter chord, where TASOPT places the centre-section lift.

"""
    fuselage_profile(fuse, x)

TASOPT's fuselage radius scale r(x)/R (nose hyperellipse, cylinder, power-law
tail cone), as in `_axisymm_flow`.
"""
function fuselage_profile(fuse, x)
    L = fuse.layout
    xn, x1, x2, xe = L.x_nose, L.x_start_cylinder, L.x_end_cylinder, L.x_end
    a, b = L.nose_radius, L.tail_radius
    if x <= xn || x >= xe
        return zero(x)
    elseif x < x1
        f = (x1 - x) / (x1 - xn)
        return (1 - f^a)^(1 / a)
    elseif x <= x2
        return one(x)
    else
        f = (x - x2) / (xe - x2)
        return 1 - f^b
    end
end

# Single-bubble section with downward extension dR: upper semicircle about
# z = 0, flat sides down to z = -dR, lower semicircle about z = -dR. Returned
# relative to the body axis z = -dR/2; θ in [0, π] runs top to bottom.
function _bubble_section(R, dR)
    P = π * R + dR
    return θ -> begin
        s = θ / π * P
        if s <= π * R / 2
            φ = s / R
            (R * sin(φ), R * cos(φ) + dR / 2)
        elseif s <= π * R / 2 + dR
            (R, -(s - π * R / 2) + dR / 2)
        else
            φ = π / 2 + (s - π * R / 2 - dR) / R
            (R * sin(φ), -dR + R * cos(φ) + dR / 2)
        end
    end
end

"""
    fuselage_mesh(fuse; nx = 48, nθ = 16, xfine = nothing)

Half-body panel mesh of a TASOPT fuselage. Stations are cosine-clustered at
the nose and tail. `xfine = (x1, x2)` places a block of stations over a wing
root. The number of stations in every block is fixed, so the mesh moves
smoothly with the geometry (no stations appear or disappear), which keeps the
factors differentiable for the ROM and for optimizer gradients.
"""
function fuselage_mesh(fuse; nx::Int = 48, nθ::Int = 16, xfine = nothing)
    L = fuse.layout
    R = L.cross_section.radius
    dR = L.cross_section.bubble_lower_downward_shift
    xn, x1, x2, xe = L.x_nose, L.x_start_cylinder, L.x_end_cylinder, L.x_end
    nn = max(nx ÷ 6, 4); nt = max(nx ÷ 4, 6); nc = max(nx - nn - nt, 4)
    nose = [xn + (x1 - xn) * (1 - cos(π / 2 * t)) for t in range(0, 1, length = nn + 1)]
    tail = [x2 + (xe - x2) * (1 - cos(π / 2 * t)) for t in range(0, 1, length = nt + 1)]
    cyl = if xfine === nothing
        collect(range(x1, x2, length = nc + 1))
    else
        # three blocks with fixed counts: ahead of, over, and behind the root
        lc = x2 - x1
        xa = clamp(xfine[1], x1 + 0.05lc, x2 - 0.10lc)
        xb = clamp(xfine[2], xa + 0.05lc, x2 - 0.05lc)
        nw = max(nc ÷ 2, 4); n1 = max((nc - nw) ÷ 2, 2); n2 = max(nc - nw - n1, 2)
        vcat(collect(range(x1, xa, length = n1 + 1)), collect(range(xa, xb, length = nw + 1))[2:end],
             collect(range(xb, x2, length = n2 + 1))[2:end])
    end
    xs = vcat(nose, cyl[2:end], tail[2:end])
    rs = [fuselage_profile(fuse, x) for x in xs]
    return revolution_mesh(xs, rs; nθ = nθ, zc = -dR / 2, section = _bubble_section(R, dR))
end

"""
    body_halfwidth(fuse, x, z)

Half-width of the fuselage at station `x` and height `z` (0 outside).
"""
function body_halfwidth(fuse, x, z)
    L = fuse.layout
    R = L.cross_section.radius
    dR = L.cross_section.bubble_lower_downward_shift
    f = fuselage_profile(fuse, x)
    f > 0 || return zero(z)
    zr = (z + dR / 2) / f - dR / 2     # unscaled height
    zc = zr > 0 ? zr : (zr < -dR ? zr + dR : zero(zr))
    return abs(zc) >= R ? zero(z) : f * sqrt(R^2 - zc^2)
end

"""
    surface_planform(surf, co, λs, λt, b, bo, bs, sweep, Xaxis, xbox)

Leading-edge x and chord of a TASOPT surface at spanwise station y: constant
chord `co` to `bo/2`, then two straight-tapered panels swept by `sweep` about
the axis at x/c = `Xaxis`, which passes through `xbox` at the root.
"""
function surface_planform(y, co, λs, λt, b, bo, bs, sweep, Xaxis, xbox)
    yo, ys, yt = bo / 2, bs / 2, b / 2
    c = if y <= yo
        co
    elseif y <= ys
        co * (1 + (λs - 1) * (y - yo) / (ys - yo))
    else
        co * (λs + (λt - λs) * (y - ys) / (yt - ys))
    end
    xax = xbox + tand(sweep) * max(y - yo, zero(y))
    return xax - Xaxis * c, c
end

function _span_edges(yj, yo, ys, yt; ncarry = 3, nroot = 2, ninner = 6, nouter = 12)
    T = promote_type(typeof(yj), typeof(yo), typeof(ys), typeof(yt))
    e = collect(T, range(zero(T), yj, length = ncarry + 1))
    if yo > yj * 1.02
        append!(e, collect(range(yj, yo, length = nroot + 1))[2:end])
    end
    y0 = max(yo, yj)
    if ys > y0 * 1.02
        append!(e, collect(range(y0, ys, length = ninner + 1))[2:end])
    end
    y1 = max(ys, y0)
    append!(e, [y1 + (yt - y1) * sin(π / 2 * t) for t in range(0, 1, length = nouter + 1)][2:end])
    return e
end

"""
    wing_lattice(wing, fuse; nchord = 6, ninner = 6, nouter = 12)

Vortex-lattice surface for the TASOPT wing, continued through the fuselage.
"""
function wing_lattice(wing, fuse; nchord::Int = 6, ninner::Int = 6, nouter::Int = 12)
    Lw = wing.layout
    b, bo, bs = Lw.span, Lw.root_span, Lw.break_span
    co = Lw.root_chord
    λs, λt = wing.inboard.λ, wing.outboard.λ
    xbox, Xaxis, z = Lw.box_x, Lw.spar_box_x_c, Lw.z
    xmid = xbox + (0.5 - Xaxis) * co
    yj = body_halfwidth(fuse, xmid, z)
    ye = _span_edges(yj, bo / 2, bs / 2, b / 2; ninner = ninner, nouter = nouter)
    pf = [surface_planform(y, co, λs, λt, b, bo, bs, Lw.sweep, Xaxis, xbox) for y in ye]
    return LiftingSurface(ye, first.(pf), last.(pf); z = z, nchord = nchord, junction = yj), yj
end

"""
    htail_lattice(htail, fuse, Xaxis; nchord = 4, nspan = 8)

Vortex-lattice surface for the horizontal tail (TASOPT tail planform:
constant chord to `root_span/2`, then one tapered panel).
"""
function htail_lattice(htail, fuse, Xaxis; nchord::Int = 4, nspan::Int = 8)
    Lh = htail.layout
    b, bo, co, λ = Lh.span, Lh.root_span, Lh.root_chord, htail.outboard.λ
    xbox, z = Lh.box_x, Lh.z
    xmid = xbox + (0.5 - Xaxis) * co
    yj = body_halfwidth(fuse, xmid, z)
    ye = _span_edges(yj, bo / 2, bo / 2, b / 2; ninner = 0, nouter = nspan)
    pf = [surface_planform(y, co, one(λ), λ, b, bo, bo, Lh.sweep, Xaxis, xbox) for y in ye]
    return LiftingSurface(ye, first.(pf), last.(pf); z = z, nchord = nchord, junction = yj), yj
end

"""
    fuselage_overspeed(fuse, wing, Mach; mesh = nothing, nchordpts = 9)

Chord-averaged axial overspeed of the isolated fuselage at alpha = 0 at the
wing root (η_o, or just outside the body if that is wider), break and tip.
Returns `(fduo, fdus, fdut)`.
"""
function fuselage_overspeed(fuse, wing, Mach; mesh = nothing, nchordpts::Int = 9)
    body = mesh === nothing ? fuselage_mesh(fuse) : mesh
    m = PanelModel(body, LiftingSurface[]; Mach = Mach)
    sol = solve(m; α = 0.0)
    Lw = wing.layout
    b, bo, bs, co = Lw.span, Lw.root_span, Lw.break_span, Lw.root_chord
    λs, λt = wing.inboard.λ, wing.outboard.λ
    function avg_u(y)
        xle, c = surface_planform(y, co, λs, λt, b, bo, bs, Lw.sweep, Lw.spar_box_x_c, Lw.box_x)
        us = [perturbation_velocity(m, sol, SVector(xle + f * c, y, Lw.z))[1]
              for f in range(0.05, 0.95, length = nchordpts)]
        return sum(us) / length(us)
    end
    xmid = Lw.box_x + (0.5 - Lw.spar_box_x_c) * co
    yroot = max(bo / 2, body_halfwidth(fuse, xmid, Lw.z) + 0.05 * co)
    return avg_u(yroot), avg_u(bs / 2), avg_u(b / 2)
end

# TASOPT trapezoidal loading shape p(η)/p_o
function _trapezoid(η, ηo, ηs, γs, γt)
    η <= ηs ? 1 + (γs - 1) * (η - ηo) / (ηs - ηo) : γs + (γt - γs) * (η - ηs) / (1 - ηs)
end

"""
    wingbody_factors(ac; imission = 1, ip = ipcruise1, nx = 48, nθ = 16,
                     nchord = 6, ninner = 6, nouter = 12, ηfit = 0.9, dα = 0.5°)

Solves panel models of the fuselage + wing (WB), fuselage + wing + horizontal
tail (WBT) and fuselage + tail (BT) at the flight condition of mission point
`ip`, and returns TASOPT's wing-body factors with diagnostics.

* Wing incidence and break/tip twist are set (fuselage at zero angle of
  attack) so that the exposed WB spanload best fits TASOPT's trapezoid
  (`cls_clo`, `clt_clo`) up to `ηfit`, with near-field WB lift
  `(CL - CLh Sh/S) S`. `fLo_far` books the near/far-field lift difference
  (about 2 %) on the centre section instead; the two bracket the model's
  uncertainty in `fLo`.
* `fLo`, `fLt`, `CMVf1`, `CLMf0` come from the WB model; the tail enters as
  the increment WBT - WB (tail lift including what it carries onto the body),
  as in a wind-tunnel build-up.
* `diagnostics = false` skips the BT and B models used only for the physical
  downwash gradient `depsda_phys`.
"""
function wingbody_factors(ac; imission::Int = 1, ip::Int = ipcruise1, nx::Int = 48, nθ::Int = 16,
        nchord::Int = 6, ninner::Int = 6, nouter::Int = 12, ηfit = 0.9, dα = deg2rad(0.5),
        diagnostics::Bool = true)
    wing, htail, fuse = ac.wing, ac.htail, ac.fuselage
    para = view(ac.para, :, ip, imission)
    Mach, CL, CLh = para[iaMach], para[iaCL], para[iaCLh]
    Lw, Lh = wing.layout, htail.layout
    S, Sh, b, bo, bs, co = Lw.S, Lh.S, Lw.span, Lw.root_span, Lw.break_span, Lw.root_chord
    λs, λt = wing.inboard.λ, wing.outboard.λ
    ηo, ηs = bo / b, bs / b
    γs, γt = λs * para[iarcls], λt * para[iarclt]
    Xaxis = Lw.spar_box_x_c
    xroot = Lw.box_x - Xaxis * co
    xref = xroot + 0.25co        # where TASOPT places the centre-section lift

    t0 = time()
    body = fuselage_mesh(fuse; nx = nx, nθ = nθ, xfine = (xroot - 0.2co, xroot + 1.2co))
    sw, yjw = wing_lattice(wing, fuse; nchord = nchord, ninner = ninner, nouter = nouter)
    st, yjt = htail_lattice(htail, fuse, Xaxis)
    mwb = PanelModel(body, [sw]; Mach = Mach)
    t_wb = time() - t0

    # unit solutions: thickness only, wing incidence, break twist, tip twist
    nsw = nstrips(sw)
    yw = [(sw.ye[j] + sw.ye[j+1]) / 2 for j in 1:nsw]
    hat_s = [y <= bo / 2 ? 0.0 : y <= bs / 2 ? (y - bo / 2) / (bs / 2 - bo / 2) : (b / 2 - y) / (b / 2 - bs / 2) for y in yw]
    ramp_t = [y <= bs / 2 ? 0.0 : (y - bs / 2) / (b / 2 - bs / 2) for y in yw]
    modes = ([ones(nsw)], [hat_s], [ramp_t])
    x0 = solve(mwb; α = 0.0).x
    X = [solve(mwb; α = 0.0, θ = θm).x - x0 for θm in modes]
    strip_gamma(x) = (g = zeros(eltype(x), nsw); for lp in mwb.lat; g[lp.strip] += x[lp.col]; end; g)
    lift_ff(x) = sum(4 * x[lp.col] * (lp.B[2] - lp.A[2]) for lp in mwb.lat) / mwb.β
    fit = [j for j in 1:nsw if sw.exposed[j] && yw[j] > bo / 2 && yw[j] / (b / 2) <= ηfit]
    P = [_trapezoid(yw[j] / (b / 2), ηo, ηs, γs, γt) for j in fit]
    wts = [sqrt(sw.ye[j+1] - sw.ye[j]) for j in fit]
    # equality-constrained least squares in z = (p1..p3, a): w (Γ_fit(p) - a P) -> 0
    G0 = strip_gamma(x0)[fit]
    A = hcat(wts .* hcat([strip_gamma(Xk)[fit] for Xk in X]...), -wts .* P)
    r0 = -wts .* G0
    C = [[lift_ff(Xk) for Xk in X]' 0.0]
    d = [(CL - CLh * Sh / S) * S - lift_ff(x0)]
    z = [2A'A C'; C zeros(1, 1)] \ vcat(2A' * r0, d)
    p = z[1:3]
    θw = sum(p[k] * modes[k][1] for k in 1:3)       # wing strip incidences at zero body angle
    sol = solve(mwb; α = 0.0, θ = [θw])
    # The fit holds the far-field lift; fLo is built from near-field loads, which
    # differ by about 2 %. Rescale the incidences so the near-field lift is on target.
    Lnear(s) = body_forces(mwb, s).L + surface_loads(mwb, s, 1).L
    sol0 = (x = x0, α = 0.0, V∞ = sol.V∞)
    Ltarget = (CL - CLh * Sh / S) * S
    for _ in 1:3
        k = (Ltarget - Lnear(sol0)) / (Lnear(sol) - Lnear(sol0))
        p .*= k; θw .*= k
        sol = solve(mwb; α = 0.0, θ = [θw])
    end

    # near-field WB loads at cruise
    bf = body_forces(mwb, sol; xref = xref)
    wl = surface_loads(mwb, sol, 1)
    w2 = wts .^ 2; lk = wl.l[fit]
    po = sum(w2 .* lk .* P) / sum(w2 .* P .^ 2)      # trapezoid amplitude fitted to the spanload
    Ltrap_in = po * (bs - bo) / 2 * (1 + γs)          # exact trapezoid integrals, both halves
    Ltrap_out = po * (b - bs) / 2 * (γs + γt)
    dy = diff(sw.ye)
    sel(c) = [sw.exposed[j] && c(yw[j]) for j in 1:nsw]
    in_center, in_inner, in_outer = sel(y -> y <= bo / 2), sel(y -> bo / 2 < y <= bs / 2), sel(y -> y > bs / 2)
    Lcenter = bf.L + 2 * sum(wl.l[in_center] .* dy[in_center]; init = 0.0)
    Linner = 2 * sum(wl.l[in_inner] .* dy[in_inner])
    Louter = 2 * sum(wl.l[in_outer] .* dy[in_outer])
    fLo = (Lcenter + Linner - Ltrap_in) / (po * bo) - 1
    fLt = (Louter - Ltrap_out) / (2 * po * γt * co * λt)
    # alternative bookkeeping: the far-field minus near-field lift booked on the centre
    Lff = lift_trefftz(mwb, sol)
    fLo_far = fLo + (Lff - bf.L - wl.L) / (po * bo)

    # alpha derivatives: WB, WBT (tail at zero incidence; derivatives are linear) and BT
    t1 = time()
    mwbt = PanelModel(body, [sw, st]; Mach = Mach)
    t_extra = time() - t1
    nst = nstrips(st)
    Ltot(m, s) = body_forces(m, s).L + sum(surface_loads(m, s, k).L for k in eachindex(m.surfaces); init = 0.0)
    deriv(fn) = (fn(dα) - fn(-dα)) / (2dα)
    dLwb = deriv(a -> Ltot(mwb, solve(mwb; α = a, θ = [θw])))
    dLwbt = deriv(a -> Ltot(mwbt, solve(mwbt; α = a, θ = [θw, zeros(nst)])))
    dMf = deriv(a -> body_forces(mwb, solve(mwb; α = a, θ = [θw]); xref = xref).M)
    dLt = dLwbt - dLwb                 # tail increment in presence of wing and body
    dCLdα = dLwbt / S
    dCLhdCL = (dLt / Sh) / dCLdα
    β = sqrt(1 - Mach^2)
    tanL, tanLh = tand(Lw.sweep), tand(Lh.sweep)
    ratio = (β + 2 / Lw.AR) / (β + 2 / Lh.AR) * sqrt(β^2 + tanL^2) / sqrt(β^2 + tanLh^2)
    depsda_equiv = 1 - dCLhdCL / ratio
    depsda_phys = if diagnostics     # isolated tail + body, for the physical downwash gradient
        mbt = PanelModel(body, [st]; Mach = Mach)
        mb = PanelModel(body, LiftingSurface[]; Mach = Mach)
        dLbt = deriv(a -> Ltot(mbt, solve(mbt; α = a, θ = [zeros(nst)])))
        dLb = deriv(a -> body_forces(mb, solve(mb; α = a)).L)
        1 - dLt / (dLbt - dLb)
    else
        NaN
    end
    CMVf1 = dMf / dCLdα
    CLMf0 = CL - bf.M / CMVf1
    t_total = time() - t0

    return (fLo = fLo, fLo_far = fLo_far, fLt = fLt, dCLhdCL = dCLhdCL, depsda = depsda_equiv, depsda_phys = depsda_phys,
        CMVf1 = CMVf1, CLMf0 = CLMf0, po = po,
        Lbody = bf.L, Mbody = bf.M, Lwing = wl.L, Ltrefftz = lift_trefftz(mwb, sol),
        dCLdα = dCLdα, dCLwbdα = dLwb / S, twist = p, γs = γs, γt = γt, junction = (yjw, yjt),
        spanload = (y = wl.y, l = wl.l, exposed = sw.exposed), npanels = (mwb.N, mwbt.N),
        time_wb = t_wb, time_extra = t_extra, time_total = t_total, model = mwb, sol = sol)
end
