# 3-D potential-flow model of a fuselage + lifting surfaces at subsonic Mach.
#
# * Bodies: constant-strength source quadrilaterals (Hess-Smith), flow
#   tangency at the panel centroids.
# * Lifting surfaces: planar horseshoe vortex lattice on the mean surface,
#   with flat trailing legs to x = +infinity.
# * Wing-body coupling: the lattice is continued through the body to the
#   symmetry plane. With `carry = :constant` (default) the carry-through strips
#   copy the circulation of the junction strip, so no vorticity is shed inside
#   the body; `carry = :tangency` imposes flow tangency there instead.
# * Compressibility: Prandtl-Glauert via the Goethert stretch x' = x/beta. The
#   stretched incompressible problem is solved with onset (1, 0, beta*tan(alpha))
#   and mapped back: u = u'/beta^2, (v, w) = (v', w')/beta, lift L = L'/beta,
#   pitching moment M = M'.
# * Symmetric flight: only y >= 0 is panelled; images are added for y < 0.
#
# All routines are generic in the number type so ForwardDiff duals pass through.

const INV4PI = 1 / (4π)

"""
    BodyMesh

Quadrilateral surface mesh of a closed body, y >= 0 half only. Vertices are
ordered so that `(v3-v1) x (v4-v2)` points out of the body.
"""
struct BodyMesh{T}
    v1::Vector{SVector{3,T}}
    v2::Vector{SVector{3,T}}
    v3::Vector{SVector{3,T}}
    v4::Vector{SVector{3,T}}
    centroid::Vector{SVector{3,T}}
    normal::Vector{SVector{3,T}}
    area::Vector{T}
end

function BodyMesh(v1, v2, v3, v4)
    T = eltype(eltype(v1))
    n = length(v1)
    c = Vector{SVector{3,T}}(undef, n)
    nn = similar(c)
    A = Vector{T}(undef, n)
    for i in 1:n
        d = cross(v3[i] - v1[i], v4[i] - v2[i])
        A[i] = norm(d) / 2
        nn[i] = d / norm(d)
        a1 = norm(cross(v2[i] - v1[i], v3[i] - v1[i]))
        a2 = norm(cross(v3[i] - v1[i], v4[i] - v1[i]))
        c[i] = (a1 * (v1[i] + v2[i] + v3[i]) + a2 * (v1[i] + v3[i] + v4[i])) / (3 * (a1 + a2))
    end
    return BodyMesh{T}(v1, v2, v3, v4, c, nn, A)
end

"""
    revolution_mesh(xs, rs; nθ = 16, zc = 0.0, section = θ -> (sin(θ), cos(θ)))

Half-body (y >= 0) mesh of a body whose cross-section at station `xs[i]` is
`rs[i]` times the unit `section(θ)`, θ running from 0 (top) to π (bottom), and
centred at height `zc`.
"""
function revolution_mesh(xs, rs; nθ::Int = 16, zc = 0.0, section = θ -> (sin(θ), cos(θ)))
    T = promote_type(eltype(xs), eltype(rs), typeof(zc))
    nx = length(xs) - 1
    P = Matrix{SVector{3,T}}(undef, nx + 1, nθ + 1)
    for i in 1:nx+1, k in 1:nθ+1
        θ = π * (k - 1) / nθ
        y, z = section(θ)
        P[i, k] = SVector{3,T}(xs[i], rs[i] * y, zc + rs[i] * z)
    end
    v1 = SVector{3,T}[]; v2 = similar(v1); v3 = similar(v1); v4 = similar(v1)
    for i in 1:nx, k in 1:nθ
        a, b, c, d = P[i, k], P[i+1, k], P[i+1, k+1], P[i, k+1]
        norm(cross(c - a, d - b)) > 0 || continue   # zero-area panel at a closed end
        push!(v1, a); push!(v2, b); push!(v3, c); push!(v4, d)
    end
    return BodyMesh(v1, v2, v3, v4)
end

"""
    LiftingSurface(ys, xle, chord; z = 0.0, nchord = 4, junction = 0.0, carry = :constant)

Planar lifting surface, y >= 0 half. Strip edges are at `ys` (from the
symmetry plane outwards) with leading-edge x `xle` and chord `chord` there.
Strips inboard of `junction` are inside the body (carry-through).
"""
struct LiftingSurface{T}
    ye::Vector{T}
    xle::Vector{T}
    chord::Vector{T}
    z::T
    nchord::Int
    tie::Vector{Int}          # strip whose circulation each strip carries
    exposed::Vector{Bool}
end

function LiftingSurface(ys, xle, chord; z = 0.0, nchord::Int = 4, junction = 0.0, carry::Symbol = :constant)
    T = promote_type(eltype(ys), eltype(xle), eltype(chord), typeof(z), typeof(junction))
    ns = length(ys) - 1
    ymid = [(ys[j] + ys[j+1]) / 2 for j in 1:ns]
    exposed = ymid .> junction
    jj = findfirst(exposed)
    tie = (carry == :constant) ? [exposed[j] ? j : jj for j in 1:ns] : collect(1:ns)
    return LiftingSurface{T}(collect(T, ys), collect(T, xle), collect(T, chord), T(z), nchord, tie, exposed)
end

nstrips(s::LiftingSurface) = length(s.ye) - 1

# ---------------------------------------------------------------------------
# Kernels (unit strength)

@inline function _tri_solid_angle(a, b, c)
    la, lb, lc = norm(a), norm(b), norm(c)
    num = dot(a, cross(b, c))
    den = la * lb * lc + dot(a, b) * lc + dot(a, c) * lb + dot(b, c) * la
    return 2 * atan(num, den)
end

"""
    source_quad_velocity(P, v1, v2, v3, v4, n; self = false)

Velocity at `P` induced by a unit-strength constant source on the planar
quadrilateral `v1..v4` with outward normal `n`. With `self = true`, `P` is the
panel's own centroid and the normal part is the limit σ/2 from outside.
"""
function source_quad_velocity(P, v1, v2, v3, v4, n; self::Bool = false)
    r1, r2, r3, r4 = P - v1, P - v2, P - v3, P - v4
    if self
        V = n / 2
    else
        Ω = _tri_solid_angle(r1, r2, r3) + _tri_solid_angle(r1, r3, r4)
        V = (Ω * INV4PI) * n
    end
    vs = (v1, v2, v3, v4); rs = (r1, r2, r3, r4)
    for i in 1:4
        j = i == 4 ? 1 : i + 1
        e = vs[j] - vs[i]
        d = norm(e)
        d > 0 || continue
        ri, rj = norm(rs[i]), norm(rs[j])
        # On the edge itself ri + rj = d and the velocity is log-singular; the floor
        # keeps it finite (round-off can otherwise make the argument negative).
        L = log(max(ri + rj - d, 1e-12 * (ri + rj + d)) / (ri + rj + d))
        V += (L * INV4PI / d) * cross(n, e)
    end
    return V
end

@inline function segment_velocity(P, A, B)
    r1 = P - A; r2 = P - B; r0 = B - A
    c = cross(r1, r2)
    c2 = dot(c, c)
    n1, n2 = norm(r1), norm(r2)
    (c2 > 1e-12 * dot(r0, r0) * dot(r0, r0) && n1 > 0 && n2 > 0) || return zero(c)
    return c * (INV4PI / c2 * dot(r0, r1 / n1 - r2 / n2))
end

# Semi-infinite vortex from A to infinity along the unit vector d.
@inline function semiinf_velocity(P, A, d)
    r = P - A
    c = cross(d, r)
    c2 = dot(c, c)
    nr = norm(r)
    (c2 > 1e-12 * nr^2 && nr > 0) || return zero(c)
    return c * (INV4PI / c2 * (1 + dot(d, r) / nr))
end

# Horseshoe: infinity -> TA -> A -> B -> TB -> infinity, wake along +x.
@inline function horseshoe_velocity(P, A, B, TA, TB)
    ex = SVector(one(eltype(A)), zero(eltype(A)), zero(eltype(A)))
    return -semiinf_velocity(P, TA, ex) + segment_velocity(P, TA, A) + segment_velocity(P, A, B) +
           segment_velocity(P, B, TB) + semiinf_velocity(P, TB, ex)
end

@inline mirror(p) = SVector(p[1], -p[2], p[3])

# ---------------------------------------------------------------------------
# Assembled model

struct LatticePanel{T}
    A::SVector{3,T}; B::SVector{3,T}; TA::SVector{3,T}; TB::SVector{3,T}
    cp::SVector{3,T}
    surf::Int; strip::Int; col::Int
end

"""
    PanelModel(body, surfaces; Mach = 0.0, symmetric = true)

Assembles and LU-factorises the coupled body + lattice problem in the
Goethert-stretched frame. `body` may be `nothing`.
"""
struct PanelModel{T,F}
    β::T
    body::Union{Nothing,BodyMesh{T}}      # stretched
    surfaces::Vector{LiftingSurface{T}}   # physical
    lat::Vector{LatticePanel{T}}          # stretched
    nb::Int
    N::Int
    Vbody::Array{T,3}    # (3, nb, N) velocity at body centroids per unknown
    Vmid::Array{T,3}     # (3, nlat, N) velocity at bound-vortex midpoints
    rows_lat::Vector{Int}                 # lattice panel index of each lattice equation
    F::F
end

_stretch(p, β) = SVector(p[1] / β, p[2], p[3])

function PanelModel(body, surfaces; Mach = 0.0)
    T = promote_type(typeof(Mach), body === nothing ? Float64 : eltype(body.area),
        (eltype(s.ye) for s in surfaces)...)
    β = sqrt(one(T) - Mach^2)
    bodyS = if body === nothing
        nothing
    else
        st = p -> _stretch(SVector{3,T}(p), β)
        BodyMesh(st.(body.v1), st.(body.v2), st.(body.v3), st.(body.v4))
    end
    surfs = [LiftingSurface{T}(T.(s.ye), T.(s.xle), T.(s.chord), T(s.z), s.nchord, s.tie, s.exposed) for s in surfaces]
    nb = bodyS === nothing ? 0 : length(bodyS.area)

    # lattice panels and unknown numbering
    lat = LatticePanel{T}[]
    rows_lat = Int[]
    col = nb
    for (is, s) in enumerate(surfs)
        nc = s.nchord
        first_col = Dict{Tuple{Int,Int},Int}()
        for j in 1:nstrips(s)
            if s.tie[j] == j
                for i in 1:nc
                    col += 1
                    first_col[(i, j)] = col
                end
            end
        end
        for j in 1:nstrips(s), i in 1:nc
            y1, y2 = s.ye[j], s.ye[j+1]
            pt(f, k) = _stretch(SVector{3,T}(s.xle[k] + f * s.chord[k], s.ye[k], s.z), β)
            f0 = (i - 1) / nc; df = 1 / nc
            A, B = pt(f0 + df / 4, j), pt(f0 + df / 4, j + 1)
            TA, TB = pt(one(T), j), pt(one(T), j + 1)
            xm = (s.xle[j] + s.xle[j+1]) / 2; cm = (s.chord[j] + s.chord[j+1]) / 2
            cp = _stretch(SVector{3,T}(xm + (f0 + 3df / 4) * cm, (y1 + y2) / 2, s.z), β)
            c = first_col[(i, s.tie[j])]
            push!(lat, LatticePanel{T}(A, B, TA, TB, cp, is, j, c))
            s.tie[j] == j && push!(rows_lat, length(lat))
        end
    end
    N = col
    @assert N == nb + length(rows_lat)

    Vbody = zeros(T, 3, nb, N)
    nl = length(lat)
    Vmid = zeros(T, 3, nl, N)
    Vcp = zeros(T, length(rows_lat), N)     # w at lattice control points

    # influence of every element at every evaluation point
    function add_influence!(P, out_idx, kind)
        for jb in 1:nb
            b = bodyS
            V = source_quad_velocity(P, b.v1[jb], b.v2[jb], b.v3[jb], b.v4[jb], b.normal[jb];
                self = (kind == :body && out_idx == jb)) +
                source_quad_velocity(P, mirror(b.v4[jb]), mirror(b.v3[jb]), mirror(b.v2[jb]),
                    mirror(b.v1[jb]), mirror(b.normal[jb]))
            _store!(V, out_idx, jb, kind)
        end
        for lp in lat
            V = horseshoe_velocity(P, lp.A, lp.B, lp.TA, lp.TB) -
                horseshoe_velocity(P, mirror(lp.A), mirror(lp.B), mirror(lp.TA), mirror(lp.TB))
            _store!(V, out_idx, lp.col, kind)
        end
    end
    function _store!(V, i, j, kind)
        if kind == :body
            Vbody[1, i, j] += V[1]; Vbody[2, i, j] += V[2]; Vbody[3, i, j] += V[3]
        elseif kind == :mid
            Vmid[1, i, j] += V[1]; Vmid[2, i, j] += V[2]; Vmid[3, i, j] += V[3]
        else
            Vcp[i, j] += V[3]
        end
    end
    for i in 1:nb
        add_influence!(bodyS.centroid[i], i, :body)
    end
    for (k, il) in enumerate(rows_lat)
        add_influence!(lat[il].cp, k, :cp)
    end
    for (k, lp) in enumerate(lat)
        add_influence!((lp.A + lp.B) / 2, k, :mid)
    end

    Amat = zeros(T, N, N)
    for i in 1:nb, j in 1:N
        n = bodyS.normal[i]
        Amat[i, j] = n[1] * Vbody[1, i, j] + n[2] * Vbody[2, i, j] + n[3] * Vbody[3, i, j]
    end
    Amat[nb+1:end, :] .= Vcp
    F = lu(Amat)
    return PanelModel{T,typeof(F)}(β, bodyS, surfs, lat, nb, N, Vbody, Vmid, rows_lat, F)
end

"""
    rhs(m; α = 0.0, θ = nothing)

Right-hand side for angle of attack `α` (rad) and strip incidences `θ`
(a vector per surface, rad, positive nose-up, small-angle; `nothing` for zero).
"""
function rhs(m::PanelModel{T}; α = 0.0, θ = nothing) where {T}
    R = promote_type(T, typeof(α), θ === nothing ? T : eltype(eltype(θ)))
    r = zeros(R, m.N)
    V∞ = SVector(one(R), zero(R), m.β * tan(α))
    for i in 1:m.nb
        r[i] = -dot(m.body.normal[i], V∞)
    end
    for (k, il) in enumerate(m.rows_lat)
        lp = m.lat[il]
        th = θ === nothing ? zero(R) : θ[lp.surf][lp.strip]
        r[m.nb+k] = -(V∞[3] + m.β * th)   # small-angle incidence keeps modes superposable
    end
    return r
end

"""
    solve(m; α = 0.0, θ = nothing)

Singularity strengths for one flight condition. Returns a named tuple with the
unknown vector `x`, `α` and the stretched onset velocity `V∞`.
"""
function solve(m::PanelModel; α = 0.0, θ = nothing)
    r = rhs(m; α = α, θ = θ)
    x = m.F \ r
    return (x = x, α = α, V∞ = SVector(one(eltype(x)), zero(eltype(x)), m.β * tan(α)))
end

# total stretched-frame velocity at body centroids
function _body_velocity_stretched(m, sol)
    x = sol.x
    return [sol.V∞ + SVector(sum(m.Vbody[1, i, j] * x[j] for j in 1:m.N),
                             sum(m.Vbody[2, i, j] * x[j] for j in 1:m.N),
                             sum(m.Vbody[3, i, j] * x[j] for j in 1:m.N)) for i in 1:m.nb]
end

_unstretch_velocity(Vp, m, V∞) = SVector(1 + (Vp[1] - V∞[1]) / m.β^2, (Vp[2] - V∞[2]) / m.β,
    (Vp[3] - V∞[3]) / m.β + V∞[3] / m.β)

"""
    body_surface_velocity(m, sol)

Physical velocity / V∞ at the body panel centroids (first-order Goethert mapping).
"""
body_surface_velocity(m, sol) = [_unstretch_velocity(V, m, sol.V∞) for V in _body_velocity_stretched(m, sol)]

"""
    perturbation_velocity(m, sol, P)

Physical perturbation velocity / V∞ (u, v, w) at the physical point `P`.
"""
function perturbation_velocity(m::PanelModel, sol, P)
    Ps = _stretch(P, m.β)
    x = sol.x
    V = zero(SVector{3,eltype(x)})
    if m.nb > 0
        b = m.body
        for jb in 1:m.nb
            V += x[jb] * (source_quad_velocity(Ps, b.v1[jb], b.v2[jb], b.v3[jb], b.v4[jb], b.normal[jb]) +
                          source_quad_velocity(Ps, mirror(b.v4[jb]), mirror(b.v3[jb]), mirror(b.v2[jb]),
                              mirror(b.v1[jb]), mirror(b.normal[jb])))
        end
    end
    for lp in m.lat
        V += x[lp.col] * (horseshoe_velocity(Ps, lp.A, lp.B, lp.TA, lp.TB) -
                          horseshoe_velocity(Ps, mirror(lp.A), mirror(lp.B), mirror(lp.TA), mirror(lp.TB)))
    end
    return SVector(V[1] / m.β^2, V[2] / m.β, V[3] / m.β)
end

"""
    body_forces(m, sol; xref = 0.0, xmax = Inf)

Pressure force on the whole body (both halves), divided by q∞: lift `L`
(m²) and pitching moment `M` about x = `xref` (m³, nose-up positive).
Only panels with physical centroid x < `xmax` are included.
"""
function body_forces(m::PanelModel, sol; xref = 0.0, xmax = Inf)
    V = _body_velocity_stretched(m, sol)
    q2 = dot(sol.V∞, sol.V∞)
    b = m.body
    Fz = zero(eltype(sol.x)); My = zero(Fz)
    xr = xref / m.β
    for i in 1:m.nb
        b.centroid[i][1] * m.β < xmax || continue
        Cp = 1 - dot(V[i], V[i]) / q2
        dF = -Cp * b.area[i] * b.normal[i]
        c = b.centroid[i]
        Fz += dF[3]
        My += c[3] * dF[1] / m.β^2 - (c[1] - xr) * dF[3]
    end
    return (L = 2 * Fz / m.β, M = 2 * My)
end

"""
    surface_loads(m, sol, is; xref = 0.0)

Kutta-Joukowski loads on surface `is` (both halves), divided by q∞. Returns
strip centres `y`, lift per unit span `l` (m), circulation per strip `Γ`
(stretched frame), the exposed lift `L`, the lift including carry-through
strips `Lall`, and the exposed pitching moment `M` about `xref`.
"""
function surface_loads(m::PanelModel, sol, is::Int; xref = 0.0)
    s = m.surfaces[is]
    ns = nstrips(s)
    x = sol.x
    T = eltype(x)
    l = zeros(T, ns); Γs = zeros(T, ns)
    L = zero(T); Lall = zero(T); M = zero(T)
    q2 = dot(sol.V∞, sol.V∞)
    xr = xref / m.β
    for (k, lp) in enumerate(m.lat)
        lp.surf == is || continue
        V = sol.V∞ + SVector(sum(m.Vmid[1, k, j] * x[j] for j in 1:m.N),
                             sum(m.Vmid[2, k, j] * x[j] for j in 1:m.N),
                             sum(m.Vmid[3, k, j] * x[j] for j in 1:m.N))
        Γ = x[lp.col]
        F = 2 * Γ * cross(V, lp.B - lp.A) / q2
        Fz = F[3] / m.β
        j = lp.strip
        Γs[j] += Γ
        l[j] += Fz / (s.ye[j+1] - s.ye[j])
        Lall += 2 * Fz
        if s.exposed[j]
            L += 2 * Fz
            M += -2 * ((lp.A[1] + lp.B[1]) / 2 - xr) * F[3]
        end
    end
    y = [(s.ye[j] + s.ye[j+1]) / 2 for j in 1:ns]
    return (y = y, l = l, Γ = Γs, L = L, Lall = Lall, M = M)
end

"""
    lift_trefftz(m, sol)

Far-field lift / q∞ of all surfaces, ρ V ∫ Γ dy over the full span.
"""
function lift_trefftz(m::PanelModel, sol)
    x = sol.x
    L = zero(eltype(x))
    for lp in m.lat
        L += 2 * 2 * x[lp.col] * (lp.B[2] - lp.A[2])
    end
    return L / m.β
end

"""
    span_efficiency(m, sol)

Trefftz-plane span efficiency of the whole trailing-vortex system (planar
projection), `e = (L/q)² / (π b² Di/q)` with b the span of surface 1.
"""
function span_efficiency(m::PanelModel, sol)
    x = sol.x
    T = eltype(x)
    # trailing vortex positions and strengths in the Trefftz plane (y, z)
    ys = T[]; zs = T[]; gs = T[]
    for lp in m.lat
        Γ = x[lp.col]
        push!(ys, lp.A[2]); push!(zs, lp.A[3]); push!(gs, -Γ)
        push!(ys, lp.B[2]); push!(zs, lp.B[3]); push!(gs, Γ)
    end
    Di = zero(T)
    for lp in m.lat
        yc = (lp.A[2] + lp.B[2]) / 2; zc = lp.A[3]
        w = zero(T)
        for k in eachindex(ys), sgn in (1, -1)
            dy = yc - sgn * ys[k]; dz = zc - zs[k]
            w += sgn * gs[k] / (2π) * dy / (dy^2 + dz^2)
        end
        Di += -2 * 2 * x[lp.col] * w * (lp.B[2] - lp.A[2]) / 2
    end
    L = lift_trefftz(m, sol) * m.β
    b = 2 * m.surfaces[1].ye[end]
    return L^2 / (π * b^2 * Di)
end
