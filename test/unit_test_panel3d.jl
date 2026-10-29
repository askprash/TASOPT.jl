"""
Unit tests for the 3-D wing-body panel model (`src/aero/panel3d.jl`).

Each test compares against an analytic potential-flow result, so a pass
means the kernels, symmetry images, compressibility mapping and force
integration are right, not just self-consistent.
"""

using Test
using TASOPT
using LinearAlgebra
using StaticArrays
using ForwardDiff
const p3 = TASOPT.aerodynamics

# Prolate spheroid (semi-axes a along x, b) potential-flow constants.
function spheroid_constants(a, b)
    e = sqrt(1 - (b / a)^2)
    L = log((1 + e) / (1 - e))
    α0 = 2 * (1 - e^2) / e^3 * (L / 2 - e)
    β0 = 1 / e^2 - (1 - e^2) / (2 * e^3) * L
    k1 = α0 / (2 - α0)          # axial apparent-mass factor
    k2 = β0 / (2 - β0)          # transverse apparent-mass factor
    return (; α0, k1, k2, umax = 2 / (2 - α0))
end

spheroid_mesh(a, b; nx = 40, nθ = 16) = p3.revolution_mesh(
    [a * (-cos(π * t)) for t in range(0, 1, length = nx + 1)],
    [b * sin(π * t) for t in range(0, 1, length = nx + 1)]; nθ = nθ)

@testset "3-D wing-body panel model" verbose = true begin

    @testset "Source quad far field is a point source" begin
        v = (SA[-0.5, -0.5, 0.0], SA[0.5, -0.5, 0.0], SA[0.5, 0.5, 0.0], SA[-0.5, 0.5, 0.0])
        n = SA[0.0, 0.0, 1.0]
        for P in (SA[20.0, 3.0, 5.0], SA[-15.0, 0.0, -10.0], SA[0.0, 25.0, 0.1])
            V = p3.source_quad_velocity(P, v..., n)
            Vpt = P / (4π * norm(P)^3)
            @test V ≈ Vpt rtol = 2e-3
        end
        # Just above the panel centre the normal velocity is sigma/2.
        @test p3.source_quad_velocity(SA[0.0, 0.0, 1e-7], v..., n)[3] ≈ 0.5 rtol = 1e-4
    end

    @testset "Source quad stays finite for a point on a panel edge" begin
        # A collocation point exactly on another panel's edge makes the edge-log
        # argument (ri + rj - d)/(ri + rj + d) round to zero or below; the kernel
        # must return a finite velocity, not -Inf or a DomainError.
        quads = ((SA[0.0, 0.0, 0.0], SA[0.3, 0.1, 0.0], SA[0.35, 0.7, 0.05], SA[-0.1, 0.6, 0.02]),
                 (SA[1.0, 2.0, 3.0], SA[1.7, 2.1, 3.3], SA[1.9, 2.9, 3.1], SA[0.9, 2.8, 2.9]))
        for v in quads
            n = normalize(cross(v[3] - v[1], v[4] - v[2]))
            for k in 1:4, t in (0.1, 0.37, 0.5, 0.83)
                P = v[k] + t * (v[k == 4 ? 1 : k + 1] - v[k])
                @test all(isfinite, p3.source_quad_velocity(P, v..., n))
            end
        end
    end

    @testset "Sphere: surface speed 1.5 sin(theta)" begin
        body = spheroid_mesh(1.0, 1.0; nx = 40, nθ = 20)
        m = p3.PanelModel(body, p3.LiftingSurface[]; Mach = 0.0)
        sol = p3.solve(m; α = 0.0)
        V = p3.body_surface_velocity(m, sol)
        θ = [acos(clamp(-c[1] / norm(c), -1, 1)) for c in body.centroid]
        err = norm.(V) .- 1.5 .* sin.(θ)
        @test maximum(abs.(err)) < 0.015            # worst panels sit at the poles
        @test sqrt(sum(abs2, err) / length(err)) < 0.005
    end

    @testset "Prolate spheroid: axial overspeed and Goethert rule" begin
        a, b = 5.0, 0.5   # fineness 10, about a transport fuselage
        sc = spheroid_constants(a, b)
        body = spheroid_mesh(a, b; nx = 60, nθ = 12)
        ieq = argmin(abs.(getindex.(body.centroid, 1)))   # a panel at the equator
        m0 = p3.PanelModel(body, p3.LiftingSurface[]; Mach = 0.0)
        u_eq = p3.body_surface_velocity(m0, p3.solve(m0; α = 0.0))[ieq][1] - 1
        @test u_eq ≈ sc.umax - 1 rtol = 0.02
        # Compressible: Goethert rule, u(M) = u_inc(body stretched by 1/beta) / beta^2
        M = 0.8; β = sqrt(1 - M^2)
        scM = spheroid_constants(a / β, b)
        mM = p3.PanelModel(body, p3.LiftingSurface[]; Mach = M)
        uM = p3.body_surface_velocity(mM, p3.solve(mM; α = 0.0))[ieq][1] - 1
        @test uM ≈ (scM.umax - 1) / β^2 rtol = 0.03
    end

    @testset "Prolate spheroid: Munk moment" begin
        a, b = 4.0, 0.5
        sc = spheroid_constants(a, b)
        Vol = 4π / 3 * a * b^2
        α = deg2rad(4.0)
        body = spheroid_mesh(a, b; nx = 60, nθ = 16)
        m = p3.PanelModel(body, p3.LiftingSurface[]; Mach = 0.0)
        f = p3.body_forces(m, p3.solve(m; α = α); xref = 0.0)
        # nose-up (destabilising) pure couple, M/q = Vol (k2-k1) sin 2alpha
        @test f.M ≈ Vol * (sc.k2 - sc.k1) * sin(2α) rtol = 0.03
        @test abs(f.L) < 0.01 * abs(f.M) / a   # closed body in uniform flow: no lift
    end

    @testset "Elliptic wing: lift slope, span efficiency, Prandtl-Glauert" begin
        AR, b = 8.0, 8.0
        S = b^2 / AR
        function elliptic(; stretch = 1.0)
            c0 = 4S / (π * b)
            ys = [b / 2 * sin(π / 2 * t) for t in range(0, 1, length = 31)]
            cs = [c0 * sqrt(max(1 - (2y / b)^2, 0.0)) + 1e-3 for y in ys]
            p3.LiftingSurface(ys, -0.25 .* cs .* stretch, cs .* stretch; z = 0.0, nchord = 6)
        end
        α = deg2rad(2.0)
        m = p3.PanelModel(nothing, [elliptic()]; Mach = 0.0)
        sol = p3.solve(m; α = α)
        L = p3.lift_trefftz(m, sol)
        # Helmbold's formula is itself approximate (about 2-3 % high for
        # elliptic planforms against lifting-surface theory)
        @test L / S / α ≈ 2π * AR / (2 + sqrt(AR^2 + 4)) rtol = 0.03
        @test L / S / α < 2π * AR / (AR + 2)               # below lifting line
        @test p3.surface_loads(m, sol, 1).L ≈ L rtol = 0.01  # near field = far field
        @test 0.98 < p3.span_efficiency(m, sol) < 1.03
        # Prandtl-Glauert: CL(M) equals the incompressible CL of the wing
        # stretched by 1/beta at incidence beta*alpha, divided by beta
        M = 0.7; β = sqrt(1 - M^2)
        mM = p3.PanelModel(nothing, [elliptic()]; Mach = M)
        mS = p3.PanelModel(nothing, [elliptic(stretch = 1 / β)]; Mach = 0.0)
        @test p3.lift_trefftz(mM, p3.solve(mM; α = α)) ≈
              p3.lift_trefftz(mS, p3.solve(mS; α = atan(β * tan(α)))) / β rtol = 1e-8
    end

    @testset "Slender wing-body interference (Pitts, Nielsen and Kaattari)" begin
        # Slender delta wing on a cylinder, tau = R/s. Slender-body theory:
        # K_W(B) + K_B(W) = (1 + tau)^2, with K_W(B) below. Lifts are normalised
        # by the exposed panels joined together, and the body lift is the
        # interference part up to the wing trailing edge.
        R, s, cr, nc = 0.3, 1.0, 20.0, 16
        τ = R / s
        KWB = 2 / π * ((1 + τ^4) * (atan((1 / τ - τ) / 2) / 2 + π / 4) -
                       τ^2 * ((1 / τ - τ) + 2 * atan(τ))) / (1 - τ)^2
        xs = vcat(range(-10.0, -6.0, length = 9), range(-5.0, cr, length = 40), range(cr, cr + 30, length = 16)[2:end])
        rs = [x < -6 ? R * sqrt(max(1 - ((x + 6) / 4)^2, 0.0)) : R for x in xs]
        rs[end] = 0.0
        body = p3.revolution_mesh(xs, rs; nθ = 16)
        tip(t) = R + (s - R) * (1 - cos(π / 2 * t))
        ys = vcat(range(0, R, length = 4), [tip(t) for t in range(0, 1, length = 21)[2:end]])
        wb = p3.LiftingSurface(ys, cr .* ys ./ s, cr .* (1 .- ys ./ s) .+ 1e-3; nchord = nc, junction = R)
        ye = [tip(t) for t in range(0, 1, length = 21)] .- R
        we = p3.LiftingSurface(ye, cr .* (ye .+ R) ./ s, cr .* (1 .- (ye .+ R) ./ s) .+ 1e-3; nchord = nc)
        α = deg2rad(1.0)
        mwb = p3.PanelModel(body, [wb]); swb = p3.solve(mwb; α = α)
        mb = p3.PanelModel(body, p3.LiftingSurface[]); sb = p3.solve(mb; α = α)
        me = p3.PanelModel(nothing, [we])
        LW = p3.lift_trefftz(me, p3.solve(me; α = α))
        LWB = p3.surface_loads(mwb, swb, 1).L
        LBW = p3.body_forces(mwb, swb; xmax = cr).L - p3.body_forces(mb, sb; xmax = cr).L
        @test LWB / LW ≈ KWB rtol = 0.01
        # Known bias of the constant-circulation carry-through: body carry-over lift
        # 9-20 % above slender-body theory (research log, Entry 5). Pinned here so a
        # change in it shows up, not tuned to pass.
        KBW = (1 + τ)^2 - KWB
        @test 1.0 < LBW / LW / KBW < 1.25
    end

    @testset "Compressible Munk moment (Goethert + Lamb)" begin
        a, b, M, α = 4.0, 0.5, 0.7, deg2rad(3.0)
        β = sqrt(1 - M^2)
        sc = spheroid_constants(a / β, b)              # stretched spheroid
        αs = atan(β * tan(α))
        m = p3.PanelModel(spheroid_mesh(a, b; nx = 60, nθ = 16), p3.LiftingSurface[]; Mach = M)
        f = p3.body_forces(m, p3.solve(m; α = α))
        @test f.M ≈ 4π / 3 * (a / β) * b^2 * (sc.k2 - sc.k1) * sin(2αs) rtol = 0.03
    end

    @testset "Incidence and angle of attack are equivalent on a lone wing" begin
        ys = collect(range(0, 4.0, length = 13))
        w = p3.LiftingSurface(ys, 0.1 .* ys, fill(1.0, 13) .- 0.1 .* ys ./ 4; nchord = 4)
        m = p3.PanelModel(nothing, [w]; Mach = 0.6)
        a = 1e-3
        Lα = p3.lift_trefftz(m, p3.solve(m; α = a))
        Lθ = p3.lift_trefftz(m, p3.solve(m; α = 0.0, θ = [fill(a, 12)]))
        @test Lθ ≈ Lα rtol = 1e-6
        @test p3.lift_trefftz(m, p3.solve(m; α = 0.0, θ = [fill(2a, 12)])) ≈ 2Lθ rtol = 1e-12
    end

    @testset "Moment transfer M(x1) = M(0) + x1 L, body and wing, M = 0.7" begin
        body = spheroid_mesh(4.0, 0.5; nx = 30, nθ = 8)
        ys = collect(range(0, 4.0, length = 13))
        w = p3.LiftingSurface(ys, -0.5 .+ 0.3 .* ys, fill(1.0, 13); z = -0.2, nchord = 4, junction = 0.45)
        m = p3.PanelModel(body, [w]; Mach = 0.7)
        s = p3.solve(m; α = deg2rad(2.0))
        b0, b1 = p3.body_forces(m, s; xref = 0.0), p3.body_forces(m, s; xref = 1.3)
        w0, w1 = p3.surface_loads(m, s, 1; xref = 0.0), p3.surface_loads(m, s, 1; xref = 1.3)
        @test b1.M ≈ b0.M + 1.3 * b0.L rtol = 1e-10
        @test w1.M ≈ w0.M + 1.3 * w0.L rtol = 1e-10
    end
    @testset "ForwardDiff through mesh, assembly and LU" begin
        # d(equator overspeed)/d(radius) of a compressible spheroid: AD vs central FD
        u(b) = (m = p3.PanelModel(spheroid_mesh(4.0, b; nx = 24, nθ = 8), p3.LiftingSurface[]; Mach = 0.6);
                p3.perturbation_velocity(m, p3.solve(m; α = 0.0), SA[0.0, 0.0, 1.5])[1])
        h = 1e-5
        @test ForwardDiff.derivative(u, 0.5) ≈ (u(0.5 + h) - u(0.5 - h)) / 2h rtol = 1e-5
    end
end
