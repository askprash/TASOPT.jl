"""
Tests for the wing-body factor extraction (`src/aero/wingbody_factors.jl`)
on the default TASOPT aircraft.
"""

using Test
using TASOPT
using LinearAlgebra
using StaticArrays
const wbf = TASOPT.aerodynamics
include(TASOPT.__TASOPTindices__)

@testset "Wing-body factors from the panel model" verbose = true begin
    ac = load_default_model()
    size_aircraft!(ac; printiter = false)
    fuse, wing, htail = ac.fuselage, ac.wing, ac.htail
    R = fuse.layout.cross_section.radius
    dR = fuse.layout.cross_section.bubble_lower_downward_shift

    @testset "Fuselage geometry" begin
        body = wbf.fuselage_mesh(fuse)
        # closed half body: the normals of the half body plus its image sum to zero
        nA = sum(body.normal .* body.area)
        @test abs(nA[1]) < 1e-3 * sum(body.area) && abs(nA[3]) < 1e-3 * sum(body.area)
        # half-body cross-section area at mid cylinder = (πR² + 2R dR)/2
        @test wbf.body_halfwidth(fuse, 0.5 * (fuse.layout.x_start_cylinder + fuse.layout.x_end_cylinder), 0.0) ≈ R
        @test wbf.body_halfwidth(fuse, fuse.layout.x_end_cylinder, -dR / 2) ≈ R
        @test wbf.body_halfwidth(fuse, fuse.layout.x_end_cylinder, -R - dR - 0.01) == 0
    end

    M = ac.para[iaMach, ipcruise1, 1]
    @testset "Fuselage overspeed at the wing" begin
        fduo, fdus, fdut = wbf.fuselage_overspeed(fuse, wing, M)
        @test 0 < fdut < fdus < fduo < 0.1
    end

    f = wbf.wingbody_factors(ac)
    @testset "TASOPT loading model reproduces the panel lift" begin
        b, bo, bs = wing.layout.span, wing.layout.root_span, wing.layout.break_span
        ηo, ηs = bo / b, bs / b
        Ko = wing.layout.root_chord / b
        Kp = ηo * (1 + f.fLo) + 0.5 * (1 + f.γs) * (ηs - ηo) + 0.5 * (f.γs + f.γt) * (1 - ηs) +
             2 * f.fLt * Ko * f.γt * wing.outboard.λ
        @test f.po * b * Kp ≈ f.Lbody + f.Lwing rtol = 1e-10
    end

    @testset "Downwash factor is consistent with TASOPT's tail-slope formula" begin
        β = sqrt(1 - M^2)
        tL, tLh = tand(wing.layout.sweep), tand(htail.layout.sweep)
        AR, ARh = wing.layout.AR, htail.layout.AR
        dCLhdCL = (β + 2 / AR) / (β + 2 / ARh) * sqrt(β^2 + tL^2) / sqrt(β^2 + tLh^2) * (1 - f.depsda)
        @test dCLhdCL ≈ f.dCLhdCL rtol = 1e-12
    end

    @testset "Physical sanity at the cruise point" begin
        S, Sh = wing.layout.S, htail.layout.S
        CL, CLh = ac.para[iaCL, ipcruise1, 1], ac.para[iaCLh, ipcruise1, 1]
        # near-field (body pressure + wing Kutta-Joukowski) within 3 % of the target lift
        @test f.Lbody + f.Lwing ≈ (CL - CLh * Sh / S) * S rtol = 0.03
        @test f.fLt < 0                  # lift rolls off at the tip
        @test 0 < f.depsda_phys < 1
        @test f.CMVf1 > 0                # fuselage moment is destabilising
    end
end
