"""
Tests for panel-updated wing-body factors inside aircraft sizing
(`src/sizing/wingbody_rom.jl`). A coarse panel mesh keeps them quick.
"""

using Test
using TASOPT
include(TASOPT.__TASOPTindices__)

@testset "Panel-updated factors in sizing" verbose = true begin
    ac = load_default_model()
    size_aircraft!(ac; printiter = false)
    mesh = (nx = 32, nθ = 12, nchord = 4, ninner = 4, nouter = 8)

    @testset "Default path is untouched by the hook" begin
        a1, a2 = deepcopy(ac), deepcopy(ac)
        size_aircraft!(a1; printiter = false)
        size_aircraft!(a2; printiter = false, aero_update! = nothing)
        @test a2.parm[imPFEI] == a1.parm[imPFEI]
    end

    @testset "Outer fixed point: the factors in use match the panel model at the final design" begin
        a = deepcopy(ac)
        rom = TASOPT.WingBodyROM(mode = :outer, mesh = mesh)
        hist = TASOPT.size_aircraft_wingbody!(a, rom; tol = 2e-4)
        @test length(hist) <= 4                       # converges in a few sizing passes
        Ffresh = TASOPT.panel_factor_vector(a; mesh = mesh)
        @test TASOPT.factor_error(Ffresh, TASOPT.current_factor_vector(a)) < 2e-4
    end

    @testset "Trust-region ROM re-solves only when the design moves" begin
        a = deepcopy(ac)
        rom = TASOPT.WingBodyROM(mode = :trust, radius = 0.05, mesh = mesh)
        TASOPT.size_aircraft_wingbody!(a, rom)
        n1 = rom.nsolves
        @test n1 >= 1
        TASOPT.size_aircraft_wingbody!(a, rom)        # same design: ROM answers alone
        @test rom.nsolves == n1
        a.wing.layout.AR *= 1.2                       # outside the trust radius
        TASOPT.size_aircraft_wingbody!(a, rom)
        @test rom.nsolves > n1
    end

    @testset "Calibrated ROM keeps the input factors at the reference design" begin
        a = deepcopy(ac)
        rom = TASOPT.WingBodyROM(mode = :trust, mesh = mesh)
        TASOPT.calibrate!(rom, a)                   # offset = input - panel at this design
        TASOPT.size_aircraft_wingbody!(a, rom)
        @test TASOPT.factor_error(TASOPT.current_factor_vector(a), TASOPT.current_factor_vector(ac)) < 2e-4
        @test a.parm[imPFEI] ≈ ac.parm[imPFEI] rtol = 5e-4
    end
end
