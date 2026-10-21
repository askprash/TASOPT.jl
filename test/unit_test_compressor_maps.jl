# Tests of the compressor-map switch (`compressor_maps` in [Propulsion.Turbomachinery]).
# Reference values for the analytic maps were produced by Fortran TASOPT 2.16 tfmap.f
# (ecmap, Ncmap) compiled with gfortran -fdefault-real-8, using the tfmap.inc coefficients.

@testset "Compressor maps" verbose = true begin
    E = TASOPT.engine

    @testset "Fortran 2.16 coefficients" begin
        # active `data` lines of tasopt2.16 tfmap.inc
        @test E.Cmapf_TASOPT216 == [3.50, 0.80, 0.03, 0.95, -0.50, 3.0, 6.0, 2.5, 15.0]
        @test E.Cmapl_TASOPT216 == [1.90, 1.00, 0.03, 0.95, -0.20, 3.0, 5.5, 0.5, 6.0]
        @test E.Cmaph_TASOPT216 == [1.75, 2.00, 0.03, 0.95, -0.35, 3.0, 5.0, 10.5, 3.0]
    end

    @testset "Analytic maps match Fortran ecmap/Ncmap" begin
        # (Cmap, pratio, mb, piD, epol0, piK, epK) => (eff, eff_pi, eff_mb, Nb, Nb_pi, Nb_mb)
        cases = [
            (E.Cmapf_TASOPT216, 1.5, 0.9, 1.685, 0.8948, 1.685, -0.077) =>
                (9.0904471135082821e-01, -7.7015841923737768e-02, 6.0627544623418386e-05,
                 8.8753187459751559e-01, 4.3009266627632065e-01, 4.0263635674891812e-01),
            (E.Cmapl_TASOPT216, 3.2, 0.95, 3.75, 0.88, 1.0, 0.0) =>
                (8.7922526059240247e-01, 7.2549879282181821e-03, -3.1008287446661821e-02,
                 9.2871107336494252e-01, 4.4892183197267906e-02, nothing),
            (E.Cmaph_TASOPT216, 9.0, 1.05, 8.0, 0.87, 1.0, 0.0) =>
                (8.6672851960015573e-01, -1.9228520965535876e-02, 1.9416698572414312e-01,
                 1.0321755711308722e+00, 2.1546918096345669e-02, nothing),
        ]
        for ((C, pr, mb, piD, e0, piK, eK), ref) in cases
            Nb, ep, Nb_pi, Nb_mb, ep_pi, ep_mb, Ng, Rg = E.compressor_speed_and_efficiency(
                E.CompressorMapOpt.Analytic, E.FanMap, C, pr, mb, piD, 1.0, 1.0, e0;
                piK = piK, epK = eK, Ng = 0.7, Rg = 1.9)
            @test ep ≈ ref[1] rtol = 1e-14
            @test ep_pi ≈ ref[2] rtol = 1e-12
            @test ep_mb ≈ ref[3] rtol = 1e-12
            @test Nb ≈ ref[4] rtol = 1e-14
            @test Nb_pi ≈ ref[5] rtol = 1e-12
            isnothing(ref[6]) || @test Nb_mb ≈ ref[6] rtol = 1e-12
            @test (Ng, Rg) == (0.7, 1.9) # R-line guesses pass through untouched
        end
        # design point: efficiency = epol0 + epK*(piD - piK), speed = NbD
        _, ep, _ = E.compressor_speed_and_efficiency(E.CompressorMapOpt.Analytic, E.FanMap,
            E.Cmapf_TASOPT216, 1.6, 1.0, 1.6, 1.0, 1.0, 0.9; piK = 1.685, epK = -0.077)
        @test ep ≈ 0.9 * (1 - 15.0 * (1 / 0.95 - 1)^6) - 0.077 * (1.6 - 1.685) rtol = 1e-12
    end

    @testset "Tabulated is the default and unchanged" begin
        args = (1.5, 0.9, 1.685, 1.0, 1.0, 0.8948)
        @test E.compressor_speed_and_efficiency(E.CompressorMapOpt.Tabulated, E.FanMap,
                  E.Cmapf_TASOPT216, args...; piK = 1.685, epK = -0.077) ==
              E.calculate_compressor_speed_and_efficiency(E.FanMap, args...)
        m = E.TurbofanModel("tf", identity, "w", identity, false)
        @test m.compressor_maps == E.CompressorMapOpt.Tabulated
    end

    @testset "TOML option and sizing" begin
        ac_tab = load_default_model()
        @test ac_tab.engine.model.compressor_maps == E.CompressorMapOpt.Tabulated

        toml = read(joinpath(TASOPT.__TASOPTroot__, "../example/defaults/default_input.toml"), String)
        toml = replace(toml, "compressor_maps = \"tabulated\"" => "compressor_maps = \"analytic\"")
        f = tempname() * ".toml"
        write(f, toml)
        ac = read_aircraft_model(f)
        @test ac.engine.model.compressor_maps == E.CompressorMapOpt.Analytic
        @test ac.pare[iepifK, ipcruise1, 1] == 1.685
        @test ac.pare[ieepfK, ipcruise1, 1] == -0.077

        size_aircraft!(ac, printiter = false)
        size_aircraft!(ac_tab, printiter = false)
        @test ac.is_sized[1]
        # the design (cruise) point sits on the map design point
        pare = ac.pare[:, :, 1]
        @test pare[ieepf, ipcruise1] ≈ pare[ieepolf, ipcruise1] rtol = 1e-6
        # an off-design climb point uses the analytic fan and LPC maps
        ip = ipclimb1 + 2
        epf, = E.ecmap(pare[iepif, ip], pare[iembf, ip], pare[iepifD, ip], pare[iembfD, ip],
                       E.Cmapf_TASOPT216, pare[ieepolf, ip], 1.685, -0.077)
        eplc, = E.ecmap(pare[iepilc, ip], pare[iemblc, ip], pare[iepilcD, ip], pare[iemblcD, ip],
                        E.Cmapl_TASOPT216, pare[ieepollc, ip], 1.0, 0.0)
        @test pare[ieepf, ip] ≈ epf rtol = 1e-10
        @test pare[ieeplc, ip] ≈ eplc rtol = 1e-10
        # and differs from the tabulated-map design
        @test !isapprox(ac.parg[igWfuel], ac_tab.parg[igWfuel], rtol = 1e-4)
    end
end
