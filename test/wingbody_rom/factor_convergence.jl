# Mesh convergence of the panel-derived factors on the default aircraft.
# Run: julia --project=. test/wingbody_rom/factor_convergence.jl
using TASOPT, Printf
include(__TASOPTindices__)
const A = TASOPT.aerodynamics
OUT = joinpath(@__DIR__, "..", "benchmark_results", "wingbody_rom")
ac = load_default_model(); size_aircraft!(ac; printiter = false)
M = ac.para[iaMach, ipcruise1, 1]
levels = [(name = "coarse", nx = 32, nθ = 12, nchord = 4, ninner = 4, nouter = 8),
          (name = "default", nx = 48, nθ = 16, nchord = 6, ninner = 6, nouter = 12),
          (name = "fine", nx = 72, nθ = 24, nchord = 8, ninner = 9, nouter = 18),
          (name = "finer", nx = 96, nθ = 32, nchord = 10, ninner = 12, nouter = 24)]
open(joinpath(OUT, "factor_convergence.csv"), "w") do io
    println(io, "level,npanels_WB,fduo,fdus,fdut,fLo,fLo_far,Lbody,fLt,dCLhdCL,depsda,depsda_phys,CMVf1,CLMf0,dCLdalpha,time_total_s")
    for L in levels
        mesh = A.fuselage_mesh(ac.fuselage; nx = L.nx, nθ = L.nθ)
        fdu = A.fuselage_overspeed(ac.fuselage, ac.wing, M; mesh = mesh)
        f = A.wingbody_factors(ac; nx = L.nx, nθ = L.nθ, nchord = L.nchord, ninner = L.ninner, nouter = L.nouter)
        @printf(io, "%s,%d,%.6f,%.6f,%.6f,%.5f,%.5f,%.4f,%.5f,%.5f,%.5f,%.5f,%.3f,%.4f,%.4f,%.2f\n", L.name, f.npanels[1],
            fdu..., f.fLo, f.fLo_far, f.Lbody, f.fLt, f.dCLhdCL, f.depsda, f.depsda_phys, f.CMVf1, f.CLMf0, f.dCLdα, f.time_total)
        @printf("%-8s N=%5d fdu=(%.4f %.4f %.4f) fLo=%.3f fLo_far=%.3f Lbody=%.3f Ltrefftz=%.3f fLt=%.3f dCLh/dCL=%.3f deps=%.3f CMVf1=%.1f  %.1fs\n",
            L.name, f.npanels[1], fdu..., f.fLo, f.fLo_far, f.Lbody, f.Ltrefftz, f.fLt, f.dCLhdCL, f.depsda, f.CMVf1, f.time_total)
    end
end
