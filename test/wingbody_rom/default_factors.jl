# Panel-derived factors and spanload for the default aircraft at start of cruise.
# Run: julia --project=. test/wingbody_rom/default_factors.jl
using TASOPT, Printf
include(__TASOPTindices__)
const A = TASOPT.aerodynamics
OUT = joinpath(@__DIR__, "..", "benchmark_results", "wingbody_rom")
ac = load_default_model(); size_aircraft!(ac; printiter = false)
M = ac.para[iaMach, ipcruise1, 1]
f = A.wingbody_factors(ac)
fdu = A.fuselage_overspeed(ac.fuselage, ac.wing, M)
w = ac.wing
b, bo, bs = w.layout.span, w.layout.root_span, w.layout.break_span
open(joinpath(OUT, "default_spanload.csv"), "w") do io
    println(io, "eta,l_over_po,exposed,trapezoid")
    for (y, l, e) in zip(f.spanload.y, f.spanload.l, f.spanload.exposed)
        η = 2y / b
        tr = η < bo / b ? NaN : A._trapezoid(η, bo / b, bs / b, f.γs, f.γt)
        @printf(io, "%.5f,%.5f,%d,%.5f\n", η, l / f.po, e, tr)
    end
end
open(joinpath(OUT, "default_factors.csv"), "w") do io
    println(io, "factor,default,panel")
    rows = [("fduo", ac.para[iafduo, ipcruise1, 1], fdu[1]), ("fdus", ac.para[iafdus, ipcruise1, 1], fdu[2]),
            ("fdut", ac.para[iafdut, ipcruise1, 1], fdu[3]), ("fLo", w.fuse_lift_carryover, f.fLo),
            ("fLt", w.tip_lift_loss, f.fLt), ("dCLhdCL", ac.parg[igdCLhdCL], f.dCLhdCL),
            ("depsda", ac.htail.downwash_factor, f.depsda), ("depsda_phys", NaN, f.depsda_phys),
            ("CMVf1_m3", ac.parg[igCMVf1], f.CMVf1), ("CLMf0", ac.parg[igCLMf0], f.CLMf0),
            ("body_lift_fraction", NaN, f.Lbody / (f.Lbody + f.Lwing))]
    for r in rows
        @printf(io, "%s,%.5f,%.5f\n", r...)
        @printf("%-18s default %9.4f  panel %9.4f\n", r...)
    end
end
