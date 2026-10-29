# Effect of replacing each hand-set factor by its panel value, one at a time,
# on the default aircraft; fLt and fLo bookkeeping bands; overspeed at the
# junction; and the fuselage moment slope on TASOPT's own wide-body geometry.
# Run: julia --project=. test/wingbody_rom/panel_vs_default.jl
using TASOPT, Printf
include(__TASOPTindices__)
const A = TASOPT.aerodynamics
const OUT = joinpath(@__DIR__, "..", "benchmark_results", "wingbody_rom")

ac0 = load_default_model(); size_aircraft!(ac0; printiter = false); size_aircraft!(ac0; printiter = false)
M = ac0.para[iaMach, ipcruise1, 1]
f = A.wingbody_factors(ac0)
fdu = A.fuselage_overspeed(ac0.fuselage, ac0.wing, M)
fLt_band = [A.wingbody_factors(ac0; ηfit = η, diagnostics = false).fLt for η in (0.85, 0.90, 0.95)]

# overspeed at the side of the body at wing height (0.1 m outside), chord-averaged
w = ac0.wing
body = A.fuselage_mesh(ac0.fuselage; nθ = 24)
mb = A.PanelModel(body, A.LiftingSurface[]; Mach = M); sb = A.solve(mb)
xle = w.layout.box_x - w.layout.spar_box_x_c * w.layout.root_chord
yj = A.body_halfwidth(ac0.fuselage, xle + 0.5w.layout.root_chord, w.layout.z)
fdu_junction = sum(A.perturbation_velocity(mb, sb, A.SVector(xle + t * w.layout.root_chord, yj + 0.1, w.layout.z))[1]
                   for t in range(0.05, 0.95, length = 9)) / 9

out(a) = (PFEI = a.parm[imPFEI], Wwing = a.wing.weight, Sh = a.htail.layout.S, CDw = a.para[iaCDwing, ipcruise1, 1],
          xw = a.wing.layout.box_x)
b = out(ac0)
function sized(set!)
    a = deepcopy(ac0); set!(a); size_aircraft!(a; printiter = false); out(a)
end
F = TASOPT.current_factor_vector(ac0)
Fp = [fdu..., f.fLo, f.fLt, f.depsda, f.CMVf1, f.CLMf0]
cases = [
    ("overspeed fdu (3)", a -> (a.para[iafduo, :, :] .= fdu[1]; a.para[iafdus, :, :] .= fdu[2]; a.para[iafdut, :, :] .= fdu[3])),
    ("fLo near-field", a -> a.wing.fuse_lift_carryover = f.fLo),
    ("fLo far-field", a -> a.wing.fuse_lift_carryover = f.fLo_far),
    ("fLt etafit 0.85", a -> a.wing.tip_lift_loss = fLt_band[1]),
    ("fLt etafit 0.90", a -> a.wing.tip_lift_loss = fLt_band[2]),
    ("fLt etafit 0.95", a -> a.wing.tip_lift_loss = fLt_band[3]),
    ("depsda", a -> a.htail.downwash_factor = f.depsda),
    ("CMVf1", a -> a.parg[igCMVf1] = f.CMVf1),
    ("CLMf0", a -> a.parg[igCLMf0] = f.CLMf0),
    ("CMVf1 + CLMf0", a -> (a.parg[igCMVf1] = f.CMVf1; a.parg[igCLMf0] = f.CLMf0)),
    ("all, fLo near-field", a -> TASOPT.apply_factor_vector!(a, Fp)),
    ("all, fLo far-field", a -> TASOPT.apply_factor_vector!(a, [Fp[1:3]..., f.fLo_far, Fp[5:end]...])),
]
open(joinpath(OUT, "panel_vs_default.csv"), "w") do io
    println(io, "case,PFEI_pct,Wwing_pct,Sh_pct,CDwing_cts,xwbox_m")
    for (name, set!) in cases
        o = sized(set!)
        @printf(io, "%s,%.3f,%.3f,%.3f,%.2f,%.3f\n", name, 100(o.PFEI / b.PFEI - 1), 100(o.Wwing / b.Wwing - 1),
            100(o.Sh / b.Sh - 1), 1e4(o.CDw - b.CDw), o.xw - b.xw)
        @printf("%-22s PFEI %+.3f %%  Wwing %+.2f %%  Sh %+.2f %%  CDwing %+.2f cts\n", name,
            100(o.PFEI / b.PFEI - 1), 100(o.Wwing / b.Wwing - 1), 100(o.Sh / b.Sh - 1), 1e4(o.CDw - b.CDw))
    end
end
@printf("fdu at bo/2: %s; at junction (y=%.2f m): %.5f\n", string(round.(fdu, digits = 5)), yj, fdu_junction)
@printf("fLo %.4f (far-field booking %.4f); fLt over etafit 0.85/0.90/0.95: %s\n", f.fLo, f.fLo_far, string(round.(fLt_band, digits = 3)))

# wide-body: TASOPT's own wide-body geometry against its input CMVf1
aw = read_aircraft_model(joinpath(TASOPT.__TASOPTroot__, "..", "example", "defaults", "default_wide.toml"))
size_aircraft!(aw; printiter = false)
fw = A.wingbody_factors(aw; diagnostics = false)
fduw = A.fuselage_overspeed(aw.fuselage, aw.wing, aw.para[iaMach, ipcruise1, 1])
open(joinpath(OUT, "widebody_factors.csv"), "w") do io
    println(io, "factor,default_input,panel")
    for (n, d, p) in (("fduo", aw.para[iafduo, ipcruise1, 1], fduw[1]), ("fdus", aw.para[iafdus, ipcruise1, 1], fduw[2]),
                      ("fdut", aw.para[iafdut, ipcruise1, 1], fduw[3]), ("fLo", aw.wing.fuse_lift_carryover, fw.fLo),
                      ("fLo_far", NaN, fw.fLo_far), ("fLt", aw.wing.tip_lift_loss, fw.fLt),
                      ("depsda", aw.htail.downwash_factor, fw.depsda), ("CMVf1_m3", aw.parg[igCMVf1], fw.CMVf1),
                      ("fuselage_length_m", aw.fuselage.layout.x_end - aw.fuselage.layout.x_nose, NaN))
        @printf(io, "%s,%.5f,%.5f\n", n, d, p)
        @printf("wide-body %-18s input %9.4f panel %9.4f\n", n, d, p)
    end
end
