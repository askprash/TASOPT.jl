"""
opt737_aero.jl

Non-dimensional cruise aerodynamics of the optimized 737-800-class design from the Fortran
parity study, for context next to the CRM comparison.

The design is the best NLopt BOBYQA optimum in
test/benchmark_results/parity/opt_analytic/runs.json (start 3, analytic compressor maps),
re-sized here from `example/737_parity_input.toml` with the same variable mapping as
`set_design!` in test/benchmark_optimizers_fair.jl.

Outputs (test/benchmark_results/crm_comparison/tasopt/):
  opt737_cruise.csv     trimmed start-of-cruise drag breakdown
  opt737_dragrise.csv   CD vs Mach at the cruise CL (CLh held at its trimmed value)

Run (from the repository root):
  julia --project=test/optimizer_bench test/crm_comparison/opt737_aero.jl
"""

using TASOPT
using Printf

include(__TASOPTindices__)
const aero = TASOPT.aerodynamics

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const OUTDIR = joinpath(ROOT, "test", "benchmark_results", "crm_comparison", "tasopt")
const INPUT_TOML = joinpath(ROOT, "example", "737_parity_input.toml")

# x_best of run NLopt_BOBYQA_s3 in parity/opt_analytic/runs.json:
# [CL, AR, sweep, hboxo, hboxs, λt, rcls, rclt, alt_m, Tt4CR, Tt4TO]
const X_BEST = [0.5684444687640906, 10.57492714136919, 27.08657980870393, 0.1487254633026645,
                0.12714948589660946, 0.14472274629757045, 1.3365291756270619, 1.3073188997661909,
                10640.558284621953, 1400.7359145759997, 1646.8038415499773]

function load_analytic()
    ac = read_aircraft_model(INPUT_TOML)
    m = ac.engine.model
    ac.engine.model = TASOPT.engine.TurbofanModel(m.model_name, m.enginecalc!, m.weight_model_name,
        m.engineweight!, m.has_BLI_cores, TASOPT.engine.CompressorMapOpt.Analytic)
    return ac
end

"Same mapping as `set_design!` in test/benchmark_optimizers_fair.jl."
function set_design!(ac, x)
    ac.para[iaCL, ipclimb1+1:ipdescentn-1, 1] .= x[1]
    ac.wing.layout.AR = x[2]
    ac.wing.layout.sweep = x[3]
    ac.htail.layout.sweep = x[3]
    ac.wing.inboard.cross_section.thickness_to_chord = x[4]
    ac.wing.outboard.cross_section.thickness_to_chord = x[5]
    ac.wing.outboard.λ = max(x[6], 0.1)
    ac.para[iarcls, ipclimb1+1:ipdescentn-1, 1] .= x[7]
    ac.para[iarclt, ipclimb1+1:ipdescentn-1, 1] .= x[8]
    ac.para[iaalt, ipcruise1, 1] = x[9]
    ac.pare[ieTt4, ipcruise1:ipcruisen, 1] .= x[10]
    ac.pare[ieTt4, ipstatic:iptakeoff, 1] .= x[11]
end

function breakdown(ac, ip)
    p = view(ac.para, :, ip, 1)
    w = ac.wing
    S, b = w.layout.S, w.layout.span
    AR = b^2 / S
    CL, CD, CDi = p[iaCL], p[iaCD], p[iaCDi]
    return (M=p[iaMach], CL=CL, CLh=p[iaCLh], CD=CD, CDi=CDi, e=p[iaspaneff],
            CDwing=p[iaCDwing], CDwing_fric=p[iacdfw], CDwing_pres=p[iacdpw],
            CDfuse=p[iaCDfuse], CDhtail=p[iaCDhtail], CDvtail=p[iaCDvtail], CDnace=p[iaCDnace],
            CDp=CD - CDi, CDp_ideal=CD - CL^2 / (π * AR), LD=CL / CD,
            AR=AR, sweep=w.layout.sweep, S=S, span=b,
            Re_MAC=p[iaReunit] * w.mean_aero_chord, MAC=w.mean_aero_chord,
            toc_root=w.inboard.cross_section.thickness_to_chord,
            toc_break=w.outboard.cross_section.thickness_to_chord,
            clpo=p[iaclpo], clps=p[iaclps], clpt=p[iaclpt], alt_m=p[iaalt])
end

function write_csv(path, rows)
    ks = keys(first(rows))
    open(path, "w") do io
        println(io, join(string.(ks), ","))
        for r in rows
            println(io, join([@sprintf("%.6g", v) for v in values(r)], ","))
        end
    end
    println("wrote ", relpath(path, ROOT))
end

function main()
    mkpath(OUTDIR)
    ac = load_analytic()
    set_design!(ac, X_BEST)
    size_aircraft!(ac; printiter=false)
    ip = ipcruise1
    r = breakdown(ac, ip)
    write_csv(joinpath(OUTDIR, "opt737_cruise.csv"), [r])
    @printf("737 opt cruise: M %.3f CL %.4f CD %.5f CDi %.5f e %.4f L/D %.2f Re_MAC %.3g\n",
            r.M, r.CL, r.CD, r.CDi, r.e, r.LD, r.Re_MAC)

    # Mach sweep at the cruise CL and altitude; fuselage BL recomputed at each Mach
    rows = []
    for M in 0.70:0.005:0.86
        a = deepcopy(ac)
        p = view(a.para, :, ip, 1)
        p[iaReunit] *= M / p[iaMach]
        p[iaMach] = M
        aero.fuselage_drag!(a.fuselage, view(a.parm, :, 1), view(a.para, :, :, 1), ip)
        aero.aircraft_drag!(a, 1, ip, true)
        push!(rows, breakdown(a, ip))
    end
    write_csv(joinpath(OUTDIR, "opt737_dragrise.csv"), rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
