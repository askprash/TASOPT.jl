"""
opt737_mperp.jl

Compare the BOBYQA optima of the 737-800-class problem with and without the CRM-calibrated
compressibility onset (crm_mperp_calibration.jl).

For each optimizer result directory, the best of the 4 starts is re-sized from
`example/737_parity_input.toml` (analytic maps, Fortran allowables, as in the optimizer runs)
with that run's calibration, and evaluated at the start of cruise:
  * design variables, fuel burn, WMTO, cruise CD and L/D;
  * Mdd at the cruise CL: CD (trimmed CLh held) first 20 counts above CD(M 0.70), Reynolds
    number scaled with Mach at the cruise altitude, as in opt737_aero.jl; and cruise M − Mdd.
The baseline optimum is also re-sized with each calibration switched on, to give the cost of
the late onset at a fixed design.

Run (from the repository root), after the optimizer runs:
  julia --project=test/optimizer_bench test/crm_comparison/opt737_mperp.jl
Output: test/benchmark_results/parity/opt_mperp_comparison.csv
"""

using TASOPT
using Printf

include(__TASOPTindices__)
const aero = TASOPT.aerodynamics

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const PARITY = joinpath(ROOT, "test", "benchmark_results", "parity")
const INPUT_TOML = joinpath(ROOT, "example", "737_parity_input.toml")
const COUNT = 1e-4

# calibrated values from tasopt_crm_mperp_calibration.csv, as passed to the optimizer runs
const CASES = [
    (name="baseline", dir="opt_analytic", offset=0.0, exponent=1.0),
    (name="offset", dir="opt_analytic_mperp_offset", offset=0.0304, exponent=1.0),
    (name="exponent", dir="opt_analytic_mperp_exponent", offset=0.0, exponent=0.7869),
]

"Same aircraft as load_aircraft() in benchmark_optimizers_fair.jl with analytic maps and Fortran allowables."
function load_ac(offset, exponent)
    ac = read_aircraft_model(INPUT_TOML)
    m = ac.engine.model
    ac.engine.model = TASOPT.engine.TurbofanModel(m.model_name, m.enginecalc!, m.weight_model_name,
        m.engineweight!, m.has_BLI_cores, TASOPT.engine.CompressorMapOpt.Analytic)
    ac.fuselage.floor.material.τmax = ac.fuselage.floor.material.σmax
    for tail in (ac.htail, ac.vtail), sec in (tail.inboard, tail.outboard)
        sec.caps.material.σmax = ac.wing.inboard.caps.material.σmax
        sec.webs.material.τmax = ac.wing.inboard.webs.material.τmax
    end
    ac.wing.Mperp_offset = offset
    ac.wing.Mperp_sweep_exponent = exponent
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

"Best run (lowest f_best) in a runs.json written by benchmark_optimizers_fair.jl."
function best_run(dir)
    best = (f=Inf, x=Float64[], run="")
    for line in eachline(joinpath(PARITY, dir, "runs.json"))
        m = match(r"\"run\":\"([^\"]+)\".*\"f_best\":([^,]+),.*\"x_best\":\[([^\]]*)\]", line)
        m === nothing && continue
        f = parse(Float64, m[2])
        f < best.f && (best = (f=f, x=parse.(Float64, split(m[3], ",")), run=m[1]))
    end
    return best
end

lininterp(x, y, x0) = (i = clamp(searchsortedlast(x, x0), 1, length(x) - 1);
                       y[i] + (y[i+1] - y[i]) * (x0 - x[i]) / (x[i+1] - x[i]))

function mdd_plus(M, CD; dcounts=20.0, M0=0.70)
    d = CD .- lininterp(M, CD, M0) .- dcounts * COUNT
    for i in 2:length(M)
        M[i] > M0 && d[i] >= 0 > d[i-1] && return M[i-1] + (M[i] - M[i-1]) * (-d[i-1]) / (d[i] - d[i-1])
    end
    return NaN
end

"Cruise-CL Mach sweep of the sized aircraft (fuselage BL recomputed at each Mach)."
function cruise_mdd(ac; ip=ipcruise1)
    Ms = collect(0.70:0.0025:0.90)
    CD = map(Ms) do M
        a = deepcopy(ac)
        p = view(a.para, :, ip, 1)
        p[iaReunit] *= M / p[iaMach]
        p[iaMach] = M
        aero.fuselage_drag!(a.fuselage, view(a.parm, :, 1), view(a.para, :, :, 1), ip)
        aero.aircraft_drag!(a, 1, ip, true)
        p[iaCD]
    end
    return mdd_plus(Ms, CD), lininterp(Ms, CD, 0.70)
end

function evaluate(case, x; label=case.name, run="")
    ac = load_ac(case.offset, case.exponent)
    set_design!(ac, x)
    size_aircraft!(ac; printiter=false)
    p = view(ac.para, :, ipcruise1, 1)
    Mdd, CD70 = cruise_mdd(ac)
    w = ac.wing
    con = (span=w.span / w.layout.max_span - 1, lBF=ac.parm[imlBF, 1] / ac.parg[iglBFmax] - 1,
           fuel=ac.parg[igWfuel] / (ac.parg[igrWfmax] * ac.parg[igWfmax]) - 1)
    return (case=label, run=run, Mperp_offset=case.offset, Mperp_sweep_exponent=case.exponent,
            Wfuel_N=ac.parg[igWfuel], WMTO_N=ac.parg[igWMTO],
            CL=x[1], AR=x[2], sweep_deg=x[3], toc_root=x[4], toc_break=x[5], lambdat=x[6],
            rcls=x[7], rclt=x[8], alt_m=p[iaalt], Tt4CR_K=x[10], Tt4TO_K=x[11],
            span_m=w.layout.span, S_m2=w.layout.S,
            M=p[iaMach], CD=p[iaCD], CDi=p[iaCDi], CDwing=p[iaCDwing], CDwing_pres=p[iacdpw],
            LD=p[iaCL] / p[iaCD], CD_M070=CD70, Mdd=Mdd, M_minus_Mdd=p[iaMach] - Mdd,
            span_viol=con.span, lBF_viol=con.lBF, fuel_viol=con.fuel)
end

function main()
    rows = []
    xbase = best_run(CASES[1].dir).x
    for c in CASES
        b = best_run(c.dir)
        push!(rows, evaluate(c, b.x; run=b.run))
        @printf("%-26s f* %.1f  Wfuel %.1f  Mdd %.4f  M-Mdd %+.4f\n", c.name, b.f, rows[end].Wfuel_N,
                rows[end].Mdd, rows[end].M_minus_Mdd)
    end
    # the baseline optimum, re-sized with each calibration on
    for c in CASES[2:end]
        push!(rows, evaluate(c, xbase; label="baseline design, $(c.name) calibration", run="opt_analytic best"))
        @printf("%-26s Wfuel %.1f  Mdd %.4f  M-Mdd %+.4f\n", rows[end].case, rows[end].Wfuel_N,
                rows[end].Mdd, rows[end].M_minus_Mdd)
    end
    path = joinpath(PARITY, "opt_mperp_comparison.csv")
    open(path, "w") do io
        println(io, join(string.(keys(first(rows))), ","))
        for r in rows
            println(io, join([v isa AbstractFloat ? @sprintf("%.6g", v) : "\"$v\"" for v in values(r)], ","))
        end
    end
    println("wrote ", relpath(path, ROOT))
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
