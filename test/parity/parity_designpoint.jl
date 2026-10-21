"""
parity_designpoint.jl

Design-point parity check between TASOPT.jl and Fortran TASOPT 2.16.

The Fortran reference is a single sizing of `runs/737/737_opt_compare.tas` with `Lopt = F`
(the optimizer starting point of `test/benchmark_optimizers_fair.jl`). Its output file,
`fortran_737_parity.out`, is saved next to this study's results. The Julia input is
`example/737_parity_input.toml`, whose inputs were reconciled with that run file.

Julia cases:
  tabulated  default pyCycle compressor maps
  analytic   Drela's analytic ecmap/Ncmap maps with the Fortran 2.16 coefficients
Each case also sets the floor-beam shear allowable and the tail allowables to the Fortran
values (see `fortran_allowables!`), which the TOML input cannot express.

Run (from the repository root):
  julia --project=test/optimizer_bench test/parity/parity_designpoint.jl [case ...]
Environment variables:
  TASOPT_PARITY_OUT       output directory (default test/benchmark_results/parity)
  TASOPT_PARITY_FORTRAN   Fortran .out file (default <out>/fortran_737_parity.out)
  TASOPT_PARITY_TAG       suffix for the output file names (default none)

Outputs (in the output directory): julia_<case>.tsv (extracted quantities, SI units),
fortran.tsv, and compare_<case>.md (side-by-side table with relative differences).
"""

using TASOPT
using Printf

include(__TASOPTindices__)

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const INPUT_TOML = joinpath(ROOT, "example", "737_parity_input.toml")
const OUTDIR = get(ENV, "TASOPT_PARITY_OUT", joinpath(ROOT, "test", "benchmark_results", "parity"))
const FORTRAN_OUT = get(ENV, "TASOPT_PARITY_FORTRAN", joinpath(OUTDIR, "fortran_737_parity.out"))
const TAG = get(ENV, "TASOPT_PARITY_TAG", "")

# Fortran output units (output.f uses lb_N = 1/4.44822 and exact ft, in)
const LB = 4.44822
const FT = 0.3048
const INCH = 0.0254
const KT = 1852.0 / 3600.0

# Julia does not run the engine at the takeoff (V2) and cutback points, which Fortran
# computes for its noise and output tables only; they are left out.
const PTS = ["ST", "B1", "B2", "B3", "B4", "B5", "C1", "C2", "D1", "D2", "D3", "D4", "D5"]
const IPS = [ipstatic, ipclimb1, ipclimb1 + 1, ipclimb1 + 2, ipclimb1 + 3,
             ipclimbn, ipcruise1, ipcruisen, ipdescent1, ipdescent1 + 1, ipdescent1 + 2,
             ipdescent1 + 3, ipdescentn]

# ── Quantities: (key, unit, Julia getter) ─────────────────────────
# Engine quantities at cruise are at ipcruise1 (Fortran "C1"), per engine where Fortran is.
function julia_quantities(ac, niter)
    parg, parm = ac.parg, ac.parm[:, 1]
    para, pare = ac.para[:, :, 1], ac.pare[:, :, 1]
    wing, fuse, lg = ac.wing, ac.fuselage, ac.landing_gear
    c1 = ipcruise1
    Wbox = wing.inboard.webs.weight.W + wing.inboard.caps.weight.W
    q = Pair{String,Float64}[
        "WMTO" => parg[igWMTO],
        "Wfuel" => parg[igWfuel],
        "Wpay" => parg[igWpay],
        "Wempty" => parg[igWMTO] - parg[igWfuel] - parg[igWpay],
        "Wfuse" => fuse.weight,
        "Wwing" => wing.weight,
        "Whtail" => ac.htail.weight,
        "Wvtail" => ac.vtail.weight,
        "Weng" => parg[igWeng],
        "Webare" => parg[igWebare],
        "Wnace" => parg[igWnace],
        "Whpesys" => parg[igWMTO] * fuse.HPE_sys.W,
        "Wlgnose" => lg.nose_gear.weight.W,
        "Wlgmain" => lg.main_gear.weight.W,
        "Wfix" => fuse.fixed.W,
        "Wapu" => fuse.APU.W,
        "Wpadd" => fuse.added_payload.W,
        "Wshell" => fuse.shell.weight.W,
        "Wcone" => fuse.cone.weight.W,
        "Whbend" => fuse.bendingmaterial_h.weight.W,
        "Wvbend" => fuse.bendingmaterial_v.weight.W,
        "Wwindow" => fuse.window.W,
        "Winsul" => fuse.insulation.W,
        "Wfloor" => fuse.floor.weight.W,
        "Wseat" => fuse.seat.W,
        "Wcap" => wing.inboard.caps.weight.W,
        "Wweb" => wing.inboard.webs.weight.W,
        "Wbox" => Wbox,
        "span" => wing.layout.span,
        "S" => wing.layout.S,
        "AR" => wing.layout.AR,
        "sweep" => wing.layout.sweep,
        "co" => wing.layout.root_chord,
        "Sh" => ac.htail.layout.S,
        "Sv" => ac.vtail.layout.S,
        "xwbox" => wing.layout.box_x,
        "dfan" => parg[igdfan],
        # Fortran mission.f:979 definition: Wburn*hfuel/(Wpay*R) [kJ/kg-km], hfuel from the
        # cruise engine call. Julia's own parm[imPFEI] divides by gee and uses fuelLHV.
        "PFEI" => parg[igWfuel] / (1 + parg[igfreserve]) * pare[iehfuel, c1] / (parg[igWpay] * parm[imRange]),
        "PFEI_julia" => parm[imPFEI],
        "Tt4_CR" => pare[ieTt4, c1],
        "Tt4_TO" => pare[ieTt4, iptakeoff],
        "OPR_CR" => pare[ieOPR, c1],
        "BPR_CR" => pare[ieBPR, c1],
        "FPR_CR" => pare[iepif, c1],
        "TSFC_CR" => pare[ieTSFC, c1] * 3600.0,
        "Fe_CR" => pare[ieFe, c1],
        "mcore_CR" => pare[iemcore, c1],
        "mfuel_CR" => pare[iemfuel, c1] / parg[igneng],
        "hfuel" => pare[iehfuel, c1],
        "fc_CR" => pare[iefc, c1],
        "Tt3_CR" => pare[ieTt3, c1],
        "pt3_CR" => pare[iept3, c1],
        "Tt41_CR" => pare[ieTt41, c1],
        "Tt45_CR" => pare[ieTt45, c1],
        "Tt49_CR" => pare[ieTt49, c1],
        "LoD_CR" => para[iaCL, c1] / para[iaCD, c1],
        "CL_CR" => para[iaCL, c1],
        "CD_CR" => para[iaCD, c1],
        "CDi_CR" => para[iaCDi, c1],
        "CDfuse_CR" => para[iaCDfuse, c1],
        "CDwing_CR" => para[iaCDwing, c1],
        "CDhtail_CR" => para[iaCDhtail, c1],
        "CDvtail_CR" => para[iaCDvtail, c1],
        "CDnace_CR" => para[iaCDnace, c1],
        "spaneff_CR" => para[iaspaneff, c1],
        "alt_CR2" => para[iaalt, ipcruisen],
        "F_TO" => parm[imFTO],
        "V2" => parm[imV2],
        "l1" => parm[iml1],
        "lTO" => parm[imlTO],
        "lBF" => parm[imlBF],
        "weight_iterations" => niter,
    ]
    for (p, ip) in zip(PTS, IPS)
        push!(q, "TSFC_$p" => pare[ieTSFC, ip] * 3600.0)
        push!(q, "Tt4_$p" => pare[ieTt4, ip])
        push!(q, "WoWMTO_$p" => para[iafracW, ip])
    end
    return q
end

# ── Fortran .out parser ────────────────────────────────────────────
num(s) = parse(Float64, replace(s, "D" => "E"))

"First number after `=` on the first line starting with `label` (after line `from`)."
function fval(lines, label; from = 1)
    for i in from:length(lines)
        l = lstrip(lines[i])
        if startswith(l, label)
            m = match(r"[=+]\s*([-+0-9.Ee]+)", l[length(label)+1:end])
            m === nothing || return num(m.captures[1])
        end
    end
    error("Fortran output: label not found: $label")
end

function fortran_quantities(file)
    lines = readlines(file)
    w(l) = fval(lines, l) * LB
    iprof = findfirst(contains("Mission profile summary"), lines)
    prof = Dict{String,Vector{Float64}}()
    for l in lines[iprof:iprof+20]
        m = match(r"^\s*([A-Z][A-Z0-9]):\s+(.*)$", l)
        m === nothing && continue
        v = num.(split(m.captures[2]))
        length(v) == 14 && (prof[m.captures[1]] = v)
    end
    # columns: R h t VTAS Mach CL L/D' W/WMTO W/WTO Tt4 M2 mdotf TSFC' gamma
    ic1 = findfirst(contains("C1:  Cruise1"), lines)
    c1(l) = fval(lines, "C1: " * l; from = ic1)
    q = Pair{String,Float64}[
        "WMTO" => w("WMTO"),
        "Wfuel" => w("Wfuel"),
        "Wpay" => w("Wpay"),
        "Wempty" => w("Wempty"),
        "Wfuse" => w("Wfuse"),
        "Wwing" => w("Wwing"),
        "Whtail" => w("Whtail"),
        "Wvtail" => w("Wvtail"),
        "Weng" => w("Weng"),
        "Webare" => w("Webare"),
        "Wnace" => w("Wnace"),
        "Whpesys" => w("Whpesys"),
        "Wlgnose" => w("Wlgnose"),
        "Wlgmain" => w("Wlgmain"),
        "Wfix" => w("Wfix"),
        "Wapu" => w("Wapu"),
        "Wpadd" => w("Wpadd"),
        "Wshell" => w("Wshell"),
        "Wcone" => w("Wcone"),
        "Whbend" => w("Whbend"),
        "Wvbend" => w("Wvbend"),
        "Wwindow" => w("Wwindow"),
        "Winsul" => w("Winsul"),
        "Wfloor" => w("Wfloor"),
        "Wseat" => w("Wseat"),
        "Wcap" => w("Wcap"),
        "Wweb" => w("Wweb"),
        "Wbox" => w("Wcap") + w("Wweb"),
        "span" => fval(lines, "b ") * FT,
        "S" => fval(lines, "S ") * FT^2,
        "AR" => fval(lines, "AR "),
        "sweep" => fval(lines, "sweep "),
        "co" => fval(lines, "co ") * FT,
        "Sh" => fval(lines, "Sh ") * FT^2,
        "Sv" => fval(lines, "Sv ") * FT^2,
        "xwbox" => fval(lines, "xwbox") * FT,
        "dfan" => fval(lines, "dfan") * INCH,
        "PFEI" => fval(lines, "PFEI"),
        "Tt4_CR" => prof["C1"][10],
        "Tt4_TO" => prof["TO"][10],
        "OPR_CR" => c1("OPR"),
        "BPR_CR" => c1("BPR"),
        "FPR_CR" => c1("FPR"),
        "TSFC_CR" => c1("TSFC"),
        "Fe_CR" => c1("Feng") * 1e3,
        "mcore_CR" => c1("mcore"),
        "mfuel_CR" => c1("mfuel"),
        "hfuel" => c1("hfuel") * 1e6,
        "fc_CR" => c1("fc"),
        "LoD_CR" => c1("L/D"),
        "CL_CR" => c1("CL "),
        "CD_CR" => c1("CD "),
        "CDi_CR" => c1("CDi"),
        "CDfuse_CR" => c1("CDfuse"),
        "CDwing_CR" => c1("CDwing"),
        "CDhtail_CR" => c1("CDhtail"),
        "CDvtail_CR" => c1("CDvtail"),
        "CDnace_CR" => c1("CDnace"),
        "spaneff_CR" => c1("e "),
        "alt_CR2" => prof["C2"][2] * FT,
        "F_TO" => fval(lines, "F_TO") * LB,
        "V2" => fval(lines, "V_2") * KT,
        "l1" => fval(lines, "l_1") * FT,
        "lTO" => fval(lines, "l_TO") * FT,
        "lBF" => fval(lines, "l_BF") * FT,
    ]
    # station table of the C1 block: loc Tt pt cpt R gamma
    for (loc, key) in (("3", "3"), ("41", "41"), ("45", "45"), ("49", "49"))
        i = findfirst(l -> occursin(Regex("^\\s+$loc\\s+[0-9.]+\\s+[0-9.]+\\s+[0-9.]+"), l), lines[ic1:end])
        v = num.(split(lines[ic1+i-1]))
        push!(q, "Tt$(key)_CR" => v[2])
        key == "3" && push!(q, "pt3_CR" => v[3] * 1e3)
    end
    # weight iterations: rows of the first iteration table in the Litprint log are not in
    # the .out file; the count is passed in from the saved run log.
    for p in PTS
        push!(q, "TSFC_$p" => prof[p][13])
        push!(q, "Tt4_$p" => prof[p][10])
        push!(q, "WoWMTO_$p" => prof[p][8])
    end
    return q
end

"Weight-iteration count of the Fortran run: rows of the first iteration table in its log."
function fortran_iterations(logfile)
    isfile(logfile) || return NaN
    lines = readlines(logfile)
    i = findfirst(contains("iterw"), lines)
    n = 0
    for l in lines[i+1:end]
        occursin(r"^\s+\d+\s+[-0-9.]", l) || break
        n += 1
    end
    return float(n)
end

# ── Julia runs ─────────────────────────────────────────────────────
function set_maps!(ac, opt)
    m = ac.engine.model
    ac.engine.model = TASOPT.engine.TurbofanModel(m.model_name, m.enginecalc!, m.weight_model_name,
                                                  m.engineweight!, m.has_BLI_cores, opt)
    return ac
end

"""
Allowables a TOML alloy cannot express:
* floor beams: fusew.f sets taufloor = sigbend (a TOML alloy ties tau to sigma);
* tails: wsize.f:273-281 uses the wing cap/web allowables for both tails, while the Julia
  tails keep the default alloy (no TOML key).
"""
function fortran_allowables!(ac)
    ac.fuselage.floor.material.τmax = ac.fuselage.floor.material.σmax
    for tail in (ac.htail, ac.vtail), sec in (tail.inboard, tail.outboard)
        sec.caps.material.σmax = ac.wing.inboard.caps.material.σmax
        sec.webs.material.τmax = ac.wing.inboard.webs.material.τmax
    end
    return ac
end

"Read the parity input, select the compressor maps for `case` and size. Returns (ac, niter)."
function size_case(case; logfile = tempname())
    ac = read_aircraft_model(INPUT_TOML)
    opt = case == "tabulated" ? TASOPT.engine.CompressorMapOpt.Tabulated :
          case == "analytic" ? TASOPT.engine.CompressorMapOpt.Analytic :
          error("unknown case $case")
    set_maps!(ac, opt)
    fortran_allowables!(ac)
    t = @elapsed open(logfile, "w") do io
        redirect_stdout(io) do
            size_aircraft!(ac, iter = 50, printiter = true)
        end
    end
    niter = count(l -> occursin(r"^\s+\d+\s+[-+]", l), readlines(logfile))
    @printf("%-10s sized in %.2f s, %d weight iterations\n", case, t, niter)
    return ac, niter
end

function run_case(case)
    ac, niter = size_case(case; logfile = joinpath(OUTDIR, "julia_$(case)$(TAG)_iterations.log"))
    return julia_quantities(ac, float(niter))
end

function write_tsv(file, q)
    open(file, "w") do io
        println(io, "quantity\tvalue")
        for (k, v) in q
            println(io, k, "\t", repr(v))
        end
    end
end

function compare_md(file, case, qj, qf)
    df = Dict(qf)
    open(file, "w") do io
        println(io, "| quantity | Fortran 2.16 | Julia ($case) | rel. diff |")
        println(io, "|---|---:|---:|---:|")
        for (k, vj) in qj
            haskey(df, k) || continue
            vf = df[k]
            rd = vf == 0 ? NaN : (vj - vf) / abs(vf)
            @printf(io, "| %s | %.6g | %.6g | %+.3f%% |\n", k, vf, vj, 100rd)
        end
    end
end

function main(cases)
    mkpath(OUTDIR)
    qf = fortran_quantities(FORTRAN_OUT)
    push!(qf, "weight_iterations" => fortran_iterations(replace(FORTRAN_OUT, ".out" => ".log")))
    write_tsv(joinpath(OUTDIR, "fortran.tsv"), qf)
    for case in cases
        qj = run_case(case)
        write_tsv(joinpath(OUTDIR, "julia_$(case)$(TAG).tsv"), qj)
        compare_md(joinpath(OUTDIR, "compare_$(case)$(TAG).md"), case, qj, qf)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? ["tabulated", "analytic"] : ARGS)
end
