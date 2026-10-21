"""
parity_attribution.jl

Attributes the remaining analytic-map differences between TASOPT.jl and Fortran TASOPT 2.16
to individual model differences by switching on Fortran-equivalent behaviour one item at a
time. The switches are environment-variable guards added by `fortran_equivalence.patch`;
they are NOT part of TASOPT.jl. Apply the patch in a scratch checkout, never in `src`:

  git worktree add --detach /tmp/tasopt_fx HEAD
  cd /tmp/tasopt_fx && git apply test/parity/fortran_equivalence.patch
  julia --project=test/optimizer_bench test/parity/parity_attribution.jl

Switches (each reproduces the Fortran 2.16 statement cited):
  PF_WINGLOAD   wing bending load from Nlift*WMTO (wsize.f:913-916) instead of the
                start-of-cruise weight plus buoyancy, BW (size_aircraft.jl:341)
  PF_XENG       engine stays at its input x location (balance.f never writes igxeng) instead
                of moving with the wing box (balance.jl:664-666)
  PF_INSUL      insulation area uses 2*pi*R*lshell (fusew.f:105-106) instead of the full
                perimeter 2*pi*R + 2*dRfuse (fuselage_geometry.jl:232-234)
  PF_BENDCLAMP  no clamp at zero on the fuselage bending-material areas (fusew.f:206-207,
                243-245) where fuseW.jl:158-159,199-201 clamps
  PF_NFWEB      shell bending inertia keeps the 8*nfweb*cos(theta)*(dR/2)*R term with nfweb = 1
                (getparm.f:620 hard-codes nfweb = 1; fusew.f:186-190); Julia's SingleBubble has
                n_webs = 0 (layout.jl:63-64), which drops it (fuseW.jl:133)
Extra case "T0TO_std": takeoff_T = 288.2 K, so the ISA+dT offset Julia applies to the whole
mission is zero (bounds the atmosphere-treatment difference; Fortran applies T0TO only at
takeoff, climb start and descent end).

Output: <out>/attribution.md and attribution.tsv (analytic maps throughout).
"""

include(joinpath(@__DIR__, "parity_designpoint.jl"))

const SWITCHES = ["PF_WINGLOAD", "PF_XENG", "PF_INSUL", "PF_BENDCLAMP", "PF_NFWEB"]
const KEYS = ["WMTO", "Wfuel", "Wempty", "Wwing", "Wfuse", "Whtail", "Wvtail", "Weng", "Whbend",
              "Wvbend", "Wcone", "Winsul", "span", "S", "Sh", "Sv", "xwbox", "PFEI", "TSFC_CR",
              "LoD_CR", "CDi_CR", "CDhtail_CR", "CDvtail_CR", "lBF", "F_TO"]

function run_with(sw; T0TO = nothing)
    for s in SWITCHES
        s in sw ? (ENV[s] = "1") : delete!(ENV, s)
    end
    ac = read_aircraft_model(INPUT_TOML)
    set_maps!(ac, TASOPT.engine.CompressorMapOpt.Analytic)
    fortran_allowables!(ac)
    isnothing(T0TO) || (ac.parm[imT0TO, :] .= T0TO)
    redirect_stdout(devnull) do
        size_aircraft!(ac, iter = 50, printiter = false)
    end
    for s in SWITCHES
        delete!(ENV, s)
    end
    return Dict(julia_quantities(ac, NaN))
end

function main_attribution()
    mkpath(OUTDIR)
    qf = Dict(fortran_quantities(FORTRAN_OUT))
    cases = Pair{String,Dict{String,Float64}}[]
    push!(cases, "analytic" => run_with(String[]))
    for s in SWITCHES
        push!(cases, "+$s" => run_with([s]))
    end
    push!(cases, "+all" => run_with(SWITCHES))
    push!(cases, "+all, T0TO_std" => run_with(SWITCHES; T0TO = 288.2))
    open(joinpath(OUTDIR, "attribution.tsv"), "w") do io
        println(io, join(["quantity", "fortran", first.(cases)...], "\t"))
        for k in KEYS
            println(io, join([k, repr(qf[k]), [repr(c[k]) for c in last.(cases)]...], "\t"))
        end
    end
    open(joinpath(OUTDIR, "attribution.md"), "w") do io
        println(io, "Relative difference from Fortran 2.16 (%), Julia with analytic maps, ",
                "with each Fortran-equivalence switch on alone, then all together.\n")
        println(io, "| quantity | ", join(first.(cases), " | "), " |")
        println(io, "|---|", repeat("---:|", length(cases)))
        for k in KEYS
            print(io, "| ", k, " |")
            for c in last.(cases)
                @printf(io, " %+.3f |", 100 * (c[k] - qf[k]) / abs(qf[k]))
            end
            println(io)
        end
    end
    println(read(joinpath(OUTDIR, "attribution.md"), String))
end

main_attribution()
