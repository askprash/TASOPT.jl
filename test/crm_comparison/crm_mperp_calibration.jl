"""
crm_mperp_calibration.jl

Calibrate the wing compressibility onset (`Wing.Mperp_offset`, `Wing.Mperp_sweep_exponent`) so
that TASOPT's CRM drag-rise Mach matches NTF Test 197.

Target: Mdd = 0.852, WBT0, CL 0.5, Re 5M (cref), classical wall corrections, with Mdd defined
as the Mach where CD first exceeds CD(M 0.70) by 20 counts (as in plot_crm_comparison.py).
The CRM model and evaluation are those of crm_tasopt_aero.jl.

Two one-parameter forms of the sweep-normal Mach passed to the airfoil database:
  offset:    M⊥ = (M cosΛ + ΔM)(1 + fdu)
  exponent:  M⊥ = M cosⁿΛ (1 + fdu)
Each is solved by bisection on its parameter.

Run (from the repository root):
  julia --project=test/optimizer_bench test/crm_comparison/crm_mperp_calibration.jl
Outputs in test/benchmark_results/crm_comparison/tasopt/:
  tasopt_crm_mperp_calibration.csv        calibrated values, Mdd, and creep at M 0.75/0.80/0.83
  tasopt_crm_dragrise_CL050_Re5M_mperp.csv  CD(M) at CL 0.5, Re 5M for each case
"""

include(joinpath(@__DIR__, "crm_tasopt_aero.jl"))

const COUNT = 1e-4
const MDD_TARGET = 0.852          # NTF 197, WBT0, classical corrections (data/crm_drag_rise.csv)
const MS = 0.70:0.0025:0.92
# NTF 197 WBT0, Re 5M, CL 0.5: ΔCD vs M 0.70 in counts (data/crm_drag_rise.csv)
const NTF_WBT0 = (classical = (M=[0.7508, 0.8008, 0.8312, 0.8513], dCD=[2.2, 6.5, 7.6, 19.7]),
                  TWICS     = (M=[0.7489, 0.7985, 0.8287, 0.8486], dCD=[1.4, 4.5, 4.3, 14.6]))

"Mach where CD first exceeds CD(0.70) by `dcounts` (linear interpolation; = mdd_plus20 in the plot script)."
function mdd_plus(M, CD; dcounts=20.0, M0=0.70)
    c0 = lininterp(M, CD, M0)
    d = CD .- c0 .- dcounts * COUNT
    for i in 2:length(M)
        if M[i] > M0 && d[i] >= 0 > d[i-1]
            return M[i-1] + (M[i] - M[i-1]) * (-d[i-1]) / (d[i] - d[i-1])
        end
    end
    return NaN
end

function lininterp(x, y, x0)
    i = clamp(searchsortedlast(x, x0), 1, length(x) - 1)
    return y[i] + (y[i+1] - y[i]) * (x0 - x[i]) / (x[i+1] - x[i])
end

function set_calibration!(ac; offset=0.0, exponent=1.0)
    ac.wing.Mperp_offset = offset
    ac.wing.Mperp_sweep_exponent = exponent
    return ac
end

dragrise(ac; Re=5e6, CL=0.50) = [eval_point!(ac, M, CL; Re=Re) for M in MS]
mdd_of(ac) = mdd_plus(collect(MS), [r.CD_WBT for r in dragrise(ac)])

"Bisection for the parameter value `p` in [lo, hi] at which Mdd(p) = MDD_TARGET."
function calibrate(ac, set!, lo, hi; tol=1e-5)
    g(p) = (set!(ac, p); mdd_of(ac) - MDD_TARGET)
    glo, ghi = g(lo), g(hi)
    sign(glo) == sign(ghi) && error("no bracket: Mdd-target = $glo at $lo, $ghi at $hi")
    for _ in 1:60
        mid = 0.5 * (lo + hi)
        gm = g(mid)
        sign(gm) == sign(glo) ? (lo = mid; glo = gm) : (hi = mid)
        hi - lo < tol && break
    end
    return 0.5 * (lo + hi)
end

function calibration_main()
    mkpath(OUTDIR)
    ac = build_crm()

    cases = Pair{String,NamedTuple}[]
    push!(cases, "baseline" => (offset=0.0, exponent=1.0))
    ΔM = calibrate(ac, (a, p) -> set_calibration!(a; offset=p), 0.0, 0.08)
    push!(cases, "offset" => (offset=ΔM, exponent=1.0))
    n = calibrate(ac, (a, p) -> set_calibration!(a; exponent=p), 0.3, 1.0)
    push!(cases, "exponent" => (offset=0.0, exponent=n))

    summary = []
    curves = []
    for (name, c) in cases
        set_calibration!(ac; c...)
        rows = dragrise(ac)
        M = collect(MS)
        CD = [r.CD_WBT for r in rows]
        cd70 = lininterp(M, CD, 0.70)
        creep(Mx) = (lininterp(M, CD, Mx) - cd70) / COUNT
        # CD at M 0.85 and the fall in Mperp at the design point
        Mperp85 = (0.85 * cosd(ac.wing.layout.sweep)^c.exponent + c.offset)
        push!(summary, (case=name, Mperp_offset=c.offset, Mperp_sweep_exponent=c.exponent,
                        Mdd=mdd_plus(M, CD), CD_M070=cd70, CD_M085=lininterp(M, CD, 0.85),
                        creep_M075=creep(0.75), creep_M080=creep(0.80), creep_M083=creep(0.83),
                        creep_M085=creep(0.85),
                        Mperp_M085_nofdu=Mperp85))
        for r in rows
            push!(curves, (case=name, M=r.M, CD_WBT=r.CD_WBT, CD_WB=r.CD_WB, CDwing=r.CDwing,
                           dCD_counts=(r.CD_WBT - cd70) / COUNT))
        end
        @printf("%-9s ΔM %.4f  n %.4f  Mdd %.4f  CD(0.70) %.5f  creep 0.75/0.80/0.83/0.85 = %.1f/%.1f/%.1f/%.1f\n",
                name, c.offset, c.exponent, summary[end].Mdd, cd70,
                summary[end].creep_M075, summary[end].creep_M080, summary[end].creep_M083, summary[end].creep_M085)
    end
    for (k, d) in pairs(NTF_WBT0)
        @printf("NTF %-9s creep at M %s = %s counts\n", k, string(d.M), string(d.dCD))
    end
    set_calibration!(ac)
    write_csv(joinpath(OUTDIR, "tasopt_crm_mperp_calibration.csv"), summary)
    write_csv(joinpath(OUTDIR, "tasopt_crm_dragrise_CL050_Re5M_mperp.csv"), curves)
end

if abspath(PROGRAM_FILE) == @__FILE__
    calibration_main()
end
