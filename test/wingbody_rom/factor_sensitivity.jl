# Fuel-burn sensitivity of the default aircraft to the hand-set wing-body
# aero factors. Two measures per factor:
#   * the local derivative, from TASOPT.get_sensitivity (central FD, rel. step 1e-5),
#     reported as the elasticity d ln(PFEI) / d ln(x);
#   * the PFEI swing over a plausible range of the factor (re-sized at each end),
#     which is what the ranking uses.
# Run: julia --project=. test/wingbody_rom/factor_sensitivity.jl
using TASOPT, Printf
include(__TASOPTindices__)

const OUT = joinpath(@__DIR__, "..", "benchmark_results", "wingbody_rom")
mkpath(OUT)

ac0 = load_default_model()
size_aircraft!(ac0, printiter = false)

outputs(ac) = (PFEI = ac.parm[imPFEI], Wfuel = ac.parm[imWfuel], WMTO = ac.parg[igWMTO],
    Sh = ac.htail.layout.S, xwbox = ac.wing.layout.box_x, S = ac.wing.layout.S,
    CD = ac.para[iaCD, ipcruise1, 1], CDwing = ac.para[iaCDwing, ipcruise1, 1])

# Mission-point column groups used by read_input.jl
const TO = 1:ipclimb1               # takeoff / initial climb block
const CR = ipclimb1+1:ipdescentn-1  # climb-cruise-descent block
const LD = ipdescentn:ipdescentn    # landing

# name, expression for get_sensitivity, setter, (low, high) plausible range, note
factors = [
    ("fduo", :(ac.para[iafduo, :, :]), (ac, v) -> ac.para[iafduo, :, :] .= v, (0.0, 0.04)),
    ("fdus", :(ac.para[iafdus, :, :]), (ac, v) -> ac.para[iafdus, :, :] .= v, (0.0, 0.03)),
    ("fdut", :(ac.para[iafdut, :, :]), (ac, v) -> ac.para[iafdut, :, :] .= v, (0.0, 0.01)),
    ("fLo",  :(ac.wing.fuse_lift_carryover), (ac, v) -> ac.wing.fuse_lift_carryover = v, (-0.5, -0.1)),
    ("fLt",  :(ac.wing.tip_lift_loss), (ac, v) -> (ac.wing.tip_lift_loss = v;
                ac.htail.tip_lift_loss = v; ac.vtail.tip_lift_loss = v), (-0.15, 0.0)),
    ("depsda", :(ac.htail.downwash_factor), (ac, v) -> ac.htail.downwash_factor = v, (0.3, 0.7)),
    ("CMVf1", :(ac.parg[igCMVf1]), (ac, v) -> ac.parg[igCMVf1] = v, (0.5, 1.5) .* ac0.parg[igCMVf1]),
    ("CLMf0", :(ac.parg[igCLMf0]), (ac, v) -> ac.parg[igCLMf0] = v, (0.0, 0.4)),
    ("rcls_cruise", :(ac.para[iarcls, ipclimb2:ipdescent4, :]),
        (ac, v) -> ac.para[iarcls, CR, :] .= v, (1.138, 1.338)),
    ("rclt_cruise", :(ac.para[iarclt, ipclimb2:ipdescent4, :]),
        (ac, v) -> ac.para[iarclt, CR, :] .= v, (0.80, 1.00)),
    ("cm_cruise", :(ac.para[iacmpo, ipclimb2:ipdescent4, :]),
        (ac, v) -> (ac.para[iacmpo, CR, :] .= v; ac.para[iacmps, CR, :] .= v;
                    ac.para[iacmpt, CR, :] .= v), (-0.10, -0.02)),
    ("rcls_TO", :(ac.para[iarcls, ipstatic:ipclimb1, :]), (ac, v) -> ac.para[iarcls, TO, :] .= v, (1.0, 1.2)),
    ("rclt_TO", :(ac.para[iarclt, ipstatic:ipclimb1, :]), (ac, v) -> ac.para[iarclt, TO, :] .= v, (0.5, 0.7)),
    ("cmpo_TO", :(ac.para[iacmpo, ipstatic:ipclimb1, :]),
        (ac, v) -> (ac.para[iacmpo, TO, :] .= v; ac.para[iacmps, TO, :] .= v), (-0.30, -0.10)),
    ("rcls_LD", :(ac.para[iarcls, ipdescent5:ipdescent5, :]), (ac, v) -> ac.para[iarcls, LD, :] .= v, (1.0, 1.2)),
    ("rclt_LD", :(ac.para[iarclt, ipdescent5:ipdescent5, :]), (ac, v) -> ac.para[iarclt, LD, :] .= v, (0.4, 0.6)),
    ("cmpo_LD", :(ac.para[iacmpo, ipdescent5:ipdescent5, :]),
        (ac, v) -> (ac.para[iacmpo, LD, :] .= v; ac.para[iacmps, LD, :] .= v), (-0.45, -0.25)),
]

value(ac, name) = name == "fduo" ? ac.para[iafduo, ipcruise1, 1] :
    name == "fdus" ? ac.para[iafdus, ipcruise1, 1] : name == "fdut" ? ac.para[iafdut, ipcruise1, 1] :
    name == "fLo" ? ac.wing.fuse_lift_carryover : name == "fLt" ? ac.wing.tip_lift_loss :
    name == "depsda" ? ac.htail.downwash_factor : name == "CMVf1" ? ac.parg[igCMVf1] :
    name == "CLMf0" ? ac.parg[igCLMf0] : name == "rcls_cruise" ? ac.para[iarcls, ipcruise1, 1] :
    name == "rclt_cruise" ? ac.para[iarclt, ipcruise1, 1] : name == "cm_cruise" ? ac.para[iacmpo, ipcruise1, 1] :
    name == "rcls_TO" ? ac.para[iarcls, 1, 1] : name == "rclt_TO" ? ac.para[iarclt, 1, 1] :
    name == "cmpo_TO" ? ac.para[iacmpo, 1, 1] : name == "rcls_LD" ? ac.para[iarcls, ipdescentn, 1] :
    name == "rclt_LD" ? ac.para[iarclt, ipdescentn, 1] : ac.para[iacmpo, ipdescentn, 1]

function sized_with(setter, v)
    ac = deepcopy(ac0)
    setter(ac, v)
    size_aircraft!(ac, printiter = false)
    return outputs(ac)
end

base = outputs(ac0)
derivs = TASOPT.get_sensitivity(getindex.(factors, 2); model_state = ac0, eps = 1e-5,
    optimizer = true, f_out_fn = ac -> ac.parm[imPFEI])

open(joinpath(OUT, "factor_sensitivity.csv"), "w") do io
    println(io, "factor,default,low,high,dPFEI_dx,elasticity,PFEI_low,PFEI_high,swing_pct,",
        "Wfuel_low_pct,Wfuel_high_pct,Sh_low_pct,Sh_high_pct,CDwing_low_cts,CDwing_high_cts")
    for (k, (name, _, setter, (lo, hi))) in enumerate(factors)
        x0 = value(ac0, name)
        d = derivs[k] isa AbstractArray ? derivs[k][1] : derivs[k]
        el = d * x0 / base.PFEI
        ol, oh = sized_with(setter, lo), sized_with(setter, hi)
        pct(a, b) = 100 * (a / b - 1)
        swing = pct(oh.PFEI, base.PFEI) - pct(ol.PFEI, base.PFEI)
        @printf(io, "%s,%.6g,%.6g,%.6g,%.6g,%.6g,%.6f,%.6f,%.4f,%.4f,%.4f,%.3f,%.3f,%.2f,%.2f\n",
            name, x0, lo, hi, d, el, ol.PFEI, oh.PFEI, swing,
            pct(ol.Wfuel, base.Wfuel), pct(oh.Wfuel, base.Wfuel), pct(ol.Sh, base.Sh), pct(oh.Sh, base.Sh),
            1e4 * (ol.CDwing - base.CDwing), 1e4 * (oh.CDwing - base.CDwing))
        @printf("%-12s x0=%9.4g  elasticity=%+.4f  PFEI swing=%+.3f%%\n", name, x0, el, swing)
    end
end
@printf("baseline PFEI %.6f  Wfuel %.1f N  Sh %.2f m2  CDwing %.1f cts\n",
    base.PFEI, base.Wfuel, base.Sh, 1e4 * base.CDwing)
