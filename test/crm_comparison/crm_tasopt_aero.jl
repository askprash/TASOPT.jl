"""
crm_tasopt_aero.jl

TASOPT.jl aerodynamics on NASA Common Research Model (CRM) geometry, for comparison with
CRM wind-tunnel and AIAA Drag Prediction Workshop (DPW) data.

Procedure
  1. Size `crm_input.toml` (default_wide.toml with the CRM AR, sweep and break). Sizing
     only provides a consistent aircraft object; weights are not used.
  2. Overwrite the geometry with CRM values (`CRM` in crm_geometry.jl): wing span, chords,
     sweep, t/c; fuselage radius and length; horizontal-tail planform. No nacelles and no
     vertical tail (the CRM WB/WBT0 has neither).
  3. Evaluate aero only with TASOPT's own routines (`aircraft_drag!`, `fuselage_drag!`,
     Trefftz-plane `induced_drag!`) at fixed CL and Mach. The horizontal tail carries no
     lift (CLh = 1e-6; exactly 0 makes `induced_drag!` return NaN on the next call), which
     approximates WBT0 (tail at 0 deg incidence). "WB" drops the tail profile drag.
  4. TASOPT runs on its own planform area S_t (406.8 m², which includes the centre
     rectangle); every coefficient is converted to the CRM Sref (383.69 m²):
     CL_t = CL·Sref/S_t and CD = CD_t·S_t/Sref. Span efficiency is unchanged by this.
  5. Reynolds number is per CRM cref (7.005 m): 5e6 (wind tunnel, DPW), 30e6 (highest NTF
     test value) and 40e6 (CRM design). The fuselage boundary-layer solver takes Re from
     the altitude, so the altitude is solved to give the target unit Reynolds number at the
     given Mach; above the tropopause this changes density only, not temperature.

Run (from the repository root):
  julia --project=test/optimizer_bench test/crm_comparison/crm_tasopt_aero.jl
Outputs in test/benchmark_results/crm_comparison/tasopt/.
"""

using TASOPT
using Printf

include(__TASOPTindices__)
const aero = TASOPT.aerodynamics

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const INPUT_TOML = joinpath(@__DIR__, "crm_input.toml")
const OUTDIR = joinpath(ROOT, "test", "benchmark_results", "crm_comparison", "tasopt")

include(joinpath(@__DIR__, "crm_geometry.jl"))

const IP = ipcruise1

"Altitude (m) at which M·a·ρ/μ equals `Reunit` (1/m) in the TASOPT standard atmosphere."
function altitude_for_Reunit(M, Reunit; ΔT=0.0)
    f(h) = (s = TASOPT.atmosphere.atmos(h, ΔT); M * s.a * s.ρ / s.μ - Reunit)
    lo, hi = 0.0, 32000.0
    f(lo) < 0 && error("Reunit $Reunit above sea-level value")
    f(hi) > 0 && error("Reunit $Reunit below value at $(hi) m")
    for _ in 1:80
        mid = 0.5 * (lo + hi)
        f(mid) > 0 ? (lo = mid) : (hi = mid)
    end
    return 0.5 * (lo + hi)
end

"Size the baseline and overwrite its geometry with the CRM values."
function build_crm()
    ac = read_aircraft_model(INPUT_TOML)
    size_aircraft!(ac; printiter=false)
    apply_crm_geometry!(ac)
    return ac
end

function apply_crm_geometry!(ac)
    w, h, f = ac.wing, ac.htail, ac.fuselage
    # wing: CRM chords; TASOPT area S_t = co*b*Kc
    λs, λt = CRM.cs / CRM.co, CRM.ct / CRM.co
    w.layout.span = CRM.b
    w.layout.sweep = CRM.sweep
    w.layout.root_span = CRM.bo
    w.layout.ηs = CRM.ηs
    w.inboard.λ = λs
    w.outboard.λ = λt
    ηo, ηs = w.layout.ηo, w.layout.ηs
    Kc = ηo + 0.5 * (1 + λs) * (ηs - ηo) + 0.5 * (λs + λt) * (1 - ηs)
    w.layout.S = CRM.co * CRM.b * Kc
    w.layout.AR = CRM.b^2 / w.layout.S
    w.layout.root_chord = CRM.co
    w.inboard.co = CRM.co
    w.outboard.co = CRM.cs
    w.inboard.cross_section.thickness_to_chord = CRM.toc_root
    w.outboard.cross_section.thickness_to_chord = CRM.toc_break
    # horizontal tail
    h.layout.S = CRM.Sh
    h.layout.AR = CRM.bh^2 / CRM.Sh
    h.layout.span = CRM.bh
    h.layout.sweep = CRM.sweeph
    h.layout.root_span = CRM.boh
    h.outboard.λ = CRM.λh
    Kch = (CRM.boh / CRM.bh) + 0.5 * (1 + CRM.λh) * (1 - CRM.boh / CRM.bh)
    h.layout.root_chord = CRM.Sh / (Kch * CRM.bh)
    # fuselage (single circular bubble, tapers to a point)
    f.layout.cross_section.radius = CRM.Rfuse
    f.layout.x_nose = 0.0
    f.layout.x_start_cylinder = CRM.x_cyl_start
    f.layout.x_end_cylinder = CRM.x_cyl_end
    f.layout.x_end = CRM.lfuse
    # no nacelles (CDnace ∝ fSnace), no BLI
    ac.parg[igfSnace] = 0.0
    ac.parg[igfBLIf] = 0.0
    ac.parg[igfBLIw] = 0.0
    # spanwise loading shape (TASOPT input; stands in for the CRM's twist distribution)
    ac.para[iarcls, :, 1] .= CRM.rcls
    ac.para[iarclt, :, 1] .= CRM.rclt
    return ac
end

"Fuselage skin-friction drag area (m²), integrated from the same BL solution as fuselage_drag!."
function fuselage_friction_area(ac, ip)
    fuse, para, parm = ac.fuselage, view(ac.para, :, :, 1), view(ac.parm, :, 1)
    nbldim = 60
    xbl = zeros(nbldim); zbl = zeros(nbldim); sbl = zeros(nbldim); dybl = zeros(nbldim)
    bbl = zeros(nbldim); rnbl = zeros(nbldim); uinv = zeros(nbldim)
    Mach = para[iaMach, ip]
    s = TASOPT.atmosphere.atmos(para[iaalt, ip], parm[imDeltaTatm])
    Reunit = Mach * s.a * s.ρ / s.μ
    Rfuse = fuse.layout.radius
    Sfuse = π * Rfuse^2
    nbl, iblte = aero._axisymm_flow(fuse.layout.x_nose, fuse.layout.x_end,
        fuse.layout.x_start_cylinder, fuse.layout.x_end_cylinder, Sfuse,
        fuse.layout.nose_radius, fuse.layout.tail_radius, 0, Mach, 30, nbldim,
        xbl, zbl, sbl, dybl, uinv)
    bbl[1:nbl] .= 2π .* zbl[1:nbl]
    for i in 2:nbl-1
        dxm, dzm, dsm = xbl[i] - xbl[i-1], zbl[i] - zbl[i-1], sbl[i] - sbl[i-1]
        dxp, dzp, dsp = xbl[i+1] - xbl[i], zbl[i+1] - zbl[i], sbl[i+1] - sbl[i]
        dxo = (dxm / dsm) * dsp + (dxp / dsp) * dsm
        dzo = (dzm / dsm) * dsp + (dzp / dsp) * dsm
        rnbl[i] = dxo / sqrt(dxo^2 + dzo^2)
    end
    rnbl[1] = rnbl[2]; rnbl[nbl] = rnbl[nbl-1]
    uebl, dsbl, _, _, _, cfbl, _ = aero._axisymm_BL(nbldim, nbl, iblte, sbl, bbl, rnbl, uinv,
        Reunit, Mach, para[iafexcdf, ip])
    gmi = 0.4
    Dfric = 0.0
    for i in 1:iblte-1
        τ(j) = (1 + 0.5 * gmi * Mach^2 * (1 - uebl[j]^2))^(1 / gmi) * uebl[j]^2 * cfbl[j] * 0.5 *
               (bbl[j] + 2π * dsbl[j] * rnbl[j]) * rnbl[j]
        Dfric += 0.5 * (τ(i) + τ(i + 1)) * (sbl[i+1] - sbl[i])
    end
    return Dfric / 0.5   # friction force / q∞, with u∞ = ρ∞ = 1
end

"Exposed wing area (η > ηo) of the TASOPT planform, m²."
function exposed_area(w)
    ηo, ηs = w.layout.ηo, w.layout.ηs
    return w.layout.root_chord * w.layout.span *
           (0.5 * (1 + w.inboard.λ) * (ηs - ηo) + 0.5 * (w.inboard.λ + w.outboard.λ) * (1 - ηs))
end

"""
Evaluate TASOPT drag at (M, CL) and cref Reynolds number `Re`, with CL and all returned
coefficients referenced to the CRM Sref. `CDwing_exposed` is the wing profile drag if
TASOPT's section-averaged cd were applied to the exposed area only (TASOPT applies it to S_t).
"""
function eval_point!(ac, M, CL; Re=5e6, CLh=1e-6, ip=IP)
    para = view(ac.para, :, ip, 1)
    k = ac.wing.layout.S / CRM.Sref     # TASOPT coefficients → Sref
    Reunit = Re / CRM.cref
    para[iaMach] = M
    para[iaCL] = CL / k
    para[iaCLh] = CLh
    para[iaalt] = altitude_for_Reunit(M, Reunit; ΔT=ac.parm[imDeltaTatm, 1])
    para[iaReunit] = Reunit
    aero.fuselage_drag!(ac.fuselage, view(ac.parm, :, 1), view(ac.para, :, :, 1), ip)
    aero.aircraft_drag!(ac, 1, ip, true)

    S = ac.wing.layout.S
    CDi, e = para[iaCDi], para[iaspaneff]
    CDwing, CDfw, CDpw = para[iaCDwing], para[iacdfw], para[iacdpw]
    CDfuse = para[iaCDfuse]
    CDffuse = fuselage_friction_area(ac, ip) / S
    CDhtail = para[iaCDhtail]
    # friction part of the tail drag: same scaling with the pressure cd set to zero
    h, w = ac.htail, ac.wing
    CDfhtail, _ = aero.wing_profiledrag_scaled(S, h.layout.span, h.layout.root_span, h.layout.root_span,
        h.outboard.λ, 1.0, h.layout.sweep, h.layout.root_chord,
        para[iacdft] * para[iafexcdt], 0.0, Reunit * h.layout.root_chord, para[iaRereft],
        para[iaaRexp], 0.0, ac.parg[igfCDhcen])
    CDi, CDwing, CDfw, CDpw, CDfuse, CDffuse, CDhtail, CDfhtail =
        k .* (CDi, CDwing, CDfw, CDpw, CDfuse, CDffuse, CDhtail, CDfhtail)
    CD_WB = CDi + CDwing + CDfuse
    CD_WBT = CD_WB + CDhtail
    fric_WBT = CDfw + CDffuse + CDfhtail
    return (M=M, CL=CL, Re=Re, CD_WBT=CD_WBT, CD_WB=CD_WB, CDi=CDi, e=e,
            CDwing=CDwing, CDwing_fric=CDfw, CDwing_pres=CDpw,
            CDwing_exposed=CDwing * exposed_area(w) / S,
            CDfuse=CDfuse, CDfuse_fric=CDffuse, CDhtail=CDhtail, CDhtail_fric=CDfhtail,
            CDp_WBT=CD_WBT - CDi, CDfric_WBT=fric_WBT, CDpres_WBT=CD_WBT - fric_WBT,
            CDp_ideal_WBT=CD_WBT - CL^2 / (π * CRM.b^2 / CRM.Sref),
            LD_WBT=CL / CD_WBT, LD_WB=CL / CD_WB,
            clpo=para[iaclpo], clps=para[iaclps], clpt=para[iaclpt], alt_m=para[iaalt])
end

"""
Spanwise loading c·cl/cref vs η from the Trefftz-plane wing circulation at the last
evaluation (control points, as in `plot_lift_distribution`). The shape is TASOPT's; the
level is set so that ∫₀¹ c·cl/cref dη = CL·Sref/(b·cref), CL on Sref (wing carries all lift).
"""
function span_loading(ac, CL)
    ws = ac.wake_system
    cfg = ac.options.trefftz_config
    ycp = aero.ctrl_ys(ws)
    gc = aero.TREFFTZ_GEOM.gc
    i1, i2 = aero.i_first_wing(cfg), aero.i_last_wing(cfg) - 1
    b = ac.wing.layout.span
    η = [ycp[i] / (0.5 * b) for i in i1:i2]
    g = [gc[i] for i in i1:i2]
    # trapezoid over [0, 1] with the root value held to η = 0 and zero load at the tip
    ηx, gx = vcat(0.0, η, 1.0), vcat(g[1], g, 0.0)
    area = sum(0.5 * (gx[i] + gx[i+1]) * (ηx[i+1] - ηx[i]) for i in 1:length(ηx)-1)
    ccl = g .* (CL * CRM.Sref / (b * CRM.cref) / area)
    return η, ccl
end

function write_csv(path, rows)
    ks = keys(first(rows))
    open(path, "w") do io
        println(io, join(string.(ks), ","))
        for r in rows
            println(io, join([v isa AbstractFloat ? @sprintf("%.6g", v) : string(v) for v in values(r)], ","))
        end
    end
    println("wrote ", relpath(path, ROOT))
end

function geometry_table(ac)
    w, h, f = ac.wing, ac.htail, ac.fuselage
    co = w.layout.root_chord
    ηo, ηs = w.layout.ηo, w.layout.ηs
    Sexp = exposed_area(w)
    return [
        (quantity="S_tasopt_m2", value=w.layout.S), (quantity="Sref_crm_m2", value=CRM.Sref),
        (quantity="span_m", value=w.layout.span),
        (quantity="AR", value=w.layout.span^2 / w.layout.S), (quantity="sweep_c4_deg", value=w.layout.sweep),
        (quantity="eta_o", value=ηo), (quantity="eta_s", value=ηs),
        (quantity="c_root_m", value=co), (quantity="c_break_m", value=co * w.inboard.λ),
        (quantity="c_tip_m", value=co * w.outboard.λ),
        (quantity="toc_root", value=w.inboard.cross_section.thickness_to_chord),
        (quantity="toc_break_tip", value=w.outboard.cross_section.thickness_to_chord),
        (quantity="S_exposed_m2", value=Sexp), (quantity="S_exposed_over_S_tasopt", value=Sexp / w.layout.S),
        (quantity="Rfuse_m", value=f.layout.radius), (quantity="lfuse_m", value=f.layout.x_end),
        (quantity="Sh_m2", value=h.layout.S), (quantity="bh_m", value=h.layout.span),
        (quantity="sweep_h_deg", value=h.layout.sweep), (quantity="taper_h", value=h.outboard.λ),
        (quantity="rcls", value=ac.para[iarcls, IP, 1]), (quantity="rclt", value=ac.para[iarclt, IP, 1]),
        (quantity="fuse_lift_carryover", value=w.fuse_lift_carryover), (quantity="tip_lift_loss", value=w.tip_lift_loss),
        (quantity="fduo", value=ac.para[iafduo, IP, 1]), (quantity="fdus", value=ac.para[iafdus, IP, 1]),
        (quantity="fdut", value=ac.para[iafdut, IP, 1]),
        (quantity="wing_Re_ref", value=w.airsection.Re), (quantity="aRexp", value=ac.para[iaaRexp, IP, 1]),
        (quantity="fexcdw", value=ac.para[iafexcdw, IP, 1]), (quantity="fexcdf", value=ac.para[iafexcdf, IP, 1]),
        (quantity="tail_cdf", value=ac.para[iacdft, IP, 1]), (quantity="tail_cdp", value=ac.para[iacdpt, IP, 1]),
    ]
end

function main()
    mkpath(OUTDIR)
    ac = build_crm()
    write_csv(joinpath(OUTDIR, "tasopt_crm_geometry.csv"), geometry_table(ac))

    CLs = 0.20:0.025:0.65
    Ms = 0.70:0.005:0.92
    for (tag, Re) in (("Re5M", 5e6), ("Re30M", 30e6), ("Re40M", 40e6))
        write_csv(joinpath(OUTDIR, "tasopt_crm_polar_M085_$tag.csv"), [eval_point!(ac, 0.85, CL; Re=Re) for CL in CLs])
        write_csv(joinpath(OUTDIR, "tasopt_crm_dragrise_CL050_$tag.csv"), [eval_point!(ac, M, 0.50; Re=Re) for M in Ms])
        # design point last, so the Trefftz arrays hold its loading
        r = eval_point!(ac, 0.85, 0.50; Re=Re)
        write_csv(joinpath(OUTDIR, "tasopt_crm_designpoint_$tag.csv"), [r])
        η, ccl = span_loading(ac, 0.50)
        write_csv(joinpath(OUTDIR, "tasopt_crm_spanload_$tag.csv"),
                  [(eta=η[i], ccl_over_cref=ccl[i]) for i in eachindex(η)])
        @printf("%s  M0.85 CL0.50: CD_WBT %.5f  CD_WB %.5f  CDi %.5f  e %.4f  CDwing %.5f  CDfuse %.5f  CDht %.5f  L/D %.2f\n",
                tag, r.CD_WBT, r.CD_WB, r.CDi, r.e, r.CDwing, r.CDfuse, r.CDhtail, r.LD_WBT)
    end

    # drag-rise sensitivity to the wing t/c (normal-plane values), Re = 5e6, CL = 0.5
    rows = []
    w = ac.wing
    for (case, toco, tocs) in (("baseline", CRM.toc_root, CRM.toc_break),
                               ("root t/c = outboard", CRM.toc_break, CRM.toc_break),
                               ("outboard t/c +0.01", CRM.toc_root, CRM.toc_break + 0.01),
                               ("outboard t/c +0.02", CRM.toc_root, CRM.toc_break + 0.02))
        w.inboard.cross_section.thickness_to_chord = toco
        w.outboard.cross_section.thickness_to_chord = tocs
        for M in Ms
            r = eval_point!(ac, M, 0.50; Re=5e6)
            push!(rows, (case=case, toc_root=toco, toc_break=tocs, M=M, CD_WBT=r.CD_WBT, CDwing=r.CDwing))
        end
    end
    w.inboard.cross_section.thickness_to_chord = CRM.toc_root
    w.outboard.cross_section.thickness_to_chord = CRM.toc_break
    write_csv(joinpath(OUTDIR, "tasopt_crm_dragrise_toc_sensitivity_Re5M.csv"), rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
