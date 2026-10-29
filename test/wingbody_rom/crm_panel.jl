"""
crm_panel.jl

Panel-model wing-body factors and stability derivatives for the NASA Common
Research Model, compared with TASOPT's default factors and NTF Test 197 data
(`crm/crm_lift_moment.csv`, copied from branch claude/amazing-tu-f7dab6; see
`crm/SOURCES.md`).

Geometry: the CRM mapped onto TASOPT's planform (`crm/crm_geometry.jl`), with
the CRM x positions shifted so the fuselage nose is at x = 0 (IGES nose
x = 92.5 in). Wing height: side-of-body chord at y = 115.7 in on a 3.10 m
radius fuselage puts the wing 0.98 m below the fuselage axis. Tail height on
the fuselage axis (assumed). The panel model has no dihedral (the CRM has
about 2.2 m of tip rise) and no aft-body upsweep.

Run: julia --project=. test/wingbody_rom/crm_panel.jl
"""

using TASOPT, Printf, LinearAlgebra
include(__TASOPTindices__)
const A = TASOPT.aerodynamics
include(joinpath(@__DIR__, "crm", "crm_geometry.jl"))
const OUT = joinpath(@__DIR__, "..", "benchmark_results", "wingbody_rom")
const IN = 0.0254
const XNOSE = 92.5IN
const XREF = 1325.9IN - XNOSE           # moment reference, nose at 0
const CREF = CRM.cref
const IP = ipcruise1

function build_crm(; ztail = 0.0)
    ac = read_aircraft_model(joinpath(@__DIR__, "crm", "crm_input.toml"))
    size_aircraft!(ac; printiter = false)
    w, h, f = ac.wing, ac.htail, ac.fuselage
    λs, λt = CRM.cs / CRM.co, CRM.ct / CRM.co
    w.layout.span = CRM.b; w.layout.sweep = CRM.sweep; w.layout.root_span = CRM.bo; w.layout.ηs = CRM.ηs
    w.inboard.λ = λs; w.outboard.λ = λt
    ηo, ηs = w.layout.ηo, w.layout.ηs
    Kc = ηo + 0.5 * (1 + λs) * (ηs - ηo) + 0.5 * (λs + λt) * (1 - ηs)
    w.layout.S = CRM.co * CRM.b * Kc; w.layout.AR = CRM.b^2 / w.layout.S
    w.layout.root_chord = CRM.co; w.inboard.co = CRM.co; w.outboard.co = CRM.cs
    # root (η = 0.10) LE at x = 989.5 in; TASOPT's swept axis passes x/c = Xaxis there
    w.layout.box_x = 989.505IN - XNOSE + w.layout.spar_box_x_c * CRM.co
    w.layout.z = -sqrt(CRM.Rfuse^2 - CRM.bo^2 / 4)
    h.layout.S = CRM.Sh; h.layout.AR = CRM.bh^2 / CRM.Sh; h.layout.span = CRM.bh
    h.layout.sweep = CRM.sweeph; h.layout.root_span = CRM.boh; h.outboard.λ = CRM.λh
    Kch = (CRM.boh / CRM.bh) + 0.5 * (1 + CRM.λh) * (1 - CRM.boh / CRM.bh)
    h.layout.root_chord = CRM.Sh / (Kch * CRM.bh)
    h.layout.box_x = 2179.25IN - XNOSE + w.layout.spar_box_x_c * h.layout.root_chord
    h.layout.z = ztail
    f.layout.cross_section.radius = CRM.Rfuse
    f.layout.cross_section.bubble_lower_downward_shift = 0.0
    f.layout.x_nose = 0.0; f.layout.x_start_cylinder = CRM.x_cyl_start
    f.layout.x_end_cylinder = CRM.x_cyl_end; f.layout.x_end = CRM.lfuse
    ac.para[iarcls, :, 1] .= CRM.rcls; ac.para[iarclt, :, 1] .= CRM.rclt
    ac.para[iaMach, IP, 1] = 0.85
    ac.para[iaCL, IP, 1] = 0.5 * CRM.Sref / w.layout.S   # CL 0.5 on Sref
    ac.para[iaCLh, IP, 1] = 0.0
    return ac
end

"Total lift and pitching moment about XREF (both /q) of a solved model."
function totals(m, s)
    bf = A.body_forces(m, s; xref = XREF)
    L, M = bf.L, bf.M
    for k in eachindex(m.surfaces)
        sl = A.surface_loads(m, s, k; xref = XREF)
        L += sl.L; M += sl.M
    end
    return L, M
end

"Panel stability numbers for the CRM at Mach `M` (WB, WBT0 and tail incidence)."
function crm_stability(ac, f; M = 0.85, dα = deg2rad(0.5))
    w, h = ac.wing, ac.htail
    body = A.fuselage_mesh(ac.fuselage; xfine = (w.layout.box_x - w.layout.spar_box_x_c * w.layout.root_chord - 2.0,
                                                  w.layout.box_x + 10.0))
    sw, _ = A.wing_lattice(w, ac.fuselage)
    st, _ = A.htail_lattice(h, ac.fuselage, w.layout.spar_box_x_c)
    θw = f.twist[1] .* ones(A.nstrips(sw))   # twist shape is irrelevant for derivatives
    mwb = A.PanelModel(body, [sw]; Mach = M)
    mwbt = A.PanelModel(body, [sw, st]; Mach = M)
    nst = A.nstrips(st)
    d(fn) = (fn(dα) .- fn(-dα)) ./ (2dα)
    LwbA, MwbA = d(a -> collect(totals(mwb, A.solve(mwb; α = a, θ = [θw]))))
    LwbtA, MwbtA = d(a -> collect(totals(mwbt, A.solve(mwbt; α = a, θ = [θw, zeros(nst)]))))
    # tail incidence (rad), at α = 0
    Lih, Mih = d(i -> collect(totals(mwbt, A.solve(mwbt; α = 0.0, θ = [θw, fill(i, nst)]))))
    Sref = CRM.Sref
    CLa_wb, CLa_wbt = LwbA / Sref, LwbtA / Sref
    dCMdCL_wb = MwbA / LwbA / CREF
    dCMdCL_wbt = MwbtA / LwbtA / CREF
    # dCM/di_h at fixed CL (α re-trimmed)
    dCMdih = (Mih - MwbtA * Lih / LwbtA) / (Sref * CREF)
    # implied downwash, as from the NTF data: (1 - dε/dα) = Δ(dCM/dCL)_tail CLα / (dCM/di_h)
    one_minus_eps = (dCMdCL_wbt - dCMdCL_wb) * CLa_wbt / dCMdih
    return (CLa_wb = CLa_wb, CLa_wbt = CLa_wbt, dCMdCL_wb = dCMdCL_wb, dCMdCL_wbt = dCMdCL_wbt,
            dCMdih = dCMdih, depsda_implied = 1 - one_minus_eps)
end

"TASOPT 2 lumped-model dCM/dCL about XREF (WB and WBT) from its factors."
function tasopt_stability(ac; fLo, fLt, CMVf1, depsda, M = 0.85)
    w, h = ac.wing, ac.htail
    para = view(ac.para, :, IP, 1)
    γs, γt = w.inboard.λ * para[iarcls], w.outboard.λ * para[iarclt]
    _, CMw1 = A.wing_CM(w.layout.span, w.layout.break_span, w.layout.root_span, w.layout.sweep,
        w.layout.spar_box_x_c, w.outboard.λ, w.inboard.λ, γt, γs, w.layout.AR, fLo, fLt, 0.0, 0.0, 0.0)
    _, CMh1 = A.wing_CM(h.layout.span, h.layout.root_span, h.layout.root_span, h.layout.sweep,
        w.layout.spar_box_x_c, h.outboard.λ, 1.0, h.outboard.λ, 1.0, h.layout.AR, 0.0, fLt, 0.0, 0.0, 0.0)
    S, Sh, co, coh = w.layout.S, h.layout.S, w.layout.root_chord, h.layout.root_chord
    β = sqrt(1 - M^2)
    tL, tLh = tand(w.layout.sweep), tand(h.layout.sweep)
    dCLhdCL = (β + 2 / w.layout.AR) / (β + 2 / h.layout.AR) * sqrt(β^2 + tL^2) / sqrt(β^2 + tLh^2) * (1 - depsda)
    armw = co * CMw1 - w.layout.box_x + XREF        # wing: (lift on S) × this
    armh = coh * CMh1 - h.layout.box_x + XREF
    # coefficients on TASOPT's S, moment length XREF-relative; convert to Sref, cref
    wb = (armw + CMVf1 / S) / CREF
    wbt = (armw * (1 - dCLhdCL * Sh / S) + armh * dCLhdCL * Sh / S + CMVf1 / S) / CREF
    return (dCMdCL_wb = wb, dCMdCL_wbt = wbt, dCLhdCL = dCLhdCL)
end

function ntf(config, quantity)
    for line in eachline(joinpath(@__DIR__, "crm", "crm_lift_moment.csv"))
        c = split(line, ',')
        length(c) > 10 && c[5] == config && c[7] == "5.0" && c[8] == "classical" && c[9] == quantity && return parse(Float64, c[10])
    end
    return NaN
end

function main()
    rows = String[]
    push!(rows, "case,ztail_m,Mach,fduo,fdus,fdut,fdu_junction,fLo,fLt,dCLhdCL,depsda_equiv,depsda_phys,CMVf1_m3,CLa_wb_per_deg,CLa_wbt_per_deg,dCMdCL_wb,dCMdCL_wbt,dCMdih_per_deg,depsda_implied")
    for (ztail, M) in ((0.0, 0.85), (0.0, 0.70), (1.0, 0.85), (-1.0, 0.85))
        ac = build_crm(; ztail = ztail)
        ac.para[iaMach, IP, 1] = M
        f = A.wingbody_factors(ac)
        fdu = A.fuselage_overspeed(ac.fuselage, ac.wing, M)
        # overspeed right at the side of body (junction), chord-averaged
        mb = A.PanelModel(A.fuselage_mesh(ac.fuselage; nθ = 24), A.LiftingSurface[]; Mach = M)
        sb = A.solve(mb)
        w = ac.wing
        xle = w.layout.box_x - w.layout.spar_box_x_c * w.layout.root_chord
        yj = A.body_halfwidth(ac.fuselage, xle + 0.5w.layout.root_chord, w.layout.z) + 0.3
        fduj = sum(A.perturbation_velocity(mb, sb, A.SVector(xle + t * w.layout.root_chord, yj, w.layout.z))[1]
                   for t in range(0.05, 0.95, length = 9)) / 9
        s = crm_stability(ac, f; M = M)
        push!(rows, @sprintf("panel,%.1f,%.2f,%.5f,%.5f,%.5f,%.5f,%.4f,%.4f,%.4f,%.4f,%.4f,%.2f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f",
            ztail, M, fdu..., fduj, f.fLo, f.fLt, f.dCLhdCL, f.depsda, f.depsda_phys, f.CMVf1,
            deg2rad(s.CLa_wb), deg2rad(s.CLa_wbt), s.dCMdCL_wb, s.dCMdCL_wbt, deg2rad(s.dCMdih), s.depsda_implied))
        println(rows[end])
        if ztail == 0.0 && M == 0.85
            ac0 = build_crm()
            d = tasopt_stability(ac0; fLo = ac0.wing.fuse_lift_carryover, fLt = ac0.wing.tip_lift_loss,
                CMVf1 = ac0.parg[igCMVf1], depsda = ac0.htail.downwash_factor)
            p = tasopt_stability(ac0; fLo = f.fLo, fLt = f.fLt, CMVf1 = f.CMVf1, depsda = f.depsda)
            for (name, t, eps) in (("tasopt_default", d, ac0.htail.downwash_factor), ("tasopt_panel_factors", p, f.depsda))
                push!(rows, @sprintf("%s,,0.85,%.5f,%.5f,%.5f,,%.4f,%.4f,%.4f,%.4f,,%.2f,,,%.4f,%.4f,,",
                    name, ac0.para[iafduo, IP, 1], ac0.para[iafdus, IP, 1], ac0.para[iafdut, IP, 1],
                    name == "tasopt_default" ? ac0.wing.fuse_lift_carryover : f.fLo,
                    name == "tasopt_default" ? ac0.wing.tip_lift_loss : f.fLt, t.dCLhdCL, eps,
                    name == "tasopt_default" ? ac0.parg[igCMVf1] : f.CMVf1, t.dCMdCL_wb, t.dCMdCL_wbt))
                println(rows[end])
            end
        end
    end
    # NTF (classical corrections, Re 5M, M 0.85)
    wb, wbt0, wbtp, wbtm = ntf("WB", "dCM/dCL near CL=0.5"), ntf("WBT0", "dCM/dCL near CL=0.5"),
        ntf("WBT+2", "CM at CL=0.5"), ntf("WBT-2", "CM at CL=0.5")
    CLa = ntf("WBT0", "CL_alpha near CL=0.5")
    dCMdih = (wbtp - wbtm) / 4          # per deg, at fixed CL
    eps = 1 - (wbt0 - wb) * CLa / dCMdih
    push!(rows, @sprintf("NTF197,,0.85,,,,,,,,,,,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f", ntf("WB", "CL_alpha near CL=0.5"), CLa, wb, wbt0, dCMdih, eps))
    println(rows[end])
    write(joinpath(OUT, "crm_panel.csv"), join(rows, "\n") * "\n")
end

main()
