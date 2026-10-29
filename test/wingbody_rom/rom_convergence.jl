# Experiments on panel-updated wing-body factors inside TASOPT sizing.
#
# E1  one design (default aircraft): sizing convergence and cost with the input
#     factors and with the :every, :outer and :trust strategies.
# E2  a moving design: an optimizer-like path in (AR, sweep) with finite-
#     difference gradient probes at each step. Each strategy's PFEI and factors
#     are compared with the converged panel answer ("truth", :outer, tight tol).
#
# Run: julia --project=. test/wingbody_rom/rom_convergence.jl
using TASOPT, Printf, Statistics
include(__TASOPTindices__)
const OUT = joinpath(@__DIR__, "..", "benchmark_results", "wingbody_rom")

base = load_default_model()
size_aircraft!(base; printiter = false)
size_aircraft!(base; printiter = false)   # warm

# ---------------------------------------------------------------- E1
function e1()
    rows = String["strategy,PFEI,nsolves,sizing_passes,wall_s,final_factor_error"]
    hist_rows = String["strategy,iter,WMTO"]
    rec(name) = (a, it) -> push!(hist_rows, @sprintf("%s,%d,%.6f", name, it, a.parg[igWMTO]))
    a = deepcopy(base)
    t = @elapsed size_aircraft!(a; printiter = false, aero_update! = rec("input"))
    Fin = TASOPT.panel_factor_vector(a)
    push!(rows, @sprintf("input factors,%.6f,0,1,%.3f,%.6f", a.parm[imPFEI], t, TASOPT.factor_error(Fin, TASOPT.current_factor_vector(a))))
    for mode in (:every, :trust)
        a = deepcopy(base)
        rom = TASOPT.WingBodyROM(mode = mode)
        hook = rec(string(mode))
        both = (ac, it) -> (rom(ac, it); hook(ac, it))
        t = @elapsed size_aircraft!(a; printiter = false, aero_update! = both)
        err = TASOPT.factor_error(TASOPT.panel_factor_vector(a), TASOPT.current_factor_vector(a))
        push!(rows, @sprintf("%s,%.6f,%d,1,%.3f,%.6f", mode, a.parm[imPFEI], rom.nsolves, t, err))
    end
    a = deepcopy(base)
    rom = TASOPT.WingBodyROM(mode = :outer)
    t = @elapsed h = TASOPT.size_aircraft_wingbody!(a, rom; tol = 2e-4)
    push!(rows, @sprintf("outer,%.6f,%d,%d,%.3f,%.6f", a.parm[imPFEI], rom.nsolves, length(h), t, h[end].err))
    open(joinpath(OUT, "rom_e1_outer_passes.csv"), "w") do io
        println(io, "pass,PFEI,err")
        for r in h
            @printf(io, "%d,%.6f,%.6f\n", r.pass, r.PFEI, r.err)
        end
    end
    write(joinpath(OUT, "rom_e1.csv"), join(rows, "\n") * "\n")
    write(joinpath(OUT, "rom_e1_wmto_history.csv"), join(hist_rows, "\n") * "\n")
    foreach(println, rows)
end

# ---------------------------------------------------------------- E2
function design(AR, sweep)
    a = deepcopy(base)
    a.wing.layout.AR = AR
    a.wing.layout.sweep = sweep
    a.htail.layout.sweep = sweep
    return a
end

function truth(AR, sweep)
    a = design(AR, sweep)
    rom = TASOPT.WingBodyROM(mode = :outer)
    h = TASOPT.size_aircraft_wingbody!(a, rom; tol = 2e-5, maxouter = 8)
    return a.parm[imPFEI], TASOPT.current_factor_vector(a), length(h)
end

function e2()
    n = 12
    path = [(8.0 + 4.0 * t + 0.4 * sin(5t), 22.0 + 10.0 * t) for t in range(0, 1, length = n)]
    probes = (0.0, 1e-2, -1e-2)    # relative AR steps: point and central-difference probes
    rows = String["step,probe,AR,sweep,strategy,PFEI,PFEI_err_pct,factor_err_true,indicator,nsolves_cum,wall_s"]
    roms = Dict(:trust => TASOPT.WingBodyROM(mode = :trust), :outer1 => nothing, :frozen => nothing, :input => nothing,
                :calibrated => TASOPT.WingBodyROM(mode = :trust))
    nsol = Dict(k => 0 for k in keys(roms))
    Ffrozen = nothing
    for (k, (AR0, sw)) in enumerate(path), (ip, dp) in enumerate(probes)
        AR = AR0 * (1 + dp)
        Pt, Ft, np = truth(AR, sw)
        @printf("step %2d probe %d AR %.3f sweep %.2f  truth PFEI %.5f (%d passes)\n", k, ip, AR, sw, Pt, np)
        push!(rows, @sprintf("%d,%d,%.5f,%.3f,truth,%.6f,0,0,0,0,0", k, ip, AR, sw, Pt))
        # input factors (no panel model)
        a = design(AR, sw); t = @elapsed size_aircraft!(a; printiter = false)
        push!(rows, @sprintf("%d,%d,%.5f,%.3f,input,%.6f,%.5f,%.6f,,0,%.3f", k, ip, AR, sw, a.parm[imPFEI],
            100 * (a.parm[imPFEI] / Pt - 1), TASOPT.factor_error(TASOPT.current_factor_vector(a), Ft), t))
        # frozen: factors from the first design's panel solve, never updated
        if Ffrozen === nothing
            a0 = design(path[1]...); size_aircraft!(a0; printiter = false)
            Ffrozen = TASOPT.panel_factor_vector(a0); nsol[:frozen] += 1
        end
        a = design(AR, sw); TASOPT.apply_factor_vector!(a, Ffrozen)
        t = @elapsed size_aircraft!(a; printiter = false)
        push!(rows, @sprintf("%d,%d,%.5f,%.3f,frozen,%.6f,%.5f,%.6f,,%d,%.3f", k, ip, AR, sw, a.parm[imPFEI],
            100 * (a.parm[imPFEI] / Pt - 1), TASOPT.factor_error(Ffrozen, Ft), nsol[:frozen], t))
        # one panel solve per evaluation, at the start geometry, then one sizing
        a = design(AR, sw)
        t = @elapsed begin
            size_aircraft!(a; printiter = false)
            F1 = TASOPT.panel_factor_vector(a); nsol[:outer1] += 1
            TASOPT.apply_factor_vector!(a, F1); size_aircraft!(a; printiter = false)
        end
        push!(rows, @sprintf("%d,%d,%.5f,%.3f,outer1,%.6f,%.5f,%.6f,,%d,%.3f", k, ip, AR, sw, a.parm[imPFEI],
            100 * (a.parm[imPFEI] / Pt - 1), TASOPT.factor_error(F1, Ft), nsol[:outer1], t))
        # trust-region ROM shared along the whole path
        rom = roms[:trust]
        a = design(AR, sw)
        TASOPT.apply_factor_vector!(a, rom.anchored ? rom.F0 : TASOPT.current_factor_vector(a))
        t = @elapsed size_aircraft!(a; printiter = false, aero_update! = rom)
        ind = rom.anchored ? maximum(abs.(TASOPT.wingbody_geometry(a) .- rom.g0)) / rom.radius : NaN
        push!(rows, @sprintf("%d,%d,%.5f,%.3f,trust,%.6f,%.5f,%.6f,%.4f,%d,%.3f", k, ip, AR, sw, a.parm[imPFEI],
            100 * (a.parm[imPFEI] / Pt - 1), TASOPT.factor_error(TASOPT.current_factor_vector(a), Ft), ind, rom.nsolves, t))
        # calibrated ROM: input factors at the first design, panel-predicted changes elsewhere.
        # PFEI_err_pct holds the difference from the input-factor sizing at this design.
        rc = roms[:calibrated]
        Pin = parse(Float64, split(rows[end-3], ',')[6])
        if !rc.anchored
            a0 = design(path[1]...); size_aircraft!(a0; printiter = false); TASOPT.calibrate!(rc, a0)
        end
        a = design(AR, sw)
        t = @elapsed size_aircraft!(a; printiter = false, aero_update! = rc)
        Fin = TASOPT.current_factor_vector(design(AR, sw))
        push!(rows, @sprintf("%d,%d,%.5f,%.3f,calibrated,%.6f,%.5f,%.6f,,%d,%.3f", k, ip, AR, sw, a.parm[imPFEI],
            100 * (a.parm[imPFEI] / Pin - 1), TASOPT.factor_error(TASOPT.current_factor_vector(a), Fin), rc.nsolves, t))
    end
    write(joinpath(OUT, "rom_e2.csv"), join(rows, "\n") * "\n")
    rom = roms[:trust]
    open(joinpath(OUT, "rom_e2_trust_log.csv"), "w") do io
        println(io, "solve,call,pred_err,radius")
        for (i, r) in enumerate(rom.log)
            @printf(io, "%d,%d,%.6f,%.4f\n", i, r.call, r.err, r.radius)
        end
    end
end

e1()
e2()
