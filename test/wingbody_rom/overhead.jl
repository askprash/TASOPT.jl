# Wall-time overhead of panel-updated wing-body factors against today's
# baseline (input factors), on one core.
#
#   A. component costs: panel update by mesh size (with a breakdown), ROM
#      prediction cost
#   B. one sizing: each update strategy and mesh, against a plain sizing
#   C. two optimizations (derivative-free BOBYQA; SLSQP with finite-difference
#      gradients) over AR, sweep and cruise CL, run with each strategy
#
# Run: julia --project=. test/wingbody_rom/overhead.jl
using TASOPT, Printf, Statistics, NLopt
include(__TASOPTindices__)
const A = TASOPT.aerodynamics
const OUT = joinpath(@__DIR__, "..", "benchmark_results", "wingbody_rom")

const MESHES = [(name = "coarse", m = (nx = 32, nθ = 12, nchord = 4, ninner = 4, nouter = 8)),
                (name = "default", m = (;)),
                (name = "fine", m = (nx = 72, nθ = 24, nchord = 8, ninner = 9, nouter = 18))]

base = load_default_model()
size_aircraft!(base; printiter = false); size_aircraft!(base; printiter = false)

medtime(f, n) = (f(); median([@elapsed(f()) for _ in 1:n]))
rows = String["section,case,mesh,unknowns_WB,seconds,overhead_s,overhead_pct,panel_solves,notes"]
add!(r) = (push!(rows, r); println(r))

# ---------------------------------------------------------------- A. components
t_size = medtime(() -> size_aircraft!(deepcopy(base); printiter = false), 30)
add!(@sprintf("A,plain size_aircraft! (deepcopy + size),-,0,%.4f,0,0,0,baseline", t_size))
for (; name, m) in MESHES
    t_upd = medtime(() -> TASOPT.panel_factor_vector(base; mesh = m), 3)
    # breakdown
    w, h, fu = base.wing, base.htail, base.fuselage
    xroot = w.layout.box_x - w.layout.spar_box_x_c * w.layout.root_chord
    body = A.fuselage_mesh(fu; nx = get(m, :nx, 48), nθ = get(m, :nθ, 16),
        xfine = (xroot - 0.2w.layout.root_chord, xroot + 1.2w.layout.root_chord))
    sw, _ = A.wing_lattice(w, fu; nchord = get(m, :nchord, 6), ninner = get(m, :ninner, 6), nouter = get(m, :nouter, 12))
    st, _ = A.htail_lattice(h, fu, w.layout.spar_box_x_c)
    M = base.para[iaMach, ipcruise1, 1]
    t_b = medtime(() -> A.PanelModel(body, A.LiftingSurface[]; Mach = M), 3)
    t_wb = medtime(() -> A.PanelModel(body, [sw]; Mach = M), 3)
    t_wbt = medtime(() -> A.PanelModel(body, [sw, st]; Mach = M), 3)
    N = A.PanelModel(body, [sw]; Mach = M).N
    add!(@sprintf("A,one panel update (all 8 factors),%s,%d,%.4f,,,1,=%.0f plain sizings", name, N, t_upd, t_upd / t_size))
    add!(@sprintf("A,  of which body-alone model (overspeed),%s,%d,%.4f,,,,%d body panels", name, N, t_b, length(body.area)))
    add!(@sprintf("A,  of which wing-body model,%s,%d,%.4f,,,,", name, N, t_wb))
    add!(@sprintf("A,  of which wing-body-tail model,%s,%d,%.4f,,,,", name, N, t_wbt))
    add!(@sprintf("A,  of which twist fit + loads + derivatives,%s,%d,%.4f,,,,", name, N, t_upd - t_b - t_wb - t_wbt))
end
rom = TASOPT.WingBodyROM(mode = :trust); a = deepcopy(base); TASOPT.size_aircraft_wingbody!(a, rom)
g = TASOPT.wingbody_geometry(a)
t_pred = medtime(() -> (for _ in 1:1000; rom(a, 2); end), 5) / 1000
add!(@sprintf("A,ROM call per sizing iteration (geometry + predict + apply),-,0,%.2e,,,0,", t_pred))

# ---------------------------------------------------------------- B. one sizing
function sizing_cost(strategy, m)
    ac = deepcopy(base)
    if strategy == "trust: new ROM"
        rom = TASOPT.WingBodyROM(mode = :trust, mesh = m)
        t = @elapsed TASOPT.size_aircraft_wingbody!(ac, rom); return t, rom.nsolves
    elseif strategy == "trust: ROM already anchored here"
        rom = TASOPT.WingBodyROM(mode = :trust, mesh = m); TASOPT.size_aircraft_wingbody!(deepcopy(base), rom)
        n0 = rom.nsolves; t = @elapsed TASOPT.size_aircraft_wingbody!(ac, rom); return t, rom.nsolves - n0
    elseif strategy == "trust: design moved 2 % in AR"
        rom = TASOPT.WingBodyROM(mode = :trust, mesh = m); TASOPT.size_aircraft_wingbody!(deepcopy(base), rom)
        ac.wing.layout.AR *= 1.02; n0 = rom.nsolves
        t = @elapsed TASOPT.size_aircraft_wingbody!(ac, rom); return t, rom.nsolves - n0
    elseif strategy == "trust: design moved 10 % in AR"
        rom = TASOPT.WingBodyROM(mode = :trust, mesh = m); TASOPT.size_aircraft_wingbody!(deepcopy(base), rom)
        ac.wing.layout.AR *= 1.10; n0 = rom.nsolves
        t = @elapsed TASOPT.size_aircraft_wingbody!(ac, rom); return t, rom.nsolves - n0
    elseif strategy == "one solve per sizing (lagged)"
        t = @elapsed begin
            F = TASOPT.panel_factor_vector(ac; mesh = m); TASOPT.apply_factor_vector!(ac, F)
            size_aircraft!(ac; printiter = false)
        end
        return t, 1
    elseif strategy == "outer fixed point"
        rom = TASOPT.WingBodyROM(mode = :outer, mesh = m)
        t = @elapsed TASOPT.size_aircraft_wingbody!(ac, rom); return t, rom.nsolves
    elseif strategy == "every sizing iteration"
        rom = TASOPT.WingBodyROM(mode = :every, mesh = m)
        t = @elapsed TASOPT.size_aircraft_wingbody!(ac, rom); return t, rom.nsolves
    end
end
for (; name, m) in MESHES[1:2]
    for s in ("trust: new ROM", "trust: ROM already anchored here", "trust: design moved 2 % in AR",
              "trust: design moved 10 % in AR", "one solve per sizing (lagged)", "outer fixed point", "every sizing iteration")
        sizing_cost(s, m)                      # warm up
        ts = [sizing_cost(s, m) for _ in 1:2]
        t, n = median(first.(ts)), ts[1][2]
        add!(@sprintf("B,%s,%s,,%.3f,%.3f,%.0f,%d,", s, name, t, t - t_size, 100 * (t / t_size - 1), n))
    end
end

# ---------------------------------------------------------------- C. optimizations
const LO, HI, X0 = [9.0, 24.0, 0.53], [11.5, 30.0, 0.60], [10.1, 26.0, 0.57]
function design(x)
    ac = deepcopy(base)
    ac.wing.layout.AR, ac.wing.layout.sweep = x[1], x[2]
    ac.htail.layout.sweep = x[2]
    ac.para[iaCL, ipclimb1+1:ipdescentn-1, 1] .= x[3]
    return ac
end
function evaluator(strategy, m)
    rom = strategy == "baseline" ? nothing :
          TASOPT.WingBodyROM(mode = strategy == "one solve per sizing (lagged)" ? :outer : :trust, mesh = m)
    nsz = Ref(0); nsol = Ref(0)
    if strategy == "trust ROM calibrated"
        TASOPT.calibrate!(rom, design(X0) |> (a -> (size_aircraft!(a; printiter = false); a)))
    end
    f = function (x)
        ac = design(x); nsz[] += 1
        try
            if strategy == "baseline"
                size_aircraft!(ac; printiter = false)
            elseif strategy == "one solve per sizing (lagged)"
                size_aircraft!(ac; printiter = false)
                F = TASOPT.panel_factor_vector(ac; mesh = m); nsol[] += 1
                TASOPT.apply_factor_vector!(ac, F); nsz[] += 1
                size_aircraft!(ac; printiter = false)
            else
                rom.anchored && TASOPT.apply_factor_vector!(ac, rom.F0 .+ rom.offset)
                size_aircraft!(ac; printiter = false, aero_update! = rom)
            end
            return ac.parm[imPFEI]
        catch
            return 10.0
        end
    end
    return f, rom, nsz, nsol
end
function run_opt(alg, strategy, m; maxeval)
    f, rom, nsz, nsol = evaluator(strategy, m)
    opt = NLopt.Opt(alg, 3)
    opt.lower_bounds, opt.upper_bounds = LO, HI
    opt.maxeval = maxeval
    opt.xtol_rel = 1e-4
    if alg == :LN_BOBYQA
        opt.initial_step = [0.25, 1.0, 0.01]
        opt.min_objective = (x, gr) -> f(x)
    else
        h = [1e-3, 1e-3, 1e-3]           # relative central-difference steps, as get_sensitivity does
        opt.min_objective = function (x, gr)
            fx = f(x)
            if length(gr) > 0
                for i in 1:3
                    xp = copy(x); xm = copy(x); d = h[i] * x[i]
                    xp[i] += d; xm[i] -= d
                    gr[i] = (f(xp) - f(xm)) / (2d)
                end
            end
            fx
        end
    end
    t = @elapsed (fmin, xmin, ret) = NLopt.optimize(opt, copy(X0))
    nsolves = strategy == "baseline" ? 0 : (strategy == "one solve per sizing (lagged)" ? nsol[] : rom.nsolves)
    return (t = t, f = fmin, x = xmin, nsizings = nsz[], nsolves = nsolves, ret = ret)
end
opt_rows = String["algorithm,strategy,mesh,seconds,overhead_s,overhead_pct,sizings,panel_solves,PFEI_opt,AR,sweep,CL,stop"]
for (alg, maxeval) in ((:LN_BOBYQA, 80), (:LD_SLSQP, 25))
    t_base = 0.0
    for (strategy, mname) in (("baseline", "default"), ("trust ROM", "coarse"), ("trust ROM", "default"),
                              ("trust ROM calibrated", "default"), ("one solve per sizing (lagged)", "default"))
        m = MESHES[findfirst(x -> x.name == mname, MESHES)].m
        r = run_opt(alg, strategy, m; maxeval = maxeval)
        strategy == "baseline" && (t_base = r.t)
        line = @sprintf("%s,%s,%s,%.2f,%.2f,%.0f,%d,%d,%.5f,%.3f,%.2f,%.4f,%s", alg, strategy, mname, r.t,
            r.t - t_base, 100 * (r.t / t_base - 1), r.nsizings, r.nsolves, r.f, r.x..., r.ret)
        push!(opt_rows, line); println(line)
    end
end
write(joinpath(OUT, "overhead_components_sizing.csv"), join(rows, "\n") * "\n")
write(joinpath(OUT, "overhead_optimization.csv"), join(opt_rows, "\n") * "\n")
