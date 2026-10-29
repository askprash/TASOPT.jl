# Panel-updated wing-body factors inside aircraft sizing.
#
# The factors TASOPT reads from its input file (fuselage overspeed at the wing,
# lift carryover, tip rolloff, tail downwash, fuselage moment) are replaced by
# values from the 3-D panel model (`aerodynamics.wingbody_factors`). A
# `WingBodyROM` decides when to re-run the panel model:
#
#   :every   panel solve at every sizing iteration (reference, expensive)
#   :outer   one panel solve per sizing pass; passes repeat until the factors
#            the design was sized with match the panel model at the result
#   :trust   reduced-order model F(g) = F0 + J (g - g0) in dimensionless
#            geometry g, re-anchored by a panel solve only when a settled
#            sizing iterate leaves a trust radius; J is learnt from
#            successive solves (Broyden).

const WB_FACTOR_NAMES = (:fduo, :fdus, :fdut, :fLo, :fLt, :depsda, :CMVf1, :CLMf0)

# |∂PFEI/∂F| / PFEI on the default aircraft (test/benchmark_results/wingbody_rom/
# factor_sensitivity.csv): weights the factor error so it reads as a PFEI fraction.
const WB_FACTOR_WEIGHTS = [0.4548, 1.6439, 0.5835, 0.0829, 0.0207, 0.1522, 1.970e-4, 1.939e-4] ./ 0.9458

"""
    factor_error(Fa, Fb)

PFEI-weighted difference of two wing-body factor vectors, Σ wₖ|Faₖ - Fbₖ|: the
fractional PFEI change the difference would cause to first order.
"""
factor_error(Fa, Fb) = sum(WB_FACTOR_WEIGHTS .* abs.(Fa .- Fb))

"""
    current_factor_vector(ac; ip = ipcruise1)

Wing-body factors currently held by `ac`, in the order of `WB_FACTOR_NAMES`.
"""
function current_factor_vector(ac; ip = ipcruise1)
    p = view(ac.para, :, ip, 1)
    return [p[iafduo], p[iafdus], p[iafdut], ac.wing.fuse_lift_carryover, ac.wing.tip_lift_loss,
            ac.htail.downwash_factor, ac.parg[igCMVf1], ac.parg[igCLMf0]]
end

"""
    apply_factor_vector!(ac, F)

Writes the wing-body factors `F` into `ac` (overspeeds at every mission point).
"""
function apply_factor_vector!(ac, F)
    ac.para[iafduo, :, :] .= F[1]
    ac.para[iafdus, :, :] .= F[2]
    ac.para[iafdut, :, :] .= F[3]
    ac.wing.fuse_lift_carryover = F[4]
    ac.wing.tip_lift_loss = F[5]
    ac.htail.downwash_factor = F[6]
    ac.parg[igCMVf1] = F[7]
    ac.parg[igCLMf0] = F[8]
    return ac
end

"""
    panel_factor_vector(ac; mesh = (;), ip = ipcruise1)

Runs the panel model on the current geometry at mission point `ip` and returns
the wing-body factor vector. `mesh` is passed to `wingbody_factors`.
"""
function panel_factor_vector(ac; mesh = (;), ip = ipcruise1)
    M = ac.para[iaMach, ip, 1]
    w = ac.wing.layout
    xroot = w.box_x - w.spar_box_x_c * w.root_chord
    body = aerodynamics.fuselage_mesh(ac.fuselage; nx = get(mesh, :nx, 48), nθ = get(mesh, :nθ, 16),
        xfine = (xroot - 0.2w.root_chord, xroot + 1.2w.root_chord))
    fdu = aerodynamics.fuselage_overspeed(ac.fuselage, ac.wing, M; mesh = body)
    f = aerodynamics.wingbody_factors(ac; ip = ip, diagnostics = false, mesh...)
    return [fdu..., f.fLo, f.fLt, f.depsda, f.CMVf1, f.CLMf0]
end

"""
    wingbody_geometry(ac; ip = ipcruise1)

Dimensionless geometry and flight-condition vector the factors depend on,
scaled so that each entry is of order one.
"""
function wingbody_geometry(ac; ip = ipcruise1)
    w, h, f = ac.wing, ac.htail, ac.fuselage
    L = f.layout.x_end - f.layout.x_nose
    R = f.layout.cross_section.radius
    xle = w.layout.box_x - w.layout.spar_box_x_c * w.layout.root_chord
    p = view(ac.para, :, ip, 1)
    return [w.layout.AR / 10, w.layout.sweep / 30, 10 * w.layout.ηo, 3 * w.layout.ηs,
            w.inboard.λ, 4 * w.outboard.λ, w.layout.z / R, (xle - f.layout.x_nose) / L,
            4 * h.layout.S / w.layout.S, 2 * (h.layout.box_x - w.layout.box_x) / w.layout.span,
            h.layout.AR / 5, p[iaMach], 2 * p[iaCL], 10 * R / L, p[iarcls], p[iarclt]]
end

"""
    WingBodyROM(; mode = :trust, radius = 0.05, tol = 2e-4, mesh = (;))

Controls when the panel model updates the wing-body factors during sizing.
Pass it to [`size_aircraft_wingbody!`](@ref), or directly as
`size_aircraft!(ac; aero_update! = rom)` for the `:every` and `:trust` modes.

`radius` is the trust radius in the ∞-norm of `wingbody_geometry` (about a 5 %
relative change by default), never reduced below `rmin`; `tol` is the accepted
`factor_error`. The ROM keeps its anchor and Jacobian between calls, so one
object can serve a whole optimization. See [`calibrate!`](@ref) to keep
calibrated input factors at a reference design.
"""
mutable struct WingBodyROM
    mode::Symbol
    radius::Float64
    rmin::Float64            # floor on the trust radius
    tol::Float64
    mesh::NamedTuple
    g0::Vector{Float64}
    F0::Vector{Float64}
    J::Matrix{Float64}
    anchored::Bool
    glast::Vector{Float64}   # geometry at the previous hook call
    offset::Vector{Float64}  # added to panel factors (calibration), zero by default
    nsolves::Int
    ncalls::Int
    log::Vector{NamedTuple}
end

function WingBodyROM(; mode::Symbol = :trust, radius = 0.05, rmin = 0.01, tol = 2e-4, mesh = (;))
    mode in (:every, :outer, :trust) || error("WingBodyROM mode must be :every, :outer or :trust")
    nF = length(WB_FACTOR_NAMES)
    return WingBodyROM(mode, radius, rmin, tol, mesh, Float64[], zeros(nF), zeros(nF, 0), false,
        Float64[], zeros(nF), 0, 0, NamedTuple[])
end

"Predicted factors at geometry `g`."
predict(rom::WingBodyROM, g) = rom.F0 .+ rom.J * (g .- rom.g0)

# Panel solve at the current design; measures the ROM's prediction error there,
# updates the Jacobian (Broyden) and the trust radius, and re-anchors.
function anchor!(rom::WingBodyROM, ac, g)
    F = panel_factor_vector(ac; mesh = rom.mesh)
    rom.nsolves += 1
    err = NaN
    if rom.anchored
        Fp = predict(rom, g)
        err = factor_error(F, Fp)
        s = g .- rom.g0
        ss = sum(abs2, s)
        ss > 0 && (rom.J .+= ((F .- Fp) * s') ./ ss)
        if err > rom.tol
            rom.radius = max(rom.radius / 2, rom.rmin)
        elseif err < rom.tol / 4
            rom.radius = min(2rom.radius, 0.4)
        end
    else
        rom.J = zeros(length(F), length(g))
    end
    rom.g0, rom.F0, rom.anchored = copy(g), F, true
    push!(rom.log, (call = rom.ncalls, err = err, radius = rom.radius, F = F))
    return F
end

"""
    (rom::WingBodyROM)(ac, iter)

Sizing-loop hook: sets the wing-body factors of `ac` for the current geometry.
"""
function (rom::WingBodyROM)(ac, iter)
    ac.wing.layout.S > 0 || return nothing   # first iteration: wing not sized yet
    rom.ncalls += 1
    g = wingbody_geometry(ac)
    # The sizing loop restarts from initial weights, so its first iterates are far
    # from the final design. Only re-anchor once the iterate has settled (moved
    # less than radius/5 since the previous iteration); predict until then.
    settled = length(rom.glast) == length(g) && maximum(abs.(g .- rom.glast)) < rom.radius / 5
    rom.glast = g
    F = if rom.mode == :every || !rom.anchored || (settled && maximum(abs.(g .- rom.g0)) > rom.radius)
        anchor!(rom, ac, g)
    else
        predict(rom, g)
    end
    apply_factor_vector!(ac, F .+ rom.offset)
    return nothing
end

"""
    calibrate!(rom, ac)

Anchors `rom` with a panel solve at the current (sized) design of `ac` and sets
an additive offset so that the factors applied there equal the factors `ac`
already holds (e.g. hand-calibrated inputs). Away from that design the panel
model then supplies only the *change* of each factor with geometry.
"""
function calibrate!(rom::WingBodyROM, ac)
    Fin = current_factor_vector(ac)
    rom.offset .= 0
    F = anchor!(rom, ac, wingbody_geometry(ac))
    rom.offset .= Fin .- F
    return rom
end

"""
    size_aircraft_wingbody!(ac, rom; tol = rom.tol, maxouter = 6, verify = false, printiter = false)

Sizes `ac` with panel-updated wing-body factors. Returns a vector of named
tuples, one per sizing pass, with PFEI, the factors and the consistency error.

* `:every`, `:trust`: one `size_aircraft!` call with `rom` as the hook. With
  `verify = true` a final panel solve measures the error of the factors in use
  (and re-anchors a `:trust` ROM).
* `:outer`: repeat {panel solve, size} until the factors the design was sized
  with agree with the panel model at the resulting design within `tol`.
"""
function size_aircraft_wingbody!(ac, rom::WingBodyROM; tol = rom.tol, maxouter::Int = 6,
        verify::Bool = false, printiter::Bool = false)
    hist = NamedTuple[]
    if rom.mode == :outer
        F = panel_factor_vector(ac; mesh = rom.mesh); rom.nsolves += 1
        for k in 1:maxouter
            apply_factor_vector!(ac, F .+ rom.offset)
            size_aircraft!(ac; printiter = printiter)
            Fnew = panel_factor_vector(ac; mesh = rom.mesh); rom.nsolves += 1
            err = factor_error(Fnew, F)
            push!(hist, (pass = k, PFEI = ac.parm[imPFEI], F = F, err = err, nsolves = rom.nsolves))
            err < tol && break
            F = Fnew
        end
    else
        size_aircraft!(ac; printiter = printiter, aero_update! = rom)
        err = NaN
        if verify
            Fused = current_factor_vector(ac)
            if rom.mode == :trust
                anchor!(rom, ac, wingbody_geometry(ac))
                err = rom.log[end].err
            else
                err = factor_error(panel_factor_vector(ac; mesh = rom.mesh), Fused)
                rom.nsolves += 1
            end
        end
        push!(hist, (pass = 1, PFEI = ac.parm[imPFEI], F = current_factor_vector(ac), err = err, nsolves = rom.nsolves))
    end
    return hist
end
