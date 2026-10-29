# NASA CRM geometry mapped onto TASOPT's planform model (included by crm_tasopt_aero.jl).
# Sources: test/benchmark_results/crm_comparison/data/crm_geometry.csv (Vassberg et al. 2008,
# Tables 1-2; fuselage and tail extents derived from the DPW-4 WBT0 IGES file).
#
# TASOPT's planform is a centre rectangle of chord co (0 ≤ η ≤ ηo) plus two trapezoidal panels.
# The CRM chords at side-of-body (η = 0.10), Yehudi break (η = 0.37) and tip are used as-is,
# which gives a TASOPT area S_t = 406.8 m² instead of the CRM's Wimpress Sref = 383.69 m².
# crm_tasopt_aero.jl runs TASOPT on S_t and converts all coefficients to Sref.
const INCH = 0.0254
const CRM = (
    Sref = 594_720 * INCH^2,          # 383.69 m², CRM reference area (Vassberg 2008, Table 1)
    b = 2313.5 * INCH,                # 58.763 m
    cref = 275.8 * INCH,              # 7.0053 m, Reynolds-number reference length
    sweep = 35.0,                     # quarter-chord sweep, deg
    bo = 2 * 115.675 * INCH,          # side-of-body span (η = 0.10), m
    ηs = 0.37,                        # Yehudi break
    co = 468.511 * INCH,              # chord at η = 0.10, m
    cs = 285.782 * INCH,              # chord at η = 0.37, m
    ct = 107.4 * INCH,                # chord at η = 1.00, m
    # TASOPT t/c is normal to the spar: (t/c)_streamwise / cos Λ.
    # Root: CRM 0.138 streamwise at η = 0.10 → 0.168, above the C.air range (0.09–0.145);
    # clipped to 0.145. Break/outboard: chord-weighted mean of the CRM outboard panel,
    # 0.0984 streamwise → 0.120 (TASOPT holds the break value constant to the tip).
    toc_root = 0.145,
    toc_break = 0.0984 / cosd(35.0),
    Rfuse = 0.5 * 244.1 * INCH,       # 3.100 m (max width, IGES-derived, approx.)
    lfuse = 2470.4 * INCH,            # 62.75 m (IGES-derived, approx.)
    # nose/cylinder/tail-cone breakpoints: not published; default_wide.toml values
    # (40 ft and 171 ft of 242 ft) scaled to the CRM length
    x_cyl_start = 40 / 242 * 2470.4 * INCH,
    x_cyl_end = 171 / 242 * 2470.4 * INCH,
    Sh = 1000 * 0.3048^2,             # 92.90 m² (Vassberg 2008)
    bh = 840 * INCH,                  # 21.34 m
    sweeph = 37.0,                    # deg
    boh = 2.0,                        # fuselage width at the tail root, m (assumed)
    λh = 0.373,                       # tip chord / chord at boh (CRM λ = 0.35 is to the centreline)
    # spanwise loading shape (cl_break/cl_root, cl_tip/cl_root): TASOPT wide-body defaults;
    # the CRM sectional loading is not tabulated in the public sources.
    rcls = 1.1320,
    rclt = 1.0266,
)
