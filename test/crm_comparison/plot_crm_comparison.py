"""
plot_crm_comparison.py

Figures and the design-point table comparing TASOPT.jl with NASA CRM data.

Inputs
  test/benchmark_results/crm_comparison/data/*.csv     CRM experiment and DPW CFD (see SOURCES.md)
  test/benchmark_results/crm_comparison/tasopt/*.csv   crm_tasopt_aero.jl, opt737_aero.jl
Outputs (test/benchmark_results/crm_comparison/)
  fig_drag_polar.png, fig_drag_breakdown.png, fig_drag_rise.png, fig_span_loading.png,
  comparison_table.csv, context_737_table.csv

Run (from the repository root; needs numpy, pandas, matplotlib):
  python3 test/crm_comparison/plot_crm_comparison.py
"""

import pathlib

import matplotlib
import matplotlib.ticker
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

matplotlib.use("Agg")

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "test" / "benchmark_results" / "crm_comparison"
DATA = OUT / "data"
TAS = OUT / "tasopt"

AR_CRM = 9.0
COUNT = 1e-4

# Okabe-Ito palette, one colour per data family across all figures
C_TAS = "#D55E00"   # TASOPT
C_EXP = "#000000"   # NTF experiment (classical corrections)
C_TW = "#7f7f7f"    # NTF experiment (TWICS corrections)
C_CFD = "#0072B2"   # DPW CFD
C_ALT = "#009E73"   # secondary TASOPT case
C_737 = "#CC79A7"

plt.rcParams.update({
    "font.family": "sans-serif", "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.7,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.labelsize": 8, "ytick.labelsize": 8,
    "legend.fontsize": 7.5, "legend.frameon": False, "lines.linewidth": 1.4, "lines.markersize": 4,
    "figure.dpi": 100, "savefig.dpi": 200, "savefig.bbox": "tight", "axes.grid": True,
    "grid.color": "0.88", "grid.linewidth": 0.5,
})


def save(fig, name):
    fig.savefig(OUT / name)
    plt.close(fig)
    print("wrote", (OUT / name).relative_to(ROOT))


def mdd_plus20(M, CD, dcounts=20.0):
    """Mach where CD first exceeds CD(M=0.70) by `dcounts` (linear interpolation)."""
    M, CD = np.asarray(M, float), np.asarray(CD, float)
    o = np.argsort(M)
    M, CD = M[o], CD[o]
    c0 = np.interp(0.70, M, CD)
    d = CD - c0 - dcounts * COUNT
    for i in range(1, len(M)):
        if M[i] > 0.70 and d[i] >= 0 > d[i - 1]:
            return M[i - 1] + (M[i] - M[i - 1]) * (-d[i - 1]) / (d[i] - d[i - 1])
    return np.nan


def polar_slope_e(CL, CD, lo=0.2, hi=0.5):
    """1/(pi AR dCD/dCL^2) from a least-squares CD = CD0 + k CL^2 fit (same as data/crm_span_loading.csv)."""
    CL, CD = np.asarray(CL, float), np.asarray(CD, float)
    m = (CL >= lo - 1e-9) & (CL <= hi + 1e-9)
    k = np.polyfit(CL[m] ** 2, CD[m], 1)[0]
    return 1.0 / (np.pi * AR_CRM * k)


# ── load ──────────────────────────────────────────────────────────────────────
pol = pd.read_csv(DATA / "crm_drag_polar.csv")
brk = pd.read_csv(DATA / "crm_drag_breakdown.csv")
rise = pd.read_csv(DATA / "crm_drag_rise.csv")
tas = {t: pd.read_csv(TAS / f"tasopt_crm_polar_M085_{t}.csv") for t in ("Re5M", "Re30M", "Re40M")}
tdr = {t: pd.read_csv(TAS / f"tasopt_crm_dragrise_CL050_{t}.csv") for t in ("Re5M", "Re30M", "Re40M")}
tdp = {t: pd.read_csv(TAS / f"tasopt_crm_designpoint_{t}.csv").iloc[0] for t in ("Re5M", "Re30M", "Re40M")}
tsens = pd.read_csv(TAS / "tasopt_crm_dragrise_toc_sensitivity_Re5M.csv")
span = pd.read_csv(TAS / "tasopt_crm_spanload_Re5M.csv")
o737 = pd.read_csv(TAS / "opt737_cruise.csv").iloc[0]
d737 = pd.read_csv(TAS / "opt737_dragrise.csv")
geo = pd.read_csv(TAS / "tasopt_crm_geometry.csv").set_index("quantity")["value"]

ntf = pol[(pol.source == "NTF197-data") & (pol.row_type == "exp_point")].copy()
ntf["Re"] = ntf.Re_cref_million.round(0)


def ntf_pts(config, corr, re):
    d = ntf[(ntf.config == config) & (ntf.correction == corr) & (ntf.Re == re)]
    return d.sort_values("CL")


def ntf_cl05(config, corr, re):
    """Mean of the repeat-run CL = 0.5 interpolations (DPW-4 Table II method)."""
    d = pol[(pol.source == "NTF197-data") & (pol.row_type == "exp_interp_CL0.5") & (pol.config == config)
            & (pol.correction == corr) & (pol.Re_cref_million.round(0) == re)]
    m = d[d.statistic == "mean of repeat runs"]
    return float((m if len(m) else d[d.statistic == "interp at CL=0.5"]).CD.mean())


# ── reference numbers ─────────────────────────────────────────────────────────
ref = {
    "NTF WBT0 5M classical": ntf_cl05("WBT0", "classical", 5),
    "NTF WBT0 5M TWICS": ntf_cl05("WBT0", "TWICS", 5),
    "NTF WB 5M classical": ntf_cl05("WB", "classical", 5),
    "NTF WB 5M TWICS": ntf_cl05("WB", "TWICS", 5),
    "NTF WBT0 30M classical": ntf_cl05("WBT0", "classical", 30),
    "NTF WBT0 30M TWICS": ntf_cl05("WBT0", "TWICS", 30),
    "NTF WB 30M classical": ntf_cl05("WB", "classical", 30),
    "NTF WB 30M TWICS": ntf_cl05("WB", "TWICS", 30),
}
dpw4 = brk[(brk.source == "Morrison2010-DPW4stats") & brk.grid_or_condition.str.startswith("fine")]
dpw4_med = dpw4[dpw4.statistic.str.startswith("core median")].iloc[0]
dpw4_sd = dpw4[dpw4.statistic.str.startswith("core std")].iloc[0]
dpw4_cmp = dpw4[dpw4.statistic.str.startswith("component median")].iloc[0]
dpw6 = brk[(brk.source == "DerlagaMorrison2017-DPW6stats") & (brk.config == "WB")
           & brk.grid_or_condition.str.startswith("L5")].iloc[0]
dpw6_sd = pol[(pol.source == "DerlagaMorrison2017-DPW6stats") & (pol.config == "WB")
              & (pol.statistic == "std dev")].CD.iloc[-1]
dpw5 = brk[(brk.source == "Morrison2013-DPW5stats") & brk.grid_or_condition.str.startswith("L5")
           & brk.statistic.str.startswith("core median")].iloc[0]

# ── Figure 1: drag polar and Reynolds-number trend ───────────────────────────
fig, (a, b) = plt.subplots(1, 2, figsize=(8.6, 3.6), gridspec_kw={"width_ratios": [1.35, 1]})
band = pol[(pol.source == "DPW4-summary") & (pol.row_type == "cfd_plot_band")]
lo = band[band.statistic.str.contains("low")].sort_values("CL")
hi = band[band.statistic.str.contains("high")].sort_values("CL")
a.fill_betweenx(lo.CL, lo.CD, hi.CD.values, color=C_CFD, alpha=0.18, lw=0,
                label="DPW-4 CFD core band, WBT0 (read off plot)")
a.errorbar(dpw4_med.CD_total, 0.5, xerr=dpw4_sd.CD_total, fmt="s", color=C_CFD, ms=5, capsize=2,
           label="DPW-4 CFD fine-grid median ±1σ, WBT0")
a.errorbar(dpw6.CD_total, 0.5, xerr=dpw6_sd, fmt="D", mfc="white", color=C_CFD, ms=4.5, capsize=2,
           label="DPW-6 CFD median ±1σ, WB")
d = ntf_pts("WBT0", "classical", 5)
a.plot(d.CD, d.CL, "o", color=C_EXP, ms=3.5, label="NTF 197 WBT0, Re 5M (classical)")
d = ntf_pts("WB", "classical", 5)
a.plot(d.CD, d.CL, "o", mfc="white", color=C_EXP, ms=3.5, label="NTF 197 WB, Re 5M (classical)")
t = tas["Re5M"]
ok = t.clpo >= 0.4 - 1e-9   # root section cl inside the C.air table (0.4-0.9)
a.plot(t.CD_WBT[ok], t.CL[ok], "-", color=C_TAS, label="TASOPT WBT0, Re 5M")
a.plot(t.CD_WB[ok], t.CL[ok], "--", color=C_TAS, label="TASOPT WB, Re 5M")
a.set_xlim(0.015, 0.045)
a.set_ylim(0.15, 0.68)
a.set_xlabel(r"$C_D$")
a.set_ylabel(r"$C_L$")
a.set_title("(a) Drag polar, M 0.85, Re 5M")
a.legend(loc="lower right", fontsize=6.6)

for cfg, mk in (("WBT0", "o"), ("WB", "s")):
    for corr, col in (("classical", C_EXP), ("TWICS", C_TW)):
        xs = [5, 20, 30]
        ys = [ntf_cl05(cfg, corr, r) for r in xs]
        b.plot(xs, ys, mk, color=col, mfc=col if cfg == "WBT0" else "white", ls="none",
               label=f"NTF {cfg} ({corr})")
res = [5, 30, 40]
b.plot(res, [tdp[f"Re{r}M"].CD_WBT for r in res], "-", marker="o", color=C_TAS, label="TASOPT WBT0")
b.plot(res, [tdp[f"Re{r}M"].CD_WB for r in res], "--", marker="s", mfc="white", color=C_TAS,
       label="TASOPT WB")
b.set_xscale("log")
b.set_xticks([5, 10, 20, 30, 40])
b.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
b.set_xticklabels(["5", "10", "20", "30", "40"])
b.set_xlabel(r"Re per $c_{ref}$ (millions)")
b.set_ylabel(r"$C_D$ at $C_L$ = 0.5")
b.set_title("(b) Reynolds-number trend, M 0.85")
b.legend(fontsize=6.8, ncol=1)
fig.tight_layout()
save(fig, "fig_drag_polar.png")

# ── Figure 2: drag breakdown at M 0.85, CL 0.5, Re 5M ────────────────────────
t5 = tdp["Re5M"]
fig, ax = plt.subplots(figsize=(7.4, 3.4))
bars = [
    ("DPW-4 CFD\nWBT0 median", dpw4_med.CD_friction, dpw4_med.CD_pressure, None),
    ("TASOPT\nWBT0", t5.CDfric_WBT, t5.CDpres_WBT, t5.CDi),
    ("DPW-6 CFD\nWB median", dpw6.CD_friction, dpw6.CD_pressure, None),
    ("TASOPT\nWB", t5.CDfric_WBT - t5.CDhtail_fric, t5.CDpres_WBT - (t5.CDhtail - t5.CDhtail_fric), t5.CDi),
]
x = np.arange(len(bars))
for i, (lab, fr, pr, cdi) in enumerate(bars):
    col = C_TAS if "TASOPT" in lab else C_CFD
    ax.bar(i, fr / COUNT, 0.6, color=col, alpha=0.9, label="skin friction" if i < 2 else None)
    if cdi is None:
        ax.bar(i, pr / COUNT, 0.6, bottom=fr / COUNT, color=col, alpha=0.45,
               label="pressure (incl. induced, wave)" if i == 0 else None)
    else:
        ax.bar(i, (pr - cdi) / COUNT, 0.6, bottom=fr / COUNT, color=col, alpha=0.45,
               label="pressure: profile + wave" if i == 1 else None)
        ax.bar(i, cdi / COUNT, 0.6, bottom=(fr + pr - cdi) / COUNT, color=col, alpha=0.2, hatch="///",
               edgecolor=col, lw=0, label="pressure: Trefftz induced" if i == 1 else None)
    ax.text(i, (fr + pr) / COUNT + 4, f"{(fr + pr) / COUNT:.0f}", ha="center", fontsize=8)
    ax.text(i, fr / COUNT / 2, f"{fr / COUNT:.0f}", ha="center", va="center", fontsize=7.5, color="white")
    ax.text(i, (fr + pr / 2) / COUNT, f"{pr / COUNT:.0f}", ha="center", va="center", fontsize=7.5)
for i, key in ((0, "NTF WBT0 5M classical"), (2, "NTF WB 5M classical")):
    ax.plot([i - 0.38, i + 0.38], [ref[key] / COUNT] * 2, "-", color=C_EXP, lw=1.6,
            label="NTF 197 experiment (classical)" if i == 0 else None)
for i, key in ((0, "NTF WBT0 5M TWICS"), (2, "NTF WB 5M TWICS")):
    ax.plot([i - 0.38, i + 0.38], [ref[key] / COUNT] * 2, "--", color=C_TW, lw=1.2,
            label="NTF 197 experiment (TWICS)" if i == 0 else None)
cen = (t5.CDwing - t5.CDwing_exposed) / COUNT
for i in (1, 3):
    tot = bars[i][1] + bars[i][2]
    ax.annotate("", xy=(i + 0.36, tot / COUNT - cen), xytext=(i + 0.36, tot / COUNT),
                arrowprops=dict(arrowstyle="-|>", color="0.25", lw=0.9))
ax.text(3.42, (bars[3][1] + bars[3][2]) / COUNT - cen / 2, f"−{cen:.0f} if wing cd\non exposed\narea only",
        fontsize=6.8, va="center", color="0.25")
ax.set_xticks(x)
ax.set_xticklabels([b[0] for b in bars])
ax.set_ylabel("drag counts")
ax.set_ylim(0, 400)
ax.set_xlim(-0.5, 4.1)
ax.set_title(r"Drag breakdown at M 0.85, $C_L$ 0.5, Re 5M (counts on $S_{ref}$)")
ax.legend(loc="upper left", fontsize=6.8, ncol=3, bbox_to_anchor=(0.0, 1.0))
ax.grid(axis="x", visible=False)
fig.tight_layout()
save(fig, "fig_drag_breakdown.png")

# ── Figure 3: drag rise at CL 0.5 ─────────────────────────────────────────────
fig, (a, b) = plt.subplots(1, 2, figsize=(8.6, 3.5))
er = rise[(rise.row_type == "exp_interp_CL0.5")].copy()
er["Re"] = er.Re_cref_million.round(0)
cb = rise[rise.row_type == "cfd_plot_band"].groupby("M").CD.agg(["min", "max"]).reset_index()
for ax_, rel in ((a, False), (b, True)):
    c0 = np.interp(0.70, cb.M, cb["min"]) if rel else 0.0
    c1 = np.interp(0.70, cb.M, cb["max"]) if rel else 0.0
    ax_.fill_between(cb.M, (cb["min"] - c0) / (COUNT if rel else 1), (cb["max"] - c1) / (COUNT if rel else 1),
                     color=C_CFD, alpha=0.18, lw=0, label="DPW-4 CFD, WBT0 (read off plot)")
    for cfg, mk in (("WBT0", "o"), ("WB", "s")):
        for corr, col in (("classical", C_EXP), ("TWICS", C_TW)):
            d = er[(er.config == cfg) & (er.correction == corr) & (er.Re == 5)].sort_values("M")
            y = d.CD - (np.interp(0.70, d.M, d.CD) if rel else 0.0)
            ax_.plot(d.M, y / (COUNT if rel else 1), mk + "-", color=col, mfc=col if cfg == "WBT0" else "white",
                     lw=0.8, ms=3.5, label=f"NTF {cfg} ({corr})")
    t = tdr["Re5M"]
    ax_.plot(t.M, (t.CD_WBT - (np.interp(0.70, t.M, t.CD_WBT) if rel else 0)) / (COUNT if rel else 1),
             "-", color=C_TAS, label="TASOPT WBT0")
    if rel:
        s = tsens[tsens.case == "outboard t/c +0.02"]
        ax_.plot(s.M, (s.CD_WBT - np.interp(0.70, s.M, s.CD_WBT)) / COUNT, ":", color=C_TAS, lw=1.1,
                 label="TASOPT, outboard t/c +0.02")
a.set_ylabel(r"$C_D$ at $C_L$ = 0.5")
a.set_title("(a) Drag vs Mach, Re 5M")
a.set_ylim(0.022, 0.036)
b.axhline(20, color="0.4", lw=0.7, ls="--")
b.text(0.705, 21.5, "+20 counts (Mdd definition)", fontsize=7, color="0.3")
b.set_ylabel(r"$C_D - C_D(M{=}0.70)$  [counts]")
b.set_title("(b) Drag rise relative to M 0.70")
b.set_ylim(-5, 80)
for ax_ in (a, b):
    ax_.set_xlim(0.69, 0.91)
    ax_.set_xlabel("Mach")
a.legend(fontsize=6.6, loc="upper left")
b.legend(handles=[l for l in b.get_lines() if l.get_color() == C_TAS], fontsize=6.6, loc="upper left")
fig.tight_layout()
save(fig, "fig_drag_rise.png")

# ── Figure 4: span loading ────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(4.6, 3.1))
eta = np.linspace(0, 1, 201)
lift = 0.5 * 383.69 / (58.763 * 7.0053)        # ∫0^1 c·cl/cref dη at CL 0.5
ell = 4 / np.pi * lift * np.sqrt(1 - eta ** 2)
ax.plot(eta, ell, "--", color="0.45", lw=1.0, label="elliptic, same lift")
ax.plot(span.eta, span.ccl_over_cref, "-", color=C_TAS, label=f"TASOPT (e = {t5.e:.3f})")
ax.axvline(geo["eta_o"], color="0.7", lw=0.7)
ax.axvline(geo["eta_s"], color="0.7", lw=0.7)
ax.text(geo["eta_o"] + 0.01, 0.80, "side of body", fontsize=6.5, color="0.4", rotation=90, va="top")
ax.text(geo["eta_s"] + 0.01, 0.80, "Yehudi break", fontsize=6.5, color="0.4", rotation=90, va="top")
ax.set_xlabel(r"$\eta = 2y/b$")
ax.set_ylabel(r"$c\,c_\ell / c_{ref}$")
ax.set_xlim(0, 1)
ax.set_ylim(0, None)
ax.set_title(r"Spanwise loading, $C_L$ 0.5 (no public CRM table)")
ax.set_ylim(0, 0.85)
ax.legend(fontsize=7, loc="lower left")
fig.tight_layout()
save(fig, "fig_span_loading.png")

# ── Design-point table ────────────────────────────────────────────────────────
cdi_e1 = 0.25 / (np.pi * AR_CRM)
mdd_tas = mdd_plus20(tdr["Re5M"].M, tdr["Re5M"].CD_WBT)
mdd_exp = {}
for cfg in ("WBT0", "WB"):
    for corr in ("classical", "TWICS"):
        d = er[(er.config == cfg) & (er.correction == corr) & (er.Re == 5)]
        mdd_exp[(cfg, corr)] = mdd_plus20(d.M, d.CD)
cbm = rise[rise.row_type == "cfd_plot_band"].groupby("M").CD.median().reset_index()
mdd_cfd = mdd_plus20(cbm.M, cbm.CD)
e_pol_tas = polar_slope_e(tas["Re5M"].CL[tas["Re5M"].clpo >= 0.4], tas["Re5M"].CD_WBT[tas["Re5M"].clpo >= 0.4],
                          lo=0.3)
e_pol_tas_wb = polar_slope_e(tas["Re5M"].CL[tas["Re5M"].clpo >= 0.4], tas["Re5M"].CD_WB[tas["Re5M"].clpo >= 0.4],
                             lo=0.3)
d = ntf_pts("WBT0", "classical", 5)
e_pol_ntf = polar_slope_e(d.CL, d.CD, lo=0.3)
d = ntf_pts("WB", "classical", 5)
e_pol_ntf_wb = polar_slope_e(d.CL, d.CD, lo=0.3)

rows = [
    ("CD, WBT0, Re 5M", t5.CD_WBT, ref["NTF WBT0 5M classical"], ref["NTF WBT0 5M TWICS"], dpw4_med.CD_total),
    ("CD, WB, Re 5M", t5.CD_WB, ref["NTF WB 5M classical"], ref["NTF WB 5M TWICS"], dpw6.CD_total),
    ("CD, WBT0, Re 30M", tdp["Re30M"].CD_WBT, ref["NTF WBT0 30M classical"], ref["NTF WBT0 30M TWICS"], np.nan),
    ("CD, WB, Re 30M", tdp["Re30M"].CD_WB, ref["NTF WB 30M classical"], ref["NTF WB 30M TWICS"], np.nan),
    ("CD skin friction, WBT0, Re 5M", t5.CDfric_WBT, np.nan, np.nan, dpw4_med.CD_friction),
    ("CD pressure (incl. induced), WBT0, Re 5M", t5.CDpres_WBT, np.nan, np.nan, dpw4_med.CD_pressure),
    ("CDp ideal = CD - CL^2/(pi AR), WBT0, Re 5M", t5.CD_WBT - cdi_e1,
     ref["NTF WBT0 5M classical"] - cdi_e1, ref["NTF WBT0 5M TWICS"] - cdi_e1, dpw4_med.CD_total - cdi_e1),
    ("CDi (Trefftz), e", t5.CDi, np.nan, np.nan, np.nan),
    ("L/D, WBT0, Re 5M", 0.5 / t5.CD_WBT, 0.5 / ref["NTF WBT0 5M classical"], 0.5 / ref["NTF WBT0 5M TWICS"],
     0.5 / dpw4_med.CD_total),
    ("polar-slope factor 1/(pi AR dCD/dCL^2), WBT0, CL 0.3-0.5", e_pol_tas, e_pol_ntf, np.nan, np.nan),
    ("polar-slope factor, WB, CL 0.3-0.5", e_pol_tas_wb, e_pol_ntf_wb, np.nan, np.nan),
    ("Mdd (CD(M0.70)+20 counts), WBT0, CL 0.5, Re 5M", mdd_tas, mdd_exp[("WBT0", "classical")],
     mdd_exp[("WBT0", "TWICS")], mdd_cfd),
    ("Mdd, WB", mdd_plus20(tdr["Re5M"].M, tdr["Re5M"].CD_WB), mdd_exp[("WB", "classical")],
     mdd_exp[("WB", "TWICS")], np.nan),
]
tab = pd.DataFrame(rows, columns=["quantity", "TASOPT", "NTF_classical", "NTF_TWICS", "DPW_CFD"])
for c in ("NTF_classical", "NTF_TWICS", "DPW_CFD"):
    tab[f"dTASOPT_vs_{c}"] = tab.TASOPT - tab[c]
tab.to_csv(OUT / "comparison_table.csv", index=False, float_format="%.5f")
print("wrote", (OUT / "comparison_table.csv").relative_to(ROOT))
print(tab.to_string())
print(f"TASOPT e = {t5.e:.4f}; CDi = {t5.CDi:.5f}; CL^2/(pi AR) = {cdi_e1:.5f}")
print(f"wing centre-section share: {cen:.1f} counts (Re 5M); Re 30M: "
      f"{(tdp['Re30M'].CDwing - tdp['Re30M'].CDwing_exposed) / COUNT:.1f}")
print(f"DPW-4 components (fine median): wing {dpw4_cmp.CD_wing/COUNT:.1f}, fuse {dpw4_cmp.CD_fuselage/COUNT:.1f}, "
      f"htail {dpw4_cmp.CD_htail/COUNT:.1f}")
print(f"TASOPT components: wing prof {t5.CDwing/COUNT:.1f} (fric {t5.CDwing_fric/COUNT:.1f}), "
      f"fuse {t5.CDfuse/COUNT:.1f} (fric {t5.CDfuse_fric/COUNT:.1f}), htail {t5.CDhtail/COUNT:.1f}, "
      f"CDi {t5.CDi/COUNT:.1f}")

# ── 737 optimum context (non-dimensional) ─────────────────────────────────────
mdd_737 = mdd_plus20(d737.M, d737.CD)
t40 = tdp["Re40M"]
ctx = pd.DataFrame([
    ("Mach", 0.85, 0.85, o737.M),
    ("CL", 0.50, 0.50, o737.CL),
    ("Re per MAC (millions)", 40.0, 30.0, o737.Re_MAC / 1e6),
    ("AR", AR_CRM, AR_CRM, o737.AR),
    ("quarter-chord sweep (deg)", 35.0, 35.0, o737.sweep),
    ("t/c root, outboard (TASOPT normal-plane)", f"{geo['toc_root']:.3f}, {geo['toc_break_tip']:.3f}",
     "0.168, 0.120 (from streamwise)", f"{o737.toc_root:.3f}, {o737.toc_break:.3f}"),
    ("CD", t40.CD_WBT, ref["NTF WBT0 30M classical"], o737.CD),
    ("CDi (Trefftz)", t40.CDi, np.nan, o737.CDi),
    ("span efficiency e (Trefftz)", t40.e, np.nan, o737.e),
    ("CD - CDi", t40.CD_WBT - t40.CDi, np.nan, o737.CD - o737.CDi),
    ("CDp ideal = CD - CL^2/(pi AR)", t40.CDp_ideal_WBT, ref["NTF WBT0 30M classical"] - cdi_e1, o737.CDp_ideal),
    ("L/D", t40.LD_WBT, 0.5 / ref["NTF WBT0 30M classical"], o737.LD),
    ("ML/D", 0.85 * t40.LD_WBT, 0.85 * 0.5 / ref["NTF WBT0 30M classical"], o737.M * o737.LD),
    ("Mdd at cruise CL (+20 counts)", mdd_plus20(tdr["Re40M"].M, tdr["Re40M"].CD_WBT), mdd_exp[("WBT0", "classical")],
     mdd_737),
    ("cruise Mach - Mdd", 0.85 - mdd_plus20(tdr["Re40M"].M, tdr["Re40M"].CD_WBT),
     0.85 - mdd_exp[("WBT0", "classical")], o737.M - mdd_737),
    ("drag share: wing profile / fuselage / tails / nacelles",
     f"{t40.CDwing/t40.CD_WBT:.2f} / {t40.CDfuse/t40.CD_WBT:.2f} / {t40.CDhtail/t40.CD_WBT:.2f} / 0",
     "", f"{o737.CDwing/o737.CD:.2f} / {o737.CDfuse/o737.CD:.2f} / {(o737.CDhtail+o737.CDvtail)/o737.CD:.2f} / "
         f"{o737.CDnace/o737.CD:.2f}"),
    ("induced share CDi/CD", t40.CDi / t40.CD_WBT, np.nan, o737.CDi / o737.CD),
], columns=["quantity", "TASOPT CRM (WBT0, Re 40M)", "CRM NTF (WBT0, Re 30M)", "TASOPT 737 optimum (trimmed, cruise)"])
ctx.to_csv(OUT / "context_737_table.csv", index=False, float_format="%.4f")
print("wrote", (OUT / "context_737_table.csv").relative_to(ROOT))
print(ctx.to_string())
# drag of the fixed 737 optimum if its drag rise came 0.03 Mach earlier (TASOPT-vs-CRM Mdd offset)
dM = mdd_tas - mdd_exp[("WBT0", "classical")]
print(f"Mdd offset TASOPT - NTF (WBT0 classical) = {dM:.4f}; 737 optimum CD at M {o737.M + dM:.3f}: "
      f"{np.interp(o737.M + dM, d737.M, d737.CD):.5f} vs {o737.CD:.5f} at M {o737.M:.2f}")

# ── Figure 5: airfoil-database sensitivity (crm_airfoil_sensitivity.jl) ──────
sens_path = TAS / "tasopt_crm_airfoil_sensitivity.csv"
if sens_path.exists():
    af = pd.read_csv(sens_path)
    styles = {"C.air": ("-", "C.air (default)"), "Cl.air": ("--", "Cl.air (lower-surface laminar)"),
              "E.air": (":", "E.air (aft undercamber)")}
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.6, 3.5))
    d = ntf_pts("WBT0", "classical", 5)
    a.plot(d.CD, d.CL, "o", color=C_EXP, ms=3.5, label="NTF WBT0, Re 5M (classical)")
    d = er[(er.config == "WBT0") & (er.correction == "classical") & (er.Re == 5)].sort_values("M")
    b.plot(d.M, (d.CD - np.interp(0.70, d.M, d.CD)) / COUNT, "o-", color=C_EXP, lw=0.8, ms=3.5,
           label="NTF WBT0, Re 5M (classical)")
    rows_af = []
    for name, (ls, lab) in styles.items():
        s = af[(af.airfoil == name) & (af.Re == 5e6)]
        p, m = s[s.sweep == "CL"], s[s.sweep == "M"]
        a.plot(p.CD_WBT, p.CL, ls, color=C_TAS, label=f"TASOPT, {lab}")
        b.plot(m.M, (m.CD_WBT - np.interp(0.70, m.M, m.CD_WBT)) / COUNT, ls, color=C_TAS, label=f"TASOPT, {lab}")
        s30 = af[(af.airfoil == name) & (af.Re == 30e6) & (af.sweep == "CL")]
        rows_af.append((name, float(p[np.isclose(p.CL, 0.5)].CD_WBT.iloc[0]),
                        float(s30[np.isclose(s30.CL, 0.5)].CD_WBT.iloc[0]), mdd_plus20(m.M, m.CD_WBT)))
    b.axhline(20, color="0.4", lw=0.7, ls="--")
    a.set_xlim(0.018, 0.045); a.set_ylim(0.25, 0.68)
    a.set_xlabel(r"$C_D$"); a.set_ylabel(r"$C_L$"); a.set_title("(a) Drag polar, M 0.85, Re 5M, WBT0")
    b.set_xlim(0.69, 0.92); b.set_ylim(-5, 80)
    b.set_xlabel("Mach"); b.set_ylabel(r"$C_D - C_D(M{=}0.70)$  [counts]")
    b.set_title(r"(b) Drag rise at $C_L$ 0.5, Re 5M, WBT0")
    a.legend(fontsize=6.6, loc="lower right")
    fig.tight_layout()
    save(fig, "fig_airfoil_sensitivity.png")
    taf = pd.DataFrame(rows_af, columns=["airfoil", "CD_WBT_Re5M", "CD_WBT_Re30M", "Mdd_Re5M"])
    taf["dCD_Re5M_vs_NTF_counts"] = (taf.CD_WBT_Re5M - ref["NTF WBT0 5M classical"]) / COUNT
    taf["dCD_Re30M_vs_NTF_counts"] = (taf.CD_WBT_Re30M - ref["NTF WBT0 30M classical"]) / COUNT
    taf["dMdd_vs_NTF"] = taf.Mdd_Re5M - mdd_exp[("WBT0", "classical")]
    taf.to_csv(OUT / "airfoil_sensitivity_table.csv", index=False, float_format="%.5f")
    print(taf.to_string())
