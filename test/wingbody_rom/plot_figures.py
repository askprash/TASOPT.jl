"""Figures for the wing-body panel/ROM study.

Run: uv run --with matplotlib --with pandas python test/wingbody_rom/plot_figures.py [names...]
"""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

RES = Path(__file__).resolve().parents[1] / "benchmark_results" / "wingbody_rom"
FIG = RES / "figs"
FIG.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 200, "savefig.bbox": "tight"})
LO, HI = "#0072B2", "#D55E00"   # Okabe-Ito blue / vermillion

LABELS = {
    "fduo": r"$f_{du,o}$ root overspeed", "fdus": r"$f_{du,s}$ break overspeed",
    "fdut": r"$f_{du,t}$ tip overspeed", "fLo": r"$f_{L_o}$ lift carryover",
    "fLt": r"$f_{L_t}$ tip rolloff", "depsda": r"$d\epsilon/d\alpha$ tail downwash",
    "CMVf1": r"$C_{MV_{f1}}$ fuselage moment slope", "CLMf0": r"$C_{L_{M_f0}}$",
    "rcls_cruise": r"$r_{c_{l,s}}$ cruise", "rclt_cruise": r"$r_{c_{l,t}}$ cruise",
    "cm_cruise": r"$c_{m}$ cruise", "rcls_TO": r"$r_{c_{l,s}}$ takeoff", "rclt_TO": r"$r_{c_{l,t}}$ takeoff",
    "cmpo_TO": r"$c_{m}$ takeoff", "rcls_LD": r"$r_{c_{l,s}}$ landing", "rclt_LD": r"$r_{c_{l,t}}$ landing",
    "cmpo_LD": r"$c_{m}$ landing",
}


def sensitivity():
    d = pd.read_csv(RES / "factor_sensitivity.csv")
    p0 = 0.945759  # baseline PFEI printed by factor_sensitivity.jl
    d["lo"] = 100 * (d.PFEI_low / p0 - 1)
    d["hi"] = 100 * (d.PFEI_high / p0 - 1)
    d["swing"] = (d.hi - d.lo).abs()
    d = d.sort_values("swing")
    fig, ax = plt.subplots(figsize=(7.0, 5.2))
    y = range(len(d))
    ax.barh(y, d.lo, color=LO, label="factor at low end of range")
    ax.barh(y, d.hi, color=HI, label="factor at high end of range")
    ax.set_yticks(list(y))
    ax.set_yticklabels([f"{LABELS[f]}  [{lo:.3g}, {hi:.3g}]" for f, lo, hi in zip(d.factor, d.low, d.high)], fontsize=8.5)
    ax.axvline(0, color="0.3", lw=0.8)
    ax.axvspan(-0.05, 0.05, color="0.85", zorder=0, label="sizing noise floor (±0.05 %)")
    ax.set_xlabel("change in PFEI from the default design (%)")
    ax.legend(frameon=False, loc="lower right", fontsize=8.5)
    fig.savefig(FIG / "fig_sensitivity.png")


def spanload():
    d = pd.read_csv(RES / "default_spanload.csv")
    fig, ax = plt.subplots(figsize=(6.5, 3.4))
    e = d[d.exposed == 1]
    ax.plot(d.eta, d.trapezoid, color="0.35", lw=1.6, label="TASOPT trapezoid $p/p_o$ (cruise $r_{c_l}$)")
    ax.plot(e.eta, e.l_over_po, "o-", color=LO, ms=3.5, lw=1.2, label="panel model, exposed wing")
    ax.axvspan(0, d.eta[d.exposed == 0].max() + 0.01, color="0.9", zorder=0, label="inside fuselage")
    ax.set_xlabel(r"$\eta = 2y/b$"); ax.set_ylabel(r"lift per span / $p_o$")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1.25)
    ax.legend(frameon=False, fontsize=8.5, loc="lower left")
    fig.savefig(FIG / "fig_spanload.png")


def convergence():
    from matplotlib.ticker import NullLocator
    d = pd.read_csv(RES / "factor_convergence.csv")
    cols = [("fduo", r"$f_{du,o}$"), ("fdus", r"$f_{du,s}$"), ("fLt", r"$f_{L_t}$"),
            ("dCLhdCL", r"$dC_{L_h}/dC_L$"), ("CMVf1", r"$C_{MV_{f1}}$")]
    pal = ["#0072B2", "#56B4E9", "#E69F00", "#009E73", "#CC79A7"]
    fig, axs = plt.subplots(1, 2, figsize=(9.0, 3.4))
    ax = axs[0]
    ref = d.iloc[-1]
    for k, (c, lab) in enumerate(cols):
        ax.plot(d.npanels_WB, 100 * (d[c] / ref[c] - 1), "o-", ms=4, label=lab, color=pal[k])
    ax.axhline(0, color="0.3", lw=0.8)
    ax.set_ylabel("difference from finest mesh (%)")
    ax.set_title("(a) converged factors", fontsize=9.5)
    ax.legend(frameon=False, fontsize=8, ncol=2, loc="lower right")
    ax = axs[1]
    ax.plot(d.npanels_WB, d.fLo, "o-", ms=4, color="#D55E00", label=r"$f_{L_o}$, near-field body pressure")
    ax.plot(d.npanels_WB, d.fLo_far, "s--", ms=4, color="#D55E00", label=r"$f_{L_o}^{far}$, far-field booking")
    ax.axhline(-0.3, color="0.4", lw=1.0, ls=":", label="TASOPT default")
    ax.set_ylabel(r"$f_{L_o}$"); ax.set_ylim(-0.35, 0.0)
    ax.set_title(r"(b) lift carryover: near field does not converge", fontsize=9.5)
    ax.legend(frameon=False, fontsize=8, loc="center right")
    for i, ax in enumerate(axs):
        ax.set_xscale("log"); ax.set_xlabel("unknowns in the wing-body model")
        ax.set_xticks(d.npanels_WB); ax.set_xticklabels([str(n) for n in d.npanels_WB])
        ax.xaxis.set_minor_locator(NullLocator())
    ax2 = axs[0].twiny(); ax2.set_xscale("log"); ax2.set_xlim(axs[0].get_xlim())
    ax2.set_xticks(d.npanels_WB); ax2.set_xticklabels([f"{t:.1f} s" for t in d.time_total_s], fontsize=8)
    ax2.xaxis.set_minor_locator(NullLocator()); ax2.set_xlabel("wall time, all factors (one core)", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(FIG / "fig_convergence.png")


def crm():
    d = pd.read_csv(RES / "crm_panel.csv")
    pan = d[(d.case == "panel") & (d.ztail_m == 0.0) & (d.Mach == 0.85)].iloc[0]
    tdef = d[d.case == "tasopt_default"].iloc[0]
    tpan = d[d.case == "tasopt_panel_factors"].iloc[0]
    ntf = d[d.case == "NTF197"].iloc[0]
    fig, axs = plt.subplots(1, 3, figsize=(8.6, 3.0))
    CMAP = {"NTF": "0.25", "TASOPT\ndefault": LO, "panel": "#009E73"}
    def bars(ax, vals, labels, title, ylabel, err=None):
        ax.bar(range(len(vals)), vals, color=[CMAP[l] for l in labels], yerr=err, capsize=4)
        ax.set_xticks(range(len(vals))); ax.set_xticklabels(labels, fontsize=8, rotation=0)
        ax.set_title(title, fontsize=9.5); ax.set_ylabel(ylabel, fontsize=9)
        for i, v in enumerate(vals):
            ax.text(i, v, f"{v:.3f}", ha="center", va="bottom" if v >= 0 else "top", fontsize=8)
        ax.axhline(0, color="0.3", lw=0.6)
    bars(axs[0], [ntf.CLa_wb_per_deg, pan.CLa_wb_per_deg], ["NTF", "panel"], r"WB $C_{L_\alpha}$", "per deg")
    bars(axs[1], [ntf.dCMdCL_wbt - ntf.dCMdCL_wb, tdef.dCMdCL_wbt - tdef.dCMdCL_wb, pan.dCMdCL_wbt - pan.dCMdCL_wb],
         ["NTF", "TASOPT\ndefault", "panel"], r"tail $\Delta(dC_M/dC_L)$", "")
    bars(axs[2], [ntf.depsda_implied, 0.60, pan.depsda_implied], ["NTF", "TASOPT\ndefault", "panel"],
         r"$d\epsilon/d\alpha$ (implied)", "", err=[0.06, 0, 0])
    fig.tight_layout()
    fig.savefig(FIG / "fig_crm.png")


COL = {"input": "0.45", "frozen": "#E69F00", "outer1": "#009E73", "trust": "#0072B2", "every": "#D55E00", "outer": "#009E73"}
NAME = {"input": "input factors (no panel)", "frozen": "frozen at first design", "outer1": "one solve per evaluation",
        "trust": "trust-region ROM", "every": "solve every iteration", "outer": "outer fixed point"}


def rom_e1():
    h = pd.read_csv(RES / "rom_e1_wmto_history.csv")
    fig, ax = plt.subplots(figsize=(5.6, 3.2))
    for strat, g in h.groupby("strategy", sort=False):
        ax.semilogy(g.iter[1:], (g.WMTO / g.WMTO.iloc[-1] - 1).abs()[1:] + 1e-12, "o-", ms=3,
                    color=COL[strat], label=NAME[strat])
    ax.set_xlabel("sizing iteration"); ax.set_ylabel(r"$|W_\mathrm{MTO}/W_\mathrm{MTO,final} - 1|$")
    ax.set_ylim(1e-10, 1); ax.legend(frameon=False, fontsize=8.5)
    fig.savefig(FIG / "fig_rom_e1.png")


def rom_e2():
    d = pd.read_csv(RES / "rom_e2.csv")
    log = pd.read_csv(RES / "rom_e2_trust_log.csv")
    p1 = d[d.probe == 1]
    fig, axs = plt.subplots(2, 2, figsize=(9.0, 6.4))
    ax = axs[0, 0]
    for strat in ["input", "frozen", "outer1", "trust"]:
        g = p1[p1.strategy == strat]
        ax.semilogy(g.step, g.PFEI_err_pct.abs() + 1e-5, "o-", ms=3.5, color=COL[strat], label=NAME[strat])
    ax.axhline(0.05, color="0.6", ls="--", lw=0.8); ax.text(1, 0.06, "re-sizing noise", fontsize=7.5, color="0.4")
    ax.set_xlabel("design step"); ax.set_ylabel("|PFEI error| vs converged panel (%)")
    ax.set_title("(a) accuracy along the path", fontsize=9.5); ax.legend(frameon=False, fontsize=7.5)
    ax = axs[0, 1]
    for strat in ["outer1", "trust"]:
        gg = d[d.strategy == strat].groupby("step").nsolves_cum.max()
        ax.plot(gg.index, gg.values, "o-", ms=3.5, color=COL[strat], label=NAME[strat])
    ax.plot([1, 12], [1, 1], color=COL["frozen"], lw=1.5, label=NAME["frozen"])
    ax.set_xlabel("design step"); ax.set_ylabel("cumulative panel solves")
    ax.set_title("(b) cost: 3 sizings per step (point + 2 FD probes)", fontsize=9.5); ax.legend(frameon=False, fontsize=7.5)
    ax = axs[1, 0]
    for strat in ["truth", "input", "frozen", "outer1", "trust"]:
        rows = []
        for k in sorted(d.step.unique()):
            g = d[(d.step == k) & (d.strategy == strat)].set_index("probe")
            rows.append((g.PFEI[2] - g.PFEI[3]) / (g.AR[2] - g.AR[3]))
        st = dict(color="k", lw=2.2, label="converged panel (truth)") if strat == "truth" else \
             dict(color=COL[strat], lw=1.2, marker="o", ms=3, label=NAME[strat])
        ax.plot(sorted(d.step.unique()), rows, **st)
    ax.axhline(0, color="0.5", lw=0.6)
    ax.set_xlabel("design step"); ax.set_ylabel(r"$d\,\mathrm{PFEI}/d\,AR$ (central difference)")
    ax.set_title("(c) gradient an optimizer would see", fontsize=9.5); ax.legend(frameon=False, fontsize=7)
    ax = axs[1, 1]
    ax.semilogy(log.solve, log.pred_err, "o", ms=4, color=COL["trust"], label="ROM prediction error at each re-anchor")
    ax.axhline(2e-4, color="0.4", ls="--", lw=0.8, label=r"tolerance $\epsilon$")
    ax2 = ax.twinx(); ax2.step(log.solve, log.radius, where="post", color="0.5", lw=1, label="trust radius")
    ax2.set_ylabel("trust radius", color="0.4"); ax2.spines["right"].set_visible(True)
    ax.set_xlabel("panel solve number"); ax.set_ylabel("PFEI-weighted factor error")
    ax.set_title("(d) the error indicator in use", fontsize=9.5); ax.legend(frameon=False, fontsize=7, loc="upper right")
    fig.tight_layout()
    fig.savefig(FIG / "fig_rom_e2.png")


def overhead():
    b = pd.read_csv(RES / "overhead_components_sizing.csv")
    o = pd.read_csv(RES / "overhead_optimization.csv")
    base = b[b.section == "A"].seconds.iloc[0]
    fig, axs = plt.subplots(1, 2, figsize=(10.0, 3.8), gridspec_kw={"width_ratios": [1.25, 1]})
    ax = axs[0]
    sz = b[(b.section == "B") & (b["mesh"] == "default")]
    labels = ["plain sizing (baseline)"] + list(sz.case)
    vals = [base] + list(sz.seconds)
    cols = ["0.45"] + [COL["trust"] if c.startswith("trust") else COL["outer1"] if "lagged" in c else
                       COL["every"] for c in sz.case]
    y = range(len(vals))[::-1]
    ax.barh(list(y), vals, color=cols)
    ax.set_yticks(list(y)); ax.set_yticklabels(labels, fontsize=8)
    ax.set_xscale("log"); ax.set_xlabel("wall time for one sizing (s), default mesh")
    for yi, v, n in zip(y, vals, [0] + list(sz.panel_solves)):
        ax.text(v * 1.1, yi, f"{v:.2f} s ({100 * (v / base - 1):+.0f} %, {int(n)} solves)", va="center", fontsize=7.5)
    ax.set_xlim(0.03, 400)
    ax.set_title("(a) one sizing", fontsize=9.5)
    ax = axs[1]
    oo = o[o["mesh"] == "default"]
    algs = ["LD_SLSQP", "LN_BOBYQA"]; strats = ["baseline", "trust ROM calibrated", "trust ROM", "one solve per sizing (lagged)"]
    names = {"baseline": "baseline", "trust ROM calibrated": "trust ROM calibrated", "trust ROM": "trust ROM",
             "one solve per sizing (lagged)": "one solve per sizing"}
    sc = {"baseline": "0.45", "trust ROM calibrated": "#56B4E9", "trust ROM": COL["trust"], "one solve per sizing (lagged)": COL["outer1"]}
    w = 0.2
    for k, st in enumerate(strats):
        v = [oo[(oo.algorithm == a) & (oo.strategy == st)].seconds.iloc[0] for a in algs]
        xs = [i + (k - 1.5) * w for i in range(len(algs))]
        ax.bar(xs, v, w, color=sc[st], label=names[st])
        for xi, vi in zip(xs, v):
            ax.text(xi, vi * 1.08, f"{vi:.0f}", ha="center", fontsize=7)
    ax.set_yscale("log"); ax.set_ylabel("optimization wall time (s)")
    ax.set_xticks(range(len(algs)))
    ax.set_xticklabels(["SLSQP, FD gradients\n(119 baseline sizings)", "BOBYQA\n(31 baseline sizings)"], fontsize=8)
    ax.set_title("(b) optimization over AR, sweep, $C_L$", fontsize=9.5)
    ax.legend(frameon=False, fontsize=7.5, loc="upper left")
    ax.set_ylim(1, 3000)
    fig.tight_layout()
    fig.savefig(FIG / "fig_overhead.png")


FIGS = {"overhead": overhead, "rom_e1": rom_e1, "rom_e2": rom_e2, "sensitivity": sensitivity, "spanload": spanload, "convergence": convergence, "crm": crm}
if __name__ == "__main__":
    for name in (sys.argv[1:] or FIGS):
        FIGS[name]()
        print("wrote", name)
