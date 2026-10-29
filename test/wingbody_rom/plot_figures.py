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


FIGS = {"sensitivity": sensitivity}
if __name__ == "__main__":
    for name in (sys.argv[1:] or FIGS):
        FIGS[name]()
        print("wrote", name)
