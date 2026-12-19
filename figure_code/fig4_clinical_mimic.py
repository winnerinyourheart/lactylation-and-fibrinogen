# -*- coding: utf-8 -*-
"""Figure 4. Lactate and fibrinogen in MIMIC-IV (data: results/cohort_analysis2.csv, local derivative)."""
import os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("LAC_RESULTS", os.path.join(HERE, "..", "..", "lactylation_only_20261101", "results"))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "Figures")
plt.rcParams["font.family"] = "Arial"
plt.rcParams["axes.unicode_minus"] = False

d = pd.read_csv(os.path.join(DATA, "cohort_analysis2.csv"))
d = d[d.fib_min.between(50, 900)]
lq = pd.qcut(d.lac_max, 4, retbins=True)[1]
fq = pd.qcut(d.fib_min, 4, retbins=True)[1]

fig = plt.figure(figsize=(7.0, 6.5), dpi=300)
gs = fig.add_gridspec(2, 2, wspace=0.62, hspace=0.62, height_ratios=[1.0, 1.0])


def panel_label(ax, s, x=-0.09, y=1.07):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="left")


# --- A ---
ax = fig.add_subplot(gs[0, 0:2])
d["lac_q"] = pd.qcut(d.lac_max, 4, labels=["Q1", "Q2", "Q3", "Q4"])
data = [d.loc[d.lac_q == q, "fib_min"].dropna().values for q in ["Q1", "Q2", "Q3", "Q4"]]
bp = ax.boxplot(data, patch_artist=True, widths=0.55, showfliers=False,
                medianprops=dict(color="#7F0000", lw=1.7))
for p in bp["boxes"]:
    p.set(facecolor="#F4B6B6", edgecolor="#C00000", lw=1.0)
TOP = float(np.nanmax(np.concatenate(data)))
ax.set_ylim(0, TOP * 1.18)
for i, arr in enumerate(data):
    ax.text(i + 1, np.percentile(arr, 75) + 34, f"{np.median(arr):.0f}", ha="center",
            fontsize=9.0, color="#7F0000", zorder=5,
            path_effects=[pe.withStroke(linewidth=2.4, foreground="white")])
ax.set_xticklabels([f"Q1\n(≤{lq[1]:.1f})", f"Q2\n({lq[1]:.1f}–{lq[2]:.1f})",
                    f"Q3\n({lq[2]:.1f}–{lq[3]:.1f})", f"Q4\n(>{lq[3]:.1f})"], fontsize=9)
ax.set_ylabel("Lowest fibrinogen (mg/dL)", fontsize=10)
ax.set_xlabel("Peak lactate quartile (mmol/L)", fontsize=10)
ax.set_title("Higher peak lactate, lower fibrinogen\n"
             "adjusted Q4 vs Q1 = −36.4% ($p = 2.7\\times10^{-187}$)", fontsize=9.8, loc="left", pad=14)
panel_label(ax, "A", x=-0.075, y=1.02)
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", ls=":", alpha=0.4)
ax.tick_params(axis="y", labelsize=9)

# --- B ---
ax = fig.add_subplot(gs[1, 0])
d["fib_q"] = pd.qcut(d.fib_min, 4, labels=["Q1", "Q2", "Q3", "Q4"])
g = d.groupby("fib_q", observed=True).agg(n=("death_28d", "size"), r=("death_28d", "mean"))
se = np.sqrt(g.r * (1 - g.r) / g.n)
ax.errorbar(range(4), g.r * 100, yerr=se * 196, fmt="o-", color="#2E75B6", lw=1.7, ms=7, capsize=3)
OFF = {0: (9, 7, "left"), 1: (0, 9, "center"), 2: (0, 9, "center"), 3: (-9, 7, "right")}
for i, (x, y) in enumerate(zip(range(4), g.r * 100)):
    dx, dy, ha = OFF[i]
    ax.annotate(f"{y:.1f}%", (x, y), textcoords="offset points", xytext=(dx, dy), ha=ha,
                fontsize=9.0, color="#1F4E79", zorder=5,
                path_effects=[pe.withStroke(linewidth=2.2, foreground="white")])
ax.set_xticks(range(4))
ax.set_xticklabels(["Q1\n(low)", "Q2", "Q3", "Q4\n(high)"], fontsize=9)
ax.set_ylabel("28-day mortality (%)", fontsize=10)
ax.set_xlabel("Fibrinogen quartile", fontsize=10)
ax.set_ylim(10, 34)
ax.set_title("U-shaped association with mortality\nquadratic term $p = 5.0\\times10^{-10}$", fontsize=9.8, loc="left", pad=14)
panel_label(ax, "B", x=-0.14, y=1.02)
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", ls=":", alpha=0.4)
ax.tick_params(axis="y", labelsize=9)

# --- C ---
ax = fig.add_subplot(gs[1, 1])
d["lac_hi"] = (d.lac_max >= 4).astype(int)
q25 = np.nanpercentile(d.fib_min, 25)
d["fib_lo"] = (d.fib_min < q25).astype(int)
t = d.groupby(["lac_hi", "fib_lo"]).agg(n=("death_28d", "size"), r=("death_28d", "mean")).reset_index()
labels = ["Lactate ≥ 4\nlow fibrinogen", "Lactate ≥ 4\nnormal fibrinogen",
          "Lactate < 4\nlow fibrinogen", "Lactate < 4\nnormal fibrinogen"]
vals = [t[(t.lac_hi == 1) & (t.fib_lo == 1)].r.values[0],
        t[(t.lac_hi == 1) & (t.fib_lo == 0)].r.values[0],
        t[(t.lac_hi == 0) & (t.fib_lo == 1)].r.values[0],
        t[(t.lac_hi == 0) & (t.fib_lo == 0)].r.values[0]]
cols = ["#C00000", "#F4B6B6", "#2E75B6", "#9DC3E6"]
ax.barh(range(4), [v * 100 for v in vals], color=cols, height=0.62)
for i, v in enumerate(vals):
    ax.text(v * 100 + 0.8, i, f"{v * 100:.1f}%", va="center", fontsize=9.0)
ax.set_yticks(range(4))
ax.set_yticklabels(labels, fontsize=8.6, linespacing=1.25)
ax.set_xlim(0, 48)
ax.set_xlabel("28-day mortality (%)", fontsize=10)
ax.set_title("Prognostic value of fibrinogen is lost at high lactate\ncategorical interaction $p = 0.013$", fontsize=9.8, loc="left", pad=14)
panel_label(ax, "C", x=-0.36, y=1.02)
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="x", ls=":", alpha=0.4)
ax.tick_params(axis="x", labelsize=9)

out = os.path.join(OUT, "Figure_4.png")
os.makedirs(os.path.dirname(out), exist_ok=True)
fig.savefig(out, bbox_inches="tight", facecolor="white", dpi=300)
print("saved", out, "n=", len(d))
