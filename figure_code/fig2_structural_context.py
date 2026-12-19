# -*- coding: utf-8 -*-
"""Figure 2. Structural context of mapped Kla sites (data: results/kla_structure_analysis.csv)."""
import os, sys
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("LAC_RESULTS", os.path.join(HERE, "..", "..", "lactylation_only_20261101", "results"))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "Figures")
plt.rcParams["font.family"] = "Arial"
plt.rcParams["axes.unicode_minus"] = False

d = pd.read_csv(os.path.join(DATA, "kla_structure_analysis.csv"))
hi = d[d.set == "高置信"]
lo = d[d.set != "高置信"]

fig, ax = plt.subplots(figsize=(7.0, 5.1), dpi=300)
ax.scatter(lo.min_dist_other_chain, lo.rel_sasa, s=42, c="#B0B0B0", edgecolors="#7F7F7F",
           lw=0.6, alpha=0.85, label="Lower-confidence or non-quantified sites (n=%d)" % len(lo), zorder=2)
ax.scatter(hi.min_dist_other_chain, hi.rel_sasa, s=115, c="#C00000", edgecolors="white",
           lw=0.9, label="High-confidence sites (n=%d)" % len(hi), zorder=3)
OFF = {151: (-8, 12), 146: (10, 8), 196: (8, 8), 231: (8, -14),
       84: (10, 2), 177: (-10, 9), 185: (10, 6)}
for _, r in hi.iterrows():
    dx, dy = OFF.get(int(r.position), (6, 4))
    ha = "center" if dx == 0 else ("right" if dx < 0 else "left")
    ax.annotate(f"{r.gene} K{r.position}", (r.min_dist_other_chain, r.rel_sasa),
                textcoords="offset points", xytext=(dx, dy), ha=ha,
                fontsize=8.6, color="#7F0000")
ax.axhline(0.25, ls="--", lw=1.0, c="#2E75B6", alpha=0.8)
ax.axvline(4.0, ls="--", lw=1.0, c="#2E75B6", alpha=0.8)
ax.text(0.6, 0.86, "Solvent-exposed surface\n(accessible to lactyltransferases)",
        fontsize=8.8, color="#1F4E79", va="top")
ax.text(4.4, 0.045, "Intermolecular interface", fontsize=8.8, color="#1F4E79")
ax.set_xlabel("Distance from lysine side chain to nearest heavy atom of an adjacent chain (Å)", fontsize=10)
ax.set_ylabel("Relative solvent accessibility (SASA / 211 Å²)", fontsize=10)
ax.legend(fontsize=8.6, loc="lower right", frameon=False)
ax.spines[["top", "right"]].set_visible(False)
ax.grid(ls=":", alpha=0.4)
ax.tick_params(labelsize=9)
ax.set_xlim(-1, 28)
ax.set_ylim(0, 0.85)
fig.tight_layout()
out = os.path.join(OUT, "Figure_2.png")
os.makedirs(os.path.dirname(out), exist_ok=True)
fig.savefig(out, bbox_inches="tight", facecolor="white", dpi=300)
print("saved", out)
