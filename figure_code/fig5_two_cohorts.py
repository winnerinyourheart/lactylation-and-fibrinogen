# -*- coding: utf-8 -*-
"""Figure 5. Replication of the lactate-fibrinogen association in MIMIC-IV and eICU-CRD."""
import os, sys, warnings
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("LAC_RESULTS", os.path.join(HERE, "..", "..", "lactylation_only_20261101", "results"))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "Figures")
plt.rcParams["font.family"] = "Arial"
plt.rcParams["axes.unicode_minus"] = False

e = pd.read_csv(os.path.join(DATA, "eicu_cohort.csv"))
e = e.dropna(subset=["lac_max", "fib_min", "age", "apachescore"]).copy()
e = e[e.fib_min.between(50, 900)].copy()
e["log_fib"] = np.log(e.fib_min)
e["log_lac"] = np.log(e.lac_max.clip(lower=0.3))
e["male"] = (e.gender == "Male").astype(int)

m_ = pd.read_csv(os.path.join(DATA, "cohort_v4.csv"))
m_ = m_[m_.fib_min.between(50, 900)].copy()
m_["log_fib"] = np.log(m_.fib_min)
m_["log_lac"] = np.log(m_.lac_max.clip(lower=0.3))

fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.5), dpi=300)
for k, (ax, df, lab) in enumerate(zip(axes, [m_, e],
                                      ["MIMIC-IV (n = %s)" % format(len(m_), ","),
                                       "eICU-CRD (n = %s)" % format(len(e), ",")])):
    df = df.copy()
    df["lac_q"] = pd.qcut(df.lac_max, 4, labels=["Q1", "Q2", "Q3", "Q4"])
    g = df.groupby("lac_q", observed=True).agg(n=("log_fib", "size"), lac=("lac_max", "median"),
                                               fib=("fib_min", "median"))
    ax.plot(range(4), g.fib.values, "o-", color="#C00000", lw=1.9, ms=7.5)
    for i, r in enumerate(g.itertuples()):
        ax.text(i, r.fib + 26, f"{r.fib:.0f}", ha="center", fontsize=9.0, color="#7F0000")
        ax.text(i, 0.045 * max(g.fib) * 1.18, f"n={r.n:,}", ha="center", fontsize=8.2, color="#808080")
    ax.set_xticks(range(4))
    ax.set_xticklabels([f"Q{i + 1}\n({v:.1f})" for i, v in enumerate(g.lac.values)], fontsize=8.8)
    ax.set_ylim(0, max(g.fib) * 1.18)
    ax.set_xlabel("Peak lactate quartile (group median, mmol/L)", fontsize=9.6)
    ax.set_ylabel("Lowest fibrinogen (mg/dL)", fontsize=9.6)
    ax.set_title(lab, fontsize=10.2, loc="left", pad=14)
    ax.text(-0.02 if k == 0 else -0.02, 1.22, "AB"[k], transform=ax.transAxes,
            fontsize=12, fontweight="bold", va="bottom", ha="left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", ls=":", alpha=0.4)
    ax.tick_params(axis="y", labelsize=9)

fig.tight_layout()
out = os.path.join(OUT, "Figure_5.png")
os.makedirs(os.path.dirname(out), exist_ok=True)
fig.savefig(out, bbox_inches="tight", facecolor="white", dpi=300)
print("saved", out)
