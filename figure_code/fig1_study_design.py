# -*- coding: utf-8 -*-
"""Figure 1. Study design (schematic; no data-dependent elements)."""
import os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "Figures")
plt.rcParams["font.family"] = "Arial"
plt.rcParams["axes.unicode_minus"] = False

W0, H0 = 7.0, 10.0
fig, ax = plt.subplots(figsize=(W0, H0), dpi=300)
ax.set_xlim(0, W0); ax.set_ylim(0, H0); ax.axis("off")


def box(x, y, w, h, fc, ec, title, body, tsize=10.0, bsize=9.0):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.06,rounding_size=0.08",
                                fc=fc, ec=ec, lw=1.1))
    ax.text(x + 0.12, y + h - 0.12, title, ha="left", va="top", fontsize=tsize,
            weight="bold", color="#1F1F1F")
    ax.text(x + 0.12, y + h - 0.42, body, ha="left", va="top", fontsize=bsize,
            color="#1F1F1F", linespacing=1.45)


def arrow(x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=12,
                                 lw=1.3, color="#595959", shrinkA=1, shrinkB=1))


# question
ax.add_patch(FancyBboxPatch((0.20, 9.22), 6.60, 0.68, boxstyle="round,pad=0.06,rounding_size=0.08",
                            fc="#FFF2CC", ec="#BF9000", lw=1.2))
ax.text(W0 / 2, 9.56,
        "In sepsis-induced coagulopathy, does fibrinogen lactylation link\n"
        "hyperlactataemia to clot dysfunction?",
        ha="center", va="center", fontsize=10.5, weight="bold", color="#7F6000",
        linespacing=1.35)
ax.text(W0 / 2, 9.06, "Three questions, each tested in an independent data source",
        ha="center", va="center", fontsize=9.0, color="#404040", style="italic")

# Analysis 1
box(0.20, 7.10, 6.60, 1.80, "#FBE5E5", "#C00000",
    "Analysis 1   The substrate must carry the marks",
    "Kla.APP: 125,633 sites, 32,021 proteins, 32 species.\n"
    "57 coagulation, fibrinolytic and platelet genes queried by gene symbol and protein name.\n"
    "\u2192 fibrinogen: 50 sites    \u2192 prothrombin, factors V and VII\u2013XII, tissue factor,\n"
    "   vWF and every platelet receptor examined: no site")
arrow(W0 / 2, 7.04, W0 / 2, 6.80)

# Analysis 2
box(0.20, 4.86, 7.10 - 0.50, 1.88, "#E8EEF8", "#2E75B6",
    "Analysis 2   Sites must be structurally and functionally plausible",
    "PDB 3GHG (human fibrinogen); UniProt functional annotation; human, mouse, rat\n"
    "and bovine sequences (BLOSUM62 alignment).\n"
    "\u2192 all 7 high-confidence sites mappable in the structure are solvent-exposed\n"
    "   (relative SASA 0.28\u20130.54); K151, K146 at intermolecular interfaces (2.72 / 3.47 \u00c5);\n"
    "   K599 FXIIIa cross-link site; K84 plasmin cleavage site; 7 of 8 assessable\n"
    "   high-confidence sites are lysine in mouse")
arrow(W0 / 2, 4.80, W0 / 2, 4.56)

# Analysis 3
box(0.20, 2.66, 6.60, 1.84, "#E9F5EC", "#548235",
    "Analysis 3   Lactate must track fibrinogen in patients",
    "MIMIC-IV, n = 10,701 (Sepsis-3); eICU-CRD, n = 1,212 (validation).\n"
    "\u2192 doubling of peak lactate: fibrinogen \u221217.6% (MIMIC-IV), \u221214.9% (eICU-CRD);\n"
    "   \u221216.4% after adjustment for bilirubin, albumin, ALT and coded liver disease\n"
    "\u2192 U-shaped relation with 28-day mortality; prognostic value lost at lactate \u2265 4 mmol/L")
arrow(W0 / 2, 2.60, W0 / 2, 2.36)

# conclusion
ax.add_patch(FancyBboxPatch((0.20, 1.00), 6.60, 1.30, boxstyle="round,pad=0.06,rounding_size=0.08",
                            fc="#EDEDED", ec="#595959", lw=1.1))
ax.text(W0 / 2, 1.98,
        "All three conditions met \u2192 a structurally plausible, functionally anchored\n"
        "and clinically grounded candidate mechanism",
        ha="center", va="center", fontsize=10.5, weight="bold", color="#262626",
        linespacing=1.35)
ax.text(W0 / 2, 1.35,
        "Experimental entry points: K599 cross-linking competition \u00b7 K84 plasmin cleavage\nK151 interface",
        ha="center", va="center", fontsize=8.8, color="#404040", linespacing=1.45)

ax.text(0.20, 0.45,
        "Data: Kla.APP \u00b7 PDB 3GHG \u00b7 UniProt \u00b7 MIMIC-IV v3.0 \u00b7 eICU-CRD v2.0",
        ha="left", va="center", fontsize=8.5, color="#707070")

out = os.path.join(OUT, "Figure_1.png")
os.makedirs(os.path.dirname(out), exist_ok=True)
fig.savefig(out, bbox_inches="tight", facecolor="white", dpi=300)
print("saved", out)
