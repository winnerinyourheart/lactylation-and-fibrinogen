# -*- coding: utf-8 -*-
"""Figure 3 for the 3-replica-per-system dataset (10-100 ns).

Usage: python _fig_md_rep.py [out_png]
Reads per-replica CSVs (md_metrics/{tag}_r_s{rep}_ts.csv, interaction/{tag}_r_s{rep}_interaction_100ns.csv),
summary JSONs and pooled PCA files (pca/{tag}_pca_100ns_rep3.npz).
"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from scipy.stats import gaussian_kde

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _fig_md as fm

MD = fm.MD
TAGS = [("wt", "WT", "#333333"), ("k151kla", "K151Kla", "#C00000"), ("k146kla", "K146Kla", "#2E75B6")]
LAB = {t[0]: t[1] for t in TAGS}
REPS = ["1", "2", "3"]
KB = fm.KB
plt.rcParams["font.family"] = "Arial"
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["axes.linewidth"] = 0.7


def load_ts(tag, rep):
    return np.genfromtxt(os.path.join(MD, "systems", "md_metrics", f"{tag}_r_s{rep}_ts.csv"),
                         delimiter=",", names=True)


def load_int(tag, rep):
    return np.genfromtxt(os.path.join(MD, "systems", "interaction", f"{tag}_r_s{rep}_interaction_100ns.csv"),
                         delimiter=",", names=True)


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        r"G:/lactylation_coagulation_mr/submission_proteinscience_20261216", "Figures", "Figure_3.png")
    TS = {t[0]: {r: load_ts(t[0], r) for r in REPS} for t in TAGS}
    IN = {t[0]: {r: load_int(t[0], r) for r in REPS} for t in TAGS}
    S = {t[0]: [json.load(open(os.path.join(MD, "systems", "md_metrics", f"{t[0]}_r_s{r}_summary.json"))) for r in REPS] for t in TAGS}

    stat = {}
    for tag, *_ in TAGS:
        occ = np.array([100 * s["sb_occ_40A"] for s in S[tag]])
        e = np.array([np.mean(IN[tag][r]["E_ele_151_D165"]) for r in REPS])
        stat[tag] = dict(occ_mean=occ.mean(), occ_sd=occ.std(ddof=1), occ=occ,
                         e_mean=e.mean(), e_sd=e.std(ddof=1), e=e)

    fig = plt.figure(figsize=(7.1, 8.3), dpi=400)
    gs = fig.add_gridspec(3, 2, hspace=0.55, wspace=0.30,
                          left=0.105, right=0.975, top=0.945, bottom=0.055)

    # a distance traces, 3 replicas per system
    ax_a = fig.add_subplot(gs[0, 0])
    for tag, lab, c in TAGS:
        for i, r in enumerate(REPS):
            d = TS[tag][r]
            ax_a.plot(d["time_ns"], d["sb_A"], lw=0.30, c=c, alpha=0.45 if i else 0.75)
    ax_a.axhline(4.0, ls="--", lw=0.8, c="#777777")
    ax_a.set_xlabel("Time (ns)", fontsize=8.0)
    ax_a.set_ylabel("K151 NZ – D165 OD ($\\AA$)", fontsize=8.0)
    ax_a.set_ylim(2, 12)
    handles = [Line2D([0], [0], color=c, lw=1.2, label=lab) for _, lab, c in TAGS]
    ax_a.legend(handles=handles, fontsize=7.0, frameon=False, ncol=3, loc="upper center",
                bbox_to_anchor=(0.5, 1.20), handlelength=1.1, columnspacing=1.2,
                title="3 independent replicas each", title_fontsize=6.4)
    ax_a.tick_params(labelsize=7.2)

    # b distance distribution, pooled over 3 replicas
    ax_b = fig.add_subplot(gs[0, 1])
    bins = np.arange(2, 13, 0.4)
    for tag, lab, c in TAGS:
        v = np.concatenate([TS[tag][r]["sb_A"] for r in REPS])
        ax_b.hist(v, bins=bins, density=True, histtype="step", lw=1.25, color=c,
                  label=f"{lab}  {stat[tag]['occ_mean']:.0f} ± {stat[tag]['occ_sd']:.0f}%")
    ax_b.axvline(4.0, ls="--", lw=0.8, c="#777777")
    ax_b.set_xlabel("K151 NZ – D165 OD ($\\AA$)", fontsize=8.0)
    ax_b.set_ylabel("Probability density", fontsize=8.0)
    ax_b.legend(fontsize=6.8, frameon=False, loc="upper right")
    ax_b.tick_params(labelsize=7.2)

    # c Coulomb energy: bars = mean of replica means; dots = individual replicas; error = SD
    ax_c = fig.add_subplot(gs[1, 0])
    xs = np.arange(len(TAGS))
    means = [stat[t[0]]["e_mean"] for t in TAGS]
    sds = [stat[t[0]]["e_sd"] for t in TAGS]
    for k, (tag, lab, c) in enumerate(TAGS):
        for j, r in enumerate(REPS):
            v = np.mean(IN[tag][r]["E_ele_151_D165"])
            ax_c.scatter(k + (j - 1) * 0.10, v, s=22, c=c, edgecolors="white", linewidths=0.5, zorder=3)
    ax_c.bar(xs, means, width=0.55, color=[t[2] for t in TAGS], alpha=0.45, zorder=1)
    ax_c.errorbar(xs, means, yerr=sds, fmt="none", ecolor="black", capsize=3, lw=1.0, zorder=4)
    ax_c.axhline(0, lw=0.7, c="#999999")
    ax_c.set_ylim(-335, 55)
    ax_c.set_xticks(xs)
    ax_c.set_xticklabels([t[1] for t in TAGS], fontsize=7.4)
    ax_c.set_ylabel("$E_{elec}$(K151 – D165), kJ mol$^{-1}$", fontsize=8.0)
    ax_c.tick_params(labelsize=7.2)
    dde = means[1] - means[0]
    ax_c.text(0.50, 0.045, f"$\\Delta\\Delta E$ = {dde:+.0f} kJ mol$^{{-1}}$",
              transform=ax_c.transAxes, fontsize=7.0, color="#C00000", ha="center", va="bottom",
              bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.6))

    # d FEL from pooled replicas
    ax_d = fig.add_subplot(gs[1, 1])
    ax_d.axis("off")
    cmap = LinearSegmentedColormap.from_list("fel", ["#7F0000", "#E8A33D", "#FFF3C4", "#9EC9E8", "#1F4E79"])
    levels = [0, 1, 2, 3, 4.5, 6, 8, 11, 15]
    pcs = {}
    for tag in ("wt", "k151kla"):
        pcs[tag] = np.load(os.path.join(MD, "systems", "pca", f"{tag}_pca_100ns_rep3.npz"))["proj"]
    allpc = np.vstack([pcs["wt"], pcs["k151kla"]])
    xlim = (np.percentile(allpc[:, 0], 2) - 2, np.percentile(allpc[:, 0], 98) + 2)
    ylim = (np.percentile(allpc[:, 1], 2) - 2, np.percentile(allpc[:, 1], 98) + 2)
    for k, tag in enumerate(("wt", "k151kla")):
        proj = pcs[tag]
        kde = gaussian_kde(proj[:, :2].T)
        ex = np.linspace(xlim[0], xlim[1], 80)
        ey = np.linspace(ylim[0], ylim[1], 80)
        XX, YY = np.meshgrid(ex, ey)
        P = kde(np.vstack([XX.ravel(), YY.ravel()])).reshape(XX.shape)
        dG = -KB * np.log(P / P.max())
        sub = ax_d.inset_axes([0.02 + 0.50 * k, 0.34, 0.44, 0.54])
        cf = sub.contourf(XX, YY, np.where(dG > 15, np.nan, dG), levels=levels, cmap=cmap, extend="max")
        sub.set_title(LAB[tag], fontsize=7.6, pad=2)
        sub.tick_params(labelsize=6.4)
        sub.set_xlabel("PC1 ($\\AA$)", fontsize=6.9, labelpad=1)
        if k == 0:
            sub.set_ylabel("PC2 ($\\AA$)", fontsize=6.9, labelpad=1)
        else:
            sub.set_yticklabels([])
        cax = ax_d.inset_axes([0.02 + 0.50 * k, 0.09, 0.44, 0.035])
        cb = fig.colorbar(cf, cax=cax, orientation="horizontal", ticks=[0, 5, 10, 15])
        cb.ax.tick_params(labelsize=6.2, length=2, pad=1)
        if k == 0:
            cb.set_label("$\\Delta G$ (kJ mol$^{-1}$)", fontsize=6.6, labelpad=1)

    # e RMSF mean ± SD across replicas
    ax_e = fig.add_subplot(gs[2, 0])
    for tag, lab, c in TAGS:
        keys = sorted([k for k in S[tag][0]["rmsf_per_residue"] if k.startswith("C")], key=lambda x: int(x[1:]))
        M = np.array([[s["rmsf_per_residue"][k] for k in keys] for s in S[tag]])
        x = [int(k[1:]) for k in keys]
        m, sd = M.mean(0), M.std(0, ddof=1)
        ax_e.fill_between(x, m - sd, m + sd, color=c, alpha=0.18, lw=0)
        ax_e.plot(x, m, lw=1.2, c=c, label=lab)
    ax_e.axvspan(120, 155, color="#F2C14E", alpha=0.15, lw=0)
    ax_e.set_xlabel("FGG residue (3GHG numbering)", fontsize=8.0)
    ax_e.set_ylabel("C$\\alpha$ RMSF ($\\AA$)", fontsize=8.0)
    ax_e.legend(fontsize=7.0, frameon=False, loc="upper right")
    ax_e.tick_params(labelsize=7.2)

    # f snapshot (from replica 1)
    ax_f = fig.add_subplot(gs[2, 1])
    ax_f.axis("off")
    for k, tag in enumerate(("wt", "k151kla")):
        sub = ax_f.inset_axes([0.03 + 0.49 * k, 0.12, 0.44, 0.70])
        fm.snapshot(sub, tag)
    ax_f.text(0.5, 0.96, "Side chains at the median distance (replica 1)", transform=ax_f.transAxes,
              ha="center", fontsize=7.4)
    ax_f.text(0.5, 0.0, "red: $\\gamma$ K151/Kla    blue: $\\alpha$ D165",
              transform=ax_f.transAxes, ha="center", fontsize=6.8, c="#555555")

    for lab, a in zip("abcdef", [ax_a, ax_b, ax_c, ax_d, ax_e, ax_f]):
        a.text(-0.16, 1.05, lab, transform=a.transAxes, fontsize=9.5, fontweight="bold")

    os.makedirs(os.path.dirname(out), exist_ok=True)
    tmp = out + ".tmp.png"
    fig.savefig(tmp, bbox_inches="tight")
    os.replace(tmp, out)
    from PIL import Image
    w, h = Image.open(out).size
    print("saved", out, (w, h), f"{w/7.1:.0f} dpi")
    for tag, *_ in TAGS:
        print(f"  {LAB[tag]}: occ {stat[tag]['occ_mean']:.1f} ± {stat[tag]['occ_sd']:.1f}% | "
              f"E_ele {stat[tag]['e_mean']:.0f} ± {stat[tag]['e_sd']:.0f} kJ/mol")


if __name__ == "__main__":
    main()
