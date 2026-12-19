# -*- coding: utf-8 -*-
"""MD 图件（英文，投稿用）。用法: python _fig_md.py 100

a 盐桥距离时间序列   b 距离分布与占据率   c 静电相互作用能
d 自由能地形图        e γ 链 Cα RMSF       f 末帧侧链快照
"""
import json
import os
import sys
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openmm.app as app
from matplotlib.colors import LinearSegmentedColormap
from openmm import unit
from scipy.stats import gaussian_kde

MD = r"G:\lactylation_coagulation_mr\md_simulation"
D = r"G:\lactylation_coagulation_mr\lactylation_only_20261101"
TAGS = [("wt", "WT", "#333333"), ("k151kla", "K151Kla", "#C00000"), ("k146kla", "K146Kla", "#2E75B6")]
LAB = {t[0]: t[1] for t in TAGS}
KB = 0.0083144621 * 310.0          # kJ/mol
plt.rcParams["font.family"] = "Arial"
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["axes.linewidth"] = 0.7


def load_ts(tag):
    return np.genfromtxt(os.path.join(MD, "systems", "md_metrics", f"{tag}_ts.csv"),
                         delimiter=",", names=True)


def load_int(tag, ns):
    return np.genfromtxt(os.path.join(MD, "systems", "interaction",
                                      f"{tag}_interaction_{ns}ns.csv"),
                         delimiter=",", names=True)


def load_sum(tag):
    with open(os.path.join(MD, "systems", "md_metrics", f"{tag}_summary.json")) as f:
        return json.load(f)


def kla_bonds(pdb):
    tpl = os.path.join(MD, "params", "kla_residue_template.xml")
    pairs = []
    for r in ET.parse(tpl).getroot().iter("Residue"):
        if r.get("name") == "KLA":
            pairs = [(b.get("atomName1"), b.get("atomName2")) for b in r.findall("Bond")]
    out = []
    for res in pdb.topology.residues():
        if res.name != "KLA":
            continue
        at = {a.name: a.index for a in res.atoms()}
        out += [(at[a], at[b]) for a, b in pairs if a in at and b in at]
    return out


def snapshot(ax, tag, pdb_file="final_100ns_r.pdb", dcd="prod_100ns_r_s1.dcd"):
    f = os.path.join(MD, "systems", tag, pdb_file)
    if not os.path.exists(f):
        f = os.path.join(MD, "systems", tag, "final_10ns.pdb")
    pdb = app.PDBFile(f)
    pos = np.array(pdb.positions.value_in_unit(unit.angstrom))
    # 取"距中位距离最近"的代表帧，而不是末帧：末帧可能偶然贴近，图示会误导
    try:
        import MDAnalysis as mda
        u = mda.Universe(os.path.join(MD, "systems", tag, "_prot_only.pdb"),
                         os.path.join(MD, "systems", tag, dcd))
        nz = u.select_atoms("segid C and resid 125 and name NZ")
        od = u.select_atoms("segid A and resid 146 and name OD1 OD2")
        ds, fr = [], []
        for ts in u.trajectory[1000::5]:
            ds.append(float(np.min(np.linalg.norm(od.positions - nz.positions[0], axis=1))))
            fr.append(ts.frame)
        k = int(np.argmin(np.abs(np.array(ds) - np.median(ds))))
        u.trajectory[fr[k]]
        pos = u.atoms.positions.copy()
    except Exception as e:
        print("  代表帧选取失败，退回末帧:", e)
    res_atoms = {}
    for a in pdb.topology.atoms():
        res_atoms.setdefault((a.residue.chain.id, int(a.residue.id)), []).append(a)
    names = {a.index: a.name for a in pdb.topology.atoms()}
    heavy = {i for i, n in names.items() if not n.startswith("H")}
    bonds = [(b[0].index, b[1].index) for b in pdb.topology.bonds()] + kla_bonds(pdb)

    atoms = [a.index for a in res_atoms[("C", 125)] + res_atoms[("A", 146)]]
    aset = set(atoms)
    show = [(i, j) for i, j in bonds if i in aset and j in aset]

    P = pos[atoms]
    Pc = P - P.mean(0)
    Vt = np.linalg.svd(Pc, full_matrices=False)[2]
    XY = Pc @ Vt[:2].T
    amap = {a: i for i, a in enumerate(atoms)}
    gam = {a.index for a in res_atoms[("C", 125)]}
    for i, j in show:
        ax.plot([XY[amap[i], 0], XY[amap[j], 0]], [XY[amap[i], 1], XY[amap[j], 1]],
                "-", c="#4D4D4D", lw=1.5, solid_capstyle="round", zorder=1)
    lactyl = {"CLA", "OLA", "CLB", "OLB", "CLC", "HLB", "HLC1", "HLC2", "HLC3", "HLOB"}
    for a in atoms:
        if a not in heavy:
            continue
        col = "#2E75B6" if a not in gam else ("#E8A33D" if names[a] in lactyl else "#C00000")
        ax.scatter(XY[amap[a], 0], XY[amap[a], 1], s=30, c=col,
                   edgecolors="white", linewidths=0.4, zorder=3)
    # NZ–OD1 距离（图示用）
    nz_i = [i for i in atoms if names[i] == "NZ"][0]
    od_i = [i for i in atoms if names[i] == "OD1"][0]
    d_nz = np.linalg.norm(pos[nz_i] - pos[od_i])
    ax.plot([XY[amap[nz_i], 0], XY[amap[od_i], 0]], [XY[amap[nz_i], 1], XY[amap[od_i], 1]],
            ":", c="#7F7F7F", lw=1.0, zorder=2)
    p1 = XY[amap[nz_i]]
    p2 = XY[amap[od_i]]
    mx, my = 0.5 * (p1[0] + p2[0]), 0.5 * (p1[1] + p2[1])
    vx, vy = p2[0] - p1[0], p2[1] - p1[1]
    nrm = max((vx ** 2 + vy ** 2) ** 0.5, 1e-6)
    # 法向偏移，避免标签压在原子上
    ox, oy = -vy / nrm * 2.6, vx / nrm * 2.6
    ax.text(mx + ox, my + oy, f"{d_nz:.1f} $\\AA$", fontsize=6.8, color="#303030",
            ha="center", va="center",
            bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.8), zorder=6)
    ax.set_aspect("equal")
    ax.axis("off")
    lo, hi = XY.min(0) - 1.2, XY.max(0) + 1.2
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])
    ax.set_title(LAB[tag], fontsize=7.8, pad=1)


def main():
    ns = sys.argv[1] if len(sys.argv) > 1 else "10"
    TS = {t[0]: load_ts(t[0]) for t in TAGS}
    IN = {t[0]: load_int(t[0], ns) for t in TAGS}
    S = {t[0]: load_sum(t[0]) for t in TAGS}

    fig = plt.figure(figsize=(7.1, 8.3), dpi=400)
    gs = fig.add_gridspec(3, 2, hspace=0.55, wspace=0.30,
                          left=0.105, right=0.975, top=0.945, bottom=0.055)

    # a 时间序列
    ax_a = fig.add_subplot(gs[0, 0])
    for tag, lab, c in TAGS:
        ax_a.plot(TS[tag]["time_ns"], TS[tag]["sb_A"], lw=0.5, c=c, alpha=0.8, label=lab)
    ax_a.axhline(4.0, ls="--", lw=0.8, c="#777777")
    ax_a.set_xlabel("Time (ns)", fontsize=8.0)
    ax_a.set_ylabel("K151 NZ – D165 OD ($\\AA$)", fontsize=8.0)
    ax_a.set_ylim(2, 12)
    ax_a.legend(fontsize=7.0, frameon=False, ncol=3, loc="upper center",
                bbox_to_anchor=(0.5, 1.18), handlelength=1.1, columnspacing=1.2)
    ax_a.tick_params(labelsize=7.2)

    # b 分布
    ax_b = fig.add_subplot(gs[0, 1])
    bins = np.arange(2, 13, 0.4)
    for tag, lab, c in TAGS:
        v = TS[tag]["sb_A"]
        ax_b.hist(v, bins=bins, density=True, histtype="step", lw=1.25, color=c,
                  label=f"{lab}  {100*np.mean(v <= 4):.0f}%")
    ax_b.axvline(4.0, ls="--", lw=0.8, c="#777777")
    ax_b.set_xlabel("K151 NZ – D165 OD ($\\AA$)", fontsize=8.0)
    ax_b.set_ylabel("Probability density", fontsize=8.0)
    ax_b.legend(fontsize=7.0, frameon=False, loc="upper right")
    ax_b.tick_params(labelsize=7.2)

    # c 相互作用能
    ax_c = fig.add_subplot(gs[1, 0])
    xs = np.arange(len(TAGS))
    means = [float(np.nanmean(IN[t[0]]["E_ele_151_D165"])) for t in TAGS]
    sems = [float(np.nanstd(IN[t[0]]["E_ele_151_D165"], ddof=1) / np.sqrt(len(IN[t[0]])))
            for t in TAGS]
    rng = np.random.default_rng(0)
    for k, (tag, lab, c) in enumerate(TAGS):
        v = IN[tag]["E_ele_151_D165"]
        ax_c.scatter(k + rng.normal(0, 0.06, len(v)), v, s=4.5, c=c, alpha=0.30,
                     edgecolors="none", zorder=2)
    ax_c.bar(xs, means, width=0.55, color=[t[2] for t in TAGS], alpha=0.55, zorder=1)
    ax_c.errorbar(xs, means, yerr=sems, fmt="none", ecolor="black", capsize=3, lw=1.0, zorder=4)
    ax_c.axhline(0, lw=0.7, c="#999999")
    ax_c.set_xticks(xs)
    ax_c.set_xticklabels([t[1] for t in TAGS], fontsize=7.4)
    ax_c.set_ylabel("$E_{elec}$(K151 – D165), kJ mol$^{-1}$", fontsize=8.0)
    ax_c.tick_params(labelsize=7.2)
    ax_c.text(0.30, 0.96, f"$\\Delta\\Delta E$ = {means[1]-means[0]:+.0f} kJ mol$^{{-1}}$",
              transform=ax_c.transAxes, fontsize=7.0, color="#C00000", va="top",
              bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.6))

    # d FEL
    ax_d = fig.add_subplot(gs[1, 1])
    ax_d.axis("off")
    cmap = LinearSegmentedColormap.from_list(
        "fel", ["#7F0000", "#E8A33D", "#FFF3C4", "#9EC9E8", "#1F4E79"])
    levels = [0, 1, 2, 3, 4.5, 6, 8, 11, 15]
    pcs = {}
    for tag in ("wt", "k151kla"):
        pcs[tag] = np.load(os.path.join(MD, "systems", "pca", f"{tag}_pca_{ns}ns.npz"))["proj"]
    allpc = np.vstack([pcs["wt"], pcs["k151kla"]])
    xlim = (np.percentile(allpc[:, 0], 2) - 2, np.percentile(allpc[:, 0], 98) + 2)
    ylim = (np.percentile(allpc[:, 1], 2) - 2, np.percentile(allpc[:, 1], 98) + 2)
    for k, tag in enumerate(("wt", "k151kla")):
        f = np.load(os.path.join(MD, "systems", "pca", f"{tag}_pca_{ns}ns.npz"))
        proj = f["proj"]
        kde = gaussian_kde(proj[:, :2].T)
        ex = np.linspace(xlim[0], xlim[1], 80)
        ey = np.linspace(ylim[0], ylim[1], 80)
        XX, YY = np.meshgrid(ex, ey)
        P = kde(np.vstack([XX.ravel(), YY.ravel()])).reshape(XX.shape)
        dG = -KB * np.log(P / P.max())
        sub = ax_d.inset_axes([0.02 + 0.50 * k, 0.34, 0.44, 0.54])
        cf = sub.contourf(XX, YY, np.where(dG > 15, np.nan, dG), levels=levels,
                          cmap=cmap, extend="max")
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

    # e RMSF
    ax_e = fig.add_subplot(gs[2, 0])
    for tag, lab, c in TAGS:
        d = S[tag]["rmsf_per_residue"]
        keys = sorted([k for k in d if k.startswith("C")], key=lambda x: int(x[1:]))
        ax_e.plot([int(k[1:]) for k in keys], [d[k] for k in keys], lw=1.2, c=c, label=lab)
    ax_e.axvspan(120, 155, color="#F2C14E", alpha=0.15, lw=0)
    ax_e.set_xlabel("FGG residue (3GHG numbering)", fontsize=8.0)
    ax_e.set_ylabel("C$\\alpha$ RMSF ($\\AA$)", fontsize=8.0)
    ax_e.legend(fontsize=7.0, frameon=False, loc="upper right")
    ax_e.tick_params(labelsize=7.2)

    # f 快照
    ax_f = fig.add_subplot(gs[2, 1])
    ax_f.axis("off")
    for k, tag in enumerate(("wt", "k151kla")):
        sub = ax_f.inset_axes([0.03 + 0.49 * k, 0.12, 0.44, 0.70])
        snapshot(sub, tag)
    ax_f.text(0.5, 0.96, "Side chains at the median distance", transform=ax_f.transAxes,
              ha="center", fontsize=7.4)
    ax_f.text(0.5, 0.0, "red: $\\gamma$ K151/Kla    blue: $\\alpha$ D165",
              transform=ax_f.transAxes, ha="center", fontsize=6.8, c="#555555")

    for lab, a in zip("abcdef", [ax_a, ax_b, ax_c, ax_d, ax_e, ax_f]):
        a.text(-0.16, 1.05, lab, transform=a.transAxes, fontsize=9.5, fontweight="bold")

    out = os.path.join(D, f"fig_md_{ns}ns.png")
    _tmp = os.path.join(D, f"fig_md_{ns}ns_tmp.png")
    fig.savefig(_tmp, bbox_inches="tight")
    import time as _time
    for _ in range(120):
        try:
            os.replace(_tmp, out)
            break
        except PermissionError:
            _time.sleep(1.0)
    from PIL import Image
    w, h = Image.open(out).size
    print("saved", out, (w, h), f"{w/7.1:.0f} dpi")
    print("  平均 E_ele:", [f"{t[1]} {m:.0f}" for (t, m) in zip(TAGS, means)])


if __name__ == "__main__":
    main()
