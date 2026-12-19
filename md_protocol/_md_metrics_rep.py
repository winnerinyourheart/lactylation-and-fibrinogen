# -*- coding: utf-8 -*-
"""单条重复轨迹的常规指标（replica-aware copy of _md_metrics.py）。

用法:
  python _md_metrics_rep.py wt 1        # 读 prod_100ns_r_s1.dcd
  python _md_metrics_rep.py wt 2 100 10 # tag rep ns stride
"""
import glob
import json
import os
import sys

import MDAnalysis as mda
import numpy as np
from MDAnalysis.analysis import align
from scipy.spatial import cKDTree

ROOT = r"G:\lactylation_coagulation_mr\md_simulation"
OUT = os.path.join(ROOT, "systems", "md_metrics")

# 残基编号：本模型沿用 3GHG 作者编号（γ 链 +26、α 链 +19 即 UniProt）
GAMMA, ALPHA, BETA = "segid C", "segid A", "segid B"
K151 = "segid C and resid 125"      # UniProt FGG K151
K146 = "segid C and resid 120"      # UniProt FGG K146
D165 = "segid A and resid 146"      # UniProt FGA D165
R206 = "segid B and resid 176"      # UniProt FGB R206

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "H": 1.20, "P": 1.80,
       "F": 1.47, "CL": 1.75, "SE": 1.90}


def sphere_points(n=96):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.c_[np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)]


SPH = sphere_points(96)


def sasa_ang2(pos, radii, probe=1.4):
    r = radii + probe
    tree = cKDTree(pos)
    total = 0.0
    for i in range(len(pos)):
        nei = tree.query_ball_point(pos[i], r[i] + r.max())
        pts = pos[i] + SPH * r[i]
        ok = np.ones(len(pts), bool)
        for j in nei:
            if j == i:
                continue
            ok &= np.sum((pts - pos[j]) ** 2, axis=1) >= r[j] ** 2
        total += 4 * np.pi * r[i] ** 2 * ok.mean()
    return total


def main():
    tag = sys.argv[1]
    rep = sys.argv[2] if len(sys.argv) > 2 else "1"
    ns = sys.argv[3] if len(sys.argv) > 3 else "100"
    stride = int(sys.argv[4]) if len(sys.argv) > 4 else 10
    d = os.path.join(ROOT, "systems", tag)
    os.makedirs(OUT, exist_ok=True)
    segs = [os.path.join(d, f"prod_{ns}ns_r_s{rep}.dcd")]
    assert os.path.exists(segs[0]), segs[0]
    u = mda.Universe(os.path.join(d, "_prot_only.pdb"), segs, in_memory=True)
    print(f"=== {tag} replica {rep} | {u.atoms.n_atoms} 原子 | {len(u.trajectory)} 帧 | 步长 {stride} ===", flush=True)

    ca = u.select_atoms("name CA")
    heavy = u.select_atoms("not name H*")
    gam = u.select_atoms(GAMMA)
    ga_heavy = u.select_atoms(f"({GAMMA}) and not name H*")
    a_heavy = u.select_atoms(f"({ALPHA}) and not name H*")
    b_polar = u.select_atoms(f"({BETA}) and name N* O* S*")

    k151nz = u.select_atoms(f"{K151} and name NZ")
    d165 = u.select_atoms(f"{D165} and name OD1 OD2")
    k146nz = u.select_atoms(f"{K146} and name NZ")
    r206cz = u.select_atoms(f"{R206} and name CZ")
    a_acid = u.select_atoms(f"({ALPHA}) and (resname ASP GLU) and (name OD1 OD2 OE1 OE2)")
    gam_no = u.select_atoms(f"({GAMMA}) and (name N* or name O*)")
    alp_no = u.select_atoms(f"({ALPHA}) and (name N* or name O*)")

    radii = np.array([VDW.get((a.element or "C").title(), 1.7) if a.element else 1.7
                      for a in heavy.atoms])
    masses = heavy.masses

    # 真实验时间 = 帧序 × 10 ps + 偏移（续跑时 DCD 头从 0 计）
    dt = 0.01
    n_all = len(u.trajectory)
    offset = float(ns) - n_all * dt
    skip = max(0, int(round((10.0 - offset) / dt)))        # 丢弃前 10 ns
    print(f"  帧 {n_all}，时间偏移 {offset:+.2f} ns，从第 {skip} 帧（{offset + skip*dt:.1f} ns）开始分析")

    u.trajectory[skip]
    ref_ca = ca.positions.copy()
    # 界面核心：起始帧中 CA 距 K151 NZ 12 Å 以内的残基（用于核心 RMSD，避免自由末端主导）
    d_core = np.linalg.norm(ca.positions - k151nz.positions[0], axis=1)
    core_sel = np.where(d_core < 12.0)[0]
    core_ca = ca[core_sel]
    ref_core = core_ca.positions.copy()
    print(f"  界面核心残基 {len(core_sel)} 个（CA 距 K151 NZ < 12 Å）")

    rows, coords = [], []
    # 分段轨迹接续时 DCD 头里的时间会从头计，统一按帧序换算，避免时间轴错位
    for k, ts in enumerate(u.trajectory[skip::stride]):
        mob = ca.positions.copy()
        R, rmsd = align.rotation_matrix(mob, ref_ca)
        u.trajectory.ts.positions = np.dot(u.atoms.positions - mob.mean(0), R.T) + ref_ca.mean(0)
        coords.append(ca.positions.copy())

        rg = np.sqrt((masses * np.sum((heavy.positions - heavy.center_of_mass()) ** 2, 1)).sum()
                     / masses.sum())
        sb = float(np.min(np.linalg.norm(k151nz.positions[0] - d165.positions, axis=1)))
        k146p = float(np.min(np.linalg.norm(k146nz.positions[0] - b_polar.positions, axis=1)))
        k146r = float(np.linalg.norm(k146nz.positions[0] - r206cz.positions[0]))

        tree = cKDTree(alp_no.positions)
        hb = sum(len(p) for p in tree.query_ball_point(gam_no.positions, 3.5))

        moc = core_ca.positions.copy()
        Rc, rmsd_core = align.rotation_matrix(moc, ref_core)
        nzA = float(np.min(np.linalg.norm(k151nz.positions[0] - a_heavy.positions, axis=1)))
        nzAcid = float(np.min(np.linalg.norm(k151nz.positions[0] - a_acid.positions, axis=1)))

        rows.append(dict(time_ns=offset + (skip + k * stride) * dt, rmsd_A=rmsd, rmsd_core_A=rmsd_core,
                         rg_A=rg, sb_A=sb, nz_alpha_A=nzA, nz_acid_A=nzAcid,
                         k146_polarB_A=k146p, k146_R206_A=k146r, pol_contacts_ga=hb))

    coords = np.array(coords)
    rmsf = np.sqrt(((coords - coords.mean(0)) ** 2).sum(2).mean(0))

    # SASA 抽样 3 帧
    sasa_vals = []
    for frac in (0.25, 0.5, 0.99):
        u.trajectory[int(skip + (n_all - skip) * frac) - 1]
        sasa_vals.append(sasa_ang2(heavy.positions, radii))

    keys = list(rows[0])
    with open(os.path.join(OUT, f"{tag}_r_s{rep}_ts.csv"), "w") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(f"{r[k]:.4f}" for k in keys) + "\n")

    def stat(k):
        v = np.array([r[k] for r in rows])
        return dict(mean=float(v.mean()), sd=float(v.std()), median=float(np.median(v)),
                    p05=float(np.percentile(v, 5)), p95=float(np.percentile(v, 95)))

    sbv = np.array([r["sb_A"] for r in rows])
    summary = dict(tag=tag, replica=int(rep), file=f"prod_{ns}ns_r_s{rep}.dcd", n_frames=len(rows), stride=stride,
                   duration_ns=float(rows[-1]["time_ns"]),
                   rmsd=stat("rmsd_A"), rmsd_core=stat("rmsd_core_A"),
                   rg=stat("rg_A"), sb=stat("sb_A"), nz_alpha=stat("nz_alpha_A"),
                   k146_polarB=stat("k146_polarB_A"), k146_R206=stat("k146_R206_A"),
                   pol_contacts_ga=stat("pol_contacts_ga"),
                   sb_occ_40A=float((sbv <= 4.0).mean()),
                   nz_alpha_occ_6A=float((np.array([r["nz_alpha_A"] for r in rows]) <= 6.0).mean()),
                   nz_acid_occ_4A=float((np.array([r["nz_acid_A"] for r in rows]) <= 4.0).mean()),
                   sb_occ_35A=float((sbv <= 3.5).mean()),
                   sasa_A2=float(np.mean(sasa_vals)),
                   rmsf_ca_A=dict(mean=float(rmsf.mean()), max=float(rmsf.max())))
    resids = [(a.residue.segid, int(a.residue.resid)) for a in ca]
    summary["rmsf_per_residue"] = {f"{c}{r}": float(v) for (c, r), v in zip(resids, rmsf)}
    with open(os.path.join(OUT, f"{tag}_r_s{rep}_summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != "rmsf_per_residue"}, indent=1))


if __name__ == "__main__":
    main()
