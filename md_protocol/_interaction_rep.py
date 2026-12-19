# -*- coding: utf-8 -*-
"""界面相互作用能分析（逐残基 MM/GBSA 口径）。

为什么不做整链 ΔG_bind：本模型三条链之间存在**跨链二硫键**（γ C135–α C161 等，SG–SG 2.03 Å），
链无法解离，整链结合自由能不成立。改为文献中同样常用的逐残基口径：
  1) 残基对相互作用能  E_ele + E_vdW（含 1-2/1-3 排除，1-4 按 Amber 因子缩放）
  2) 残基级 MM/GBSA     ΔG_i = E_nb(侧链_i, 其余) + [G(复合物) - G(去侧链) - G(侧链)]
     溶剂项为 OBC2 GB（含 ACE 非极性项）；不含 -TΔS，与文献惯例一致。
  3) γ–α 界面的非共价总能（跨链二硫键对已排除）

用法:
  python _interaction.py test
  python _interaction.py wt 100 40      # 体系 / 轨迹 ns / 帧数
"""
import glob
import json
import os
import sys
import time
import xml.etree.ElementTree as ET
from collections import defaultdict

import MDAnalysis as mda
import numpy as np
import openmm as mm
import openmm.app as app
from openmm import unit
from openmm.app.internal.customgbforces import GBSAOBC2Force

ROOT = r"G:\lactylation_coagulation_mr\md_simulation"
TPL = os.path.join(ROOT, "params", "kla_residue_template.xml")
OUT = os.path.join(ROOT, "systems", "interaction")
COULOMB = 138.9354576
NM = 0.1
LAC_ATOMS = ["CLA", "OLA", "CLB", "OLB", "CLC", "HZ", "HLB", "HLC1", "HLC2", "HLC3", "HLOB"]
BACKBONE = {"N", "H", "H1", "H2", "H3", "HA", "HA2", "HA3", "CA", "C", "O", "OXT"}


def load_fixed(tag):
    pdb = app.PDBFile(os.path.join(ROOT, "systems", tag, "_prot_only.pdb"))
    top = pdb.topology
    tmpl, chain = [], []
    for r in ET.parse(TPL).getroot().iter("Residue"):
        if r.get("name") == "KLA":
            tmpl = [(b.get("atomName1"), b.get("atomName2")) for b in r.findall("Bond")]
            chain = [(c.get("atomName1"), c.get("atomName2")) for c in r.findall("ExternalBond")]
    res = list(top.residues())
    for i, r in enumerate(res):
        if r.name != "KLA":
            continue
        at = {a.name: a for a in r.atoms()}
        for a1, a2 in tmpl:
            if a1 in at and a2 in at and not any({x[0], x[1]} == {at[a1], at[a2]} for x in top.bonds()):
                top.addBond(at[a1], at[a2])
        for j, side in ((i - 1, "prev"), (i + 1, "next")):
            if not (0 <= j < len(res)):
                continue
            ot = {a.name: a for a in res[j].atoms()}
            pair = (ot.get("C"), at.get("N")) if side == "prev" else (at.get("C"), ot.get("N"))
            if None not in pair and not any({x[0], x[1]} == {pair[0], pair[1]} for x in top.bonds()):
                top.addBond(*pair)
    return pdb


def build(tag):
    pdb = load_fixed(tag)
    ff = app.ForceField("amber14/protein.ff14SB.xml", TPL, "implicit/obc2.xml")
    system = ff.createSystem(pdb.topology, nonbondedMethod=app.NoCutoff,
                             constraints=None, rigidWater=False)
    nb = [f for f in system.getForces() if isinstance(f, mm.NonbondedForce)][0]
    gb = [f for f in system.getForces() if isinstance(f, mm.CustomGBForce)][0]
    n = system.getNumParticles()
    P = [nb.getParticleParameters(i) for i in range(n)]
    Q = np.array([p[0].value_in_unit(unit.elementary_charge) for p in P])
    S = np.array([p[1].value_in_unit(unit.nanometer) for p in P])
    E = np.array([p[2].value_in_unit(unit.kilojoule_per_mole) for p in P])
    G = [gb.getParticleParameters(i) for i in range(n)]
    GQ = np.array([p[0] for p in G], dtype=float)
    GR = np.array([p[1] for p in G], dtype=float)
    GS = np.array([p[2] for p in G], dtype=float)
    atoms = list(pdb.topology.atoms())
    res = np.array([a.residue.index for a in atoms])
    seg = np.array([a.residue.chain.id for a in atoms])
    adj = defaultdict(set)
    for b in pdb.topology.bonds():
        adj[b[0].index].add(b[1].index)
        adj[b[1].index].add(b[0].index)
    return dict(pdb=pdb, atoms=atoms, n=n, q=Q, sig=S, eps=E, gq=GQ, gr=GR, gs=GS,
                res=res, seg=seg, adj=adj)


def level_mask(idxA, idxB, adj):
    """0 正常 / 2 排除(1-2,1-3) / 4 缩放(1-4)。"""
    posB = {a: k for k, a in enumerate(idxB)}
    lvl = np.zeros((len(idxA), len(idxB)), dtype=np.int8)
    for i, a in enumerate(idxA):
        seen = {a: 0}
        frontier = [a]
        for depth in (1, 2, 3):
            nxt = []
            for u in frontier:
                for v in adj[u]:
                    if v in seen:
                        continue
                    seen[v] = depth
                    nxt.append(v)
            frontier = nxt
        for v, depth in seen.items():
            if v in posB and depth:
                lvl[i, posB[v]] = 2 if depth <= 2 else 4
    return lvl


def pair_energy(idxA, idxB, coords, S, lvl):
    ra, rb = coords[idxA], coords[idxB]
    d = np.maximum(np.linalg.norm(ra[:, None, :] - rb[None, :, :], axis=2), 1e-6)
    ele = COULOMB * np.outer(S["q"][idxA], S["q"][idxB]) / d
    sig = 0.5 * (S["sig"][idxA][:, None] + S["sig"][idxB][None, :])
    eps = np.sqrt(np.outer(S["eps"][idxA], S["eps"][idxB]))
    sr6 = (sig / d) ** 6
    vdw = 4 * eps * (sr6 ** 2 - sr6)
    w = np.ones_like(ele)
    w[lvl == 2] = 0.0
    w[lvl == 4] = 1 / 1.2          # 只对 Coulomb 缩放，vdW 另处理
    wv = np.ones_like(ele)
    wv[lvl == 2] = 0.0
    wv[lvl == 4] = 0.5
    return float((ele * w).sum()), float((vdw * wv).sum())


def gb_energy(idx, coords, S):
    f = GBSAOBC2Force()
    f.setNonbondedMethod(mm.CustomNonbondedForce.NoCutoff)
    for i in idx:
        f.addParticle([float(S["gq"][i]), float(S["gr"][i]), float(S["gs"][i])])
    f.finalize()
    sysm = mm.System()
    for _ in idx:
        sysm.addParticle(1.0)
    sysm.addForce(f)
    ctx = mm.Context(sysm, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("CPU"))
    ctx.setPositions(coords[idx] * unit.nanometer)
    e = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    del ctx
    return e


def main():
    if sys.argv[1] == "test":
        tag, rep, ns, nfr = "wt", "1", "100", 3
    else:
        tag, rep, ns = sys.argv[1], sys.argv[2], (sys.argv[3] if len(sys.argv) > 3 else "100")
        nfr = int(sys.argv[4]) if len(sys.argv) > 4 else 40
    os.makedirs(OUT, exist_ok=True)
    S = build(tag)
    A = S["atoms"]
    idx = {}
    for i, a in enumerate(A):
        idx.setdefault((a.residue.chain.id, int(a.residue.id)), {})[a.name] = i

    def sidechain(chain, resid):
        """整条侧链（含氢）；Amber 的 NZ 自身是负电，正电荷在 HZ 上，漏了氢会把盐桥算成排斥。"""
        d = idx[(chain, resid)]
        return np.array([i for n, i in d.items() if n not in BACKBONE])

    sc151 = sidechain("C", 125)
    asp = sidechain("A", 146)
    sc146 = sidechain("C", 120)
    gam = np.where(S["seg"] == "C")[0]
    alp = np.where(S["seg"] == "A")[0]
    print(f"=== {tag} | 侧链151 {len(sc151)} 原子, D165 {len(asp)} 原子, γ {len(gam)}, α {len(alp)}")

    lvl_151 = level_mask(sc151, asp, S["adj"])
    lvl_146 = level_mask(sc146, asp, S["adj"])
    lvl_if = level_mask(gam, alp, S["adj"])
    print(f"  界面排除对: {int((lvl_if==2).sum())} 对 (1-2/1-3，含跨链二硫键), 1-4 {int((lvl_if==4).sum())} 对")

    d = os.path.join(ROOT, "systems", tag)
    segs = [os.path.join(d, f"prod_{ns}ns_r_s{rep}.dcd")]
    assert os.path.exists(segs[0]), segs[0]
    u = mda.Universe(os.path.join(d, "_prot_only.pdb"), segs, in_memory=True)
    dt = 0.01
    n_all = len(u.trajectory)
    offset = float(ns) - n_all * dt
    skip = max(0, int(round((10.0 - offset) / dt)))        # 丢弃前 10 ns
    frames = np.linspace(skip, n_all - 1, nfr).astype(int)
    allidx = np.arange(S["n"])

    rows = []
    for k, fi in enumerate(frames):
        u.trajectory[fi]
        c = u.atoms.positions * NM
        t0 = time.time()
        e1, v1 = pair_energy(sc151, asp, c, S, lvl_151)
        e2, v2 = pair_energy(sc146, asp, c, S, lvl_146)  # 对照位点对同一伙伴
        ei, vi = pair_energy(gam, alp, c, S, lvl_if)

        # 残基级 MM/GBSA（侧链为配体）
        rest = np.setdiff1d(allidx, sc151)
        g_c = gb_energy(allidx, c, S)
        g_no = gb_energy(rest, c, S)
        g_l = gb_energy(sc151, c, S)
        e_nb, v_nb = pair_energy(sc151, rest, c, S, level_mask(sc151, rest, S["adj"]))
        dg151 = e_nb + v_nb + g_c - g_no - g_l

        rows.append(dict(frame=int(fi), time_ns=round(offset + fi * dt, 3),
                         E_ele_151_D165=e1, E_vdw_151_D165=v1, E_tot_151_D165=e1 + v1,
                         E_ele_146_D165=e2, E_vdw_146_D165=v2,
                         E_ele_iface=ei, E_vdw_iface=vi,
                         dG_151_kJ=dg151))
        print(f"  帧 {k+1}/{nfr} {offset + fi*dt:7.2f} ns  "
              f"E(151–D165)={e1+v1:8.1f}  E_iface={ei+vi:9.1f}  ΔG151={dg151:8.1f}  "
              f"{time.time()-t0:.1f}s", flush=True)

    keys = list(rows[0])
    with open(os.path.join(OUT, f"{tag}_r_s{rep}_interaction_{ns}ns.csv"), "w") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(f"{r[k]:.4f}" for k in keys) + "\n")
    summ = {}
    for k in keys[2:]:
        v = np.array([r[k] for r in rows])
        summ[k] = dict(mean=float(v.mean()), sem=float(v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else 0.0,
                       sd=float(v.std(ddof=1)) if len(v) > 1 else 0.0)
    with open(os.path.join(OUT, f"{tag}_r_s{rep}_interaction_{ns}ns.json"), "w") as f:
        json.dump(summ, f, indent=1)
    for k, v in summ.items():
        print(f"  {k:20s} {v['mean']:9.1f} ± {v['sem']:6.1f} kJ/mol  (sd {v['sd']:.1f})")


if __name__ == "__main__":
    main()
