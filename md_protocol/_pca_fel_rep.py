# -*- coding: utf-8 -*-
"""Pooled PCA/FEL over 3 independent replicas (10-100 ns, stride 10).

Usage: python _pca_fel_rep.py <tag> [reps=1,2,3] [ns=100]
Output: systems/pca/{tag}_pca_{ns}ns_rep{ndup}.npz (proj, evals, var, replica, X_mean)
"""
import os, sys, gc
import numpy as np
import MDAnalysis as mda
from MDAnalysis.analysis import align

ROOT = r"G:/lactylation_coagulation_mr/md_simulation"
OUT = os.path.join(ROOT, "systems", "pca")
KB = 0.0083144621 * 310.0


def main():
    tag = sys.argv[1]
    reps = [r.strip() for r in sys.argv[2].split(",")] if len(sys.argv) > 2 else ["1", "2", "3"]
    ns = sys.argv[3] if len(sys.argv) > 3 else "100"
    stride = 10
    d = os.path.join(ROOT, "systems", tag)
    Xs, rep_ids = [], []
    n_ca = None
    for rep in reps:
        f = os.path.join(d, f"prod_{ns}ns_r_s{rep}.dcd")
        assert os.path.exists(f), f
        u = mda.Universe(os.path.join(d, "_prot_only.pdb"), f, in_memory=True)
        ca = u.select_atoms("name CA")
        n_ca = len(ca)
        n_all = len(u.trajectory)
        skip = max(0, int(round((10.0 - (float(ns) - n_all * 0.01)) / 0.01)))
        frames = list(range(skip, n_all, stride))
        arr = np.empty((len(frames), n_ca * 3), dtype=np.float32)
        for k, fi in enumerate(frames):
            u.trajectory[fi]
            arr[k] = ca.positions.ravel()
        Xs.append(arr.astype(np.float64))
        rep_ids += [int(rep)] * len(frames)
        print(f"  {tag} s{rep}: {len(frames)} frames (skip {skip}, n_all {n_all})", flush=True)
        del u; gc.collect()
    X = np.vstack(Xs)
    rep_ids = np.array(rep_ids)
    ref = X[0].reshape(-1, 3).copy()
    for _ in range(2):
        for i in range(len(X)):
            mob = X[i].reshape(-1, 3)
            R, _ = align.rotation_matrix(mob, ref)
            X[i] = (np.dot(mob - mob.mean(0), R.T) + ref.mean(0)).ravel()
        ref = X.mean(0).reshape(-1, 3)
    Xc = X - X.mean(0)
    cov = np.cov(Xc, rowvar=False)
    evals, evecs = np.linalg.eigh(cov)
    order = np.argsort(evals)[::-1]
    evals, evecs = evals[order], evecs[:, order]
    proj = Xc @ evecs[:, :10]
    var = evals[:10] / evals.sum() * 100
    os.makedirs(OUT, exist_ok=True)
    ndup = len(reps)
    np.savez_compressed(os.path.join(OUT, f"{tag}_pca_{ns}ns_rep{ndup}.npz"),
                        proj=proj, evals=evals[:20], var=var, replica=rep_ids,
                        X_mean=X.mean(0), evecs=evecs[:, :10])
    print(f"=== {tag} pooled PCA | {n_ca} CA | {X.shape[0]} frames | PC1-5: " +
          " ".join(f"{v:.1f}%" for v in var[:5]), flush=True)


if __name__ == "__main__":
    main()
