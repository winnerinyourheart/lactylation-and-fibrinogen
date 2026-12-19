# -*- coding: utf-8 -*-
"""Aggregate 3 independent replicas per system: occupancy, distances, Coulomb energy, MM/GBSA.

Reads per-replica files written by _md_metrics_rep.py and _interaction_rep.py.
Writes systems/replica_stats_100ns.json and a markdown table.
"""
import glob, json, os
from itertools import combinations
import numpy as np
from scipy.stats import mannwhitneyu, ttest_ind, t as tdist

ROOT = r"G:/lactylation_coagulation_mr/md_simulation/systems"
TAGS = ["wt", "k151kla", "k146kla"]
LAB = {"wt": "WT", "k151kla": "K151Kla", "k146kla": "K146Kla"}
NS = "100"


def cliffs_delta(a, b):
    u = mannwhitneyu(a, b, alternative="two-sided").statistic
    return 2 * u / (len(a) * len(b)) - 1


def welch(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    d = b.mean() - a.mean()
    va, vb = a.var(ddof=1), b.var(ddof=1)
    se = np.sqrt(va / len(a) + vb / len(b))
    df = (va / len(a) + vb / len(b)) ** 2 / ((va / len(a)) ** 2 / (len(a) - 1) + (vb / len(b)) ** 2 / (len(b) - 1))
    tc = tdist.ppf(0.975, df)
    p = float(ttest_ind(b, a, equal_var=False).pvalue)
    return dict(diff=float(d), ci_low=float(d - tc * se), ci_high=float(d + tc * se), p_welch=p, df=float(df))


def exact_perm(a, b):
    vals = list(a) + list(b); na = len(a); n = len(vals); obs = abs(np.mean(b) - np.mean(a))
    cnt = tot = 0
    for idx in combinations(range(n), na):
        s = set(idx)
        ga = [vals[i] for i in idx]; gb = [vals[i] for i in range(n) if i not in s]
        tot += 1
        if abs(np.mean(gb) - np.mean(ga)) >= obs - 1e-12:
            cnt += 1
    return cnt / tot


def main():
    reps = ["1", "2", "3"]
    data = {}
    for tag in TAGS:
        R = []
        for rep in reps:
            s = json.load(open(os.path.join(ROOT, "md_metrics", f"{tag}_r_s{rep}_summary.json")))
            ts = np.genfromtxt(os.path.join(ROOT, "md_metrics", f"{tag}_r_s{rep}_ts.csv"), delimiter=",", names=True)
            it = np.genfromtxt(os.path.join(ROOT, "interaction", f"{tag}_r_s{rep}_interaction_{NS}ns.csv"), delimiter=",", names=True)
            R.append(dict(rep=int(rep), n=int(s["n_frames"]), occ4=float(s["sb_occ_40A"]), occ35=float(s["sb_occ_35A"]),
                          sb_mean=float(s["sb"]["mean"]), sb_median=float(s["sb"]["median"]),
                          e_ele=float(np.mean(it["E_ele_151_D165"])), e_vdw=float(np.mean(it["E_vdw_151_D165"])),
                          dg151=float(np.mean(it["dG_151_kJ"])),
                          rmsd_core=float(s["rmsd_core"]["mean"]), rg=float(s["rg"]["mean"]),
                          rmsd=float(s["rmsd"]["mean"]),
                          ts_sb=ts["sb_A"], ts_e=it["E_ele_151_D165"]))
        data[tag] = R
    out = {"replicas": {}, "system": {}, "tests": {}}
    for tag in TAGS:
        R = data[tag]
        d = {}
        for k in ("occ4", "occ35", "sb_mean", "sb_median", "e_ele", "e_vdw", "dg151", "rmsd_core", "rg", "rmsd"):
            v = np.array([r[k] for r in R])
            d[k] = dict(per_replica=[float(x) for x in v], mean=float(v.mean()),
                        sd=float(v.std(ddof=1)), min=float(v.min()), max=float(v.max()))
        # pooled frame-level descriptives
        sb = np.concatenate([r["ts_sb"] for r in R]); ee = np.concatenate([r["ts_e"] for r in R])
        d["pooled_occ4"] = float(np.mean(sb <= 4.0)); d["pooled_occ35"] = float(np.mean(sb <= 3.5))
        d["pooled_e_ele_mean"] = float(np.mean(ee)); d["pooled_n_frames"] = int(len(sb))
        out["replicas"][tag] = [{k: v for k, v in r.items() if not k.startswith("ts_")} for r in R]
        out["system"][tag] = d
    for a, b in (("wt", "k151kla"), ("wt", "k146kla"), ("k151kla", "k146kla")):
        ra = data[a]; rb = data[b]
        key = f"{a}_vs_{b}"
        t = {}
        for metric in ("occ4", "occ35", "e_ele", "dg151"):
            va = [r[metric] for r in ra]; vb = [r[metric] for r in rb]
            w = welch(va, vb); w["exact_perm_p"] = exact_perm(va, vb)
            w["mean_a"] = float(np.mean(va)); w["mean_b"] = float(np.mean(vb))
            w["sd_a"] = float(np.std(va, ddof=1)); w["sd_b"] = float(np.std(vb, ddof=1))
            t[metric] = w
        sa = np.concatenate([r["ts_sb"] for r in ra]); sb_ = np.concatenate([r["ts_sb"] for r in rb])
        ea = np.concatenate([r["ts_e"] for r in ra]); eb = np.concatenate([r["ts_e"] for r in rb])
        t["frame_level"] = dict(occ4_diff=float(np.mean(sb_ <= 4) - np.mean(sa <= 4)),
                                occ4_p_mwu=float(mannwhitneyu(sa, sb_).pvalue),
                                occ4_cliffs_delta=float(cliffs_delta(sa, sb_)),
                                e_ele_diff=float(np.mean(eb) - np.mean(ea)),
                                e_ele_p_mwu=float(mannwhitneyu(ea, eb).pvalue),
                                e_ele_cliffs_delta=float(cliffs_delta(ea, eb)))
        out["tests"][key] = t
    with open(os.path.join(ROOT, "replica_stats_100ns.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    # markdown
    L = ["# MD statistics, 3 independent replicas per system (10-100 ns window)", "",
         "Mean ± SD across 3 independent trajectories; each trajectory contributes one value.", "",
         "| System | Occupancy <=4 Å, mean ± SD (replicas) | <=3.5 Å | E_ele K151-D165, kJ/mol | dG151 MM/GBSA, kJ/mol | Median NZ-OD, Å |",
         "|---|---|---|---|---|---|"]
    for tag in TAGS:
        s = out["system"][tag]
        L.append(f"| {LAB[tag]} | {100*s['occ4']['mean']:.1f} ± {100*s['occ4']['sd']:.1f}% ({', '.join(f'{100*x:.0f}' for x in s['occ4']['per_replica'])}) | "
                 f"{100*s['occ35']['mean']:.1f} ± {100*s['occ35']['sd']:.1f}% | {s['e_ele']['mean']:.0f} ± {s['e_ele']['sd']:.0f} ({', '.join(f'{x:.0f}' for x in s['e_ele']['per_replica'])}) | "
                 f"{s['dg151']['mean']:.1f} ± {s['dg151']['sd']:.1f} | {s['sb_median']['mean']:.2f} ± {s['sb_median']['sd']:.2f} |")
    L += ["", "## Between-system comparisons (replica-level, n=3 per system)", "",
          "| Contrast | Metric | Difference (b - a) | 95% CI (Welch) | Welch p | exact permutation p | frame-level MWU p | Cliff's delta |",
          "|---|---|---|---|---|---|---|---|"]
    for key, t in out["tests"].items():
        fl = t["frame_level"]
        L.append(f"| {key} | occupancy <=4 Å | {100*t['occ4']['diff']:+.1f} pt | {100*t['occ4']['ci_low']:+.1f} to {100*t['occ4']['ci_high']:+.1f} | {t['occ4']['p_welch']:.2e} | {t['occ4']['exact_perm_p']:.3f} | {fl['occ4_p_mwu']:.2e} | {fl['occ4_cliffs_delta']:+.2f} |")
        L.append(f"| {key} | E_ele | {t['e_ele']['diff']:+.0f} kJ/mol | {t['e_ele']['ci_low']:+.0f} to {t['e_ele']['ci_high']:+.0f} | {t['e_ele']['p_welch']:.2e} | {t['e_ele']['exact_perm_p']:.3f} | {fl['e_ele_p_mwu']:.2e} | {fl['e_ele_cliffs_delta']:+.2f} |")
    open(os.path.join(ROOT, "MD_statistics_replicas_100ns.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
