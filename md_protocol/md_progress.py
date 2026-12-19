# -*- coding: utf-8 -*-
"""Print human-readable progress of the 6 replica trajectories. Use --watch for a 30 s auto-refresh."""
import datetime, os, re, sys, time

MD = r"G:/lactylation_coagulation_mr/md_simulation"
TAGS = [("wt", "WT"), ("k151kla", "K151Kla"), ("k146kla", "K146Kla")]
REPS = ["2", "3"]


def render():
    out = []
    out.append("MD 重复轨迹进度  " + datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
    out.append("=" * 72)
    out.append(f"{'轨迹':10s} {'当前(ns)':>9s} {'进度':>7s} {'速度(ns/day)':>12s} {'状态':>6s}")
    out.append("-" * 72)
    etas = []
    for tag, tlab in TAGS:
        for rep in REPS:
            stem = f"prod_100ns_r_s{rep}"
            fin = os.path.join(MD, "systems", tag, f"final_100ns_r_s{rep}.pdb")
            prog = os.path.join(MD, "systems", tag, stem + ".progress")
            ns, speed = 0.0, None
            if os.path.exists(prog):
                try:
                    a, b = open(prog).read().split()
                    ns, speed = float(a), float(b)
                except Exception:
                    pass
            if os.path.exists(fin):
                ns, status = 100.0, "完成"
            elif speed:
                status = "运行中"
                etas.append((100 - ns) / speed)
            else:
                status = "未启动"
            pct = min(100.0, ns)
            bar = "#" * int(pct / 5) + "." * (20 - int(pct / 5))
            out.append(f"{tlab + ' s' + rep:10s} {ns:9.2f} {pct:6.1f}% {('%.1f' % speed) if speed else '--':>12s} {status:>6s}  [{bar}]")
    out.append("-" * 72)
    if etas:
        eta_d = max(etas)
        out.append(f"预计剩余（全部 6 条）：约 {eta_d:.1f} 天，ETA ≈ {(datetime.datetime.now() + datetime.timedelta(days=eta_d)).strftime('%m-%d %H:%M')}")
    out.append("基线：s1 三条已完成；进度每 0.05 ns 更新一次")
    out.append("完成后自动产出 systems/MD_statistics_replicas_100ns.md 与 systems/fig_md_100ns_rep3.png")
    return "\n".join(out)


if __name__ == "__main__":
    watch = "--watch" in sys.argv
    while True:
        os.system("cls")
        print(render())
        if not watch:
            break
        print("\n(每 60 秒自动刷新；直接关闭窗口即可退出)")
        time.sleep(60)
