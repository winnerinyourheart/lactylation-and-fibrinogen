# -*- coding: utf-8 -*-
"""独立重复轨迹生产 MD（terminal-restrained protocol, identical to *_r_s1）。

用法:
  python _md_prod100_rep.py <tag> <rep> [ns=100]

与 _md_prod100.py 的差别:
  - 输出文件带 replica 号：prod_{ns}ns_r_s{rep}.dcd / .log / .chk / final_...pdb
  - 显式不同随机种子（setVelocitiesToTemperature(T, seed)），保证各 replica 从不同初速度出发
  - 其余协议（体系、约束、积分器、恒温恒压、报告频率、分析窗口）与 s1 完全一致
"""
import glob, os, sys, time
import numpy as np
import openmm as mm
import openmm.app as app
from openmm import unit

ROOT = r"G:/lactylation_coagulation_mr/md_simulation/systems"
T = 310.0 * unit.kelvin
FRIC = 1.0 / unit.picosecond
DT = 0.002 * unit.picoseconds
SEED_BASE = 20261216
TAG_CODE = {"wt": 0, "k151kla": 1, "k146kla": 2}


def log(*a):
    print(*a, flush=True)


def main():
    tag = sys.argv[1]
    rep = int(sys.argv[2])
    ns = float(sys.argv[3]) if len(sys.argv) > 3 else 100.0
    assert tag in TAG_CODE
    assert rep >= 2
    d = os.path.join(ROOT, tag)
    seed = SEED_BASE + rep * 100 + TAG_CODE[tag]

    system = mm.XmlSerializer.deserialize(open(os.path.join(d, "system.xml")).read())
    system.addForce(mm.MonteCarloBarostat(1.0 * unit.bar, T, 25))

    rfile = os.path.join(d, f"restraint_{int(ns)}ns_r.txt")
    if not os.path.exists(rfile):
        rfile = os.path.join(d, "restraint_100ns_r.txt")
    assert os.path.exists(rfile), rfile
    ridx = [int(x) for x in open(rfile).read().split()]
    ref = np.load(os.path.join(d, "positions_eq.npy"))
    k_r = 2.0 * unit.kilocalories_per_mole / unit.angstrom ** 2
    rf = mm.CustomExternalForce("0.5*k*periodicdistance(x,y,z,x0,y0,z0)^2")
    rf.addGlobalParameter("k", k_r)
    for nm in ("x0", "y0", "z0"):
        rf.addPerParticleParameter(nm)
    for i in ridx:
        rf.addParticle(i, [ref[i][0], ref[i][1], ref[i][2]])
    system.addForce(rf)
    log(f"  [{tag} rep{rep}] terminal restraints: {len(ridx)} atoms; seed={seed}")

    pdb = app.PDBFile(os.path.join(d, "topology.pdb"))
    prot_idx = [a.index for a in pdb.topology.atoms() if a.residue.name not in ("HOH", "NA", "CL")]
    log(f"=== {tag} rep{rep} production {ns:g} ns | {system.getNumParticles()} particles | protein atoms {len(prot_idx)} ===")

    integ = mm.LangevinMiddleIntegrator(T, FRIC, DT)
    sim = app.Simulation(pdb.topology, system, integ, mm.Platform.getPlatformByName("OpenCL"))

    steps_total = int(round(ns * 1000 / 0.002))
    stem = f"prod_{int(ns)}ns_r_s{rep}" if float(ns).is_integer() else f"prod_{ns:g}ns_r_s{rep}"
    dcd = os.path.join(d, stem + ".dcd")
    chk = os.path.join(d, stem + ".chk")
    logp = os.path.join(d, stem + ".log")

    start_step = 0
    if os.path.exists(chk):
        sim.loadCheckpoint(chk)
        start_step = sim.currentStep
        log(f"  resume from checkpoint step={start_step}")
    else:
        sim.context.setPositions(np.load(os.path.join(d, "positions_eq.npy")) * unit.nanometer)
        bv = np.load(os.path.join(d, "box_eq.npy")) * unit.nanometer
        sim.context.setPeriodicBoxVectors(bv[0], bv[1], bv[2])
        sim.context.setVelocitiesToTemperature(T, seed)
        log(f"  start box a={bv[0][0].value_in_unit(unit.nanometer):.2f} nm")

    logf = open(logp, "a")
    sim.reporters.append(app.DCDReporter(dcd, 5000, atomSubset=prot_idx))  # 10 ps/frame
    sim.reporters.append(app.CheckpointReporter(chk, 1250000))             # every 2.5 ns
    sim.reporters.append(app.StateDataReporter(
        logf, 25000, step=True, potentialEnergy=True, temperature=True, speed=True, separator="  "))

    t0 = time.time()
    block = 25000           # 50 ps
    i = 0
    prog = os.path.join(d, stem + ".progress")
    while sim.currentStep < steps_total:
        n = min(block, steps_total - sim.currentStep)
        sim.step(n)
        i += 1
        logf.flush()
        el = time.time() - t0
        ps_done = (sim.currentStep - start_step) * 0.002
        cur_ns = sim.currentStep * 0.002 / 1000
        spd = ps_done / 1000 / max(el / 86400, 1e-9)
        with open(prog, "w") as pf:
            pf.write(f"{cur_ns:.3f} {spd:.2f}\n")
        if i % 10 == 0 or sim.currentStep >= steps_total:
            log(f"  [{tag} rep{rep}] {cur_ns:7.2f} ns  {spd:.0f} ns/day")
    logf.close()

    st = sim.context.getState(getPositions=True)
    with open(os.path.join(d, stem.replace("prod_", "final_") + ".pdb"), "w") as f:
        app.PDBFile.writeFile(pdb.topology, st.getPositions(), f, keepIds=True)
    log(f"  [{tag} rep{rep}] done; total steps {sim.currentStep}")


if __name__ == "__main__":
    main()
