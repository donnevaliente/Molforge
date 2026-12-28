"""Physical acceptance test: NPT density of liquid ethanol vs experiment (advisor requirement).

Round-trip tests cannot catch a unit or sigma-conversion error in the GAFF2 → LAMMPS pipeline; a
converged liquid density can. Reference: ethanol 0.7893 g/cm³ at 293 K / 0.7849 at 298.15 K
(CRC Handbook of Chemistry and Physics). Pass band: ±5 % (GAFF-family force fields with
ESP-fitted charges typically land within a few percent for small alcohols).

Usage: python scripts/acceptance_density.py <project_dir> [--molecules 150] [--npt-ps 200] [--dispersion auto]

Run it twice with the same seed and box (Packmol seed 1234) to compare non-bonded schemes, e.g.
``--dispersion switched`` (Phase 1 baseline) vs ``--dispersion auto`` (tail correction for bulk).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

from molforge.core import workflow as wf
from molforge.core.home import isolate
from molforge.core.io.lammps_log import parse_log
from molforge.core.project import Project

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

EXP_298 = 0.7849  # g/cm³, ethanol at 298.15 K (CRC Handbook)


def main() -> int:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser()
    ap.add_argument("project")
    ap.add_argument("--molecules", type=int, default=150)
    ap.add_argument("--npt-ps", type=float, default=200.0)
    ap.add_argument("--accel", default="gpu")
    ap.add_argument("--dispersion", default="auto", help="auto | tail | cut | pppm/disp | switched")
    ap.add_argument("--block-ps", type=float, default=25.0)
    ap.add_argument("--charges", default="chelpg", help="resp | chelpg | gasteiger")
    ap.add_argument("--resp-conformers", type=int, default=None)
    ap.add_argument("--resp-hf-window", type=float, default=None, help="kcal/mol; 0 = HF-optimise only xtb's best")
    ap.add_argument("--seed", type=int, default=1234, help="Packmol seed; the velocity seed is derived from it")
    a = ap.parse_args()
    t0 = time.time()
    log = lambda m: print(" >", m, flush=True)
    proj = Project.create(Path(a.project), "ethanol_density_acceptance")
    mol = wf.build_molecule("CCO", "ethanol", log=log)
    res = wf.parametrize(mol, a.charges, log=log, workdir=proj.path(".molforge", "cache", "ff"),
                         resp_conformers=a.resp_conformers, resp_hf_window=a.resp_hf_window)
    if not res.ok:
        print("typing errors:", [str(i) for i in res.issues])
        return 2
    box = wf.pack_box(mol, a.molecules, 0.70, log=log, workdir=proj.path(".molforge", "cache", "packmol"), seed=a.seed)
    npt_steps = int(a.npt_ps * 1000)
    prot = wf.default_protocol(box.system, "data.ethanol", "ethanol.params", nvt_steps=20000, npt_steps=npt_steps,
                               dump_every=10000, thermo_every=500, dispersion=a.dispersion, log=log)
    if a.seed != 1234:
        prot.settings.seed = 4928459 + a.seed          # independent replica: new box and new velocities
    files = wf.write_project_files(proj, mol, box.system, prot)
    job, r, v = wf.run_local(proj, files, accel=a.accel, threads=4, log=log)
    if r is None or r.returncode != 0:
        print("run failed", (r.errors if r else v.errors))
        return 3
    lp = parse_log(job.dir / "log.lammps")
    npt = lp.blocks[-1]
    step, rho = npt.column("Step"), npt.column("Density")
    half = step >= step[0] + (step[-1] - step[0]) / 2
    mean, sd = float(rho[half].mean()), float(rho[half].std())
    t_ps = npt.column("Time") / 1000.0 if "Time" in npt.columns else step * 1e-3
    th = t_ps[half]
    edges = np.arange(th[0], th[-1] + 1e-9, a.block_ps)
    blocks = [float(rho[half][(th >= lo) & (th < lo + a.block_ps)].mean()) for lo in edges[:-1]
              if ((th >= lo) & (th < lo + a.block_ps)).any()]
    sem = float(np.std(blocks, ddof=1) / np.sqrt(len(blocks))) if len(blocks) > 1 else None
    dev = (mean - EXP_298) / EXP_298 * 100
    ok = abs(dev) <= 5.0
    out = {"molecules": a.molecules, "npt_ps": a.npt_ps, "dispersion": a.dispersion, "seed": a.seed, "charges": a.charges, "resp_conformers": a.resp_conformers,
           "nonbonded": prot.ctx.get("nonbonded"), "mean_density": mean, "sd": sd,
           "block_ps": a.block_ps, "block_means": blocks, "sem_blocks": sem,
           "experiment_298K": EXP_298, "deviation_percent": dev, "pass": ok, "wall_s": time.time() - t0,
           "perf_ns_day": lp.last_perf[0] if lp.last_perf else None, "job": job.id}
    Path(a.project, "acceptance_density.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
