"""Plain NVT of a crosslinking mixture, with no reaction fix: the baseline for the engines' timing
(docs/phase3a.md §4). Same data file, styles, temperature, equilibration and length as the timing run.

    python scripts/nvt_baseline.py FOLDER_WITH_data.in_AND_ff.params [--ps 20] [--equil 2000]
"""
from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

from molforge.core.engine import lammps as engine
from molforge.core.home import isolate
from molforge.core.io.lammps_data import read_data

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("src", type=Path)
    ap.add_argument("--ps", type=int, default=20)
    ap.add_argument("--equil", type=int, default=2000)
    ap.add_argument("--T", type=float, default=500.0)
    ap.add_argument("--accel", default="gpu")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--tag", default="1")
    a = ap.parse_args()
    wd = a.src.parent / f"nvt_baseline_{a.tag}"
    wd.mkdir(exist_ok=True)
    for f in ("data.in", "ff.params"):
        shutil.copy2(a.src / f, wd / f)
    read_data(wd / "data.in")                      # fails early on a broken copy
    head = [ln for ln in (a.src / "in.cure").read_text(encoding="utf-8").splitlines()
            if ln.split()[:1] and ln.split()[0] in ("units", "atom_style", "bond_style", "angle_style", "dihedral_style",
                                                    "improper_style", "pair_style", "pair_modify", "special_bonds",
                                                    "kspace_style", "kspace_modify", "include", "neighbor", "neigh_modify")]
    lines = head[:]
    lines.insert(next(i for i, ln in enumerate(head) if ln.startswith("include")), "read_data       data.in")
    lines += ["thermo_style    custom step temp press pe density", "thermo          1000",
              "min_style       cg", "minimize        1e-6 1e-8 500 5000", "reset_timestep  0",
              f"velocity        all create {a.T!r} 4928459 mom yes rot yes dist gaussian", "timestep        1.0",
              f"fix             int all nvt temp {a.T!r} {a.T!r} 100.0", f"run             {a.equil + a.ps * 1000}", ""]
    (wd / "in.nvt").write_text("\n".join(lines), encoding="utf-8", newline="\n")
    r = engine.run(wd, "in.nvt", accel=a.accel, threads=a.threads)
    if r.returncode != 0 or r.errors:
        raise SystemExit(f"failed: {r.errors[:3]}")
    out = {"what": "plain NVT, no reaction fix", "ps": a.ps, "equil_steps": a.equil, "wall_s": round(r.wall_s, 1)}
    print(out)
    (wd / "timing.json").write_text(json.dumps(out), encoding="utf-8")


if __name__ == "__main__":
    main()
