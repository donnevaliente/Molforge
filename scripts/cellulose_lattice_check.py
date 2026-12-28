"""Prepare GAFF2 cellulose Iβ from the user's CIF, and run the lattice check that admits it (ADR-0032 §3).

**Prepare:**
- read the CIF, with one arrangement of the partly occupied hydroxyl hydrogens (A by default);
- cut a capped cellotetraose from one chain at the crystal's geometry;
- type it with GAFF2, and charge it (RESP by default, with each residue constrained to zero);
- save the residue table and parmchk2's terms in a JSON file. Nothing is run in LAMMPS.

**Check:**
- **The run:** the bulk crystal (4 × 4 × 4 cells by default), minimised, then NPT at 298.15 K with every cell
  parameter free (``tri``): 500 ps, then 2 ns averaged.
- **The comparison:** a, b, c, γ and the density against the CIF's cell, mean ± block SE. Every chain is measured
  against its lattice site (after the box's own change), and so is its rotation about its axis and its ω rotamer.
- **Acceptance (user 2026-12-03):**
  - each length and the density within 2 %, γ within 2°;
  - no chain axis more than 2 Å from its site.
- **The result:** written into the JSON file. ``gaff2_cellulose``'s ``load_model`` refuses a file without a pass.

    python scripts/cellulose_lattice_check.py prepare CIF OUT.json [--keep A] [--charges resp] [--face 110] [--work DIR]
    python scripts/cellulose_lattice_check.py check OUT.json WORKDIR [--reps 4 4 4] [--equil-ps 500] [--avg-ps 2000]
                                                                 [--threads 8]
    python scripts/cellulose_lattice_check.py surface OUT.json WORKDIR [--reps 4 3 6] [--face 110] [--threads 8]

**Surface (after a pass):** the slab in vacuum, NVT for 1 ns (200 ps, then 800 ps averaged), and a bulk reference
(3 × 3 × 3 cells, 100 + 400 ps), both cut from the crystal at the lattice check's cell and run with the same pair
settings (no tail correction). The surface energy (E_slab − N_slab E_bulk / N_bulk) / 2A and any chain that peels
(its centre moved outward by more than half a layer spacing) go into the JSON file.
"""
from __future__ import annotations

import argparse
import json
import time

from molforge.core.home import isolate

isolate()

from molforge.core.build import cellulose as cel  # noqa: E402


def say(m: str) -> None:
    print(time.strftime("%H:%M:%S"), m, flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("cif")
    p.add_argument("out")
    p.add_argument("--keep", default="A", help="arrangement of the partly occupied sites (default A)")
    p.add_argument("--charges", default="resp")
    p.add_argument("--face", default="110")
    p.add_argument("--work", default=None)
    p.add_argument("--qm-results", default=None, help="a QM bundle's results folder for the oligomer")
    p.add_argument("--allow-analogs", action="store_true")
    c = sub.add_parser("check")
    c.add_argument("prepared")
    c.add_argument("workdir")
    c.add_argument("--reps", type=int, nargs=3, default=[4, 4, 4])
    c.add_argument("--T", type=float, default=298.15)
    c.add_argument("--equil-ps", type=float, default=500.0)
    c.add_argument("--avg-ps", type=float, default=2000.0)
    c.add_argument("--threads", type=int, default=8)
    c.add_argument("--accel", choices=("omp", "gpu", "cpu"), default="omp",
                   help="LAMMPS suffix: omp uses --threads (default); cpu runs on one core")
    f = sub.add_parser("surface", help="the slab in vacuum: its surface energy and any chain that peels")
    f.add_argument("prepared")
    f.add_argument("workdir")
    f.add_argument("--reps", type=int, nargs=3, default=list(cel.SURFACE_REPS),
                   help="chain periods, lateral periods, layers")
    f.add_argument("--face", default=None, help="the face (default: the prepared file's)")
    f.add_argument("--T", type=float, default=298.15)
    f.add_argument("--threads", type=int, default=8)
    f.add_argument("--accel", choices=("omp", "gpu", "cpu"), default="omp")
    a = ap.parse_args()
    if a.cmd == "prepare":
        out = cel.prepare(a.cif, a.out, a.keep, a.charges, a.face, a.work, log=say, qm_results=a.qm_results,
                          allow_analogs=a.allow_analogs)
        rec = json.loads(out.read_text(encoding="utf-8"))
        t = rec["table"]
        say(f"prepared {out}: middle residues differ by at most {t['largest_middle_difference']:.4f} e; "
            f"charges {t['charges'].get('method')}")
        for nm, v in t["residue"].items():
            print(f"  {nm:4s} {v['type']:3s} {v['charge']:+.4f}")
    elif a.cmd == "surface":
        r = cel.surface_check(a.prepared, a.workdir, tuple(a.reps), face=a.face, T=a.T, threads=a.threads,
                              accel=a.accel, log=say)
        print(json.dumps({k: r[k] for k in ("surface_energy_mJ_m2", "peel", "face", "thickness_A", "area_A2", "atoms")
                          if k in r}, indent=1, default=float))
    else:
        r = cel.lattice_check(a.prepared, a.workdir, tuple(a.reps), a.T, a.equil_ps, a.avg_ps, a.threads, a.accel, log=say)
        print(json.dumps({k: r[k] for k in ("cell", "relative_deviation", "gamma_deviation_deg", "chains", "passed")
                          if k in r}, indent=1, default=float))


if __name__ == "__main__":
    main()
