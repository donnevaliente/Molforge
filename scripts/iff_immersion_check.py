"""The heat of immersion of IFF's Q3 silica in water with AMBER-IFF silica (ADR-0030 ⚑ a, user 2026-11-30).

AMBER-IFF silica (core/ff/plugins/amber_iff.py) is accepted only if it reproduces an IFF fitting target within the
paper's tolerance. The target is the heat of immersion of the Q3 surface (4.7 SiOH per nm², 0 % ionised) in water:
160 ± 5 mJ/m² at 300 K (Emami et al. 2014, SI §S5), and IFF's stated agreement is ±5 % (SI §S3.7).

**The method, as in SI §S9.4:**

- **Three boxes:**
  - silica–water: the slab and 1600 TIP3P waters, periodic in all directions, so there are two faces;
  - silica–vacuum: the same slab, with the box 30 nm high;
  - water alone: 1600 waters.
- **Equilibration:** NPT at 1 atm and 300 K, with x, y and z independent in silica–water and the water box isotropic.
  Each box is then set to its mean size for NVT at 300 K. The vacuum box takes the silica–water box's in-plane cell.
- **The result:** E_imm = −(⟨E_sw⟩ − ⟨E_s⟩ − ⟨E_w⟩) / 2A, from the total energies averaged over the production part.
- **Settings:** 1 fs time step, a 12 Å LJ cutoff without a tail correction, and PPPM (1e-5 here; the paper used
  1e-6). The paper's lengths are 5 ns of NVT with the last 4 ns averaged. Here they are the command-line options,
  and the result states them.

The block SE of each mean comes from 10 blocks.

    python scripts/iff_immersion_check.py OUT_DIR [--npt-ps 200] [--sw-ps 600] [--s-ps 300] [--w-ps 400]
"""
from __future__ import annotations

import argparse
import copy
import json
import math
import time
from pathlib import Path

import numpy as np

from molforge.core.home import isolate

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

from molforge.core.build.interface import build_interface, unwrap_slab  # noqa: E402
from molforge.core.build.packmol import PackSpec, pack  # noqa: E402
from molforge.core.engine import lammps as engine  # noqa: E402
from molforge.core.ff import plugins  # noqa: E402
from molforge.core.ff.lammps_params import write_params  # noqa: E402
from molforge.core.ff.plugins.amber_iff import describe_silanols  # noqa: E402
from molforge.core.ff.water import tip3p  # noqa: E402
from molforge.core.io.lammps_data import write_data  # noqa: E402
from molforge.core.model.system import Cell  # noqa: E402

MODEL = "SILICA/silica_Q3_4_7OH_0pct_ion"
TARGET = (160.0, 5.0)                       # mJ/m², SI §S5
TOL = 0.05                                  # SI §S3.7, ±5 %
KCAL_PER_A2_TO_MJ_M2 = 4184.0 / 6.02214076e23 / 1e-20 * 1e3
T = 300.0


def header(s, cutoff=12.0, kspace="pppm 1.0e-5") -> list[str]:
    st = dict(s.meta["styles"])
    return [f"units           {st['units']}", f"atom_style      {st['atom_style']}",
            f"bond_style      {st['bond_style']}", f"angle_style     {st['angle_style']}",
            f"dihedral_style  {st['dihedral_style']}", f"improper_style  {st['improper_style']}",
            f"pair_style      lj/cut/coul/long {cutoff}", "pair_modify     mix arithmetic tail no",
            "special_bonds   amber", "read_data       data.in", "include         ff.params",
            f"kspace_style    {kspace}", "neighbor        2.0 bin", "neigh_modify    delay 0 every 1 check yes",
            "timestep        1.0", "thermo          1000",
            "thermo_style    custom step temp press pe etotal lx ly lz"]


def write_box(s, wd: Path) -> None:
    wd.mkdir(parents=True, exist_ok=True)
    write_data(s, wd / "data.in")
    write_params(s, wd / "ff.params")


def run(wd: Path, lines: list[str], accel: str, threads: int) -> float:
    (wd / "in.run").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    t0 = time.time()
    r = engine.run(wd, "in.run", accel=accel, threads=threads)
    if r.returncode != 0 or r.errors:
        raise SystemExit(f"{wd.name}: LAMMPS failed: {r.errors[:3]}")
    return time.time() - t0


def npt(s, wd: Path, ps: int, aniso: bool, accel: str, threads: int) -> dict:
    """Minimise, NPT; the mean box over the second half."""
    write_box(s, wd)
    baro = "x 1.0 1.0 1000.0 y 1.0 1.0 1000.0 z 1.0 1.0 1000.0 couple none" if aniso else "iso 1.0 1.0 1000.0"
    n = ps * 1000
    lines = header(s) + ["min_style       cg", "minimize        1e-6 1e-8 1000 10000", "reset_timestep  0",
                         f"velocity        all create {T} 4928459 mom yes rot yes dist gaussian",
                         f"fix             int all npt temp {T} {T} 100.0 {baro}",
                         "variable        lx equal lx", "variable        ly equal ly", "variable        lz equal lz",
                         f"fix             box all ave/time 100 {n // 200} {n} v_lx v_ly v_lz start {n // 2} "
                         "file box_mean.dat", f"run             {n}", "write_data      npt.data"]
    wall = run(wd, lines, accel, threads)
    row = [ln.split() for ln in (wd / "box_mean.dat").read_text().splitlines() if ln.strip() and ln[0] != "#"][-1]
    return {"lx": float(row[1]), "ly": float(row[2]), "lz": float(row[3]), "wall_s": round(wall, 1)}


def nvt(s, wd: Path, data: str, box: dict | None, ps: int, accel: str, threads: int, minimise=False) -> dict:
    """NVT at the given box; the total energy every 0.1 ps over the last 80 %."""
    n = ps * 1000
    lines = header(s)
    if minimise:
        lines += ["min_style       cg", "minimize        1e-6 1e-8 1000 10000", "reset_timestep  0"]
    lines[lines.index("read_data       data.in")] = f"read_data       {data}"
    if box:
        lines.insert(lines.index("include         ff.params") + 1,
                     f"change_box      all x final 0 {box['lx']} y final 0 {box['ly']} z final 0 {box['lz']} "
                     "remap units box")
    lines += [f"velocity        all create {T} 1234567 mom yes rot yes dist gaussian",
              f"fix             int all nvt temp {T} {T} 100.0",
              "variable        et equal etotal", "variable        pe equal pe",
              f"fix             e all ave/time 1 100 100 v_et v_pe start {n // 5} file energy.dat",
              f"run             {n}"]
    wall = run(wd, lines, accel, threads)
    d = np.loadtxt(wd / "energy.dat", comments="#", ndmin=2)
    out = {"wall_s": round(wall, 1), "samples": len(d)}
    for k, col in (("etotal", 1), ("pe", 2)):
        x = d[:, col]
        blocks = np.array_split(x, 10)
        m = np.array([b.mean() for b in blocks])
        out[k] = [float(x.mean()), float(m.std(ddof=1) / math.sqrt(len(m)))]
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    ap.add_argument("--waters", type=int, default=1600)
    ap.add_argument("--npt-ps", type=int, default=200)
    ap.add_argument("--sw-ps", type=int, default=600)
    ap.add_argument("--s-ps", type=int, default=300)
    ap.add_argument("--w-ps", type=int, default=400)
    ap.add_argument("--accel", default="omp")
    ap.add_argument("--threads", default="6,4,2", help="threads for silica–water, water, silica–vacuum")
    a = ap.parse_args()
    a.threads_split = [int(x) for x in a.threads.split(",")]
    a.out.mkdir(parents=True, exist_ok=True)
    iff = plugins.get("amber_iff")
    slab = iff.load_model(MODEL).system
    rec = {"model": MODEL, "silanols": describe_silanols(slab), "forcefield": slab.meta["forcefield"],
           "waters": a.waters, "lengths_ps": {"npt": a.npt_ps, "sw": a.sw_ps, "s": a.s_ps, "w": a.w_ps},
           "settings": "1 fs; LJ 12 Å, no tail; PPPM 1e-5; TIP3P rigid (SHAKE); Nosé–Hoover 300 K, 1 atm",
           "target_mJ_m2": TARGET, "tolerance": TOL}

    sw = build_interface(slab, [PackSpec(tip3p(), a.waters)], density_g_cm3=1.0, gap=2.5).system
    wat = pack([PackSpec(tip3p(), a.waters)], density_g_cm3=1.0, name="water").system
    rec["atoms"] = {"sw": sw.n_atoms, "s": slab.n_atoms, "w": wat.n_atoms}

    from concurrent.futures import ThreadPoolExecutor
    th_sw, th_w, th_s = a.threads_split                     # the three boxes run side by side

    def vacuum(box_sw):
        """Silica alone: the slab whole along c, scaled to the silica–water box's mean in-plane cell, 30 nm high."""
        frac, _lo, _hi = unwrap_slab(slab)
        m = np.asarray(slab.cell.matrix, float)
        vac = copy.deepcopy(slab)
        lz = 300.0
        pos = frac @ m
        pos[:, 0] *= box_sw["lx"] / m[0, 0]
        pos[:, 1] *= box_sw["ly"] / m[1, 1]
        pos[:, 2] += lz / 2 - 0.5 * (pos[:, 2].min() + pos[:, 2].max())
        vac.atoms["position"] = pos
        vac.cell = Cell.orthorhombic(box_sw["lx"], box_sw["ly"], lz)
        write_box(vac, a.out / "s_nvt")
        return nvt(vac, a.out / "s_nvt", "data.in", None, a.s_ps, a.accel, th_s, minimise=True)

    def chain(s, key, aniso, ps, threads, then=None):
        box = npt(s, a.out / f"{key}_npt", a.npt_ps, aniso, a.accel, threads)
        later = pool.submit(then, box) if then else None
        write_box(s, a.out / f"{key}_nvt")
        (a.out / f"{key}_nvt" / "npt.data").write_bytes((a.out / f"{key}_npt" / "npt.data").read_bytes())
        e = nvt(s, a.out / f"{key}_nvt", "npt.data", box, ps, a.accel, threads)
        return box, e, later

    with ThreadPoolExecutor(max_workers=3) as pool:
        f_sw = pool.submit(chain, sw, "sw", True, a.sw_ps, th_sw, vacuum)
        f_w = pool.submit(chain, wat, "w", False, a.w_ps, th_w)
        box_sw, e_sw, f_s = f_sw.result()
        box_w, e_w, _ = f_w.result()
        e_s = f_s.result()
    rec["npt"] = {"sw": box_sw, "w": box_w}
    rec["nvt"] = {"sw": e_sw, "s": e_s, "w": e_w}

    area = box_sw["lx"] * box_sw["ly"]
    for k in ("etotal", "pe"):
        d = e_sw[k][0] - e_s[k][0] - e_w[k][0]
        se = math.sqrt(e_sw[k][1] ** 2 + e_s[k][1] ** 2 + e_w[k][1] ** 2)
        rec[f"E_imm_{k}_mJ_m2"] = [-d / (2 * area) * KCAL_PER_A2_TO_MJ_M2, se / (2 * area) * KCAL_PER_A2_TO_MJ_M2]
    v, se = rec["E_imm_etotal_mJ_m2"]
    lo_ok, hi_ok = TARGET[0] * (1 - TOL), TARGET[0] * (1 + TOL)
    rec["accepted"] = bool(lo_ok <= v <= hi_ok)
    rec["verdict"] = (f"heat of immersion {v:.1f} ± {se:.1f} mJ/m² against {TARGET[0]:g} ± {TARGET[1]:g} "
                      f"(accepted within ±{TOL:.0%}: {lo_ok:.0f}–{hi_ok:.0f}): "
                      + ("ACCEPTED" if rec["accepted"] else "NOT accepted"))
    (a.out / "immersion.json").write_text(json.dumps(rec, indent=1), encoding="utf-8")
    print(rec["verdict"])


if __name__ == "__main__":
    main()
