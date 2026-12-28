"""The measured comparison behind ADR-0019: the scripted crosslinking loop against LAMMPS
``fix bond/react``, on the same system, with the same templates, cutoff and force field.

System (small on purpose, so three replicas of both engines run on a desktop): 40 ethylene glycol
diglycidyl ether + 20 1,6-hexanediamine, 1520 atoms, 80 epoxide groups and 80 amine hydrogens.

Per replica (its own packing seed and velocity seed):
  1. pack at 1.0 g/cm3;
  2. cure with each engine from that same box: NVT at the cure temperature, reaction cutoff from
     the reaction definition, until the target conversion or the step limit;
  3. the same relaxation for both networks: NPT at the cure temperature, cool to 298.15 K, NPT at
     298.15 K; the density is the mean of the last stage after dropping its first quarter.

    python scripts/crosslink_compare.py MODELS OUT --only 1        one replica (run the three in parallel)
    python scripts/crosslink_compare.py MODELS OUT --summarise     combine rep*/result.json
    python scripts/crosslink_compare.py MODELS OUT --timing 20     wall time of a fixed 20 ps cure, nothing else running

MODELS holds the typed, charged molecules written by scripts/react_models.py.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

from molforge.core.analysis import stats
from molforge.core.engine import lammps as engine
from molforge.core.ff.lammps_params import write_params
from molforge.core.home import isolate
from molforge.core.io.cjson import read_cjson
from molforge.core.io.lammps_data import write_data
from molforge.core.react import bondreact as br
from molforge.core.react import crosslink as cl
from molforge.core.react import network as nw
from molforge.core.react import reaction as rx

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

NAMES = ["butylamine", "gme", "hmda", "egdge", "adduct1", "adduct2"]
T_ROOM = 298.15
BASE_SEED = 4928459


def relax_script(s, T_cure: float, seed: int, hot: int, cool: int, room: int) -> str:
    lines = nw.header(s, "data.in", "ff.params")
    lines += ["thermo_style    custom step time temp press pe ke etotal density vol", "thermo_modify   flush yes",
              "thermo          500", "timestep        1.0",
              f"velocity        all create {T_cure!r} {seed} mom yes rot yes dist gaussian",
              f"fix             int all npt temp {T_cure!r} {T_cure!r} 100.0 iso 1.0 1.0 1000.0", f"run             {hot}",
              "unfix           int",
              f"fix             int all npt temp {T_cure!r} {T_ROOM} 100.0 iso 1.0 1.0 1000.0", f"run             {cool}",
              "unfix           int", "reset_timestep  0",
              f"fix             int all npt temp {T_ROOM} {T_ROOM} 100.0 iso 1.0 1.0 1000.0", f"run             {room}",
              "write_data      final.data nocoeff", ""]
    return "\n".join(lines)


def density(s, wd: Path, T_cure: float, seed: int, hot: int, cool: int, room: int, accel: str, threads: int):
    wd.mkdir(parents=True, exist_ok=True)
    write_data(s, wd / "data.in", "full")
    write_params(s, wd / "ff.params")
    (wd / "in.relax").write_text(relax_script(s, T_cure, seed, hot, cool, room), encoding="utf-8", newline="\n")
    r = engine.run(wd, "in.relax", accel=accel, threads=threads)
    if r.returncode != 0 or r.errors:
        raise SystemExit(f"relaxation failed in {wd}: {r.errors[:3]}")
    t, v = stats.production_series(r.parser, "Density")
    return stats.replica_stat(v, t), r.wall_s


def setup(a):
    mol = {n: read_cjson(a.models / f"{n}.cjson") for n in NAMES}
    # the charge region of the Phase 3a comparison (before hydrogens were included, 2026-11-18)
    t1 = rx.build_template(rx.EPOXY_AMINE_PRIMARY, [mol["butylamine"], mol["gme"]], mol["adduct1"], charge_hydrogens=False)
    t2 = rx.build_template(rx.EPOXY_AMINE_SECONDARY, [mol["adduct1"], mol["gme"]], mol["adduct2"], charge_hydrogens=False)
    ff = nw.build_ff(list(mol.values()), a.out / f"ff_{a.only or 0}")
    return mol, [t1, t2], ff


def cure(name, box, templates, mol, ff, wd, cs, nevery, tag):
    say = lambda m: print(f"  [{tag}] {m}", flush=True)
    if name == "loop":
        return cl.cure_loop(box, templates, ff, wd, cs, log=say)
    return br.cure_bond_react(box, templates, [mol["hmda"], mol["egdge"], mol["egdge"]], ff, wd, cs,
                              br.BondReactSettings(nevery=nevery), log=say)


def one_replica(a, k: int) -> None:
    mol, templates, ff = setup(a)
    seed = stats.replica_seeds(BASE_SEED, max(3, k))[k - 1]
    hot, cool, room = (2000, 4000, 6000) if a.quick else (20000, 80000, 150000)
    root = a.out / f"rep{k}"
    box = nw.mixture([(mol["egdge"], 40), (mol["hmda"], 20)], 1.0, ff, seed=1000 + k, name="egdge_hmda",
                     workdir=root / "pack")
    cs = cl.CureSettings(seed=seed, target=a.target, accel=a.accel, threads=a.threads,
                         equil_steps=2000 if a.quick else 20000, max_steps=10000 if a.quick else a.max_ps * 1000,
                         segment_steps=1000)
    row = {"replica": k, "seed": seed, "pack_seed": 1000 + k, "atoms": box.n_atoms,
           "sites": nw.limiting_sites(box, templates), "net_charge_start": box.net_charge(),
           "templates": [t.summary() for t in templates], "type_set": ff.counts(), "refit_terms": ff.refit_terms,
           "analog_terms": ff.analog_terms}
    for name in ("loop", "bond/react"):
        wd = root / name.replace("/", "_")
        t0 = time.time()
        res = cure(name, box, templates, mol, ff, wd / "cure", cs, a.nevery, k)
        rho, relax_wall = density(res.system, wd / "relax", cs.T, seed + 17, hot, cool, room, a.accel, a.threads)
        d = res.to_dict()
        hist = d.pop("history")
        half = next((h["time_ps"] for h in hist if h["conversion"] >= 0.5), None)
        d.update({"amines": nw.amine_census(res.system), "density": rho.to_dict(), "relax_wall_s": round(relax_wall, 1),
                  "time_to_half_ps": half, "cure_time_ps": hist[-1]["time_ps"] if hist else None,
                  "net_charge_end": res.system.net_charge(), "topology_check": res.topology_check,
                  "total_wall_s": round(time.time() - t0, 1),
                  "curve": [[h["time_ps"], h["conversion"]] for h in hist]})
        row[name] = d
        print(f"[{k}] {name}: conversion {res.conversion:.3f} in {d['cure_time_ps']} ps, cure wall {res.wall_s:.0f} s "
              f"({res.lammps_runs} LAMMPS runs), density {rho.mean:.4f} +- {rho.se:.4f}", flush=True)
        (root / "result.json").write_text(json.dumps(row, indent=1), encoding="utf-8")


def summarise(a) -> None:
    rows = [json.loads(f.read_text(encoding="utf-8")) for f in sorted(a.out.glob("rep*/result.json"))]
    out = {"system": "40 EGDGE + 20 HMDA, 1520 atoms", "replicas": rows}
    g = {}
    for name in ("loop", "bond/react"):
        reps = [stats.ReplicaStat(**{**r[name]["density"], "window": tuple(r[name]["density"]["window"])}) for r in rows]
        g[name] = stats.combine(reps)
        conv = [r[name]["conversion"] for r in rows]
        out[name] = {"density": g[name].to_dict(), "conversion": conv,
                     "cure_time_ps": [r[name]["cure_time_ps"] for r in rows],
                     "time_to_half_ps": [r[name]["time_to_half_ps"] for r in rows],
                     "cure_wall_s": [r[name]["wall_s"] for r in rows],
                     "lammps_runs": [r[name]["lammps_runs"] for r in rows],
                     "amines": [r[name]["amines"] for r in rows],
                     "largest_fraction": [r[name]["network"]["largest_fraction"] for r in rows],
                     "net_charge_end": [r[name]["net_charge_end"] for r in rows]}
        print(f"{name}: density {g[name].text('g/cm3')}; conversion {conv}")
    out["density_difference"] = stats.compare(g["loop"], g["bond/react"])
    print("bond/react minus loop:", out["density_difference"])
    (a.out / "comparison.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


def timing(a) -> None:
    """A cure of fixed length (the target cannot be reached), nothing else running: wall time per engine."""
    mol, templates, ff = setup(a)
    box = nw.mixture([(mol["egdge"], 40), (mol["hmda"], 20)], 1.0, ff, seed=1001, name="egdge_hmda",
                     workdir=a.out / "timing" / "pack")
    rows = []
    for name, nevery in (("loop", 0), ("bond/react", 1), ("bond/react", 10), ("bond/react", 100)):
        cs = cl.CureSettings(seed=BASE_SEED, target=2.0, accel=a.accel, threads=a.threads, equil_steps=2000,
                             max_steps=a.timing * 1000, segment_steps=1000)
        res = cure(name, box, templates, mol, ff, a.out / "timing" / f"{name.replace('/', '_')}_{nevery}", cs,
                   nevery or 1, "t")
        rows.append({"engine": name, "nevery": nevery or None, "cure_ps": a.timing, "wall_s": round(res.wall_s, 1),
                     "lammps_wall_s": round(res.lammps_wall_s, 1), "lammps_runs": res.lammps_runs,
                     "conversion": res.conversion})
        print(rows[-1], flush=True)
        (a.out / "timing.json").write_text(json.dumps(rows, indent=1), encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("models", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--only", type=int, default=0, help="run this replica (1, 2, 3)")
    ap.add_argument("--summarise", action="store_true")
    ap.add_argument("--timing", type=int, default=0, help="fixed-length cure of this many ps, both engines")
    ap.add_argument("--quick", action="store_true", help="short runs, to test the script")
    ap.add_argument("--accel", default="gpu")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--target", type=float, default=0.85)
    ap.add_argument("--max-ps", type=int, default=200)
    ap.add_argument("--nevery", type=int, default=1)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    if a.summarise:
        summarise(a)
    elif a.timing:
        timing(a)
    else:
        one_replica(a, a.only or 1)


if __name__ == "__main__":
    main()
