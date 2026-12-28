"""Does including the hydrogens in the reacted-site charge region change the density? Three replicas per
version, each building its own network (user request 2026-11-18).

Per replica k (1..3): one packing (seed 1000 + k) of 40 EGDGE + 20 HMDA, then for each version its own
fix bond/react cure (Nevery 10, cure seed of replica k, target 0.85) with templates from the monomers' own
adducts, then the relaxation: NPT 20 ps at 500 K, cooling to 298.15 K in 100 ps, 300 ps at 298.15 K; the
density is the block-averaged mean of that last stage after dropping its first quarter. Versions:
"hydrogens" (the default since 2026-11-18) and "split" (the older region, charge_hydrogens=False).

    python scripts/charge_region_replicas.py OUT --only 1          one replica, both versions
    python scripts/charge_region_replicas.py OUT --summarise
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

from molforge.core.home import isolate

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import crosslink_compare as cc  # noqa: E402

from molforge.core.analysis import stats  # noqa: E402
from molforge.core.io.cjson import read_cjson  # noqa: E402
from molforge.core.react import bondreact as br  # noqa: E402
from molforge.core.react import crosslink as cl  # noqa: E402
from molforge.core.react import network as nw  # noqa: E402
from molforge.core.react import reaction as rx  # noqa: E402

MODELS = ROOT / ".demo" / "react_models"
VERSIONS = {"hydrogens": True, "split": False}
HOT, COOL, ROOM = 20000, 100000, 300000


def setup(out: Path):
    mol = {n: read_cjson(MODELS / f"{n}.cjson") for n in ("hmda", "egdge", "adduct1_full", "adduct2_full")}
    ff = nw.build_ff(list(mol.values()), out / "ff")
    steps = ((rx.EPOXY_AMINE_PRIMARY, ["hmda", "egdge"], "adduct1_full"),
             (rx.EPOXY_AMINE_SECONDARY, ["adduct1_full", "egdge"], "adduct2_full"))
    templates = {v: [rx.build_template(d, [mol[n] for n in a], mol[p], charge_hydrogens=h) for d, a, p in steps]
                 for v, h in VERSIONS.items()}
    return mol, ff, templates


def one(out: Path, k: int, accel: str, threads: int) -> None:
    root = out / f"rep{k}"
    mol, ff, templates = setup(root)
    seed = stats.replica_seeds(cc.BASE_SEED, 3)[k - 1]
    box = nw.mixture([(mol["egdge"], 40), (mol["hmda"], 20)], 1.0, ff, seed=1000 + k, name="egdge_hmda",
                     workdir=root / "pack")
    row = {"replica": k, "seed": seed, "pack_seed": 1000 + k, "atoms": box.n_atoms,
           "relaxation_steps": {"hot_500K": HOT, "cool": COOL, "room_298K": ROOM}}
    for v, ts in templates.items():
        t0 = time.time()
        cs = cl.CureSettings(seed=seed, target=0.85, accel=accel, threads=threads, equil_steps=20000,
                             max_steps=200000, segment_steps=1000)
        res = br.cure_bond_react(box, ts, [mol["hmda"], mol["egdge"], mol["egdge"]], ff, root / v / "cure", cs,
                                 br.BondReactSettings(nevery=10))
        rho, wall = cc.density(res.system, root / v / "relax", cs.T, seed + 17, HOT, COOL, ROOM, accel, threads)
        row[v] = {"density": rho.to_dict(), "conversion": res.conversion, "reactions": res.reactions,
                  "charge_check": res.charge_check, "topology_check": res.topology_check, "notes": res.notes,
                  "atoms_recharged_per_site": [len(t.charge_region) for t in ts],
                  "cure_wall_s": round(res.wall_s, 1), "relax_wall_s": round(wall, 1),
                  "total_wall_s": round(time.time() - t0, 1)}
        print(f"[{k}] {v}: conversion {res.conversion:.3f}, largest offset {res.charge_check['max_shift']:.4f} e, "
              f"density {rho.mean:.4f} +- {rho.se:.4f}", flush=True)
        (root / "result.json").write_text(json.dumps(row, indent=1), encoding="utf-8")


def summarise(out: Path) -> None:
    rows = [json.loads(f.read_text(encoding="utf-8")) for f in sorted(out.glob("rep*/result.json"))]
    g = {}
    res = {"replicas": rows}
    for v in VERSIONS:
        reps = [stats.ReplicaStat(**{**r[v]["density"], "window": tuple(r[v]["density"]["window"])}) for r in rows
                if v in r]
        g[v] = stats.combine(reps)
        res[v] = g[v].to_dict()
        print(f"{v}: {g[v].text('g/cm3')}  networks {[round(x.mean, 4) for x in reps]}")
    res["hydrogens_minus_split"] = stats.compare(g["split"], g["hydrogens"])
    print("hydrogens minus split:", res["hydrogens_minus_split"])
    (out / "summary.json").write_text(json.dumps(res, indent=1), encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    ap.add_argument("--only", type=int, default=0)
    ap.add_argument("--summarise", action="store_true")
    ap.add_argument("--accel", default="gpu")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    if a.summarise:
        summarise(a.out)
    else:
        one(a.out, a.only or 1, a.accel, a.threads)


if __name__ == "__main__":
    main()
