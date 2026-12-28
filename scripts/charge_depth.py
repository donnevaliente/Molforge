"""Is a 2-bond charge region enough? One cured network, charged two ways, same everything else.

The network (topology and coordinates) is one ``fix bond/react`` cure from ``crosslink_compare.py``.
Its charges are re-applied from the uncured box twice with ``reaction.replay``: templates with
``charge_depth=2`` (the default; checked against LAMMPS's own charges) and ``charge_depth=3``
(the product model's charges out to 3 bonds of the reacting atoms, then the uniform offset over
that larger region). The reaction order found for the 2-bond charges is used for the 3-bond ones.

Reported: per-atom charge differences, the offsets of each scheme, and the density at 298.15 K of
the same network with each set of charges (the relaxation of ``crosslink_compare.py``, 3 velocity
replicas each, mean +- SE, and the difference with its z score).

    python scripts/charge_depth.py MODELS COMPARE_DIR OUT --replica 1 [--engine bond_react] [--full]

``--full`` takes the templates from the monomers' own adducts, so that the 3-bond region does not reach
atoms where a small model compound differs from the monomer (with butylamine and glycidyl methyl ether,
the third bond reaches the model's methyl group where the monomer has a CH2).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import crosslink_compare as cc
import numpy as np

from molforge.core.analysis import stats
from molforge.core.home import isolate
from molforge.core.react import bondreact as br
from molforge.core.react import network as nw
from molforge.core.react import reaction as rx

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("models", type=Path)
    ap.add_argument("compare", type=Path, help="the crosslink_compare.py output folder")
    ap.add_argument("out", type=Path)
    ap.add_argument("--replica", type=int, default=1)
    ap.add_argument("--engine", default="bond_react")
    ap.add_argument("--accel", default="gpu")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--full", action="store_true", help="templates from the monomers' own adducts (*_full models)")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    a.only = 90 + a.replica
    mol, t_small, ff = cc.setup(argparse.Namespace(models=a.models, out=a.out, only=a.only))
    if a.full:
        # the monomers' own adducts as models: every atom within 3 bonds of the reacting atoms then has the
        # monomer's environment, so the 3-bond region is not a model-compound artefact
        from molforge.core.io.cjson import read_cjson
        for n in ("adduct1_full", "adduct2_full"):
            mol[n] = read_cjson(a.models / f"{n}.cjson")
        steps = ((["hmda", "egdge"], "adduct1_full"), (["adduct1_full", "egdge"], "adduct2_full"))
    else:
        steps = ((["butylamine", "gme"], "adduct1"), (["adduct1", "gme"], "adduct2"))
    # the regions as measured in docs/phase3a.md section 8 (before hydrogens were included, 2026-11-18)
    t2, t3 = ([rx.build_template(t.rdef, [mol[n] for n in names], mol[prod], charge_depth=d, charge_hydrogens=False)
               for t, (names, prod) in zip(t_small, steps)] for d in (2, 3))
    k = a.replica
    box = nw.mixture([(mol["egdge"], 40), (mol["hmda"], 20)], 1.0, ff, seed=1000 + k, name="egdge_hmda",
                     workdir=a.out / "pack")
    cure = a.compare / f"rep{k}" / a.engine / "cure"
    net, topo = br.read_network(box, cure / "out.data", ff)
    # the order of the reactions at each amine is recovered from LAMMPS's own charges (small-model templates,
    # the ones that ran); both charge schemes below re-apply the reactions in that order
    order = rx.replay(box, net, t_small, reference=net.atoms["charge"])
    r2 = rx.replay(box, net, t2, reversed_sites=order.reversed_sites)
    r2.max_dev = order.max_dev
    r3 = rx.replay(box, net, t3, reversed_sites=order.reversed_sites)
    q2, q3 = r2.system.atoms["charge"].astype(float), r3.system.atoms["charge"].astype(float)
    d = q3 - q2
    changed = np.flatnonzero(np.abs(d) > 1e-6)
    gt = net.atoms["gaff_type"].astype(str)
    by_type = {}
    for i in changed:
        by_type.setdefault(gt[i], []).append(float(d[i]))
    row = {"network": str(cure), "atoms": net.n_atoms, "reactions": len(r2.events),
           "models": "monomer adducts (hmda, egdge, adduct1_full, adduct2_full)" if a.full else
           "small models (butylamine, gme, adduct1, adduct2)",
           "depth2": {**rx.charge_report(box, r2.system, r2.events), "vs_lammps_max_dev": r2.max_dev,
                      "notes": r2.notes},
           "depth3": {**rx.charge_report(box, r3.system, r3.events), "notes": r3.notes},
           "difference": {"atoms_changed": int(len(changed)), "max_abs": float(np.abs(d).max()),
                          "rms_over_changed": float(np.sqrt((d[changed] ** 2).mean())) if len(changed) else 0.0,
                          "net_charge_2": float(q2.sum()), "net_charge_3": float(q3.sum()),
                          "by_type": {t: {"n": len(v), "mean": float(np.mean(v)), "max_abs": float(np.max(np.abs(v)))}
                                      for t, v in sorted(by_type.items())}}}
    print(json.dumps({k_: v for k_, v in row.items() if k_ != "difference"}, indent=1))
    print(json.dumps(row["difference"], indent=1), flush=True)
    hot, cool, room = (2000, 4000, 6000) if a.quick else (20000, 80000, 150000)
    seeds = stats.replica_seeds(cc.BASE_SEED + 101, 3)
    dens = {}
    for tag, q in (("depth2", q2), ("depth3", q3)):
        reps = []
        for j, sd in enumerate(seeds, 1):
            s = net.copy()
            s.set_column("charge", q)
            rho, wall = cc.density(s, a.out / tag / f"v{j}", 500.0, int(sd), hot, cool, room, a.accel, a.threads)
            reps.append(rho)
            row.setdefault("density_runs", []).append({"charges": tag, "velocity_seed": int(sd), **rho.to_dict(),
                                                        "wall_s": round(wall, 1)})
            print(f"{tag} v{j}: {rho.mean:.4f} +- {rho.se:.4f} g/cm3", flush=True)
            (a.out / "charge_depth.json").write_text(json.dumps(row, indent=1), encoding="utf-8")
        dens[tag] = stats.combine(reps)
        row[tag]["density"] = dens[tag].to_dict()
    row["density_difference_3_minus_2"] = stats.compare(dens["depth2"], dens["depth3"])
    print("depth 3 minus depth 2:", row["density_difference_3_minus_2"])
    (a.out / "charge_depth.json").write_text(json.dumps(row, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
