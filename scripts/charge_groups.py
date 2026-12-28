"""Group charges (a heavy atom and its hydrogens) at reacted sites (docs/phase3a.md section 8).

On the bond/react network of the rerun (``crosslink_compare.py`` output in .demo/crosslink_compare_v2,
replica 1), with templates from the monomers' own adducts: the 2- and 3-bond charge regions as accepted,
and the same regions completed with the hydrogens of their heavy atoms. With --density, the relaxation of
``crosslink_compare.py`` on the hydrogen-completed 2-bond charges (the 3 velocity seeds of charge_depth.py).

    python scripts/charge_groups.py OUT [--density]
"""
import argparse
import copy
import json
import sys
from pathlib import Path

import numpy as np

from molforge.core.home import isolate

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import crosslink_compare as cc  # noqa: E402

from molforge.core.analysis import stats  # noqa: E402
from molforge.core.io.cjson import read_cjson  # noqa: E402
from molforge.core.react import bondreact as br  # noqa: E402
from molforge.core.react import network as nw  # noqa: E402
from molforge.core.react import reaction as rx  # noqa: E402

MODELS = ROOT / ".demo" / "react_models"
NETWORK = ROOT / ".demo" / "crosslink_compare_v2" / "rep1" / "bond_react" / "cure" / "out.data"


def with_hydrogens(t: rx.Template) -> rx.Template:
    """The template with its charge region completed by the hydrogens of the region's heavy atoms."""
    g = t.pre.copy()
    rx.apply_edits(g, t.rdef, t.maps)
    nbp = rx.adjacency(g)
    el = t.pre.atoms["element"]
    reg = set(t.charge_region)
    reg |= {h for a in list(reg) if el[a] != 1 for h in nbp[a] if el[h] == 1}
    out = copy.copy(t)
    out.charge_region = sorted(reg)
    return out


def main() -> None:
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    mol, small, ff = cc.setup(argparse.Namespace(models=MODELS, out=out, only=77))
    for n in ("adduct1_full", "adduct2_full"):
        mol[n] = read_cjson(MODELS / f"{n}.cjson")
    steps = ((["hmda", "egdge"], "adduct1_full"), (["adduct1_full", "egdge"], "adduct2_full"))

    def templates(**kw):                               # the regions as accepted before 2026-11-18 (no hydrogens)
        return [rx.build_template(t.rdef, [mol[n] for n in a], mol[p], charge_hydrogens=False, **kw)
                for t, (a, p) in zip(small, steps)]

    t2, t3 = templates(charge_depth=2), templates(charge_depth=3)
    t3r4 = templates(region_depth=4, charge_depth=3)     # its hydrogens lie 4 bonds out
    box = nw.mixture([(mol["egdge"], 40), (mol["hmda"], 20)], 1.0, ff, seed=1001, name="egdge_hmda",
                     workdir=out / "pack")
    net, _ = br.read_network(box, NETWORK, ff)
    order = rx.replay(box, net, small, reference=net.atoms["charge"])

    def charges(ts):
        rp = rx.replay(box, net, ts, reversed_sites=order.reversed_sites)
        return rp.system.atoms["charge"].astype(float), rx.charge_report(box, rp.system, rp.events)

    el, nb = net.atoms["element"], net.neighbors()
    heavy = [i for i in range(net.n_atoms) if el[i] != 1]

    def groups(q):
        return np.array([q[i] + sum(q[j] for j in nb[i] if el[j] == 1) for i in heavy])

    q = {"small2": net.atoms["charge"].astype(float), "full2": charges(t2)[0], "full3": charges(t3)[0]}
    qh = {k: charges([with_hydrogens(t) for t in ts]) for k, ts in (("small2", small), ("full2", t2), ("full3", t3r4))}
    G, Gh = {k: groups(v) for k, v in q.items()}, {k: groups(v[0]) for k, v in qh.items()}

    def cmp(a, b):
        return {"max": float(np.abs(a - b).max()), "rms": float(np.sqrt(((a - b) ** 2).mean()))}

    res = {"atom_3_vs_2": cmp(q["full3"], q["full2"]), "group_3_vs_2": cmp(G["full3"], G["full2"]),
           "group_full2_vs_small2": cmp(G["full2"], G["small2"]),
           "with_hydrogens": {"group_3_vs_2": cmp(Gh["full3"], Gh["full2"]),
                              "group_full2_vs_small2": cmp(Gh["full2"], Gh["small2"]),
                              "max_offset": {k: v[1]["max_shift"] for k, v in qh.items()}}}
    print(json.dumps(res, indent=1), flush=True)
    (out / "groups.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    if "--density" in sys.argv:
        seeds = stats.replica_seeds(cc.BASE_SEED + 101, 3)        # the velocity seeds of charge_depth.py
        reps, runs = [], []
        for j, sd in enumerate(seeds, 1):
            s = net.copy()
            s.set_column("charge", qh["full2"][0])
            rho, _ = cc.density(s, out / "full2_groups" / f"v{j}", 500.0, int(sd), 20000, 80000, 150000, "gpu", 4)
            reps.append(rho)
            runs.append({"velocity_seed": int(sd), **rho.to_dict()})
            print(f"full2 with hydrogens v{j}: {rho.mean:.4f} +- {rho.se:.4f}", flush=True)
        g = stats.combine(reps)
        (out / "full2_groups_density.json").write_text(json.dumps({"runs": runs, "density": g.to_dict()}, indent=1),
                                                       encoding="utf-8")
        print("full2 with hydrogens:", g.text("g/cm3"))


if __name__ == "__main__":
    main()
