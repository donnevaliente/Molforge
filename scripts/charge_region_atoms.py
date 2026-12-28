"""Usage: python scripts/charge_region_atoms.py OUT

The per-atom charge differences between the two charge regions (user request 2026-11-20): on the bond/react
network of docs/phase3a.md section 8 (EGDGE + HMDA, the monomers' own adducts as models, 2-bond region), the region
as first accepted (its edge splits C-H groups) against the region completed with the hydrogens of its heavy
atoms (the default since 2026-11-18). Reported: the largest |dq| and where it is (GAFF type, element, bonds from
the nearest reacting atom), the number of atoms that differ, and the distribution by type.
"""
import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from molforge.core.home import isolate

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import charge_groups as cg  # noqa: E402
import crosslink_compare as cc  # noqa: E402

from molforge.core.io.cjson import read_cjson  # noqa: E402
from molforge.core.react import bondreact as br  # noqa: E402
from molforge.core.react import network as nw  # noqa: E402
from molforge.core.react import reaction as rx  # noqa: E402

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
mol, small, ff = cc.setup(argparse.Namespace(models=cg.MODELS, out=out, only=77))
for n in ("adduct1_full", "adduct2_full"):
    mol[n] = read_cjson(cg.MODELS / f"{n}.cjson")
steps = ((["hmda", "egdge"], "adduct1_full"), (["adduct1_full", "egdge"], "adduct2_full"))
t2 = [rx.build_template(t.rdef, [mol[n] for n in a], mol[p], charge_hydrogens=False, charge_depth=2)
      for t, (a, p) in zip(small, steps)]
box = nw.mixture([(mol["egdge"], 40), (mol["hmda"], 20)], 1.0, ff, seed=1001, name="egdge_hmda", workdir=out / "pack")
net, _ = br.read_network(box, cg.NETWORK, ff)
order = rx.replay(box, net, small, reference=net.atoms["charge"])
split = rx.replay(box, net, t2, reversed_sites=order.reversed_sites)
withh = rx.replay(box, net, [cg.with_hydrogens(t) for t in t2], reversed_sites=order.reversed_sites)
qs, qh = split.system.atoms["charge"].astype(float), withh.system.atoms["charge"].astype(float)
dq = qh - qs
gt, el = net.atoms["gaff_type"].astype(str), net.atoms["element"]
reacting = sorted({a for e in withh.events for a in e.atoms.values()})
dist = rx.within(rx.adjacency(net), reacting, 8)
changed = np.flatnonzero(np.abs(dq) > 1e-6)
by_type = defaultdict(list)
for i in changed:
    by_type[f"{gt[i]} ({dist.get(int(i), '>8')} bonds)"].append(abs(float(dq[i])))
top = sorted(changed, key=lambda i: -abs(dq[i]))[:10]
res = {"atoms": int(net.n_atoms), "atoms_that_differ": int(len(changed)),
       "max_abs_dq": float(np.abs(dq).max()), "rms_dq_over_changed": float(np.sqrt((dq[changed] ** 2).mean())),
       "net_charge_split": float(qs.sum()), "net_charge_with_h": float(qh.sum()),
       "largest": [{"atom": int(i), "type": gt[i], "element": int(el[i]), "bonds_from_reacting_atom": dist.get(int(i)),
                    "q_split": float(qs[i]), "q_with_h": float(qh[i]), "dq": float(dq[i])} for i in top],
       "by_type_and_depth": {k: {"n": len(v), "max": max(v), "mean": float(np.mean(v))}
                             for k, v in sorted(by_type.items(), key=lambda kv: -max(kv[1]))}}
(out / "charge_region_atoms.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
print(json.dumps(res, indent=1))

# where the largest differences come from: atoms inside the charge regions of two reactions (an amine that reacted
# twice re-charges the first reaction's atoms with the second adduct's charges; which atoms it reaches depends on
# whether the region includes the hydrogens)
def owners(rp):
    o = defaultdict(int)
    for e in rp.events:
        for a in e.charged:
            o[a] += 1
    return o


os_, oh_ = owners(split), owners(withh)
big = [int(i) for i in changed if abs(dq[i]) > 0.01]
res["atoms_with_abs_dq_above_0.01"] = len(big)
res["of_those_in_two_regions"] = {"split": sum(1 for i in big if os_[i] > 1), "with_h": sum(1 for i in big if oh_[i] > 1),
                                 "region_count_differs": sum(1 for i in big if os_[i] != oh_[i])}
(out / "charge_region_atoms.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
print(json.dumps({k: res[k] for k in ("atoms_with_abs_dq_above_0.01", "of_those_in_two_regions")}))
