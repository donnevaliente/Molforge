"""Usage: python scripts/vinylogous_urethane_check.py WORK_FOLDER [--amines 5 --acetoacetates 6 --exchange-steps 20000]

Phase 3b.3 software check of vinylogous urethane transamination (docs/phase3b.md section 22): the model recipe
``recipes.acetoacetate_amine_vu`` (hexanediol bis(acetoacetate) and a model triamine, amine in excess so free amines
remain), an acetoacetate-amine condensation whose water is removed after the cure (the C-C between the carbonyls
becomes the C=C), then transamination at 600 K, conservation by both checks, the exchange-rate job smoke-tested
(scripts/exchange_check.py). Gasteiger charges. Prints one JSON summary.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from molforge.core.home import isolate

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)


def _census(net) -> dict:
    t = [str(x) for x in net.atoms["gaff_type"]]
    el = net.atoms["element"]
    b = net.topology["bonds"]
    pairs = [(int(i), int(j), float(o)) for (i, j), o in zip(b["atoms"], b["order"])]
    return {"free_amine_N": sum(1 for x in t if x == "n8"), "vu_N": sum(1 for x in t if x == "nu"),
            "vu_C=C_bonds": sum(1 for i, j, o in pairs if o == 2.0 and el[i] == el[j] == 6),
            "C=O_bonds": sum(1 for i, j, o in pairs if o == 2.0 and {t[i], t[j]} == {"c", "o"}),
            "water_left": sum(1 for k in range(net.n_atoms) if el[k] == 8 and t[k] == "oh"),
            "byproducts_removed": (net.meta.get("crosslink") or {}).get("byproducts_removed", {}),
            "bond_orders_from_reactions": net.meta.get("bond_orders_from_reactions")}


def run(work: Path, amines: int = 5, acetoacetates: int = 6, exchange_steps: int = 20000, cure_steps: int = 60000,
        threads: int = 4, log=print, prob: float = 0.01) -> dict:
    from molforge.core.react import recipes as rc
    from scripts.exchange_check import run as check
    return check(work, rc.acetoacetate_amine_vu(), {"amine": amines, "acetoacetate": acetoacetates},
                 exchange_steps=exchange_steps, cure_steps=cure_steps, threads=threads, census=_census, density=0.9,
                 prob=prob, log=log)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("work")
    ap.add_argument("--amines", type=int, default=5)
    ap.add_argument("--acetoacetates", type=int, default=6)
    ap.add_argument("--exchange-steps", type=int, default=20000)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    print(json.dumps(run(Path(a.work), a.amines, a.acetoacetates, a.exchange_steps, threads=a.threads), indent=1,
                     default=str))
