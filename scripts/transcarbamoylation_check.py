"""Usage: python scripts/transcarbamoylation_check.py WORK_FOLDER [--alcohols 5 --isocyanates 6 --exchange-steps 20000]

Phase 3b.3 software check of transcarbamoylation (docs/phase3b.md section 21): the model recipe
``recipes.isocyanate_alcohol_urethane`` (hexamethylene diisocyanate and a model triol, alcohol in excess so free OH
groups remain), an isocyanate-alcohol cure (the N=C becomes single), then transcarbamoylation at 600 K, conservation by
both checks, the exchange-rate job smoke-tested (scripts/exchange_check.py). Gasteiger charges. Prints one JSON summary.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from molforge.core.home import isolate

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)


def _census(net) -> dict:
    t = [str(x) for x in net.atoms["gaff_type"]]
    b = net.topology["bonds"]
    pairs = [(int(i), int(j), float(o)) for (i, j), o in zip(b["atoms"], b["order"])]
    return {"free_OH": sum(1 for x in t if x == "oh"), "urethane_N": sum(1 for x in t if x == "ns"),
            "isocyanate_C_left": sum(1 for x in t if x == "c1"),
            "N=C_bonds_left": sum(1 for i, j, o in pairs if o == 2.0 and {t[i], t[j]} == {"c1", "n2"}),
            "urethane_C=O_bonds": sum(1 for i, j, o in pairs if o == 2.0 and {t[i], t[j]} == {"c", "o"}),
            "bond_orders_from_reactions": net.meta.get("bond_orders_from_reactions")}


def run(work: Path, alcohols: int = 5, isocyanates: int = 6, exchange_steps: int = 20000, cure_steps: int = 60000,
        threads: int = 4, log=print, prob: float = 0.01) -> dict:
    from molforge.core.react import recipes as rc
    from scripts.exchange_check import run as check
    return check(work, rc.isocyanate_alcohol_urethane(), {"alcohol": alcohols, "isocyanate": isocyanates},
                 exchange_steps=exchange_steps, cure_steps=cure_steps, threads=threads, census=_census, prob=prob, log=log)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("work")
    ap.add_argument("--alcohols", type=int, default=5)
    ap.add_argument("--isocyanates", type=int, default=6)
    ap.add_argument("--exchange-steps", type=int, default=20000)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    print(json.dumps(run(Path(a.work), a.alcohols, a.isocyanates, a.exchange_steps, threads=a.threads), indent=1,
                     default=str))
