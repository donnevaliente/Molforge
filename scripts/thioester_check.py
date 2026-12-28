"""Usage: python scripts/thioester_check.py WORK_FOLDER [--thiols 5 --enes 6 --exchange-steps 20000]

Phase 3b.3 software check of thiol-thioester exchange (docs/phase3b.md section 20): the model recipe
``recipes.thiol_ene_thioester`` (a thioester diene and a trithiol, thiol in excess so free thiols remain), a thiol-ene
cure (the C=C becomes single: the bond-order path), then thiol-thioester exchange at 600 K, conservation by both
checks, the exchange-rate job smoke-tested (scripts/exchange_check.py). Gasteiger charges. Prints one JSON summary.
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
    nb: dict[int, list[int]] = {}
    for i, j, _ in pairs:
        nb.setdefault(i, []).append(j)
        nb.setdefault(j, []).append(i)
    thioester_S = sum(1 for k, x in enumerate(t) if x == "ss" and any(t[n] == "c" for n in nb.get(k, [])))
    cc_double = sum(1 for i, j, o in pairs if o == 2.0 and t[i] == t[j] == "c2")
    return {"free_thiol_S": sum(1 for x in t if x == "sh"), "thioester_S": thioester_S,
            "vinyl_C_left": sum(1 for x in t if x == "c2"), "C=C_bonds_left": cc_double,
            "C=O_bonds": sum(1 for i, j, o in pairs if o == 2.0 and {t[i], t[j]} == {"c", "o"}),
            "bond_orders_from_reactions": net.meta.get("bond_orders_from_reactions")}


def run(work: Path, thiols: int = 5, enes: int = 6, exchange_steps: int = 20000, cure_steps: int = 60000,
        threads: int = 4, log=print, prob: float = 0.01) -> dict:
    from molforge.core.react import recipes as rc
    from scripts.exchange_check import run as check
    return check(work, rc.thiol_ene_thioester(), {"thiol": thiols, "ene": enes}, exchange_steps=exchange_steps,
                 cure_steps=cure_steps, threads=threads, census=_census, density=0.95, prob=prob, log=log)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("work")
    ap.add_argument("--thiols", type=int, default=5)
    ap.add_argument("--enes", type=int, default=6)
    ap.add_argument("--exchange-steps", type=int, default=20000)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    print(json.dumps(run(Path(a.work), a.thiols, a.enes, a.exchange_steps, threads=a.threads), indent=1, default=str))
