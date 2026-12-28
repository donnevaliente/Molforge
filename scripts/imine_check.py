"""Usage: python scripts/imine_check.py WORK_FOLDER [--aldehydes 9 --amines 8 --metathesis --exchange-steps 20000]

Phase 3b.3 software check of imine exchange (docs/phase3b.md section 18): the model recipe
``recipes.aldehyde_amine_imine`` (terephthalaldehyde + tris(2-aminoethyl)amine, amine in excess so free amines remain),
an imine condensation whose water is removed after the cure, then transimination (and with ``--metathesis`` imine
metathesis); cure, exchange at 600 K, conservation by both checks, the exchange-rate job smoke-tested
(scripts/exchange_check.py). Gasteiger charges. Prints one JSON summary.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from molforge.core.home import isolate

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)


def _census(net) -> dict:
    t = net.atoms["gaff_type"].astype(str)
    el = net.atoms["element"]
    return {"imine_N": int(sum(1 for x in t if x == "n2")), "free_amine_N": int(sum(1 for x in t if x == "n8")),
            "aldehyde_C_left": int(sum(1 for x in t if x == "c")),
            "water_left": int(sum(1 for k in range(net.n_atoms) if el[k] == 8 and t[k] == "oh")),
            "byproducts_removed": (net.meta.get("crosslink") or {}).get("byproducts_removed", {})}


def run(work: Path, aldehydes: int = 9, amines: int = 8, metathesis: bool = False, exchange_steps: int = 20000,
        cure_steps: int = 60000, threads: int = 4, log=print, prob: float = 0.01) -> dict:
    from molforge.core.react import recipes as rc
    from scripts.exchange_check import run as check
    return check(work, rc.aldehyde_amine_imine(metathesis=metathesis), {"aldehyde": aldehydes, "amine": amines},
                 exchange_steps=exchange_steps, cure_steps=cure_steps, threads=threads, census=_census, prob=prob, log=log)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("work")
    ap.add_argument("--aldehydes", type=int, default=9)
    ap.add_argument("--amines", type=int, default=8)
    ap.add_argument("--metathesis", action="store_true")
    ap.add_argument("--exchange-steps", type=int, default=20000)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    print(json.dumps(run(Path(a.work), a.aldehydes, a.amines, a.metathesis, a.exchange_steps, threads=a.threads),
                     indent=1, default=str))
