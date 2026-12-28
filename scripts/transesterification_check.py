"""Usage: python scripts/transesterification_check.py WORK_FOLDER [--acids 8 --epoxies 8 --acyl CCC --charges gasteiger]

Phase 3b.3 software check of transesterification (docs/phase3b.md section 17): the model recipe
``recipes.epoxy_acid_transester`` (DGEBA + adipic acid, an epoxy-acid beta-hydroxy-ester network, 16 exchange templates
from the four unit states with the acyl chain ``--acyl``); cure, exchange at 600 K, conservation by both checks, the
exchange-rate job smoke-tested (scripts/exchange_check.py). Prints one JSON summary.

``--acyl C`` uses the acetyl unit models of the RESP run of 2026-11-22, which do not look like an adipate ester out
to the templates' 3 bonds: the check shows what happens then.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from molforge.core.home import isolate

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)


def _census(net) -> dict:
    t = net.atoms["gaff_type"].astype(str)
    return {"hydroxyl_O": int(sum(1 for x in t if x == "oh")), "ester_carbonyl_C": int(sum(1 for x in t if x == "c"))}


def run(work: Path, acids: int = 8, epoxies: int = 8, acyl: str = "CCC", charges: str = "gasteiger",
        exchange_steps: int = 20000, cure_steps: int = 60000, threads: int = 4, cache: Path | None = None,
        log=print, prob: float = 0.01) -> dict:
    from molforge.core.react import recipes as rc
    from scripts.exchange_check import run as check
    return check(work, rc.epoxy_acid_transester(acyl=acyl), {"acid": acids, "epoxy": epoxies}, charge_method=charges,
                 cache=cache, exchange_steps=exchange_steps, cure_steps=cure_steps, threads=threads, census=_census,
                 log=log, prob=prob)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("work")
    ap.add_argument("--acids", type=int, default=8)
    ap.add_argument("--epoxies", type=int, default=8)
    ap.add_argument("--acyl", default="CCC")
    ap.add_argument("--charges", default="gasteiger")
    ap.add_argument("--exchange-steps", type=int, default=20000)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    print(json.dumps(run(Path(a.work), a.acids, a.epoxies, a.acyl, a.charges, a.exchange_steps, threads=a.threads),
                     indent=1, default=str))
