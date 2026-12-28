"""Usage: python scripts/thiol_disulfide_check.py WORK_FOLDER [--thiols 12 --epoxies 8 --exchange-steps 20000]

Phase 3b.3 software check of thiol-disulfide exchange (docs/phase3b.md section 16): the model recipe
``recipes.epoxy_thiol_disulfide`` (HS-(CH2)6-S-S-(CH2)6-SH + 1,4-butanediol diglycidyl ether, thiol in excess so free
thiols remain), Gasteiger charges; cure, exchange at 600 K, conservation by both checks, the exchange-rate job smoke-
tested (scripts/exchange_check.py). Prints one JSON summary; tests/test_thiol_disulfide.py runs it at half size.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from molforge.core.home import isolate

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)


def _census(net) -> dict:
    return {"free_thiols": int(sum(1 for t in net.atoms["gaff_type"].astype(str) if t == "sh"))}


def run(work: Path, thiols: int = 12, epoxies: int = 8, exchange_steps: int = 20000, cure_steps: int = 60000,
        threads: int = 4, log=print, prob: float = 0.01) -> dict:
    from molforge.core.react import recipes as rc
    from scripts.exchange_check import run as check
    return check(work, rc.epoxy_thiol_disulfide(), {"thiol": thiols, "epoxy": epoxies}, exchange_steps=exchange_steps,
                 cure_steps=cure_steps, threads=threads, census=_census, prob=prob, log=log)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("work")
    ap.add_argument("--thiols", type=int, default=12)
    ap.add_argument("--epoxies", type=int, default=8)
    ap.add_argument("--exchange-steps", type=int, default=20000)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    print(json.dumps(run(Path(a.work), a.thiols, a.epoxies, a.exchange_steps, threads=a.threads), indent=1, default=str))
