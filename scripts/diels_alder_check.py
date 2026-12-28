"""Usage: python scripts/diels_alder_check.py WORK_FOLDER [--furans 4 --maleimides 6 --prob-retro 1.0]

Phase 3b.4 software check of the dissociative Diels-Alder furan/maleimide exchange (docs/phase3b.md section 23): the
model recipe ``recipes.furan_maleimide_da`` (a model trifuran and 1,6-bismaleimidohexane), a Diels-Alder cure, then a
hold at 600 K in which the adducts open (retro-Diels-Alder) and form again, each direction with its own probability per
attempt; conservation by both checks (atoms, net charge, and every count change a whole number of events), the
exchange-rate job smoke-tested (scripts/exchange_check.py). Gasteiger charges. Prints one JSON summary.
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
    return {"adducts": sum(1 for i, j, o in pairs if o == 2.0 and t[i] == t[j] == "c2"),
            "furan_O": sum(1 for x in t if x == "os") - 0,
            "aromatic_bonds": sum(1 for _, _, o in pairs if o == 1.5),
            "maleimide_C=C": sum(1 for i, j, o in pairs if o == 2.0 and {t[i], t[j]} == {"cc", "cd"}),
            "bond_orders_from_reactions": net.meta.get("bond_orders_from_reactions")}


def run(work: Path, furans: int = 4, maleimides: int = 6, exchange_steps: int = 20000, cure_steps: int = 60000,
        prob_retro: float | None = None, threads: int = 4, log=print) -> dict:
    from molforge.core.react import recipes as rc
    from scripts.exchange_check import run as check
    return check(work, rc.furan_maleimide_da(), {"furan": furans, "maleimide": maleimides},
                 exchange_steps=exchange_steps, cure_steps=cure_steps, threads=threads, census=_census, density=0.9,
                 prob_retro=prob_retro, log=log)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("work")
    ap.add_argument("--furans", type=int, default=4)
    ap.add_argument("--maleimides", type=int, default=6)
    ap.add_argument("--exchange-steps", type=int, default=20000)
    ap.add_argument("--prob-retro", type=float, default=None)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    print(json.dumps(run(Path(a.work), a.furans, a.maleimides, a.exchange_steps, prob_retro=a.prob_retro,
                         threads=a.threads), indent=1, default=str))
