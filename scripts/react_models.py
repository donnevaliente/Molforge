"""Type and charge the molecules of the Phase 3a crosslinking comparison (docs/phase3a.md).

Monomers: 1,6-hexanediamine (HMDA) and ethylene glycol diglycidyl ether (EGDGE).
Model compounds for the reaction templates: butylamine and glycidyl methyl ether (the reactive
ends of the monomers, cut at a C-C bond and capped with H), and their 1:1 and 1:2 adducts. Also
the 1:1 and 1:2 adducts of the monomers themselves (``*_full``), for ``charge_depth.py``.

Each molecule: GAFF2 typing (antechamber + parmchk2) and RESP HF/6-31G* on the lowest-energy
conformer, exactly as for any other molecule. Results are cached as CJSON in the output folder.
The cost estimate is printed before every HF step.

    python scripts/react_models.py .demo/react_models [--nprocs 8]
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

from molforge.core import workflow as wf
from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.ff import resp
from molforge.core.home import isolate
from molforge.core.io.cjson import write_cjson

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

MOLECULES = {
    "butylamine": "CCCCN",
    "gme": "COCC1CO1",
    "hmda": "NCCCCCCN",
    "egdge": "C1OC1COCCOCC1CO1",
    "adduct1": "CCCCNCC(O)COC",
    "adduct2": "CCCCN(CC(O)COC)CC(O)COC",
    # the adducts of the monomers themselves, for the 2-bond vs 3-bond charge-region test (scripts/charge_depth.py):
    # with these as models every atom within 3 bonds of the reacting atoms has the monomer's environment
    "adduct1_full": "NCCCCCCNCC(O)COCCOCC1CO1",
    "adduct2_full": "NCCCCCCN(CC(O)COCCOCC1CO1)CC(O)COCCOCC1CO1",
}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    ap.add_argument("--nprocs", type=int, default=8)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    orig = resp.resp_orca

    def with_cores(*args, **kw):
        kw.setdefault("nprocs", a.nprocs)
        return orig(*args, **kw)

    resp.resp_orca = with_cores                       # the workflow's default is 4 cores
    for name, smi in MOLECULES.items():
        if a.only and name not in a.only:
            continue
        target = a.out / f"{name}.cjson"
        if target.exists():
            print(f"{name}: cached", flush=True)
            continue
        t0 = time.time()
        s = from_smiles(smi, name)
        # Analog (penalty > 0) terms are allowed here and recorded: GAFF2 has no direct torsions for the
        # epoxide ring types (cx, op), so an epoxy cannot be built without them. Terms with penalty > 50 are
        # listed as the Phase 3c refit queue (docs/phase3a.md); the penalty tiers themselves are unchanged.
        res = wf.parametrize(s, "resp", allow_analogs=True, log=lambda m: print(f"  [{name}] {m}", flush=True),
                             workdir=a.out / name)
        errors = [str(i) for i in res.issues if i.severity == "error"]
        write_cjson(s, target if not errors else a.out / f"{name}.rejected.cjson")
        (a.out / f"{name}.json").write_text(json.dumps({
            "smiles": smi, "seconds": round(time.time() - t0, 1), "net_charge": s.net_charge(),
            "analog_terms": res.analog_terms, "refit_terms": res.refit_terms,
            "equivalent_terms": res.equivalent_terms, "errors": errors,
            "types": sorted(set(s.atoms["gaff_type"])), "charge_note": s.meta.get("charges", {})}, indent=1,
            default=str), encoding="utf-8")
        if errors:
            raise SystemExit(f"{name}: typing errors: {errors}")
        print(f"{name}: done in {time.time() - t0:.0f} s; analog terms: {res.analog_terms}", flush=True)


if __name__ == "__main__":
    main()
