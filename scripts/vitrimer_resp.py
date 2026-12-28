"""Usage: python scripts/vitrimer_resp.py PROJECT_FOLDER

RESP HF/6-31G* (MolForge's default charge pipeline) for every molecule of the DGEBA + 4-aminophenyl disulfide
vitrimer recipe, with small model compounds for the cure templates (the amine end: 4-(methyldisulfanyl)aniline,
which keeps the para S-S; the epoxy end: glycidyl phenyl ether). The exchange templates use the amine monomer
itself. Then the penalty audit: every analog or generic term of every molecule and of the network's type set.
Molecules are cached in PROJECT/structures/react_models (a rerun reuses them).
"""
import json
import sys
from pathlib import Path

from molforge.core.home import isolate
from molforge.core.project import Project
from molforge.core.react import recipes as rc

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

AMINE_MODEL = "CSSc1ccc(N)cc1"
EPOXY_MODEL = "C1OC1COc1ccccc1"

root = Path(sys.argv[1])
proj = Project.create(root, "vitrimer")              # opens an existing project folder unchanged


def estimate(est):
    print(f"  QM estimate: {est}", flush=True)
    return True


r = rc.epoxy_disulfide(amine_model=AMINE_MODEL, epoxy_model=EPOXY_MODEL)
p = rc.prepare(r, "resp", proj.path(".molforge", "cache", "react"), lambda m: print(m, flush=True), confirm=estimate,
               cache=proj.path("structures", "react_models"))
audit = {"molecules": {}, "network": {"analog_terms": p.ff.analog_terms, "refit_terms": p.ff.refit_terms,
                                      "equivalent_terms": p.ff.equivalent_terms, "counts": p.ff.counts()}}
for name, s in p.mol.items():
    audit["molecules"][name] = {"smiles": r.molecules[name], "atoms": s.n_atoms, **p.typing.get(name, {}),
                                "charge_method": s.meta.get("charges", {}).get("method")}
# every dihedral term of the type set whose label has ss-ss in the middle: the C-S-S-C torsions
dih = [row for row in p.ff.types["dihedral"] if row.label.split("-")[1:3] == ["ss", "ss"]]
audit["css_torsions"] = [{"label": row.label, "params": list(row.params),
                          "source": getattr(row.provenance, "source", None) if row.provenance else None,
                          "analog": bool(getattr(row.provenance, "analog", False)) if row.provenance else None,
                          "note": getattr(row.provenance, "note", None) if row.provenance else None} for row in dih]
out = root / "resp_audit.json"
out.write_text(json.dumps(audit, indent=1, default=str), encoding="utf-8")
print(json.dumps(audit, indent=1, default=str))
