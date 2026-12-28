"""Usage: python scripts/transesterification_resp.py PROJECT_FOLDER [--acyl CCC] [--only NAME ...]

RESP HF/6-31G* (MolForge's default charge pipeline) for the four unit states of a beta-hydroxy-ester network
(Phase 3b.3, transesterification; user decisions 2026-11-22 and 2026-11-24: run locally, no SUs). Each model is one
glycerol-type unit as it appears after an epoxy-acid cure, with the acyl chain ``--acyl`` before the carbonyl and a
phenoxy end (``recipes.TRANSESTER_UNITS``):

  hydroxy_ester    PhO-CH2-CH(OH)-CH2-O-C(=O)R       primary ester, secondary OH (the usual ring opening)
  hydroxy_ester_2  PhO-CH2-CH(O-C(=O)R)-CH2-OH       secondary ester, primary OH (the regio-isomer)
  diester          PhO-CH2-CH(O-C(=O)R)-CH2-O-C(=O)R both O esterified
  diol             PhO-CH2-CH(OH)-CH2-OH             neither

The default acyl is butanoyl (R = propyl, "CCC"), the recipe's default: it matches a linear aliphatic diacid such as
adipic acid out to the templates' 3-bond neighbourhood. The first run (2026-11-22) used acetyl (R = methyl, "--acyl
''"), which matches no diacid network (docs/phase3b.md section 17); a model already in the cache with another SMILES is
moved to ``react_models/superseded/`` before it is replaced.

The 16 exchange templates (attacking OH position x its unit's other O, times the same for the ester) are all built
from these four, and every exchange turns a unit into another of the four (docs/phase3b.md section 5).

The secondary carbon is a stereocentre; the SMILES leave it unassigned (the conformer search embeds one
enantiomer). RESP charges of two enantiomers are the same by symmetry.

Molecules are cached in PROJECT/structures/react_models as <name>.cjson in the format recipes.prepare reads
(meta "recipe": SMILES and charge method), so a recipe naming the same SMILES reuses them. A rerun skips models
already there. A log of each model is written to PROJECT/structures/react_models/<name>.log.
"""
import argparse
import json
import shutil
import time
from pathlib import Path

from molforge.core import workflow as wf
from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.home import isolate
from molforge.core.io.cjson import read_cjson, write_cjson
from molforge.core.project import Project
from molforge.core.react.recipes import TRANSESTER_UNITS

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

METHOD = "resp"

ap = argparse.ArgumentParser()
ap.add_argument("project")
ap.add_argument("--acyl", default="CCC")
ap.add_argument("--only", nargs="*")
a = ap.parse_args()
MODELS = {n: s.format(a=a.acyl) for n, s in TRANSESTER_UNITS.items()}
proj = Project.create(Path(a.project), "transesterification")      # opens an existing project folder unchanged
cache = proj.path("structures", "react_models")
cache.mkdir(parents=True, exist_ok=True)
summary = {}
for name, smi in MODELS.items():
    if a.only and name not in a.only:
        continue
    f = cache / f"{name}.cjson"
    if f.exists():
        meta = read_cjson(f).meta.get("recipe", {})
        if meta.get("smiles") == smi and meta.get("charge_method") == METHOD:
            print(f"{name}: already in {f}", flush=True)
            summary[name] = {"smiles": smi, "cached": True}
            continue
        old = cache / "superseded"
        old.mkdir(exist_ok=True)
        tag = (meta.get("smiles") or "unknown").replace("(", "").replace(")", "").replace("=", "")[:12]
        for ext in (".cjson", ".log"):
            if (cache / f"{name}{ext}").exists():
                shutil.move(cache / f"{name}{ext}", old / f"{name}.{tag}{ext}")
        print(f"{name}: the cached model had {meta.get('smiles')}; moved to {old}", flush=True)
    logf = (cache / f"{name}.log").open("w", encoding="utf-8")

    def log(m, _f=logf, _n=name):
        line = f"[{time.strftime('%H:%M:%S')}] {_n}: {m}"
        print(line, flush=True)
        _f.write(line + "\n")
        _f.flush()

    t0 = time.time()
    s = from_smiles(smi, name)
    log(f"{s.n_atoms} atoms, {smi}")
    res = wf.parametrize(s, METHOD, allow_analogs=True, log=log, workdir=proj.path(".molforge", "cache", "react", name),
                         confirm=lambda est: (log(f"QM estimate: {est}"), True)[1])
    errors = [i.message for i in res.issues if i.severity == "error"]
    if errors:
        log("cannot be parametrised: " + "; ".join(errors[:4]))
        summary[name] = {"smiles": smi, "errors": errors}
        logf.close()
        continue
    typing = {"analog_terms": list(res.analog_terms), "refit_terms": list(res.refit_terms),
              "equivalent_terms": list(res.equivalent_terms)}
    s.meta["recipe"] = {"smiles": smi, "charge_method": METHOD, "typing": typing}
    write_cjson(s, f)
    hours = (time.time() - t0) / 3600
    log(f"done in {hours:.2f} h; net charge {s.net_charge():+.6f} e; analog terms {typing['analog_terms']}")
    summary[name] = {"smiles": smi, "atoms": s.n_atoms, "hours": round(hours, 2), **typing,
                     "charges": s.meta.get("charges", {})}
    logf.close()
out = cache / "transesterification_resp.json"
out.write_text(json.dumps(summary, indent=1, default=str), encoding="utf-8")
print("wrote", out)
