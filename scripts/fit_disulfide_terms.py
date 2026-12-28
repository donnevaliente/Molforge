"""Usage: python scripts/fit_disulfide_terms.py PROJECT [NPROCS] [--extra]
       (--extra: the impropers ca-ca-ca-nu, ca-ca-ca-nh, ca-ca-ca-os on small model molecules)

Phase 3c-lite (user decision 2026-11-20): fit the terms of 4-aminophenyl disulfide that GAFF2 cannot supply
directly, to ORCA relaxed scans (ff/torsion_fit.py, LEVEL), before the vitrimer stress-relaxation runs:

* the C-S-S-C torsion ca-ss-ss-ca (GAFF2 matches only the generic X -ss-ss-X, zero barrier: no term at all),
  0-180 deg in 15 deg steps, Fourier n = 1, 2, 3;
* the impropers ca-ca-ca-nv and ca-ca-ca-ss (parmchk2 analogs, penalty 41.9), 150-210 deg in 10 deg steps
  about planarity, cvff n = 2.

The molecule is the RESP-charged monomer cached by scripts/vitrimer_resp.py (PROJECT/structures/react_models/
amine.cjson). Each fit is written to PROJECT/structures/fits/<label>.json with the QM and MM curves, RMSE, max
error and barriers; a scan point already computed is read back, not repeated.
"""
import json
import sys
from dataclasses import asdict
from pathlib import Path

from molforge.core.ff import torsion_fit as tf
from molforge.core.home import isolate
from molforge.core.io.cjson import read_cjson

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

root = Path(sys.argv[1])
nprocs = int(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2].isdigit() else 8
s = read_cjson(root / "structures" / "react_models" / "amine.cjson")
if "RESP" not in str(s.meta.get("charges", {}).get("method", "")):
    raise SystemExit("the cached 4-aminophenyl disulfide does not carry RESP charges; run scripts/vitrimer_resp.py")
tf.ensure_instances(s, "ca-ss-ss-ca")
specs = [tf.ScanSpec("ca-ss-ss-ca", tf.instances(s, "ca-ss-ss-ca")[0], [float(a) for a in range(0, 181, 15)], (1, 2, 3)),
         tf.ScanSpec("ca-ca-ca-nv", tf.instances(s, "ca-ca-ca-nv", "improper")[0],
                     [float(a) for a in range(150, 211, 10)], (2,), "improper"),
         tf.ScanSpec("ca-ca-ca-ss", tf.instances(s, "ca-ca-ca-ss", "improper")[0],
                     [float(a) for a in range(150, 211, 10)], (2,), "improper")]
out = root / "structures" / "fits"
out.mkdir(parents=True, exist_ok=True)
jobs = [(s, spec) for spec in specs]
# The other three analog aromatic impropers of the cured network (user decision 2026-11-20: fit all five), each on
# the smallest molecule GAFF2 types the same way (RESP-charged like every molecule): the aniline N after one and two
# epoxy-amine reactions (nu, nh) and DGEBA's aryl ether O (os).
EXTRA = (("ca-ca-ca-nu", "n_methylaniline", "CNc1ccccc1"), ("ca-ca-ca-nh", "n_n_dimethylaniline", "CN(C)c1ccccc1"),
         ("ca-ca-ca-os", "anisole", "COc1ccccc1"))
if "--extra" in sys.argv:
    from molforge.core import workflow as wf
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.io.cjson import write_cjson
    jobs = []
    for label, name, smi in EXTRA:
        f = root / "structures" / "fit_models" / f"{name}.cjson"
        if f.exists():
            m = read_cjson(f)
        else:
            m = from_smiles(smi, name)
            wf.parametrize(m, "resp", allow_analogs=True, workdir=root / ".molforge" / "cache" / "fit_models" / name,
                           log=lambda x: print(x, flush=True))
            f.parent.mkdir(parents=True, exist_ok=True)
            write_cjson(m, f)
        jobs.append((m, tf.ScanSpec(label, tf.instances(m, label, "improper")[0],
                                    [float(a) for a in range(150, 211, 10)], (2,), "improper")))
for mol, spec in jobs:
    res = tf.fit_torsion(mol, spec, root / ".molforge" / "cache" / "torsion_fit" / spec.label, nprocs=nprocs,
                         log=lambda m: print(m, flush=True))
    tf.apply_fit(mol, res)
    d = asdict(res)
    d["barriers"] = res.barriers()
    (out / f"{spec.label}.json").write_text(json.dumps(d, indent=1), encoding="utf-8")
    print(f"{spec.label}: terms {res.terms}, RMSE {res.rmse:.3f}, max error {res.max_error:.3f} kcal/mol, "
          f"barriers {d['barriers']}", flush=True)
