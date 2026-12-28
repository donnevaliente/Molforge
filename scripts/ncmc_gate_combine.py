"""Usage: python scripts/ncmc_gate_combine.py PROJECT [--T K] [--block N]

Pools the returned chains of the NCMC detailed-balance gate (scripts/ncmc_detailed_balance.py --cluster; ADR-0049)
from PROJECT/results/<job id>/ and reports the two identities over all their attempts (each within 2 SE), the
acceptance and the end-point energy checks. Writes PROJECT/detailed_balance.json.
"""
# molforge-home: yours. reads the chains you fetched into your own gate project. Run it yourself; tests, examples and
# documentation never run it.

import argparse
import json
from pathlib import Path

from molforge.core.react import ncmc_gate as gate

ap = argparse.ArgumentParser()
ap.add_argument("project")
ap.add_argument("--T", type=float, default=400.0)
ap.add_argument("--block", type=int, default=10)
a = ap.parse_args()
root = Path(a.project)
folders = sorted(d for d in (root / "results").iterdir() if d.is_dir() and (d / "ncmc_run").exists())
if not folders:
    raise SystemExit(f"no returned chain under {root / 'results'} (fetch the bundles first)")
out = gate.combine(folders, a.T, a.block)
(root / "detailed_balance.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
st = out["stats"]
for c in out["chains"]:
    print(f"{c['folder']}: {c['attempts']} attempts ({c.get('source')}), {c.get('accepted', 0)} accepted")
print(json.dumps({k: v for k, v in st.items() if k != "crooks_bins"}, indent=1, default=float))
print(f"start check max {out['check_start_max']:.2e}, end check max {out['check_end_max']} kcal/mol")
