"""Usage: python scripts/disulfide_encounters.py FOLDER  (after the encounters stage of disulfide_network.py)

Disulfide encounters in a network trajectory with exchange off: per frame, the S-S bond pairs eligible under
the one-pair criterion (any cross S...S within 4.12 A; Singh et al.) and under the four-centre criterion (both
new pairs within 4.12 A; MolForge's constraint)."""
import json
import sys
from pathlib import Path

import numpy as np

from molforge.core.home import isolate
from molforge.core.io.cjson import read_cjson
from molforge.core.io.lammps_dump import DumpReader

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

root = Path(sys.argv[1])
net = read_cjson(root / "network.cjson")
S = set(np.flatnonzero(net.atoms["element"] == 16).tolist())
ss = [(int(i), int(j)) for i, j in net.topology["bonds"]["atoms"] if int(i) in S and int(j) in S]
rd = DumpReader(root / "encounters" / "dump.exchange.lammpstrj")
cut, rmin = 4.12, 2.5
one, four, closest = [], [], []
ever_one, ever_four = set(), set()
for k in range(len(rd)):
    fr = rd.frame(k)
    order = np.argsort(fr.data["id"].astype(int))
    x = fr.positions(unwrap=False)[order]
    L = np.asarray(fr.box_lengths() if hasattr(fr, "box_lengths") else fr.box, float)
    L = L if L.ndim == 1 else L[:, 1] - L[:, 0]

    def d(a, b):
        v = x[b] - x[a]
        v -= L * np.round(v / L)
        return float(np.linalg.norm(v))

    n1 = n4 = 0
    cmin = np.inf
    for p, (a1, a2) in enumerate(ss):
        for q in range(p + 1, len(ss)):
            b1, b2 = ss[q]
            dd = {(a1, b1): d(a1, b1), (a2, b2): d(a2, b2), (a1, b2): d(a1, b2), (a2, b1): d(a2, b1)}
            cmin = min(cmin, min(dd.values()))
            if any(rmin < v < cut for v in dd.values()):
                n1 += 1
                ever_one.add((p, q))
            if (dd[(a1, b1)] < cut and dd[(a2, b2)] < cut) or (dd[(a1, b2)] < cut and dd[(a2, b1)] < cut):
                n4 += 1
                ever_four.add((p, q))
    one.append(n1)
    four.append(n4)
    closest.append(cmin)
res = {"frames": len(rd), "disulfides": len(ss), "pairs": len(ss) * (len(ss) - 1) // 2,
       "mean_eligible_one_pair": float(np.mean(one)), "mean_eligible_four_centre": float(np.mean(four)),
       "frames_with_any_one_pair": int(np.sum(np.array(one) > 0)),
       "frames_with_any_four_centre": int(np.sum(np.array(four) > 0)),
       "distinct_pairs_ever_one_pair": len(ever_one), "distinct_pairs_ever_four_centre": len(ever_four),
       "closest_min": float(np.min(closest)), "closest_median": float(np.median(closest))}
print(json.dumps(res, indent=1))
(root / "encounters.json").write_text(json.dumps(res, indent=1))
