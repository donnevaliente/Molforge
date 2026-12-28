"""Compare NPT densities of two non-bonded setups, with block-averaged standard errors.

  python scripts/compare_density.py --a <proj> [<proj> ...] --b <proj> [<proj> ...] [--label-a Switched --label-b Auto]
                                    [--drop-ps 50] [--out docs/phase1_5_density.json]

Each project is one replica (a finished ``scripts/acceptance_density.py`` run). Per replica, the
first ``--drop-ps`` of the NPT stage are discarded; the remaining density series is block-averaged
over a scan of block lengths (Flyvbjerg-Petersen), and the standard error taken is the largest over
block lengths that still leave >= 5 blocks (conservative plateau estimate). With several replicas
per setup, the setup mean is the replica mean and its error the larger of (a) the standard error of
the replica means and (b) the propagated per-replica block errors.

The comparison reports Delta = b - a, sigma_Delta = sqrt(se_a^2 + se_b^2) and whether |Delta| > 2 sigma.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

from molforge.core.home import isolate
from molforge.core.io.lammps_log import parse_log
from molforge.core.project import Project

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

EXP_298 = 0.7849   # g/cm3, ethanol 298.15 K (CRC Handbook)
BLOCKS_PS = (1, 2, 5, 10, 15, 20, 25, 30)


def replica(root: Path, drop_ps: float) -> dict:
    proj = Project(root)
    row = next(j for j in proj.jobs() if j["status"] == "completed")
    lp = parse_log(proj.job_dir(row) / "log.lammps")
    npt = lp.blocks[-1]
    t = npt.column("Time") / 1000.0
    rho = npt.column("Density")
    keep = t >= t[0] + drop_ps
    t, rho = t[keep], rho[keep]
    scan = {}
    for b in BLOCKS_PS:
        nb = int((t[-1] - t[0] + 1e-9) // b)
        if nb < 2:
            continue
        means = [rho[(t >= t[0] + k * b) & (t < t[0] + (k + 1) * b)].mean() for k in range(nb)]
        scan[b] = {"n_blocks": nb, "se": float(np.std(means, ddof=1) / math.sqrt(nb))}
    eligible = [v["se"] for v in scan.values() if v["n_blocks"] >= 5]
    prov = json.loads(row["provenance"]).get("nonbonded", {}) if row.get("provenance") else {}
    return {"project": root.name, "job": row["id"], "window_ps": [float(t[0]), float(t[-1])], "n_samples": int(len(rho)),
            "mean": float(rho.mean()), "se": float(max(eligible)), "block_scan": scan, "nonbonded": prov}


def setup(roots: list[Path], drop_ps: float) -> dict:
    reps = [replica(r, drop_ps) for r in roots]
    means = np.array([r["mean"] for r in reps])
    se_prop = math.sqrt(sum(r["se"] ** 2 for r in reps)) / len(reps)
    se_rep = float(np.std(means, ddof=1) / math.sqrt(len(reps))) if len(reps) > 1 else 0.0
    return {"replicas": reps, "mean": float(means.mean()), "se": max(se_prop, se_rep), "se_propagated": se_prop,
            "se_between_replicas": se_rep if len(reps) > 1 else None}


def main() -> int:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", nargs="+", type=Path, required=True)
    ap.add_argument("--b", nargs="+", type=Path, required=True)
    ap.add_argument("--label-a", default="Switched")
    ap.add_argument("--label-b", default="Auto")
    ap.add_argument("--drop-ps", type=float, default=50.0)
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    A, B = setup(a.a, a.drop_ps), setup(a.b, a.drop_ps)
    d = B["mean"] - A["mean"]
    sd = math.hypot(A["se"], B["se"])
    res = {"drop_ps": a.drop_ps, "experiment_298K": EXP_298, a.label_a: A, a.label_b: B,
           "delta": d, "sigma_delta": sd, "z": d / sd if sd else float("inf"), "beyond_2sigma": abs(d) > 2 * sd}
    for lab, s in ((a.label_a, A), (a.label_b, B)):
        print(f"{lab:<10} rho = {s['mean']:.4f} +/- {s['se']:.4f} g/cm3 ({len(s['replicas'])} replica(s)); "
              f"vs experiment {100 * (s['mean'] - EXP_298) / EXP_298:+.2f} %")
    print(f"Delta ({a.label_b} - {a.label_a}) = {d:+.4f} +/- {sd:.4f} g/cm3, z = {res['z']:.2f}: "
          + ("beyond 2 sigma" if res["beyond_2sigma"] else "NOT beyond 2 sigma"))
    if a.out:
        a.out.write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
