"""Usage: python scripts/stress_relaxation_bundle.py PROJECT CLUSTER [--hold-ns 2] [--T 450] [--strain 0.10]
                                                 [--prob 0.01] [--cores 8] [--partition single] [--replicas 3]

The stress-relaxation comparison of the DGEBA + 4-aminophenyl disulfide vitrimer (user decision 2026-11-20):
fix bond/react exchange on against exchange off, 3 replicas, each replica its own network, with RESP charges and
the terms fitted to ORCA scans (PROJECT/structures/fits/*.json, scripts/fit_disulfide_terms.py). Exported as job
bundles for the cluster profile CLUSTER; nothing runs here and no connection is made. Prints the SU estimate.

Each replica is one job (exchange.stress_relaxation_job): cure (fix bond/react, 64 DGEBA + 32 AFD, target 0.85),
200 ps NPT at T, then from the same strained network (volume-conserving step strain along x) NVT with exchange off
and NVT with exchange on.
"""
# molforge-home: yours. makes a real bundle for your account: reads your cluster profile (--cluster). Run it yourself; tests, examples and
# documentation scripts never do (core.home).
import argparse
import json
from pathlib import Path

from molforge.core.project import Project
from molforge.core.react import bondreact as br
from molforge.core.react import crosslink as cl
from molforge.core.react import exchange as xc
from molforge.core.react import recipes as rc
from molforge.core.remote import bundle as rb
from molforge.core.remote.profile import ClusterProfile
from molforge.core.remote.scheduler import Resources

AMINE_MODEL = "CSSc1ccc(N)cc1"
EPOXY_MODEL = "C1OC1COc1ccccc1"
# Speed for the SU estimate: the benchmark's measured 8-core CPU speed (diethylamine, 8000 atoms: 15.2 ns/day,
# docs/benchmark.md round 2) scaled to this box's atom count; fix bond/react at Nevery 10 measured locally at about
# 1.75 times the cost of plain MD (docs/phase3a.md section 4). An estimate, labelled as one.
REF_ATOMS, REF_NS_DAY, BR_COST = 8000, 15.2, 1.75

ap = argparse.ArgumentParser()
ap.add_argument("project")
ap.add_argument("cluster")
ap.add_argument("--hold-ns", type=float, default=2.0)
ap.add_argument("--T", type=float, default=450.0)
ap.add_argument("--strain", type=float, default=0.10)
ap.add_argument("--prob", type=float, default=0.01)
ap.add_argument("--cores", type=int, default=8)
ap.add_argument("--partition", default="single")
ap.add_argument("--replicas", type=int, default=3)
ap.add_argument("--cure-ps", type=float, default=400.0)
a = ap.parse_args()
proj = Project.create(Path(a.project), "vitrimer")
fits = [json.loads(f.read_text()) for f in sorted(proj.path("structures", "fits").glob("*.json"))]
if not fits:
    raise SystemExit("no fitted terms in structures/fits: run scripts/fit_disulfide_terms.py first")
recipe = rc.epoxy_disulfide(amine_model=AMINE_MODEL, epoxy_model=EPOXY_MODEL)
prep = rc.prepare(recipe, "resp", proj.path(".molforge", "cache", "react"), print,
                  cache=proj.path("structures", "react_models"), fits=fits)
print("fitted terms in the type set:", prep.ff.fitted_terms)
counts = {"epoxy": 64, "amine": 32}
hold = int(a.hold_ns * 1e6)
n_atoms = sum(prep.mol[n].n_atoms * c for n, c in counts.items())
ns_day = REF_NS_DAY * REF_ATOMS / n_atoms * a.cores / 8
hours = 24 * ((a.cure_ps / 1000) * BR_COST + 0.2 + a.hold_ns + a.hold_ns * BR_COST) / ns_day
su = hours * a.cores
walltime = int(max(60, round(hours * 2.5 * 60)))
prof = ClusterProfile.load(a.cluster)
res = Resources(partition=a.partition, nodes=1, ntasks=a.cores, cpus_per_task=1, gpus=0, walltime_min=walltime)
seeds = [7177 + k for k in range(a.replicas)]
gid = proj.create_group("stress_relaxation", "stress_relaxation", seeds)
out = []
for k in range(a.replicas):
    cs = cl.CureSettings(T=500.0, target=0.85, max_steps=int(a.cure_ps * 1000), equil_steps=5000, seed=4928459 + k,
                         accel="cpu", threads=1)
    xs = xc.ExchangeSettings(T=a.T, prob=a.prob, seed=seeds[k], thermo_every=1000)
    stage = proj.path(".molforge", "cache", "stress_relaxation", f"r{k + 1}")
    files = xc.stress_relaxation_job(prep, counts, 1.0, stage, cs, br.BondReactSettings(), xs, a.strain, hold,
                                     200_000, pack_seed=1001 + k)
    b = rb.export(proj, files, prof, res, "stress_relaxation", log=print, group_id=gid, replica=k + 1, seed=seeds[k])
    out.append(b)
    print(f"replica {k + 1}: {b.folder}")
summary = {"group": gid, "bundles": [str(b.folder) for b in out], "atoms": n_atoms, "T": a.T, "strain": a.strain,
           "hold_ns": a.hold_ns, "prob": a.prob, "rate_kind": xc.RATE_LABEL, "fitted_terms": prep.ff.fitted_terms,
           "estimate": {"ns_per_day": round(ns_day, 1), "hours_per_replica": round(hours, 1),
                        "SU_per_replica": round(su), "SU_total": round(su * a.replicas), "walltime_min": walltime,
                        "basis": f"{REF_NS_DAY} ns/day for {REF_ATOMS} atoms on 8 CPU cores (benchmark), scaled by "
                                 f"atom count; fix bond/react x{BR_COST}; 1 SU per core hour"}}
proj.path("system", "stress_relaxation").mkdir(parents=True, exist_ok=True)
(proj.path("system", "stress_relaxation") / f"{gid}.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
print(json.dumps(summary["estimate"], indent=1))
