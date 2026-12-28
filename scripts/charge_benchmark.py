"""The charge benchmark (molforge/core/benchmark.py): prepare the molecules, export the job array, analyse.

    python scripts/charge_benchmark.py PROJECT prepare [--only KEY ...]      GAFF2 + RESP for each liquid (local)
    python scripts/charge_benchmark.py PROJECT gas                       every gas-phase run, here (CPU)
    python scripts/charge_benchmark.py PROJECT pilot --cluster ALIAS     one replica per liquid, short runs: A100 speed
    python scripts/charge_benchmark.py PROJECT bundle --cluster ALIAS [--hours H] [--max-parallel N]
    python scripts/charge_benchmark.py PROJECT analyse JOB_ID                after copying results/<job id>/ back

``--ff oplsaa`` (ADR-0022 step 2): the same benchmark with OPLS-AA typed by foyer and its atom-type charges; molecules in
structures/benchmark_oplsaa/, local gas runs in results/gas_local_oplsaa/. A liquid foyer cannot type is left out.
"""
# molforge-home: yours. its export modes make real bundles for your account: read your cluster profile (--cluster). Run it yourself; tests, examples and
# documentation scripts never do (core.home).
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

from molforge.core import benchmark as bm
from molforge.core import workflow as wf
from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.io.cjson import read_cjson, write_cjson
from molforge.core.project import Project

# Analog (parmchk2 penalty 1-50) terms accepted here, each named with its reason; the penalty policy makes
# them opt-in, so they are listed in the report and labelled in the parameter file.
ANALOGS_ACCEPTED = {
    "ethyl_acetate": "improper c3-o-c-os has no direct GAFF2 term; parmchk2 gives the general carbonyl improper "
                     "X-X-c-o (penalty 24.5), the form GAFF uses for carbonyl impropers",
}


# Torsions that parmchk2 can only estimate badly are fitted to an ORCA scan (molforge.core.ff.torsion_fit) instead:
# (dihedral type, how to scan it, Fourier multiplicities). User decision 2026-11-18 for the benchmark imine: the
# penalty 551 and 160 estimates are not accepted.
TORSION_FITS = {
    "benzophenone_imine": [
        ("ca-ca-ce-n2", "full", (2, 4)),        # phenyl twist: 0..180 deg; the two ortho carbons cancel odd terms
        ("ca-ce-n2-hn", "around", (2,)),        # the C=N bond: +-40 deg around planarity (no pi breaking)
    ],
}
ANALOGS_ACCEPTED["benzophenone_imine"] = ("only to build the topology: the two penalty > 50 torsions are then "
                                          "replaced by fits to ORCA scans; the impropers ca-ca-ce-n2 (penalty 37.0) "
                                          "and ca-ca-ca-ce (21.9) stay estimated, labelled")


def _scan_spec(s, label, how, folds):
    from molforge.core.ff import torsion_fit as tf
    inst = tf.instances(s, label)
    if not inst:
        raise SystemExit(f"{s.name} has no dihedral of type {label}")
    q = inst[0]
    if how == "full":
        angles = [float(a) for a in range(0, 181, 15)]
    else:
        phi = tf.dihedral(s.positions, *q)
        centre = 180.0 if abs(abs(phi) - 180.0) < 90 else 0.0
        angles = [centre + d for d in range(-40, 41, 10)]
    return tf.ScanSpec(label, q, angles, folds)


def fit_torsions(proj: Project, key: str, s, nprocs: int = 6) -> None:
    from molforge.core.ff import torsion_fit as tf
    for label, how, folds in TORSION_FITS.get(key, []):
        spec = _scan_spec(s, label, how, folds)
        res = tf.fit_torsion(s, spec, proj.path(".molforge", "cache", "torsion_fit", key, label), nprocs=nprocs,
                             log=lambda m: print(f"  [{key}] {m}", flush=True))
        tf.apply_fit(s, res)
        print(f"  [{key}] {label}: fitted {res.terms} (K kcal/mol, n, delta); RMSE {res.rmse:.2f}, max error "
              f"{res.max_error:.2f} kcal/mol", flush=True)


def _folder(ff: str) -> tuple[str, ...]:
    return ("structures", "benchmark") if ff == "gaff2" else ("structures", f"benchmark_{ff}")


def _gas(ff: str) -> str:
    return "gas_local" if ff == "gaff2" else f"gas_local_{ff}"


def prepare_opls(proj: Project, only: list[str] | None) -> None:
    """OPLS-AA through foyer, its atom-type charges; a liquid foyer cannot type is reported and left out."""
    folder = proj.path(*_folder("oplsaa"))
    folder.mkdir(parents=True, exist_ok=True)
    for key, liq in bm.EXPERIMENT.items():
        if only and key not in only:
            continue
        f = folder / f"{key}.cjson"
        if f.exists():
            print(f"{key}: cached", flush=True)
            continue
        s = from_smiles(liq.smiles, key)
        res = wf.parametrize(s, "opls", version="oplsaa", log=lambda m, k=key: print(f"  [{k}] {m}", flush=True),
                             workdir=proj.path(".molforge", "cache", "benchmark_oplsaa", key))
        errors = [str(i) for i in res.issues if i.severity == "error"]
        if errors:
            print(f"{key}: not typed by OPLS-AA (foyer), left out: {errors[0]}", flush=True)
            continue
        s.meta["benchmark"] = {"typing": {"notes": [str(i) for i in res.issues]}}
        write_cjson(s, f)
        print(f"{key}: typed; {[str(i) for i in res.issues]}", flush=True)


def prepare(proj: Project, only: list[str] | None) -> None:
    folder = proj.path("structures", "benchmark")
    folder.mkdir(parents=True, exist_ok=True)
    for key, liq in bm.EXPERIMENT.items():
        if only and key not in only:
            continue
        f = folder / f"{key}.cjson"
        if f.exists():
            print(f"{key}: cached", flush=True)
            continue
        t0 = time.time()
        s = from_smiles(liq.smiles, key)
        res = wf.parametrize(s, "resp", allow_analogs=key in ANALOGS_ACCEPTED,
                             log=lambda m, k=key: print(f"  [{k}] {m}", flush=True),
                             workdir=proj.path(".molforge", "cache", "benchmark", key))
        if key in TORSION_FITS:
            fit_torsions(proj, key, s)
            fitted = set(s.meta.get("torsion_fits", {}))
            res.refit_terms = [t for t in res.refit_terms if not (t.startswith("dihedral ") and t.split(" ", 1)[-1] in fitted)]
            res.analog_terms = [t for t in res.analog_terms if not (t.startswith("dihedral ") and t.split(" ", 1)[-1] in fitted)]
        errors = [str(i) for i in res.issues if i.severity == "error"
                  and not any(lab in i.message for lab in s.meta.get("torsion_fits", {}))]
        if errors:
            raise SystemExit(f"{key}: typing errors {errors}")
        s.meta["benchmark"] = {"typing": {"analog_terms": res.analog_terms, "refit_terms": res.refit_terms,
                                          "equivalent_terms": res.equivalent_terms,
                                          "analogs_accepted_because": ANALOGS_ACCEPTED.get(key),
                                          "torsions_fitted": sorted(s.meta.get("torsion_fits", {}))},
                               "seconds": time.time() - t0}
        write_cjson(s, f)
        print(f"{key}: done in {time.time() - t0:.0f} s; analog terms {res.analog_terms}", flush=True)


def _projection(proj: Project, job: str, liquids: list[str], res) -> tuple[str | None, float | None]:
    """SUs from an earlier run of the same liquids on the same cores (wall time x cores of each task, from its logs):
    the boxes have the same molecules and atoms, so only the equilibration length differs."""
    import re
    folder = proj.path("results", job)
    if not folder.is_dir():
        return None, None
    hours, per = 0.0, {}
    for d in sorted(folder.glob("t[0-9][0-9]")):
        liq = json.loads((d / "task.json").read_text(encoding="utf-8"))["liquid"]
        if liq not in liquids:
            continue
        m = re.search(r"Total wall time: (\d+):(\d+):(\d+)", (d / "log.lammps").read_text(errors="replace"))
        if m:
            h = int(m.group(1)) + int(m.group(2)) / 60 + int(m.group(3)) / 3600
            hours += h
            per[liq] = per.get(liq, 0.0) + h
    cores = res.ntasks * res.cpus_per_task
    su = round(hours * cores, 1)
    text = (f"{su:,.1f} SUs: what the same {len(per)} liquids x 3 replicas took in job {job} on {cores} cores "
            f"({hours:.1f} h of LAMMPS wall time); the equilibration length varies between runs (that job was "
            "projected at 461-767 SUs for them)")
    return text, su


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("project", type=Path)
    ap.add_argument("step", choices=["prepare", "gas", "pilot", "speed", "bundle", "analyse"])
    ap.add_argument("--su-per-gpu-hour", type=float, default=64.0,
                    help="the cluster's charge (job 900001: 10.67 SUs estimated for 1 GPU x 10 min)")
    ap.add_argument("job", nargs="?")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--round", type=int, default=1, help="speed: 1 (first tests) or 2 (threads and CPU cores)")
    ap.add_argument("--cluster")
    ap.add_argument("--partition", default=None, help="default: gpu, or single with --cpu-cores")
    ap.add_argument("--cpu-cores", type=int, default=None,
                    help="bundle: run each liquid on this many CPU cores (no GPU); the benchmark uses 8")
    ap.add_argument("--hours", type=float, default=8.0)
    ap.add_argument("--max-parallel", type=int, default=None)
    ap.add_argument("--account", default=None,
                    help="bundle: the allocation the job script names (every bundle names one, user 2026-11-22)")
    ap.add_argument("--projection-from", default="20261118-205314-b31ae0",
                    help="bundle: the earlier benchmark job whose measured wall times project this one's SUs")
    ap.add_argument("--ff", default="gaff2", choices=["gaff2", "oplsaa"],
                    help="force field: GAFF2 + RESP (the benchmark of 2026-11-18) or OPLS-AA via foyer (ADR-0022)")
    a = ap.parse_args()
    proj = Project.create(a.project) if not (a.project / ".molforge").exists() else Project.open(a.project)
    if a.step == "prepare":
        (prepare_opls if a.ff == "oplsaa" else prepare)(proj, a.only)
    elif a.step == "gas":                                   # every gas-phase run, on this computer
        mols = {k: read_cjson(proj.path(*_folder(a.ff), f"{k}.cjson")) for k in bm.EXPERIMENT
                if proj.path(*_folder(a.ff), f"{k}.cjson").exists()}
        bm.run_gas_local(mols, proj.path("results", _gas(a.ff)), log=print)
    elif a.step == "speed":                                 # speed tests for the budget options, from a pilot
        from molforge.core.remote.profile import ClusterProfile
        if not a.account:
            raise SystemExit("speed: name the allocation with --account (every bundle names one)")
        b = bm.export_speed_bundle(proj, proj.path("results", a.job), ClusterProfile.load(a.cluster), a.account,
                                   log=print, round_=a.round)
        print(f"speed-test bundle {b.job.id}: {b.folder}")
    elif a.step in ("bundle", "pilot"):
        from molforge.core.remote.profile import ClusterProfile
        from molforge.core.remote.scheduler import Resources
        mols = {k: read_cjson(proj.path(*_folder(a.ff), f"{k}.cjson")) for k in bm.EXPERIMENT
                if proj.path(*_folder(a.ff), f"{k}.cjson").exists()}
        if a.only:                                          # e.g. the imine as its own bundle
            mols = {k: v for k, v in mols.items() if k in a.only}
        missing = [k for k in bm.EXPERIMENT if k not in mols and not a.only]
        if missing:
            print(f"not in this bundle (no force field yet): {', '.join(missing)}")
        pilot = a.step == "pilot"
        wall = 30 if pilot else int(a.hours * 60)
        if not a.account:
            raise SystemExit(f"{a.step}: name the allocation with --account (every bundle names one)")
        if a.cpu_cores:
            res = Resources(partition=a.partition or "single", nodes=1, ntasks=a.cpu_cores, cpus_per_task=1, gpus=0,
                            walltime_min=wall, account=a.account or "")
        else:
            res = Resources(partition=a.partition or "gpu", nodes=1, ntasks=1, cpus_per_task=1, gpus=1,
                            walltime_min=wall)
        est, su = (None, None) if pilot else _projection(proj, a.projection_from, list(mols), res)
        if est:
            print(est)
        with bm.lengths(**(bm.PILOT if pilot else {})):
            b = bm.export_bundle(proj, mols, ClusterProfile.load(a.cluster), res, max_parallel=a.max_parallel,
                                 replicas=1 if pilot else bm.REPLICAS, log=print, liquids=list(mols), estimate=est,
                                 su=su)
        if pilot:
            (b.folder / "PILOT.txt").write_text("Timing pilot: one replica per liquid, about 100 ps each. It measures the "
                                                "A100 speed for every box and checks every input on the cluster.\n",
                                                encoding="utf-8")
        print(f"{'pilot ' if pilot else ''}bundle {b.job.id}: {b.folder}")
    else:
        folder = proj.path("results", a.job)
        if (folder / "PILOT.txt").exists():
            print("pilot: measured speed and the projected cost of the full protocol (3 replicas)")
            for d in sorted(folder.glob("t[0-9][0-9]")):
                task = json.loads((d / "task.json").read_text(encoding="utf-8"))
                perf = bm.performance(d)
                proj_ = bm.cost_projection(perf, bm.REPLICAS, a.su_per_gpu_hour)
                print(f"{task['liquid']:20s} liquid {perf.get('liquid')} ns/day, gas {perf.get('gas')} ns/day -> "
                      f"{proj_.get('hours_per_task')} h per task, {proj_.get('su_all_replicas')} SUs for 3 replicas")
        rep = bm.summarise(folder, proj.path("results", _gas(a.ff)))
        out = proj.path("results", a.job, "benchmark.json")
        out.write_text(json.dumps(rep, indent=1, default=str), encoding="utf-8")
        for key, row in rep["liquids"].items():
            d, h = row.get("density", {}), row.get("dhvap", {})
            print(f"{row['name']:20s} rho {d.get('mean', float('nan')):.4f} +- {d.get('se', float('nan')):.4f} "
                  f"(exp {row['rho_exp']:.4f}, {d.get('deviation_percent', float('nan')):+.2f} %)  dHvap "
                  f"{h.get('mean', float('nan')):.2f} +- {h.get('se', float('nan')):.2f} kJ/mol (exp {row['dhvap_exp']}, "
                  f"{h.get('deviation_percent', float('nan')):+.1f} %)  {row['problems'] or ''}"
                  + (f"  replica(s) {row['not_settled_replicas']} reached the {bm.EQUIL_MAX_NS:g} ns cap unsettled"
                     if row.get('not_settled_replicas') else ""))
        print(f"wrote {out}")


if __name__ == "__main__":
    main()
