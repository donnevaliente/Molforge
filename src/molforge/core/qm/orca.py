"""Export to QM (Phase 5.3): an ORCA job for any structure, run here or as a cluster job bundle, and read back.

``QMJob`` holds what to compute (a single point, a gradient, an optimisation, frequencies, a relaxed scan, a NEB-TS
search), at which level, with what charge, multiplicity and resources. ``orca_input`` writes the ORCA input;
``run_here`` runs it with this PC's ORCA; ``export_bundle`` writes a job bundle that names its allocation and its SU
projection (MolForge never connects to the cluster); ``import_bundle`` and ``import_file`` read results back
(``result.read``: ORCA or Gaussian) into ``<project>/qm/<id>.json``.

The levels offered are the ones this project already uses, each with where it comes from; any ORCA keyword line can
be given instead.
"""
from __future__ import annotations

import datetime as _dt
import json
import re
import shutil
from dataclasses import asdict, dataclass, field
from pathlib import Path, PurePosixPath

import numpy as np

from .result import QMResult, read, read_orca

LEVELS = {
    "hf": ("HF/6-31G*", "HF 6-31G* TightSCF", "the RESP level (MolForge's charges)"),
    "b3lyp": ("B3LYP-D3(BJ)/def2-TZVP", "B3LYP D3BJ def2-TZVP TightSCF", "the level of the Phase 3c torsion fits"),
    "wb97x": ("ωB97X-D3/def2-TZVP", "wB97X-D3 def2-TZVP TightSCF",
              "the level of the Si/B barriers and of the reaction fine-tune's training data"),
    "r2scan": ("r2SCAN-3c", "r2SCAN-3c TightSCF", "a fast composite method (Grimme et al. 2021)"),
    "xtb": ("GFN2-xTB", "XTB2", "semi-empirical, through ORCA (needs xtb, which MolForge installs)"),
}
KINDS = {
    "sp": ("Single point", ""),
    "engrad": ("Energy and gradient", "EnGrad"),
    "opt": ("Optimisation", "Opt"),
    "freq": ("Frequencies", "Freq"),
    "optfreq": ("Optimisation and frequencies", "Opt Freq"),
    "scan": ("Relaxed scan", "Opt"),
    "nebts": ("Transition state (NEB-TS)", "NEB-TS Freq"),
}


class QMJobError(ValueError):
    pass


@dataclass
class QMJob:
    kind: str = "sp"
    level: str = "hf"                         # a key of LEVELS, or "" with ``keywords``
    keywords: str = ""                        # ORCA's keyword line instead of a level (e.g. "PBE0 D4 def2-SVP")
    charge: int = 0
    multiplicity: int = 1
    nprocs: int = 4
    maxcore_mb: int = 2000                    # memory per core
    population: bool = True                   # CHELPG and Hirshfeld charges besides Mulliken and Löwdin
    scan: dict | None = None                  # {"atoms": [i, j(, k(, l))] 0-based, "start": Å|°, "end": ..., "points": n}
    product: list | None = None               # NEB-TS: the product geometry (Å), same atom order

    def level_keywords(self) -> str:
        if self.keywords.strip():
            return self.keywords.strip()
        if self.level not in LEVELS:
            raise QMJobError(f"no level {self.level!r}; one of {', '.join(LEVELS)}, or give keywords")
        return LEVELS[self.level][1]

    def describe(self) -> str:
        lvl = LEVELS[self.level][0] if not self.keywords.strip() and self.level in LEVELS else self.keywords.strip()
        return f"{KINDS[self.kind][0]} at {lvl}, charge {self.charge:+d}, multiplicity {self.multiplicity}"

    def check(self, n_atoms: int) -> None:
        if self.kind not in KINDS:
            raise QMJobError(f"no job kind {self.kind!r}; one of {', '.join(KINDS)}")
        if self.multiplicity < 1:
            raise QMJobError("the multiplicity is 1 or more")
        if self.kind == "scan":
            sc = self.scan or {}
            if len(sc.get("atoms", [])) not in (2, 3, 4) or int(sc.get("points", 0)) < 2:
                raise QMJobError("a relaxed scan needs 2, 3 or 4 atoms (a distance, an angle or a dihedral) and at "
                                 "least 2 points")
            if any(not 0 <= int(a) < n_atoms for a in sc["atoms"]):
                raise QMJobError("a scan atom is not in the structure")
        if self.kind == "nebts" and (self.product is None or np.shape(self.product) != (n_atoms, 3)):
            raise QMJobError("NEB-TS needs the product geometry, with the same atoms in the same order")


def electrons(elements, charge: int) -> int:
    return int(np.sum(elements)) - int(charge)


def default_multiplicity(elements, charge: int) -> int:
    return 1 if electrons(elements, charge) % 2 == 0 else 2


def _ascii(text: str) -> str:
    """ORCA reads plain ASCII: the comment lines are transliterated (ωB97X → wB97X), anything else becomes '?'."""
    return text.replace("ω", "w").replace("Ω", "W").encode("ascii", "replace").decode("ascii")


def orca_input(job: QMJob, symbols, xyz, title: str = "") -> str:
    """The ORCA input of ``job`` for the structure (``symbols``, ``xyz`` in Å)."""
    job.check(len(symbols))
    kw = " ".join(x for x in (job.level_keywords(), KINDS[job.kind][1],
                              "CHELPG Hirshfeld" if job.population and job.level != "xtb" else "") if x)
    lines = [_ascii(f"# MolForge QM job{': ' + title if title else ''}"), _ascii(f"# {job.describe()}"), f"! {kw}",
             f"%pal nprocs {max(1, int(job.nprocs))} end", f"%maxcore {int(job.maxcore_mb)}"]
    if job.kind == "scan":
        sc = job.scan
        what = "BAD"[len(sc["atoms"]) - 2]
        lines += ["%geom Scan",
                  f"  {what} {' '.join(str(int(a)) for a in sc['atoms'])} = {float(sc['start']):.4f}, "
                  f"{float(sc['end']):.4f}, {int(sc['points'])}",
                  "end end"]
    if job.kind == "nebts":
        lines += ['%neb NEB_End_XYZFile "product.xyz" end']
    lines.append(f"* xyz {int(job.charge)} {int(job.multiplicity)}")
    lines += [f"{s:2s} {x:16.10f} {y:16.10f} {z:16.10f}" for s, (x, y, z) in zip(symbols, np.asarray(xyz), strict=True)]
    lines += ["*", ""]
    return "\n".join(lines)


def _write_inputs(folder: Path, job: QMJob, symbols, xyz, title: str) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "job.inp").write_text(orca_input(job, symbols, xyz, title), encoding="ascii", newline="\n")
    if job.kind == "nebts":
        body = "".join(f"{s:2s} {x:16.10f} {y:16.10f} {z:16.10f}\n" for s, (x, y, z) in
                       zip(symbols, np.asarray(job.product), strict=True))
        (folder / "product.xyz").write_text(f"{len(symbols)}\nproduct\n{body}", encoding="ascii", newline="\n")


def run_here(job: QMJob, symbols, xyz, workdir: Path, title: str = "", timeout: float = 24 * 3600) -> QMResult:
    """Run ``job`` with this PC's ORCA in ``workdir``; the result read back from its output."""
    from ..react.barriers import orca as run_orca
    wd = Path(workdir)
    _write_inputs(wd, job, symbols, xyz, title)
    run_orca((wd / "job.inp").read_text(encoding="ascii"), wd, "job", timeout=timeout)
    return read_orca(wd / "job.out")


# --------------------------------------------------------------------------- job bundles
JOB = """#!/bin/bash
# MolForge QM job: {title}
# {what}. MolForge reads job.out back (Import QM Result, or molforge qm import).
{header}
cd "${{{submit_dir}:-$PWD}}"
if ! type module >/dev/null 2>&1; then
    [ -r /etc/profile ] && . /etc/profile
fi
{setup}
fail() {{ echo "$2" | tee qm_error.txt; echo "$1" > .molforge_exit; exit "$1"; }}
ORCA=$(command -v orca)
[ -n "$ORCA" ] || fail 127 "orca is not on PATH after the set-up lines of this script"
if [ {nprocs} -gt 1 ] && ! command -v mpirun >/dev/null 2>&1; then
    fail 127 "ORCA runs on {nprocs} cores through OpenMPI, but mpirun is not on PATH"
fi
echo running > .molforge_status
start=$(date +%s)
"$ORCA" job.inp > job.out 2>&1        # ORCA must be called with its full path to run in parallel
rc=$?
grep -q "ORCA TERMINATED NORMALLY" job.out || {{ [ "$rc" -eq 0 ] && rc=1; }}
echo $(( $(date +%s) - start )) > .molforge_elapsed
echo "$rc" > .molforge_exit
if [ "$rc" -eq 0 ]; then echo completed > .molforge_status; else echo "failed: see job.out" > .molforge_status; fi
exit $rc
"""


def export_bundle(project, job: QMJob, symbols, xyz, name: str, profile, res, origin: dict | None = None,
                  log=None) -> dict:
    """The job bundle for ``job`` in ``<project>/bundles/qmx-<name>-<stamp>/``. ``res.account`` is required (every
    bundle names its allocation); the SU projection is the request's upper bound (cores × wall time), as nothing
    better is known for an arbitrary QM job."""
    from ..ff.qmbundle import _header, setup_lines
    from ..remote import allocations
    from ..remote import bundle as rb
    from ..remote.scheduler import backend
    from ..remote.scheduler import names as scheduler_names
    say = log or (lambda m: None)
    job.check(len(symbols))
    if not res.account:
        raise QMJobError("name the allocation this QM job is charged to")
    if profile.scheduler not in scheduler_names():
        raise QMJobError(f"profile {profile.alias} has no scheduler MolForge knows ({profile.scheduler!r})")
    if not profile.qm_setup:
        raise QMJobError(f"profile {profile.alias} does not say how to find ORCA on the cluster: add the set-up "
                         "line(s) in the cluster form (for example \"module load orca\")")
    if not profile.workdir:
        raise QMJobError(f"profile {profile.alias} has no remote work directory; set it in the cluster form")
    job.nprocs = int(res.ntasks)
    slug = re.sub(r"[^A-Za-z0-9_.-]", "_", name or "structure")[:40]
    bid = f"qmx-{slug}-" + _dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    root = project.root.resolve()
    folder = root / "bundles" / bid
    _write_inputs(folder, job, symbols, xyz, name)
    (root / "results").mkdir(exist_ok=True)
    be = backend(profile.scheduler)
    header, submit_dir = _header(profile, res, bid[:64])
    (folder / be.script_name).write_text(
        JOB.format(title=name, what=job.describe(), header=header, submit_dir=submit_dir,
                   setup="\n".join(setup_lines(profile.qm_setup)), nprocs=res.ntasks),
        encoding="utf-8", newline="\n")
    lines, queue = be.bundle_submit()
    (folder / "submit.sh").write_text(rb.SUBMIT_SH.format(submit_lines=lines, queue_cmd=queue,
                                                          submit_exe=be.submit_exe).replace("log.lammps", "job.out"),
                                      encoding="utf-8", newline="\n")
    hours = res.walltime_min / 60.0
    cap = profile.su(hours, res.ntasks)
    est = (f"at most {cap:.1f} SU ({res.ntasks} cores for the {res.walltime_min}-min wall time at "
           f"{profile.su_per_core_hour:g} SU per core hour; a job that ends sooner costs less)")
    rdir = str(PurePosixPath(profile.workdir) / bid)
    plan = {"id": bid, "name": name, "job": asdict(job), "symbols": list(symbols),
            "xyz": np.asarray(xyz).tolist(), "origin": origin or {}, "cluster": profile.alias, "remote_dir": rdir,
            "account": res.account, "cores": res.ntasks, "walltime_min": res.walltime_min, "projected_su": cap,
            "created": _dt.datetime.now().isoformat(timespec="seconds")}
    (folder / "plan.json").write_text(json.dumps(plan, indent=1), encoding="utf-8")
    allocations.record(bid, res.account, cap, f"QM {job.kind} {name}")
    cmds = rb.commands(profile, bid, folder, root / "results", rdir)
    so, _co, target = rb.ssh_target(profile)
    cmds["tail"] = f'ssh {so} {target} "tail -n 20 {rdir}/job.out"'.replace("  ", " ")
    readme = f"""MolForge QM job bundle
======================

Structure: {name} ({len(symbols)} atoms){' — ' + origin['what'] if origin and origin.get('what') else ''}
Job:       {job.describe()}
ORCA line: ! {job.level_keywords()} {KINDS[job.kind][1]}
Request:   partition {res.partition or '(default)'}, {res.ntasks} cores, wall time {res.walltime_min} min
{rb.charge_lines(profile, res, est)}

MolForge does not connect to the cluster. Run these yourself:

1. Upload:    {cmds['mkdir']}
              {cmds['upload']}
2. Submit:    {cmds['submit']}
3. Watch:     {cmds['queue']}
              {cmds['tail']}
              finished when this prints a number (0 = success): {cmds['done']}
4. Copy back: {cmds['sync']}
5. In MolForge: File › Import QM Result…, or  molforge qm import "{root}" {bid}
"""
    (folder / "README.txt").write_text(readme, encoding="utf-8", newline="\r\n" if rb._win() else "\n")
    from .. import citations  # citations.bib: ORCA and the level, then ORCA's own lists
    citations.write_job(None, folder, f"the MolForge QM bundle {bid}", citations.of(
        ("orca5", f"{job.describe()} (this bundle)"), *citations.level_refs(job.level_keywords())))
    say(f"QM bundle {bid} written to {folder}; {est}")
    return {"id": bid, "folder": folder, "su": cap, "estimate": est, "commands": cmds}


def results_dir(project) -> Path:
    return project.path("qm")


def import_bundle(project, bid: str, source: Path | None = None, log=None) -> QMResult:
    """Read a finished bundle copied back into ``results/<id>/`` (or from ``source``); the result is saved as
    ``<project>/qm/<id>.json`` and the allocation's ledger gets the job's actual SUs."""
    from ..remote import allocations
    from ..remote.profile import ClusterProfile
    say = log or (lambda m: None)
    plan = json.loads((project.root / "bundles" / bid / "plan.json").read_text(encoding="utf-8"))
    dest = project.path("results", bid)
    if source is not None and Path(source).resolve() != dest.resolve():
        shutil.copytree(source, dest, dirs_exist_ok=True)
    if (dest / bid).is_dir() and not (dest / "job.out").exists():          # scp -r into an existing folder
        for f in (dest / bid).iterdir():
            shutil.move(str(f), dest / f.name)
    if not (dest / "job.out").exists():
        raise QMJobError(f"{dest} has no job.out: copy the job folder back first (README.txt step 4)")
    r = read_orca(dest / "job.out")
    el = dest / ".molforge_elapsed"
    if el.exists():
        try:
            prof = ClusterProfile.load(plan["cluster"])
            allocations.set_actual(bid, prof.su(float(el.read_text().split()[0]) / 3600.0, plan["cores"]))
        except Exception as e:                       # the ledger is a convenience; the result counts
            r.notes.append(f"actual SUs not recorded: {e}")
    if plan.get("origin"):
        r.notes.append(f"structure: {plan['origin'].get('what', plan['name'])}")
    r.save(results_dir(project) / f"{bid}.json")
    say(r.summary())
    return r


def import_file(project, path: Path, log=None) -> QMResult:
    """Read any ORCA output, Gaussian log or formatted checkpoint and keep it as ``<project>/qm/<stem>.json``."""
    r = read(path)
    if project is not None:
        r.save(results_dir(project) / f"{Path(path).name.split('.')[0]}.json")
    if log:
        log(r.summary())
    return r


@dataclass
class Prepared:
    """What an Export to QM dialog hands over: the structure, its name and where it came from."""
    symbols: list
    xyz: np.ndarray
    name: str
    elements: np.ndarray
    origin: dict = field(default_factory=dict)
