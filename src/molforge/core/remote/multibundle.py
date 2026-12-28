"""Multi-job bundles: sorption, water μ, water uptake and solvation windows (ADR-0039 §5, ADR-0044). One folder holds
several ``job_N.slurm`` files, each packing one-core LAMMPS runs (``runs/<name>/``, each leaving ``.exit`` when it
ends), and a ``plan.json`` naming the account, the jobs and the cluster folder. They are not rows of a project's job
table (their folder need not be a project at all), so they are found by ``bundles/<id>/plan.json`` under the folder
the person names.

As for single-job bundles (``remote/bundle.py``), MolForge submits, checks and fetches them only when the person asks,
over their own sign-in. ``submit.sh`` leaves the scheduler's job numbers in ``.molforge_jobids`` on the cluster, so a
bundle submitted by hand is followed the same way. A bundle submitted by an older ``submit.sh`` that recorded no
numbers is followed by its jobs' ``slurm-<id>.out`` files and its runs' ``.exit`` files.

Local state (the job numbers seen, whether the results were imported) is kept in ``bundles/<id>.state.json``, beside
the folder rather than in it, so it is never uploaded.
"""
from __future__ import annotations

import datetime as _dt
import fnmatch
import json
import os
import re
import shlex
from pathlib import Path, PurePosixPath

from ..io import atomic
from .bundle import SKIP_DOWNLOAD, _same, _walk

FINAL = ("completed", "failed", "cancelled", "timeout")
JOBIDS = ".molforge_jobids"


class MultiBundleError(ValueError):
    pass


# --------------------------------------------------------------------------- finding them
def is_multi(root: Path, bid: str) -> bool:
    p = Path(root) / "bundles" / bid / "plan.json"
    if not p.is_file():
        return False
    try:
        return isinstance(json.loads(p.read_text(encoding="utf-8")).get("jobs"), list)
    except (ValueError, OSError):
        return False


def find(root: Path) -> list[str]:
    """The multi-job bundles exported under ``root``, oldest first."""
    d = Path(root) / "bundles"
    if not d.is_dir():
        return []
    return sorted(p.name for p in d.iterdir() if p.is_dir() and is_multi(root, p.name))


def plan(root: Path, bid: str) -> dict:
    if not is_multi(root, bid):
        raise MultiBundleError(f"{Path(root) / 'bundles' / bid} is not a multi-job bundle (no plan.json with jobs)")
    return json.loads((Path(root) / "bundles" / bid / "plan.json").read_text(encoding="utf-8"))


def importer(root: Path, bid: str) -> str:
    """The MolForge command that analyses the returned bundle: named in plan.json, or (bundles exported before it
    was) in README.txt's last step."""
    p = plan(root, bid)
    if p.get("importer"):
        return p["importer"]
    readme = Path(root) / "bundles" / bid / "README.txt"
    m = re.search(r"In MolForge: molforge (\S+)", readme.read_text(encoding="utf-8")) if readme.is_file() else None
    return m.group(1) if m else "sorption-import"


def state(root: Path, bid: str) -> dict:
    f = Path(root) / "bundles" / f"{bid}.state.json"
    return json.loads(f.read_text(encoding="utf-8")) if f.is_file() else {}


def _save(root: Path, bid: str, **kw) -> dict:
    s = {**state(root, bid), **kw}
    atomic.write_text(Path(root) / "bundles" / f"{bid}.state.json", json.dumps(s, indent=1))
    return s


def unfetched(root: Path) -> list[str]:
    """The bundles whose results have not been imported here."""
    return [b for b in find(root) if not state(root, b).get("imported")]


# --------------------------------------------------------------------------- on the cluster
def _ids(session, rdir: str) -> dict[str, str]:
    """``{job_N.slurm: job number}`` from ``.molforge_jobids``. Bundles submitted before it was written: the numbers
    in the ``slurm-<id>.out`` files the jobs left (keyed by those files, since they don't say which job is which)."""
    text = session.read_text(PurePosixPath(rdir) / JOBIDS) or ""
    ids, job = {}, None
    for line in text.splitlines():          # "job_1.slurm 123456"; a submit.sh from before 2026-12-21 could write
        parts = line.split()                # sbatch's SU lines after the job's name and the number on a line of its own
        if not parts:
            continue
        if parts[0].endswith(".slurm"):
            job = parts[0]
            parts = parts[1:]
        if job and len(parts) == 1 and re.fullmatch(r"\d+(;\S*)?", parts[0]):
            ids[job] = parts[0].split(";")[0]
    if ids:
        return ids
    for e in session.listdir(rdir):
        m = re.fullmatch(r"slurm-(\d+)\.out", e.name)
        if m and not e.is_dir:
            ids[e.name] = m.group(1)
    return ids


def _runs_ended(session, rdir: str, names: list[str]) -> list[str]:
    return [n for n in names if session.exists(str(PurePosixPath(rdir) / "runs" / n / ".exit"))]


def _upload(session, local: Path, rdir: PurePosixPath) -> int:
    session.makedirs(rdir)
    n = 0
    for f in sorted(local.iterdir()):
        if f.is_dir():
            n += _upload(session, f, rdir / f.name)
        elif f.is_file():
            session.put(f, rdir / f.name)
            n += 1
    return n


def submit(root: Path, session, bid: str, log=None, again: bool = False) -> dict:
    """Upload the bundle's folder (with its runs) to its cluster folder and run its ``submit.sh`` there, as its
    README says to. A bundle whose cluster folder already names job numbers for every job is recorded, not
    submitted again; one that names only some (a submission that stopped part-way) is finished: ``submit.sh``
    skips the jobs it lists. A bundle with the same runs as another one submitted from here is refused
    (:class:`~molforge.core.remote.guard.DuplicateRunsError`) unless ``again``. Returns ``{bundle, ids, already}``."""
    from . import guard
    say = log or (lambda m: None)
    root = Path(root)
    p = plan(root, bid)
    if state(root, bid).get("imported"):
        raise MultiBundleError(f"bundle {bid} was already fetched and imported; export it again to run it again")
    folder = root / "bundles" / bid
    if not (folder / "submit.sh").is_file():
        raise MultiBundleError(f"{folder} has no submit.sh; export the bundle again")
    rdir = PurePosixPath(p["remote_dir"])
    if session.exists(str(rdir)):
        found = _ids(session, str(rdir))
        known = {k: v for k, v in found.items() if k.startswith("job_")}
        # job numbers known only from slurm-<id>.out (scripts older than .molforge_jobids) cannot say which jobs
        # went, so the bundle counts as submitted whole
        if found and (len(known) >= len(p["jobs"]) or len(known) < len(found)):
            known = found
            say(f"bundle {bid}: already submitted on {p.get('cluster')} (job {', '.join(known.values())}); "
                "not submitted again")
            _save(root, bid, ids=known, submitted=state(root, bid).get("submitted") or "earlier")
            guard.record(root / "bundles", bid, ids=known.values())
            return {"bundle": bid, "ids": known, "already": True}
    else:
        known = {}
    if known:
        # part-way: the runs are there; only the current submit.sh goes up, and it skips the jobs already listed
        say(f"bundle {bid}: {len(known)} of {len(p['jobs'])} job(s) already submitted "
            f"(job {', '.join(known.values())}); submitting the rest")
        session.put(folder / "submit.sh", rdir / "submit.sh")
        n = 1
        fp = guard.fingerprint(folder, bid)
    else:
        fp = guard.check(root / "bundles", bid, again)
        say(f"bundle {bid}: uploading {len(p['jobs'])} job(s) to {p.get('cluster')}:{rdir}")
        n = _upload(session, folder, rdir)
    r = session.run(f"cd {shlex.quote(str(rdir))} && bash -l submit.sh")
    ids = {k: v for k, v in _ids(session, str(rdir)).items() if k.startswith("job_")}
    if ids:
        guard.record(root / "bundles", bid, fp, ids=ids.values(), again=again)
    if len(ids) < len(p["jobs"]):
        out = (r.stdout + "\n" + r.stderr).strip()
        _save(root, bid, ids=ids)
        raise MultiBundleError(f"submit.sh submitted {len(ids)} of {len(p['jobs'])} job(s) of {bid} "
                               f"(exit {r.exit_status}): {out[-400:]}")
    _save(root, bid, ids=ids, submitted=_dt.datetime.now().isoformat(timespec="seconds"))
    say(f"bundle {bid}: {n} file(s) uploaded; submitted as job(s) {', '.join(ids.values())}")
    return {"bundle": bid, "ids": ids, "already": False}


def check(root: Path, session, bid: str, scheduler: str = "slurm", log=None) -> dict:
    """Where the bundle stands on the cluster, whoever submitted it. Returns ``{bundle, label, outcome, detail, ids,
    ended, runs, finished}``; ``finished`` is True when every run has ended or every job has, so Fetch takes it."""
    from . import jobs as rj
    say = log or (lambda m: None)
    root = Path(root)
    p = plan(root, bid)
    names = [n for j in p["jobs"] for n in j["runs"]]
    rdir = p["remote_dir"]
    item = {"bundle": bid, "label": p.get("label"), "ids": {}, "ended": 0, "runs": len(names), "finished": False}
    if state(root, bid).get("imported"):
        item.update(outcome="fetched", detail=f"imported {state(root, bid)['imported']}", finished=True)
    elif not session.exists(rdir):
        item.update(outcome="not uploaded", detail=f"{rdir} does not exist")
    else:
        ids = _ids(session, rdir)
        ended = _runs_ended(session, rdir, names)
        item.update(ids=ids, ended=len(ended))
        states = {}
        for k, sid in ids.items():
            st, info = rj.query_status(session, {"backend": scheduler, "scheduler_id": sid, "remote_dir": None})
            states[sid] = st if st != "unknown" else (info.get("scheduler_state") or "unknown")
        if ids:
            _save(root, bid, ids=ids)
        all_jobs_ended = bool(ids) and len(ids) >= len(p["jobs"]) and all(
            s in FINAL for s in states.values())
        if len(ended) == len(names):
            item.update(outcome="ready to fetch", detail=f"all {len(names)} run(s) ended", finished=True)
        elif all_jobs_ended:
            item.update(outcome="ready to fetch",
                        detail=f"every job ended; {len(ended)} of {len(names)} run(s) left .exit "
                               "(the others stopped early: wall time?)", finished=True)
        elif not ids:
            item.update(outcome="uploaded, not submitted" if not ended else "running",
                        detail=f"no job numbers on the cluster; {len(ended)} of {len(names)} run(s) ended")
        else:
            running = [s for s, st in states.items() if st == "running"]
            pend = [s for s, st in states.items() if st == "pending"]
            outcome = "running" if running else ("pending" if pend else "submitted")
            item.update(outcome=outcome, detail=", ".join(f"job {s} {st}" for s, st in states.items())
                        + f"; {len(ended)} of {len(names)} run(s) ended")
    say(f"bundle {bid} ({p.get('label')}): {item['outcome']} ({item['detail']})")
    return item


def fetch(root: Path, session, bid: str, checkpoints: bool = False, progress=None, cancelled=None,
          log=None) -> dict:
    """Copy the bundle's cluster folder into ``results/<id>/`` (files already here unchanged are skipped). The
    caller runs :func:`importer` on it. Returns ``{bundle, copied, unchanged, bytes}``."""
    say = log or (lambda m: None)
    root = Path(root)
    p = plan(root, bid)
    rdir = p["remote_dir"]
    if not session.exists(rdir):
        raise MultiBundleError(f"{rdir} does not exist on {p.get('cluster')}: submit the bundle first "
                               f"(molforge submit-bundle)")
    dest = root / "results" / bid
    dest.mkdir(parents=True, exist_ok=True)
    copied, unchanged, todo = [], [], []
    for rel, e in _walk(session, rdir):
        name = rel.rsplit("/", 1)[-1]
        if not checkpoints and any(fnmatch.fnmatch(name, pat) for pat in SKIP_DOWNLOAD):
            continue
        if _same(dest / rel, e):
            unchanged.append(rel)
        else:
            todo.append((rel, e))
    total = sum(e.size for _, e in todo)
    done = 0
    for rel, e in todo:
        local = dest / rel
        cb = None if progress is None else (lambda d, t, rel=rel, base=done: progress(base + d, total, rel))
        session.download(e.path, local, progress=cb, cancelled=cancelled)
        os.utime(local, (e.mtime, e.mtime))
        done += e.size
        copied.append(rel)
    say(f"bundle {bid}: copied {len(copied)} file(s) ({done / 1e6:.1f} MB) from {p.get('cluster')}:{rdir}"
        + (f", {len(unchanged)} unchanged" if unchanged else ""))
    return {"bundle": bid, "copied": copied, "unchanged": unchanged, "bytes": done, "dest": dest}


def mark_imported(root: Path, bid: str) -> None:
    _save(root, bid, imported=_dt.datetime.now().isoformat(timespec="seconds"))


def clear_imported(root: Path, bid: str) -> None:
    """Forget an import, so check and fetch look at the cluster again (a bundle fetched before its runs ended)."""
    if state(root, bid).get("imported"):
        _save(root, bid, imported=None)
