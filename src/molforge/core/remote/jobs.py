"""Cluster jobs end to end: stage → check → upload → submit → poll/tail → fetch (ADR-0009/0010).

* The job folder (inputs + rendered ``job.slurm``/``job.pbs``) is staged and hashed locally first;
  that snapshot is what gets uploaded, so the input hash describes exactly what ran.
* Before upload, the cluster LAMMPS is checked for every style the input uses (errors block).
* Remote folder: ``<profile.workdir>/<project>/<job id>`` (POSIX).
* Status comes from the scheduler, then accounting, then the job's ``.molforge_exit`` marker.
  Closing MolForge never changes a cluster job's status; reopening asks the scheduler again.
"""
from __future__ import annotations

import datetime as _dt
import json
import re
import tempfile
from dataclasses import dataclass
from pathlib import Path, PurePosixPath

from ..ff import nonbonded as nb
from ..io.lammps_log import LogParser, parse_log
from ..project import Job, Project
from .profile import ClusterProfile
from .scheduler import (
    FINAL,
    Resources,
    accel_flags,
    backend,
    check_compatibility,
    env_for,
    install_for,
    launch_warnings,
    render_script,
    require_account,
    setup_lines,
)

FETCH_ALWAYS = ("log.lammps", ".molforge_exit", ".molforge_status")
FETCH_PATTERNS = ("*.data", "slurm-*.out", "*.o[0-9]*", "*.e[0-9]*", "*.csv")
DUMP_PATTERNS = ("dump.*",)
# a QM job (RESP's HF steps, submitted from MolForge): what the finishing step reads, the ORCA outputs, the scheduler's
QM_PATTERNS = ("plan.json", "sp_energies.txt", "opt_energies.txt", "chosen.txt", "qm_error.txt", "opt_*.xyz",
               "cand_*.xyz", "sp_*.out", "opt_*.out", "*.bibtex", "slurm-*.out", "*.o[0-9]*", "*.e[0-9]*")


def qm_of(row: dict) -> dict | None:
    """A QM job's record (``provenance["qm"]``), or None for a LAMMPS job."""
    try:
        prov = json.loads(row.get("provenance") or "{}")
    except (TypeError, ValueError):
        return None
    return prov.get("qm") if isinstance(prov, dict) else None


class CompatibilityError(RuntimeError):
    def __init__(self, issues):
        self.issues = issues
        super().__init__("; ".join(m for s, m in issues if s == "error"))


def _now() -> str:
    return _dt.datetime.now().isoformat(timespec="seconds")


def remote_dir(profile: ClusterProfile, project: Project, job_id: str) -> PurePosixPath:
    if not profile.workdir:
        raise ValueError(f"profile {profile.alias} has no remote work directory; set it in the cluster form")
    return PurePosixPath(profile.workdir) / project.name / job_id


def kokkos_label_issues(files: dict[str, Path], flags: list[str]) -> list[tuple[str, str]]:
    """LAMMPS refuses type labels under KOKKOS ("Label maps are currently not supported with Kokkos", read_data;
    LAMMPS 30 Sep 2026 develop on the user's cluster, 2026-11-25): a KOKKOS job with a labelled data file fails at
    once, so it is refused here."""
    if not any(f in ("-k", "-kokkos") for f in flags):
        return []
    out = []
    for name, p in files.items():
        try:
            head = Path(p).read_text(encoding="utf-8", errors="replace")[:200_000]
        except (OSError, IsADirectoryError):
            continue
        if re.search(r"^\s*(Atom|Bond|Angle|Dihedral|Improper) Type Labels\s*$", head, re.M) and "Atoms" in head:
            out.append(("error", f"{name} has type labels, which LAMMPS's KOKKOS package refuses (read_data: 'Label maps "
                                 "are currently not supported with Kokkos'); write it without labels"))
    return out


def environment_record(env) -> dict:
    """What a run's provenance keeps of its LAMMPS environment (user, 2026-11-25): its name and kind, where it lives,
    the hash of its conda export, the LAMMPS version and commit, and how it was built."""
    return {"name": env.name, "kind": env.kind, "conda_prefix": env.conda_prefix, "setup": setup_lines(env),
            "conda_export_sha256": env.conda_export_sha256, "lammps_version": env.lammps.version,
            "lammps_git": env.lammps.git, "build": env.lammps.build, "build_record": env.build_record,
            "mpi": env.mpi, "cuda_arch": env.cuda_arch, "python": env.python, "probed": env.probed,
            "planned": env.planned}


def stage(project: Project, files: dict[str, Path], profile: ClusterProfile, res: Resources, name: str,
          input_file: str = "in.protocol", log=None, group_id: str | None = None, replica: int | None = None,
          seed: int | None = None, diagnostics: bool = False, flat_remote: bool = False,
          pre_commands: list[str] | None = None, flags: list[str] | None = None, command: str | None = None) -> Job:
    """Check the input against the chosen environment's LAMMPS, render the job script and snapshot everything into
    ``jobs/<id>/`` (hash-locked). Nothing touches the network. ``flat_remote`` puts the run folder directly
    under the profile's job folder (``<workdir>/<job id>``), which is what job bundles use. ``pre_commands`` and
    ``flags``: see ``scheduler.render_script``."""
    say = log or (lambda m: None)
    require_account(res)                              # every cluster job names its allocation (user 2026-12-06)
    be = backend(profile.scheduler)
    script_in = files[input_file].read_text(encoding="utf-8")
    from ..ff.plugins import plugin_of_script
    ffp = plugin_of_script(script_in, files[input_file].parent, files)   # edited styles against the conventions
    issues = check_compatibility(script_in, profile, res.env) + launch_warnings(profile, res) + [
        (s, "MolForge: " + m) for s, m in nb.lint_script(script_in, ffp.conventions() if ffp else None,
                                                         ffp.name if ffp else "")]
    for s, m in issues:
        say(f"{s}: {m}")
    issues += kokkos_label_issues(files, flags if flags is not None else accel_flags(profile, res))
    if any(s == "error" for s, _ in issues):
        raise CompatibilityError(issues)
    text = render_script(profile, res, f"{project.name}-{name}", project.root, input_file, diagnostics=diagnostics,
                         pre_commands=pre_commands, flags=flags, command=command)
    with tempfile.TemporaryDirectory() as td:
        sp = Path(td) / be.script_name
        sp.write_text(text, encoding="utf-8", newline="\n")
        job = project.stage_job(name, {**files, be.script_name: sp}, backend=profile.scheduler, group_id=group_id,
                                replica=replica, seed=seed)
    if not profile.workdir:
        raise ValueError(f"profile {profile.alias} has no remote work directory; set it in the cluster form")
    rdir = PurePosixPath(profile.workdir) / job.id if flat_remote else remote_dir(profile, project, job.id)
    nbp = nb.parse_script(script_in)
    li = install_for(profile, res)
    job.update("staged", f"for {profile.alias}", profile=profile.alias, host=profile.host, remote_dir=str(rdir),
               lammps_version=li.version,
               provenance={"nonbonded": nbp, "resources": res.__dict__, "cluster": profile.alias,
                           "lammps": {"exe": li.exe, "modules": li.module_lines, "accelerators": li.accelerators,
                                      "git": li.git, "build": li.build},
                           "environment": environment_record(env_for(profile, res))})
    job.remote_dir = rdir
    return job


def submit(project: Project, files: dict[str, Path], profile: ClusterProfile, session, res: Resources,
           name: str, input_file: str = "in.protocol", log=None, group_id: str | None = None,
           replica: int | None = None, seed: int | None = None) -> Job:
    job = stage(project, files, profile, res, name, input_file, log, group_id, replica, seed)
    return _upload_and_submit(job, profile, session, log)


def submit_folder(project: Project, folder: Path, profile: ClusterProfile, session, res: Resources, name: str,
                  provenance: dict | None = None, log=None, skip: tuple[str, ...] = ("README.txt", "submit.sh")) -> Job:
    """Stage a folder whose job script is already written (a QM job) as a project job, upload it and submit it.
    The account must be named: every job MolForge submits names its allocation."""
    be = backend(profile.scheduler)
    if not res.account:
        raise ValueError("name the allocation to charge: every job MolForge submits names its account explicitly")
    files = {f.name: f for f in sorted(Path(folder).iterdir()) if f.is_file() and f.name not in skip}
    if be.script_name not in files:
        raise ValueError(f"{folder} has no {be.script_name}")
    if f"--account={res.account}" not in files[be.script_name].read_text(encoding="utf-8") and be.name == "slurm":
        raise ValueError(f"{be.script_name} does not name the account {res.account}")
    job = project.stage_job(name, files, backend=profile.scheduler)
    rdir = remote_dir(profile, project, job.id)
    job.update("staged", f"for {profile.alias}", profile=profile.alias, host=profile.host, remote_dir=str(rdir),
               provenance={**(provenance or {}), "resources": res.__dict__, "cluster": profile.alias})
    job.remote_dir = rdir
    return _upload_and_submit(job, profile, session, log)


def _upload_and_submit(job: Job, profile: ClusterProfile, session, log=None) -> Job:
    say = log or (lambda m: None)
    be = backend(profile.scheduler)
    rdir = job.remote_dir
    say(f"job {job.id}: staged (input hash {job.input_hash[:12]}); uploading to {profile.alias}:{rdir}")
    session.makedirs(rdir)
    for f in sorted(job.dir.iterdir()):
        if f.is_file():
            session.put(f, rdir / f.name)
    r = session.run(be.submit_command(rdir))
    if not r.ok:
        job.update("failed", f"submit failed: {(r.stderr or r.stdout).strip()[:300]}")
        raise RuntimeError(f"{be.name} submission failed (exit {r.exit_status}): {(r.stderr or r.stdout).strip()[:300]}")
    sid = be.parse_submit(r.stdout)
    job.update("submitted", f"{be.name} job {sid}", scheduler_id=sid, started=_now(),
               command=be.submit_command(rdir))
    say(f"submitted: {be.name} job {sid}")
    return job


@dataclass
class StatusUpdate:
    job_id: str
    status: str
    previous: str
    info: dict

    @property
    def changed(self) -> bool:
        return self.status != self.previous


def query_status(session, row: dict) -> tuple[str, dict]:
    be = backend(row["backend"])
    sid = row.get("scheduler_id")
    if sid:
        for i, cmd in enumerate(be.status_commands(sid)):
            try:
                r = session.run(cmd, timeout=60)
            except Exception:
                continue
            parsed = be.parse_status(i, r.stdout) if r.stdout.strip() else None
            if parsed:
                return parsed
    rdir = row.get("remote_dir")
    if rdir:
        marker = session.read_text(PurePosixPath(rdir) / ".molforge_exit")
        if marker is not None and marker.strip():
            code = marker.strip().split()[0]
            return ("completed" if code == "0" else "failed"), {"exit_code": code, "source": "exit marker"}
        started = session.read_text(PurePosixPath(rdir) / ".molforge_status")
        if started:
            return "unknown", {"source": "job started; no scheduler or marker answer yet"}
    return "unknown", {"source": "scheduler gave no answer"}


def refresh(project: Project, session, row: dict) -> StatusUpdate:
    st, info = query_status(session, row)
    upd = StatusUpdate(row["id"], st, row["status"], info)
    if upd.changed or st in FINAL:
        fields = {}
        if st in FINAL and not row.get("finished"):
            fields["finished"] = _now()
        Job(project, row["id"], project.job_dir(row), row["input_hash"]).update(
            st, json.dumps(info, sort_keys=True), **fields)
    return upd


def refresh_all(project: Project, session_for_alias, log=None) -> list[StatusUpdate]:
    """Ask each cluster's scheduler about every non-final cluster job (used when a project reopens)."""
    out = []
    for row in project.pending_cluster_jobs():
        try:
            s = session_for_alias(row["profile"])
            out.append(refresh(project, s, row))
        except Exception as e:
            if log:
                log(f"job {row['id']}: could not reach {row['profile']}: {e}")
    return out


class LogTail:
    """Incremental ``log.lammps`` tail over SFTP, fed through the same parser as local runs."""

    def __init__(self, session, row: dict, name: str = "log.lammps"):
        self.session, self.path = session, PurePosixPath(row["remote_dir"]) / name
        self.offset = 0
        self.parser = LogParser()
        self._partial = ""

    def poll(self, on_thermo=None, on_line=None) -> int:
        data = self.session.read_from(self.path, self.offset)
        if not data:
            return 0
        self.offset += len(data)
        text = self._partial + data.decode("utf-8", "replace")
        lines = text.split("\n")
        self._partial = lines.pop()
        for ln in lines:
            if on_line:
                on_line(ln)
            blk = self.parser.feed(ln)
            if blk is not None and on_thermo:
                on_thermo(blk, blk.rows[-1])
        return len(lines)


def fetch(project: Project, session, row: dict, dumps: bool = True, log=None) -> Path:
    """Download results into ``results/<job id>/``; returns that folder."""
    import fnmatch
    say = log or (lambda m: None)
    rdir = PurePosixPath(row["remote_dir"])
    dest = project.path("results", row["id"])
    dest.mkdir(parents=True, exist_ok=True)
    names = session.loop.run(_listdir(session, str(rdir)))
    qm = qm_of(row)
    pats = QM_PATTERNS if qm else FETCH_PATTERNS + (DUMP_PATTERNS if dumps else ())
    want = [n for n in names if n in FETCH_ALWAYS or any(fnmatch.fnmatch(n, p) for p in pats)]
    for n in want:
        session.get(rdir / n, dest / n)
    say(f"fetched {len(want)} file(s) from {row['profile']}:{rdir} into results/{row['id']}")
    summary = {"qm": qm.get("kind", "qm")} if qm else summarise(dest, row["status"])
    Job(project, row["id"], project.job_dir(row), row["input_hash"]).update(
        row["status"], "results fetched", results_dir=dest.relative_to(project.root).as_posix(), summary=summary)
    if row.get("group_id"):
        from ..workflow import group_summary
        group_summary(project, row["group_id"])
    return dest


def summarise(dest: Path, status: str) -> dict:
    """Job summary from a results folder: final density, speed, and the density statistics of a completed run."""
    summary = {}
    if (dest / "log.lammps").exists():
        lp = parse_log(dest / "log.lammps")
        _, d = lp.series("Density")
        summary = {"final_density": float(d[-1]) if len(d) else None,
                   "perf_ns_day": lp.last_perf[0] if lp.last_perf else None}
        from ..analysis import stats
        tp, vp = stats.production_series(lp, "Density")
        if status == "completed" and vp is not None and len(vp) >= 4:
            summary["density_stat"] = stats.replica_stat(vp, tp).to_dict()
    return summary


async def _listdir(session, rdir: str) -> list[str]:
    sftp = await session._sftp_client()
    return [n for n in await sftp.listdir(rdir) if n not in (".", "..")]


def cancel(project: Project, session, row: dict) -> None:
    be = backend(row["backend"])
    r = session.run(be.cancel_command(row["scheduler_id"]))
    detail = "cancel requested" if r.ok else f"cancel failed: {(r.stderr or r.stdout).strip()[:200]}"
    Job(project, row["id"], project.job_dir(row), row["input_hash"]).update(row["status"], detail)


def submit_files(project: Project, pf, profile: ClusterProfile, session, res: Resources, name: str,
                 replicas: int = 1, log=None, rebuild_network: bool = True) -> list[Job]:
    """Submit a protocol (``workflow.ProjectFiles``) as one job, or as a replica group of ``replicas``
    jobs with different velocity seeds (property protocols default to 3, decision 2026-11-16). For a
    crosslinked network, each replica after the first builds its own network in its job unless
    ``rebuild_network`` is False."""
    from .. import workflow as wf
    if replicas <= 1:
        return [submit(project, {pf.data.name: pf.data, pf.params.name: pf.params, "in.protocol": pf.protocol},
                       profile, session, res, name, log=log)]
    wf.check_property_charges(pf, project)            # a replica group is a property result: no preview charges
    text = pf.protocol.read_text(encoding="utf-8")
    base = wf.protocol_seed(text)
    if base is None:
        raise ValueError("the protocol has no 'velocity ... create' line; replicas need a velocity seed")
    seeds = wf.stats.replica_seeds(base, replicas)
    gid = project.create_group(name, wf.property_of(text) or "run", seeds)
    network = wf.network_spec(project) if rebuild_network else None
    out = []
    for k, seed in enumerate(seeds):
        _, inputs = wf.replica_inputs(project, pf, gid, k, seed, network, log)
        out.append(submit(project, inputs, profile, session, res, name, log=log, group_id=gid, replica=k + 1,
                          seed=seed))
    return out
