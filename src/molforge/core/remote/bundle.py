"""Job bundles: run a job on a cluster without MolForge ever connecting to it.

A bundle is the job's hash-locked snapshot (inputs + rendered job script) plus two files for the
person who runs it:

* ``submit.sh``: run on the cluster, inside the uploaded folder. Submits the job once and records
  the scheduler's job id in ``.molforge_jobid``.
* ``README.txt``: the exact commands, in order: upload, submit, monitor, copy the results back.

It is written to ``<project>/bundles/<job id>/`` and zipped next to it. The run folder on the
cluster is ``<profile job folder>/<job id>``. When the folder has been copied back into
``<project>/results/<job id>/``, :func:`import_results` reads it with no connection: status from
the job's own exit marker, the log, and the diagnostics the job script wrote.

The job record gets the status ``exported`` and ``"bundle": true`` in its provenance. MolForge
never opens a connection on its own for such a job: not when the project reopens, not on the
polling timer, not when the job is selected (``is_bundle``).

When the person asks (Fetch Results, or ``molforge fetch``), :func:`fetch_bundle` signs in with their own
cluster profile, copies the job folder into ``results/<job id>/`` (:func:`download`) and imports it as if they
had copied it themself. :func:`fetch_finished` does that for every bundle job whose run has ended.
"""
from __future__ import annotations

import datetime as _dt
import fnmatch
import json
import os
import re
import shlex
import shutil
import zipfile
from dataclasses import dataclass, field
from pathlib import Path, PurePosixPath

from ..project import Job, Project
from . import guard as _guard
from .profile import ClusterProfile
from .scheduler import FINAL, Resources, backend
from .scheduler import names as scheduler_names

SUBMIT_SH = """#!/bin/bash
# Submit this MolForge job. Run it on the cluster, inside this folder:
#     bash -l submit.sh           (your default allocation)
#     bash -l submit.sh NAME      (charge the allocation called NAME)
set -e
if ! type {submit_exe} >/dev/null 2>&1; then
    [ -r /etc/profile ] && . /etc/profile      # not a login shell: load the cluster's environment
fi
if ! type {submit_exe} >/dev/null 2>&1; then
    echo "{submit_exe} was not found. Log in to the cluster normally and run:  cd $PWD && bash -l submit.sh"
    exit 127
fi
cd "$(dirname "$0")"
umask 077                                  # the job's outputs: readable by you only (ADR-0056 E1)
chmod -R go-rwx . 2>/dev/null || true      # and this folder, however it was copied here
""" + _guard.LOCK_SH + """if [ -s .molforge_jobid ]; then
    echo "Already submitted as job $(cat .molforge_jobid). Delete .molforge_jobid to submit again."
    exit 1
fi
{submit_lines}
echo "$id" > .molforge_jobid
echo "Submitted job $id"
echo "Check the queue:  {queue_cmd}"
echo "Follow the run:   tail -n 20 $PWD/log.lammps"
echo "Finished when this file exists (0 means success):  $PWD/.molforge_exit"
"""


@dataclass
class Bundle:
    job: Job
    folder: Path
    zip: Path | None
    remote_dir: str
    commands: dict = field(default_factory=dict)      # step -> exact command line


def _win() -> bool:
    return os.name == "nt"


def _q(path) -> str:
    """Quote a local path for the user's own shell (cmd/PowerShell on Windows, sh elsewhere)."""
    s = str(path)
    return f'"{s}"' if (" " in s or _win()) else s


def ssh_target(profile: ClusterProfile) -> tuple[str, str, str]:
    """(ssh options, scp options, user@host) from the profile, so the commands work as written."""
    ssh, scp = [], []
    if profile.auth == "key" and profile.key_path:
        ssh += ["-i", _q(profile.key_path)]
        scp += ["-i", _q(profile.key_path)]
    if profile.port and int(profile.port) != 22:
        ssh += ["-p", str(profile.port)]
        scp += ["-P", str(profile.port)]
    if profile.jump:
        j = ",".join((f"{h.user}@" if h.user else "") + h.host + (f":{h.port}" if h.port != 22 else "")
                     for h in profile.jump)
        ssh += ["-J", j]
        scp += ["-J", j]
    return " ".join(ssh), " ".join(scp), f"{profile.user}@{profile.host}"


def commands(profile: ClusterProfile, job_id: str, folder: Path, results_root: Path, remote_dir: str) -> dict:
    so, co, target = ssh_target(profile)
    be = backend(profile.scheduler)
    ssh = f"ssh {so} {target}".replace("  ", " ")
    scp = f"scp {co}".strip()
    parent = str(PurePosixPath(remote_dir).parent)
    # no trailing separator: on Windows a backslash before the closing quote would escape the quote
    back = str(results_root).rstrip("/" + os.sep)
    return {
        "mkdir": f'{ssh} "mkdir -p {parent}"',
        "upload": f"{scp} -r {_q(folder)} {target}:{parent}/",
        # `bash -l`: a command passed to ssh does not run in a login shell, and on many clusters the
        # scheduler commands and `module` only exist in one
        "submit": f'{ssh} "cd {remote_dir} && bash -l submit.sh"',
        "submit_account": f'{ssh} "cd {remote_dir} && bash -l submit.sh ALLOCATION"',
        "queue": f"""{ssh} "bash -lc '{be.queue_command(profile.user)}'\"""",
        "tail": f'{ssh} "tail -n 20 {remote_dir}/log.lammps"',
        "done": f'{ssh} "cat {remote_dir}/.molforge_exit"',
        "error": (f'{ssh} "tail -n 30 ' + " ".join(f"{remote_dir}/{g}" for g in be.output_globs) + '"')
                 if be.output_globs else f'{ssh} "ls -l {remote_dir}"',
        "sync": f"{scp} -r {target}:{remote_dir} {_q(back)}",
    }


def charge_lines(profile: ClusterProfile, res: Resources, estimate: str | None = None) -> str:
    """Who pays and how much: the allocation the job script names, and the projected SUs (user request 2026-11-22:
    every bundle names its account explicitly and shows its projection; never rely on the default account)."""
    from . import allocations
    from .scheduler import require_account
    require_account(res, "bundle")
    acct = (f"Charged to: allocation {res.account} (named in the job script: "
            f"{backend(profile.scheduler).account_directive(res.account)})")
    est = f"Projected:  {estimate}" if estimate else "Projected:  no SU estimate was made for this bundle."
    return "\n".join([acct, est, held_line(res), allocations.readme_line(res.account)])


def job_number(text: str) -> str | None:
    """The job number in a ``.molforge_jobid``, or None when it holds none (a refused submission). A submit.sh from
    before 2026-12-04 kept the scheduler's whole output there: on one cluster sbatch --parsable prints its SU check
    ("sbatch: 48.00 SUs estimated for this job.", "sbatch: lua: Submitted job N") before the number."""
    found = None
    for ln in text.splitlines():
        m = re.fullmatch(r"\s*(\d+(?:\[\])?(?:\.[\w.-]+)?)(?:;\S*)?\s*", ln)
        if m:
            found = m.group(1)
    return found


def held_line(res: Resources) -> str:
    """What the scheduler may require the allocation to cover when the job is submitted: the whole request (cores or
    GPUs x the wall-time limit), not the projection. 2026-12-04: a QM job projected at 10.6 SUs was refused at
    submission because its 48 h limit made the scheduler's own estimate 3,072 SUs, more than the allocation held.
    2026-12-26: two 384-SU DPD jobs were accepted, then cancelled under the user's own ID one second after they
    started, because a running job already held most of the balance (690 SUs left, 361 held)."""
    h = res.walltime_min / 60.0
    if res.gpus:
        what = f"{res.nodes * res.gpus} GPU(s) x {h:.1f} h = {res.nodes * res.gpus * h:,.1f} GPU-hours"
    else:
        cores = res.nodes * res.ntasks * res.cpus_per_task
        what = f"{cores} cores x {h:.1f} h = {cores * h:,.1f} core-hours"
    return ("Held:       at submission the scheduler may check that the allocation covers the whole request, not the\n"
            f"            projection: {what} (more if it charges whole nodes). A wall time near the\n"
            "            estimate keeps this small. Jobs already running hold their whole request too. An allocation that\n"
            "            cannot cover it refuses the job, or accepts it and cancels it a second after it starts\n"
            "            (sacct: CANCELLED by your own user ID); check the balance with your site's balance command.")


def _env_line(profile: ClusterProfile, res: Resources) -> str:
    from .scheduler import env_for
    try:
        return env_for(profile, res).label()
    except KeyError as e:
        return str(e)


def _notes(notes: str | None) -> str:
    """A job-specific section of README.txt (for example how to continue from a checkpoint)."""
    return f"Notes for this job\n------------------\n{notes.strip()}\n\n" if notes else ""


def readme(profile: ClusterProfile, row_name: str, job_id: str, res: Resources, cmds: dict, project_root: Path,
           remote_dir: str, script_name: str, estimate: str | None = None, notes: str | None = None) -> str:
    shell = ("MolForge's This PC terminal (Run › New Terminal on This PC, Ctrl+Alt+T), or a Command Prompt or "
             "PowerShell window on this PC") if _win() else "a terminal on this computer"
    what = f"partition {res.partition or '(cluster default)'}, {res.nodes} node(s), {res.ntasks} MPI task(s), " \
           f"{res.gpus} GPU(s), wall time {res.walltime_min} min"
    acct = f"The job script already names the allocation {res.account}."
    return f"""MolForge job bundle
===================

Job:      {job_id}   ({row_name})
Cluster:  {profile.alias}   ({profile.user}@{profile.host}, {profile.scheduler.upper()})
Request:  {what}
LAMMPS:   {_env_line(profile, res)}
Runs in:  {remote_dir}
{charge_lines(profile, res, estimate)}

MolForge does not connect to the cluster for this job. You run the commands below yourself, in
{shell}. Copy each one exactly as it is written.

1. Upload the job folder

    {cmds['mkdir']}
    {cmds['upload']}

2. Submit the job

    {cmds['submit']}

{acct}

It prints "Submitted job" and the job number. To change the request first, edit {script_name}
in the uploaded folder; the lines that start with #{'SBATCH' if profile.scheduler == 'slurm' else 'PBS'} are the request.

3. Watch it

    {cmds['queue']}
    {cmds['tail']}

The job has ended when this prints a number. 0 means it finished without an error:

    {cmds['done']}

If the job ends at once or with an error, this shows why:

    {cmds['error']}

4. Copy the results back

    {cmds['sync']}

That creates {project_root / 'results' / job_id} with everything the job wrote.

5. Load them into MolForge

In MolForge: Jobs, select job {job_id}, then Fetch Results: MolForge signs in with your
cluster profile, copies the folder (step 4 is then not needed) and imports it. If you copied
the folder yourself, use Import Results instead. Or in a terminal:

    molforge fetch {_q(project_root)} {job_id}
    molforge import-results {_q(project_root)} {job_id}

{_notes(notes)}Files in this bundle
--------------------
{script_name:<16}the job script (what the cluster runs)
submit.sh       submits the job once and writes the job number to .molforge_jobid
in.protocol     the LAMMPS input
data.*, *.params  the system and its force-field parameters

Files the job writes that Import Results reads
----------------------------------------------
log.lammps            thermodynamic output (plots, density statistics)
dump.*                trajectory (visualiser)
.molforge_exit        the exit code of LAMMPS
molforge_env.txt      loaded modules, host name, and the GPU the job saw
molforge_lmp_help.txt the features of the LAMMPS build the job used
"""


def export(project: Project, files: dict[str, Path], profile: ClusterProfile, res: Resources, name: str,
           input_file: str = "in.protocol", log=None, group_id: str | None = None, replica: int | None = None,
           seed: int | None = None, make_zip: bool = True, estimate: str | None = None,
           su: float | None = None, notes: str | None = None, record: dict | None = None,
           pre_commands: list[str] | None = None, flags: list[str] | None = None, fairchem=None) -> Bundle:
    """Stage a job for ``profile`` and write its bundle. No network access. ``estimate``: the projected cost
    (SUs and its basis), written into README.txt next to the allocation that is charged. ``notes``: a job-specific
    section of README.txt. ``record``: added to the job's provenance (for example the protocol, its settings and
    the smoke test). A system on a fairchem model (UMA) becomes a chain of lmp_fc stages (``potentials/fc_chain``,
    ADR-0050 step A3); ``fairchem``: its ``FcOptions`` (task, charge, spin, precision), else the model's defaults."""
    from ..potentials import fc_chain
    from . import jobs as rj
    say = log or (lambda m: None)
    if profile.scheduler not in scheduler_names():
        raise ValueError(f"profile {profile.alias} has no scheduler set; choose SLURM or PBS in the cluster form")
    be = backend(profile.scheduler)
    from ..ff.plugins.mlip import with_include_files
    files = with_include_files(files)                 # a potential's ffield or model travels with the include
    fc = fc_chain.prepare(project, files, input_file, fairchem, res.gpus, profile)
    command = None
    if fc:
        files = {n: p for n, p in files.items() if n not in fc["drop"]}
        files, command = {**files, **fc["files"]}, fc["command"]
        record = {**(record or {}), "fairchem": fc["record"]}
        notes = (notes.rstrip() + "\n\n" if notes else "") + fc["notes"]
        say(f"fairchem model: {', '.join(fc['record']['steps'])} as lmp_fc stages")
    if command is None and "retry.sh" in files:      # an exchange hold: continue after a bad swap (user 2026-12-27)
        from .scheduler import run_command as _run
        command = retry_loop(_run(profile, res, input_file, flags), input_file)
    job = rj.stage(project, files, profile, res, name, input_file, log, group_id, replica, seed,
                   diagnostics=True, flat_remote=True, pre_commands=pre_commands, flags=flags, command=command)
    rdir = str(job.remote_dir)
    root = project.root.resolve()                     # the commands must work from any folder
    folder = root / "bundles" / job.id
    folder.mkdir(parents=True, exist_ok=True)
    (root / "results").mkdir(exist_ok=True)           # scp -r copies INTO an existing folder: results/<job id>/
    for f in sorted(job.dir.iterdir()):
        if f.is_file():
            shutil.copy2(f, folder / f.name)
    lines, queue = backend(profile.scheduler).bundle_submit()
    (folder / "submit.sh").write_text(SUBMIT_SH.format(submit_lines=lines, queue_cmd=queue,
                                                       submit_exe=backend(profile.scheduler).submit_exe),
                                      encoding="utf-8", newline="\n")
    cmds = commands(profile, job.id, folder, root / "results", rdir)
    if su is not None:                                # the running total per allocation in every README
        from . import allocations
        allocations.record(job.id, res.account, su, name)
    notes = notes.replace("{remote_dir}", rdir) if notes else notes     # the job's own folder on the cluster
    text = readme(profile, name, job.id, res, cmds, root, rdir, be.script_name, estimate, notes)
    # README.txt is read on the user's own computer, the scripts on the cluster: scripts stay LF-only
    (folder / "README.txt").write_text(text, encoding="utf-8", newline="\r\n" if _win() else "\n")
    check_no_secrets(folder)                          # ADR-0056 E3: nothing that unlocks an account leaves this PC
    write_manifest(folder)                            # ADR-0056 B2: compared with what comes back on fetch
    zp = None
    if make_zip:
        zp = root / "bundles" / f"{job.id}.zip"
        with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
            for f in sorted(folder.iterdir()):
                z.write(f, f"{job.id}/{f.name}")
    row = next(j for j in project.jobs() if j["id"] == job.id)
    prov = {**json.loads(row["provenance"]), **(record or {}), "bundle": True}   # user-run: never auto-connect
    job.update("exported", f"bundle for {profile.alias}", command=cmds["submit"], provenance=prov)
    say(f"job {job.id}: bundle written to {folder} (input hash {job.input_hash[:12]}); see README.txt")
    return Bundle(job, folder, zp, rdir, cmds)


MAX_RETRIES = 3              # protocol.checkpoint.MAX_RETRIES (kept equal by a test)


def retry_loop(run_line: str, input_file: str = "in.protocol") -> str:
    """The job's LAMMPS line, then up to MAX_RETRIES continuations written by ``retry.sh`` after a lost-bond stop
    (``in.retry.<n>``, ``log.retry.<n>.lammps``). Ends on the last run's exit code, which job.slurm records."""
    first = f"-in {input_file} -log log.lammps"
    if first not in run_line:
        raise ValueError(f"the LAMMPS line does not read {input_file}: {run_line}")
    again = run_line.replace(first, '-in "in.retry.$molforge_try" -log "log.retry.$molforge_try.lammps"')
    return "\n".join([
        run_line,
        "rc=$?; molforge_try=0",
        f'while [ "$rc" -ne 0 ] && [ -f retry.sh ] && [ "$molforge_try" -lt {MAX_RETRIES} ] && '
        'bash retry.sh "$molforge_try"; do',
        "    molforge_try=$((molforge_try + 1))",
        f"    {again}",
        "    rc=$?",
        "done",
        "(exit $rc)"])


MANIFEST = ".molforge_inputs.json"
REWRITTEN_ON_IMPORT = {"citations.bib"}     # the import adds LAMMPS's own citations from the log
SECRET_NAME = re.compile(r"^(id_(rsa|dsa|ecdsa|ed25519)(\.pub)?|.+\.(pem|p12|pfx|ppk|key)|\.env(\..+)?|\.netrc|"
                         r"credentials\.json|known_hosts|authorized_keys)$", re.I)
SECRET_TEXT = re.compile(rb"-----BEGIN [A-Z ]*PRIVATE KEY-----|PuTTY-User-Key-File|\bghp_[A-Za-z0-9]{30,}|"
                         rb"\bhf_[A-Za-z0-9]{30,}")


class SecretInBundle(ValueError):
    pass


def check_no_secrets(folder: Path) -> None:
    """Refuse a bundle that holds a private key, a token or a secrets file (ADR-0056 E3)."""
    bad = []
    for f in sorted(Path(folder).rglob("*")):
        if not f.is_file():
            continue
        if SECRET_NAME.match(f.name):
            bad.append(f"{f.name} (a secrets file by its name)")
            continue
        with open(f, "rb") as fh:
            head = fh.read(4 << 20)
        if SECRET_TEXT.search(head):
            bad.append(f"{f.name} (holds a private key or token)")
    if bad:
        raise SecretInBundle(f"the bundle in {folder} holds what looks like a secret, so it was not finished: "
                             + "; ".join(bad) + ". Remove it from the job's files and export again")


def write_manifest(folder: Path) -> dict:
    """SHA-256 of every file the bundle sends (README.txt aside), in ``.molforge_inputs.json``."""
    from .. import trust
    m = {f.name: trust.sha256_file(f) for f in sorted(Path(folder).iterdir())
         if f.is_file() and f.name not in ("README.txt", MANIFEST)}
    (Path(folder) / MANIFEST).write_text(json.dumps(m, indent=1, sort_keys=True), encoding="utf-8")
    return m


def check_manifest(project: Project, job_id: str, dest: Path) -> list[str]:
    """Input files that came back different from what was sent (ADR-0056 B2). Flagged, not refused: a job may
    have been edited on the cluster on purpose."""
    from .. import trust
    mf = project.path("bundles", job_id, MANIFEST)
    if not mf.is_file():
        return []
    sent = json.loads(mf.read_text(encoding="utf-8"))
    changed = []
    for name, sha in sent.items():
        if name in REWRITTEN_ON_IMPORT:              # MolForge's own import rewrites it here (2026-12-27 false flag)
            continue
        f = Path(dest) / name
        if f.is_file() and trust.sha256_file(f) != sha:
            changed.append(name)
    return changed


def export_files(project: Project, pf, profile: ClusterProfile, res: Resources, name: str, replicas: int = 1,
                 log=None, rebuild_network: bool = True, fairchem=None) -> list[Bundle]:
    """Bundle a protocol (``workflow.ProjectFiles``): one job, or a replica group with different seeds.
    For a crosslinked network, each replica after the first builds its own network in its job
    (``workflow.replica_inputs``) unless ``rebuild_network`` is False. ``fairchem``: see ``export``."""
    from .. import workflow as wf
    from ..potentials import fc_chain
    if fairchem is not None:                          # automatic checkpointing decided before the cost estimate
        data = next((p for n, p in wf.job_inputs(pf).items() if n.startswith("data.")), None)
        if data is not None:
            fairchem = fc_chain.resolve_checkpointing(fairchem, data, log)
    est, su = md_estimate(profile, res, pf, log, wf.project_protocol_ctx(project), fairchem)
    if replicas <= 1:
        return [export(project, wf.job_inputs(pf), profile, res, name, log=log, estimate=est, su=su,
                       fairchem=fairchem)]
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
        out.append(export(project, inputs, profile, res, name, log=log, group_id=gid, replica=k + 1, seed=seed,
                          estimate=est, su=su, fairchem=fairchem))
    return out


SETUP_MIN = 3.0       # minutes a job spends starting and writing, added to the MD time


def md_estimate(profile: ClusterProfile, res: Resources, pf, log=None, ctx: dict | None = None, fairchem=None
                ) -> tuple[str | None, float | None]:
    """The projected cost of one job of a protocol (``workflow.ProjectFiles``) from the speed registry: its
    simulated time at the median measured MD speed on this cluster and core count for about this many atoms. (None,
    None) when nothing measured fits, or when a raw block runs MD whose length MolForge cannot read (the README then
    says no estimate was made). ``ctx``: the project's protocol context, so stages with a trajectory are recognised.
    Warns when the wall time asked for is below the projection or more than twice it. A fairchem (UMA) job is
    projected from measured fairchem runs at its precision (``fairchem``: its ``FcOptions``; FP32 by default) and
    priced per GPU hour; its ASE minimisation is not in the projection."""
    from ..protocol.script import Protocol, RawBlock
    from . import speeds as sp
    say = log or (lambda m: None)
    try:
        p = Protocol.from_script(pf.protocol.read_text(encoding="utf-8"), ctx or {})
    except (OSError, ValueError):
        return None, None
    raw = [p.preamble, *(b.text for b in [p.settings, *p.blocks] if isinstance(b, RawBlock))]
    if any(re.search(r"(?m)^\s*(run|rerun)\s", t) for t in raw):
        say("a raw block of the protocol runs MD: no SU estimate (MolForge reads the length of its stages only)")
        return None, None
    ns = p.simulated_time_ps() / 1000.0
    try:
        atoms = sp.atoms_in_data(pf.data)
    except (OSError, ValueError):
        return None, None
    cores = res.ntasks * max(res.cpus_per_task, 1) * max(res.nodes, 1)
    from ..potentials.kinds import LMP_FC_MARK
    fc = pf.params.exists() and LMP_FC_MARK in pf.params.read_text(encoding="utf-8")
    # a fairchem (UMA) job: LAMMPS on one process, the model on the GPU; only its own measured runs predict it
    from .speeds import fc_kind_of
    kind = fc_kind_of(getattr(fairchem, "precision", None) or "fp32",
                      bool(getattr(fairchem, "activation_checkpointing", False))) if fc else "md"
    v = sp.lookup(profile.alias, 1 if fc else cores, kind, atoms)
    if fc and v is None:
        say(f"no measured {kind} run on this cluster near {atoms} atoms yet: no SU estimate (run a short pilot "
            "first)")
    if v is None or ns <= 0:
        return None, None
    hours = ns / v.ns_per_day * 24.0 + SETUP_MIN / 60.0
    su = profile.su(hours, cores, res.gpus) if fc else hours * cores
    if fc and su is None:
        say("the cluster profile has no SU rate per GPU hour: no SU estimate")
        return None, None
    if res.walltime_min < hours * 60:
        say(f"the wall time asked for ({res.walltime_min} min) is below the projected {hours * 60:.0f} min: the job "
            "may be stopped before it ends")
    elif res.walltime_min > 2 * hours * 60 + 60:
        say(f"the wall time asked for ({res.walltime_min} min) is more than twice the projected {hours * 60:.0f} "
            "min; the scheduler may require the allocation to cover all of it at submission")
    if fc:
        return (f"{su:.1f} SUs per job (about {hours * 60:.0f} min x {res.gpus} GPU: {ns:g} ns at "
                f"{v.ns_per_day:.2f} ns/day, the {v.basis}; {profile.su_per_gpu_hour:g} SU per GPU hour; the ASE "
                "minimisation is extra)"), su
    return (f"{su:.1f} SUs per job (about {hours * 60:.0f} min x {cores} cores: {ns:g} ns at {v.ns_per_day:.1f} "
            f"ns/day, the {v.basis}; 1 SU per core-hour)"), su


def is_bundle(row: dict) -> bool:
    """True for a job the user runs themself from a bundle (MolForge must not connect for it unasked)."""
    try:
        return bool(row.get("provenance")) and bool(json.loads(row["provenance"]).get("bundle"))
    except (TypeError, ValueError):
        return False


# --------------------------------------------------------------------------- import
class NoResults(FileNotFoundError):
    pass


def _flatten(dest: Path, job_id: str) -> None:
    """``scp -r host:dir results/<id>/`` into an existing folder nests it as results/<id>/<id>: lift it."""
    inner = dest / job_id
    if inner.is_dir():
        for f in inner.iterdir():
            target = dest / f.name
            if target.exists():
                if target.is_dir():
                    shutil.rmtree(target)
                else:
                    target.unlink()
            shutil.move(str(f), str(target))
        inner.rmdir()


def read_status(dest: Path) -> tuple[str, dict]:
    """A job's status from its own files (no scheduler): exit marker, then log, then the started marker.
    A job array (``tasks.json`` and task folders ``tNN/``) is completed when every task's exit marker is 0."""
    info: dict = {}
    if (dest / "tasks.json").exists():
        tasks = json.loads((dest / "tasks.json").read_text(encoding="utf-8"))
        codes = {}
        for t in tasks:
            m = dest / f"t{int(t['index']):02d}" / ".molforge_exit"
            codes[int(t["index"])] = m.read_text(encoding="utf-8", errors="replace").strip() if m.exists() else None
        info.update(source="exit markers of the array tasks", tasks=codes)
        if any(c is None for c in codes.values()):
            info["source"] += f" ({sum(c is None for c in codes.values())} of {len(codes)} have not ended)"
            return ("running" if any(c is not None for c in codes.values()) or
                    any((dest / f"t{i:02d}").exists() for i in codes) else "failed"), info
        bad = sorted(i for i, c in codes.items() if c.split()[0] != "0")
        if bad:
            info["failed_tasks"] = bad
        return ("failed" if bad else "completed"), info
    marker = dest / ".molforge_exit"
    log = dest / "log.lammps"
    last_error = ""
    if log.exists():
        for ln in log.read_text(encoding="utf-8", errors="replace").splitlines():
            if ln.startswith("ERROR"):
                last_error = ln.strip()
    if last_error:
        info["lammps_error"] = last_error
    if marker.exists() and marker.read_text(encoding="utf-8", errors="replace").strip():
        code = marker.read_text(encoding="utf-8", errors="replace").split()[0]
        info.update(exit_code=code, source="exit marker")
        return ("completed" if code == "0" and not last_error else "failed"), info
    outs = scheduler_outputs(dest)
    tail = "\n".join(outs[-1].read_text(encoding="utf-8", errors="replace").splitlines()[-15:]) if outs else ""
    if re.search(r"CANCELLED|DUE TO TIME LIMIT", tail):
        src = "scheduler output"
        if "TIME LIMIT" not in tail and not (dest / ".molforge_status").exists():
            # cancelled before the job script got to its status line: 2026-12-26, two jobs the allocation could not
            # cover (running jobs held most of it) were cancelled under the user's own ID one second after starting
            src += ("; cancelled before the job script ran. If you did not cancel it, the allocation may not have "
                    "covered the request (cores x wall time, with your running jobs' requests): check your site's "
                    "balance command")
        info.update(source=src, scheduler_tail=tail)
        return ("timeout" if "TIME LIMIT" in tail else "cancelled"), info
    if (dest / ".molforge_status").exists() or log.exists():
        info["source"] = "no exit marker: the job had not ended when the folder was copied"
        return "running", info
    if outs:
        info.update(source="scheduler output", scheduler_tail=tail)
        return "failed", info
    raise NoResults(f"{dest} has no job output (no log.lammps, exit marker or scheduler output). "
                    "Copy the job folder back from the cluster first; README.txt in the bundle has the command")


def diagnostics(dest: Path, row: dict) -> list[tuple[str, str]]:
    """Compare what the job actually found on the node with what the profile assumed.
    Returns ``(severity, message)``; severity is ok, warning or error."""
    from .detect import BANNER, parse_lammps_help
    out: list[tuple[str, str]] = []
    prov = json.loads(row["provenance"]) if row.get("provenance") else {}
    res = prov.get("resources") or {}
    assumed = set((prov.get("lammps") or {}).get("accelerators") or [])
    hp = dest / "molforge_lmp_help.txt"
    help_text = hp.read_text(encoding="utf-8", errors="replace") if hp.exists() else ""
    if BANNER in help_text:
        li = parse_lammps_help(help_text)
        found = set(li.accelerators)
        out.append(("ok", f"LAMMPS on the compute node: {li.version}; accelerator packages: "
                          f"{', '.join(sorted(found)) or 'none'}" + (f" (GPU API {li.gpu_api})" if li.gpu_api else "")))
        if res.get("gpus"):
            if "gpu" in assumed and "gpu" not in found:
                extra = " It has KOKKOS with a GPU backend; set the accelerator to KOKKOS in the cluster " \
                        "profile." if li.kokkos_gpu else ""
                out.append(("error", "the profile assumed the GPU package, but this LAMMPS build does not have it."
                                     + extra))
            elif "gpu" in found:
                out.append(("ok", "the GPU package the profile inferred from the module name is really there"))
        want = (row.get("lammps_version") or "").strip()
        if want and li.version and want != li.version:
            out.append(("warning", f"the profile recorded LAMMPS '{want}', the job ran '{li.version}'"))
    elif hp.exists():
        first = next((ln for ln in help_text.splitlines() if ln.strip()), "(empty)")
        out.append(("warning", f"`lmp -h` did not run inside the job: {first[:200]}"))
    out += _environment_checks(dest, prov)
    env = dest / "molforge_env.txt"
    if env.exists() and res.get("gpus"):
        et = env.read_text(encoding="utf-8", errors="replace")
        m = re.search(r"\|\s+\d+\s+([A-Za-z][^|]*?)\s+(?:On|Off)\s+\|", et)
        if m:
            out.append(("ok", f"GPU seen by the job: {m.group(1).strip()}"))
        elif "nvidia-smi" in et and re.search(r"not found|failed|No devices", et):
            out.append(("error", "the job asked for a GPU but nvidia-smi found none on the node"))
    log = dest / "log.lammps"
    if log.exists() and res.get("gpus"):
        lt = log.read_text(encoding="utf-8", errors="replace")
        # The GPU package prints "- Using acceleration for <style>:" and its device lines to the screen only,
        # which a batch job sends to the scheduler's output file, not to log.lammps (seen on the user's
        # cluster, 2026-11-18). Read both.
        texts = [lt] + [p.read_text(encoding="utf-8", errors="replace") for p in scheduler_outputs(dest)]
        styles = list(dict.fromkeys(m for t in texts for m in re.findall(r"- Using acceleration for (\S+?):", t)))
        device = next((m for t in texts for m in re.findall(r"^Device \d+: (.+)$", t, re.M)), None)
        # KOKKOS says it differently: "will use up to N GPU(s)" and styles whose neighbour lists are "kokkos_device"
        # (the user's ML-IAP MACE runs, 2026-11-25: "(1) pair mliap/kk ... attributes: full, newton on, kokkos_device")
        kk = list(dict.fromkeys(m for t in texts for m in re.findall(
            r"\(\d+\) (\w+ \S+/kk)\b[^\n]*\n\s+attributes:[^\n]*kokkos_device", t)))
        kk_gpu = any(re.search(r"will use up to [1-9]\d* GPU\(s\)", t) for t in texts)
        if styles:
            out.append(("ok", f"LAMMPS ran {' and '.join(styles)} on the GPU"
                              + (f" ({device.strip()})" if device else "")))
        elif kk and kk_gpu:
            out.append(("ok", f"LAMMPS ran {' and '.join(kk)} on the GPU (KOKKOS device)"))
        elif "Loop time" in lt:
            out.append(("warning", "neither the log nor the scheduler output shows GPU acceleration; the run may "
                                   "have used the CPU only"))
    return out


def _environment_checks(dest: Path, prov: dict) -> list[tuple[str, str]]:
    """Whether the job ran the conda environment its provenance recorded (the hash of ``conda env export``)."""
    from .envprobe import export_sha256
    rec = prov.get("environment") or {}
    f = dest / "molforge_conda_env.yml"
    if rec.get("kind") != "conda" or not f.exists():
        return []
    got = export_sha256(f.read_text(encoding="utf-8", errors="replace"))
    if not got:
        return [("warning", f"`conda env export` did not run inside the job (environment '{rec.get('name')}')")]
    want = rec.get("conda_export_sha256") or ""
    if want and got != want:
        return [("warning", f"the conda environment '{rec.get('name')}' changed since it was probed (export sha256 "
                            f"{got[:12]}, probed {want[:12]}): probe it again so the record matches what ran")]
    return [("ok", f"conda environment '{rec.get('name')}' as probed (export sha256 {got[:12]})")]


def scheduler_outputs(dest: Path) -> list[Path]:
    """The scheduler's output files of a job folder (SLURM ``slurm-<id>.out``, PBS ``<name>.o<id>``, and any
    scheduler plugin's)."""
    from .scheduler import BACKENDS
    globs = dict.fromkeys(g for c in BACKENDS.values() for g in c.output_globs)
    return [p for g in globs for p in sorted(dest.glob(g))]


def import_results(project: Project, job_id: str, source: Path | None = None, log=None) -> dict:
    """Load a job folder that was copied back from the cluster into ``results/<job id>/`` (or from
    ``source``, which is copied there). Updates the job record; returns ``{dest, status, info,
    summary, checks}``. No connection is made."""
    from . import jobs as rj
    say = log or (lambda m: None)
    row = next((j for j in project.jobs() if j["id"] == job_id), None)
    if row is None:
        raise KeyError(f"this project has no job {job_id}")
    dest = project.path("results", job_id)
    if source is not None and Path(source).resolve() != dest.resolve():
        src = Path(source)
        if not src.is_dir():
            raise NoResults(f"{src} is not a folder")
        dest.mkdir(parents=True, exist_ok=True)
        shutil.copytree(src, dest, dirs_exist_ok=True)
    if not dest.is_dir():
        raise NoResults(f"{dest} does not exist. Copy the job folder back from the cluster first; "
                        "README.txt in the bundle has the command")
    _flatten(dest, job_id)
    from .. import citations  # citations.bib with what LAMMPS listed in the job's log
    citations.write_job(project, dest, f"the MolForge job {job_id} ({row['name']})")
    status, info = read_status(dest)
    checks = diagnostics(dest, row)
    changed = check_manifest(project, job_id, dest)
    if changed:
        checks.append(("warning", f"input file(s) differ from the bundle that was exported: {', '.join(changed)} "
                                  "(edited on the cluster, or not the job that was sent); the results are imported"))
        say(f"job {job_id}: inputs changed since export: {', '.join(changed)}")
    summary = rj.summarise(dest, status)
    summary["checks"] = [list(c) for c in checks]
    prov = json.loads(row.get("provenance") or "{}")
    summary.update(_protocol_import(project, row, prov, dest, status, say))
    fields = {"results_dir": dest.relative_to(project.root).as_posix(), "summary": summary}
    jid = dest / ".molforge_jobid"
    number = job_number(jid.read_text(encoding="utf-8", errors="replace")) if jid.exists() else None
    if number:
        fields["scheduler_id"] = number                                       # a job number, never a refusal
    if status in FINAL and not row.get("finished"):
        fields["finished"] = _dt.datetime.now().isoformat(timespec="seconds")
    Job(project, job_id, project.job_dir(row), row["input_hash"]).update(
        status, "results imported: " + json.dumps(info, sort_keys=True)[:400], **fields)
    say(f"job {job_id}: {status} ({info.get('source', '')})")
    if info.get("lammps_error"):
        say(f"  LAMMPS: {info['lammps_error']}")
    for sev, msg in checks:
        say(f"  {sev}: {msg}")
    if row.get("group_id"):
        if prov.get("protocol"):
            from ..protocol.analysis import group_summary as protocol_group_summary
            protocol_group_summary(project, row["group_id"])
        else:
            from ..workflow import group_summary
            group_summary(project, row["group_id"])
    return {"dest": dest, "status": status, "info": info, "summary": summary, "checks": checks}


# --------------------------------------------------------------------------- download (only when the person asks)
# checkpoints stay on the cluster: continue.sh needs them there, the analysis never reads them
SKIP_DOWNLOAD = ("ckpt*.data", "*.tmp", "*.part", "core", "core.[0-9]*")
MAX_DEPTH = 3                                     # job arrays keep their tasks in tNN/ folders
FETCH_LIMIT_GB = 20.0                             # per job (ADR-0056 B1); the largest so far ~10 GB (CP2K restarts)
DISK_MARGIN = 1 << 30                             # leave 1 GB free after a fetch


class FetchRefused(ValueError):
    pass


def _safe_rel(rel: str) -> bool:
    """A name from the cluster that stays inside the results folder: no '..', no absolute or drive paths."""
    parts = rel.split("/")
    return all(p not in ("", ".", "..") and "\\" not in p and ":" not in p for p in parts)


@dataclass
class Downloaded:
    remote_dir: str
    copied: list[str] = field(default_factory=list)
    unchanged: list[str] = field(default_factory=list)
    left_on_cluster: list[str] = field(default_factory=list)
    bytes: int = 0


def _walk(session, rdir: str, rel: str = "", depth: int = 0):
    for e in session.listdir(rdir):
        if e.is_link:
            continue
        if e.is_dir:
            if depth < MAX_DEPTH:
                yield from _walk(session, e.path, f"{rel}{e.name}/", depth + 1)
        else:
            yield f"{rel}{e.name}", e


def _same(local: Path, e) -> bool:
    if not local.is_file():
        return False
    st = local.stat()
    return st.st_size == e.size and abs(st.st_mtime - e.mtime) < 1.0


def download(project: Project, session, job_id: str, checkpoints: bool = False, progress=None, cancelled=None,
             log=None, max_gb: float | None = None) -> Downloaded:
    """Copy a cluster job's folder into ``results/<job id>/`` over ``session`` (the person's own sign-in).

    Files already here with the same size and time are not copied again, so fetching a running job twice copies
    only what changed. Checkpoints stay on the cluster unless ``checkpoints``. ``progress(done, total, name)``
    reports bytes; ``cancelled()`` stops between chunks and leaves no partial file.

    Refused before anything is copied (ADR-0056 B1): more than ``max_gb`` (default ``FETCH_LIMIT_GB``) to copy,
    less free disk than that plus 1 GB, or a name that would land outside ``results/<job id>/``."""
    say = log or (lambda m: None)
    if max_gb is None:
        try:
            max_gb = float(os.environ.get("MOLFORGE_FETCH_MAX_GB") or FETCH_LIMIT_GB)
        except ValueError:
            max_gb = FETCH_LIMIT_GB
    limit = max_gb * 1e9
    row = next((j for j in project.jobs() if j["id"] == job_id), None)
    if row is None or not row.get("profile") or not row.get("remote_dir"):
        raise KeyError(f"job {job_id} is not a cluster job of this project")
    rdir = str(row["remote_dir"])
    if not session.exists(rdir):
        raise NoResults(f"{rdir} does not exist on {row['profile']}. Upload and submit the bundle first "
                        "(README.txt has the commands), or check that the folder was not moved or deleted")
    dest = project.path("results", job_id)
    dest.mkdir(parents=True, exist_ok=True)
    out = Downloaded(rdir)
    todo = []
    for rel, e in _walk(session, rdir):
        if not _safe_rel(rel):
            raise FetchRefused(f"job {job_id}: the cluster folder holds a file named {rel!r}, which would be written "
                               "outside the results folder; nothing was copied")
        name = rel.rsplit("/", 1)[-1]
        if not checkpoints and any(fnmatch.fnmatch(name, pat) for pat in SKIP_DOWNLOAD):
            out.left_on_cluster.append(rel)
        elif _same(dest / rel, e) or (rel == "citations.bib" and (dest / rel).exists()):
            out.unchanged.append(rel)        # citations.bib: rewritten here from the log on import, never re-copied
        else:
            todo.append((rel, e))
    total = sum(e.size for _, e in todo)
    if total > limit:
        big = ", ".join(f"{r} ({e.size / 1e9:.1f} GB)" for r, e in sorted(todo, key=lambda t: -t[1].size)[:3])
        raise FetchRefused(f"job {job_id}: {total / 1e9:.1f} GB to copy, above the {limit / 1e9:.0f} GB limit "
                           f"(largest: {big}); nothing was copied. To copy all of it, fetch with a higher limit: "
                           f"molforge fetch PROJECT {job_id} --max-gb N, or set MOLFORGE_FETCH_MAX_GB")
    free = shutil.disk_usage(dest).free
    if total + DISK_MARGIN > free:
        raise FetchRefused(f"job {job_id}: {total / 1e9:.1f} GB to copy but only {free / 1e9:.1f} GB free on "
                           f"{dest.anchor or dest}; nothing was copied")
    done = 0
    for rel, e in todo:
        local = dest / rel
        cb = None if progress is None else (lambda d, t, rel=rel, base=done: progress(base + d, total, rel))
        session.download(e.path, local, progress=cb, cancelled=cancelled)
        os.utime(local, (e.mtime, e.mtime))      # the cluster's time: the next fetch can tell what changed
        done += e.size
        out.copied.append(rel)
    out.bytes = done
    say(f"job {job_id}: copied {len(out.copied)} file(s) ({done / 1e6:.1f} MB) from {row['profile']}:{rdir}"
        + (f", {len(out.unchanged)} unchanged" if out.unchanged else "")
        + (f", {len(out.left_on_cluster)} checkpoint(s) left on the cluster" if out.left_on_cluster else ""))
    return out


class CleanRefused(ValueError):
    pass


def plan_remote_clean(project: Project, session, job_id: str, profile: ClusterProfile) -> dict:
    """What removing a job's cluster folder would delete (ADR-0056 E2, off unless asked), or why it is refused.
    Only a finished bundle job whose folder is named after it, directly under the profile's job area, and whose
    every file is already copied here (checkpoints aside, which are listed) can be removed."""
    row = next((j for j in project.jobs() if j["id"] == job_id), None)
    if row is None or not is_bundle(row) or not row.get("remote_dir"):
        raise CleanRefused(f"{job_id} is not a cluster bundle job of this project")
    rdir = PurePosixPath(str(row["remote_dir"]))
    area = PurePosixPath(str(profile.workdir))
    if rdir.name != job_id or rdir.parent != area or ".." in rdir.parts or len(area.parts) < 3:
        raise CleanRefused(f"{rdir} is not {area}/{job_id}; MolForge removes only a job's own folder in its job area")
    if row["status"] not in FINAL:
        raise CleanRefused(f"job {job_id} is {row['status']}: fetch it once it has finished")
    if not session.exists(str(rdir)):
        raise CleanRefused(f"{rdir} is not on {profile.alias} (removed already?)")
    if remote_finished(session, row) is not True:
        raise CleanRefused(f"job {job_id} has not written its exit marker on the cluster: it may still be running")
    dest = project.path("results", job_id)
    missing, ckpt, files = [], [], 0
    for rel, e in _walk(session, str(rdir)):
        files += 1
        name = rel.rsplit("/", 1)[-1]
        if any(fnmatch.fnmatch(name, pat) for pat in SKIP_DOWNLOAD):
            ckpt.append(rel)
        elif not _same(dest / rel, e) and rel != "citations.bib":
            missing.append(rel)
    if missing:
        raise CleanRefused(f"job {job_id}: {len(missing)} file(s) on the cluster are not copied here yet "
                           f"({', '.join(missing[:5])}); fetch it first")
    return {"remote_dir": str(rdir), "files": files, "checkpoints": ckpt}


def clean_remote(project: Project, session, job_id: str, profile: ClusterProfile, log=None) -> dict:
    """Remove a job's cluster folder after :func:`plan_remote_clean` allows it. Only when the person asks."""
    plan = plan_remote_clean(project, session, job_id, profile)
    try:
        session.rmtree(plan["remote_dir"])                 # over SFTP: no shell command to quote
    except Exception as e:
        raise CleanRefused(f"{plan['remote_dir']} could not be removed: {e}") from e
    if session.exists(plan["remote_dir"]):
        raise CleanRefused(f"{plan['remote_dir']} is still there after removing it")
    (log or (lambda m: None))(f"job {job_id}: removed {plan['remote_dir']} from {profile.alias} "
                              f"({plan['files']} files, {len(plan['checkpoints'])} checkpoint(s))")
    return plan


def remote_finished(session, row: dict) -> bool | None:
    """True when the job's exit marker exists on the cluster, False while it runs, None if its folder is missing."""
    rdir = PurePosixPath(row["remote_dir"])
    if not session.exists(str(rdir)):
        return None
    if session.exists(str(rdir / ".molforge_exit")):
        return True
    if session.exists(str(rdir / "tasks.json")):          # a job array: finished when every task is
        tasks = [e for e in session.listdir(str(rdir)) if e.is_dir and re.fullmatch(r"t\d+", e.name)]
        return bool(tasks) and all(session.exists(f"{t.path}/.molforge_exit") for t in tasks)
    return False


def fetch_bundle(project: Project, session, job_id: str, checkpoints: bool = False, progress=None,
                 cancelled=None, log=None) -> dict:
    """Download a bundle job (:func:`download`), then import it as Import Results does. Returns the import's
    result with ``downloaded``; a cure job's result also has ``cure`` (its prepared recipe and network) or, for a replica
    network's cure, ``replica_network``."""
    d = download(project, session, job_id, checkpoints, progress, cancelled, log)
    if project.path("system", "cure_jobs", job_id, "recipe.json").exists():
        from ..protocol import networks
        r = networks.import_cure(project, job_id, None, log=log)     # a replica's network is stored, not adopted
    else:
        r = import_results(project, job_id, log=log)
    r["downloaded"] = d
    return r


def unfinished_bundles(project: Project) -> list[dict]:
    """The bundle jobs whose results have not been imported as finished."""
    return [j for j in project.jobs() if is_bundle(j) and j.get("profile") and j.get("remote_dir")
            and j["status"] not in FINAL]


def fetch_finished(project: Project, session_for_alias, job_ids=None, checkpoints: bool = False, progress=None,
                   cancelled=None, log=None) -> list[dict]:
    """Fetch and import every unfinished bundle job (or those in ``job_ids``) whose run has ended on the cluster.
    A job still running or not yet uploaded is reported, not copied. ``session_for_alias(alias)`` gives the
    session, so each cluster is signed in to once."""
    say = log or (lambda m: None)
    rows = unfinished_bundles(project)
    if job_ids is not None:
        rows = [r for r in rows if r["id"] in set(job_ids)]
    out = []
    for row in rows:
        if cancelled is not None and cancelled():
            break
        item = {"job": row["id"], "name": row.get("name")}
        try:
            s = session_for_alias(row["profile"])
            fin = remote_finished(s, row)
            if fin is None:
                item.update(outcome="not on cluster", detail=f"{row['remote_dir']} does not exist")
            elif not fin:
                item.update(outcome="running", detail="no exit marker yet")
            else:
                r = fetch_bundle(project, s, row["id"], checkpoints, progress, cancelled, log)
                item.update(outcome=r["status"], result=r)
        except Exception as e:                       # a failed analysis is reported on the job; the import stands
            item.update(outcome="error", detail=f"{type(e).__name__}: {e}")
        say(f"job {row['id']} ({row.get('name')}): {item['outcome']}"
            + (f" ({item['detail']})" if item.get("detail") else ""))
        out.append(item)
    return out


# --------------------------------------------------------------------------- submit and check, when the person asks
def _row(project: Project, job_id: str) -> dict:
    row = next((j for j in project.jobs() if j["id"] == job_id), None)
    if row is None or not is_bundle(row) or not row.get("profile") or not row.get("remote_dir"):
        raise KeyError(f"job {job_id} is not a cluster bundle of this project")
    return row


def _job(project: Project, row: dict) -> Job:
    return Job(project, row["id"], project.job_dir(row), row["input_hash"])


def ensure_checkpoint(folder: Path, alias: str, session, log=None) -> None:
    """A fairchem bundle (its ``fc_chain.json``) reads the cluster's one copy of its model checkpoint: upload it from
    this PC's Potential Manager the first time (ADR-0050). Nothing for any other bundle."""
    chain_file = Path(folder) / "fc_chain.json"
    if not chain_file.is_file():
        return
    from ..potentials import fc_chain, library
    sha = json.loads(chain_file.read_text(encoding="utf-8")).get("checkpoint_sha256")
    pot = library.get(sha, missing_ok=True) if sha else None
    if pot is None:
        raise FileNotFoundError(f"the bundle's model checkpoint (sha256 {str(sha)[:12]}) is not in this PC's "
                                "Potential Manager, so it cannot be uploaded; import it, or put it on the cluster "
                                "as the bundle's README says")
    fc_chain.upload_checkpoint(session, ClusterProfile.load(alias), pot, log)


def submit_bundle(project: Project, session, job_id: str, log=None, again: bool = False) -> dict:
    """Do what README.txt tells the person to do, over their own sign-in (they pressed Submit): upload the bundle's
    folder to its run folder on the cluster and run its ``submit.sh`` there. The bundle stays a bundle: the same
    files, the same ``.molforge_jobid`` on the cluster, fetched and imported as before. A bundle already submitted
    (its ``.molforge_jobid`` on the cluster names a job) is recorded, not submitted again; one with the same runs as
    another bundle submitted from this project is refused (:class:`~molforge.core.remote.guard.DuplicateRunsError`)
    unless ``again``. Returns ``{job, scheduler_id, already}``."""
    say = log or (lambda m: None)
    row = _row(project, job_id)
    if row["status"] in FINAL:
        raise ValueError(f"job {job_id} has ended ({row['status']}); export it again to run it again")
    folder = project.root / "bundles" / job_id
    if not (folder / "submit.sh").is_file():
        raise FileNotFoundError(f"{folder} has no submit.sh; export the bundle again")
    rdir = PurePosixPath(row["remote_dir"])
    be = backend(row["backend"])
    known = job_number(session.read_text(rdir / ".molforge_jobid") or "") if session.exists(str(rdir)) else None
    if known:
        say(f"job {job_id}: already submitted on {row['profile']} as {be.name} job {known}; not submitted again")
        _job(project, row).update("submitted", f"{be.name} job {known} (bundle, submitted earlier)",
                                  scheduler_id=known)
        _guard.record(project.root / "bundles", job_id, ids=[known])
        return {"job": job_id, "scheduler_id": known, "already": True}
    fp = _guard.check(project.root / "bundles", job_id, again)
    ensure_checkpoint(folder, row["profile"], session, say)
    say(f"job {job_id}: uploading the bundle to {row['profile']}:{rdir}")
    session.makedirs(rdir)
    for f in sorted(folder.iterdir()):
        if f.is_file():
            session.put(f, rdir / f.name)
    r = session.run(f"cd {shlex.quote(str(rdir))} && bash -l submit.sh")
    sid = job_number(session.read_text(rdir / ".molforge_jobid") or "")
    if not sid:
        out = (r.stdout + "\n" + r.stderr).strip()
        _job(project, row).update(row["status"], f"submit.sh did not submit: {out[-300:]}")
        raise RuntimeError(f"submit.sh did not submit job {job_id} (exit {r.exit_status}): {out[-400:]}")
    _guard.record(project.root / "bundles", job_id, fp, ids=[sid], again=again)
    _job(project, row).update("submitted", f"{be.name} job {sid} (bundle, submitted from MolForge)",
                              scheduler_id=sid, started=_dt.datetime.now().isoformat(timespec="seconds"))
    say(f"job {job_id}: submitted as {be.name} job {sid}")
    return {"job": job_id, "scheduler_id": sid, "already": False}


def submit_bundles(project: Project, session, job_ids, log=None, again: bool = False) -> list[dict]:
    """:func:`submit_bundle` for each job, in order. A failure is reported on its item and stops the rest (the
    cause, a wrong account or a full queue, would stop them too). Items: ``{job, scheduler_id, already}`` or
    ``{job, error}``."""
    out = []
    for jid in job_ids:
        try:
            out.append(submit_bundle(project, session, jid, log, again=again))
        except Exception as e:
            out.append({"job": jid, "error": f"{type(e).__name__}: {e}"})
            break
    return out


def check_bundles(project: Project, session_for_alias, job_ids=None, log=None) -> list[dict]:
    """Ask the cluster about the bundle jobs not yet imported (the person asked: signs in), whoever submitted them.
    A bundle submitted by hand is found by its run folder and the job number its ``submit.sh`` left in
    ``.molforge_jobid``; the number is recorded. Pending and running are recorded as the job's status; a job that
    has ended is reported as ready to fetch and keeps its status until Fetch imports it (Fetch Finished takes the
    jobs whose status is not final). Returns one item per job: ``{job, name, outcome, detail, scheduler_id}``."""
    from . import jobs as rj
    say = log or (lambda m: None)
    rows = unfinished_bundles(project)
    if job_ids is not None:
        rows = [r for r in rows if r["id"] in set(job_ids)]
    out = []
    for row in rows:
        item = {"job": row["id"], "name": row.get("name"), "scheduler_id": row.get("scheduler_id")}
        try:
            s = session_for_alias(row["profile"])
            rdir = PurePosixPath(row["remote_dir"])
            if not s.exists(str(rdir)):
                item.update(outcome="not uploaded", detail=f"{rdir} does not exist")
            else:
                sid = row.get("scheduler_id") or job_number(s.read_text(rdir / ".molforge_jobid") or "")
                item["scheduler_id"] = sid
                st, info = rj.query_status(s, {**row, "scheduler_id": sid})
                if not sid and st == "unknown":
                    item.update(outcome="uploaded, not submitted", detail="no .molforge_jobid in the run folder")
                elif st in FINAL:
                    item.update(outcome=f"{st}: ready to fetch", detail=info.get("source") or
                                info.get("scheduler_state", ""))
                else:
                    item.update(outcome=st, detail=info.get("scheduler_state") or info.get("source", ""))
                fields = {"scheduler_id": sid} if sid and sid != row.get("scheduler_id") else {}
                new = st if st in ("pending", "running") else row["status"]
                if fields or new != row["status"]:
                    _job(project, row).update(new, json.dumps(info, sort_keys=True), **fields)
        except Exception as e:
            item.update(outcome="error", detail=f"{type(e).__name__}: {e}")
        say(f"job {row['id']} ({row.get('name')}): {item['outcome']}"
            + (f", job {item['scheduler_id']}" if item.get("scheduler_id") else "")
            + (f" ({item['detail']})" if item.get("detail") else ""))
        out.append(item)
    return out


def _wall_hours(dest: Path) -> float | None:
    """The job's elapsed time (``.molforge_elapsed``, written by the job script), else the longest "Total wall time"
    of its LAMMPS logs (a protocol that switches logs prints it in the last)."""
    el = dest / ".molforge_elapsed"
    if el.exists() and el.read_text(encoding="utf-8").strip().isdigit():
        return int(el.read_text(encoding="utf-8").strip()) / 3600
    best = None
    for f in dest.glob("*.lammps"):
        for m in re.finditer(r"Total wall time: (\d+):(\d+):(\d+)", f.read_text(encoding="utf-8", errors="replace")):
            h = int(m.group(1)) + int(m.group(2)) / 60 + int(m.group(3)) / 3600
            best = h if best is None else max(best, h)
    return best


def _protocol_import(project: Project, row: dict, prov: dict, dest: Path, status: str, say) -> dict:
    """What Import Results adds for a finished job: its measured speeds (registry), its actual SUs (ledger), and for a
    property protocol its analysis (ADR-0023 §4-5). Failures here are reported, never raised: the import stands."""
    out = {}
    if status == "completed" and row.get("profile"):
        from . import speeds
        new = speeds.harvest(row["profile"], dest, row["id"])
        if new:
            say(f"  speeds: {len(new)} measured run(s) added to the registry")
    hours = _wall_hours(dest)
    res = prov.get("resources") or {}
    # every core the job held: MPI tasks x threads per task x nodes (a threaded job, ntasks 1, still holds them all)
    cores = (int(res.get("ntasks") or 0) * max(int(res.get("cpus_per_task") or 1), 1) * max(int(res.get("nodes") or 1), 1)
             if res.get("ntasks") else None)
    if hours is not None and cores:
        from . import allocations
        su = hours * int(cores)
        if res.get("gpus"):
            from .profile import ClusterProfile
            try:
                su = ClusterProfile.load(row["profile"]).su(hours, int(cores), int(res["gpus"]))
            except Exception:                        # no profile here: no GPU rate known
                su = None
        if su is not None:
            allocations.set_actual(row["id"], round(su, 2))
            out["su_actual"] = round(su, 2)
    if prov.get("mace_validation") and status == "completed":
        from ..potentials import mace_validate
        try:
            out["mace_validation"] = mace_validate.compare(dest, prov["mace_validation"])
            say("  MACE validation: " + mace_validate.verdict(out["mace_validation"]))
        except Exception as e:
            out["mace_validation_error"] = f"{type(e).__name__}: {e}"
            say(f"  MACE validation failed: {out['mace_validation_error']}")
    if prov.get("dft") and status in ("completed", "failed"):          # a CP2K bundle (ADR-0045)
        from ..dft import bundle as dftb
        try:
            out["dft"] = dftb.analyse(dest, prov["dft"])
            for ln in dftb.summary_lines(out["dft"]):
                say("  " + ln)
        except Exception as e:
            out["dft_error"] = f"{type(e).__name__}: {e}"
            say(f"  CP2K outputs not read: {out['dft_error']}")
    rec = prov.get("protocol")
    if rec and status == "completed" and rec.get("id") == "noise_pilot":
        from ..properties import feasibility
        try:
            if feasibility.import_pilot(project, dest, rec) is not None:
                say("  noise pilot: recorded for its system (ADR-0028 §4)")
        except Exception as e:
            out["protocol_error"] = f"{type(e).__name__}: {e}"
            say(f"  noise pilot not recorded: {out['protocol_error']}")
    elif rec and status == "completed":
        from ..protocol import analysis
        try:
            res = analysis.analyse_job(dest, rec)
            if res is not None:
                out["protocol_result"] = res
                say(f"  {rec.get('id')} ({rec.get('job')}): analysed")
        except Exception as e:                       # one job's failure must not stop the others
            out["protocol_error"] = f"{type(e).__name__}: {e}"
            say(f"  analysis failed: {out['protocol_error']}")
    return out
