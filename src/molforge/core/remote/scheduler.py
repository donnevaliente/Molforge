"""SLURM and PBS backends (ADR-0009 ``SchedulerBackend``): render, submit, status, cancel.

Job scripts are Jinja2 templates (``templates/job.<scheduler>.j2``; a project may override them
with ``<project>/templates/job.<scheduler>.j2``). The rendered script is LF-only (sbatch rejects
CRLF) and goes into the staged job folder **before** it is hashed, so the input hash covers it.

Status sources, in order: the live queue (``squeue`` / ``qstat``), then accounting (``sacct`` /
``qstat -x``), then the job's own exit-code marker file ``.molforge_exit`` (accounting may be
disabled, and finished jobs vanish from the queue).
"""
from __future__ import annotations

import re
import shlex
from dataclasses import dataclass, field
from pathlib import Path, PurePosixPath

from jinja2 import ChoiceLoader, DictLoader, Environment, FileSystemLoader, StrictUndefined

from .profile import ClusterProfile

TEMPLATES = Path(__file__).parent / "templates"
FINAL = ("completed", "failed", "cancelled", "timeout")


@dataclass
class Resources:
    partition: str = ""
    nodes: int = 1
    ntasks: int = 1
    cpus_per_task: int = 1
    gpus: int = 0
    walltime_min: int = 60
    mem_mb: int | None = None
    account: str = ""
    qos: str = ""
    extra: list[str] = field(default_factory=list)   # verbatim extra #SBATCH / #PBS lines
    env: str = ""                                     # the LAMMPS environment (profile.env); "" = the default


class MissingAccount(ValueError):
    """A cluster job without the allocation it charges."""


def require_account(res: Resources, what: str = "job") -> None:
    """Every job script MolForge writes names the allocation it charges, a bundle the user submits included
    (user 2026-12-06: no job relies on the cluster's default account)."""
    if not (res.account or "").strip():
        raise MissingAccount(f"name the allocation (account) this {what} is charged to: every job script MolForge "
                             "writes names it")


def walltime(minutes: int) -> str:
    """``minutes`` as a scheduler's ``HH:MM:00`` wall time."""
    h, m = divmod(int(minutes), 60)
    return f"{h:02d}:{m:02d}:00"


def env_for(profile: ClusterProfile, res: Resources):
    """The LAMMPS environment a job uses: the one it names, else the profile's default."""
    return profile.env(res.env)


def install_for(profile: ClusterProfile, res: Resources):
    """The LAMMPS build a job uses: the CPU build for jobs without GPUs when the main one is GPU-only."""
    e = env_for(profile, res)
    return e.lammps_cpu if res.gpus == 0 and e.lammps_cpu is not None else e.lammps


def setup_lines(env, install=None) -> list[str]:
    """The shell lines that make an environment's LAMMPS runnable in a job, in order. Conda: the hook of the conda the
    probe found (or ``conda`` on PATH after the setup lines), then ``conda activate <path>``. Modules are unloaded one
    by one when they conflict; ``module purge`` only when the environment asks for it (user, 2026-11-25)."""
    install = install or env.lammps
    out = ["module purge"] if env.purge else []
    out += [f"module unload {m}" for m in env.unload]
    out += list(env.setup) + list(install.module_lines)
    if env.kind == "conda":
        # the probe's conda (what the setup lines provide), never a login's stale CONDA_EXE or `conda` function
        conda = shlex.quote(env.conda_exe) if env.conda_exe else "$(type -P conda)"
        out += [f'eval "$({conda} shell.bash hook)"', f"conda activate {shlex.quote(env.conda_prefix)}",
                f'export PATH={shlex.quote(env.conda_prefix + "/bin")}:"$PATH"']
    out += [f"export {k}={shlex.quote(v)}" for k, v in env.env_vars.items()]
    return out


def launch_warnings(profile: ClusterProfile, res: Resources) -> list[tuple[str, str]]:
    """What to know about how this environment starts on this request."""
    e = env_for(profile, res)
    out = []
    if res.nodes > 1 and e.mpi.get("from_conda"):
        out.append(("warning", f"'{e.name}' uses the MPI from its conda environment ({e.mpi.get('impl', '?')}). It "
                               "does not know the cluster's network, so a run over several nodes may be slow or fail; "
                               "prefer one node"))
    return out


def accel_flags(profile: ClusterProfile, res: Resources) -> list[str]:
    """Accelerator flags from the **cluster's** detected LAMMPS (never the local binary's)."""
    li = install_for(profile, res)
    if res.gpus > 0:
        if "gpu" in li.accelerators:
            return ["-sf", "gpu", "-pk", "gpu", str(res.gpus)]
        if "kokkos" in li.accelerators and li.kokkos_gpu:
            return ["-k", "on", "g", str(res.gpus), "-sf", "kk", "-pk", "kokkos", "newton", "on", "neigh", "half"]
    if res.cpus_per_task > 1 and "omp" in li.accelerators:
        return ["-sf", "omp", "-pk", "omp", str(res.cpus_per_task)]
    return []


def run_command(profile: ClusterProfile, res: Resources, input_file: str = "in.protocol",
                flags: list[str] | None = None) -> str:
    """The LAMMPS line of a job. ``flags``: accelerator flags instead of the profile's (a style's own advice)."""
    li = install_for(profile, res)
    lmp = [li.exe or "lmp", "-in", input_file, "-log", "log.lammps",          # its citations go into the log
           *(accel_flags(profile, res) if flags is None else flags)]
    if li.launcher == "srun":
        launch = ["srun", *li.launcher_args]
    elif li.launcher == "mpirun":
        launch = ["mpirun", "-np", str(res.ntasks)]
    else:
        launch = []
    return " ".join(shlex.quote(x) for x in [*launch, *lmp])


def help_command(profile: ClusterProfile, res: Resources) -> str:
    """``lmp -h`` as a job step (an MPI build may only start through the scheduler's launcher)."""
    li = install_for(profile, res)
    launch = {"srun": ["srun", *li.launcher_args, "-n", "1"], "mpirun": ["mpirun", "-np", "1"]}.get(li.launcher, [])
    return " ".join(shlex.quote(x) for x in [*launch, li.exe or "lmp", "-h"])


def render_script(profile: ClusterProfile, res: Resources, job_name: str, project_root: Path | None = None,
                  input_file: str = "in.protocol", diagnostics: bool = False, pre_commands: list[str] | None = None,
                  flags: list[str] | None = None, command: str | None = None) -> str:
    """``pre_commands``: shell lines run after the environment is set up and before LAMMPS (for example converting a
    MACE model on the node that runs it); the job stops with that exit code if one fails. ``command``: the job's
    command instead of the LAMMPS line (a fairchem job's stage driver, ADR-0050 step A3)."""
    dirs = [str(project_root / "templates")] if project_root and (project_root / "templates").is_dir() else []
    be = backend(profile.scheduler)
    plugin_tpl = {} if (TEMPLATES / f"job.{be.name}.j2").is_file() else {f"job.{be.name}.j2": be.template}
    env = Environment(loader=ChoiceLoader([FileSystemLoader([*dirs, str(TEMPLATES)]), DictLoader(plugin_tpl)]),
                      undefined=StrictUndefined, keep_trailing_newline=True, autoescape=False)
    tpl = env.get_template(f"job.{profile.scheduler}.j2")
    name = re.sub(r"[^A-Za-z0-9_.-]", "_", job_name)[:64] or "molforge"
    lenv, li = env_for(profile, res), install_for(profile, res)
    lines = setup_lines(lenv, li)
    text = tpl.render(profile=profile, res=res, job_name=name, walltime=walltime(res.walltime_min),
                      module_lines=lines, uses_module=any(re.match(r"module\b", x) for x in lines),
                      env_name=lenv.name, conda_prefix=lenv.conda_prefix if lenv.kind == "conda" else "",
                      pre_commands=pre_commands or [],
                      run_command=command or run_command(profile, res, input_file, flags), diagnostics=diagnostics,
                      exe=li.exe or "lmp", help_command=help_command(profile, res))
    return text.replace("\r\n", "\n")


# --------------------------------------------------------------------------- compatibility
_STYLE_CMDS = {"pair_style": "pair", "bond_style": "bond", "angle_style": "angle", "dihedral_style": "dihedral",
               "improper_style": "improper", "kspace_style": "kspace", "atom_style": "atom"}


def required_styles(script: str) -> dict[str, set[str]]:
    need: dict[str, set[str]] = {}
    for raw in script.splitlines():
        s = raw.split("#", 1)[0].strip()
        if not s:
            continue
        w = s.split()
        if w[0] in _STYLE_CMDS and len(w) > 1:
            cat = _STYLE_CMDS[w[0]]
            names = [w[1]]
            if w[1] == "hybrid" or w[1] == "hybrid/overlay":
                names = [x for x in w[2:] if re.match(r"^[a-z][\w/]*$", x) and not re.match(r"^\d", x)]
            for n in names:
                if n not in ("none", "zero") and "$" not in n:
                    need.setdefault(cat, set()).add(n)
        elif w[0] == "fix" and len(w) > 3:
            need.setdefault("fix", set()).add(w[3])
        elif w[0] == "dump" and len(w) > 3 and "$" not in w[3]:       # dump ID group style ... (netcdf: NETCDF)
            need.setdefault("dump", set()).add(w[3])
        elif w[0] == "minimize":
            need.setdefault("minimize", set())
    return need


def check_compatibility(script: str, profile: ClusterProfile, env: str = "") -> list[tuple[str, str]]:
    """``(severity, message)`` for styles the chosen environment's LAMMPS lacks (errors) — checked before submit."""
    e = profile.env(env)
    li = e.lammps
    out: list[tuple[str, str]] = []
    if not li.styles:
        why = ("it was planned by the build helper and has not been probed yet" if e.planned else
               "it was not probed with lmp -h")
        return [("warning", f"the styles of the cluster's LAMMPS environment '{e.name}' are unknown ({why}); cannot "
                            "check compatibility before submitting")]
    for cat, names in required_styles(script).items():
        have = set(li.styles.get(cat, []))
        if not have:
            continue
        for n in sorted(names):
            if n not in have:
                out.append(("error", f"{cat} style '{n}' is not in the cluster's LAMMPS environment '{e.name}' "
                                     f"({li.exe} {li.version})"))
    return out


# --------------------------------------------------------------------------- backends
class Backend:
    """A batch scheduler (plugin API v1, ``molforge.backends``). Everything MolForge does differently per scheduler
    is here: the job script template, how a job is submitted, followed and cancelled, and what a job bundle and a QM
    bundle write. A plugin sets the class attributes and implements the methods; SLURM and PBS below are built the
    same way."""
    molforge_api = "1.0"
    name = "base"                      # the id stored in a cluster profile: lower case
    label = ""                         # shown in the cluster form, e.g. "SLURM"
    script_name = "job.sh"
    submit_exe = ""                    # the submit program, e.g. "sbatch" (submit.sh checks that it exists)
    directive = ""                     # the job script's directive prefix, e.g. "#SBATCH"
    workdir_var = ""                   # the variable holding the submission folder in a running job
    output_globs: tuple = ()           # the scheduler's own output files in a job folder
    template = ""                      # the LAMMPS job script, a Jinja2 template (built-ins: templates/job.<name>.j2)

    def account_directive(self, account: str) -> str:
        """The job-script line that charges ``account``."""
        raise NotImplementedError

    def bundle_submit(self) -> tuple[str, str]:
        """(shell lines that submit ``script_name`` and set ``$id``, with ``$1`` the account or empty;
        the command that shows the job ``$id`` in the queue), for a bundle's submit.sh. The lines must stop
        the script (exit 1) when the scheduler gives no job number: see ``checked_submit``."""
        raise NotImplementedError

    def queue_command(self, user: str) -> str:
        """The command that lists ``user``'s jobs."""
        raise NotImplementedError

    def qm_header(self, name: str, res: Resources) -> list[str]:
        """The directives of a one-node job (QM, or a model training) with ``res.ntasks`` cores and ``res.gpus``
        GPUs."""
        raise NotImplementedError

    def submit_command(self, remote_dir: PurePosixPath) -> str:
        """The command Submit to Cluster runs (over SSH, by the user's session) to submit the job script in ``remote_dir``."""
        """The command Submit to Cluster runs (over SSH, by the user's session) to submit the job script in ``remote_dir``."""
        raise NotImplementedError

    def parse_submit(self, stdout: str) -> str:
        """The job id in the submit command's output; raises ``RuntimeError`` with the output when there is none (a
        refused submission is never taken for a job)."""
        """The job id in the submit command's output; raises ``RuntimeError`` with the output when there is none (a
        refused submission is never taken for a job)."""
        raise NotImplementedError

    def status_commands(self, job_id: str) -> list[str]:
        """The commands that report a job's state, tried in order (for example the queue, then the accounting record
        of a finished job)."""
        """The commands that report a job's state, tried in order (for example the queue, then the accounting record
        of a finished job)."""
        raise NotImplementedError

    def parse_status(self, cmd_index: int, stdout: str) -> tuple[str, dict] | None:
        """The state in the output of ``status_commands()[cmd_index]`` as (MolForge's state, details), the state one of
        pending, running, completed, failed, cancelled, timeout; None when this output does not say (try the next)."""
        """The state in the output of ``status_commands()[cmd_index]`` as (MolForge's state, details), the state one of
        pending, running, completed, failed, cancelled, timeout; None when this output does not say (try the next)."""
        raise NotImplementedError

    def cancel_command(self, job_id: str) -> str:
        """The command that cancels the job ``job_id``."""
        """The command that cancels the job ``job_id``."""
        raise NotImplementedError


_SLURM_STATE = {"PENDING": "pending", "CONFIGURING": "pending", "REQUEUED": "pending", "RESV_DEL_HOLD": "pending",
                "RUNNING": "running", "COMPLETING": "running", "SUSPENDED": "running", "STAGE_OUT": "running",
                "COMPLETED": "completed", "FAILED": "failed", "NODE_FAIL": "failed", "OUT_OF_MEMORY": "failed",
                "BOOT_FAIL": "failed", "DEADLINE": "timeout", "TIMEOUT": "timeout", "PREEMPTED": "failed",
                "CANCELLED": "cancelled", "REVOKED": "cancelled"}


class Slurm(Backend):
    name = "slurm"
    label = "SLURM"
    script_name = "job.slurm"
    submit_exe = "sbatch"
    directive = "#SBATCH"
    workdir_var = "SLURM_SUBMIT_DIR"
    output_globs = ("slurm-*.out",)

    def account_directive(self, account):
        return f"#SBATCH --account={account}"

    def bundle_submit(self):
        return (checked_submit('sbatch --parsable ${1:+--account="$1"} job.slurm', "^[0-9]+(;[^ ]*)?$")
                + "\nid=${id%%;*}", "squeue -j $id")

    def queue_command(self, user):
        return f"squeue -u {user}"

    def qm_header(self, name, res):
        return [f"#SBATCH --job-name={name}", *([f"#SBATCH --partition={res.partition}"] if res.partition else []),
                *([f"#SBATCH --account={res.account}"] if res.account else []), "#SBATCH --nodes=1",
                f"#SBATCH --ntasks={res.ntasks}", "#SBATCH --cpus-per-task=1",
                *([f"#SBATCH --gres=gpu:{res.gpus}"] if res.gpus else []),
                *([f"#SBATCH --mem={res.mem_mb}M"] if res.mem_mb else []),
                f"#SBATCH --time={walltime(res.walltime_min)}", "#SBATCH --output=slurm-%j.out"]

    def submit_command(self, remote_dir):
        return f"cd {shlex.quote(str(remote_dir))} && sbatch {self.script_name}"

    def parse_submit(self, stdout):
        m = re.search(r"Submitted batch job (\d+)", stdout) or re.match(r"^\s*(\d+)(?:;\S+)?\s*$", stdout)
        if not m:
            raise RuntimeError(f"could not read the job id from sbatch output: {stdout.strip()[:200]}")
        return m.group(1)

    def status_commands(self, job_id):
        q = shlex.quote(job_id)
        return [f'squeue -h -j {q} -o "%i|%T|%M|%R"', f"sacct -n -P -X -j {q} -o JobID,State,ExitCode,Elapsed"]

    def parse_status(self, i, stdout):
        for ln in stdout.splitlines():
            f = ln.strip().split("|")
            if len(f) < 2 or not f[0]:
                continue
            state = f[1].split()[0].upper()        # "CANCELLED by 123" -> CANCELLED
            st = _SLURM_STATE.get(state, "unknown")
            info = {"scheduler_state": state}
            if i == 0:
                info.update(elapsed=f[2] if len(f) > 2 else "", reason=f[3] if len(f) > 3 else "")
            else:
                info.update(exit_code=f[2] if len(f) > 2 else "", elapsed=f[3] if len(f) > 3 else "")
            return st, info
        return None

    def cancel_command(self, job_id):
        return f"scancel {shlex.quote(job_id)}"


def checked_submit(command: str, id_regex: str) -> str:
    """Shell lines that run ``command`` (a submission), set ``$id`` to the job number in its output, and stop
    with the scheduler's own message when there is none. A refused submission is never recorded as a job:
    2026-12-04, a cluster's sbatch printed "Allocation does not have enough SUs" where --parsable puts the
    number, and submit.sh wrote that text to .molforge_jobid as if the job had been submitted."""
    return (f"out=$({command} 2>&1) || true\n"
            f"id=$(printf '%s\\n' \"$out\" | grep -E '{id_regex}' | tail -n 1 || true)\n"
            f"printf '%s\\n' \"$out\" | grep -Ev '{id_regex}' || true\n"
            'if [ -z "$id" ]; then\n'
            '    echo "The scheduler did not accept the job (no job number above): nothing was submitted and nothing '
            'recorded. Fix what it says, then run submit.sh again."\n'
            "    exit 1\n"
            "fi")


_PBS_STATE = {"Q": "pending", "H": "pending", "W": "pending", "T": "pending", "S": "running", "R": "running",
              "E": "running", "B": "running", "X": "completed", "F": "completed", "C": "completed"}


class Pbs(Backend):
    name = "pbs"
    label = "PBS"
    script_name = "job.pbs"
    submit_exe = "qsub"
    directive = "#PBS"
    workdir_var = "PBS_O_WORKDIR"
    output_globs = ("*.o[0-9]*",)

    def account_directive(self, account):
        return f"#PBS -A {account}"

    def bundle_submit(self):
        return checked_submit('qsub ${1:+-A "$1"} job.pbs', r"^[0-9]+(\[\])?(\.[A-Za-z0-9_.-]+)?$"), "qstat $id"

    def queue_command(self, user):
        return f"qstat -u {user}"

    def qm_header(self, name, res):
        return [f"#PBS -N {name}", *([f"#PBS -q {res.partition}"] if res.partition else []),
                *([f"#PBS -A {res.account}"] if res.account else []),
                f"#PBS -l select=1:ncpus={res.ntasks}:mpiprocs={res.ntasks}" + (f":ngpus={res.gpus}" if res.gpus else ""),
                f"#PBS -l walltime={walltime(res.walltime_min)}", "#PBS -j oe"]

    def submit_command(self, remote_dir):
        return f"cd {shlex.quote(str(remote_dir))} && qsub {self.script_name}"

    def parse_submit(self, stdout):
        m = re.search(r"^\s*(\d+(?:\[\])?(?:\.[\w.-]+)?)\s*$", stdout, re.M)
        if not m:
            raise RuntimeError(f"could not read the job id from qsub output: {stdout.strip()[:200]}")
        return m.group(1)

    def status_commands(self, job_id):
        q = shlex.quote(job_id)
        return [f"qstat -f {q}", f"qstat -x -f {q}"]       # -x: finished jobs (PBS Pro)

    def parse_status(self, i, stdout):
        m = re.search(r"job_state\s*=\s*(\w)", stdout)
        if not m:
            return None
        st = _PBS_STATE.get(m.group(1), "unknown")
        ex = re.search(r"Exit_status\s*=\s*(-?\d+)", stdout)
        info = {"scheduler_state": m.group(1)}
        if ex:
            info["exit_code"] = ex.group(1)
            if st == "completed" and int(ex.group(1)) != 0:
                st = "failed"
        return st, info

    def cancel_command(self, job_id):
        return f"qdel {shlex.quote(job_id)}"


BACKENDS: dict[str, type[Backend]] = {"slurm": Slurm, "pbs": Pbs}
_REQUIRED = ("account_directive", "bundle_submit", "queue_command", "qm_header", "submit_command", "parse_submit",
             "status_commands", "parse_status", "cancel_command")


def _same(a, b) -> bool:
    return a is b or (a.__module__, a.__qualname__) == (b.__module__, b.__qualname__)


def register_backend(cls) -> str:
    """Add a scheduler class (plugin API v1); returns its name."""
    name = getattr(cls, "name", "")
    if not re.match(r"^[a-z][a-z0-9_]*$", name or "") or name == "base":
        raise ValueError(f"{cls.__name__}: name {name!r} must be a lower-case identifier of its own")
    if name in BACKENDS and not _same(BACKENDS[name], cls):
        raise ValueError(f"{cls.__name__}: a scheduler named {name!r} exists already")
    missing = [m for m in _REQUIRED if getattr(cls, m) is getattr(Backend, m)]
    if missing:
        raise ValueError(f"{cls.__name__} does not implement {', '.join(missing)}")
    if not cls.template.strip() or not cls.submit_exe or not cls.script_name:
        raise ValueError(f"{cls.__name__} needs template, submit_exe and script_name")
    BACKENDS[name] = cls
    return name


def backend(name: str) -> Backend:
    if name not in BACKENDS:
        from ..plugins import load
        load()
    try:
        return BACKENDS[name]()
    except KeyError:
        raise ValueError(f"no scheduler {name!r} (have: {', '.join(sorted(BACKENDS))}); a scheduler plugin may be "
                         "disabled: Window › Plugins") from None


def names() -> list[str]:
    return list(BACKENDS)


def choices() -> list[tuple[str, str]]:
    """(label, name) of every scheduler, for the cluster form."""
    from ..plugins import load
    load()
    return [(c.label or n.upper(), n) for n, c in BACKENDS.items()]
