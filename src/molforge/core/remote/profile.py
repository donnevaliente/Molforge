"""Cluster profiles: ``~/.molforge/clusters/<alias>.toml`` (human-editable, never any secret).

``MOLFORGE_HOME`` overrides ``~/.molforge`` (tests always set it, so they never touch the real
home). Everything cluster-specific lives here, entered through Add Cluster or detected; nothing is
hard-coded in MolForge (ADR-0018).
"""
from __future__ import annotations

import re
import tomllib
from dataclasses import asdict, dataclass, field
from pathlib import Path

from .. import home as _home

ALIAS_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,63}$")


def molforge_home() -> Path:
    return _home.molforge_home()


def ssh_dir() -> Path:
    """Where generated keys are written (``MOLFORGE_SSH_DIR`` overrides ``~/.ssh``)."""
    return _home.ssh_dir()


def known_hosts_file() -> Path:
    return molforge_home() / "known_hosts"


@dataclass
class Hop:
    host: str
    port: int = 22
    user: str = ""


@dataclass
class LammpsInstall:
    module_lines: list[str] = field(default_factory=list)   # e.g. ["module load lammps/2Aug2023-gpu"]
    exe: str = "lmp"
    launcher: str = "srun"                                  # srun | mpirun | "" (serial)
    version: str = ""
    packages: list[str] = field(default_factory=list)
    accelerators: list[str] = field(default_factory=list)   # "gpu" | "kokkos" | "omp" | "intel" | "opt"
    gpu_api: str = ""                                       # GPU package API: "cuda" | "opencl" | "hip" | ""
    kokkos_gpu: bool = False                                # KOKKOS built with a CUDA/HIP device backend
    styles: dict[str, list[str]] = field(default_factory=dict)   # category -> style names (from lmp -h)
    launcher_args: list[str] = field(default_factory=list)  # e.g. ["--mpi=pmix"] for srun with a conda Open MPI
    git: str = ""                                           # "branch / commit" from lmp -h "Git info"
    build: dict = field(default_factory=dict)               # compiler, C++ standard, MPI line, accelerator config


ENV_KINDS = ("module", "conda", "custom")
LEGACY_ENV = "module"          # the profile's own `lammps`/`lammps_cpu` (module builds found by detection)


@dataclass
class LammpsEnv:
    """One LAMMPS a job can use (user request 2026-11-25): a module build, a conda environment (its path and the
    binary in it) or a custom binary (its path plus the modules and variables it needs). Packages and styles are
    checked per environment; each job names one, else the profile's default."""
    name: str
    kind: str = "conda"                                     # module | conda | custom
    lammps: LammpsInstall = field(default_factory=LammpsInstall)
    lammps_cpu: LammpsInstall | None = None                 # a CPU build for jobs without GPUs (module builds)
    conda_prefix: str = ""                                  # conda: the environment's path (activated by path)
    conda_exe: str = ""                                     # conda: the conda executable found by the probe
    setup: list[str] = field(default_factory=list)          # lines before activation, e.g. "module load cuda/12.1.1"
    unload: list[str] = field(default_factory=list)         # modules to unload (a default-loaded MPI that conflicts)
    purge: bool = False                                     # `module purge` first (never unless set)
    env_vars: dict[str, str] = field(default_factory=dict)
    mpi: dict = field(default_factory=dict)                 # impl, version, library, from_conda, slurm (from ldd)
    cuda_arch: list[str] = field(default_factory=list)      # e.g. ["sm_80"]: compiled into the binary
    gpus_seen: list[str] = field(default_factory=list)      # nvidia-smi on the probe's node
    python: dict = field(default_factory=dict)              # torch, its CUDA and arch list, mace, cuequivariance
    libraries: dict[str, str] = field(default_factory=dict) # ldd: libtorch, libcudart, libpython ... -> path
    mace_routes: list[str] = field(default_factory=list)    # "libtorch" (pair_style mace) and/or "mliap"
    build_record: dict = field(default_factory=dict)        # molforge_build.json written by MolForge's build script
    conda_export_sha256: str = ""                           # of the normalised `conda env export`
    probed: str = ""                                        # ISO time of the probe whose output was read
    planned: bool = False                                   # defined by the build helper, not yet probed
    notes: list[str] = field(default_factory=list)

    def __post_init__(self):
        if self.kind not in ENV_KINDS:
            raise ValueError(f"environment kind {self.kind!r}: one of {', '.join(ENV_KINDS)}")
        if not ALIAS_RE.match(self.name):
            raise ValueError("environment name: letters, digits, '.', '_' or '-' (max 64), starting with a letter "
                             "or digit")
        if isinstance(self.lammps, dict):
            self.lammps = LammpsInstall(**self.lammps)
        if isinstance(self.lammps_cpu, dict):
            self.lammps_cpu = LammpsInstall(**self.lammps_cpu)

    def label(self) -> str:
        where = {"module": " ".join(m.replace("module load ", "") for m in self.lammps.module_lines) or "modules",
                 "conda": self.conda_prefix, "custom": self.lammps.exe}[self.kind]
        state = " (planned, not probed yet)" if self.planned else ""
        return f"{self.name}: {self.kind} {where}, LAMMPS {self.lammps.version or '?'}{state}"


@dataclass
class ClusterProfile:
    alias: str
    host: str
    user: str
    port: int = 22
    jump: list[Hop] = field(default_factory=list)
    scheduler: str = "slurm"                  # slurm | pbs
    scheduler_version: str = ""
    auth: str = "key"                         # key | agent | password (keyboard-interactive/MFA always allowed)
    key_path: str = ""                        # private key file (passphrase, if any, in the OS keyring)
    workdir: str = ""                         # remote base directory for MolForge jobs (POSIX)
    home: str = ""
    partitions: list[dict] = field(default_factory=list)   # {name, timelimit, nodes, cpus, memory_mb, gres, gpu}
    gpu_partitions: list[str] = field(default_factory=list)
    modules: dict[str, list[str]] = field(default_factory=dict)   # family -> available module names
    lammps: LammpsInstall = field(default_factory=LammpsInstall)
    # optional CPU build for jobs without GPUs, when ``lammps`` is a GPU build that cannot load on CPU nodes
    lammps_cpu: LammpsInstall | None = None
    # shell lines that put ORCA on PATH inside a job (e.g. "module load orca"); given by the user, for QM bundles
    qm_setup: list[str] = field(default_factory=list)
    detected: str = ""                        # ISO time of the last auto-detection
    notes: list[str] = field(default_factory=list)          # probe failures etc., shown in the review form
    # further LAMMPS environments (conda, custom builds); the module build above is the environment "module"
    environments: list[LammpsEnv] = field(default_factory=list)
    default_env: str = ""                     # "" = "module"
    # what the allocation is charged: SUs per core hour (CPU) and per GPU hour (a GPU with its share of cores)
    su_per_core_hour: float = 1.0
    su_per_gpu_hour: float | None = None

    def __post_init__(self):
        if not ALIAS_RE.match(self.alias):
            raise ValueError("alias: letters, digits, '.', '_' or '-' (max 64), starting with a letter or digit")
        self.jump = [h if isinstance(h, Hop) else Hop(**h) for h in self.jump]
        if isinstance(self.lammps, dict):
            self.lammps = LammpsInstall(**self.lammps)
        if isinstance(self.lammps_cpu, dict):
            self.lammps_cpu = LammpsInstall(**self.lammps_cpu)
        self.environments = [e if isinstance(e, LammpsEnv) else LammpsEnv(**e) for e in self.environments]

    # ------------------------------------------------------------------ environments
    def envs(self) -> list[LammpsEnv]:
        """Every environment: the module build (when the profile has one) first, then the others."""
        out = []
        if self.lammps.exe or self.lammps.module_lines or self.lammps.packages:
            out.append(LammpsEnv(LEGACY_ENV, "module", self.lammps, self.lammps_cpu))
        return out + list(self.environments)

    def env(self, name: str = "") -> LammpsEnv:
        """The environment called ``name``; ``""`` means the profile's default."""
        name = name or self.default_env or LEGACY_ENV
        for e in self.envs():
            if e.name == name:
                return e
        if name == LEGACY_ENV:                    # a profile without any LAMMPS yet: an empty module environment
            return LammpsEnv(LEGACY_ENV, "module", self.lammps, self.lammps_cpu)
        raise KeyError(f"cluster profile {self.alias} has no LAMMPS environment {name!r} "
                       f"(it has: {', '.join(e.name for e in self.envs()) or 'none'})")

    def set_env(self, env: LammpsEnv, default: bool = False) -> None:
        """Add or replace an environment (by name); the module environment is stored in ``lammps``."""
        if env.name == LEGACY_ENV:
            self.lammps, self.lammps_cpu = env.lammps, env.lammps_cpu
        else:
            self.environments = [e for e in self.environments if e.name != env.name] + [env]
        if default:
            self.default_env = "" if env.name == LEGACY_ENV else env.name

    def env_dir(self) -> Path:
        """Where the environments' kits (build and probe scripts) and saved conda exports live."""
        return molforge_home() / "clusters" / f"{self.alias}.envs"

    def gpu_partition(self) -> str:
        """The GPU partition jobs use unless they name one: one called "gpu" (where this profile's GPU rate was
        measured), else the first."""
        return sorted(self.gpu_partitions, key=lambda p: (p != "gpu", self.gpu_partitions.index(p)))[0]             if self.gpu_partitions else ""

    def su(self, hours: float, cores: int, gpus: int = 0) -> float | None:
        """The SUs a job of ``hours`` costs: per GPU hour on a GPU partition, else per core hour."""
        if gpus:
            return None if self.su_per_gpu_hour is None else hours * gpus * self.su_per_gpu_hour
        return hours * cores * self.su_per_core_hour

    @property
    def path(self) -> Path:
        return molforge_home() / "clusters" / f"{self.alias}.toml"

    def save(self) -> Path:
        p = self.path
        p.parent.mkdir(parents=True, exist_ok=True)
        import tomli_w  # here, not at the top: an NCMC chain imports this module on a cluster without it
        d = _drop_empty(asdict(self))
        from ..io import atomic
        return atomic.write_text(p, "# MolForge cluster profile (no secrets; credentials live in the OS keyring)\n"
                                 + tomli_w.dumps(d))

    @classmethod
    def load(cls, alias: str) -> ClusterProfile:
        p = molforge_home() / "clusters" / f"{alias}.toml"
        if not p.is_file():
            have = sorted(q.stem for q in p.parent.glob("*.toml")) if p.parent.is_dir() else []
            raise FileNotFoundError(f"no cluster profile {alias!r}; " + (f"there are: {', '.join(have)}" if have else
                                    "none is set up yet (Run › Add Cluster…, or `molforge cluster add`)"))
        return cls(**tomllib.loads(p.read_text(encoding="utf-8")))

    def label(self) -> str:
        via = f" via {' → '.join(h.host for h in self.jump)}" if self.jump else ""
        return f"{self.alias} ({self.user}@{self.host}{via}, {self.scheduler.upper()})"


def list_profiles() -> list[ClusterProfile]:
    d = molforge_home() / "clusters"
    out = []
    for p in sorted(d.glob("*.toml")) if d.exists() else []:
        try:
            out.append(ClusterProfile.load(p.stem))
        except Exception:   # a hand-broken profile must not hide the others
            continue
    return out


def _drop_empty(d):
    """TOML has no null; drop None values recursively (empty strings and lists are kept)."""
    if isinstance(d, dict):
        return {k: _drop_empty(v) for k, v in d.items() if v is not None}
    if isinstance(d, list):
        return [_drop_empty(v) for v in d]
    return d


# --------------------------------------------------------------------------- host field helpers
HOST_RE = re.compile(r"^(?=.{1,253}$)[A-Za-z0-9]([A-Za-z0-9-]*[A-Za-z0-9])?(\.[A-Za-z0-9]([A-Za-z0-9-]*[A-Za-z0-9])?)*$|"
                     r"^\d{1,3}(\.\d{1,3}){3}$|^\[?[0-9A-Fa-f:]+\]?$")


def parse_destination(text: str) -> tuple[str | None, str, int | None]:
    """(user, host, port) from what people paste into a Host field: ``host``, ``user@host``,
    ``host:2222``, ``ssh://user@host:2222``, or a whole ``ssh [-p 2222] [-l user] user@host`` command."""
    t = text.strip()
    user = port = None
    toks = t.split()
    if toks and toks[0].lower() in ("ssh", "ssh.exe"):
        rest, dest = toks[1:], None
        i = 0
        while i < len(rest):
            tok = rest[i]
            if tok in ("-p", "-l") and i + 1 < len(rest):
                if tok == "-p" and rest[i + 1].isdigit():
                    port = int(rest[i + 1])
                elif tok == "-l":
                    user = rest[i + 1]
                i += 2
                continue
            if tok.startswith("-"):
                i += 2 if tok in ("-i", "-J", "-o", "-F", "-L", "-R", "-D", "-b", "-c", "-m", "-E", "-S", "-W") else 1
                continue
            dest = tok
            break
        t = dest or ""
    if t.lower().startswith("ssh://"):
        t = t[6:]
    if "@" in t:
        u, _, t = t.rpartition("@")
        user = user or u
    if t.count(":") == 1:                         # host:port (not an IPv6 address)
        h, _, pt = t.partition(":")
        if pt.isdigit():
            t, port = h, int(pt)
    return user, t.strip().rstrip("/"), port


def host_problem(host: str) -> str | None:
    """Why ``host`` cannot be a host name, or None."""
    if not host:
        return "Enter the login node's host name."
    if any(c.isspace() for c in host):
        return f"The host {host!r} contains spaces. Enter only the host name, e.g. login.cluster.example.edu."
    if not HOST_RE.match(host):
        return (f"{host!r} is not a valid host name. Enter only the name, e.g. login.cluster.example.edu, "
                "without 'https://' or a path.")
    return None


def lookup_problem(host: str, timeout: float = 8.0) -> str | None:
    """None if ``host`` resolves on this PC; otherwise a message that says what to check."""
    import concurrent.futures
    import socket
    with concurrent.futures.ThreadPoolExecutor(1) as ex:
        fut = ex.submit(socket.getaddrinfo, host, 22)
        try:
            fut.result(timeout)
            return None
        except concurrent.futures.TimeoutError:
            return f"Looking up {host!r} took longer than {timeout:.0f} s. Check your network or VPN, then try again."
        except OSError:
            return (f"This PC cannot find a host named {host!r}. Check the spelling: use the full name, e.g. "
                    "login.cluster.example.edu, not a short nickname. If your institution requires a VPN to reach "
                    "the cluster, connect to it first.")
