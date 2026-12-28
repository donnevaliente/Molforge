"""Cluster auto-detection (ADR-0018 §5): read-only probes, then pure parsers.

Every probe is optional: a failure becomes a note in the profile's review form, never an error.
The raw command outputs are kept (``RemoteSession.transcript``) so ``molforge cluster record``
can save them as test fixtures after the first real connection.
"""
from __future__ import annotations

import datetime as _dt
import re

from .profile import ClusterProfile, LammpsInstall

MODULE_FAMILIES = {
    "lammps": ("lammps",),
    "cuda": ("cuda", "cudatoolkit", "nvhpc"),
    "amber": ("amber", "ambertools"),
    "mpi": ("openmpi", "intel-mpi", "intelmpi", "impi", "mpich", "mvapich2", "cray-mpich", "hpcx"),
    "python": ("python", "anaconda", "miniforge", "miniconda", "conda", "mamba"),
}

# --------------------------------------------------------------------------- probe commands
SLURM_VERSION = "sinfo --version"
SLURM_PARTITIONS = 'sinfo -h -o "%P|%l|%D|%c|%m|%G"'
SLURM_NODES = 'sinfo -h -N -o "%N|%G|%P"'
PBS_VERSION = "qstat --version"
PBS_QUEUES = "qstat -Q"
PBS_NODES = "pbsnodes -a"
MODULES = "module -t avail 2>&1"
PATHS = 'printf "HOME=%s|SCRATCH=%s|WORK=%s\\n" "$HOME" "$SCRATCH" "$WORK"'
# Common per-user scratch/work locations when $SCRATCH/$WORK are unset (generic HPC conventions):
# the first existing, writable one becomes the default job folder (editable in the form).
WORKDIRS = ('for d in "$SCRATCH" "$WORK" "/scratch/$USER" "/work/$USER" "/scratch/users/$USER" '
            '"/gpfs/scratch/$USER" "/lustre/scratch/$USER"; do [ -n "$d" ] && [ -d "$d" ] && [ -w "$d" ] '
            '&& echo "$d"; done; true')


def is_scratch(path: str) -> bool:
    return bool(re.search(r"(^|/)(scratch|tmp)(/|$)", path, re.I))


def prefer_work(found: list[str], work_env: str = "") -> list[str]:
    """Order writable job-folder candidates: a work/project area first, scratch last (scratch areas are
    commonly purged, so results could vanish before they are fetched; decision 2026-11-16)."""
    return sorted(dict.fromkeys(found), key=lambda d: (is_scratch(d), d.rstrip("/") != work_env.rstrip("/")))


# Executables a LAMMPS module puts on PATH (names vary: lmp, lmp_mpi, lmp_intel_cpu_intelmpi, ...)
LMP_EXES = "compgen -c lmp | sort -u"
BANNER = "Large-scale Atomic/Molecular"
# Running an MPI-built lmp on a login node can abort in MPI_Init: a module may point Intel MPI at
# the scheduler's PMI library (I_MPI_PMI_LIBRARY), which only works inside a job. "-h" needs no
# MPI, so the probe retries as a singleton with those variables unset, then through mpirun.
HELP_FORMS = ("{exe} -h",
              "env -u I_MPI_PMI_LIBRARY -u I_MPI_PMI -u PMI_FD -u PMI_RANK -u PMI_SIZE -u PMI_JOBID {exe} -h",
              "mpirun -np 1 {exe} -h")


# --------------------------------------------------------------------------- parsers (pure)
def parse_version(text: str) -> str:
    m = re.search(r"(\d+\.\d+(?:\.\d+)*)", text or "")
    return m.group(1) if m else ""


def _minutes(limit: str) -> int | None:
    """SLURM time limit ([D-]HH:MM:SS, MM:SS, 'infinite') → minutes."""
    s = (limit or "").strip()
    if not s or s in ("infinite", "UNLIMITED", "n/a"):
        return None
    days = 0
    if "-" in s:
        d, s = s.split("-", 1)
        days = int(d)
    parts = [int(x) for x in s.split(":")]
    while len(parts) < 3:
        parts.insert(0, 0)
    h, m, sec = parts[-3:]
    return days * 1440 + h * 60 + m + (1 if sec else 0)


def _gpu_count(gres: str) -> int:
    n = 0
    for g in (gres or "").split(","):
        m = re.match(r"gpu(?::[\w.-]+)?:(\d+)", g.strip())
        if m:
            n += int(m.group(1))
    return n


def _gpu_types(gres: str) -> list[str]:
    return [m.group(1) for g in (gres or "").split(",") if (m := re.match(r"gpu:([A-Za-z][\w.-]*):\d+", g.strip()))]


def parse_slurm_partitions(text: str) -> list[dict]:
    out = []
    for ln in (text or "").splitlines():
        f = ln.strip().split("|")
        if len(f) < 6 or not f[0]:
            continue
        name = f[0].rstrip("*")
        mem = re.sub(r"\D.*", "", f[4])
        out.append({"name": name, "default": f[0].endswith("*"), "timelimit_min": _minutes(f[1]),
                    "nodes": int(f[2]) if f[2].isdigit() else None,
                    "cpus": int(re.sub(r"\D.*", "", f[3]) or 0) or None,
                    "memory_mb": int(mem) if mem else None, "gres": f[5] if f[5] != "(null)" else "",
                    "gpus_per_node": _gpu_count(f[5]), "gpu_types": _gpu_types(f[5])})
    return out


def parse_slurm_gpu_partitions(text: str) -> list[str]:
    parts: list[str] = []
    for ln in (text or "").splitlines():
        f = ln.strip().split("|")
        if len(f) >= 3 and _gpu_count(f[1]) > 0:
            p = f[2].rstrip("*")
            if p not in parts:
                parts.append(p)
    return parts


def parse_pbs_queues(text: str) -> list[dict]:
    out = []
    lines = [ln for ln in (text or "").splitlines() if ln.strip()]
    for ln in lines:
        if ln.startswith(("Queue", "-----")) or set(ln.strip()) <= {"-", " "}:
            continue
        f = ln.split()
        if f:
            out.append({"name": f[0], "default": False, "timelimit_min": None, "nodes": None, "cpus": None,
                        "memory_mb": None, "gres": "", "gpus_per_node": 0, "gpu_types": []})
    return out


def parse_pbsnodes_gpus(text: str) -> dict[str, int]:
    """node -> GPU count from ``pbsnodes -a`` (PBS Pro ``resources_available.ngpus`` or Torque ``gpus``)."""
    out, node = {}, None
    for ln in (text or "").splitlines():
        if ln and not ln[0].isspace():
            node = ln.strip()
            continue
        m = re.match(r"\s+(?:resources_available\.ngpus|gpus)\s*=\s*(\d+)", ln)
        if m and node:
            out[node] = int(m.group(1))
    return {k: v for k, v in out.items() if v > 0}


def parse_modules(text: str) -> dict[str, list[str]]:
    """Terse ``module -t avail`` output (Lmod or Tcl Environment Modules) → module names per family."""
    found: dict[str, list[str]] = {k: [] for k in MODULE_FAMILIES}
    for ln in (text or "").splitlines():
        s = ln.strip()
        if not s or s.endswith(":") or s.startswith(("-", "Lmod", "Use ", "If ", "Where:", "  ")):
            continue
        name = re.sub(r"\((?:default|D|L)\)$", "", s).strip()
        base = name.split("/")[0].lower()
        for fam, keys in MODULE_FAMILIES.items():
            if base in keys or any(base.startswith(k + "-") for k in keys):
                if name not in found[fam]:
                    found[fam].append(name)
    return {k: v for k, v in found.items() if v}


def parse_lammps_help(text: str) -> LammpsInstall:
    """Parse ``lmp -h`` exactly as for the local binary (ADR-0007): version, packages, accelerators, styles."""
    li = LammpsInstall()
    m = re.search(r"Large-scale Atomic/Molecular Massively Parallel Simulator - (.+)", text or "")
    li.version = m.group(1).strip() if m else ""
    # "List of individual style options" (29 Aug 2024) or "Lists of individual styles" (30 Sep 2026 develop)
    m = re.search(r"Installed packages:\s*\n(.*?)\n\s*\n(?:Lists? of|$)", text or "", re.S)
    if m:
        li.packages = m.group(1).split()
    acc = []
    if "GPU" in li.packages:
        acc.append("gpu")
    if "KOKKOS" in li.packages:
        acc.append("kokkos")
    if "OPENMP" in li.packages:
        acc.append("omp")
    if "INTEL" in li.packages:
        acc.append("intel")
    if "OPT" in li.packages:
        acc.append("opt")
    li.accelerators = acc
    g = re.search(r"GPU package API:\s*(\w+)", text or "")
    k = re.search(r"KOKKOS package API:\s*([^\n]+)", text or "")
    li.gpu_api = g.group(1).lower() if g else ""
    li.kokkos_gpu = bool(k and re.search(r"\b(CUDA|HIP|SYCL)\b", k.group(1)))
    styles: dict[str, list[str]] = {}
    # each "* Pair styles:" heading, then its names: after a blank line (29 Aug 2024) or directly (30 Sep 2026
    # develop, where a trailing * marks a style a plugin provides and "(none)" an empty list)
    for sec in re.finditer(r"\* ([A-Za-z]+) styles:?[ \t]*\n(.*?)(?=\n\s*\n\s*\* |\n\s*\n[A-Z]|\Z)", text or "", re.S):
        styles[sec.group(1).lower()] = [n.rstrip("*") for n in sec.group(2).split() if n != "(none)"]
    li.styles = styles
    return li


_MONTHS = {m: i for i, m in enumerate(("jan", "feb", "mar", "apr", "may", "jun", "jul", "aug", "sep", "oct",
                                         "nov", "dec"), 1)}


def _module_date(name: str) -> tuple[int, int, int]:
    """(year, month, day) from a LAMMPS release name in a module (29Aug2024, 2Aug2023, stable_2Aug2023)."""
    m = re.search(r"(\d{1,2})([A-Za-z]{3})(\d{4})", name)
    if m and m.group(2).lower() in _MONTHS:
        return int(m.group(3)), _MONTHS[m.group(2).lower()], int(m.group(1))
    m = re.search(r"(20\d\d)[.-]?(\d\d)?", name)
    return (int(m.group(1)), int(m.group(2) or 0), 0) if m else (0, 0, 0)


def choose_lammps_module(mods: list[str], want_gpu: bool) -> str | None:
    """The newest LAMMPS release; among builds of it, a GPU (CUDA/HIP/Kokkos) one if the cluster has GPU
    partitions, else a CPU one. The form lists every module, so this is only the default."""
    if not mods:
        return None
    gpu = lambda m: bool(re.search(r"cuda|hip|kokkos|gpu", m, re.I))
    return max(mods, key=lambda m: (_module_date(m), gpu(m) == want_gpu, m))


def _exe_rank(name: str) -> tuple:
    """Prefer the plain names, then MPI builds, then anything else lmp*."""
    order = ["lmp", "lmp_mpi", "lmp_gpu", "lmp_kokkos_cuda_mpi"]
    return (order.index(name) if name in order else len(order), name)


def _quiet_run(session, cmd: str, timeout: float = 120) -> tuple[str, str]:
    """(stdout, stderr) of a probe that may legitimately fail (alternative launch forms): no note on failure."""
    try:
        r = session.run(cmd, timeout=timeout)
    except Exception as e:
        return "", f"{type(e).__name__}: {e}"
    return r.stdout or "", r.stderr or ""


GPU_DRIVER_MISSING = re.compile(r"error while loading shared libraries: (libcuda|libnvidia|libamdhip|libhsa)", re.I)


def _lammps_help(session, mod: str | None, exe_hint: str | None, list_exes) -> dict:
    """Find the module's LAMMPS executable and its ``-h`` output. Returns found (executables on PATH),
    exe, out (``-h`` text or None), form (the launch form that worked) and gpu_driver_missing (a GPU
    build that cannot load on this node because the GPU driver library is only on GPU nodes)."""
    load = f"module load {mod} && " if mod else ""
    found = [x for x in (list_exes(f"{load}{LMP_EXES}") or "").split() if re.fullmatch(r"lmp[\w.+-]*", x)]
    res = {"found": found, "exe": exe_hint or (sorted(found, key=_exe_rank) or ["lmp"])[0], "out": None,
           "form": None, "gpu_driver_missing": False}
    for cand in dict.fromkeys([*([exe_hint] if exe_hint else []), *sorted(found, key=_exe_rank), "lmp", "lmp_mpi"]):
        if found and cand not in found and cand != exe_hint:
            continue                                     # not on PATH: don't probe it
        for form in HELP_FORMS:
            out, err = _quiet_run(session, f"{load}{form.format(exe=cand)}")
            if BANNER in out:
                res.update(out=out, exe=cand, form=form)
                return res
            if GPU_DRIVER_MISSING.search(err):
                res.update(exe=cand, gpu_driver_missing=True)
                break                                   # no launch form can load a missing driver
    return res


def parse_paths(text: str) -> dict[str, str]:
    out = {}
    for part in (text or "").strip().split("|"):
        if "=" in part:
            k, v = part.split("=", 1)
            if v.strip():
                out[k.strip()] = v.strip()
    return out


# --------------------------------------------------------------------------- probe runner
def detect(session, profile: ClusterProfile, lammps_module: str | None = None) -> ClusterProfile:
    """Run the read-only probes and fill ``profile`` in place. Failures become ``profile.notes``."""
    notes: list[str] = []

    def probe(cmd: str, timeout: float = 60):
        try:
            r = session.run(cmd, timeout=timeout)
        except Exception as e:
            notes.append(f"`{cmd}` failed: {type(e).__name__}: {e}")
            return None
        if not r.ok and not r.stdout.strip():
            notes.append(f"`{cmd}` exited {r.exit_status}: {(r.stderr or '').strip()[:200]}")
            return None
        return r.stdout

    paths = parse_paths(probe(PATHS) or "")
    profile.home = paths.get("HOME", profile.home)
    if not profile.workdir:
        work = [ln.strip() for ln in (probe(WORKDIRS) or "").splitlines() if ln.strip().startswith("/")]
        work = prefer_work(work, paths.get("WORK") or "")
        base = (work[0] if work else "") or paths.get("HOME") or ""
        profile.workdir = f"{base.rstrip('/')}/molforge" if base else ""
        if work and is_scratch(work[0]):
            notes.append(f"jobs go under a scratch area ({profile.workdir}); many clusters purge old scratch files, "
                         "so fetch results promptly or change the job folder")
        if not work and base:
            notes.append(f"no scratch or work folder found; jobs go under your home ({profile.workdir}). "
                         "Home quotas are often small: change the job folder if your cluster has a scratch area")
    v = probe(SLURM_VERSION)
    if v and "slurm" in v.lower():
        profile.scheduler, profile.scheduler_version = "slurm", parse_version(v)
        profile.partitions = parse_slurm_partitions(probe(SLURM_PARTITIONS) or "")
        profile.gpu_partitions = parse_slurm_gpu_partitions(probe(SLURM_NODES) or "") or \
            [p["name"] for p in profile.partitions if p["gpus_per_node"]]
    else:
        v = probe(PBS_VERSION)
        if v:
            profile.scheduler, profile.scheduler_version = "pbs", parse_version(v)
            profile.partitions = parse_pbs_queues(probe(PBS_QUEUES) or "")
            gpus = parse_pbsnodes_gpus(probe(PBS_NODES) or "")
            if gpus:
                notes.append(f"{len(gpus)} PBS node(s) report GPUs; choose the GPU queue in the form")
        else:
            notes.append("neither SLURM (sinfo) nor PBS (qstat) answered; set the scheduler by hand")
    profile.modules = parse_modules(probe(MODULES) or "")
    mod = lammps_module or choose_lammps_module(profile.modules.get("lammps", []), bool(profile.gpu_partitions))
    if mod or profile.lammps.exe:
        launcher = "srun" if profile.scheduler == "slurm" else "mpirun"

        def install(help_res, module) -> LammpsInstall:
            li = parse_lammps_help(help_res["out"])
            li.exe, li.module_lines, li.launcher = help_res["exe"], ([f"module load {module}"] if module else []), launcher
            if help_res["form"] not in (None, HELP_FORMS[0]):
                notes.append(f"`{li.exe} -h` only ran on the login node with MPI start-up bypassed "
                             f"(`{help_res['form'].split(' {exe}')[0].split()[0]}`): the module points MPI at the "
                             "scheduler, which only works inside a job. Jobs launch it with the scheduler as usual")
            return li

        h = _lammps_help(session, mod, profile.lammps.exe or None, probe)
        profile.lammps_cpu = None
        if h["out"]:
            profile.lammps = install(h, mod)
        elif h["gpu_driver_missing"]:
            # A GPU build needs the GPU driver library, which only GPU nodes have. Read the styles from the CPU
            # build of the same release; keep the GPU build for GPU jobs and the CPU build for CPU-only jobs.
            sib = choose_lammps_module([m for m in profile.modules.get("lammps", [])
                                        if _module_date(m) == _module_date(mod or "")], want_gpu=False)
            hc = _lammps_help(session, sib, None, probe) if sib and sib != mod else None
            if hc and hc["out"]:
                cpu = install(hc, sib)
                gpu = parse_lammps_help(hc["out"])
                gpu.launcher = launcher
                gpu.exe, gpu.module_lines = h["exe"], [f"module load {mod}"]
                kokkos = bool(re.search(r"kokkos", mod or "", re.I))
                if kokkos:
                    gpu.accelerators = sorted({*gpu.accelerators, "kokkos"})
                    gpu.kokkos_gpu = True
                else:
                    gpu.accelerators = sorted({*gpu.accelerators, "gpu"})
                    gpu.gpu_api = "cuda" if re.search(r"cuda", mod or "", re.I) else "hip"
                profile.lammps, profile.lammps_cpu = gpu, cpu
                notes.append(f"`{mod}` is a GPU build: it needs the GPU driver library, which only GPU nodes have, so "
                             f"it cannot start on the login node. Its styles were read from the CPU build of the same "
                             f"release (`{sib}`), which CPU-only jobs use. The "
                             f"{'KOKKOS' if kokkos else 'GPU'} package is inferred from the module name; the first "
                             "GPU job confirms it")
            else:
                notes.append(f"`{mod}` is a GPU build that cannot start on the login node (no GPU driver there), "
                             "and no CPU build of the same release was found; choose a CPU module in the form, or "
                             "set the executable and accelerators by hand")
        else:
            notes.append(f"could not run LAMMPS after `module load {mod}` (executables on PATH: "
                         f"{', '.join(h['found']) or 'none starting with lmp'}); set the module and executable in the form")
    profile.detected = _dt.datetime.now().isoformat(timespec="seconds")
    profile.notes = notes
    return profile
