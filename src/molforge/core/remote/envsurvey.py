"""An existing LAMMPS build on the cluster, found without connecting (user, 2026-11-25: "I have an already compiled
LAMMPS that supports MACE", built in a conda environment in the work folder).

:func:`survey_script` writes a read-only script for the build's folder. It prints:
* the LAMMPS binaries under it;
* the key entries of its ``CMakeCache.txt`` files: packages, KOKKOS architecture, compilers, the Python it was
  configured with (which names the conda environment), the install prefix;
* its git commit;
* the lines of job scripts near it that set up and start LAMMPS (module loads, conda activation, the launcher);
* the user's conda environments (``~/.conda/environments.txt``).

:func:`parse_survey` turns that into a proposed :class:`~.profile.LammpsEnv` (planned, not yet probed); its probe then
says what it really contains. Nothing here connects.
"""
from __future__ import annotations

import re
import shlex

from .profile import LammpsEnv, LammpsInstall

MARK = "### MOLFORGE-SURVEY "
_CACHE_KEYS = (r"CMAKE_(CXX|C|CUDA)_COMPILER|CMAKE_CUDA_HOST_COMPILER|CMAKE_INSTALL_PREFIX|CMAKE_BUILD_TYPE|"
               r"BUILD_(MPI|OMP|SHARED_LIBS)|PKG_[A-Z0-9-]+|Kokkos_(ARCH_[A-Z0-9]+|ENABLE_[A-Z_]+)|"
               r"Python_EXECUTABLE|PYTHON_EXECUTABLE|Python3_EXECUTABLE|MLIAP_ENABLE_PYTHON|CMAKE_PREFIX_PATH|"
               r"MPI_CXX_COMPILER|CUDAToolkit_ROOT|CUDA_TOOLKIT_ROOT_DIR|FFT|GPU_API|GPU_ARCH|Torch_DIR")


def survey_script(name: str, root: str) -> str:
    q = shlex.quote
    return f"""#!/bin/bash
# MolForge survey of an existing LAMMPS build ('{name}' in {root}). It only reads. On a login node:
#     bash survey_{name}.sh > survey_{name}.txt 2>&1
# then bring survey_{name}.txt back to MolForge (molforge cluster env-from-survey).
ROOT={q(root.rstrip('/'))}
sec() {{ echo; echo "{MARK}$1"; }}
sec meta
echo {q('name=' + name)}
echo "root=$ROOT"
echo "date=$(date -Iseconds 2>/dev/null || date)"
echo "host=$(hostname -s 2>/dev/null || hostname)"
[ -d "$ROOT" ] || echo "error=$ROOT is not a folder"
sec binaries
find "$ROOT" -maxdepth 5 \\( -type f -o -type l \\) -name 'lmp*' -perm -u+x 2>/dev/null | grep -v '\\.\\(sh\\|py\\|cmake\\)$' | head -n 20
sec cmakecache
find "$ROOT" -maxdepth 4 -name CMakeCache.txt 2>/dev/null | head -n 5 | while read -r c; do
    echo "--- $c"
    grep -E '^({_CACHE_KEYS})(:[A-Z]+)?=' "$c" | grep -vE '^PKG_[A-Z0-9-]+:BOOL=(OFF|no)$' | grep -vE '^Kokkos_ARCH_[A-Z0-9]+:BOOL=OFF$'
done
sec git
find "$ROOT" -maxdepth 3 -name .git 2>/dev/null | head -n 3 | while read -r g; do
    d=$(dirname "$g"); echo "--- $d"
    git -C "$d" log -1 --format='commit=%H date=%cI refs=%D' 2>&1
    git -C "$d" remote get-url origin 2>&1 | sed 's/^/origin=/'
done
sec scripts
# job scripts near the build that start LAMMPS (not LAMMPS's own examples and packaging scripts), their variable
# assignments, and the setup files they source (followed by name, one level)
PAT='^[[:space:]]*(module |source |\\. |conda |mamba |export |eval |srun |mpirun |mpiexec |[A-Za-z_][A-Za-z0-9_]*=)|lmp'
find "$ROOT" "$(dirname "$ROOT")" -maxdepth 4 -type f \\( -name '*.sh' -o -name '*.slurm' -o -name '*.sbatch' -o -name '*.job' -o -name '*.pbs' \\) 2>/dev/null \\
    | grep -vE '/(examples|cmake|unittest|tools|doc|\\.github|lib|potentials|python)/' | sort -u | head -n 40 | while read -r f; do
    if grep -qE 'lmp|lammps|LMP' "$f" 2>/dev/null; then
        echo "--- $f"
        grep -nE "$PAT" "$f" | head -n 60
        grep -oE '^[[:space:]]*(source|\\.)[[:space:]]+[^[:space:];]+' "$f" | awk '{{print $2}}' | tr -d '"' | while read -r s; do
            b=$(basename "$s")
            find "$(dirname "$ROOT")" -maxdepth 5 -type f -name "$b" 2>/dev/null | head -n 2 | while read -r sf; do
                echo "--- (sourced) $sf"
                grep -nE "$PAT" "$sf" | head -n 60
            done
        done
    fi
done
sec python
find "$ROOT" -maxdepth 4 -name CMakeCache.txt 2>/dev/null | head -n 5 | while read -r c; do
    grep -hE '^(Python|PYTHON|Python3)_EXECUTABLE:' "$c" | cut -d= -f2
done | sort -u | while read -r py; do
    d=$(dirname "$(dirname "$py")")
    echo "python=$py prefix=$d conda=$([ -d "$d/conda-meta" ] && echo yes || echo no) venv=$([ -f "$d/pyvenv.cfg" ] && echo yes || echo no)"
done
sec conda_envs
cat "$HOME/.conda/environments.txt" 2>/dev/null
sec modules_at_login
module -t list 2>&1
sec end
"""


def sections(text: str) -> dict[str, str]:
    out: dict[str, list[str]] = {}
    cur = None
    for ln in (text or "").splitlines():
        if ln.startswith(MARK):
            cur = ln[len(MARK):].strip()
            out[cur] = []
        elif cur is not None:
            out[cur].append(ln)
    return {k: "\n".join(v).strip("\n") for k, v in out.items()}


_ARCH = {"VOLTA70": "sm_70", "TURING75": "sm_75", "AMPERE80": "sm_80", "AMPERE86": "sm_86", "ADA89": "sm_89",
         "HOPPER90": "sm_90"}


def parse_survey(text: str, conda_setup: str = "") -> tuple[LammpsEnv, dict]:
    """The proposed environment and what was read (``cache``, ``binaries``, ``scripts``, ``python``, ``git``).
    ``conda_setup``: the line that provides conda in a job (the profile's conda module), when the job scripts do not
    show one."""
    sec = sections(text)
    if "meta" not in sec:
        raise ValueError("this is not the output of a MolForge survey: run the survey script as written")
    meta = dict(ln.split("=", 1) for ln in sec["meta"].splitlines() if "=" in ln)
    notes = [meta["error"]] if "error" in meta else []
    cache: dict[str, str] = {}
    for ln in sec.get("cmakecache", "").splitlines():
        m = re.match(r"^([A-Za-z0-9_-]+)(?::[A-Z]+)?=(.*)$", ln)
        if m:
            cache.setdefault(m.group(1), m.group(2))
    bins = [b.strip() for b in sec.get("binaries", "").splitlines() if b.strip()]
    prefix = cache.get("CMAKE_INSTALL_PREFIX", "")
    pick = sorted(bins, key=lambda b: (not b.endswith("/lmp"), not (prefix and b.startswith(prefix + "/bin/")),
                                       "/build" not in b, len(b)))
    exe = pick[0] if pick else ""
    pys = [dict(kv.split("=", 1) for kv in ln.split()) for ln in sec.get("python", "").splitlines() if "prefix=" in ln]
    conda_py = next((p for p in pys if p.get("conda") == "yes"), None)
    venv_py = next((p for p in pys if p.get("venv") == "yes"), None)
    scripts = sec.get("scripts", "")
    setup = []
    for ln in scripts.splitlines():
        m = re.match(r"^\d+:\s*(module (?:load|add|unload|purge)\b.*)$", ln)
        if m and m.group(1).strip() not in setup:
            setup.append(m.group(1).strip())
    kind, cprefix = "custom", ""
    if conda_py:
        kind, cprefix = "conda", conda_py["prefix"]
        if not any("conda" in s or "mamba" in s for s in setup) and conda_setup:
            setup.insert(0, conda_setup)
    elif venv_py:
        setup.append(f"source {shlex.quote(venv_py['prefix'] + '/bin/activate')}")
    packages = sorted(k[4:] for k, v in cache.items() if k.startswith("PKG_") and v.upper() in ("ON", "YES", "1"))
    arch = sorted(_ARCH[k[12:]] for k, v in cache.items()
                  if k.startswith("Kokkos_ARCH_") and v.upper() == "ON" and k[12:] in _ARCH)
    kokkos_cuda = cache.get("Kokkos_ENABLE_CUDA", "").upper() == "ON"
    routes = (["libtorch"] if "ML-MACE" in packages else []) + \
             (["mliap"] if {"ML-IAP", "PYTHON"} <= set(packages) and cache.get("MLIAP_ENABLE_PYTHON", "").upper() == "ON"
              else [])
    if not exe:
        notes.append(f"no LAMMPS binary (lmp*) found under {meta.get('root', '?')}")
    if not cache:
        notes.append("no CMakeCache.txt found: packages and build options come only from the probe")
    if not setup:
        notes.append("no job script near the build shows its module lines: add them to the environment if it needs any")
    # the MPI the build was compiled with (its MPI_CXX_COMPILER), and how the user's job scripts start it
    mpicxx = cache.get("MPI_CXX_COMPILER", "").lower()
    built = ("intel-mpi" if re.search(r"intel|impi|oneapi", mpicxx) else "openmpi" if "openmpi" in mpicxx else
             "mvapich2" if "mvapich" in mpicxx else "mpich" if mpicxx else "")
    if built and cprefix and mpicxx.startswith(cprefix.lower()):
        built = ""                                   # the environment's own MPI: the probe's ldd decides
    srun = re.search(r"\bsrun\b((?:\s+--?[\w-]+(?:=\S+)?)*)", scripts)
    args = [a for a in (srun.group(1).split() if srun else []) if a.startswith("--mpi=")]
    launcher = "srun" if srun else "mpirun"
    li = LammpsInstall(exe=exe or "lmp", launcher=launcher, launcher_args=args, packages=packages,
                       accelerators=(["kokkos"] if "KOKKOS" in packages else []) + (["gpu"] if "GPU" in packages else []),
                       kokkos_gpu=kokkos_cuda)
    env = LammpsEnv(name=meta.get("name", "existing"), kind=kind, lammps=li, conda_prefix=cprefix, setup=setup,
                    cuda_arch=arch, mace_routes=routes, planned=True, mpi={"built_with": built} if built else {},
                    notes=[f"found by a survey of {meta.get('root', '?')}; run its probe to confirm", *notes])
    info = {"cache": cache, "binaries": bins, "scripts": scripts, "python": pys, "git": sec.get("git", ""),
            "conda_envs": sec.get("conda_envs", "").splitlines()}
    return env, info
