"""LAMMPS environments detected without connecting (user, 2026-11-25).

MolForge writes a probe script for one environment (:func:`probe_script`). The person runs it on the cluster
(on a login node, or as a short job on a GPU node, where a CUDA build can start) and brings its output back.
:func:`parse_probe` reads that output into a :class:`~.profile.LammpsEnv`:

* ``lmp -h``: version, git commit, packages, styles, accelerators, compiler and MPI lines;
* ``ldd`` on the binary and on ``liblammps.so``: which MPI, CUDA runtime, libtorch and Python it loads;
* the MPI's own report and ``srun --mpi=list``: whether ``srun`` can start it (else ``mpirun``);
* ``nvidia-smi`` and the CUDA architectures compiled into the binary;
* the Python packages a MACE route needs (torch and its CUDA build, mace-torch, cuEquivariance, the lammps module);
* ``conda env export`` (its normalised sha256 goes into every run's provenance) and MolForge's build record.

:func:`import_probe` stores the result in the cluster profile; :func:`anonymise` turns an output into a test
fixture. No function here opens a connection.
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import re
import shlex

from .detect import BANNER, parse_lammps_help
from .profile import ClusterProfile, LammpsEnv

PROBE_VERSION = 1
MARK = "### MOLFORGE-PROBE "
# the path of liblammps.so in `ldd` output (paths may contain spaces)
_LIBLAMMPS_SED = r"""'s/^[[:space:]]*liblammps[^ ]* => \(.*\) (0x.*/\1/p'"""

_PY = r'''
import json, sys
out = {"python": sys.version.split()[0], "executable": sys.executable}
for mod in ("torch", "mace", "e3nn", "cuequivariance", "cuequivariance_torch", "cupy", "numpy", "lammps", "cython",
            "scipy", "rdkit"):
    try:
        m = __import__(mod)
        out[mod] = str(getattr(m, "__version__", "?"))
    except Exception as e:
        out[mod] = None
try:                    # the library behind the module starts (the NCMC worker drives LAMMPS through it)
    from lammps import lammps as _lmp
    _l = _lmp(cmdargs=["-log", "none", "-screen", "none", "-nocite"])
    out["lammps_lib"] = _l.version()
    out["lammps_lib_styles"] = {k: bool(_l.has_style(c, n)) for k, (c, n) in
                                {"dihedral fourier": ("dihedral", "fourier"), "fix external": ("fix", "external")}.items()}
    _l.close()
except Exception as e:
    out["lammps_lib"] = None
    out["lammps_lib_error"] = repr(e)[:300]
try:
    import torch
    out["torch_cuda"] = torch.version.cuda
    out["cuda_available"] = bool(torch.cuda.is_available())
    out["arch_list"] = torch.cuda.get_arch_list() if torch.cuda.is_available() else []
    out["devices"] = [torch.cuda.get_device_name(i) for i in range(torch.cuda.device_count())]
except Exception:
    pass
# fairchem (ADR-0050): versions, and the names lmp_fc and MolForge's job config call, checked without weights
import importlib.metadata as _md
for dist in ("fairchem-core", "fairchem-lammps"):
    try:
        out[dist.replace("-", "_")] = _md.version(dist)
    except Exception:
        out[dist.replace("-", "_")] = None
if out.get("fairchem_core"):
    import inspect, shutil
    api = {"lmp_fc_path": shutil.which("lmp_fc")}
    for key, mod, name, params in (
            ("load_predict_unit", "fairchem.core.units.mlip_unit", "load_predict_unit",
             ("path", "device", "inference_settings")),
            ("inference_settings", "fairchem.core.units.mlip_unit.api.inference", "InferenceSettings",
             ("tf32", "merge_mole", "compile", "activation_checkpointing", "internal_graph_gen_version",
              "external_graph_gen")),
            ("lammps_fc", "fairchem.lammps.lammps_fc", "run_lammps_with_fairchem",
             ("predictor", "lammps_input_path", "task_name", "charge", "spin"))):
        try:
            obj = getattr(__import__(mod, fromlist=[name]), name)
            missing = [x for x in params if x not in inspect.signature(obj).parameters]
            api[key] = True if not missing else "missing " + ", ".join(missing)
        except Exception as e:
            api[key] = repr(e)[:300]
    out["fairchem_api"] = api
try:                    # which libstdc++ the imports above loaded (the system's is too old for conda's libraries)
    out["libstdcxx"] = sorted({ln.split()[-1] for ln in open("/proc/self/maps") if "libstdc++" in ln})
except OSError:
    pass
print(json.dumps(out))
'''


def probe_script(env: LammpsEnv) -> str:
    """The bash probe for ``env``'s definition (kind, conda path, binary, setup lines). It only reads."""
    q = shlex.quote
    setup = []
    if env.purge:
        setup.append("module purge")
    setup += [f"module unload {m}" for m in env.unload] + list(env.setup) + list(env.lammps.module_lines)
    run_setup = "".join(f"echo {q('+ ' + s)}\n{s} 2>&1\n" for s in setup)
    meta = "".join(f"echo {q('setup=' + s)}\n" for s in env.setup + env.lammps.module_lines)
    meta += "".join(f"echo {q('unload=' + m)}\n" for m in env.unload)
    meta += "".join(f"echo {q(f'env={k}={v}')}\n" for k, v in env.env_vars.items())
    exports = "".join(f"export {k}={q(v)}\n" for k, v in env.env_vars.items())
    conda = ""
    if env.kind == "conda":
        # The conda the setup lines put on PATH (`type -P`: not a shell function from a login's `conda init`, and not
        # a stale CONDA_EXE from it; seen on the user's cluster 2026-11-25, where CONDA_EXE named an older Anaconda)
        conda = f"""echo "conda_exe_at_login=${{CONDA_EXE:-}}"
CONDA_CMD=$(type -P conda || type -P mamba || type -P micromamba || true)
[ -n "$CONDA_CMD" ] || CONDA_CMD={q(env.conda_exe) if env.conda_exe else '""'}
echo "conda_cmd=$CONDA_CMD"
if [ -z "$CONDA_CMD" ]; then
    echo "error=no conda on PATH: add the line that provides it (for example a conda module) to the setup"
else
    eval "$("$CONDA_CMD" shell.bash hook)" 2>&1
    conda activate {q(env.conda_prefix)} 2>&1
    echo "activate_rc=$?"
    export PATH={q(env.conda_prefix + '/bin')}:"$PATH"     # the environment's own python and lmp first
    echo "conda_exe=$CONDA_CMD"
    echo "conda_prefix=${{CONDA_PREFIX:-}}"
    echo "python_path=$(type -P python)"
fi
"""
    exe = env.lammps.exe or "lmp"
    return f"""#!/bin/bash
# MolForge LAMMPS environment probe (version {PROBE_VERSION}) for '{env.name}' ({env.kind}).
# It only reads: it lists modules, runs `lmp -h`, `ldd`, the MPI's and nvidia-smi's reports, imports the Python
# packages and exports the conda environment. Run it on the cluster and bring the output back to MolForge:
#     bash {probe_name(env)}.sh > {probe_name(env)}.txt 2>&1
# A CUDA build only starts where the GPU driver is (a GPU node): then submit {probe_name(env)}.slurm instead.
sec() {{ echo; echo "{MARK}$1"; }}
t() {{ if command -v timeout >/dev/null 2>&1; then timeout "$@"; else shift; "$@"; fi; }}
sec meta
echo "probe_version={PROBE_VERSION}"
echo {q('name=' + env.name)}
echo {q('kind=' + env.kind)}
echo {q('prefix=' + env.conda_prefix)}
echo {q('exe=' + exe)}
echo "purge={'1' if env.purge else '0'}"
{meta}echo "date=$(date -Iseconds 2>/dev/null || date)"
echo "uname=$(uname -srm)"
echo "host=$(hostname -s 2>/dev/null || hostname)"
echo "slurm_job=${{SLURM_JOB_ID:-}}"
if ! type module >/dev/null 2>&1; then [ -r /etc/profile ] && . /etc/profile; fi
sec modules_before
module -t list 2>&1
sec setup
{run_setup}{conda}{exports}echo "LD_LIBRARY_PATH=${{LD_LIBRARY_PATH:-}}"
sec modules_after
module -t list 2>&1
sec exe
P=$(command -v {q(exe)} 2>/dev/null)
echo "path=$P"
[ -n "$P" ] && echo "real=$(readlink -f "$P")"
sec lmp_help
if [ -n "$P" ]; then
    for form in plain nopmi mpirun; do
        case $form in
            plain) t 120 "$P" -h > .molforge_probe_help 2>&1 ;;
            nopmi) t 120 env -u I_MPI_PMI_LIBRARY -u I_MPI_PMI -u PMI_FD -u PMI_RANK -u PMI_SIZE -u PMI_JOBID "$P" -h > .molforge_probe_help 2>&1 ;;
            mpirun) t 120 mpirun -np 1 "$P" -h > .molforge_probe_help 2>&1 ;;
        esac
        if grep -q "{BANNER}" .molforge_probe_help; then echo "form=$form"; break; fi
        echo "failed_form=$form"; tail -n 5 .molforge_probe_help
    done
    grep -q "{BANNER}" .molforge_probe_help && cat .molforge_probe_help
    rm -f .molforge_probe_help
fi
sec ldd
if [ -n "$P" ]; then
    ldd "$P" 2>&1
    LIB=$(ldd "$P" 2>/dev/null | sed -n {_LIBLAMMPS_SED} | head -n 1)
    if [ -n "$LIB" ]; then echo "--- $LIB"; ldd "$LIB" 2>&1; fi
fi
sec mpi
for c in mpirun mpiexec srun; do echo "which_$c=$(command -v $c 2>/dev/null)"; done
t 30 mpirun --version 2>&1 | head -n 5
command -v mpichversion >/dev/null 2>&1 && t 30 mpichversion 2>&1 | head -n 20
command -v ompi_info >/dev/null 2>&1 && t 60 ompi_info --parsable 2>/dev/null | grep -iE "^mca:(ess|pmix|schizo|plm|ras):" | grep -iE "slurm|pmix" | head -n 20
command -v srun >/dev/null 2>&1 && t 30 srun --mpi=list 2>&1 | head -n 20
sec cuda
command -v nvidia-smi >/dev/null 2>&1 && t 30 nvidia-smi --query-gpu=name,compute_cap,driver_version --format=csv,noheader 2>&1 | head -n 8
command -v nvcc >/dev/null 2>&1 && nvcc --version 2>&1 | tail -n 2
for f in "$P" "${{LIB:-}}"; do
    [ -n "$f" ] || continue
    if command -v cuobjdump >/dev/null 2>&1; then
        t 120 cuobjdump --list-elf "$f" 2>/dev/null | grep -oE "sm_[0-9]+" | sort -u | sed "s|^|elf |"
    fi
    t 120 strings -a "$f" 2>/dev/null | grep -oE "\\bsm_[0-9]{{2,3}}\\b" | sort -u | sed "s|^|strings |"
done
sec python
PY={q(env.conda_prefix + '/bin/python') if env.kind == 'conda' else 'python'}
[ -x "$PY" ] || PY=$(type -P python)
if [ -n "$PY" ]; then
t 300 "$PY" - <<'MOLFORGE_PY' 2>&1 | tail -n 1
{_PY.strip()}
MOLFORGE_PY
fi
sec conda_export
{'conda env export -p ' + q(env.conda_prefix) + ' 2>&1' if env.kind == 'conda' else 'true'}
sec build_record
for f in {q(env.conda_prefix + '/molforge_build.json') if env.conda_prefix else '""'} "$(dirname "$(dirname "${{P:-/x/x}}")")/molforge_build.json"; do
    [ -n "$f" ] && [ -r "$f" ] && {{ cat "$f"; break; }}
done
sec end
"""


def probe_name(env: LammpsEnv) -> str:
    return f"probe_{env.name}"


def probe_job(env: LammpsEnv, profile: ClusterProfile, account: str, partition: str = "", minutes: int = 15,
              gpu: bool = True) -> str:
    """The probe as a SLURM job on one GPU (a CUDA build needs the GPU driver of a GPU node), or on one core of a CPU
    node (``gpu=False``: a CPU build)."""
    part = partition or (profile.gpu_partition() if gpu else "")
    return f"""#!/bin/bash
#SBATCH --job-name=molforge-probe-{env.name}
{f'#SBATCH --partition={part}' + chr(10) if part else ''}#SBATCH --account={account}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
{'#SBATCH --gres=gpu:1' + chr(10) if gpu else ''}#SBATCH --time={minutes // 60:02d}:{minutes % 60:02d}:00
#SBATCH --output=slurm-%j.out
cd "${{SLURM_SUBMIT_DIR:-$PWD}}"
bash {probe_name(env)}.sh > {probe_name(env)}.txt 2>&1
"""


# --------------------------------------------------------------------------- parsing (pure)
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


def _kv(block: str) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for ln in block.splitlines():
        if "=" in ln and re.match(r"^[A-Za-z_][\w]*=", ln):
            k, v = ln.split("=", 1)
            out.setdefault(k, []).append(v)
    return out


def export_sha256(text: str) -> str:
    """sha256 of a ``conda env export`` without its ``name:`` and ``prefix:`` lines (they say where, not what);
    "" when the text is not an export."""
    if "dependencies:" not in (text or ""):
        return ""
    keep = [ln.rstrip() for ln in text.splitlines()
            if ln.strip() and not re.match(r"^(name|prefix):", ln)]
    return hashlib.sha256("\n".join(keep).encode()).hexdigest()


def _modules(block: str) -> list[str]:
    """Module names from ``module -t list`` (one per line; Lmod and Tcl modules)."""
    mods = []
    for ln in block.splitlines():
        s = re.sub(r"\s*(\(L\)|<L>|\(D\))\s*$", "", ln.strip())
        if re.fullmatch(r"[\w.+-]+(/[\w.+-]+)*", s) and not s.startswith("No"):
            mods.append(s)
    return mods


def parse_ldd(block: str) -> dict[str, str]:
    """``ldd`` lines -> {soname: path or "not found"} (first occurrence wins)."""
    out: dict[str, str] = {}
    for ln in block.splitlines():
        m = re.match(r"\s*(\S+)\s+=>\s+(not found|.+?)(?:\s+\(0x[0-9a-fA-F]+\))?\s*$", ln)
        if m:
            out.setdefault(m.group(1), m.group(2).strip())
    return out


def classify_mpi(libs: dict[str, str], prefix: str, mpi_block: str) -> dict:
    """Which MPI the binary loads, from where, and whether ``srun`` can start it."""
    so = next((k for k in libs if re.match(r"libmpi\.so", k)), None)
    if so is None:
        return {"impl": "none", "library": "", "from_conda": False, "slurm": False, "srun_mpi": ""}
    path = libs[so]
    low = path.lower()
    # not a bare "ompi": it is in ".../compilers/intel/mpi/..." (the user's cluster, 2026-11-25)
    if so.startswith("libmpi.so.40") or re.search(r"open-?mpi|(^|/)ompi", low):
        impl = "openmpi"
    elif "mvapich" in low:
        impl = "mvapich2"
    elif re.search(r"intel|impi|oneapi", low):
        impl = "intel-mpi"
    else:
        impl = "mpich"
    from_conda = bool(prefix and path.startswith(prefix.rstrip("/") + "/")) or "/envs/" in path or "conda" in low
    plugins = set()
    m = re.search(r"MPI plugin types are\.*\s*\n(.*?)(?:\n\S|\Z)", mpi_block, re.S)
    for ln in (m.group(1) if m else mpi_block).splitlines():
        w = ln.strip().split()
        if w and re.fullmatch(r"(pmix(_v\d+)?|pmi2|cray_shasta|none)", w[0]):
            plugins.add(w[0].split("_")[0])
    ompi_slurm = bool(re.search(r"mca:(ess|plm|ras):slurm", mpi_block)) or "mca:pmix" in mpi_block
    mpich_pmi = bool(re.search(r"configure(?: options)?:[^\n]*(--with-pmi|--with-slurm|--with-pm=slurm)",
                               mpi_block, re.I))
    srun_mpi, slurm = "", False
    if impl in ("intel-mpi", "mvapich2") and not from_conda:
        slurm = True                       # the cluster's own MPI: its module points it at the scheduler
    elif impl == "openmpi" and ompi_slurm and "pmix" in plugins:
        slurm, srun_mpi = True, "pmix"
    elif impl == "mpich" and mpich_pmi and "pmi2" in plugins:
        slurm, srun_mpi = True, "pmi2"
    elif impl == "mpich" and not from_conda:
        slurm = True
    ver = re.search(r"(Open MPI|MPICH Version:|Intel\(R\) MPI Library[^\n]*?Version)\s*[:\s]*([\d.]+)", mpi_block)
    return {"impl": impl, "library": path, "from_conda": from_conda, "slurm": slurm, "srun_mpi": srun_mpi,
            "srun_plugins": sorted(plugins), "version": ver.group(2) if ver else ""}


def _build_info(help_text: str) -> tuple[str, dict]:
    git = re.search(r"Git info \(([^)]*)\)", help_text)
    info = {}
    for key, rx in (("compiler", r"^Compiler:\s*(.+)$"), ("cxx_standard", r"^C\+\+ standard:\s*(.+)$"),
                    ("mpi", r"^MPI v[\d.]+:\s*(.+)$"), ("os", r"^OS:\s*(.+)$"),
                    ("kokkos_api", r"^KOKKOS package API:\s*(.+)$"),
                    ("kokkos_precision", r"^KOKKOS package precision:\s*(.+)$"),
                    ("kokkos_version", r"^Kokkos library version:\s*(.+)$"),
                    ("gpu_api", r"^GPU package API:\s*(.+)$"), ("gpu_precision", r"^GPU package precision:\s*(.+)$")):
        m = re.search(rx, help_text, re.M)
        if m:
            info[key] = m.group(1).strip()
    return (git.group(1).strip() if git else ""), info


def parse_probe(text: str, base: LammpsEnv | None = None) -> LammpsEnv:
    """The environment a probe's output describes. ``base``: the definition the probe was written from (its setup,
    unloads and variables are kept); otherwise the definition is read back from the output."""
    sec = sections(text)
    if "meta" not in sec:
        raise ValueError("this is not the output of a MolForge environment probe (no meta section); run the probe "
                         "script as written and bring back everything it printed")
    if "end" not in sec:
        # the user's cluster, 2026-12-17: the output was copied back while the probe job was still running (it stopped
        # after the MPI section); reading it would record a half-seen environment
        last = list(sec)[-1]
        raise ValueError(f"this probe output stops after its '{last}' section, without the end marker: the probe "
                         "was still running when it was copied, or it was stopped. Wait until the probe job has "
                         "left the queue (squeue), then copy its output again")
    meta = _kv(sec["meta"])
    first = lambda k, d="": (meta.get(k) or [d])[0]
    if base is not None:
        env = LammpsEnv(**{**base.__dict__})
    else:
        env = LammpsEnv(name=first("name"), kind=first("kind", "conda"), conda_prefix=first("prefix"),
                        setup=[s for s in meta.get("setup", []) if s], unload=meta.get("unload", []),
                        purge=first("purge") == "1",
                        env_vars=dict(v.split("=", 1) for v in meta.get("env", []) if "=" in v))
    # what the definition knew before the probe: the MPI the build was compiled with, and the launcher the user's own
    # job scripts use (a survey of an existing build)
    built_with = env.mpi.get("built_with", "")
    known_args = list(env.lammps.launcher_args)
    notes: list[str] = []
    if first("probe_version") != str(PROBE_VERSION):
        notes.append(f"probe version {first('probe_version', '?')}; this MolForge reads version {PROBE_VERSION}")
    setup = _kv(sec.get("setup", ""))
    for e in setup.get("error", []):
        notes.append(e)
    if env.kind == "conda":
        if (setup.get("activate_rc") or ["1"])[0] != "0":
            notes.append(f"`conda activate {env.conda_prefix}` failed on the probe's node: see the setup section")
        env.conda_exe = (setup.get("conda_exe") or [env.conda_exe])[0]
    exe = _kv(sec.get("exe", ""))
    path = (exe.get("path") or [""])[0]
    help_block = sec.get("lmp_help", "")
    li = env.lammps
    if BANNER in help_block:
        parsed = parse_lammps_help(help_block[help_block.index("Large-scale"):])
        parsed.git, parsed.build = _build_info(help_block)
        parsed.module_lines = list(li.module_lines)
        parsed.exe = path if env.kind != "module" else (li.exe or path.rsplit("/", 1)[-1])
        li = parsed
        form = (_kv(help_block).get("form") or ["plain"])[0]
        if form != "plain":
            notes.append(f"`lmp -h` only ran with MPI start-up bypassed ({form}); jobs start it with the launcher")
    elif not path:
        notes.append(f"the LAMMPS binary '{li.exe or 'lmp'}' was not found after the setup lines")
    else:
        tail = "\n".join(help_block.splitlines()[-5:])
        if re.search(r"libcuda\.so|libnvidia|CUDA driver", help_block):
            notes.append("LAMMPS could not start here: it needs the GPU driver, which only GPU nodes have. Submit "
                         "the probe as a job on a GPU node (the .slurm file next to it)")
        else:
            notes.append(f"`{path} -h` did not run: {tail[:300]}")
        li.exe = li.exe or path
    libs = parse_ldd(sec.get("ldd", ""))
    missing = sorted(k for k, v in libs.items() if v == "not found")
    if missing:
        notes.append(f"ldd: not found on the probe's node: {', '.join(missing)}"
                     + (" (the GPU driver library: run the probe on a GPU node)"
                        if any(m.startswith(("libcuda.so", "libnvidia")) for m in missing) else ""))
    env.libraries = {k: v for k, v in libs.items()
                     if re.match(r"lib(mpi|torch|c10|cudart|cuda\.|cufft|cublas|python|kokkos|lammps|gomp|iomp)", k)}
    env.mpi = {**classify_mpi(libs, env.conda_prefix, sec.get("mpi", "")), **({"built_with": built_with} if built_with else {})}
    before = _modules(sec.get("modules_before", ""))
    if env.kind == "conda" and env.mpi["impl"] != "none" and not env.mpi["from_conda"] and env.mpi["impl"] != built_with:
        fam = {"intel-mpi": ("intel-mpi", "impi", "intelmpi"), "openmpi": ("openmpi",), "mpich": ("mpich",),
               "mvapich2": ("mvapich2",)}[env.mpi["impl"]]
        clash = [m for m in before if m.split("/")[0].lower() in fam]
        mpi_block = sec.get("mpi", "")
        own = re.search(r"^which_mpirun=(.*)$", mpi_block, re.M)
        if clash and own and env.conda_prefix and own.group(1).startswith(env.conda_prefix.rstrip("/") + "/"):
            env.unload = sorted(set(env.unload) | set(clash))
            notes.append(f"the binary loads {env.mpi['library']} from the module {', '.join(clash)} (loaded at login), "
                         "not the MPI of its conda environment: jobs now unload it. Probe again to confirm")
            # what the job will load once the module is unloaded: the environment's own MPI
            ompi = "Open MPI" in mpi_block or "mca:" in mpi_block
            lib = f"{env.conda_prefix}/lib/" + ("libmpi.so.40" if ompi else "libmpi.so.12")
            env.mpi = {**classify_mpi({lib.rsplit("/", 1)[1]: lib}, env.conda_prefix, mpi_block),
                       "loaded_at_probe": env.mpi["library"]}
    if env.kind != "module":
        if env.mpi["impl"] == "none":
            li.launcher, li.launcher_args = "", []
        elif env.mpi["slurm"]:
            li.launcher, li.launcher_args = "srun", ([f"--mpi={env.mpi['srun_mpi']}"] if env.mpi["srun_mpi"] else [])
            if built_with and env.mpi["impl"] == built_with and known_args:
                li.launcher_args = known_args            # how the user's own job scripts start this build
        else:
            li.launcher, li.launcher_args = "mpirun", []
            notes.append(f"jobs start LAMMPS with mpirun: its MPI ({env.mpi['impl']}, {env.mpi['library']}) gives no "
                         "sign that srun can start it")
    else:
        li.launcher = li.launcher or "srun"
    cuda = sec.get("cuda", "")
    env.gpus_seen = [ln.strip() for ln in cuda.splitlines()          # nvidia-smi: name, compute capability, driver
                     if re.fullmatch(r"[^,]+,\s*\d+\.\d+,\s*[\d.]+", ln.strip())]
    env.cuda_arch = sorted({m for m in re.findall(r"^(?:elf|strings) (sm_\d+)$", cuda, re.M)})
    py = sec.get("python", "").strip().splitlines()
    try:
        env.python = json.loads(py[-1]) if py else {}
    except json.JSONDecodeError:
        env.python = {"error": py[-1][:300]}
        notes.append(f"the Python check failed: {py[-1][:200]}")
    pyexe = env.python.get("executable") or ""
    if env.kind == "conda" and pyexe and env.conda_prefix and not pyexe.startswith(env.conda_prefix.rstrip("/") + "/"):
        notes.append(f"the Python checked was {pyexe}, not the environment's: its packages were not seen")
    login = (setup.get("conda_exe_at_login") or [""])[0]
    if env.kind == "conda" and login and env.conda_exe and login != env.conda_exe:
        notes.append(f"your login sets CONDA_EXE to {login}; jobs use {env.conda_exe}, the conda the setup lines provide")
    exp = sec.get("conda_export", "")
    env.conda_export_sha256 = export_sha256(exp)
    if env.kind == "conda" and not env.conda_export_sha256:
        notes.append("`conda env export` gave no environment; runs will not record its hash")
    rec = sec.get("build_record", "").strip()
    try:
        env.build_record = json.loads(rec) if rec else {}
    except json.JSONDecodeError:
        env.build_record = {}
    pairs = set(li.styles.get("pair", []))
    routes = []
    if "mace" in pairs or "mace/kk" in pairs:
        routes.append("libtorch")
    if ("mliap" in pairs or "mliap/kk" in pairs) and "PYTHON" in li.packages and env.python.get("mace"):
        routes.append("mliap")
    env.mace_routes = routes
    if env.python.get("fairchem_core") or env.build_record.get("route") == "fairchem":
        notes += [f"fairchem: {x}" for x in fairchem_problems(env)]
    env.lammps = li
    env.probed = first("date") or _dt.datetime.now().isoformat(timespec="seconds")
    env.planned = not li.styles
    env.notes = notes
    return env


def fairchem_problems(env: LammpsEnv) -> list[str]:
    """What stops ``env`` from running UMA through ``lmp_fc`` (ADR-0050), from its probe; empty when nothing does."""
    py = env.python or {}
    out = []
    if not py.get("fairchem_core"):
        out.append("fairchem-core is not installed")
    if not py.get("fairchem_lammps"):
        out.append("fairchem-lammps is not installed")
    if not py.get("cuda_available"):
        out.append("torch sees no GPU (probe it on a GPU node)")
    if not py.get("lammps_lib"):
        out.append("LAMMPS's Python module does not start" + (f": {py['lammps_lib_error']}"
                                                              if py.get("lammps_lib_error") else ""))
    sys_libstdcxx = [x for x in py.get("libstdcxx") or [] if x.startswith(("/lib64/", "/usr/lib"))]
    if sys_libstdcxx:
        out.append(f"the system's {sys_libstdcxx[0]} was loaded, not the environment's: write the kit again and run "
                   "'bash -l build.sh fetch' (it adds the environment's activation scripts)")
    elif not (py.get("lammps_lib_styles") or {}).get("fix external"):
        out.append("the LAMMPS library has no fix external")
    api = py.get("fairchem_api") or {}
    if py.get("fairchem_core") and not api.get("lmp_fc_path"):
        out.append("lmp_fc is not on PATH")
    for k in ("load_predict_unit", "inference_settings", "lammps_fc"):
        if py.get("fairchem_core") and api.get(k) is not True:
            out.append(f"{k}: {api.get(k, 'not checked')}")
    return out


# --------------------------------------------------------------------------- storing and fixtures
def import_probe(profile: ClusterProfile, text: str, default: bool = False, save: bool = True) -> LammpsEnv:
    """Read a probe's output into ``profile`` (adding or replacing that environment); keeps the raw output and the
    conda export beside the profile (``<alias>.envs/``)."""
    meta = _kv(sections(text).get("meta", ""))
    name = (meta.get("name") or [""])[0]
    base = next((e for e in profile.environments if e.name == name), None)
    env = parse_probe(text, base)
    d = profile.env_dir()
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{env.name}.probe.txt").write_text(text, encoding="utf-8", newline="\n")
    exp = sections(text).get("conda_export", "")
    if export_sha256(exp):
        (d / f"{env.name}.conda.yml").write_text(exp + "\n", encoding="utf-8", newline="\n")
    profile.set_env(env, default=default)
    if save:
        profile.save()
    return env


def anonymise(text: str, profile: ClusterProfile) -> str:
    """A probe output with the user name, host names and home folder replaced, for a test fixture."""
    meta = _kv(sections(text).get("meta", ""))
    node = (meta.get("host") or [""])[0]
    out = text
    for real, fake in ((profile.home, "/home/user"), (profile.host, "cluster.example.org"),
                       *([(node, "node001")] if node else [])):
        if real:
            out = out.replace(real, fake)
    if profile.user:
        out = re.sub(rf"(?<![\w-]){re.escape(profile.user)}(?![\w-])", "user", out)
    return out
