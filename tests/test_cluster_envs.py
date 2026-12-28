"""Cluster LAMMPS environments (user, 2026-11-25): several per profile, checked per environment, detected by a probe
the user runs, conda job scripts, the build helper, and MACE validated against local ASE. No test connects."""
from __future__ import annotations

import json
import re
import shutil
import socket
import subprocess
from pathlib import Path

import numpy as np
import pytest

from molforge.core import tools
from molforge.core.remote import buildenv, envprobe
from molforge.core.remote.detect import parse_lammps_help
from molforge.core.remote.profile import ClusterProfile, LammpsEnv, LammpsInstall
from molforge.core.remote.scheduler import Resources, check_compatibility, launch_warnings, render_script

FIX = Path(__file__).parent / "fixtures" / "remote"
SYNTH = FIX / "probe_conda_synthetic.txt"
BASH = shutil.which("bash")


def _profile() -> ClusterProfile:
    li = parse_lammps_help((FIX / "lmp_h_29Aug2024u4_linux_intelmpi.txt").read_text(encoding="utf-8"))
    li.exe, li.launcher, li.module_lines = "lmp_mpi", "srun", ["module load lammps/29Aug2024"]
    return ClusterProfile(alias="mock", host="login.example.edu", user="alice", home="/home/alice",
                          workdir="/work/alice/molforge", scheduler="slurm", lammps=li, gpu_partitions=["gpu4", "gpu"],
                          partitions=[{"name": "single", "default": True}],
                          modules={"cuda": ["cuda/11.6.0", "cuda/12.1.1", "cuda/13.0.2"], "python": ["conda/23.11.0"],
                                   "mpi": ["mpich/4.1", "openmpi/4.1.6 <L>"]},
                          su_per_gpu_hour=64.0)


def _synthetic_env() -> LammpsEnv:
    return envprobe.parse_probe(SYNTH.read_text(encoding="utf-8"))


# ------------------------------------------------------------------------------------------------------ the profile
def test_environments_are_kept_per_profile_and_the_module_build_is_one_of_them():
    p = _profile()
    assert [e.name for e in p.envs()] == ["module"] and p.env().lammps.exe == "lmp_mpi"
    env = _synthetic_env()
    p.set_env(env, default=True)
    p.save()
    q = ClusterProfile.load("mock")
    assert [e.name for e in q.envs()] == ["module", "mace-libtorch"] and q.env().name == "mace-libtorch"
    assert q.env("module").lammps.module_lines == ["module load lammps/29Aug2024"]
    assert q.env("mace-libtorch").lammps.styles == env.lammps.styles and q.env("mace-libtorch").mpi == env.mpi
    with pytest.raises(KeyError, match="no LAMMPS environment 'nope'"):
        q.env("nope")
    assert q.gpu_partition() == "gpu" and q.su(0.5, 16, 1) == 32.0 and q.su(2, 16) == 32.0


def test_styles_are_checked_against_the_job_s_environment():
    p = _profile()
    p.set_env(_synthetic_env())
    script = "pair_style mace no_domain_decomposition\npair_coeff * * m.model-lammps.pt C H O\nrun 0\n"
    assert any("'mace' is not in the cluster's LAMMPS environment 'module'" in m for _, m in check_compatibility(script, p))
    assert check_compatibility(script, p, "mace-libtorch") == []
    lj = "pair_style lj/cut/coul/long 10.0\nrun 0\n"
    assert any("environment 'mace-libtorch'" in m for _, m in check_compatibility(lj, p, "mace-libtorch"))


def test_a_conda_job_script_activates_the_environment_and_starts_it_with_its_mpi():
    p = _profile()
    env = _synthetic_env()
    p.set_env(env)
    res = Resources(partition="gpu", ntasks=1, cpus_per_task=16, gpus=1, account="acct", env="mace-libtorch")
    text = render_script(p, res, "v", diagnostics=True, pre_commands=["python -m convert m.model"],
                         flags=["-k", "on", "g", "1", "-sf", "kk"])
    lines = text.splitlines()
    order = [next(i for i, ln in enumerate(lines) if ln.startswith(s)) for s in
             ("module unload intel-mpi/2021.5.1", "module load conda/23.11.0", "module load cuda/12.1.1",
              'eval "$(/usr/local/packages/conda/23.11.0/bin/conda shell.bash hook)"',
              "conda activate /work/user/molforge/envs/mace-libtorch", "set -u", "python -m convert m.model",
              "mpirun -np 1 /work/user/molforge/envs/mace-libtorch/bin/lmp -in in.protocol")]
    assert order == sorted(order), text
    assert "module purge" not in text                                   # never unless the environment asks
    assert 'conda env export -p "/work/user/molforge/envs/mace-libtorch" > molforge_conda_env.yml' in text
    assert "-k on g 1 -sf kk" in text and ".molforge_elapsed" in text
    env.purge = True
    p.set_env(env)
    assert "module purge" in render_script(p, res, "v")
    # an Open MPI that srun can start (pmix): srun with --mpi=pmix
    omp = SYNTH.read_text(encoding="utf-8").replace("libmpi.so.12 => /usr/local/packages/intel/oneapi/mpi/2021.5.1/lib/"
                                                    "release/libmpi.so.12",
                                                    "libmpi.so.40 => /work/user/molforge/envs/mace-libtorch/lib/"
                                                    "libmpi.so.40")
    omp = omp.replace("MPICH Version:      4.2.3\nMPICH Release date", "mca:ess:slurm:version:mca:2.1.0\n"
                      "mca:pmix:ext3x:version:mca:2.1.0\nMPICH Release date")
    e2 = envprobe.parse_probe(omp)
    assert e2.mpi["impl"] == "openmpi" and e2.mpi["from_conda"] and e2.lammps.launcher == "srun"
    assert e2.lammps.launcher_args == ["--mpi=pmix"] and not e2.unload
    p.set_env(e2)
    assert "srun --mpi=pmix /work/user/molforge/envs/mace-libtorch/bin/lmp" in render_script(p, res, "v")


def test_a_conda_mpi_over_several_nodes_is_warned():
    p = _profile()
    p.set_env(_synthetic_env())
    one = launch_warnings(p, Resources(account="hpc_alloc_A", nodes=1, env="mace-libtorch"))
    two = launch_warnings(p, Resources(account="hpc_alloc_A", nodes=2, env="mace-libtorch"))
    assert not one and any("several nodes" in m for _, m in two)
    assert not launch_warnings(p, Resources(account="hpc_alloc_A", nodes=2))                  # the module build's Intel MPI


# ------------------------------------------------------------------------------------------------------ the probe
def test_the_probe_output_is_read_into_an_environment():
    env = _synthetic_env()
    assert (env.name, env.kind, env.conda_prefix) == ("mace-libtorch", "conda", "/work/user/molforge/envs/mace-libtorch")
    assert env.lammps.version == "2 Aug 2023 - Update 2" and env.lammps.git.startswith("mace / 0123456")
    assert "ML-MACE" in env.lammps.packages and "mace/kk" in env.lammps.styles["pair"] and env.lammps.kokkos_gpu
    assert env.lammps.build["kokkos_api"] == "CUDA OpenMP" and env.lammps.build["cxx_standard"] == "C++17"
    assert env.mace_routes == ["libtorch"] and env.cuda_arch == ["sm_80"]
    assert env.gpus_seen == ["NVIDIA A100-SXM4-40GB, 8.0, 550.90.07"]
    assert env.python["torch"] == "2.5.0+cu121" and env.python["mace"] == "0.3.17"
    assert env.libraries["libtorch.so"].endswith("opt/libtorch/lib/libtorch.so")
    # the login's Intel MPI module shadows the environment's MPICH: unloaded, and the launcher is the conda MPI's
    assert env.unload == ["intel-mpi/2021.5.1"] and env.mpi["loaded_at_probe"].startswith("/usr/local/packages/intel")
    assert env.mpi["impl"] == "mpich" and env.mpi["from_conda"] and env.lammps.launcher == "mpirun"
    assert any("unload" in n for n in env.notes) and not env.planned
    assert env.build_record["commit"] == "0123456789abcdef0123456789abcdef01234567"
    assert env.conda_export_sha256 == envprobe.export_sha256(envprobe.sections(SYNTH.read_text())["conda_export"])
    assert env.conda_export_sha256 == envprobe.export_sha256(
        envprobe.sections(SYNTH.read_text())["conda_export"].replace("prefix: /work/user", "prefix: /elsewhere"))


def test_a_cuda_build_probed_on_a_login_node_says_to_probe_on_a_gpu_node():
    text = SYNTH.read_text(encoding="utf-8")
    sec = envprobe.sections(text)
    login = text.replace(sec["lmp_help"], "failed_form=plain\n/work/x/lmp: error while loading shared libraries: "
                                          "libcuda.so.1: cannot open shared object file")
    login = login.replace("libcuda.so.1 => /lib64/libcuda.so.1 (0x00007f2b15000000)", "libcuda.so.1 => not found")
    env = envprobe.parse_probe(login)
    assert env.planned and any("GPU node" in n for n in env.notes) and any("libcuda.so.1" in n for n in env.notes)
    with pytest.raises(ValueError, match="not the output of a MolForge environment probe"):
        envprobe.parse_probe("hello\n")
    # copied back while the probe was still running (the user's cluster, 2026-12-17): refused, not half-read
    cut = text[:text.index("### MOLFORGE-PROBE cuda")]
    with pytest.raises(ValueError, match="stops after its 'mpi' section"):
        envprobe.parse_probe(cut)


def test_importing_a_probe_keeps_its_output_and_an_anonymised_copy_hides_who_and_where(tmp_path):
    p = _profile()
    p.save()
    text = SYNTH.read_text(encoding="utf-8").replace("/work/user", "/work/alice").replace("node001", "mike123")
    env = envprobe.import_probe(p, text, default=True)
    q = ClusterProfile.load("mock")
    assert q.env().name == env.name == "mace-libtorch" and q.env().conda_prefix == "/work/alice/molforge/envs/mace-libtorch"
    assert (p.env_dir() / "mace-libtorch.probe.txt").read_text() == text
    assert envprobe.export_sha256((p.env_dir() / "mace-libtorch.conda.yml").read_text()) == env.conda_export_sha256
    anon = envprobe.anonymise(text, p)
    assert "alice" not in anon and "mike123" not in anon and "/work/user/molforge" in anon and "node001" in anon


@pytest.mark.skipif(BASH is None, reason="needs bash")
@pytest.mark.lammps
def test_the_probe_script_runs_and_reads_this_pc_s_lammps(tmp_path):
    """The real script, run by bash on this PC against its LAMMPS as a 'custom' environment (no MPI, no conda)."""
    exe = Path(tools.lammps().require())
    posix = subprocess.run([BASH, "-c", 'cygpath -u "$1" 2>/dev/null || echo "$1"', "_", str(exe)],
                           capture_output=True, text=True).stdout.strip()
    env = LammpsEnv("this-pc", "custom", LammpsInstall(exe=posix), env_vars={"OMP_PROC_BIND": "false"})
    (tmp_path / "probe.sh").write_text(envprobe.probe_script(env), encoding="utf-8", newline="\n")
    r = subprocess.run([BASH, "probe.sh"], cwd=tmp_path, capture_output=True, text=True, timeout=600)
    got = envprobe.parse_probe(r.stdout)
    from molforge.core.ff.plugins.mlip import local_build
    here = local_build()
    assert got.name == "this-pc" and got.kind == "custom" and got.env_vars == {"OMP_PROC_BIND": "false"}
    assert got.lammps.version == here.version and got.lammps.packages == here.packages
    assert got.lammps.styles["pair"] == here.styles["pair"] and got.lammps.build["compiler"]
    has_git = "Git info" in subprocess.run([str(exe), "-h"], capture_output=True, text=True).stdout
    assert bool(got.lammps.git) == has_git   # conda-forge's build prints no git info
    assert got.mpi["impl"] == "none" and got.lammps.launcher == ""
    ldd = shutil.which("ldd") and subprocess.run(["ldd", str(exe)], capture_output=True, text=True).stdout
    if not ldd or "liblammps" in ldd:              # a LAMMPS linked statically (built here) has no liblammps to list
        assert any("liblammps" in k for k in got.libraries)


# ------------------------------------------------------------------------------------------------------ build helper
def test_the_python_cpu_kit_for_the_ncmc_worker():
    """The NCMC gate's environment (ADR-0049): a CPU LAMMPS as a shared library with its Python module and
    EXTRA-MOLECULE, no MPI, Python 3.12 with numpy, scipy and RDKit, probed on a CPU node."""
    p = _profile()
    p.save()
    with pytest.raises(buildenv.BuildError):
        buildenv.write_kit(buildenv.BuildSpec("bad", "python-cpu"), p, "acct")        # kokkos-cuda by default
    k = buildenv.write_kit(buildenv.BuildSpec("ncmc", "python-cpu", accelerator="none"), p, "acct")
    f = k["folder"]
    yml = (f / "environment.yml").read_text()
    assert "python=3.12" in yml and "rdkit" in yml and "scipy" in yml and "mpich" not in yml
    build = (f / "build.sh").read_text()
    assert "-D BUILD_MPI=OFF" in build and "-D PKG_EXTRA-MOLECULE=ON" in build and "-D BUILD_SHARED_LIBS=ON" in build
    assert "install-python" in build and "has_style" in build and "MLIAP_ENABLE_PYTHON" not in build
    # conda's compilers cannot see /usr/include/zlib.h (the user's cluster, 2026-12-17): the environment's own zlib,
    # installed into an environment made before the kit listed it, and named to CMake
    assert "  - zlib" in yml and '-D ZLIB_INCLUDE_DIR="$PREFIX/include"' in build
    assert 'if [ ! -f "$PREFIX/include/zlib.h" ]' in build and "--override-channels zlib" in build
    probe = (f / "probe_ncmc.slurm").read_text()
    assert "--gres" not in probe and "#SBATCH --partition=single" in probe and "#SBATCH --account=acct" in probe
    assert k["env"].lammps.launcher == "" and "OPENMP" in k["env"].lammps.packages
    assert "CPU node" in (f / "README.txt").read_text()


def test_the_fairchem_kit_for_uma():
    """ADR-0050 step A1: the python-cpu LAMMPS in an environment of its own with torch for CUDA 13.0, fairchem-core
    and fairchem-lammps from pip at pinned versions, probed on a GPU node (torch's work is on the GPU)."""
    p = _profile()
    p.save()
    with pytest.raises(buildenv.BuildError, match="accelerator none"):
        buildenv.write_kit(buildenv.BuildSpec("bad", "fairchem"), p, "acct")         # kokkos-cuda by default
    k = buildenv.write_kit(buildenv.BuildSpec("uma", "fairchem", accelerator="none"), p, "acct")
    f, fc = k["folder"], buildenv.FAIRCHEM
    yml = (f / "environment.yml").read_text()
    assert f"python={fc['python']}" in yml and "mpich" not in yml and "rdkit" not in yml
    assert f"torch=={fc['torch']}+{fc['cuda_tag']}" in yml and f"whl/{fc['cuda_tag']}" in yml
    assert f"fairchem-core=={fc['core']}" in yml and f"fairchem-lammps=={fc['lammps']}" in yml
    assert "  - numpy" not in yml                    # pip's numpy, within fairchem-core's bounds
    build = (f / "build.sh").read_text()
    assert "-D BUILD_MPI=OFF" in build and "-D BUILD_SHARED_LIBS=ON" in build and "install-python" in build
    assert "Kokkos_ENABLE_CUDA" not in build and "command -v lmp_fc" in build and "fairchem-lammps" in build
    assert '\\"route\\": \\"fairchem\\"' in build and fc["core"] in build      # the build record (JSON in JSON)
    # torch's wheels loaded the system's old libstdc++ (the user's cluster, 2026-12-19): the environment's lib folder
    # goes first whenever it is activated, and the build's check imports torch first, as lmp_fc does
    assert "activate.d/molforge-libpath.sh" in build and "deactivate.d/molforge-libpath.sh" in build
    assert 'LD_LIBRARY_PATH="$CONDA_PREFIX/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"' in build
    assert build.index("activate.d/molforge-libpath.sh") < build.index('if [ "$STAGE" = compile ]')
    assert '-c "import torch, importlib.metadata as m; from lammps import lammps; import fairchem.lammps' in build
    assert "molforge-libpath" not in (buildenv.build_sh(buildenv.resolve(
        buildenv.BuildSpec("n", "python-cpu", accelerator="none"), p), p))
    probe = (f / "probe_uma.slurm").read_text()
    assert "--gres=gpu:1" in probe and f"#SBATCH --partition={p.gpu_partition()}" in probe and "#SBATCH --account=acct" in probe
    assert "fairchem_api" in (f / "probe_uma.sh").read_text()
    assert k["env"].lammps.exe == "lmp" and k["env"].lammps.launcher == ""
    assert k["probe_su"] == pytest.approx(64.0 * 15 / 60)
    readme = (f / "README.txt").read_text()
    assert "GPU node" in readme and "the model runs on the GPU through torch" in readme


def test_the_probe_s_python_check_runs_without_fairchem_and_names_what_uma_lacks():
    """The probe's Python block runs where fairchem is absent (this venv), and fairchem_problems reads a probe."""
    code = envprobe._PY
    out = json.loads(subprocess.run([shutil.which("python") or "python", "-I", "-c", code], capture_output=True,
                                    text=True, timeout=300).stdout.strip().splitlines()[-1])
    assert "fairchem_core" in out and "fairchem_lammps" in out
    env = LammpsEnv(name="x", kind="conda")
    env.python = {"fairchem_core": "2.27.0", "fairchem_lammps": "0.4.0", "cuda_available": True,
                  "lammps_lib": 20260930, "lammps_lib_styles": {"fix external": True},
                  "fairchem_api": {"lmp_fc_path": "/env/bin/lmp_fc", "load_predict_unit": True,
                                   "inference_settings": True, "lammps_fc": True}}
    assert envprobe.fairchem_problems(env) == []
    env.python.update(cuda_available=False, fairchem_api={"lmp_fc_path": None, "load_predict_unit": True,
                                                          "inference_settings": "missing tf32", "lammps_fc": True})
    probs = envprobe.fairchem_problems(env)
    assert any("no GPU" in x for x in probs) and "lmp_fc is not on PATH" in probs
    assert "inference_settings: missing tf32" in probs
    env.python.update(lammps_lib=None, lammps_lib_error="ImportError('CXXABI_1.3.15')",
                      libstdcxx=["/lib64/libstdc++.so.6.0.25"])
    probs = envprobe.fairchem_problems(env)
    assert any("does not start: ImportError('CXXABI_1.3.15')" in x for x in probs)
    assert any("the system's /lib64/libstdc++.so.6.0.25 was loaded" in x and "build.sh fetch" in x for x in probs)


def test_the_build_kits_for_both_mace_routes(tmp_path):
    from molforge.core.remote import allocations
    p = _profile()
    p.save()
    kits = {"mace-libtorch": buildenv.write_kit(buildenv.BuildSpec("m-mace-libtorch", "mace-libtorch"), p, "acct"),
            "mace-mliap": buildenv.write_kit(buildenv.BuildSpec("m-mace-mliap", "mace-mliap", compiler_module="gcc/12.2.0",
                                                                host_arch="ICELAKE"), p, "acct")}
    for route, k in kits.items():
        f = k["folder"]
        assert sorted(x.name for x in f.iterdir()) == sorted([*k["files"], "spec.json"])
        assert {"LAMMPS-NOTICE.txt", "LAMMPS-LICENSE.txt"} <= set(k["files"])     # LAMMPS's licence in every kit
        assert all(not x.name.startswith("lmp") and x.stat().st_size < 200_000 for x in f.iterdir())   # no program
        build = (f / "build.sh").read_text()
        assert "PREFIX=/work/alice/molforge/envs/m-" + route in build and "/home/" not in build
        assert "CONDA_PKGS_DIRS=/work/alice/molforge/conda-pkgs" in build and "LAMMPS-NOTICE.txt" in build
        assert "-D Kokkos_ARCH_AMPERE80=ON" in build
        assert "#SBATCH --account=acct" in (f / "build.slurm").read_text()
        probe = (f / f"probe_m-{route}.slurm").read_text()
        assert "#SBATCH --account=acct" in probe and "#SBATCH --partition=gpu\n" in probe and "--gres=gpu:1" in probe
        readme = (f / "README.txt").read_text()
        assert "acct" in readme and "48 SU" in readme and "molforge cluster env-import mock" in readme
        assert "GPL-2.0" in readme and "scripts and environment" in readme
        if BASH:
            for s in ("build.sh", f"probe_m-{route}.sh"):
                assert subprocess.run([BASH, "-n", str(f / s)]).returncode == 0, s
    lt, ml = (kits[r]["folder"] / "build.sh" for r in ("mace-libtorch", "mace-mliap"))
    assert "PKG_ML-MACE=ON" in lt.read_text() and "ACEsuit/lammps.git" in lt.read_text()
    assert "libtorch-cxx11-abi-shared-with-deps-2.5.0%2Bcu121.zip" in lt.read_text()
    assert "module load cuda/12.1.1" in lt.read_text()
    assert "torch==2.5.0+cu121" in (kits["mace-libtorch"]["folder"] / "environment.yml").read_text()
    m = ml.read_text()
    assert all(x in m for x in ("PKG_ML-IAP=ON", "PKG_PYTHON=ON", "MLIAP_ENABLE_PYTHON=ON", "install-python",
                                "Kokkos_ENABLE_OPENMP=OFF", "Kokkos_ARCH_ICELAKE=ON", 'MPI_CXX_COMPILER="$MPICXX"',
                                "CMAKE_CXX_USE_RESPONSE_FILE_FOR_OBJECTS=OFF"))   # nvcc_wrapper cannot read @rsp
    # the validated build: LAMMPS develop at its commit, the cluster's compiler, MPI and CUDA 13 modules
    assert f"fetch --depth 1 origin {buildenv.MLIAP['commit']}" in m and "--branch" not in m
    assert "module load gcc/12.2.0 openmpi/4.1.6" in m and "module load cuda/13.0.2" in m
    assert "( module load gcc/12.2.0 openmpi/4.1.6 cuda/13.0.2 >/dev/null 2>&1 ) ||" in m   # checked before the fetch
    assert "set +eu; [ -r /etc/profile ] && . /etc/profile; set -eu" in m   # profile scripts are not nounset-safe
    assert m.index("module load gcc/12.2.0 openmpi/4.1.6 cuda/13.0.2") < m.index("conda env create")
    yml = (kits["mace-mliap"]["folder"] / "environment.yml").read_text()
    pins = buildenv.MLIAP
    for x in (f"torch=={pins['torch']}+cu130", f"mace-torch=={pins['mace_torch']}", "cuequivariance-ops-torch-cu13",
              pins["cupy"], f"python={pins['python']}"):
        assert x in yml, x
    assert "gxx_linux-64" not in yml and "mpich" not in yml               # modules toolchain: compilers, MPI not conda's
    with pytest.raises(buildenv.BuildError, match="compiler module"):
        buildenv.resolve(buildenv.BuildSpec("x", "mace-mliap"), p)
    q = ClusterProfile.load("mock")
    planned = q.env("m-mace-mliap")
    assert planned.planned and planned.mace_routes == ["mliap"] and planned.conda_prefix.startswith("/work/alice")
    assert {c["job"] for c in allocations.load()["charges"]} >= {"kit:m-mace-libtorch:build", "kit:m-mace-mliap:probe"}
    # the local MACE environment and the cluster kits pin the same mace-torch
    pin = re.search(r'mace-torch = "==([\d.]+)"', (tools.tools_dir() / "pixi.toml").read_text())
    assert pin and pin.group(1) == buildenv.MACE_TORCH


def test_a_gpu_kit_links_lmp_on_a_node_without_the_driver(tmp_path):
    """The user's cluster build of 2026-11-26 compiled everything and then failed linking lmp: the CPU node has no
    libcuda.so.1. The kit finds the toolkit's stub and names it with -rpath-link (link time only), before CMake runs."""
    p = _profile()
    for tc in ("modules", "conda"):
        spec = buildenv.BuildSpec("g", "mace-mliap", toolchain=tc, compiler_module="gcc/12.2.0",
                                  mpi_module="openmpi/4.1.6")
        b = buildenv.build_sh(buildenv.resolve(spec, p), p)
        assert '-D CMAKE_EXE_LINKER_FLAGS="-Wl,-rpath-link,$CUDA_STUBS"' in b
        assert "-Wl,-rpath," not in b                  # never an rpath to the stub: the program must load the driver
        assert b.index("CUDA_STUBS=") < b.index('cmake -S "$SRC/lammps/cmake"')
    cpu = buildenv.build_sh(buildenv.resolve(buildenv.BuildSpec("n", "none", accelerator="none"), p), p)
    assert "CUDA_STUBS" not in cpu                     # a CPU build looks for no CUDA
    if BASH:                                            # the lookup itself, against a toolkit layout and an empty one
        cuda = tmp_path / "cuda"
        (cuda / "lib64" / "stubs").mkdir(parents=True)
        (cuda / "lib64" / "stubs" / "libcuda.so").write_text("")
        f = tmp_path / "stub.sh"
        f.write_text("set -euo pipefail\n" + buildenv.STUB_FIND + 'echo "found=$CUDA_STUBS"\n', newline="\n")
        env = {"CUDA_HOME": cuda.as_posix(), "SRC": (tmp_path / "src").as_posix(), "PATH": "/usr/bin:/bin"}
        ok = subprocess.run([BASH, str(f)], capture_output=True, text=True, env=env)
        assert ok.returncode == 0 and ok.stdout.strip().endswith("found=" + env["SRC"] + "/cuda-driver-stub"), \
            ok.stdout + ok.stderr
        # ld finds the dependency by its file name: the directory must hold libcuda.so.1 (a link, or a copy on Windows)
        assert (tmp_path / "src" / "cuda-driver-stub" / "libcuda.so.1").exists()
        bad = subprocess.run([BASH, str(f)], capture_output=True, text=True,
                             env={**env, "CUDA_HOME": (tmp_path / "none").as_posix()})
        assert bad.returncode == 1 and "no stubs/libcuda.so" in bad.stdout


def test_the_conda_toolchain_kit_needs_no_modules(tmp_path):
    """For a clean machine without modules (fresh Linux or WSL): compilers, MPICH and the CUDA compiler come from
    conda-forge, and nothing is loaded with module."""
    p = _profile()
    p.modules = {}
    s = buildenv.resolve(buildenv.BuildSpec("c", "mace-mliap", toolchain="conda"), p)
    assert s.cuda_module == s.compiler_module == s.mpi_module == ""
    yml = buildenv.environment_yml(s)
    assert all(x in yml for x in ("gxx_linux-64=13", "mpich-mpicxx", "cuda-version=13.0", "cuda-nvcc",
                                  "torch==2.14.1+cu130"))
    b = buildenv.build_sh(s, p)
    assert "module load" not in b and 'MPICXX="$PREFIX/bin/mpicxx"' in b and 'CUDA_HOME="$PREFIX"' in b
    assert buildenv.planned_env(s).setup == [x for x in [s.conda_setup] if x]
    # Triton needs a C compiler at run time; a machine with no system gcc gets the environment's
    assert buildenv.planned_env(s).env_vars == {"CC": f"{s.prefix}/bin/x86_64-conda-linux-gnu-cc"}
    with pytest.raises(buildenv.BuildError, match="mace-mliap route only"):
        buildenv.resolve(buildenv.BuildSpec("c", "mace-libtorch", toolchain="conda"), p)
    if BASH:
        f = tmp_path / "build.sh"
        f.write_text(b, newline="\n")
        assert subprocess.run([BASH, "-n", str(f)]).returncode == 0


def test_the_kit_code_holds_no_site_specific_values():
    """User decision 2026-11-25: paths, account, host and modules come from the profile when a kit is written; the
    module that writes kits names none of its own."""
    src = Path(buildenv.__file__).read_text(encoding="utf-8")
    assert not re.search(r"/work/[a-z]|/home/[a-z]|hpc_|\.edu\b|module load [a-z]", src.replace("/home/\"", ""))


def test_the_build_helper_refuses_what_cannot_work():
    p = _profile()
    with pytest.raises(buildenv.BuildError, match="KOKKOS on the GPU only"):
        buildenv.resolve(buildenv.BuildSpec("x", "mace-mliap", "none"), p)
    with pytest.raises(buildenv.BuildError, match="under the home folder"):
        buildenv.resolve(buildenv.BuildSpec("x", prefix="/home/alice/envs/x"), p)
    with pytest.raises(buildenv.BuildError, match="unknown package"):
        buildenv.resolve(buildenv.BuildSpec("x", packages=["ML-NOPE"]), p)
    with pytest.raises(buildenv.BuildError, match="allocation"):
        buildenv.write_kit(buildenv.BuildSpec("x"), p, "")
    home = _profile()
    home.workdir = "/home/alice/molforge"
    with pytest.raises(buildenv.BuildError, match="not outside the home folder"):
        buildenv.resolve(buildenv.BuildSpec("x"), home)
    s = buildenv.resolve(buildenv.BuildSpec("x", packages=["ML-PACE", "ML-HDNNP"]), p)
    assert "-D DOWNLOAD_N2P2=ON" in buildenv.cmake_args(s) and "-D PKG_ML-PACE=ON" in buildenv.cmake_args(s)


# ------------------------------------------------------------------------------------------------------ results
def _fake_result(dest: Path, ref: dict, shift_e: float, noise: float, rec: dict) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    f = np.asarray(ref["forces_eV_A"]) + noise
    rows = "\n".join(f"{i + 1} 1 {x:.14g} {y:.14g} {z:.14g}" for i, (x, y, z) in enumerate(f))
    (dest / "forces.dump").write_text(f"ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n{len(f)}\nITEM: BOX BOUNDS pp pp pp\n"
                                      f"0 1\n0 1\n0 1\nITEM: ATOMS id type fx fy fz\n{rows}\n")
    (dest / "log.lammps").write_text(f"MOLFORGE_PE {ref['energy_eV'] + shift_e:.12f}\nTotal wall time: 0:00:20\n")


def test_the_validation_comparison_passes_and_fails_on_its_tolerances(tmp_path):
    from molforge.core.potentials import mace_validate as mv
    root = tmp_path / "proj"
    (root / "validation").mkdir(parents=True)
    rng = np.random.default_rng(1)
    ref = {"energy_eV": -1234.5, "forces_eV_A": rng.normal(0, 2, (10, 3)).tolist(), "n_atoms": 10}
    (root / "validation" / "reference.json").write_text(json.dumps(ref))
    rec = {"reference": "validation/reference.json", "route": "libtorch", "env": "e", "tolerance": mv.TOLERANCE}
    _fake_result(root / "results" / "a", ref, 2e-5, 1e-7, rec)
    good = mv.compare(root / "results" / "a", rec)
    assert good["passed"] and good["energy_diff_eV_per_atom"] == pytest.approx(2e-6, rel=1e-3)
    assert good["force_max_diff_eV_A"] == pytest.approx(1e-7, rel=1e-3) and "PASSED" in mv.verdict(good)
    _fake_result(root / "results" / "b", ref, 0.0, 1e-3, rec)
    bad = mv.compare(root / "results" / "b", rec)
    assert not bad["passed"] and "FAILED" in mv.verdict(bad) and (root / "results" / "b" / "mace_validation.json").exists()


def test_an_imported_conda_job_is_checked_against_its_environment_and_charged_per_gpu_hour(tmp_path):
    from molforge.core.remote import bundle
    p = _profile()
    p.save()
    prov = {"environment": {"kind": "conda", "name": "e", "conda_export_sha256": envprobe.export_sha256(
        "name: x\ndependencies:\n  - a=1\n")}, "resources": {"ntasks": 1, "cpus_per_task": 16, "gpus": 1}}
    d = tmp_path / "r"
    d.mkdir()
    (d / "molforge_conda_env.yml").write_text("name: y\ndependencies:\n  - a=1\nprefix: /p\n")
    assert bundle._environment_checks(d, prov)[0][0] == "ok"
    (d / "molforge_conda_env.yml").write_text("name: y\ndependencies:\n  - a=2\n")
    assert "changed since it was probed" in bundle._environment_checks(d, prov)[0][1]
    (d / ".molforge_elapsed").write_text("450\n")
    out = bundle._protocol_import(_FakeProject(), {"id": "j1", "profile": "mock"}, prov, d, "failed", lambda m: None)
    assert out["su_actual"] == pytest.approx(64 * 450 / 3600, abs=0.01)


class _FakeProject:
    pass


# ------------------------------------------------------------------------------------------------------ end to end
@pytest.mark.mace
@pytest.mark.packmol
def test_mace_validation_bundles_for_both_routes(tmp_path, monkeypatch):
    """The local ASE reference and one bundle per route, against environments as their probes would report them."""
    monkeypatch.setenv("MOLFORGE_POTENTIAL_DIR", str(tmp_path / "potentials"))

    def no_network(*a, **k):
        raise AssertionError("a validation bundle must not open a connection")
    from molforge.core import potentials
    from molforge.core.potentials import mace_validate as mv
    from molforge.core.project import Project
    f = tools.tools_dir() / "_downloads" / "mace" / "mace-mp-0b3-medium.model"
    if not f.is_file():
        pytest.skip("MACE-MP-0b3 not downloaded")
    pot = potentials.from_file("mace-mp-0b3-medium", f)
    p = _profile()
    lt = _synthetic_env()
    ml = LammpsEnv("mace-mliap", "conda", LammpsInstall(exe="lmp", launcher="mpirun", packages=["ML-IAP", "PYTHON",
                   "KOKKOS", "ML-SNAP"], styles={"pair": ["mliap", "mliap/kk"], "atom": ["atomic", "atomic/kk"]}),
                   conda_prefix="/work/alice/molforge/envs/mace-mliap", conda_exe="/c/bin/conda")
    p.set_env(lt)
    p.set_env(ml)
    p.save()
    monkeypatch.setattr(socket, "create_connection", no_network)
    proj = Project.create(tmp_path / "proj", "mv")
    out = mv.export(proj, p, ["mace-libtorch", "mace-mliap"], pot, "acct", device="cpu")
    ref = out["reference"]
    assert ref["n_atoms"] == 192 and len(ref["forces_eV_A"]) == 192 and ref["dtype"] == "float64"
    b = {x["route"]: x for x in out["bundles"]}
    for route, conv, flags in (("libtorch", "--dtype float64 < /dev/null", "-k on g 1 -sf kk\n"),
                               ("mliap", "--dtype float64 --format=mliap", "-pk kokkos newton on neigh half")):
        folder = b[route]["bundle"].folder
        job = (folder / "job.slurm").read_text()
        assert "create_lammps_model mace-mp-0b3-medium.model" in job and conv in job and flags in job
        assert "#SBATCH --account=acct" in job and "#SBATCH --partition=gpu\n" in job and "--gres=gpu:1" in job
        inc = (folder / "potential.in").read_text()
        assert ("pair_style      mace no_domain_decomposition" if route == "libtorch" else
                "pair_style      mliap unified mace-mp-0b3-medium.model-mliap_lammps.pt 0") in inc
        assert "atom_modify     map yes" in (folder / "in.validate").read_text()
        assert "Type Labels" not in (folder / "data.system").read_text()
        assert b[route]["su"] == pytest.approx(64 * 10 / 60) and "about 10.7 SU" in (folder / "README.txt").read_text()
        row = next(j for j in proj.jobs() if j["id"] == b[route]["bundle"].job.id)
        prov = json.loads(row["provenance"])
        assert prov["environment"]["name"] == ("mace-libtorch" if route == "libtorch" else "mace-mliap")
        assert prov["mace_validation"]["route"] == route and prov["mace_validation"]["n_atoms"] == 192


# ------------------------------------------------------------------------------------------------------ GUI
def test_the_environments_dialog_and_the_job_form(qtbot, tmp_path):
    from molforge.gui.envs_ui import BuildKitDialog, EnvironmentsDialog
    from molforge.gui.views.jobs import JobsView
    p = _profile()
    p.save()
    d = EnvironmentsDialog(None, p)
    qtbot.addWidget(d)
    assert d.table.rowCount() == 1 and d.table.item(0, 0).text() == "module (default)"
    k = BuildKitDialog(d, p)
    qtbot.addWidget(k)
    k.route.setCurrentIndex(list(buildenv.ROUTES).index("mace-mliap"))
    assert k.name.text() == "mace-mliap" and k.accel.currentData() == "kokkos-cuda"
    k.write()
    assert k.result_kit is None and "allocation" in k.status.text()        # no account: refused
    k.account.setText("acct")
    k.write()
    assert k.result_kit is None and "compiler module" in k.status.text()  # the modules toolchain needs it
    k.compiler.setText("gcc/12.2.0")
    k.write()
    assert k.result_kit and (k.result_kit["folder"] / "build.sh").exists()
    assert "module load gcc/12.2.0 openmpi/4.1.6" in (k.result_kit["folder"] / "build.sh").read_text()
    d.profile = ClusterProfile.load("mock")
    d.refresh()
    assert d.table.rowCount() == 2 and "planned" in d.table.item(1, 5).text()
    d.import_output(str(SYNTH))
    assert d.table.rowCount() == 3 and "unload" in d.details.toPlainText() + "".join(d.profile.env("mace-libtorch").notes)
    d.table.selectRow(2)
    d.make_default()
    assert ClusterProfile.load("mock").env().name == "mace-libtorch"
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    v = next(x for x in w.views if isinstance(x, JobsView))
    v.reload_targets()
    v.target.setCurrentIndex(v.target.findData("mock"))
    v._target_activated(v.target.currentIndex())
    names = [v.lammps_env.itemData(i) for i in range(v.lammps_env.count())]
    assert names == ["module", "mace-mliap", "mace-libtorch"] and v.lammps_env.currentData() == "mace-libtorch"
    assert "MACE: libtorch" in v.cluster_caps.text() and v._resources().env == "mace-libtorch"


def test_the_first_real_probe_a_build_that_did_not_finish():
    """The user's cluster, 2026-11-25 (anonymised): the conda environment exists (torch 2.5.0+cu121, mace-torch
    0.3.17 in its export) but the compile did not install lmp. The probe then used the login's older Anaconda
    (CONDA_EXE) and a python outside the environment; both are reported, and the scripts no longer do that."""
    text = (FIX / "probe_conda_build_failed.txt").read_text(encoding="utf-8")
    env = envprobe.parse_probe(text)
    assert env.planned and not env.lammps.styles and env.gpus_seen == ["NVIDIA A100-PCIE-40GB, 8.0, 590.44.01"]
    assert any("'lmp' was not found" in n for n in env.notes)
    assert any("not the environment's" in n for n in env.notes)
    export = envprobe.sections(text)["conda_export"]
    assert "torch==2.5.0+cu121" in export and "mace-torch==0.3.17" in export and env.conda_export_sha256
    # what the scripts do now: the conda the setup provides, and the environment's own bin first
    script = envprobe.probe_script(LammpsEnv("e", "conda", LammpsInstall(exe="lmp"), conda_prefix="/work/u/envs/e"))
    assert "CONDA_CMD=$(type -P conda" in script and "export PATH=/work/u/envs/e/bin:" in script
    assert 'PY=/work/u/envs/e/bin/python' in script
    p = _profile()
    p.set_env(LammpsEnv("e", "conda", LammpsInstall(exe="lmp"), conda_prefix="/work/u/envs/e"))
    job = render_script(p, Resources(account="hpc_alloc_A", env="e"), "x")
    assert 'eval "$($(type -P conda) shell.bash hook)"' in job and 'export PATH=/work/u/envs/e/bin:"$PATH"' in job
    kit = buildenv.build_sh(buildenv.resolve(buildenv.BuildSpec("k"), p), p)
    assert 'CONDA=$(type -P conda' in kit and '"$PREFIX/bin/python" - "$PREFIX/molforge_build.json"' in kit


def test_the_kits_keep_cmake_3():
    """The user's first compile (2026-11-25): conda installed CMake 4.5.1, which refuses ACEsuit's ML-MACE.cmake
    ("Compatibility with CMake < 3.5 has been removed"). New environments pin CMake 3; fetch downgrades an existing
    one; compile stops with the fix if it still finds CMake 4, and starts a cache from another CMake version again."""
    p = _profile()
    s = buildenv.resolve(buildenv.BuildSpec("k"), p)
    assert "  - cmake>=3.24,<4" in buildenv.environment_yml(s)
    sh = buildenv.build_sh(s, p)
    assert "install -p \"$PREFIX\" -y -c conda-forge --override-channels 'cmake>=3.24,<4'" in sh
    assert r"sed -E 's/.*version ([0-9]+).*/\1/'" in sh and 'if [ "$CMAKE_MAJOR" -ge 4 ]' in sh
    assert r'grep -q "^CMAKE_CACHE_MAJOR_VERSION:INTERNAL=$CMAKE_MAJOR\$"' in sh
    if BASH:
        for v, want in (("cmake version 4.5.1", "4"), ("cmake version 3.31.6", "3")):
            got = subprocess.run([BASH, "-c", f"echo '{v}' | sed -E " + r"'s/.*version ([0-9]+).*/\1/'"],
                                 capture_output=True, text=True).stdout.strip()
            assert got == want


def test_an_existing_build_is_surveyed_into_a_planned_environment():
    """The user already had an ML-IAP MACE LAMMPS in a conda environment (2026-11-25): the survey reads its
    CMakeCache and the job script that runs it, and proposes the environment; its probe then confirms it."""
    from molforge.core.remote import envsurvey
    env, info = envsurvey.parse_survey((FIX / "survey_conda_synthetic.txt").read_text(encoding="utf-8"),
                                       "module load conda/23.11.0")
    assert (env.name, env.kind, env.conda_prefix) == ("mlenv-mliap", "conda", "/work/user/conda_envs/mace_lmp")
    assert env.lammps.exe == "/work/user/mlenv/lammps_mliap/build/lmp" and env.planned
    assert env.setup == ["module load cuda/12.1.1", "module load conda/23.11.0"]
    assert env.lammps.packages == ["KOKKOS", "ML-IAP", "ML-SNAP", "PYTHON"] and env.lammps.kokkos_gpu
    assert env.cuda_arch == ["sm_80"] and env.mace_routes == ["mliap"]
    probe = envprobe.probe_script(env)
    assert "conda activate /work/user/conda_envs/mace_lmp" in probe and "module load cuda/12.1.1" in probe
    script = envsurvey.survey_script("x", "/work/u/build")
    assert "ROOT=/work/u/build" in script and "CMakeCache.txt" in script and "environments.txt" in script
    if BASH:
        assert subprocess.run([BASH, "-n", "-c", script]).returncode == 0
    with pytest.raises(ValueError, match="not the output of a MolForge survey"):
        envsurvey.parse_survey("nothing")


def test_a_surveyed_build_on_the_cluster_s_intel_mpi_keeps_it_and_its_launcher():
    """The user's ML-IAP build (2026-11-25) was compiled with the cluster's Intel MPI (mpigxx) in a conda
    environment, and their job scripts start it with srun --mpi=pmi2. The probe must not unload that MPI as a conflict
    with the environment's own, and keeps the user's launcher."""
    from molforge.core.remote import envsurvey
    text = (FIX / "survey_conda_synthetic.txt").read_text(encoding="utf-8")
    text = text.replace("Python_EXECUTABLE:", "MPI_CXX_COMPILER:FILEPATH=/home/packages/compilers/intel/mpi/2021.5.1/"
                                              "bin/mpigxx\nPython_EXECUTABLE:")
    text = text.replace("13:srun /work", "13:srun --mpi=pmi2 --ntasks=1 /work")
    env, _ = envsurvey.parse_survey(text)
    assert env.mpi == {"built_with": "intel-mpi"} and env.lammps.launcher == "srun"
    assert env.lammps.launcher_args == ["--mpi=pmi2"]
    probe = SYNTH.read_text(encoding="utf-8").replace("/work/user/molforge/envs/mace-libtorch",
                                                     "/work/user/conda_envs/mace_lmp")
    got = envprobe.parse_probe(probe, env)
    assert got.mpi["impl"] == "intel-mpi" and not got.unload and got.lammps.launcher_args == ["--mpi=pmi2"]
    plain = envprobe.parse_probe(SYNTH.read_text(encoding="utf-8"))          # no such knowledge: the conflict rule
    assert plain.unload == ["intel-mpi/2021.5.1"]


def test_the_user_s_own_ml_iap_build_from_its_real_probe():
    """The user's LAMMPS (30 Sep 2026 develop, 2026-11-25; anonymised): its lmp -h lists styles without a blank line
    under each heading ("Lists of individual styles"), and its Intel MPI lives under .../compilers/intel/mpi/, whose
    "compilers" once read as Open MPI ("ompi")."""
    text = (FIX / "probe_custom_mliap_real.txt").read_text(encoding="utf-8")
    base = LammpsEnv("mlenv-mliap", "custom", LammpsInstall(exe="/work/user/.conda/envs/mace_mliap/bin/lmp",
                                                          launcher="srun", launcher_args=["--mpi=pmi2"]),
                     purge=True, mpi={"built_with": "intel-mpi"})
    env = envprobe.parse_probe(text, base)
    assert env.lammps.packages == ["KOKKOS", "ML-IAP", "ML-SNAP", "PYTHON"] and not env.planned
    assert "mliap/kk" in env.lammps.styles["pair"] and "atomic/kk" in env.lammps.styles["atom"]
    assert "(none)" not in env.lammps.styles.get("body", []) and env.mace_routes == ["mliap"]
    assert env.lammps.version == "30 Sep 2026 - Development" and "a0e2bd6efb" in env.lammps.git
    assert env.mpi["impl"] == "intel-mpi" and not env.mpi["from_conda"] and env.lammps.launcher_args == ["--mpi=pmi2"]
    assert env.cuda_arch == ["sm_80"] and env.python["mace"] == "0.3.16" and env.python["cuequivariance_torch"]
    assert envprobe.classify_mpi({"libmpi.so.12": "/home/packages/compilers/intel/mpi/2021.5.1/lib/release/libmpi.so.12"},
                                 "", "")["impl"] == "intel-mpi"


def test_a_kokkos_job_with_type_labels_is_refused(tmp_path):
    """The user's first MACE validation job (2026-11-25) ended at read_data: "Label maps are currently not supported
    with Kokkos". MACE bundles now write data files without labels, and staging refuses a labelled one under -k on."""
    from molforge.core.remote.jobs import kokkos_label_issues
    lab = tmp_path / "data.lab"
    lab.write_text("x\n\n3 atoms\n1 atom types\n\nAtom Type Labels\n\n1 C\n\nAtoms # atomic\n\n1 1 0 0 0\n")
    plain = tmp_path / "data.plain"
    plain.write_text("x\n\n3 atoms\n1 atom types\n\nAtoms # atomic\n\n1 1 0 0 0\n")
    assert kokkos_label_issues({"data.lab": lab}, ["-k", "on", "g", "1", "-sf", "kk"])[0][0] == "error"
    assert not kokkos_label_issues({"data.lab": lab}, ["-sf", "gpu"])
    assert not kokkos_label_issues({"data.plain": plain}, ["-k", "on", "g", "1"])


def test_a_kokkos_gpu_run_is_recognised_on_import(tmp_path):
    """KOKKOS prints no "- Using acceleration for": the user's ML-IAP MACE run (2026-11-25) shows the GPU as
    "will use up to 1 GPU(s)" and a pair mliap/kk neighbour list built on the kokkos_device."""
    from molforge.core.remote import bundle
    (tmp_path / "log.lammps").write_text(
        "KOKKOS mode with Kokkos version 5.2.1 is enabled\n  will use up to 1 GPU(s) per node\n"
        "  (1) pair mliap/kk, perpetual\n      attributes: full, newton on, kokkos_device\n"
        "Loop time of 0.0002 on 1 procs for 0 steps with 192 atoms\n")
    checks = bundle.diagnostics(tmp_path, {"provenance": json.dumps({"resources": {"gpus": 1}})})
    assert ("ok", "LAMMPS ran pair mliap/kk on the GPU (KOKKOS device)") in checks
    assert not any("CPU only" in m for _, m in checks)


def test_a_threaded_job_is_charged_for_every_core_it_held(tmp_path):
    """ntasks 1 x 8 threads holds 8 cores (the NCMC gate's chains): the ledger's actual SUs count all of them."""
    from molforge.core.remote import bundle
    d = tmp_path / "r"
    d.mkdir()
    (d / ".molforge_elapsed").write_text("1800\n")
    prov = {"resources": {"ntasks": 1, "cpus_per_task": 8, "nodes": 1}}
    out = bundle._protocol_import(_FakeProject(), {"id": "j2"}, prov, d, "failed", lambda m: None)
    assert out["su_actual"] == pytest.approx(8 * 0.5)


def test_a_job_failing_before_lammps_records_its_elapsed_time():
    from molforge.core.remote.scheduler import Resources, render_script
    p = _profile()
    text = render_script(p, Resources(ntasks=1, cpus_per_task=8, account="acct"), "x", pre_commands=["false"])
    line = next(ln for ln in text.splitlines() if ln.startswith("false ||"))
    assert ".molforge_elapsed" in line and ".molforge_exit" in line
