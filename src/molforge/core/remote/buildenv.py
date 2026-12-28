"""Build helper (user, 2026-11-25): choose a MACE route and packages, and MolForge writes a conda environment file and
a build script for the person to run on the cluster. MolForge runs none of it.

Each kit (``<alias>.envs/<name>/``) holds:

* ``environment.yml``: compilers, CMake, MPI and the Python packages (torch for the CUDA the build uses, mace-torch at
  the version of this PC's MACE environment, so the cluster converts models the same way);
* ``build.sh``: ``bash build.sh fetch`` on a login node (it needs the internet: conda, git, libtorch), then
  ``bash build.sh compile`` or ``sbatch build.slurm`` (a CPU node; compute nodes often have no internet);
* ``probe_<name>.sh`` and ``probe_<name>.slurm``: the environment probe (``envprobe``), as a short job on a GPU node,
  because a CUDA build starts only where the GPU driver is;
* ``README.txt``: the commands in order, with each job's account and projected SUs.

The environment goes under the profile's job area on /work (not /home: home quotas are small), the conda package
cache and pip cache too. The two MACE routes (MACE docs, mace-docs.readthedocs.io/en/latest/guide/lammps.html and
lammps_mliap.html, read 2026-11-25):

* ``mace-libtorch``: ``pair_style mace`` from ACEsuit's LAMMPS fork (branch ``mace``) linked to libtorch; CPU and
  one GPU (KOKKOS); the model is converted with ``create_lammps_model`` (``<model>-lammps.pt``).
* ``mace-mliap``: ``pair_style mliap unified`` in official LAMMPS (ML-IAP with Python, KOKKOS on the GPU),
  cuEquivariance; the conversion (``--format=mliap``, ``<model>-mliap_lammps.pt``) runs on the GPU. Beta upstream.
  Its pins (``MLIAP``) are a working build that passed MolForge's MACE validation on an A100 (2026-11-25; ADR-0024
  "Results on the cluster"): LAMMPS develop at a fixed commit, torch for CUDA 13.0, mace-torch and cuEquivariance at
  the versions that build's probe reported.

Toolchain (``BuildSpec.toolchain``):

* ``modules``: the cluster's compiler, MPI and CUDA modules (named in the profile or given), with conda for Python,
  torch and CMake only. This is how the validated build was made (gcc and Intel MPI from modules).
* ``conda``: compilers, MPICH and the CUDA compiler from conda-forge, for a machine without modules (a fresh Linux or
  WSL with only conda). Multi-node runs need the cluster's MPI, so a cluster build should use ``modules``.

User decision 2026-11-25: a kit holds build scripts and environment files only, never a compiled LAMMPS (GPL-2.0),
and carries LAMMPS's licence notice (``templates/lammps/``). Every site-specific value (paths, account, host,
modules) is filled from the cluster profile when the kit is written; nothing site-specific is in this module.
"""
from __future__ import annotations

import json
import shlex
from dataclasses import asdict, dataclass, field
from pathlib import Path, PurePosixPath

from .profile import ClusterProfile, LammpsEnv, LammpsInstall

LAMMPS_REPO = "https://github.com/lammps/lammps.git"
LAMMPS_STABLE = "stable_30Sep2026_update1"         # the newest stable release on 2026-11-25
ACE_REPO = "https://github.com/ACEsuit/lammps.git"
TORCH = "2.5.0"                                    # libtorch route: mace-torch 0.3.17 needs torch >= 2.5
CUDA_TAG = "cu121"                                 # libtorch route: torch and libtorch for CUDA 12.1
MACE_TORCH = "0.3.17"                              # libtorch route: this PC's MACE environment (tools/pixi.toml)
LIBTORCH_URL = (f"https://download.pytorch.org/libtorch/{CUDA_TAG}/"
                f"libtorch-cxx11-abi-shared-with-deps-{TORCH}%2B{CUDA_TAG}.zip")

# The validated ML-IAP build (see the module docstring). Every name and version was checked on PyPI and
# download.pytorch.org on 2026-11-25.
MLIAP = {"commit": "a0e2bd6efb3d67a29c0c4e4de3b19556ffdb9d5b", "branch": "develop", "date": "2026-10-15",
         "python": "3.10", "torch": "2.14.1", "cuda_tag": "cu130", "cuda_major": "13", "cuda_conda": "13.0",
         "mace_torch": "0.3.16", "cuequivariance": "0.13.0", "cupy": "cupy-cuda13x==14.2.0", "numpy": "2.2.6",
         "cython": "3.3.0", "gxx_conda": "13"}
# The fairchem route (ADR-0050 step A1; user 2026-12-18): UMA runs through fairchem-lammps' ``lmp_fc``, which drives
# LAMMPS through its Python module and computes forces with torch in a ``fix external`` callback. LAMMPS itself is
# the python-cpu build (CPU, no MPI, shared library); the GPU work is torch's. Pins read on PyPI and
# download.pytorch.org on 2026-12-18: fairchem-core 2.27.0 (2026-12-17; torch~=2.13.0, numpy<2.5, Python 3.11-3.14),
# fairchem-lammps 0.4.0 (2026-02-17, the newest on PyPI; Python 3.10-3.13; GPL-2.0, so MolForge never imports it:
# only the job runs it), torch 2.13.0 for CUDA 13.0 (the CUDA of the ML-IAP build validated on the cluster's A100s).
# fairchem-lammps 0.4.0 defaults spin to 0 (fairchem issue #2242): MolForge's jobs always give task, charge and spin.
FAIRCHEM = {"core": "2.27.0", "lammps": "0.4.0", "torch": "2.13.0", "cuda_tag": "cu130", "python": "3.12"}
TOOLCHAINS = ("modules", "conda")
NOTICE_DIR = Path(__file__).parent / "templates" / "lammps"
NOTICE_FILES = ("LAMMPS-NOTICE.txt", "LAMMPS-LICENSE.txt")

ROUTES = {
    "mace-libtorch": {"title": "MACE through pair_style mace (libtorch, ACEsuit's LAMMPS fork)",
                      "repo": ACE_REPO, "ref": "mace", "packages": ["ML-MACE"], "libtorch": True, "python_lmp": False},
    "mace-mliap": {"title": "MACE through pair_style mliap unified (official LAMMPS, KOKKOS on the GPU; beta upstream)",
                   "repo": LAMMPS_REPO, "ref": MLIAP["commit"], "packages": ["ML-IAP", "ML-SNAP", "PYTHON"],
                   "libtorch": False, "python_lmp": True},
    "none": {"title": "LAMMPS without MACE", "repo": LAMMPS_REPO, "ref": LAMMPS_STABLE, "packages": [],
             "libtorch": False, "python_lmp": False},
    # the NCMC exchange worker (ADR-0049; user 2026-12-17, the gate on the cluster): one process driving LAMMPS through
    # its Python module (liblammps.so), so no MPI; EXTRA-MOLECULE for dihedral_style fourier; numpy, scipy and RDKit
    # for MolForge's own code, which each job unpacks from its bundle
    "python-cpu": {"title": "LAMMPS with its Python module, CPU, no MPI (the NCMC exchange worker)",
                   "repo": LAMMPS_REPO, "ref": LAMMPS_STABLE, "packages": ["EXTRA-MOLECULE"], "libtorch": False,
                   "python_lmp": True, "mpi": False, "python": "3.12", "conda": ["numpy", "scipy", "rdkit"]},
    # UMA through lmp_fc (FAIRCHEM above): the python-cpu LAMMPS in an environment of its own, because fairchem-core
    # needs numpy < 2.5 and the NCMC environment has numpy 2.5; numpy comes from pip with fairchem's own bounds
    "fairchem": {"title": "LAMMPS with its Python module (CPU, no MPI) and fairchem on the GPU (UMA through lmp_fc)",
                 "repo": LAMMPS_REPO, "ref": LAMMPS_STABLE, "packages": [], "libtorch": False, "python_lmp": True,
                 "mpi": False, "python": FAIRCHEM["python"], "conda": [], "gpu_python": True},
}
BASE_PACKAGES = ["MANYBODY", "MOLECULE", "KSPACE", "EXTRA-PAIR"]
EXTRA_PACKAGES = {                                 # package -> extra CMake options (downloads at configure time)
    "ML-HDNNP": ["-D DOWNLOAD_N2P2=ON"],
    "ML-PACE": [],
    "ML-SNAP": [], "ML-POD": [], "ML-UF3": [], "MEAM": [], "REAXFF": [], "QEQ": [], "QTB": [], "RIGID": [], "EXTRA-FIX": [],
    "EXTRA-COMPUTE": [], "EXTRA-DUMP": [], "REACTION": [], "CLASS2": [], "OPENMP": [],
    # dump netcdf (ADR-0026 decision 1): libnetcdf from conda-forge in the environment; LAMMPS's FindNetCDF looks
    # under NETCDF_DIR (checked with a develop build in WSL, 2026-11-27: CMake found it, lmp -h lists "netcdf")
    "NETCDF": ['-D NETCDF_DIR="$PREFIX"'],
}
CONDA_FOR = {"ML-HDNNP": ["eigen"], "NETCDF": ["libnetcdf"]}     # conda-forge packages an extra package needs
ACCELERATORS = ("kokkos-cuda", "gpu-cuda", "none")
KOKKOS_ARCH = {"sm_70": "VOLTA70", "sm_75": "TURING75", "sm_80": "AMPERE80", "sm_86": "AMPERE86",
               "sm_89": "ADA89", "sm_90": "HOPPER90"}
# conda's compilers do not see the system's /usr/include, yet CMake finds the system's libz and LAMMPS then compiles
# its zlib code (vtk_writer.cpp: "zlib.h: No such file or directory", the user's cluster 2026-12-17): the environment
# carries its own zlib and CMake is pointed at it, which also replaces a value cached by a failed configure
ZLIB_CONDA = "zlib"
ZLIB_ARGS = ['-D ZLIB_INCLUDE_DIR="$PREFIX/include"', '-D ZLIB_LIBRARY="$PREFIX/lib/libz.so"']
CMAKE_SPEC = "cmake>=3.24,<4"                      # CMake 4 refuses ACEsuit's ML-MACE.cmake (minimum below 3.5)
# torch's pip wheels do not search the environment's lib folder, so the first import of torch loaded the system's old
# /lib64/libstdc++.so.6, and a conda library loaded later (ICU 79) then failed: "CXXABI_1.3.15 not found" (the
# user's cluster, fairchem probe, 2026-12-19). lmp_fc imports torch early too. The fairchem environment therefore puts
# its own lib folder first on LD_LIBRARY_PATH whenever it is activated (conda's activate.d / deactivate.d scripts),
# which jobs and probes both do; an existing environment gets the scripts at the fetch step.
LIBSTDCXX_FETCH = r"""    mkdir -p "$PREFIX/etc/conda/activate.d" "$PREFIX/etc/conda/deactivate.d"
    cat > "$PREFIX/etc/conda/activate.d/molforge-libpath.sh" <<'MOLFORGE_ACT'
# MolForge: the environment's libstdc++ before the system's (torch's wheels do not look in $CONDA_PREFIX/lib)
export MOLFORGE_SAVED_LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}"
export LD_LIBRARY_PATH="$CONDA_PREFIX/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
MOLFORGE_ACT
    cat > "$PREFIX/etc/conda/deactivate.d/molforge-libpath.sh" <<'MOLFORGE_ACT'
export LD_LIBRARY_PATH="${MOLFORGE_SAVED_LD_LIBRARY_PATH:-}"
[ -n "$LD_LIBRARY_PATH" ] || unset LD_LIBRARY_PATH
unset MOLFORGE_SAVED_LD_LIBRARY_PATH
MOLFORGE_ACT
    echo "activation scripts: $PREFIX/etc/conda/activate.d/molforge-libpath.sh"
"""
COMPILE_HOURS = 3                                  # build.slurm wall-time limit; a build takes about 1 h on 16 cores
COMPILE_CORES = 16
PROBE_MINUTES = 15


class BuildError(ValueError):
    pass


@dataclass
class BuildSpec:
    name: str
    route: str = "mace-libtorch"
    accelerator: str = "kokkos-cuda"
    cuda_arch: str = "sm_80"                       # A100
    packages: list[str] = field(default_factory=list)   # extra packages (EXTRA_PACKAGES)
    base: bool = True                              # BASE_PACKAGES too
    prefix: str = ""                               # conda environment path (default: <job area>/envs/<name>)
    cuda_module: str = ""                          # default: the profile's module for the route's CUDA (modules toolchain)
    conda_setup: str = ""                          # the line that puts conda on PATH (default: the profile's conda module)
    jobs: int = COMPILE_CORES
    toolchain: str = "modules"                     # "modules" (the cluster's compiler, MPI, CUDA) or "conda" (TOOLCHAINS)
    compiler_module: str = ""                      # modules toolchain, mace-mliap: the C/C++ compiler module (required)
    mpi_module: str = ""                           # modules toolchain, mace-mliap: default the profile's loaded MPI module
    host_arch: str = ""                            # optional Kokkos host architecture, e.g. ICELAKE, ZEN3

    def check(self) -> None:
        if self.route not in ROUTES:
            raise BuildError(f"route {self.route!r}: one of {', '.join(ROUTES)}")
        if self.toolchain not in TOOLCHAINS:
            raise BuildError(f"toolchain {self.toolchain!r}: one of {', '.join(TOOLCHAINS)}")
        if self.toolchain == "conda" and self.route != "mace-mliap":
            raise BuildError("the conda toolchain is written for the mace-mliap route only")
        if self.host_arch and not self.host_arch.isalnum():
            raise BuildError(f"host architecture {self.host_arch!r}: a Kokkos name such as ICELAKE or ZEN3")
        if self.accelerator not in ACCELERATORS:
            raise BuildError(f"accelerator {self.accelerator!r}: one of {', '.join(ACCELERATORS)}")
        if self.route == "mace-mliap" and self.accelerator != "kokkos-cuda":
            raise BuildError("the ML-IAP route runs MACE through KOKKOS on the GPU only (MACE docs): choose kokkos-cuda")
        if self.route == "python-cpu" and self.accelerator != "none":
            raise BuildError("the python-cpu route is a CPU build: choose accelerator none")
        if self.route == "fairchem" and self.accelerator != "none":
            raise BuildError("the fairchem route builds LAMMPS for the CPU (the model runs on the GPU through torch, "
                             "not through LAMMPS): choose accelerator none")
        if self.route == "mace-libtorch" and self.accelerator == "gpu-cuda":
            raise BuildError("pair_style mace runs on the GPU through KOKKOS, not the GPU package: choose kokkos-cuda "
                             "or none (CPU)")
        if self.accelerator != "none" and self.cuda_arch not in KOKKOS_ARCH:
            raise BuildError(f"CUDA architecture {self.cuda_arch!r}: one of {', '.join(KOKKOS_ARCH)}")
        bad = [p for p in self.packages if p not in EXTRA_PACKAGES]
        if bad:
            raise BuildError(f"unknown package(s) {', '.join(bad)}; choose from {', '.join(EXTRA_PACKAGES)}")

    @property
    def gpu(self) -> bool:
        return self.accelerator != "none"

    @property
    def probe_gpu(self) -> bool:
        """The probe runs on a GPU node: a CUDA build, or a route whose Python packages use the GPU (fairchem)."""
        return self.gpu or bool(ROUTES[self.route].get("gpu_python"))

    def all_packages(self) -> list[str]:
        r = ROUTES[self.route]
        acc = {"kokkos-cuda": ["KOKKOS"], "gpu-cuda": ["GPU"], "none": ["OPENMP"]}[self.accelerator]
        return list(dict.fromkeys([*(BASE_PACKAGES if self.base else []), *r["packages"], *acc, *self.packages]))


def default_area(profile: ClusterProfile) -> str:
    """The base folder for environments: the job area's parent on /work, never /home."""
    wd = PurePosixPath(profile.workdir or "")
    if not str(wd) or (profile.home and str(wd).startswith(profile.home.rstrip("/") + "/")):
        raise BuildError(f"the job folder of profile {profile.alias} ({profile.workdir or 'not set'}) is not outside "
                         "the home folder; give a prefix on the work or project file system")
    return str(wd)


def _module(profile: ClusterProfile, family: str, want: str) -> str:
    mods = profile.modules.get(family, [])
    return next((m.split(" ")[0] for m in mods if m.split(" ")[0].startswith(want)), "")


def _loaded(profile: ClusterProfile, family: str) -> str:
    """The module of ``family`` that the profile's recording shows loaded at login (``<L>``)."""
    return next((m.split(" ")[0] for m in profile.modules.get(family, []) if "<L>" in m), "")


def cuda_want(route: str) -> str:
    return f"cuda/{MLIAP['cuda_major']}" if route == "mace-mliap" else "cuda/12.1"


def resolve(spec: BuildSpec, profile: ClusterProfile) -> BuildSpec:
    """Fill the defaults that come from the profile (prefix, CUDA and conda modules)."""
    spec.check()
    s = BuildSpec(**asdict(spec))
    area = default_area(profile)
    s.prefix = s.prefix or f"{area}/envs/{s.name}"
    if s.prefix.startswith((profile.home or "/home/").rstrip("/") + "/"):
        raise BuildError(f"prefix {s.prefix} is under the home folder; environments go on /work")
    if s.toolchain == "conda":                      # compilers, MPI and CUDA come from conda-forge: no modules
        s.cuda_module = s.compiler_module = s.mpi_module = ""
    else:
        want = cuda_want(s.route)
        if s.gpu and not s.cuda_module:
            s.cuda_module = _module(profile, "cuda", want)
            if not s.cuda_module:
                raise BuildError(f"no {want} module in the profile; give the CUDA module that matches torch's CUDA "
                                 f"({want.split('/')[1]})")
        if s.route == "mace-mliap":
            s.mpi_module = s.mpi_module or _loaded(profile, "mpi")
            if not s.mpi_module:
                raise BuildError("no MPI module is loaded at login in the profile's recording; give the MPI module")
            if not s.compiler_module:
                raise BuildError("give the compiler module (the C/C++ compiler the cluster's MPI wraps, for example "
                                 "a gcc module); the system compiler is often too old for CUDA")
    if not s.conda_setup:
        conda = _module(profile, "python", "conda/") or _module(profile, "python", "mamba/")
        s.conda_setup = f"module load {conda}" if conda else ""
    return s


# --------------------------------------------------------------------------- files
def _mliap_yml(s: BuildSpec) -> str:
    """The validated ML-IAP build's packages. With the modules toolchain conda gives Python, torch and CMake only: the
    compiler, MPI and CUDA are the cluster's. With the conda toolchain they come from conda-forge too."""
    m = MLIAP
    deps = [f"python={m['python']}", "pip", CMAKE_SPEC, "make", "git", "curl", "setuptools", "wheel", "python-build"]
    deps += [d for p in s.packages for d in CONDA_FOR.get(p, [])]
    if s.toolchain == "conda":
        deps += [f"gcc_linux-64={m['gxx_conda']}", f"gxx_linux-64={m['gxx_conda']}", "mpich", "mpich-mpicxx"]
        if s.gpu:
            deps += [f"cuda-version={m['cuda_conda']}", "cuda-nvcc", "cuda-cudart-dev", "cuda-driver-dev"]
    tag = m["cuda_tag"] if s.gpu else "cpu"
    pip = [f"--extra-index-url https://download.pytorch.org/whl/{tag}", f"torch=={m['torch']}+{tag}",
           f"mace-torch=={m['mace_torch']}", f"numpy=={m['numpy']}", f"cython=={m['cython']}"]
    if s.gpu:
        pip += [f"cuequivariance=={m['cuequivariance']}", f"cuequivariance-torch=={m['cuequivariance']}",
                f"cuequivariance-ops-torch-cu{m['cuda_major']}=={m['cuequivariance']}", m["cupy"]]
    lines = [f"# MolForge build helper: conda environment for '{s.name}' ({ROUTES[s.route]['title']})",
             f"# pins of the validated build (MolForge buildenv.MLIAP); toolchain: {s.toolchain}",
             "channels:", "  - conda-forge", "  - nodefaults", "dependencies:", *[f"  - {d}" for d in deps],
             "  - pip:", *[f"    - {x}" for x in pip]]
    return "\n".join(lines) + "\n"


def environment_yml(s: BuildSpec) -> str:
    r = ROUTES[s.route]
    if s.route == "mace-mliap":
        return _mliap_yml(s)
    deps = [f"python={r.get('python', '3.11')}", "pip", CMAKE_SPEC, "make", "git", "curl", "unzip", "gcc_linux-64=12",
            "gxx_linux-64=12", *(["mpich", "mpich-mpicxx"] if r.get("mpi", True) else []), "setuptools", "wheel",
            ZLIB_CONDA, *r.get("conda", [])]
    deps += [d for p in s.packages for d in CONDA_FOR.get(p, [])]
    if r["python_lmp"]:
        deps += ["cython", "python-build"]
    pip = []
    if s.route == "fairchem":
        f = FAIRCHEM
        pip += [f"--extra-index-url https://download.pytorch.org/whl/{f['cuda_tag']}",
                f"torch=={f['torch']}+{f['cuda_tag']}", f"fairchem-core=={f['core']}", f"fairchem-lammps=={f['lammps']}"]
    if s.route.startswith("mace"):
        tag = CUDA_TAG if s.gpu else "cpu"
        pip += [f"--extra-index-url https://download.pytorch.org/whl/{tag}", f"torch=={TORCH}+{tag}",
                f"mace-torch{'[cueq,cueq-cuda-12]' if s.route == 'mace-mliap' else ''}=={MACE_TORCH}"]
        if s.route == "mace-mliap":
            pip.append("cupy-cuda12x")
    lines = [f"# MolForge build helper: conda environment for '{s.name}' ({r['title']})",
             "channels:", "  - conda-forge", "  - nodefaults", "dependencies:", *[f"  - {d}" for d in deps]]
    if pip:
        lines += ["  - pip:", *[f"    - {p}" for p in pip]]
    return "\n".join(lines) + "\n"


# A compile node has no GPU driver: liblammps.so links the CUDA toolkit's stub libcuda.so (soname libcuda.so.1), and
# linking lmp against liblammps.so then could not find libcuda.so.1 (the user's cluster, 2026-11-26: "undefined
# reference to cuStreamGetCtx"). ld looks the dependency up by its file name, libcuda.so.1, and the toolkit's stubs
# directory holds only libcuda.so, so the kit links libcuda.so.1 to the stub in a directory of its own and names that
# directory with -rpath-link (reproduced and checked with the conda toolchain's ld, 2026-11-26: -rpath-link to the
# stubs directory alone still fails). -rpath-link serves that link only and writes nothing into the program, so at run
# time the GPU node's driver is the one loaded.
STUB_FIND = ('CUDA_STUB=$(find -L "$CUDA_HOME" -name libcuda.so -path "*stubs*" -print -quit 2>/dev/null || true)\n'
             '[ -n "$CUDA_STUB" ] || { echo "no stubs/libcuda.so under $CUDA_HOME (CUDA_HOME is the CUDA toolkit)"; '
             'exit 1; }\n'
             'CUDA_STUBS="$SRC/cuda-driver-stub"\nmkdir -p "$CUDA_STUBS"\nln -sfn "$CUDA_STUB" "$CUDA_STUBS/libcuda.so.1"\n'
             'echo "CUDA driver stub for linking only: $CUDA_STUBS/libcuda.so.1 -> $CUDA_STUB"\n')
STUB_LINK = '-D CMAKE_EXE_LINKER_FLAGS="-Wl,-rpath-link,$CUDA_STUBS"'


def cmake_args(s: BuildSpec) -> list[str]:
    r = ROUTES[s.route]
    mliap = s.route == "mace-mliap"
    a = ["-D CMAKE_BUILD_TYPE=Release", '-D CMAKE_INSTALL_PREFIX="$PREFIX"', "-D CMAKE_CXX_STANDARD=17",
         "-D CMAKE_CXX_STANDARD_REQUIRED=ON", f"-D BUILD_MPI={'ON' if r.get('mpi', True) else 'OFF'}",
         "-D BUILD_SHARED_LIBS=ON", "-D BUILD_OMP=ON",
         '-D CMAKE_INSTALL_RPATH="$PREFIX/lib64;$PREFIX/lib' + (';$LIBTORCH/lib' if r["libtorch"] else '') + '"',
         "-D CMAKE_INSTALL_RPATH_USE_LINK_PATH=ON",
         # conda's compilers build against their own sysroot: the system's libpng and FFTW3 that CMake finds in
         # /usr/lib64 have no headers there (png.h, seen on the user's cluster 2026-11-25). Image output and a
         # system FFT are not needed for ML potentials: KISS FFT is LAMMPS's own.
         "-D WITH_PNG=OFF", "-D WITH_JPEG=OFF", "-D WITH_FFMPEG=OFF", "-D FFT=KISS"]
    if not mliap:                                        # its environment is the validated one (_mliap_yml)
        a += ZLIB_ARGS
    if mliap:                                            # the MPI the build script found (module or conda)
        a.append('-D MPI_CXX_COMPILER="$MPICXX"')
    a += [f"-D PKG_{p}=ON" for p in s.all_packages()]
    for p in s.packages:
        a += EXTRA_PACKAGES[p]
    if s.accelerator == "kokkos-cuda":
        # the validated ML-IAP build has Kokkos' OpenMP back end off (BUILD_OMP stays on)
        a += ["-D Kokkos_ENABLE_CUDA=ON", f"-D Kokkos_ENABLE_OPENMP={'OFF' if mliap else 'ON'}",
              f"-D Kokkos_ARCH_{KOKKOS_ARCH[s.cuda_arch]}=ON",
              '-D CMAKE_CXX_COMPILER="$SRC/lammps/lib/kokkos/bin/nvcc_wrapper"', '-D CUDAToolkit_ROOT="$CUDA_HOME"',
              '-D CMAKE_CUDA_HOST_COMPILER="$CXX"',      # libtorch's CUDA language took the system gcc 8.5 otherwise
              # Kokkos' nvcc_wrapper (the C++ compiler here) reads "@objects1.rsp" as a source file: with ~1,500
              # objects CMake links through a response file, and the link failed (clean WSL build, 2026-11-25)
              "-D CMAKE_CXX_USE_RESPONSE_FILE_FOR_OBJECTS=OFF",
              STUB_LINK]
        if s.host_arch:
            a.append(f"-D Kokkos_ARCH_{s.host_arch.upper()}=ON")
    elif s.accelerator == "gpu-cuda":
        a += ["-D GPU_API=cuda", f"-D GPU_ARCH={s.cuda_arch}", '-D CUDAToolkit_ROOT="$CUDA_HOME"', STUB_LINK]
    if r["libtorch"]:
        a.append('-D CMAKE_PREFIX_PATH="$LIBTORCH"')
    if r["python_lmp"]:
        a += [*(["-D MLIAP_ENABLE_PYTHON=ON"] if mliap else []), '-D Python_EXECUTABLE="$(command -v python)"']
    return a


def build_sh(s: BuildSpec, profile: ClusterProfile) -> str:
    r = ROUTES[s.route]
    q = shlex.quote
    area = default_area(profile)
    args = " \\\n    ".join(cmake_args(s))
    mods = [x for x in (s.compiler_module, s.mpi_module) if x]
    tool = ""
    if s.route == "mace-mliap" and s.toolchain == "modules":
        tool = (f"module load {' '.join(mods)}\n"
                'export CC=$(command -v gcc) CXX=$(command -v g++)\n'
                'MPICXX=$(command -v mpigxx || command -v mpicxx || true)\n')
    elif s.route == "mace-mliap":
        tool = 'MPICXX="$PREFIX/bin/mpicxx"\n'
    if s.route == "mace-mliap":
        tool += ('[ -n "$MPICXX" ] && [ -x "$MPICXX" ] || { echo "no MPI C++ wrapper (mpigxx or mpicxx) after the '
                 'toolchain set-up"; exit 1; }\necho "compiler: $CXX; MPI wrapper: $MPICXX"\n')
    if s.gpu and s.toolchain == "conda":
        cuda = ('CUDA_HOME="$PREFIX"\nexport CUDA_HOME\n'
                'export NVCC_WRAPPER_DEFAULT_COMPILER="$CXX"\n')
    elif s.gpu:
        cuda = (f"module load {s.cuda_module}\n"
                'CUDA_HOME=${CUDA_HOME:-$(dirname "$(dirname "$(command -v nvcc)")")}\nexport CUDA_HOME\n'
                'export NVCC_WRAPPER_DEFAULT_COMPILER="$CXX"\n')
    else:
        cuda = ""
    if s.gpu:
        cuda += STUB_FIND
    cuda = tool + cuda
    allmods = [x for x in (s.compiler_module, s.mpi_module, s.cuda_module) if x]
    modcheck = (f"""    # the modules must exist before the long fetch: a wrong name stops here, on the login node
    ( module load {' '.join(allmods)} >/dev/null 2>&1 ) || {{ echo "module load {' '.join(allmods)} failed: check the names with 'module avail' and write the kit again"; exit 1; }}
""" if allmods else "")
    ref = r["ref"]
    if len(ref) == 40 and all(c in "0123456789abcdef" for c in ref):     # a commit: fetched by its hash
        clone = (f'git init -q "$SRC/lammps"\n        git -C "$SRC/lammps" remote add origin {q(r["repo"])}\n'
                 f'        git -C "$SRC/lammps" fetch --depth 1 origin {ref}\n'
                 f'        git -C "$SRC/lammps" checkout -q FETCH_HEAD')
    else:
        clone = f'git clone --depth 1 --branch {q(ref)} {q(r["repo"])} "$SRC/lammps"'
    # an environment made before the kit listed zlib gets it here (ZLIB_CONDA)
    zlib_fetch = ("" if s.route == "mace-mliap" else
                  '    if [ ! -f "$PREFIX/include/zlib.h" ]; then\n'
                  '        echo "the environment has no zlib.h: installing conda-forge zlib"\n'
                  f'        "$CONDA" install -p "$PREFIX" -y -c conda-forge --override-channels {ZLIB_CONDA}\n'
                  '    fi\n')
    libpath_fetch = LIBSTDCXX_FETCH if s.route == "fairchem" else ""
    libtorch_fetch = f"""    if [ ! -f "$LIBTORCH/share/cmake/Torch/TorchConfig.cmake" ]; then
        mkdir -p "$PREFIX/opt"
        curl -fL --retry 3 -o "$SRC/libtorch.zip" {q(LIBTORCH_URL.replace('/' + CUDA_TAG + '/', '/cpu/').replace('%2B' + CUDA_TAG, '%2Bcpu') if not s.gpu else LIBTORCH_URL)}
        sha256sum "$SRC/libtorch.zip" | cut -d' ' -f1 > "$SRC/libtorch.zip.sha256"
        unzip -q "$SRC/libtorch.zip" -d "$PREFIX/opt"
    fi
""" if r["libtorch"] else ""
    py_install = ('    cmake --build "$SRC/build" --target install-python\n'
                  '    "$PREFIX/bin/python" -c "import lammps; print(\'lammps python module\', lammps.__version__)"\n'
                  if r["python_lmp"] else "")
    if s.route == "python-cpu":           # the library starts and has the styles the NCMC worker uses
        py_install += ('    "$PREFIX/bin/python" -c "from lammps import lammps; L = lammps(cmdargs=[\'-log\', '
                       '\'none\', \'-screen\', \'none\']); print(\'dihedral fourier\', L.has_style(\'dihedral\', '
                       '\'fourier\'), \'fix external\', L.has_style(\'fix\', \'external\')); import numpy, scipy, '
                       'rdkit; print(\'numpy\', numpy.__version__, \'scipy\', scipy.__version__, \'rdkit\', '
                       'rdkit.__version__)"\n')
    if s.route == "fairchem":             # the library has fix external, and fairchem and lmp_fc are installed
        py_install += ('    "$PREFIX/bin/python" -c "import torch, importlib.metadata as m; from lammps import lammps; '
                       'import fairchem.lammps.lammps_fc; L = lammps(cmdargs=[\'-log\', \'none\', \'-screen\', '
                       '\'none\', \'-nocite\']); print(\'fix external\', L.has_style(\'fix\', \'external\')); '
                       'print(\'torch\', torch.__version__, \'fairchem-core\', m.version(\'fairchem-core\'), '
                       '\'fairchem-lammps\', m.version(\'fairchem-lammps\'))"\n'
                       '    command -v lmp_fc || { echo "lmp_fc is not on PATH in the environment"; exit 1; }\n')
    mliap = s.route == "mace-mliap"
    tag = (MLIAP["cuda_tag"] if mliap else CUDA_TAG) if s.gpu else "cpu"
    record = {"name": s.name, "route": s.route, "title": r["title"], "repo": r["repo"], "ref": r["ref"],
              "accelerator": s.accelerator, "cuda_arch": s.cuda_arch if s.gpu else "", "packages": s.all_packages(),
              "toolchain": s.toolchain, "cuda_module": s.cuda_module, "compiler_module": s.compiler_module,
              "mpi_module": s.mpi_module, "host_arch": s.host_arch,
              "torch": f"{MLIAP['torch'] if mliap else TORCH}+{tag}" if r["libtorch"] or mliap else "",
              "mace_torch": (MLIAP["mace_torch"] if mliap else MACE_TORCH) if s.route.startswith("mace") else "",
              "pins": dict(MLIAP) if mliap else dict(FAIRCHEM) if s.route == "fairchem" else {},
              "written_by": "MolForge build helper"}
    return f"""#!/bin/bash
# MolForge build helper: LAMMPS environment '{s.name}' ({r['title']}).
# Written by MolForge for you to run on the cluster; MolForge never runs it. It downloads the LAMMPS source
# (GPL-2.0; see LAMMPS-NOTICE.txt) and compiles it here: no LAMMPS program is shipped with the kit. Steps:
#     bash build.sh fetch      on a login node: needs the internet (conda packages, the LAMMPS source{', libtorch' if r['libtorch'] else ''})
#     bash build.sh compile    compiles and installs (or: sbatch build.slurm, which runs this on a CPU node)
#     bash build.sh            both
# Everything goes under {area} (not /home): the environment {s.prefix}, the source and build in
# {area}/build/{s.name}, and the conda and pip caches. A log of every run is appended to build.log.
set -euo pipefail
STAGE=${{1:-all}}
PREFIX={q(s.prefix)}
SRC={q(area + '/build/' + s.name)}
LIBTORCH="$PREFIX/opt/libtorch"
export CONDA_PKGS_DIRS={q(area + '/conda-pkgs')}
export PIP_CACHE_DIR={q(area + '/pip-cache')}
mkdir -p "$SRC" "$CONDA_PKGS_DIRS" "$PIP_CACHE_DIR"
cd "$(dirname "$0")"
exec > >(tee -a build.log) 2>&1
echo "=== $(date -Iseconds) build.sh $STAGE on $(hostname)"
# /etc/profile is not written for strict mode (Ubuntu's byobu script reads an unset variable): load it without
if ! type module >/dev/null 2>&1; then set +eu; [ -r /etc/profile ] && . /etc/profile; set -eu; fi
set +u
{s.conda_setup}
# the conda the line above provides, not a login's `conda init` function or a stale CONDA_EXE (an older Anaconda)
CONDA=$(type -P conda || true)
[ -n "$CONDA" ] || {{ echo "no conda on PATH after: {s.conda_setup}"; exit 1; }}
echo "conda: $CONDA"
eval "$("$CONDA" shell.bash hook)"
set -u

if [ "$STAGE" = fetch ] || [ "$STAGE" = all ]; then
{modcheck}    if [ ! -f "$PREFIX/.molforge_env_ok" ]; then
        if [ -e "$PREFIX" ]; then
            echo "$PREFIX exists but this script did not finish creating it. Remove it yourself"
            echo "(conda env remove -p $PREFIX) and run 'bash build.sh fetch' again."
            exit 1
        fi
        conda env create -p "$PREFIX" -f environment.yml
        touch "$PREFIX/.molforge_env_ok"
    fi
    # CMake 4 refuses projects that ask for compatibility below 3.5, as ACEsuit's ML-MACE.cmake does (seen on the
    # user's cluster 2026-11-25 with cmake 4.5.1): keep CMake 3 in the environment
    if "$PREFIX/bin/cmake" --version | head -n 1 | grep -qE "version ([4-9]|[1-9][0-9])\\."; then
        echo "the environment has $("$PREFIX/bin/cmake" --version | head -n 1): installing CMake 3"
        "$CONDA" install -p "$PREFIX" -y -c conda-forge --override-channels {q(CMAKE_SPEC)}
    fi
{zlib_fetch}{libpath_fetch}    if [ ! -d "$SRC/lammps/cmake" ]; then
        rm -rf "$SRC/lammps"
        {clone}
    fi
{libtorch_fetch}fi

if [ "$STAGE" = compile ] || [ "$STAGE" = all ]; then
    set +u
    conda activate "$PREFIX"
    export PATH="$PREFIX/bin:$PATH"          # the environment's own python, cmake and compilers first
    {cuda.replace(chr(10), chr(10) + '    ').rstrip()}
    set -u
    [ -d "$SRC/lammps" ] || {{ echo "no source in $SRC/lammps: run 'bash build.sh fetch' on a login node first"; exit 1; }}
    CMAKE_MAJOR=$(cmake --version | head -n 1 | sed -E 's/.*version ([0-9]+).*/\\1/')
    if [ "$CMAKE_MAJOR" -ge 4 ]; then
        echo "CMake $CMAKE_MAJOR cannot configure this source: run 'bash build.sh fetch' on a login node (it installs CMake 3)"
        exit 1
    fi
    # a cache written by another CMake version (for example a failed CMake 4 configure) is started again
    if [ -f "$SRC/build/CMakeCache.txt" ] && ! grep -q "^CMAKE_CACHE_MAJOR_VERSION:INTERNAL=$CMAKE_MAJOR\\$" "$SRC/build/CMakeCache.txt"; then
        rm -rf "$SRC/build"
    fi
    cmake -S "$SRC/lammps/cmake" -B "$SRC/build" \\
    {args}
    cmake --build "$SRC/build" -j {s.jobs}
    cmake --install "$SRC/build"
{py_install}    COMMIT=$(git -C "$SRC/lammps" rev-parse HEAD)
    "$PREFIX/bin/python" - "$PREFIX/molforge_build.json" "$COMMIT" <<'MOLFORGE_PY'
import datetime, json, os, subprocess, sys
rec = json.loads({json.dumps(json.dumps(record))})
rec["commit"] = sys.argv[2]
rec["prefix"] = os.path.dirname(sys.argv[1])
rec["built"] = datetime.datetime.now().isoformat(timespec="seconds")
rec["cmake_args"] = {json.dumps(cmake_args(s))}
for k, cmd in (("cxx", [os.environ.get("CXX", "c++"), "--version"]), ("nvcc", ["nvcc", "--version"])):
    try:
        out = subprocess.run(cmd, capture_output=True, encoding="utf-8", errors="replace").stdout.strip().splitlines()
        rec[k] = out[0] if k == "cxx" else out[-1]
    except (OSError, IndexError):
        rec[k] = ""
try:
    rec["libtorch_sha256"] = open("{area}/build/{s.name}/libtorch.zip.sha256").read().strip()
except OSError:
    pass
json.dump(rec, open(sys.argv[1], "w"), indent=1)
print("build record:", sys.argv[1])
MOLFORGE_PY
    # not "lmp -h | head": under pipefail, head closing the pipe early reads as lmp failing (clean WSL build, 2026-11-25)
    if "$PREFIX/bin/lmp" -h > "$SRC/lmp_h.txt" 2>&1; then head -n 3 "$SRC/lmp_h.txt"
    else echo "lmp cannot start on this node (a CUDA build needs a GPU node's driver); the probe job checks it on a GPU node"; fi
    echo "=== built. Next: sbatch probe_{s.name}.slurm, then bring probe_{s.name}.txt back to MolForge"
fi
"""


def build_slurm(s: BuildSpec, profile: ClusterProfile, account: str, partition: str = "") -> str:
    part = partition or next((p["name"] for p in profile.partitions if p.get("default")), "")
    return f"""#!/bin/bash
#SBATCH --job-name=molforge-build-{s.name}
{f'#SBATCH --partition={part}' + chr(10) if part else ''}#SBATCH --account={account}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={s.jobs}
#SBATCH --time={COMPILE_HOURS:02d}:00:00
#SBATCH --output=slurm-%j.out
cd "${{SLURM_SUBMIT_DIR:-$PWD}}"
bash build.sh compile
"""


def planned_env(s: BuildSpec) -> LammpsEnv:
    """The environment the kit builds, before its probe: what jobs will set up and start."""
    mods = [x for x in (s.compiler_module, s.mpi_module, s.cuda_module) if x]
    setup = [x for x in (s.conda_setup, f"module load {' '.join(mods)}" if mods else "") if x]
    li = LammpsInstall(exe="lmp", launcher="mpirun" if ROUTES[s.route].get("mpi", True) else "",
                       packages=s.all_packages(),
                       accelerators=(["kokkos"] if s.accelerator == "kokkos-cuda" else
                                     ["gpu"] if s.accelerator == "gpu-cuda" else ["omp"]),
                       kokkos_gpu=s.accelerator == "kokkos-cuda", gpu_api="cuda" if s.accelerator == "gpu-cuda" else "")
    # Triton (through torch and cuEquivariance) compiles a helper with a C compiler at run time: on a machine with
    # no system compiler, MACE's first force call failed until CC named the environment's (clean WSL build,
    # 2026-11-25). The modules toolchain's compiler module provides one.
    env_vars = {"CC": f"{s.prefix}/bin/x86_64-conda-linux-gnu-cc"} if s.toolchain == "conda" else {}
    return LammpsEnv(name=s.name, kind="conda", lammps=li, conda_prefix=s.prefix, setup=setup, env_vars=env_vars,
                     mace_routes=[s.route.split("-", 1)[1]] if s.route.startswith("mace") else [],
                     cuda_arch=[s.cuda_arch] if s.gpu else [], planned=True,
                     notes=[f"defined by the build helper ({ROUTES[s.route]['title']}); run its probe after building"])


def write_kit(spec: BuildSpec, profile: ClusterProfile, account: str, register: bool = True) -> dict:
    """Write the kit for ``spec`` and (``register``) add the planned environment to the profile. Returns the folder,
    the files, the projected SUs and the commands. No connection."""
    from . import allocations
    from .envprobe import probe_job, probe_name, probe_script
    if not account:
        raise BuildError("name the allocation the build and probe jobs are charged to (never the default account)")
    s = resolve(spec, profile)
    folder = profile.env_dir() / s.name
    folder.mkdir(parents=True, exist_ok=True)
    env = planned_env(s)
    gpu_part = profile.gpu_partition()
    files = {"environment.yml": environment_yml(s), "build.sh": build_sh(s, profile),
             "build.slurm": build_slurm(s, profile, account),
             f"{probe_name(env)}.sh": probe_script(env),
             f"{probe_name(env)}.slurm": probe_job(env, profile, account, gpu_part if s.probe_gpu else
                                                   _cpu_partition(profile), PROBE_MINUTES, gpu=s.probe_gpu)}
    for n in NOTICE_FILES:                               # LAMMPS's licence travels with every kit (user, 2026-11-25)
        files[n] = (NOTICE_DIR / n).read_text(encoding="utf-8")
    build_su = profile.su(COMPILE_HOURS, s.jobs)
    probe_su = profile.su(PROBE_MINUTES / 60, 1, 1 if s.probe_gpu else 0)
    remote = f"{default_area(profile)}/kits/{s.name}"
    from .bundle import ssh_target
    so, co, target = ssh_target(profile)
    ssh = f"ssh {so} {target}".replace("  ", " ")
    scp = f"scp {co}".strip()
    cost = (f"build.slurm: at most {build_su:.0f} SU ({s.jobs} cores, {COMPILE_HOURS} h limit; a build takes about "
            f"1 h, so about {profile.su(1, s.jobs):.0f} SU)" if build_su is not None else "build.slurm: SUs unknown")
    pcost = (f"{probe_name(env)}.slurm: at most {probe_su:.1f} SU ({'1 GPU' if s.probe_gpu else '1 core'}, "
             f"{PROBE_MINUTES} min limit; it takes 1-3 min, about {profile.su(3 / 60, 1, 1 if s.probe_gpu else 0):.2f} SU)"
             if probe_su is not None else
             f"{probe_name(env)}.slurm: SUs unknown (the profile has no GPU rate)")
    readme = f"""MolForge build kit: LAMMPS environment '{s.name}'
{'=' * (41 + len(s.name))}

{ROUTES[s.route]['title']}
Packages:     {' '.join(s.all_packages())}
Accelerator:  {s.accelerator}{' (LAMMPS on the CPU; the model runs on the GPU through torch)' if s.route == 'fairchem' else ''}{f' ({s.cuda_arch}' + (f', CUDA module {s.cuda_module}' if s.cuda_module else ', CUDA from conda') + ')' if s.gpu else ''}
Toolchain:    {s.toolchain}{(': ' + ', '.join(x for x in (s.compiler_module, s.mpi_module) if x)) if s.toolchain == 'modules' and (s.compiler_module or s.mpi_module) else (': compilers, MPICH and CUDA from conda-forge' if s.toolchain == 'conda' else '')}
Source:       {ROUTES[s.route]['repo']} at {ROUTES[s.route]['ref']}
Licence:      LAMMPS is GPL-2.0 (LAMMPS-NOTICE.txt, LAMMPS-LICENSE.txt). This kit holds scripts and environment
              files only; build.sh downloads the source and compiles it on the cluster.
Environment:  {s.prefix}
Charged to:   allocation {account} (named in build.slurm and {probe_name(env)}.slurm)
Projected:    {cost}
              {pcost}

MolForge does not connect to the cluster; you run these commands.

1. Upload this folder

    {ssh} "mkdir -p {remote.rsplit('/', 1)[0]}"
    {scp} -r "{folder}" {target}:{remote.rsplit('/', 1)[0]}/

2. Fetch on a login node (needs the internet; creates the conda environment, clones the source). It takes
   10-30 min; if your connection may drop, log in and run it inside tmux or screen instead.

    {ssh} "cd {remote} && bash -l build.sh fetch"

3. Compile on a CPU node (or on the login node with: bash -l build.sh compile)

    {ssh} "cd {remote} && bash -lc 'sbatch build.slurm'"

   It ends with "=== built". If it fails, bring back build.log.

4. Probe the environment on a {'GPU' if s.probe_gpu else 'CPU'} node, then copy the output back

    {ssh} "cd {remote} && bash -lc 'sbatch {probe_name(env)}.slurm'"
    {scp} {target}:{remote}/{probe_name(env)}.txt "{folder}"

5. Load it into MolForge

    molforge cluster env-import {profile.alias} "{folder / (probe_name(env) + '.txt')}"
"""
    files["README.txt"] = readme
    for n, text in files.items():
        (folder / n).write_text(text, encoding="utf-8", newline="\r\n" if n == "README.txt" and _win() else "\n")
    (folder / "spec.json").write_text(json.dumps(asdict(s), indent=1), encoding="utf-8")
    # the ledger keeps the expected cost (a build takes about 1 h, a probe about 3 min); README.txt gives the limits
    if build_su is not None:
        allocations.record(f"kit:{s.name}:build", account, profile.su(1, s.jobs), f"build {s.name} (expected)")
    if probe_su is not None:
        allocations.record(f"kit:{s.name}:probe", account, profile.su(3 / 60, 1, 1 if s.probe_gpu else 0),
                           f"probe {s.name} (expected)")
    if register:
        existing = next((e for e in profile.environments if e.name == s.name), None)
        if existing is None or existing.planned:
            profile.set_env(env)
            profile.save()
    return {"folder": folder, "files": sorted(files), "spec": s, "env": env, "build_su": build_su,
            "probe_su": probe_su, "remote": remote}


def _cpu_partition(profile: ClusterProfile) -> str:
    """The profile's default CPU partition, else none named (the cluster's default)."""
    return next((p["name"] for p in profile.partitions if p.get("default") and p["name"] not in profile.gpu_partitions),
                "")


def _win() -> bool:
    import os
    return os.name == "nt"
