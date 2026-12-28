# ADR-0024: Cluster LAMMPS environments, and MACE on the cluster

**Status:** Accepted 2026-11-25. The user specified the design in their request of 2026-11-25. They chose both MACE
routes and their own MACE-OFF24 medium for the validation. Built 2026-11-25; the cluster side waits for the user's
build and probe.

## Context

- **One build per profile.** A cluster profile had a single LAMMPS: the module build found by detection (ADR-0018),
  with an optional CPU sibling for jobs without GPUs.
- **No MACE route on the cluster.** MACE needs either `pair_style mace` (ACEsuit's LAMMPS fork, libtorch) or
  `pair_style mliap unified` (ML-IAP with Python, KOKKOS on the GPU). The cluster's modules have neither, so MACE ran
  only on this PC, through ASE (ADR-0022 step 5).
- **No agent connections.** Since 2026-11-16 agents may not connect to the cluster at all, so a new build cannot be
  detected by connecting. Whatever MolForge learns about it comes from files the user runs and brings back.

## Decision

### 1. Environments (`remote/profile.py`)

A profile holds named `LammpsEnv`s:
- `module`: the profile's own `lammps`/`lammps_cpu`, unchanged on disk, so old profiles still load;
- `conda`: an environment path, the binary in it, and setup lines;
- `custom`: a binary path plus the modules and variables it needs.

What belongs to each environment:
- **Recorded per environment:** packages, styles, launcher, MPI, CUDA architectures, Python packages, the build
  record and the hash of its conda export.
- **Choosing one.** `Resources.env` names the job's environment; `""` means `profile.default_env`, which is `module`
  unless the user changes it.
- **Checks.** `check_compatibility` and the ML-potential build check (`mlip.check_build`) use the chosen environment.
- **Charging.** `su_per_core_hour` and `su_per_gpu_hour` belong to the profile. Your profile's GPU rate is 64 SU per
  GPU hour, measured from job 944660-2 (`docs/benchmark.md`). GPU jobs are now charged per GPU hour in the ledger.

### 2. Detection without connecting (`remote/envprobe.py`)

`probe_script(env)` writes a read-only bash probe. Its sections:
- the modules loaded before and after setup;
- `lmp -h` (with the same fallbacks as detection);
- `ldd` on the binary and on `liblammps.so`;
- the MPI's own report (`mpichversion`, `ompi_info`) and `srun --mpi=list`;
- `nvidia-smi` and the `sm_XX` architectures compiled into the binary;
- the Python packages (torch with its CUDA and arch list, mace-torch, cuEquivariance, cupy, the lammps module);
- `conda env export`;
- MolForge's build record.

`probe_job` wraps the probe as a short SLURM job on one GPU. A CUDA build cannot start on a login node, which has no
GPU driver; the probe recognises that case and says so.

`parse_probe` is pure:
- **MPI.** It classifies the MPI from `ldd`: Open MPI (`libmpi.so.40`), MPICH ABI (`libmpi.so.12`), or Intel MPI and
  MVAPICH by path, and whether it comes from the conda environment.
- **Launcher.** The launcher is `srun` when the MPI can start under SLURM: the cluster's own MPI, Open MPI with SLURM
  and PMIx support, or MPICH configured with PMI and a matching srun plugin. Otherwise it is `mpirun`, and a run
  over several nodes on a conda MPI gets a warning.
- **Module conflicts.** A conflict is a module loaded at login (for example Intel MPI's `libmpi.so.12`) that shadows
  the environment's own MPI. It becomes a targeted `module unload`, and jobs never run `module purge` unless the
  environment sets it (user, 2026-11-25).
- **Export hash.** The conda export's sha256 is taken without its `name:` and `prefix:` lines.

`import_probe` stores the result in the profile and keeps the raw output and the export beside it
(`<alias>.envs/`). `anonymise` replaces the user, host, home and node names; its output is the test fixture.
`tests/fixtures/remote/probe_conda_synthetic.txt` is hand-written in the probe's layout until the first real output
replaces it.

### 3. Job scripts (`remote/scheduler.py`, templates)

The environment's lines come first, in this order:
1. `module purge`, only if set;
2. targeted unloads;
3. the setup lines;
4. `eval "$(<conda> shell.bash hook)"` with the conda executable the probe found;
5. `conda activate <path>`;
6. exports.

Then:
- **Before LAMMPS.** Jobs may run `pre_commands` (for example a model conversion); a failing one ends the job with
  its exit code.
- **Elapsed time.** `.molforge_elapsed` records the whole job's time, which is what the GPU charge uses.
- **Provenance.** Each run's provenance gets `environment`: name, kind, path, setup lines, the conda-export hash,
  the LAMMPS version and git commit, build flags (compiler, C++ standard, MPI line, KOKKOS and GPU configuration),
  the build record, MPI, CUDA architectures and Python packages.
- **Run-time check.** The job's diagnostics export the conda environment again. Import Results compares its hash
  with the probe's and warns if the environment changed.

### 4. Build helper (`remote/buildenv.py`)

`BuildSpec` holds:
- the route: `mace-libtorch`, `mace-mliap` or `none`;
- the accelerator: KOKKOS CUDA, GPU package CUDA or CPU;
- the CUDA architecture (sm_80 for the A100);
- extra packages (ML-PACE, ML-HDNNP with its n2p2 download, and others);
- the environment path.

`write_kit` writes `environment.yml`, `build.sh`, `build.slurm`, the probe and its job, and a README with the
account and the projected SUs. It registers the environment as *planned*.
- **Location.** Environments go under the job area on /work, never /home, together with the conda package cache and
  the pip cache.
- **Two stages.** `build.sh fetch` needs the internet and runs on a login node; `build.sh compile` runs as a CPU job
  or on the login node.
- **Versions.**
  - torch 2.5.0+cu121: mace-torch 0.3.17 needs torch ≥ 2.5, and MACE's ML-IAP page advises ≤ 2.5.0.
  - The cluster's `cuda/12.1.1` module.
  - mace-torch pinned to this PC's version, 0.3.17.
  - libtorch 2.5.0 (cxx11 ABI) for the libtorch route.
  - `stable_30Sep2026_update1` for official LAMMPS.
  - ACEsuit's branch `mace` for the fork.
- **Build record.** The build writes `molforge_build.json` with the source commit, the CMake arguments, the compilers
  and the libtorch zip's sha256.

None of this has run yet: there is no Linux on this PC (no WSL or Docker). The scripts pass `bash -n`, and the probe
script was run for real in bash on this PC against its own LAMMPS.

### 5. MACE on the cluster (`potentials/kinds.Mace`, `potentials/mace_validate.py`)

**Choosing the route.** `Mace.route_of(build)` picks the route a build supports:
- `libtorch` (`pair_style mace no_domain_decomposition`, `<model>-lammps.pt`);
- otherwise `mliap` (`pair_style mliap unified <model>-mliap_lammps.pt 0`).

The model is converted in the job's first step, on the node and with that environment's torch:
`create_lammps_model --dtype float64`, plus `--format=mliap` for the ML-IAP route, which converts on the GPU. The GPU
flags are the MACE docs' for each route.

**Validation** (`molforge mace-validate`):
- **Box and reference.** It packs 8 ethanol + 40 water molecules (192 atoms, a 12.39 Å cell, wider than twice
  MACE-OFF24's 6 Å cutoff) and computes the local ASE single point in float64.
- **Bundles.** It writes one bundle per environment: partition `gpu`, 1 GPU with 16 cores, a 30-minute limit,
  charged to hpc_alloc_A. Each is projected at about 10.7 SU (about 10 minutes at 64 SU per GPU hour; capped at
  32 SU).
- **Import.** Import Results compares the cluster energy and forces with the reference (`compare`): it passes at
  ≤ 1e-5 eV/atom and a largest force difference ≤ 1e-4 eV/Å, since both sides run float64.

**Local reference, 2026-11-25.** MACE-OFF24 medium (sha256 e5ccf583…; ASL accepted 2026-11-25), on this PC's RTX
4050 in float64:
- E = −117008.19254 eV (−609.417669 eV/atom);
- largest force 3.663 eV/Å, RMS 0.974 eV/Å;
- net force 0 to 1e-8;
- 1.4 s.

## Results on the cluster (2026-11-25)

**The user's existing build is an environment.** MolForge found it with a survey of the build folder (`envsurvey`:
its CMakeCache, the job scripts that run it and the files they source) and confirmed it with a probe on a GPU node.
The environment `mlenv-mliap`:
- **Build:** LAMMPS 30 Sep 2026 develop (a0e2bd6) with KOKKOS, ML-IAP, ML-SNAP and PYTHON; CUDA sm_80; the
  cluster's Intel MPI, started with `srun --mpi=pmi2`.
- **Python:** torch 2.14.1+cu130, mace-torch 0.3.16 and cuEquivariance 0.13.0.
- **Setup:** copied line for line from the user's `common_env.sh`: `module purge`, `cuda/13.1.0`, PATH and
  LD_LIBRARY_PATH by hand, no `conda activate`.

It stands in for the `mace-mliap` kit.

**Validation**, ML-IAP route, same 192-atom box, float64 on both sides, on one A100:

| Model | ΔE (cluster − local) | max \|ΔF\| | RMS ΔF | SU |
|---|---|---|---|---|
| MACE-OFF24 medium | −1.4e-10 eV/atom | 1.9e-8 eV/Å | 1.8e-9 eV/Å | 0.78 |
| the user's reaction fine-tune of MACE-OFF24, seed 42 | −1.5e-10 eV/atom | 1.9e-8 eV/Å | 1.8e-9 eV/Å | 0.73 |

Each job took about 45 s. The import confirmed that `pair mliap/kk` ran on the GPU (a KOKKOS device neighbour list).

**What the first real runs corrected:**
- **Wrong conda and python.** The login's `CONDA_EXE` named an older Anaconda, and `python` resolved outside the
  environment. Fix: conda comes from PATH (`type -P`) and `<prefix>/bin` goes first.
- **CMake 4** refuses ACEsuit's `ML-MACE.cmake`. Fix: CMake is pinned below 4.
- **System libpng and FFTW** have no headers for conda's compilers. Fix: no image output, and KISS FFT.
- **The newer `lmp -h` layout.** LAMMPS 30 Sep 2026 develop lists styles without a blank line under each heading,
  so no styles or packages were read. Fix: the parser accepts both layouts.
- **"ompi" inside `/compilers/intel/mpi/`** classified Intel MPI as Open MPI. Fix: a stricter match.
- **Git Bash rewrote a cluster path** into `C:/Program Files/Git/...`. Fix: `env-survey` refuses a path that does
  not start with `/`.
- **KOKKOS refuses type labels in data files** ("Label maps are currently not supported with Kokkos"; the first
  validation job, 0.76 SU). Fix: MACE data files are written without labels, and staging refuses a labelled data
  file under `-k on`.
- **One reference file for every potential.** Fix: each validated potential keeps its own reference.
- **A KOKKOS GPU run read as CPU only.** Fix: the import now recognises KOKKOS GPU runs.

## Consequences

- Existing profiles and jobs are unchanged: the default environment stays `module`.
- **What the user runs.** For each kit: fetch, compile and probe, then bring back `probe_<name>.txt`. MolForge then
  imports it (`molforge cluster env-import`) and exports the validation bundles (`molforge mace-validate`). Until the
  probe, an environment is *planned*: its styles are unknown, and a bundle for it carries a warning.
- **The fixture.** The first real probe output, anonymised (`env-import --fixture`), replaces the synthetic fixture.
- **RANN.** An environment built with the RANN developers' fork (ranndip/ML-RANN) would be the way to run RANN
  correctly (ADR-0022, RANN cause).

## Amendment 1 (2026-11-25): the validated build as the shipped kit

User decision, before the user's working conda/LAMMPS set-up goes into MolForge:
- **No site-specific content.** Paths, account, host and module names are filled from the cluster profile when a kit
  is written. `buildenv.py` names none; a test checks this.
- **Scripts and environment files only.** A kit never contains a compiled LAMMPS (GPL-2.0). `build.sh` downloads
  the source at a pinned commit and compiles it where it runs. Every kit carries `LAMMPS-NOTICE.txt` (the README's
  copyright notice, verbatim) and `LAMMPS-LICENSE.txt` (the GPLv2 text, verbatim), both from the LAMMPS repository
  at that commit (`core/remote/templates/lammps/`).
- **A test on a clean environment**, documented below: a fresh conda on Linux or WSL, and a fresh environment on the
  cluster.

**What changed in the `mace-mliap` route.** Its pins (`buildenv.MLIAP`) are now those of the validated environment,
not the earlier untested guesses (torch 2.5 for CUDA 12.1, LAMMPS stable):

| Pin | Value | Source |
|---|---|---|
| LAMMPS | develop `a0e2bd6efb3d67a29c0c4e4de3b19556ffdb9d5b` (2026-10-15) | the survey's `git` section |
| Python | 3.10 | probe |
| torch | 2.14.1+cu130 | probe; wheel on download.pytorch.org/whl/cu130 |
| mace-torch | 0.3.16 | probe; PyPI |
| cuEquivariance (+ torch, ops-torch-cu13) | 0.13.0 | probe; PyPI |
| CuPy | cupy-cuda13x 14.2.0 | probe; PyPI |
| NumPy, Cython | 2.2.6, 3.3.0 | probe |
| Kokkos | CUDA on, OpenMP back end off, `BUILD_OMP` on, optional host architecture | the survey's CMakeCache |
| MPI | the cluster's, through `MPI_CXX_COMPILER` (mpigxx or mpicxx) | CMakeCache (Intel MPI's mpigxx) |

PyPI and download.pytorch.org were checked on 2026-11-25 for every package name and version.

**Two toolchains** (`BuildSpec.toolchain`):
- `modules`, the default and what the validated build used. The compiler, MPI and CUDA come from the cluster's
  modules; conda provides Python, torch and CMake. The compiler module is required. The MPI module defaults to the
  one loaded at login, and CUDA to the profile's CUDA 13 module.
- `conda`, for a machine without modules. It adds gcc/g++ 13, MPICH and CUDA 13.0 (nvcc, cudart, driver stubs) from
  conda-forge. It is meant for one node, since multi-node runs need the cluster's MPI.

### Clean-environment build test

Two runs, both in a fresh environment:

| Where | Toolchain | Status |
|---|---|---|
| WSL (Ubuntu 26.04), fresh Miniforge | conda | **passed 2026-11-25** (below) |
| Cluster, fresh conda prefix under the job area | modules | **passed 2026-11-26** after fix 5 (below) |

Before either run, the conda part of the conda toolchain was solved for linux-64 here (pixi): CMake 3.31.8, CUDA
13.0 (nvcc 13.0.88), gcc/g++ 13.4, MPICH 4.2.3, Python 3.10.22.

**WSL result (2026-11-25).** Ubuntu 26.04 on WSL2, an RTX 4050 Laptop GPU (sm_89), a brand-new Miniforge
(`scripts/clean_build_test.py`, 6 build jobs).
- **Fetch:** about 4 min. Every pin installed as written.
- **Compile:** about 45 min.
- **Probe:** the environment is the validated one: LAMMPS 30 Sep 2026 develop (`a0e2bd6`), torch 2.14.1+cu130
  with CUDA available, mace-torch 0.3.16, cuEquivariance 0.13.0, CuPy 14.2.0, NumPy 2.2.6 and the `lammps`
  Python module.
- **MACE test:** the MACE-OFF24 validation single point (the cluster bundle's own inputs; conversion with
  `--format=mliap` on the GPU; `-k on g 1 -sf kk -pk kokkos newton on neigh half`; `pair mliap/kk`) passed.
  Against the local ASE reference it is −1.40e-10 eV/atom and at most 1.92e-8 eV/Å (RMS 1.78e-9), identical to the
  cluster run; WSL minus cluster energy is 0.0 eV. It took 14 s.

**What the clean build found and fixed:**
1. **`/etc/profile` under strict mode.** Ubuntu's byobu profile script reads an unset variable, and `build.sh`
   stopped at once. It now loads `/etc/profile` with `set +eu`.
2. **Linker response files.** With about 1,500 objects, CMake links through `@objects1.rsp`. Kokkos' `nvcc_wrapper`
   (the C++ compiler of a KOKKOS CUDA build) reads that as a source file, and the link of `liblammps.so` failed.
   Every KOKKOS CUDA kit now sets `-D CMAKE_CXX_USE_RESPONSE_FILE_FOR_OBJECTS=OFF`.
3. **A false "lmp cannot start".** `lmp -h | head` under `pipefail` reads `head` closing the pipe as lmp failing. The
   help text is now written to a file first.
4. **A C compiler at run time.** Triton (through torch and cuEquivariance) compiles a helper on MACE's first force
   call. With no system compiler, that call failed. A conda-toolchain environment now exports `CC` (the
   environment's compiler) in its jobs. The modules toolchain's compiler module provides one.

**Cluster result, first run (2026-11-26).** The modules toolchain (gcc 11.2.0, Intel MPI 2021.5.1, CUDA 13.1.0) on a
CPU node: the fetch passed and the compile built every object and `liblammps.so`, then the link of `lmp` failed:
`libcuda.so.1, needed by liblammps.so.0, not found` and `undefined reference to cuStreamGetCtx`. A CPU node has no
GPU driver, so `liblammps.so` linked the toolkit's stub `stubs/libcuda.so` (soname `libcuda.so.1`), and the second
link could not find a file of that name. The WSL build never saw this because WSL provides the driver.

5. **The driver stub at link time.** ld looks a dependency up by its file name, and the stubs directory holds only
   `libcuda.so`. Every GPU kit now links `libcuda.so.1` to the stub in a directory of its own
   (`$SRC/cuda-driver-stub`) and names that directory with `-D CMAKE_EXE_LINKER_FLAGS=-Wl,-rpath-link,...`. A
   reproduction with the conda toolchain's ld (a library linked against a stub, then a program against the library)
   failed with no flag, failed with `-rpath-link` to the stubs directory itself, and linked with the link directory.
   `-rpath-link` writes nothing into the program, so the GPU node's driver is the one loaded at run time. A rerun of
   `build.slurm` reconfigures and only relinks.

**Cluster result, rerun (2026-11-26).** With fix 5 the rerun relinked only (no object rebuilt) and ended with
`=== built`. The probe on an A100 node: LAMMPS `a0e2bd6` with KOKKOS (CUDA), ML-IAP, `mliap/kk` and the Python
module; torch 2.14.1+cu130 with CUDA available, mace-torch 0.3.16, cuEquivariance 0.13.0, CuPy 14.2.0, NumPy 2.2.6;
`libcuda.so.1` from the node's driver (`/lib64`), not the stub. Intel MPI starts `lmp` only under `srun`, which the
jobs use. The MACE-OFF24 validation single point (job `20261126-084851-83fda3`, hpc_alloc_B) **passed**:
−1.40e-10 eV/atom and at most 1.92e-8 eV/Å (RMS 1.78e-9) against the local ASE reference, the same as the first
cluster environment and the WSL build. The kit as shipped is now validated from a clean prefix on both toolchains.
