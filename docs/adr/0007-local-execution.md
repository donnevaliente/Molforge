# ADR-0007: Local LAMMPS execution ⚑

**Status:** Accepted 2026-11-15

**Context.**
- The installed LAMMPS has MPI **stubs**, KOKKOS **OpenMP only**, and the GPU package via **OpenCL** (it works, 1.43× on a 27k-atom PPPM test).
- The Python module loads in-process from the venv.
- A crash inside `liblammps` (segfault, or `exit()` on some errors) would take the GUI down with it if it ran in the same process.

**Decision.**
- **Production runs** use the binary as a subprocess: `lmp.exe -in in.x -log log.x -sf gpu -pk gpu 1` (or `-sf omp -pk omp N` with `OMP_NUM_THREADS`).
  - Launched through `QProcess` in the GUI, or `subprocess` in the CLI.
  - Stdout is streamed into an **incremental log parser** that drives live thermo plots, warnings and an ETA from the "Performance:" lines and step rate.
  - Cancel sends a soft stop (a `fix halt` file trigger), then terminates.
- **Library mode** (the LAMMPS Python module) runs **only in a child worker process** (`molforge.core.engine.worker`) and is used for:
  - fast `-skiprun`-style validation that returns structured errors;
  - single-point energies and forces for the builder;
  - extracting per-atom data without dump files.

  Results come back over a pipe. The brief's "LAMMPS Python module for live thermo" is satisfied there through a thermo callback, but the subprocess path is the default for robustness.
- **Capability detection** parses `lmp -h` (packages, styles, accelerators, GPU API, precision) and caches it per binary hash. The UI then offers only the options this binary supports, for example "GPU (OpenCL, mixed)" and no "KOKKOS-CUDA".

**Alternatives.** In-GUI-process `lammps.lammps()`: simplest, but one bad input kills the app.

**Consequences.** Multi-core runs use OpenMP threads only, because there is no MPI. That limit belongs to this binary, not to MolForge. If another build is selected, MolForge detects it and offers `mpiexec` (MS-MPI is installed).

**⚑ Sign-off:** subprocess as the default, with the library only in a child process.
