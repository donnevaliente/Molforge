# ADR-0014: MACE / ML-IAP integration path ⚑ (risk, flagged early)

**Status:** Accepted 2026-11-15 (amended per user decisions, see *Amendment* below)

**Context.** MACE in LAMMPS needs either the ACEsuit `pair_style mace` (LAMMPS built against libtorch) or `pair_style mliap unified` with **KOKKOS-CUDA + ML-IAP + Python**. The installed Windows LAMMPS has KOKKOS **OpenMP-only**, so **neither works locally**.

**Proposed direction for Phase 5 (not solved now).**
1. **Local MACE through ASE.** Use `mace-torch` with a CUDA PyTorch wheel in the venv as an ASE calculator. It is for builder geometry optimisation, single points and short MD on **small systems** (the RTX 4050's 6 GB VRAM limits system size; to be measured).
2. **HPC MACE.** The ML-IAP force-field panel selects the model file and maps elements to types. The SLURM generator emits the right `pair_style` for the cluster's build, which the cluster profile detects.
3. **Research spike: a local CUDA LAMMPS build.** The options are MSVC + CUDA Toolkit + CMake on Windows (KOKKOS-CUDA on Windows is poorly supported) or WSL2 with a Linux build. This is only worth doing if 1 and 2 aren't enough.

**⚑ Note:** "MACE on my RTX GPU *inside LAMMPS*" is not achievable with the current binary. Please confirm whether options 1 and 2 meet your needs, or whether a local CUDA build (option 3, probably via WSL2) is a must-have.

## Amendment (2026-11-15, user decisions)
- **Local MACE via ASE is sufficient for now** (Phase 5: `mace-torch` + CUDA PyTorch in the venv).
- **Large systems run with LAMMPS on the cluster.**
- A local CUDA LAMMPS build (WSL2) is **optional / later**.
- New requirement: a **Potential Manager** with per-run local (ASE) or cluster (LAMMPS) execution and pre-submit compatibility checks. See **ADR-0017**.
