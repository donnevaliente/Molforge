# MolForge project-local tools (`tools/`)

Everything here is installed by `scripts/bootstrap_tools.py` (ADR-0001). It doesn't touch the system Python, PATH or registry.
- Rebuild: `.venv\Scripts\python.exe scripts\bootstrap_tools.py all`
- Status: `.venv\Scripts\python.exe scripts\bootstrap_tools.py status`

Except this README, the folder is git-ignored, so each machine rebuilds it reproducibly from the pinned checksums. Python packages live in the uv venv `.venv/`, not here.

| Tool | Version | Path (relative to repo) | Licence | Source and verification |
|---|---|---|---|---|
| **pixi** | 0.84.2 | `tools/pixi/pixi.exe` (`pixi` on Linux, macOS) | BSD-3-Clause | GitHub release `prefix-dev/pixi` v0.84.2, sha256 `aa4f02ef…a6b2c` (GitHub-published asset digest); Linux (musl) `6d2a576b…06ae`, macOS arm64 `039d4b48…f6e6` (`core/toolsetup.PIXI_FILES`). The lock covers win-64, linux-64 and osx-arm64; on Linux and macOS it also holds the `lammps` (conda-forge LAMMPS 2024.08.29, serial CPU build, no REACTION) and `ambertools` (AmberTools 26.0) environments |
| **xtb** (via pixi, conda-forge win-64) | 6.7.1 (edcfbbe) | `tools/.pixi/envs/default/Library/bin/xtb.exe` | LGPL-3.0-or-later | `tools/pixi.toml` + `pixi.lock` (conda-forge package hashes) |
| **MACE** (pixi environment `mace`; ADR-0022 step 5) | torch 2.7.1+cu126, mace-torch 0.3.17, e3nn 0.4.4, ASE 3.29.0 | `tools/.pixi/envs/mace/` (about 5.8 GB) | torch BSD-3, mace-torch MIT, e3nn MIT | `bootstrap_tools.py mace`. **Test:** CUDA available on the RTX 4050; MACE-MP-0b3 relaxes Si to a = 5.471 Å (`tests/test_potentials.py`) |
| **MACE foundation models** | MP-0b3, MPA-0 (MIT); OMAT-0, OFF24 (ASL, non-commercial) | the potential library `~/.molforge/potentials/<sha256>/` | as each entry states; ASL ones only after the user accepts | downloaded on request (`potentials.download(id, accept=...)`), pinned by sha256 or git blob hash |
| **foyer** (via pixi environment `foyer`, conda-forge win-64; ADR-0022 step 2) | foyer 1.3.0, gmso 0.18.0, OpenMM 8.6.1, ParmEd 4.3.1 | `tools/.pixi/envs/foyer/python.exe` (~1.6 GB) | foyer MIT; its `oplsaa.xml` derives from GROMACS `share/top/oplsaa.ff` (GROMACS: LGPL-2.1-or-later; read 2026-11-24) | `tools/pixi.toml` + `pixi.lock`; `bootstrap_tools.py foyer`. Run as a separate process (`core/ff/foyer_worker.py`), never imported into `.venv`. `oplsaa.xml` sha256 `c78ccb76…c163e4`. **Test:** `tests/test_opls.py` (LAMMPS on MolForge's files reproduces OpenMM on foyer's parametrisation within 1e-4 kcal/mol) |
| **PCFF / COMPASS data** (ADR-0022 step 3) | LAMMPS commit 098ffde (stable, 2026-10-29) | `tools/frc/` (`pcff.frc`, `compass_published.frc`, `pcff_templates.dat`) | LAMMPS `tools/msi2lmp/frc_files/README`: "openly available files that are in the public domain" (not individually attributed); not bundled | `bootstrap_tools.py pcff`; sha256 `e9c9da61…`, `28156c9c…`, `dbde1d51…` |
| **INTERFACE FF 1.5** (ADR-0022 step 4) | interface_ff_1_5.zip from bionanostructures.com | `tools/frc/iff_1_5/` (`pcff_interface_v1_5.frc`, templates, documentation, `MODEL_DATABASE/`) | not stated (no licence or redistribution statement on the page or in the archive); not bundled; cite Heinz et al., Langmuir 2013, 29, 1754 | `plugins.get("pcff_iff").install(accept=True)`; sha256 `42b26c36…` (zip), `3ad5a1be…` (.frc) |
| **msi2lmp** (compiled locally; the class II reference) | LAMMPS commit 098ffde | `tools/msi2lmp/msi2lmp.exe` | GPL-2.0; a separate program, never linked | Sources from the pinned commit, WinLibs gcc `-O2 -std=c99`. **Test:** its output matches LAMMPS's reference data files for the seven class II tests number for number (`tests/test_pcff.py` runs it) |
| **WinLibs GCC/GFortran** (MinGW-w64 UCRT) | GCC 16.2.0, MinGW-w64 14.0.0 r3 | `tools/winlibs/mingw64/bin` | GPL-3.0+ with GCC Runtime Library Exception; MinGW-w64 runtime ZPL/public domain | GitHub release `brechtsanders/winlibs_mingw`, sha256 `3c693050…4b6a1` (published digest) |
| **Packmol** (compiled locally) | 21.2.3 | `tools/bin/packmol.exe` (+ MinGW runtime DLLs) | MIT | `m3g/packmol` tag v21.2.3 tarball. No published digest, pinned on first download in `tools/pins.json`: sha256 `b26af58d…d4813`. Built with `-O3 -funroll-loops` (the generic x86-64 target; the Makefile's default `-march=native` had tied the binary to this PC's AVX2/FMA, found 2026-12-21). Binary sha256 `36d03085…efd1bb`. On Linux and macOS `bootstrap_tools.py packmol` builds `tools/bin/packmol` with GCC's runtime linked statically (roadmap 6.8). **Test:** 200 waters at 2.0 Å tolerance gives "Success!", with 0 intermolecular pairs < 2.0 Å |
| **AmberTools antechamber subset** (compiled locally) | AmberTools 26.0 (rc7): `antechamber`, `atomtype`, `bondtype`, `parmchk2` | `tools/amber/` (= `AMBERHOME`), binaries in `tools/amber/bin` | AmberTools: GPL-3.0 (antechamber), with LGPL/BSD/MIT components (`tools/amber/AmberTools_LICENSE`). Run as **external programs**, never linked into MolForge (ADR-0016) | `ambertools26_rc7.tar.bz2` from ambermd.org, sha256 `5d46eef3…538c9c` (the same hash the conda-forge recipe uses). Only the antechamber sources + `dat/antechamber` + GAFF files are extracted. **No `sqm` (no AM1-BCC) and no mmCIF input** in this build (stubbed). **Self-test:** ethylamine N → `n8` (GAFF2). DGEBA gives `cx/op/os`, IPDA gives `n8/c6`, and 4-aminophenyl disulfide gives `nv/ss` |
| **AmberTools RESP tools** (compiled locally, Phase 2) | AmberTools 26.0 (rc7): `resp` (src/etc/resp.F + lapack.F), `respgen`, `espgen` | `tools/amber/bin` | AmberTools licence (`tools/amber/AmberTools_LICENSE`); external programs, never linked | Same verified tarball. `resp` is built with WinLibs gfortran **-O0** (AmberTools' CMake applies its no-optimisation flags to it) and a MolForge `limits.h` with **maxq = 2000** (upstream 20000 needs ~12.8 GB of static arrays, which a Windows executable cannot load); 2000 atoms is far beyond RESP's use on monomers and fragments. **Self-test:** an unrestrained fit recovers known charges (-0.8, 0.4, 0.4) exactly. **Cross-check:** `tests/test_resp.py` compares both RESP stages against an independent NumPy re-implementation of resp.F on ethanol and methyl acetate (agreement < 2e-4 e) |
| GAFF parameter files | `gaff.dat` **v1.81** (May 2017), `gaff2.dat` **v2.2.30** (Oct 2025), `gaff211.dat` v2.11 (May 2016) | `tools/amber/dat/leap/parm/` | AmberTools licence | sha256: `gaff.dat 21ce262a…a63d09`, `gaff2.dat 2244b586…75c67f`, `gaff211.dat b9c5378c…75f45d`. Cite Wang, Wolf, Caldwell, Kollman, Case, *J. Comput. Chem.* 2004, 25, 1157 (as the antechamber README requests), plus the file version line |

| **Ketcher standalone** (2D sketcher, Phase 3a.1) | 3.18.0 (released 2026-09-02) | `tools/ketcher/3.18.0/index.html` | Apache-2.0 (`LICENSE` from the v3.18.0 tag, kept next to the build) | GitHub release `epam/ketcher` v3.18.0, `ketcher-standalone-3.18.0.zip`. No published digest, pinned on first download (2026-11-18): sha256 `484e7f10…a3e7e`. Shown in Qt WebEngine from `file://` (its WebAssembly is inlined in the bundle). **Test:** `tests/test_gui_builder.py::test_ketcher_sketcher_round_trip` (SMILES in, molfile out, stereo kept) |

## Detected, not installed (outside `tools/`)
| Tool | Location | Licence | Notes |
|---|---|---|---|
| LAMMPS 29Aug2024 Update 3 | `%LOCALAPPDATA%\LAMMPS 64-bit 29Aug2024` | GPL-2.0-only | GPU package (OpenCL, mixed), KOKKOS OpenMP-only, MPI stubs, exceptions enabled, Python module usable |
| ORCA 6.0.1 | `C:\ORCA_6.0.1` | ORCA EULA (no redistribution) | HF/6-31G* + CHELPG verified locally; `orca_vpot` evaluates the RESP ESP (points in bohr, V in au; checked against the far-field dipole) |
| Avogadro2, OVITO Basic 3.15.1 | `C:\Program Files\…` | BSD-3 / MIT | Reference apps for the teardowns only |

## Disk use (approximate)
| Folder | Size | Notes |
|---|---|---|
| `_downloads/` | ~0.9 GB | Can be deleted after bootstrap; re-downloads are checksum-verified |
| `pixi/` (cache) | ~0.8 GB | |
| `winlibs/` | ~1 GB unpacked | |
| `amber/` | 3 MB | |
| `src/` | 10 MB | |

## Not installed yet (by phase)
- **MACE** (`mace-torch` + CUDA PyTorch, ~2.5 GB): Phase 5, in `.venv`.
- **WSL2:** only if a future tool can't be built natively. It needs an admin `wsl --install`, which MolForge never runs itself.
