# Environment probe: what this PC can actually do

Probed on 2026-11-15. Claims are **tested** on this PC unless marked *(recalled)*. Throwaway probe scripts lived in the system temp dir and are not part of the repo.

## Hardware / OS
| Item | Finding |
|---|---|
| OS | Windows 11 Pro 10.0.26300, no WSL installed |
| GPU | NVIDIA GeForce RTX 4050 Laptop, 6 GB, driver 592.82 (CUDA 13.1 runtime), OpenGL 4.5 |
| Compilers | **none** (no gcc/gfortran/cmake/MSVC on PATH). Git 2.52, Node.js present |

## Python
| Item | Finding |
|---|---|
| System Python | 3.14.4 (not used) |
| Project venv | `.venv/` (Python **3.12.12**, made by `uv 0.10.7`). All packages are in the project venv. The 3.12 *interpreter* itself was installed by uv into its user-level managed-Python directory (`%APPDATA%\uv\python`). That is per-user, not system-wide, and nothing touched the system Python or PATH |
| Installed and import-checked | PySide6 6.12 (incl. QtWebEngine), VTK 9.7.2, PyVista 0.49 + pyvistaqt, RDKit 2026.09.2, openbabel-wheel 3.1.1.23, MDAnalysis 2.11, ASE 3.29, paramiko 5.1, asyncssh 2.24, keyring (WinVault backend), networkx 3.7, SciPy, pyqtgraph 0.14 + PyOpenGL, qtconsole 5.7, pywinpty 3.1, moltemplate 2.22.5, pytest 9.2, pytest-qt 4.5 |

### Open Babel gotcha (solved)
The wheel's `__init__` sets `BABEL_DATADIR` to an empty `share/openbabel/3.1.0`. The parameter files actually ship in `openbabel/bin/data/`. Override `os.environ["BABEL_DATADIR"]` **after** `import openbabel` and before first use. With that fix:
- UFF, MMFF94 and **GAFF** set up and minimize correctly.
- GAFF atom typing works natively. For example, `CC(O)CN` gives `c3 c3 oh c3 n3 hc hc hc h1 ho h1 h1 hn hn`, which is chemically correct.
- Charge models available: gasteiger, mmff94, eem, eqeq, qeq, qtpie.
- The bundled `gaff.dat` header reads "AMBER General Force Field … Version 1.4, March 2010".

## LAMMPS (`%LOCALAPPDATA%\LAMMPS 64-bit 29Aug2024`)
| Item | Finding |
|---|---|
| Version | 29 Aug 2024 Update 3 (stable), MinGW-w64 GCC 14.2 build |
| MPI | **MPI STUBS**, so there is no multi-process run. Parallelism is OpenMP threads only |
| GPU package | **OpenCL, mixed precision; RTX 4050 detected** |
| KOKKOS | **OpenMP/Serial only** (no CUDA). MACE via `pair_style mliap … unified` + KOKKOS-CUDA is **not possible** with this binary |
| Relevant packages | MOLECULE, KSPACE, CLASS2, EXTRA-MOLECULE, REACTION (bond/react), REAXFF, QEQ, ML-IAP, ML-SNAP, ML-POD, PLUGIN, MDI, COLVARS, OPENMP, OPT, UEF, VORONOI, EXTRA-COMPUTE/FIX/DUMP |
| `-skiprun` | supported |
| Python module | `Python/lammps` + `bin/liblammps.dll` **load and run in-process from the 3.12 venv** after `os.add_dll_directory(bin)` (version 20240829, `has_package("GPU") == True`) |
| GPU benchmark | 27,000 charged LJ atoms, `lj/cut/coul/long` + PPPM, 300 steps: **4×OpenMP 2.47 ns/day vs `-sf gpu` 3.54 ns/day** (1.43×). It works, but treat it as a modest speed-up on a 35 W laptop GPU |
| Force-field files | `frc_files/`: `cff91.frc` (v2.0, 1992), `pcff.frc` (v3.0, 1995), `compass_published.frc` (v1.1, 2009), `oplsaa.frc`, `clayff.frc`, `cvff.frc`, `cvff_aug.frc`. The README states that these are openly available, public-domain files |
| Tools | `msi2lmp.exe`, `binary2txt.exe`, `ffmpeg.exe` |

## External programs
| Tool | Finding | Consequence |
|---|---|---|
| Packmol | `pip install packmol` (official m3g 21.2.3) installs a Windows binary that **crashes with 0xC0000374 (heap corruption)** on a trivial 200-water input. conda-forge has **no win-64** build | **Resolved:** compiled from source with WinLibs GFortran 16.2 into `tools/bin/packmol.exe`. It packs the same input ("Success!", 0 intermolecular pairs < 2.0 Å). See `tools/README.md` |
| AmberTools antechamber/parmchk2 | No win-64 build anywhere | **Resolved:** a native MinGW build of the typing subset from the AmberTools 26 source (sha256-verified) into `tools/amber`. GAFF2 typing is verified (ethylamine `n8`, DGEBA `cx/op/os`, IPDA `n8/c6`, aromatic disulfide `nv/ss`), and `parmchk2` runs. No sqm or mmCIF |
| moltemplate | pip install works (pure Python). Ships `gaff.lt`, `gaff2.lt`, `oplsaa2024.lt`, `loplsaa2024.lt`, `compass_published.lt`, `dreiding.lt`, water models | Citable parameter sources (ADR-0006) |
| xtb | conda-forge has win-64 (6.7.1) | **Installed** via project-local pixi: `tools/.pixi/envs/default/Library/bin/xtb.exe`, 6.7.1 (edcfbbe) |
| `ovito` pip module | 3.17.2, MIT (vendor statement, OVITO manual › License information) | **Installed** in `.venv` as a **development-only** dependency (the `dev` extra): the cross-check tests compare MolForge's modifiers with it. It is never shipped (ADR-0026 §6). |
| freud | 3.6.1, BSD-3 | **Installed** in `.venv` |
| AmberTools (antechamber/sqm, AM1-BCC) | conda-forge has **no win-64** | AM1-BCC is not available locally (ADR-0006) |
| ORCA | **6.0.1 at `C:\ORCA_6.0.1`.** Ran HF/6-31G\* + CHELPG on water in ≈ seconds, terminated normally (E = −76.00913 Eh; CHELPG O −0.808, H +0.404). `orca_vpot.exe`, `orca_chelpg.exe`, `orca_plot.exe` and `orca_2mkl.exe` are present | QM hand-off and the ESP-based charge route work locally |
| Avogadro2 | Installed (Qt6 build, bundles `obabel.exe` tools and `pixi.exe`) | Reference app for the teardown |
| OVITO Basic | 3.15.1 installed (manual in `doc/manual/html`) | Reference app for the teardown |
| MobaXterm | Not installed. Its website was unreachable from this machine (DNS failure) during Phase 0 | The teardown is from public knowledge; re-verify it |

## Rendering
Offscreen VTK on the RTX 4050, **1,000,000 spheres**:
- `vtkGlyph3DMapper` (GPU-instanced 8×8 sphere mesh): first frame 1.06 s
- `vtkPointGaussianMapper` (ray-cast sphere impostor shader): first frame 1.38 s

Re-render rates were in the hundreds of fps, but there was no `glFinish`, so treat them as optimistic. The conclusion is still safe: 1M atoms is interactive on this GPU with either approach (ADR-0003).

## Terminal
- `pywinpty` installs (it backs the local ConPTY shell).
- *(recalled, not tested)* QTermWidget is a Unix-PTY widget (LXQt) with no Windows support, so we use xterm.js in QWebEngine (ADR-0009). `PySide6.QtWebEngineWidgets` **does** import in the venv (tested).

## Design tokens
- WCAG contrast ratios of every colour token were **computed** (WCAG 2.x relative luminance). The results are in design-system.md §3.1, and failing tokens were adjusted.
