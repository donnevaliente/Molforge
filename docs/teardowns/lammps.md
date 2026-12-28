# Teardown: how LAMMPS reads data files and input scripts

**Licence:** GPL-2.0-only. MolForge *generates* LAMMPS input and runs the binary or library. Loading `liblammps` in-process from a distributed bundle has GPL consequences (ADR-0016).

**Sources:**
- docs.lammps.org (`read_data`, `Commands_parse`, `Run_options`, `thermo_style`, `fix_bond_react`, `pair_mliap`).
- The local install `%LOCALAPPDATA%\LAMMPS 64-bit 29Aug2024`: `Doc/LAMMPS-Manual.pdf`, `Examples/`, `frc_files/README*`, the `lmp -h` output and the `Python/lammps` module.
- Probes recorded in `docs/environment.md`.

## 1. Core features relevant to MolForge
- Input is a **sequential command script**: settings (`units`, `atom_style`, `boundary`, `*_style`), then system definition (`read_data`/`read_restart`/`create_atoms`), coefficients, then `fix`/`compute`/`variable`/`thermo`/`dump`, then actions (`minimize`, `run`). Fixes and computes persist until `unfix`/`uncompute`. **That persistence is why a "stage" maps to "add fixes → run → unfix".**
- Parsing rules:
  - one command per line, with `&` continuation;
  - `#` comments, except inside quotes;
  - `${var}` / `$x` / `$(expr)` substitution happens **at the moment the line is read**;
  - `"…"` and `"""…"""` quoting;
  - `include` and `label`/`jump` allow loops.
- **Consequence:** a full static parse is impossible in general (because of variables and jumps). Hence the **recognised-block / raw-block** design (ADR-0005).
- Command-line options: `-in`, `-log`, `-screen`, `-var name value` (parameterise scripts), `-sf gpu|omp|kk`, `-pk`, `-k on g 1`, **`-skiprun`** (parses the whole script and sets up every run/minimize with zero steps. It is our dry-run validator), `-nocite`.
- The Python module (`lammps.lammps`) offers `command()`, `commands_string()`, `get_thermo()`, `extract_atom()`, `gather_atoms()`, `has_package()` and `accelerator_config`, plus `set_fix_external_callback`. It loads in-process on this PC (environment.md).

## 2. Data model (data file)
- **Header** (any order, until the first non-header line):
  - counts: `N atoms|bonds|angles|dihedrals|impropers` and `N atom types …`;
  - box: `xlo xhi`, `ylo yhi`, `zlo zhi`, optional `xy xz yz`;
  - general-triclinic `avec/bvec/cvec/abc origin` (recent versions);
  - optional `extra … per atom`.
- **Sections:** the keyword line is followed by one skipped line.
  - `Masses`; `Atoms # <style>` (the style hint is checked against `atom_style` and a mismatch only warns); `Velocities`; `Bonds|Angles|Dihedrals|Impropers` (`ID type a1 a2 …`, with the central atom 2nd for angles).
  - `* Type Labels` (they must precede their use and allow symbolic types such as `c3`, `oh` instead of integers).
  - `Pair Coeffs` (per type, mixed), `PairIJ Coeffs` (explicit N(N+1)/2), `Bond/Angle/Dihedral/Improper Coeffs`.
  - Class2 cross-term sections: `BondBond`, `BondAngle`, `MiddleBondTorsion`, `EndBondTorsion`, `AngleTorsion`, `AngleAngleTorsion`, `BondBond13`, `AngleAngle`.
- **Atoms columns by style:**
  - atomic `id type x y z`
  - charge `id type q x y z`
  - molecular `id mol type x y z`
  - full `id mol type q x y z`
  - plus optional image flags `ix iy iz` (all lines or none)
- Atoms outside a periodic box are wrapped and their image flags updated. The first line of the file is a free comment, and lines are limited to 254 characters.
- Topology that can be generated at run time (`fix bond/react`, `fix bond/create`) needs **reserved space** (`extra/bond/per/atom`, `extra/special/per/atom` …) at `read_data`. The crosslinking builder must set these.

## 3. Interaction patterns (how people actually work)
- Copy a template script and change variables at the top. Thermo output goes to stdout and `log.lammps`, one block per `run`. Each block has a header line naming the columns (`Step Temp Press Density …`) and ends with `Loop time of …`. **Parse logs block by block**; the columns can differ between runs.
- `fix bond/react` workflows need pre- and post-reaction **molecule templates** plus a **map file** (`InitiatorIDs`, `EdgeIDs`, `Equivalences`, optional constraints). Making these by hand is the biggest pain point in crosslinking MD, so MolForge generates them from the GUI reaction definition.
- Multi-stage polymer protocols (for example the 21-step compression/decompression equilibration of Larsen et al., *Macromolecules* 2011, 44, 6944 / Abbott, Hart & Colina, *Theor. Chem. Acc.* 2013, 132, 1334) are long chains of NVT/NPT runs with changing T and P. They are ideal for stage templates.
- MACE: `pair_style mace` (ACEsuit LAMMPS fork, libtorch) or the newer `pair_style mliap unified … ` with `-k on g 1` (requires KOKKOS-CUDA + ML-IAP + Python). **The local build supports neither for MACE** (KOKKOS is OpenMP-only).

## 4. File formats MolForge must read or write
| File | Direction | Notes |
|---|---|---|
| `data.*` | write + read (round-trip tested) | atomic/charge/molecular/full. Type labels on by default (readable). Coeffs either in the data file or in `*.params` include files (user choice) |
| `in.*` | write + parse (recognised blocks) + `-skiprun` validate | Variables at top (`variable T equal 300`) so `-var` overrides work on HPC |
| molecule templates + `*.map` | write | for `fix bond/react` |
| `log.lammps` | read (streaming) | thermo blocks, warnings, `Loop time`, performance line → ETA |
| dump (`custom`, text and `.gz`) | read (streaming, memmap index) | column mapping like OVITO |
| `.frc` (BIOSYM: cff91, pcff, compass_published, oplsaa, clayff, cvff) | read | **public-domain parameter sources** that ship with LAMMPS (`frc_files/README.txt`) |

### Parameter-source provenance (rule: never invent parameters)
| FF | Source file used | Citation |
|---|---|---|
| GAFF 1.4 | Open Babel `gaff.dat` ("AMBER General Force Field v1.4, March 2010") and moltemplate `gaff.lt` (generated by `amber2lt.py` from AmberTools `gaff.dat`) | Wang, Wolf, Caldwell, Kollman, Case, *J. Comput. Chem.* 2004, 25, 1157 |
| GAFF2 | moltemplate `gaff2.lt` (generated by `amber2lt.py` from AmberTools `gaff2.dat`; the `.lt` header carries **no citation**) | AmberTools distribution of `gaff2.dat` (J. Wang et al.). **The exact literature citation is not yet verified**; it will be taken from the `gaff2.dat` header and AmberTools manual before use |
| OPLS-AA | moltemplate `oplsaa2024.lt`; LAMMPS `frc_files/oplsaa.frc` | Jorgensen, Maxwell, Tirado-Rives, *JACS* 1996, 118, 11225 (+ later updates cited inside the file) |
| L-OPLS | moltemplate `loplsaa2024.lt` | Siu, Pluhackova, Böckmann, *JCTC* 2012, 8, 1459 |
| PCFF | LAMMPS `frc_files/pcff.frc` v3.0 | Sun, Mumby, Maple, Hagler, *JACS* 1994, 116, 2978 |
| COMPASS (published subset) | `frc_files/compass_published.frc` v1.1, moltemplate `compass_published.lt` | Sun, *J. Phys. Chem. B* 1998, 102, 7338 |
| CFF91 / CVFF | `frc_files/cff91.frc`, `cvff.frc` | Hwang, Stockfisch, Hagler, *JACS* 1994; Dauber-Osguthorpe et al., *Proteins* 1988, 4, 31 |
| CLAYFF (regolith/minerals) | `frc_files/clayff.frc` | Cygan, Liang, Kalinichev, *J. Phys. Chem. B* 2004, 108, 1255 |
| ReaxFF | user-supplied `ffield.*` (e.g. LAMMPS `Potentials/`) | cited per file header |
| UFF / MMFF94 (builder optimisation only) | Open Babel `UFF.prm`, `mmff94.ff` | Rappé et al., *JACS* 1992, 114, 10024; Halgren, *J. Comput. Chem.* 1996, 17, 490 |

> The exact citations above will be **re-checked against each file's own header and reference block in Phase 1** before they appear in generated output. Every assigned parameter will carry `(source file, line number, file SHA-256)` provenance in the project.

## 5. Copy vs improve
| Copy | Improve |
|---|---|
| Script = sequential commands, fixes persist | Stage model with explicit **fix/compute lifetimes** (auto `unfix`), so stages can be reordered safely |
| `-var` parameterisation | All stage numbers become named variables at the top of `in.*`. Change T on HPC without regenerating |
| `-skiprun` | Wired into a "Validate" button and CI. The ETA comes from a short timed benchmark run (for example 200 steps) × the total steps |
| Type labels | On by default, so data files are readable (`c3`, not `7`) |
| bond/react templates by hand | Generated from a GUI reaction definition, then validated with `-skiprun` |

## 6. REA evidence: the LAMMPS C library boundary (2026-11-15)
REA CLI `inspect-native-exports` on `liblammps.dll` (29Aug2024, GPL-2.0): **Evidence `ev_f3e86ed3…`**, 55,463 exports, **96 `lammps_*` C API functions**. Relevant to ADR-0007/0014/0017:
- **Errors:** `lammps_has_error`, `lammps_get_last_error_message`, `lammps_config_has_exceptions`. A runtime check confirmed `has_exceptions == True`: a bad `pair_style` raised a Python exception, and the instance **survived**. Child-process isolation stays for segfaults, but routine input errors arrive as structured messages.
- **Capabilities:** `lammps_has_style`, `lammps_config_has_package`, `lammps_config_accelerator`, `lammps_has_gpu_device`. These give exact style detection and are **used in preference to parsing `lmp -h`** (observed: `has_style('pair','lj/cut/coul/long/gpu')` True, `('fix','bond/react')` True, `('fix','external')` True, `('pair','mace')` False, `('pair','mliap')` True).
- **Live data:** `lammps_last_thermo`, `lammps_get_thermo`, `lammps_extract_compute/fix/variable`.
- **Topology read-back:** `lammps_gather_bonds/angles/dihedrals/impropers`, for crosslinking steps (ADR-0013) that need the current bonded topology from a running simulation.
- **External forces:** `lammps_set_fix_external_callback` + `lammps_fix_external_set_energy/virial_*`, with `fix external` present in this build. This is a **possible local MACE-in-LAMMPS route without KOKKOS-CUDA** (Python computes MACE forces on the GPU via torch). Evaluate it in Phase 5 (ADR-0014), noting the per-step host↔device copy cost.
