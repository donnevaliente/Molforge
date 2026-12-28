# MolForge architecture plan (Phase 0, for approval)

Read together with [`adr/`](adr/0000-index.md), [`design-system.md`](design-system.md), [`environment.md`](environment.md) and [`teardowns/`](teardowns/).

## 1. Layering
```
┌──────────────────────────────── molforge.gui (PySide6) ────────────────────────────────┐
│ Shell · ThemeManager · CommandPalette · UndoAdapter · TaskRunner(QThreadPool/QProcess)  │
│ BuildView  FFView  ProtocolView  JobsView  AnalyzeView  CodeView  Console  Terminal     │
│ viewport/ (VTK Renderer interface: glyph + impostor LOD, picking, halos, cell, export)  │
└───────────────▲──────────────────────────────────────────────────────────────────────────┘
                │ signals / tasks (no business logic in widgets)
┌───────────────┴──────────────── molforge.core (no Qt, usable headless) ─────────────────┐
│ model/     System, PropertyTable, TypeTable, Cell, CommandStack, topology perception     │
│ io/        lammps_data, lammps_dump, lammps_log, cjson, xyz/extxyz, pdb, sdf/mol2 (rdkit)│
│ build/     smiles→3D (RDKit ETKDG), optimize (UFF/MMFF/GAFF), conformers, fragments,     │
│            polymer, crosslink, cell/crystal, packmol wrapper                             │
│ ff/        typers (gaff, gaff2, …), parameter sources (.dat/.lt/.frc readers),           │
│            charges (resp-orca, xtb-cm5, gasteiger, am1bcc-remote), validation, writers   │
│ protocol/  Stage plugins (generate + match), Protocol, script parser (raw blocks),       │
│            templates, skiprun validation, ETA estimate                                   │
│ engine/    LAMMPS discovery+capabilities, local runner, lib worker process, log stream  │
│ jobs/      Job, JobDB (SQLite), backends: local, slurm, pbs; remote (asyncssh), sync    │
│ analysis/  Frame, Pipeline, Modifiers, thermo/Tg/stress-strain fits, network analysis   │
│ project/   Project folder, git integration, provenance                                   │
│ workers/   isolated processes: ob_worker (Open Babel), lammps_worker                     │
│ plugins/   entry-point discovery, param-spec → form schema                               │
└──────────────────────────────────────────────────────────────────────────────────────────┘
molforge.cli (Typer): molforge doctor | build | type | pack | protocol | run | submit | analyze
```

## 2. Data flow for the definition-of-done path
SMILES / monomer library → `System` (builder) → optimize → **typing + charges** (provenance) → polymerize or crosslink → Packmol box → `data.*` + `*.params` → **protocol stages** ↔ `in.*` → `-skiprun` validate → **local runner** or **SLURM backend** (upload → sbatch → poll → tail → fetch) → `results/` → **pipeline** (dump + log) → Tg fit, network analysis → `analysis_*.py`, figures and CSV. Every arrow leaves a file in the project folder, committed to git.

## 3. Phase 1 MVP vertical slice: concrete plan
**Goal:** SMILES → build → UFF optimize → GAFF type → Packmol box → NPT protocol → local LAMMPS run → view the trajectory and plot density. The whole path works both in the GUI and as `molforge` CLI commands.

| Step | Core deliverable | GUI deliverable | Test |
|---|---|---|---|
| 0 | `pyproject.toml`, package skeleton, tokens → QSS, `molforge doctor`, `scripts/bootstrap_tools.py` (WinLibs gfortran → **compile Packmol**) | Shell with module rail, empty states, theme switch | import-linter rule; doctor finds LAMMPS/ORCA/Packmol |
| 1 | `System` + `CommandStack`, CJSON I/O | — | property tests (undo/redo invariants) |
| 2 | `build.from_smiles` (RDKit ETKDG + H), `optimize(uff)` via ob_worker with streamed frames | SMILES field, 3D view, live optimisation animation + energy plot | energy decreases; geometry sanity |
| 3 | **GAFF2 typing via the local native antechamber** (`tools/amber`, `gaff2.dat` v2.2.30) with an Open Babel GAFF preview and cross-check; missing terms via `parmchk2`, only on opt-in and labelled; charges: **ORCA CHELPG** (+ a labelled Gasteiger preview); full provenance | FF panel: type table, charge method picker, validation panel (missing params, net charge, overlaps) | type assignments against a curated reference set; no parameter without provenance |
| 4 | `lammps_data` writer + reader (full/molecular/charge/atomic, type labels) | Export button + file chip | **round-trip writer↔reader**; LAMMPS `read_data` accepts it |
| 5 | Packmol wrapper (count or target-density mode) → periodic System with replicated topology | Packing dialog (molecules, counts or density, tolerance) | atom counts, minimum distance ≥ tolerance |
| 6 | Protocol: stages `minimize`, `nvt`, `npt` with generator + matcher; raw blocks; `-skiprun` validation | Stage cards + inspector + live two-way LAMMPS preview | protocol↔script round-trip; `-skiprun` passes |
| 7 | Local runner (subprocess, `-sf gpu` or `-sf omp`), streaming log parser, job row in SQLite | Run button, CPU/GPU segmented control, live thermo plots, cancel | 1 ps smoke run on GPU completes; log parsed |
| 8 | Dump reader with frame index; minimal pipeline (source + color-by-type) | Trajectory viewer with timeline; density vs time plot, CSV/PNG export | dump round-trip; plot data equal to log |
| 9 | — | Demo script, screenshots (captured offscreen), CHANGELOG | `demo/phase1_demo.py` runs headless end to end |

**Example molecule for the slice:** a small organic liquid (for example ethanol or a DGEBA fragment), so that the whole path runs in minutes on the laptop.

## 4. Testing strategy
- Unit and property tests for the core, using Hypothesis for round-trips.
- Golden-file tests for writers, with stable formatting.
- **LAMMPS-in-the-loop tests** (`-skiprun` plus short smoke runs), marked `@pytest.mark.lammps`, run locally and in CI.
- pytest-qt GUI tests for key flows, running offscreen.
- Coverage targets: core ≥ 85%, GUI smoke coverage of every module.

## 5. Risks
| Risk | Mitigation |
|---|---|
| GAFF quality | Native local antechamber + parmchk2 with per-term provenance (Phase 1); local RESP via ORCA + AmberTools resp (Phase 2). No remote typing (user decision) |
| Packmol on Windows | Compile from source in `tools/` (ADR-0001); fallback to WSL or a remote run |
| MACE locally inside LAMMPS is impossible with the current binary | ADR-0014 options 1–3 |
| Script round-trip edge cases (variables, loops) | Raw blocks; stages degrade to raw rather than overwriting |
| GPL-2-only Open Babel vs (L)GPL-3 deps | Process isolation (ADR-0016) |
| Scope (6 phases is large) | Strict vertical slices; each phase ends with working, tested software |

## 6. Decisions (resolved 2026-11-15)
All the open questions were answered. They are recorded as *Amendment* sections in ADRs 0001, 0006, 0009, 0011, 0014, 0015 and 0016, plus the new ADR-0017 (Potential Manager) and ADR-0018 (Add Cluster). In short:
- everything installs locally (pixi + `tools/`);
- GAFF2 via a **native local antechamber**;
- ORCA CHELPG now, RESP in Phase 2;
- analogy filling only on opt-in, always labelled;
- VTK, LAMMPS out of process, asyncssh + xterm.js;
- the `ovito` pip module (MIT) + freud/MDAnalysis/networkx for analysis;
- a generic cluster form with auto-detection;
- ASE-MACE locally and LAMMPS on the cluster;
- BSD-3-Clause;
- local git only, committed at phase milestones.

## 7. Roadmap additions (Phase 1.5 decisions, 2026-11-15)
- **Phase 1.5** (delivered before Phase 2):
  - reopening a project restores the full state in the GUI: molecule, typing result, box, protocol and run history;
  - the parmchk2 penalty tiers below;
  - tail-corrected non-bonded defaults (`ff/nonbonded.py`);
  - the ethanol density rerun.
- **Penalty tiers** (ADR-0006, Amendment 2):

  | Tier | Default | Validation |
  |---|---|---|
  | EQUIVALENT (penalty 0) | accepted, labelled | Info |
  | ANALOG (penalty 1–50) | opt-in, labelled | Warning |
  | ANALOG (penalty > 50) | opt-in, labelled | Warning, plus "recommend a QM torsion refit" |

- **Torsion refitting** (Phase 3, with the epoxy–amine work, where DGEBA's epoxide torsions have penalties up to 266):
  1. an ORCA relaxed dihedral scan on a capped fragment (local, like the charges);
  2. a least-squares fit of the Fourier terms against the MM scan with the target torsion zeroed;
  3. the fitted terms written as `source = QM refit (scan file, level of theory)` provenance.
  The fit replaces the analog, and the refit is opt-in per term.
- **Phase 3 penalty audit on cured types:** after the crosslinking reaction (`fix bond/react` templates), re-type the **post-reaction** fragments (opened epoxide, secondary and tertiary amine) and run the same parmchk2 penalty audit. The audit covers the cured network, not only the monomers.
- **RESP** (Phase 2): ORCA ESP on the Merz–Kollman grid, then a two-stage AmberTools `resp` fit, local.
- Hideable inspector and Activity per-task progress/cancel: alongside Phase 2.

## 8. How the reference applications are studied (user decision, 2026-11-15)
- **No Ghidra and no decompilation.**
- **Avogadro 2** and **OVITO Basic** are studied from their **open-source code** (BSD-3 and MIT respectively).
- **MobaXterm** is studied **only from its documentation and observed behaviour**.
- The Phase 0 REA evidence (export/import tables only) stays as recorded.
