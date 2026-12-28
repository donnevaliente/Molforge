# Teardown: OVITO (3.15.1 Basic, installed)

**Licence:**
- OVITO Basic: the install ships `LICENSE.MIT.txt` (© 2026 OVITO GmbH, MIT). The manual's licence page also lists older "legacy" code under GPL-3.0.
- OVITO Pro: proprietary and licence-activated.

Pro-only features are tagged "pro" in the manual and include Python code generation, Python script modifiers with GUI, the Python-script pipeline source, VisRTX real-time rendering, multi-viewport rendering, *Reduce property*, *Render LAMMPS regions* and Miller-index slice. MolForge copies **no code and no assets**. It re-implements the pipeline *concept*, and the features that are Pro-only in OVITO are fair game as our own work.

**Sources:**
- The local manual at `C:\Program Files\OVITO Basic\doc\manual\html`, especially `usage/data_model.html`, `usage/pipeline.html`, `reference/pipelines/modifiers/*` and `ovito_pro.html`.
- docs.ovito.org.
- Observed behaviour.

## 1. Core features
- Importers: LAMMPS dump/data, XYZ/extXYZ, PDB, POSCAR, GSD, CFG and others. It auto-detects file sequences (`dump.*.lammpstrj`) and multi-frame files.
- **Modifier catalogue** (the 65 shipped modifiers, grouped):
  - *Selection:* expression select, select type, manual, expand, invert, clear, delete selected, select overlapping.
  - *Colouring:* color coding, assign color, color by type.
  - *Modification:* slice, affine transformation, wrap/unwrap, replicate (show periodic images), combine datasets, freeze property, edit types, compute property, create bonds.
  - *Structure identification:* CNA, PTM, centrosymmetry, Chill+, diamond.
  - *Analysis:* **cluster analysis**, coordination (+RDF), bond length/angle distribution, histogram, scatter plot, binning, time averaging, time series, correlation function, Voronoi, Wigner–Seitz, atomic strain, displacements, **find rings**, structure factor, surface mesh, dislocation analysis (DXA).
- The Data inspector shows tables of particle, bond and global attributes, plots and the log. Hovering an atom shows all its properties.
- Rendering: OpenGL, Tachyon and OSPRay (CPU ray tracers), with images, animations (ffmpeg), multi-viewport layouts and an animation timeline.

## 2. Data model
- A **DataCollection** contains typed containers: `Particles`, `Bonds`, `SimulationCell`, `DataTable` (plots), `SurfaceMesh` and global attributes (scalars).
- Each container is a **set of named properties**. A property is a uniform array with one value per element, possibly vector-valued (`Position.X/Y/Z`). Standard properties (Position, Particle Type, Color, Radius, Selection, Molecule Identifier …) have meaning to the renderer. User properties are arbitrary.
- **Typed properties** (`Particle Type`, `Bond Type`) are integers plus a type table (name, colour, radius, mass).
- **Selection is just a property** (`Selection != 0`). This makes selection composable inside the pipeline: select → colour → reselect → colour.

## 3. Interaction patterns: the pipeline
- **Pipeline = Source → [modifiers…] → visual elements.** The pipeline editor lists it **bottom-up**: the source sits at the bottom, and each new modifier is inserted above the selected item. Modifiers can be disabled with a checkbox, reordered by drag or arrows, and deleted.
- Each modifier is a **pure function of the upstream DataCollection at frame t**. Results are **cached per frame**, and changing a parameter re-evaluates only from that modifier upward. The source data is never mutated (non-destructive editing).
- **Visual elements** (Particles, Bonds, Cell, Vectors) are separate from data. Toggling or styling them never re-runs analysis.
- Pipelines can be **cloned** (shared or independent copies of each step) for side-by-side comparisons in multiple viewports.
- **Modifier templates:** save a stack of modifiers and re-apply it to new datasets.
- Timeline/animation: the frame slider drives pipeline evaluation. Results like time series are computed by walking frames asynchronously, with a progress indicator, without freezing the UI.

## 4. File formats
- **Session state** (`.ovito`) is a binary serialisation of the pipeline and viewports. It is *not* human-readable, so it is not a good source of truth.
- Export: LAMMPS data/dump, XYZ, POSCAR, data tables as text, images/video, and Python script generation (Pro).
- Column mapping on import: dump columns are mapped to properties by name (`x y z`, `xs ys zs`, `xu yu zu`, `c_*`, `v_*`) with a user-editable mapping dialog.

## 5. Copy vs improve
| Copy (idea) | Improve in MolForge |
|---|---|
| Property-array data model, typed properties, selection-as-property | The same model is *shared* with the builder `System` (one canonical model; OVITO and Avogadro each have their own) |
| Non-destructive, reorderable, per-frame-cached modifier pipeline; visual elements decoupled | The same, but the **pipeline serialises to a readable `analysis_*.py`** using MolForge's core API (what OVITO Pro charges for). The script is the source of truth and the GUI re-reads it |
| Data inspector + hover info | Same, plus click-to-plot for any column |
| Cluster analysis, coordination, RDF, bond analysis, time series | Polymer-specific modifiers OVITO lacks: **crosslink density / network topology (networkx), gel point, loop/dangling-end census, Rg, end-to-end, free volume (probe-based), bond-exchange event counting (vitrimers)** |
| Timeline + async whole-trajectory evaluation | Same, on worker threads with frame caching on disk (memmap) |
| LAMMPS log handling (weak in OVITO) | First-class `log.lammps` parsing: thermo plots, **Tg two-line fit with confidence bands**, stress–strain with modulus and yield fit, CSV/figure export |
| Weak points to avoid | Bottom-up ordering confuses new users. We will show **top-down flow (source at top, arrows downward)** and say so in onboarding. The binary session format becomes our plain-text project files |

## 6. REA evidence from the shipped binaries (2026-11-15)
Method: REA CLI `rea-agents@6.9.0`, `inspect-pe-imports` on the installed `ovito.exe` (OVITO Basic 3.15.1, MIT). OVITO's own modules are **statically linked** into `ovito.exe` and into the pip module's `ovito_bindings.pyd`, so export tables don't expose its class structure. A deeper decompile needs Ghidra, which isn't installed, and wasn't attempted. The pipeline, caching and modifier claims above therefore rest on the vendor manual plus the **runtime probe of the pip module** (docs/environment.md, ADR-0011).

| Evidence ID | Observation |
|---|---|
| `ev_32af9915…` (34 imported DLLs) | **libssh** with `ssh_userauth_kbdint_*` (keyboard-interactive, as used by Duo), `ssh_userauth_publickey`/`autopubkey`, `ssh_session_is_known_server`/`update_known_hosts` (host-key verification) and `ssh_options_parse_config` (reads `~/.ssh/config`): **OVITO Basic opens remote files over SSH directly.** **NetCDF** read and write (`nc_open`/`nc_get_vara_*`, `nc_create`/`nc_put_vara_*`). **OSPRay** and **ANARI/VisRTX** with CUDA graphics interop (`cudaGraphicsGLRegisterImage`) for offline and GPU ray-traced rendering. **FFmpeg** muxing (`avformat_write_header`, `av_interleaved_write_frame`) for video export |

**Changes to the MolForge design from this evidence:**
1. The visualizer can **open a trajectory on the cluster in place**, streaming frames over the already-authenticated asyncssh connection (ADR-0009/0018) instead of first fetching the whole dump. It verifies host keys against `known_hosts`, as OVITO does.
2. Add an AMBER-convention NetCDF trajectory reader and writer in Phase 4, for LAMMPS `dump netcdf` users.
3. High-quality rendering stays out of the MVP. VTK's OSPRay pass (`vtkOSPRayPass`) is the natural later route, because OVITO's choice of the same engine shows it suits particle scenes.
