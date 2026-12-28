# ADR-0011: Visualizer pipeline and trajectory I/O

**Status:** Accepted 2026-11-15 (amended per user decisions, see *Amendment* below)

**Decision.**
- **Data:** a `Frame` is a `System`-compatible property container: particles, bonds, cell, global attributes and data tables. Property arrays are **copy-on-write**, so a modifier copies only the columns it changes.
- **Pipeline:** `Pipeline(source, modifiers=[...])`, where each `Modifier.evaluate(frame, ctx) -> frame` is a pure function with declared input and output properties.
  - Per-frame results are cached, keyed by `(hash(source), hash(modifiers[:i]), frame)`. Editing modifier *i* invalidates the cache from *i* onwards only.
  - Visual elements (particles, bonds, cell, vectors, surfaces) are separate from modifiers.
  - **The UI shows the flow top-down** (source at the top), unlike OVITO's bottom-up list.
- **Whole-trajectory modifiers** (MSD, time series, Tg-from-dumps) run as tasks over frames, with a progress indicator and partial results.
- **Serialisation:** a pipeline is saved as a readable `analysis/analysis_<name>.py` that calls the core API (`Pipeline`, `Slice(...)`, `ClusterAnalysis(cutoff=1.6)`, …). It is parsed back with the same recognised/raw approach as ADR-0005, and it runs headless on HPC.
- **Readers:**
  - our own **LAMMPS dump reader** (text and `.gz`) with a byte-offset frame index for random access and memory-mapped columns;
  - LAMMPS data reader/writer (round-trip tested);
  - `log.lammps` streaming reader;
  - XYZ/extXYZ through ASE, PDB through RDKit/MDAnalysis.
- **Analysis back ends:** NumPy/SciPy `cKDTree` for neighbour, coordination and cluster analysis. MDAnalysis is used through `to_mda()` for RDF/MSD where its implementations are standard. networkx handles network topology (crosslink density, loops, dangling ends, gel fraction).

## Amendment (2026-11-15, user decisions): analysis back ends
- **Requirement:** OVITO-level analysis that runs **locally** on results fetched from the cluster.
- **`ovito` pip module, licence verified.** The installed OVITO 3.15.1 manual (*License information*) states: "The ovito Python module, distributed as PyPI and Anaconda packages, is made available by OVITO GmbH under the MIT License." The PyPI 3.17.2 wheel METADATA says `License-Expression: MIT`. The conda-forge metadata says `GPL-3.0-or-later`, which describes the GPLv3+MIT *source*. MolForge uses the vendor's PyPI wheel (MIT), which is compatible with free BSD-3 distribution.
- **Probe:** ovito 3.17.2 runs in the venv with **no Pro licence** for coordination/RDF, cluster analysis, Voronoi (atomic volumes summed exactly to the box volume), compute property and expression select. It also runs inside the same process as a `QApplication` and a VTK widget. Its pin `PySide6-Essentials~=6.12.0` matches our PySide6 6.12.
- **Decision:**
  - Modifiers implement **MolForge's own `Modifier` interface**, with interchangeable back ends:
    - `ovito` for structure identification, cluster, coordination/RDF, Voronoi, CNA/PTM, DXA and Wigner–Seitz;
    - **freud** (BSD-3, installed 3.6.1) and **MDAnalysis** for RDF, MSD and Voronoi cross-checks;
    - **networkx** + SciPy `cKDTree` for bond and network topology, crosslink density, loops and dangling ends, and free volume (probe insertion).
  - The polymer and network metrics are native MolForge code regardless.
  - The `ovito` back end runs **in-process** (no isolation needed: MIT licence, stable). The `ovito` version is pinned in `uv.lock`, and a cross-back-end test compares RDF and coordination numbers between ovito and freud.
