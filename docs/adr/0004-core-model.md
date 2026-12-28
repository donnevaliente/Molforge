# ADR-0004: Core/GUI split, canonical `System` model and undo stack

**Status:** Accepted 2026-11-15

**Context.**
- The core has to work headless (CLI, Python, HPC).
- There must be one model shared by the builder, force field, writers and visualizer.
- Undo and redo are required.

**Decision.**
- **Packages:**
  - `molforge.core` never imports Qt. CI enforces this with an `import-linter` contract.
  - `molforge.gui` depends on core.
  - `molforge.cli` is a Typer CLI.
- **`System` is a structure-of-arrays on NumPy.** This combines Avogadro's `Molecule` idea with OVITO's property containers:
  - `atoms: PropertyTable`. Required columns are `element (u1)` and `position (N,3 f8)`. Optional columns are `type`, `charge`, `mol`, `image (N,3 i4)`, `velocity`, `mass`, and any user property (`reactive`, `selection`, …).
  - Topology tables: `bonds (M,2)` + `order` + `type`, `angles (K,3)`, `dihedrals (L,4)`, `impropers (P,4)`. Each has a type column and can carry its own properties.
  - `types`: one `TypeTable` each for atoms, bonds, angles, dihedrals and impropers. A row holds a label (`c3`), mass, the parameter tuple, the style, and **provenance** `(source, line, sha256)`.
  - `box: Cell`: 3×3 matrix, origin and periodic flags, supporting general triclinic.
  - `meta`: name, units style, origin files.
- The API also provides:
  - lightweight `Atom` and `Bond` index proxies;
  - a lazy CSR connectivity graph;
  - a `networkx` view built on demand;
  - topology perception (angles, dihedrals and impropers generated from bonds).
- **Undo:** a core `CommandStack` of `Command(do, undo, merge_key)`. Every mutation goes through `with system.edit("label"):`. The GUI wraps the stack in a thin `QUndoStack` adapter, and consecutive drag commands with the same `merge_key` coalesce into one step.
- **Change events** are a bitmask (`ATOMS|BONDS|TOPOLOGY|TYPES|BOX|PROPS`), so views refresh only what changed.

**Alternatives.** Making RDKit `Mol`, ASE `Atoms` or MDAnalysis `Universe` canonical was rejected. None of them models LAMMPS type tables, impropers and periodic bonded topology at 1M-atom scale well. Instead MolForge provides round-trip-tested converters `to/from_rdkit`, `to/from_ase` and `to/from_mda`.

**Consequences.** We own the model and its tests, and every converter and writer gets a round-trip test.
