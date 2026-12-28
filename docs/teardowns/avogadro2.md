# Teardown: Avogadro2 (+ Avogadro libs, Open Babel)

**Licence:** Avogadro2/avogadrolibs are BSD-3-Clause. Open Babel is **GPL-2.0-only**. MolForge re-implements ideas and copies no code. Open Babel is *used* as a library through `openbabel-wheel`, which has licence consequences for distribution (see ADR-0016).

**Sources:**
- The local install `C:\Program Files\Avogadro2` (Qt6 build): its plugin list (`lib/avogadro2/staticplugins`), script plugins (`lib/avogadro2/scripts`) and data (`share/avogadro2/{fragments,crystals,molecules}`).
- Public docs at two.avogadro.cc and the avogadrolibs GitHub repo.
- Observed UI behaviour.

## 1. Core features (from the installed plugin set)
| Area | Avogadro2 plugins |
|---|---|
| Drawing/editing | `Editor` (draw tool), `TemplateTool` (geometry/ligand templates), `InsertFragment`, `InsertPeptide`, `InsertPolymer`, `InsertDNA` (`NucleicInput`), `Hydrogens`, `Bonding` (perceive bonds), `CustomElements`, `CopyPaste`, `CoordinateEditor`, `ZMatrixEditor` |
| Manipulation | `Manipulator` (translate/rotate a selection), `AlignTool`, `Navigator`, `Selection`/`Select` (by element, residue, SMARTS) |
| Measurement | `MeasureTool` (click 2/3/4 atoms for distance/angle/dihedral), `PropertyTables` |
| Optimisation | `Forcefield` (UFF/MMFF94/GAFF via Open Babel *or* the native Calc library), `AutoOpt` (live "auto-optimise while you drag"), `ConstraintsExtension`, `PlotConformer` |
| Crystals | `Crystal` (unit-cell edit, supercell, wrap, Niggli reduce, fractional coordinates), `SpaceGroup` (spglib), `CrystalScene`, `PlotXrd`, plus a bundled crystal library by chemical class |
| QM hand-off | `QuantumInput` plus Python input generators (`orca.py`, `gaussian.py`, `psi4.py`, `nwchem.py`, `mopac.py` …), `GamessInput`, `Cp2kInput`, `LammpsInput`, `OpenMMInput`, MoleQueue for running jobs |
| Analysis/visuals | `Orbitals`, `Surfaces`, `Vibrations`, `Spectra`, `Dipole`, `NonCovalent`, `CloseContacts`, `Symmetry` (libmsym), renderers (`BallStick`, `Licorice`, `VanDerWaals`, `Wireframe`, `Cartoons`, `Label`), exporters (`POVRay`, `PLY`, `VRML`, `SVG`) |

## 2. Data model
- **`Core::Molecule`** stores data as **structure-of-arrays**: `atomicNumbers[]`, `positions3d[]`, `bondPairs[]`, `bondOrders[]`, plus optional per-atom arrays (`formalCharges`, `colors`, `labels`, `selected`, `layers`). `Atom` and `Bond` are lightweight **index proxies** into those arrays, not heap objects. This is the key design choice that keeps large systems cheap.
- Topology is held in a `Graph` (adjacency plus connected components) that is rebuilt lazily.
- `UnitCell` holds the 3×3 cell matrix, with fractional↔Cartesian conversion. A `Molecule` can carry a cell. Multiple coordinate sets support trajectories and conformers.
- **`QtGui::RWMolecule`** wraps a `Molecule` for editing. Every mutation goes through a `QUndoCommand`, and edits can be merged ("interactive" drags coalesce into one undo step). The read-only `Molecule` is what renderers see.
- **`Layers`** let you hide or lock subsets of atoms.
- Change notification is a **bitmask** (`Atoms | Bonds | Added | Removed | Modified`), so each plugin can decide how much to redo.

## 3. Interaction patterns
- **One active tool** (Draw / Navigate / Manipulate / Measure / Template / Select) sits in a vertical tool bar. The **element and bond-order choice** live in the tool's own settings pane, not in the global UI. Shortcuts: Ctrl+1…8 switch tools, and number keys while drawing pick common elements.
- **Draw tool:**
  - Click empty space to place an atom of the current element.
  - Drag from an atom to create an atom plus a bond.
  - Click a bond to cycle its order.
  - Right-click to delete.
  - The "Adjust hydrogens" option auto-fills valence. This direct manipulation is the best part of the program.
- **AutoOpt:** while you drag atoms, a background force-field minimiser keeps relaxing the rest of the molecule. The user "feels" the geometry.
- **Python script plugins:** an external script answers `--print-options` (a JSON schema of the GUI form), and Avogadro **auto-generates the form**. The script then receives the molecule as CJSON on stdin and writes its result to stdout. This is an elegant "GUI from declarative schema" pattern.
- Measurements are shown as in-scene overlays (dashed lines and labels), not only in a table.

## 4. File formats
- **CJSON** (Chemical JSON) is the native format: `atoms.elements.number[]`, `atoms.coords.3d[]` (flat), `bonds.connections.index[]`, `bonds.order[]`, `unitCell{a,b,c,alpha,beta,gamma}` and `properties`. It is flat, array-based and diff-friendly.
- Native readers/writers: XYZ, PDB, CML, MDL/SDF, POSCAR, Gaussian cube, MOPAC, LAMMPS data/trajectory (basic). Everything else goes through Open Babel.
- Fragments are stored as small CJSON or z-matrix files (`fragments/amino/*.zmat`).

## 4b. Open Babel (the library Avogadro builds on)
**Licence:** GPL-2.0-only (from the installed `openbabel-wheel` 3.1.1.23 metadata).

- **Core feature:** "convert anything to anything". The format plugins (≈ 140 formats) register themselves through `OBConversion`. It also does 3D generation (`OBBuilder` plus ring-fragment templates), conformer search (`OBConformerSearch`, genetic algorithm), and force fields through the `OBForceField` plugins **UFF, MMFF94/94s, GAFF and Ghemical** (all tested to set up and minimise here). Charge models are gasteiger, mmff94, eem, eqeq, qeq and qtpie.
- **Data model:** `OBMol` holds **heap objects** `OBAtom`/`OBBond` with iterators (`OBMolAtomIter`), plus generic data attached by key (`OBPairData`, `FFAtomType`). This is the opposite of Avogadro's structure-of-arrays design. It is convenient, but slow and memory-heavy at 10⁵–10⁶ atoms, which is one reason MolForge keeps its own SoA `System` and calls Open Babel per molecule only.
- **Atom typing is data-driven:** each force field's `*.prm` file contains **ordered SMARTS rules**, and the *last* matching pattern wins (GAFF types in `gaff.prm`, UFF in `UFF.prm`). The parameters come from separate files (`gaff.dat`, `mmff94.ff`, …).
  - *Copy:* the ordered-SMARTS typing idea. It is what MolForge's GAFF2 refinement pass and the later OPLS and PCFF typers will use.
  - *Improve:* report *which rule* matched each atom (provenance), and warn when an atom matches no specific rule.
- **Interaction pattern:** CLI tools (`obabel`, `obminimize`, `obconformer`) plus Python `pybel` / SWIG `openbabel`. Avogadro2 bundles the `ob*.exe` tools in `bin/`.
- **Quirk found here:** the pip wheel's `__init__` points `BABEL_DATADIR` at an empty directory. You must set `BABEL_DATADIR=<pkg>/bin/data` *after* import, or every force field silently fails `Setup()` (environment.md). MolForge's `ob_worker` sets this and **checks that `Setup()` returned True**, because a failed setup still returns "types" from the fallback rules, which looked plausible in the first probe (`C-`, `O3`).

## 5. Copy vs improve
| Copy (idea) | Improve in MolForge |
|---|---|
| SoA molecule + index proxies + lazy graph | Same, in NumPy (`System` arrays). Extend it to **angles, dihedrals, impropers, type tables and per-atom properties**, which Avogadro does not keep as first-class data |
| Undo via command objects with merge-on-drag | Keep the command stack in **core** (Qt-free) so CLI/scripting gets undo too. The GUI wraps it in a `QUndoStack` adapter |
| Click/drag draw tool, valence auto-fill, AutoOpt | Same, plus **reactive-site tagging** in the draw tool (mark the atoms that crosslink) |
| Schema-driven plugin forms (`--print-options`) | Use the same JSON-schema → form generator for *all* stage cards, job fields and plugins |
| Fragment library | Add a **monomer library** with tagged head/tail/reactive atoms: DGEBA, TGDDM, DETA, IPDA, Jeffamine D230, MHHPA anhydride, 4-AFD (aromatic disulfide), imine (vanillin-based) and others. Structures come from SMILES with literature citations |
| `InsertPolymer` (simple linear chains) | Add a full polymer builder: DP, tacticity, copolymer sequence, a crosslinking network builder, and Packmol packing |
| `LammpsInput` (a single static template) | MolForge's whole Simulation Designer and Force Field module replace this |
| Weak points to avoid | Rendering slows down above roughly 10⁵ atoms (use instanced/impostor VTK). There is no per-atom property inspector (add a spreadsheet-style data inspector like OVITO's). Force-field typing is invisible (show the types and the parameter provenance) |

## 6. REA evidence from the shipped binaries (2026-11-15)
Method: the **reverse-engineer-anything (REA)** skill, CLI `rea-agents@6.9.0`, using only the engine-free inspections `inspect-native-exports` and `inspect-pe-imports` on the installed Avogadro2 (BSD-3). No decompilation, and nothing was executed. These are **observations** of export and import tables. Behaviour inferred from them is labelled as such.

| Evidence ID | Artifact | Observation |
|---|---|---|
| `ev_f07d7bbb…` | `AvogadroCore.dll` (sha256 `11c4f96c…`), 993 exports | `Molecule` (182 methods) is **structure-of-arrays**: `atomicNumbers`, `atomPositions3d`, `bondPairs`, `bondOrders`, `formalCharges`, `colors`, `atomLabels`, generic `atomProperties`/`bondProperties`, multiple `coordinate3d*` sets (trajectories and conformers), `forceVectors`, `frozenAtom`, layers, residues, cubes and meshes. **Angles and dihedrals exist only as `AngleIterator`/`DihedralIterator`**, so they are computed on the fly, not stored. `Graph` keeps incrementally updated connected subgraphs (`updateSubgraphs`, `checkSplitSubgraph`). `UnitCell` + `CrystalTools` provide `buildSupercell`, `niggliReduce`, `perceivePeriodicBonds`, `wrapAtomsToUnitCell`. `NeighborPerceiver` handles spatial binning |
| `ev_90c9731f…` | `AvogadroQtGui.dll`, 1170 exports | `RWMolecule` (91 methods) with `beginMergeMode`/`endMergeMode` and an `UndoMergeTracker` (`beginEdit`/`cancelEdit`/`endRun`): **undo with drag-merging, confirmed**. **Stable unique IDs** for atoms and bonds (`atomUniqueId`, `findAtomUniqueId`, `bondByUniqueId`). `JsonWidget` builds option forms from JSON (`createBooleanWidget`, `createFilePathWidget`, `createTableWidget`, …): **schema-driven forms, confirmed**. `PythonScript.asyncExecute`/`parseProgressEnvelope`: async script plugins with progress envelopes. `MeshGenerator` implements Flying Edges isosurfaces |
| `ev_605ceec4…` | `avogadro2.exe` imports | The app shell links only Avogadro libraries + Qt6 |
| `ev_58fd1735…` | `AvogadroQtPlugins.dll` imports | Links **`openbabel-3.dll` in-process**, but only **11 symbols**: `OBForceField::Setup/SetCoordinates/SetLogFile/SetLogLevel` and a few `OBMol`/`OBPlugin`/`OBAtom` members. Also links MoleQueue, libarchive and libmsym. *Inference (not observed):* Open Babel is used in-process only for force-field energies and optimisation, and conversion probably goes through the bundled `obabel.exe` in `bin/` |
| `ev_7b8464e8…`, `ev_2bebd7ac…` | `AvogadroIO.dll`, `AvogadroCalc.dll` | IO depends only on Core + libarchive + zlib; Calc (native force fields) only on Core. These are clean layers |

**Changes to the MolForge design from this evidence:**
1. `System` gets **stable unique IDs** for atoms and bonds (a `uid` column, never reused). Selections, measurements, undo commands and reaction maps refer to uids, not row indices.
2. Angles, dihedrals and impropers stay **stored, typed** topology in MolForge, unlike Avogadro's on-the-fly iterators. LAMMPS data files and class2 cross-terms need persistent typed records. This is the evidence-backed "improve".
3. The schema-driven-form and async-script-plugin patterns are confirmed, and ADR-0012 adopts them as-is.
