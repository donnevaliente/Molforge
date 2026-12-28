# ADR-0035: A general crystal and surface builder

**Status:** Accepted 2026-12-05: the user took the recommended option of each question (*Answers*, at the
end). Proposed 2026-12-05. Roadmap Phase 8.1 (`docs/roadmap.md`). It is the base of 8.2 (carbon
nanostructures and a carbon-fibre surface), 8.3 (sorption in crystalline frameworks) and 8.6 (simulated
diffraction), and it replaces the special cases MolForge has today.

## Context

**What exists:**
- **Chain crystals** (`build/chain_crystal.py`, ADR-0032): a CIF read with ASE, its sites expanded by symmetry, one
  arrangement of partly occupied sites chosen by the user, bonds perceived across the cell, missing hydrogens refused;
  then a slab cut between layers of whole chains, for faces (h k 0) that contain the chain axis only.
- **IFF surface models** (ADR-0030): ready-made silica and mineral slabs from the INTERFACE force field's files.
- **The interface builder** (`build/interface.py`): packs a liquid or a network precursor against a slab with vacuum.

**What is missing:** any crystal that is not a chain crystal (molecular crystals, ionic and covalent solids,
frameworks), supercells of an arbitrary cell, a cut along any (h k l), and a way to see and choose the surface's
termination. A commercial suite offers these as its crystal builder, its cleave tool and its layer builder.

**Two cautions:**
1. **A cut through a molecular crystal must not cut molecules**, and a cut through a covalent or ionic solid creates
   dangling bonds or a polar surface. Which termination is physical is a scientific choice: the builder lists the
   terminations and their properties (molecules cut, dipole along the normal, stoichiometry) and the user chooses.
   It never passivates or reconstructs a surface silently.
2. **Force fields for inorganic solids** are not GAFF2's domain. The builder makes structures; typing them still goes
   through a force-field plugin that covers them (IFF, or a future Dreiding/UFF, roadmap 8.7), and a structure no
   plugin can type is reported as such.

## Decision (proposed)

### 1. Reading
- **CIF** through the existing reader, generalised: any space group, the arrangement question for partly occupied
  sites, bonds across the cell. Also **POSCAR/CONTCAR** and **XYZ with a cell (extended XYZ)** for structures from DFT.
- **Molecules in the cell:** whole molecules across the periodic boundaries (unwrapped), so a molecular crystal can be
  packed, typed per molecule and charged per molecule as a liquid is.

### 2. The cell
- **Supercell** by integer repeats (a × b × c), and a **general supercell matrix** (for an orthogonal cell from a
  hexagonal one, for example), with the strain stated when a near-orthogonal cell is approximated (⚑ a).
- **Conventional and primitive cells** converted on request, both with the space group named.

### 3. Cleaving a surface
- **Any (h k l):** the surface lattice vectors from the Miller indices, the slab built from whole layers, a chosen
  thickness (in layers or Å) and vacuum.
- **Terminations listed** (caution 1): for each distinct termination, whether it cuts a molecule or a bond, its
  dipole along the normal, its stoichiometry. Molecular crystals: only cuts between whole molecules are offered.
- **Symmetric slabs** (both faces the same termination) by default, so the slab has no net dipole when one exists
  (⚑ b).
- **Lateral size** by repeats in the surface plane; the slab's cell is orthorhombic when the surface lattice allows it,
  otherwise triclinic with the tilt kept.

### 4. Layers
- **A layer builder:** stack two or more slabs (or a slab and a packed region) along z with chosen gaps, matching the
  lateral cells by supercells within a strain the user accepts (the strain is reported per layer).

### 5. In the window
- **Build › Crystal…**: open a CIF, choose the arrangement, see the cell and its space group, make a supercell.
- **Build › Cleave Surface…**: Miller indices, the terminations table, thickness, vacuum, lateral repeats, a preview.
- The result is a box like any other: the interface builder, the force-field page and the protocols take it as they
  take a cellulose slab today.

## Alternatives
- **pymatgen's slab generator** (MIT): mature for inorganic surfaces (terminations, symmetric slabs, polarity). A
  candidate for the inorganic cuts behind the same interface, run in MolForge's process (MIT is compatible with
  BSD-3). Its handling of molecular crystals (cuts between whole molecules) is weaker, so the molecular route would
  stay MolForge's own (⚑ c).
- **ASE's `surface()`** (LGPL-2.1, already used to read CIFs): builds (h k l) slabs, but lists no terminations.
- **Only molecular crystals**: smaller, but carbon fibre (graphite) and frameworks need the general case.

## Consequences
- Chain crystals become one case of the general builder; `chain_slab` keeps its behaviour and its tests.
- New tests: known surfaces (graphite (001), NaCl (100), quartz (0001), a molecular crystal such as urea (001)),
  their terminations and dipoles against published values, every structure's density against the CIF's.
- Nothing here runs on the cluster; the cost is development time.

## Questions for the user (answered below)
- **⚑ a. Near-orthogonal supercells:** (1) offered with the strain reported, the user accepts it (recommended); (2) keep
  triclinic cells always.
- **⚑ b. Polar surfaces:** (1) symmetric slabs by default, polar terminations listed and offered with their dipole
  stated (recommended); (2) refuse polar terminations.
- **⚑ c. Inorganic cuts:** (1) pymatgen (MIT) for the terminations of inorganic crystals, MolForge's own code for
  molecular crystals (recommended); (2) MolForge's own code for both.
- **⚑ d. First worked examples:** (1) graphite (001) as the carbon-fibre base surface (roadmap 8.2) and a molecular
  crystal (urea or a polymer crystal such as polyethylene) (recommended); (2) others you name.

## Answers (user, 2026-12-05)

"Go ahead with your recommendations":
- **⚑ a:** (1) near-orthogonal supercells offered with the strain reported; the user accepts it.
- **⚑ b:** (1) symmetric slabs by default; polar terminations listed and offered with their dipole stated.
- **⚑ c:** (1) pymatgen (MIT) for the terminations of inorganic crystals; MolForge's own code for molecular crystals.
- **⚑ d:** (1) graphite (001) as the carbon-fibre base surface, and a molecular or polymer crystal (urea or
  polyethylene).

## As built (2026-12-05)

**Code:** `build/crystal.py` (reading, kinds, species, supercells, near-orthogonal cells), `build/cleave.py`
(terminations and slabs, both routes), `gui/views/crystal.py` (the two dialogs), `cli.py` (`molforge crystal`,
`molforge cleave`). pymatgen 2026.10 (MIT) with spglib (BSD-3) is a dependency; its own dependencies are MIT, BSD or
Apache licensed (none GPL).

**§1 Reading.** The chain-crystal CIF reader's site expansion is shared (`chain_crystal.cif_atoms`): any space group,
the arrangement question, deuterium as hydrogen, the first data block with complete atoms. POSCAR/CONTCAR and extended
XYZ through ASE. Overlapping sites (closer than 0.5 Å) are refused. Bonds: RDKit covalent radii × 1.3 (the importer's
rule) through ASE's neighbour list, so cells shorter than a bond's reach work; groups 1 and 2 are never bonded. The
kind comes from each bonded group's periodic dimension (the rank of its cycle vectors). Unlike the chain-crystal
reader, a missing hydrogen is found by the bond-order perception of each distinct molecule (the importer's), and
reported as a problem that stops typing.

**§2 The cell.** `supercell` by integer repeats or a 3 × 3 matrix; `conventional` and `primitive` (spglib through
pymatgen). `near_orthogonal` searches supercells of up to 8 cells built from short lattice vectors, rows reordered so
the new a, b, c follow the old ones, and reports the largest principal Green–Lagrange strain of the deformation to the
orthorhombic cell with the same edge lengths, with the volume change. `orthogonalise` applies it: molecules move
rigidly with their centres' fractional coordinates, atoms of extended groups keep theirs. Hexagonal cells (graphite,
quartz) have exact rectangular supercells of 2 cells (strain 0).

**Molecular crystals are typed per species** (ADR §1): `species` gives each distinct molecule once (bond orders
perceived as an imported file's, the charge split over the molecules as the importer splits it) and maps every copy
onto it atom by atom; `assemble` puts the typed species back (`combine_forcefields`, the Pack Box record and mixing
guard). A bulk crystal's NPT stages couple each cell length separately: `barostat_for` gives `aniso`, or `tri` for a
triclinic cell (new couplings in `protocol/stages.BAROSTATS`).

**§3 Cleaving.**
- *Molecular route* (MolForge's own): the surface lattice from the Miller indices (reduced in-plane vectors, the
  stacking vector with the smallest in-plane component, det = 1); molecules belong to the side of the cut their centre
  is on, so no molecule is cut; the distinct terminations are the cuts between consecutive layers of centres along the
  normal; each costs the hydrogen bonds (H on N/O/F to N/O/F within 2.6 Å) and contacts (any atoms within 3.5 Å)
  crossing it per nm², and has a gap. Symmetry: spglib on the built slab (an operation taking z to −z). Dipole:
  Gasteiger charges, an estimate for comparing terminations.
- *Extended route*: pymatgen's `SlabGenerator` (the terminations, symmetric or not, `is_polar` from guessed oxidation
  states, `dipole`); MolForge counts the bonds each cuts (bulk bonds of the oriented unit cell per atom × slab atoms,
  minus the slab's, per face). With `symmetric`, an asymmetric termination is symmetrised by pymatgen and its
  composition reported; a symmetrised slab left charged is refused (NaCl (111)) and the polar one offered with its
  dipole.
- *The slab*: x along the first surface vector, z along the normal, atoms from z = 0, vacuum above (the chain slab's
  convention, read by the interface builder); a rectangular surface supercell when an exact one exists (or within a
  strain the user accepts); lateral repeats.

**Checks (tests/test_crystal_builder.py, tests/test_gui_crystal.py).**

| Crystal (source) | Check | Result |
|---|---|---|
| urea, neutron 123 K (Swaminathan & Craven 1984, COD 9017316) | density vs the CIF's 1.364 g/cm³ | 1.3642 |
| α-quartz (Levien, Prewitt & Weidner 1980) | density; Si–O | 2.646 g/cm³; 1.605 and 1.614 Å, Si fourfold |
| graphite (a 2.464, c 6.711 Å) | density | 2.261 g/cm³ |
| NaCl (a 5.6402 Å) | density | 2.163 g/cm³ |
| graphite (001) | terminations | one; no bonds cut; symmetric; sheets 3.355 Å apart; every C threefold |
| NaCl (100) / (111) | polarity | nonpolar and stoichiometric / polar (Na and Cl faces); symmetric (111) refused as charged |
| α-quartz (0001) | bonds cut | 4.78 per nm² per face = one Si–O per surface cell (20.92 Å²); symmetric termination first |
| urea (001) | H-bonds cut | 4 per surface cell (the other termination 8); molecules whole; nonpolar (the −4 axis along c turns half the molecules over) |

The quartz fixture's z is shifted by +2/3 from the paper's coordinates: the paper's origin differs from the
International Tables setting by c/3, and read with the standard operations its Si falls on a general position (6 Si,
3.88 g/cm³). The fixture says so.

**A first run** (not a validation; the urea worked example follows): urea 3 × 3 × 4 (576 atoms), GAFF2 with RESP (one
analog improper, c-hn-nt-hn, labelled), 120 ps NPT `aniso` at 298.15 K, one replica: final 1.4673 ± 0.0121 g/cm³
(mean of the last half), a and b 4 % shorter than the 123 K crystal, c unchanged. The experimental density at room
temperature is lower than 1.364, so GAFF2/RESP overbinds urea in the ab plane by several per cent; the worked example
will measure it properly (replicas, longer, MolForge's analysis) before anything is stated.

**§4, layers** (`build/layers.py`, Build › Stack Layers…, `molforge stack`): every surface supercell of each slab up
to a chosen size (Hermite normal forms, Gauss-reduced) is compared with every supercell of the first slab; a pair
matches when the 2D strain from the metric (so free of in-plane rotation) is within the limit, smallest area first.
The first slab keeps its cell; the others are repeated, strained onto it (molecules rigidly, extended solids with the
cell) and placed above with their gaps (top atom to bottom atom). Typed molecular slabs keep their types (whole
molecules copied with their topology); otherwise the stack comes untyped.

| Check | Result |
|---|---|
| graphite (001) / NaCl (100), 3 % and 16 cells | first match 1.577 nm²: graphite 3 × 5 (15 cells, 0.00 %), NaCl [[1, 2], [0, 5]] (5 cells, 2.29 %); 160 atoms, 9.58 Å thick at a 3.4 Å gap |
| graphite (001) / urea (001) | matched at 2.57 % |
| typed urea slab in a stack | types, charges and topology kept per molecule |
