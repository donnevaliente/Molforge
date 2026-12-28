# 3. Building molecules

Everything starts on the **Build** page with one molecule: the species you will type, charge and pack. This chapter
covers every way to make it: from a SMILES string, from the library, from a 2D sketch, by drawing in 3D, or from a
file. It also covers the quick geometry clean-up, polymer chains, the periodic structures that are their own box, and
crystals and the surfaces cleaved from them.
Packing a box of several species is [Chapter 5](05-boxes.md); crosslinked networks are Chapter 6.

[3.1 Ways in](#31-ways-in) · [3.2 SMILES and the library](#32-smiles-and-the-library) ·
[3.3 The 2D sketcher](#33-the-2d-sketcher) · [3.4 Drawing in 3D](#34-drawing-in-3d) ·
[3.5 Importing a file](#35-importing-a-file) · [3.6 Geometry optimisation](#36-geometry-optimisation) ·
[3.7 Polymer chains](#37-polymer-chains) · [3.8 Periodic structures](#38-periodic-structures) ·
[3.9 Crystals and surfaces](#39-crystals-and-surfaces) ·
[3.10 What is kept](#310-what-is-kept)

## 3.1 Ways in

The row above the 3D view holds all of them:

| | What it does |
|---|---|
| **Library…** | a short list of common molecules: ethanol, water, benzene, styrene, methyl methacrylate, DGEBA, IPDA, 4-aminophenyl disulfide |
| **SMILES** field and **Build Molecule** | a molecule from a SMILES string (Return also builds) |
| **Import…** | a structure file (§3.5) |
| **Sketch…** | the 2D sketcher (§3.3) |
| **New Drawing** | an empty molecule to draw in 3D (§3.4) |

The field next to the SMILES is the molecule's **name**. It names the files MolForge writes (`structures/<name>.cjson`,
`system/data.<name>`, `forcefield/<name>.params`), so keep it short and without spaces. A name you type is used for
the next molecule you build, sketch or draw. A name left over from the previous molecule is not: a different molecule
gets its formula as its name (`C4H6`), which you can change.

The **Molecule** card on the right gives the name, formula, atom and bond counts, molar mass and SMILES.

![Building a molecule from SMILES](img/bm-01-smiles.png)

## 3.2 SMILES and the library

**Build Molecule** turns the SMILES into a 3D molecule with every hydrogen explicit:
- **3D coordinates** come from RDKit's ETKDG v3 distance geometry, with a fixed seed, so the same SMILES always gives
  the same structure.
- **Stereochemistry** written in the SMILES (`@`, `@@`, `/`, `\`) is kept; centres left unspecified get one of the
  possible configurations.
- **Charges in the SMILES** (`[NH3+]`, `[O-]`) set the molecule's formal charge, which the charge calculation uses
  (Chapter 4).

A SMILES that RDKit cannot read gives a message under the optimisation card; nothing changes.

## 3.3 The 2D sketcher

**Sketch…** opens Ketcher (EPAM, Apache-2.0), the chemical sketcher, in a window. If the SMILES field holds
something, the sketch starts from it. If you have used ChemDraw, MarvinSketch or ChemSketch, the tools work the same
way: you draw the skeleton in 2D, and MolForge makes the 3D molecule from it when you press **Use Molecule**.

![The 2D sketcher, started from the SMILES of ethyl acetate](img/bm-05-sketcher.png)

| | Control | What it does |
|---|---|---|
| 1 | **Select** (rectangle; the small triangle offers lasso and fragment selection) | select atoms and bonds to move, copy or delete them; drag a selection to move it |
| 2 | **Erase** (Del) | click an atom or a bond to delete it |
| 3 | **Bonds** (the triangle opens single, double, triple, aromatic, wedge and hash bonds) | click empty space for a new bond; click an atom to grow a bond from it; click a bond to change it to the chosen type |
| 4 | **Chain** | drag from an atom or empty space to draw a zig-zag carbon chain; the number of carbons follows the mouse |
| 5 | **Stereochemistry** (Alt+E) | Ketcher's enhanced-stereo labels (ABS, AND, OR). MolForge uses the wedges and the double-bond geometry, not these labels: each molecule is built as one configuration |
| 6 | **Charge Plus / Charge Minus** | click an atom to add +1 or −1 to its formal charge |
| 7 | **Rings** (benzene, cyclopentadiene, cyclohexane … cyclooctane) and **Structure Library** | click empty space to place a ring, an atom to attach it there, a bond to fuse it; the library has more templates and functional groups |
| 8 | **Elements** (H, C, N, O, S, P, F, Cl, Br, I) | choose an element, then click empty space for a new atom or an atom to change it. Typing the symbol over an atom does the same |
| 9 | **Periodic table** (PT) | any other element |
| 10 | **Undo / Redo** (Ctrl+Z, Ctrl+Shift+Z) | step through the edits in the sketcher |
| 11 | **Aromatize, Dearomatize, Layout, Clean Up** | change between Kekulé and aromatic bonds; tidy the 2D picture. They change the picture only, not the molecule MolForge builds |
| 12 | **Calculate CIP, Check Structure, Calculated Values** | label stereocentres R/S and double bonds E/Z; list valence problems; give the formula and mass. Useful to check a drawing before **Use Molecule** |
| 13 | **Add/Remove explicit hydrogens, 3D Viewer** | show every hydrogen in the drawing; Ketcher's own quick 3D preview (MolForge's 3D molecule is made separately, below) |
| 14 | **Use Molecule** | make the 3D molecule and close the sketcher. **Cancel** closes it and changes nothing |
| 15 | **S-Group, R-Group, Create a monomer** | Markush and polymer notations. MolForge does not use them: draw the actual atoms. Polymer chains have their own card (§3.7) |
| 16 | **Reaction tools, arrows, mapping, shapes, text, images** | for reaction schemes and figures. A drawing with a reaction arrow is refused (*The structure cannot be saved as \*.MOL due to reaction arrows*); text, shapes and images are not passed on |
| 17 | **Molecules / Macromolecules** | Ketcher's mode switch. Keep it on **Molecules** |
| 18 | **Open, Save as** | open a molfile, SMILES or other file into the sketcher; save the drawing (as a `.mol`, for example, to use on the command line, below) |

The message line under the drawing says what the sketcher is doing (loading, reading the drawing, or what went
wrong).

### Stereochemistry and charges

Draw stereocentres with wedge (solid) and hash bonds, and double bonds with the geometry you want. Charges are set
with tool 6. Zwitterionic L-alanine, for example:

![A stereocentre (hashed bond) and charges in the sketcher](img/bm-06-sketcher-stereo.png)

- **Kept**: wedges and hashes (R/S), the E/Z geometry of double bonds, and formal charges. MolForge checks the 3D
  molecule against the drawing and refuses it, with a message, if a configuration was lost.
- **Unspecified** stereocentres (drawn with plain bonds) get one of the possible configurations.
- **The ABS label** Ketcher writes next to a molecule with stereocentres means "absolute configuration, as drawn". It
  is how Ketcher shows that the wedges mean what they say; it changes nothing in MolForge.
- **Hydrogens**: leave them out. Carbons' hydrogens are implicit, and those on N, O and S may be drawn or not. Every
  atom gets the hydrogens its valence and charge leave room for.

### What Use Molecule makes

**Use Molecule** passes the drawing to RDKit as a molfile and builds the 3D molecule as from a SMILES (§3.2):
1. the hydrogens are added;
2. the 3D coordinates come from ETKDG v3 distance geometry (fixed seed), which honours the drawn stereochemistry;
3. MMFF94 relaxes the result when it has parameters for every atom;
4. the stereochemistry of the 3D molecule is compared with the drawing.

The molecule replaces the one on the Build page; its SMILES fills the SMILES field, and the log and the optimisation
card say *Built N atoms from the 2D sketch*:

![The 3D molecule made from the drawing](img/bm-07-sketch-result.png)

Separate pieces in one drawing (a salt, a molecule and a water) stay together as one structure. To pack several species
in a box, build them one at a time instead (Chapter 5).

The sketch is a starting point: optimise the molecule next (§3.6).

### Build › Carbon Nanostructure…

Builds graphene, AB-stacked graphite (a bulk box or a (001) slab) or a single- or multi-walled carbon nanotube. All
are periodic with no edges: a sheet runs on across the box, a tube along its axis. The structure comes typed, so it
is ready for **Build Interface…** or a box at once (ADR-0037).

![Carbon Nanostructure: a graphite (001) slab of four sheets](img/bm-13-carbon.png)

| | Control | What it does |
|---|---|---|
| 1 | **Kind** | graphene, bulk graphite, a graphite (001) slab, a single-walled tube, or a multi-walled armchair tube |
| 2 | **Rectangular cells** | sheets: how many four-atom cells along x (armchair) and y (zigzag) |
| 3 | **Sheets** | graphite: the number of sheets, 3.35 Å apart. Bulk graphite needs an even number, so the ABAB stacking closes across the box |
| 4 | **Vacuum** | the empty box above a sheet or slab, or across a tube (0: the tube's diameter + 20 Å) |
| 5 | the preview | the atoms and the box, worked out before anything is built; a choice the builder would refuse is named here instead, and **Build** stays off |
| 6 | **Build** | build and type it; it becomes the open structure |

For a tube, **Chirality (n, m)** and **Axial periods** replace the cells and sheets. The preview gives the tube's
diameter and chiral angle (armchair n = m, zigzag m = 0). A multi-walled tube grows armchair walls (n + 5k, n + 5k)
outward, 3.39 Å apart, so m follows n; **Walls** sets how many.

**The model.** Every carbon is GAFF2's aromatic carbon `ca` at charge 0: graphitic carbon with no π polarisation,
and the label says so. GAFF2 has no improper for a carbon with three carbon neighbours. parmchk2's `ca-ca-ca-ca`
(1.1 kcal/mol, the value of GAFF2's own aromatic improper) is used and labelled as an analog. No other analog is
accepted. GAFF2's C–C rest length is 1.3986 Å against graphite's 1.42 Å, so a sheet relaxes about 1.5 % small
in-plane: 1.08 % small at 298 K in the carbon check (`molforge carbon-check`, Chapter 11). The structures built here
keep GAFF2's `ca` Lennard-Jones, so they share a box with GAFF2 molecules. Graphite as a surface for **Build
Interface…** takes GAFF1's instead (§4.12).

![A three-walled armchair tube, (5,5), (10,10) and (15,15), seen down its axis: 480 atoms](img/bm-14-mwcnt.png)

### In the window and on the command line

The command line has no sketcher, but it reads what any sketcher saves. Save the drawing as a molfile (18 in Ketcher,
or **File › Save As** in ChemDraw, MarvinSketch or ChemSketch), then import it. A 2D molfile gets the same treatment
as **Use Molecule**: hydrogens added, 3D coordinates, stereochemistry kept, and a note in the report.

| In the window | On the command line |
|---|---|
| **Build › Sketch…**, draw, **Use Molecule** | `molforge import drawing.mol --directory myproject` |
| (then type, charge and pack it) | `molforge slice myproject --structure drawing.mol --count 200` builds a box of it in one go (Chapter 5) |

The sketcher is installed with the other helper programs (`scripts/bootstrap_tools.py`). If it is missing, the window
says so.

## 3.4 Drawing in 3D

**New Drawing** starts an empty molecule, and **Draw** (next to **Navigate**, above the view) turns the left mouse
button into a drawing tool, the way Avogadro's works:

![Drawing in 3D: a fragment attached, Auto H on](img/bm-02-draw.png)

| Action | Result |
|---|---|
| click on empty space | a new atom of the chosen element |
| drag from an atom to empty space | a new atom bonded to it, in the direction of the drag |
| drag from an atom onto another | a bond between them |
| click on an atom | it becomes the chosen element |
| click on a bond | its order cycles: single, double, triple |
| right click on an atom or a bond | delete it |
| right drag | rotate the view |

The tools next to **Draw**:
- **Element** (C, H, N, O, S, P, F, Cl, Br, I, Si, B) for new atoms, and **Bond order** for new bonds.
- **Auto H** (on): after each edit, the atoms it touched get the hydrogens their valence leaves room for, as part of
  the same step.
- **Fragment…**: choose a ring, a group or a monomer, then click an atom to attach it in place of a hydrogen, or empty
  space to place it on its own.
  - *Rings*: phenyl, cyclohexane, cyclopentane, cyclopropane, pyridyl, naphthalene, oxirane, thiophene, furan.
  - *Groups*: methyl, ethyl, hydroxyl, amine, aldehyde, carboxylic acid, methyl ester, amide, nitrile, nitro,
    trifluoromethyl, glycidyl ether, vinyl, thiol, methoxy.
  - *Monomers*: DGEBA, IPDA, EGDGE, HMDA, 4-aminophenyl disulfide, styrene, methyl methacrylate.
- **Add Hydrogens**: hydrogens on every atom that has room (useful after drawing with Auto H off).
- **Clean Up**: relaxes the drawing with MMFF94, or UFF when MMFF94 has no parameters for it.

New atoms are placed at the sum of the two covalent radii from their neighbour. That is a drawing aid, not a force
field: press **Clean Up**, then optimise (§3.6).

**Edit › Undo** (Ctrl+Z) and **Redo** (Ctrl+Y) step through every edit, the optimisation included. **Draw** also
works on a molecule you built or imported: switch to it and edit.

## 3.5 Importing a file

**Import…** reads:

| Format | Bonds and bond orders |
|---|---|
| MOL, SDF (V2000, V3000) | from the file |
| MOL2 | from the file |
| PDB | from CONECT records (repeated = bond order); without them, worked out |
| XYZ (one or many structures) | worked out |
| CIF | worked out, across the cell (the symmetry-expanded unit cell) |
| Chemical JSON (`.cjson`, MolForge's and Avogadro 2's) | from the file |
| ORCA and Gaussian output (the last geometry) | worked out, with the charge and multiplicity from the output |
| LAMMPS data (elements from the masses) | bonds from the file, orders worked out |
| CML | from the file |
| anything else Open Babel reads | from the file (Open Babel runs in its own process) |

![The import report](img/bm-03-import.png)

The **Import** window shows what it read before anything changes:

- **Total charge.** When a file has no bond orders, MolForge works them out from the geometry and the molecule's total
  charge (RDKit's implementation of xyz2mol). The charge cannot be read from coordinates, so it assumes 0 and asks.
  Set it for an ion.
- **Add hydrogens (Open Babel).** A structure without hydrogens (a crystal structure, a PDB without H) cannot be
  perceived that way. Open Babel then works out the bond orders from the heavy atoms and places the hydrogens.
- **Import.** A file with several molecules imports all of them as one structure, or the one you choose.
- **The report**, per molecule: the formula, the charge, the bond orders, the stereocentres, and any problem
  (an odd valence, an unexpected radical).

Stereochemistry is read from the 3D coordinates (R/S, E/Z, cis/trans in rings) and kept; the coordinates are not
re-embedded. A **2D** MOL or SDF file (a drawing saved from a sketcher) is the exception: it is built in 3D as the
sketcher's **Use Molecule** does (§3.3), and the report says so.

**Typed structures.** **Build › Import Typed Structure (.car/.mdf)…** reads a Materials Studio pair whose atoms
already carry PCFF, COMPASS or INTERFACE FF types. [Chapter 4](04-force-fields.md#411-other-force-fields) covers
those force fields.

## 3.6 Geometry optimisation

**Optimize Geometry** (the blue button on Build) relaxes the molecule. The **Geometry optimisation** card sets:
- **Force field**: **UFF** (any element), **MMFF94** (organic molecules), or **GAFF** (Open Babel's own GAFF, not
  MolForge's typing).
- **Max steps** (1000).

The plot shows the energy falling while the 3D view moves with it. The result line gives the final energy and
whether it converged. The whole optimisation is one step on the undo stack.

This is only a starting geometry. The force field of the simulation is the one assigned on **Force Field**
(Chapter 4), and RESP charges optimise their own conformers. A molecule only needs to be reasonable here: sensible
bond lengths, no overlapping atoms.

## 3.7 Polymer chains

The **Polymer chain** card (on the right of Build, under the box card) builds one linear chain:

![The Polymer chain card and a 20-unit poly(ethylene oxide)](img/bm-04-polymer.png)

| Field | Default | |
|---|---|---|
| **Library** | | poly(ethylene oxide), polyethylene, polypropylene, polystyrene, poly(methyl methacrylate) |
| **Repeat unit** | | a SMILES with a head `[*:1]` and a tail `[*:2]`, e.g. `[*:1]OCC[*:2]`; units join head to tail |
| **Length** | 20 units | up to 500 |
| **Tacticity** | none | isotactic, syndiotactic or atactic, for a repeat unit with a stereocentre in the backbone |
| **Head cap**, **Tail cap** | `[*][H]` | a SMILES with one `[*]` closing each end, e.g. `[*]C`, `[*]O[H]` |

**Build Chain** makes the chain with 3D coordinates (distance geometry, then MMFF94 when it has parameters) and makes
it the current molecule. A long chain can fail to embed; build a shorter one. Each chain is checked for tangles: a
ring threaded by a bond, or a bond stretched far past its length. Minimisation can't undo either, and they stay
locked through every run. A tangled chain is embedded again with another seed, up to five times; the stereochemistry
drawn from the seed stays the same. The copolymer builder does the same for every chain.

**Long chains are built by a walk.** One embedding of a whole long chain folds it into a compact globule, and MD at
room temperature doesn't unfold it in any affordable time. For example, a 40-unit natural rubber chain came out with
Ree²/Rg² = 1.75 instead of about 6. So a chain of more than 200 atoms (or any chain, with `--conformation walk`)
keeps the embedding's bond lengths, angles, rings and side groups, and gets its backbone torsions set one by one from
head to tail:
- **Torsion statistics.** Every rotatable backbone bond is classed by the chemistry around it. One bond of each
  class gets a relaxed MMFF94 torsion scan on a fragment around it (UFF when MMFF has no parameters). Each torsion is
  then drawn from the Boltzmann weights of that scan at `--walk-T` (default 300 K).
- **Self-avoidance.** A drawn torsion is kept only if the atoms it places stay clear of the chain already built:
  2.3 Å between heavy atoms, 1.8 Å from a heavy atom to an H, 1.5 Å between two Hs, for atoms more than three bonds
  apart. The side groups leaving the new stretch of backbone (a phenyl, an ester) are turned with it. When no torsion
  fits, the walk steps back two bonds, further if it stays stuck, and a chain that traps itself is started again
  with another seed.
- **Each chain its own shape.** The command line's `polymer` packs that many separate walks, not rotated copies of
  one chain.

It is an independent-rotor model with excluded volume: neighbouring torsions interact only by not overlapping. In
tests, 40-unit cis-polyisoprene chains gave Ree²/Rg² = 6.1 over 40 walks. `--conformation etkdg` keeps the single
embedding.

**Types and charges come from a short oligomer** (Chapter 4):
- **The oligomer.** MolForge types a three-unit oligomer. The first unit with its cap, the middle unit, and the last
  unit with its cap give the types of the chain's ends and interior, so a chain of any length costs the same.
- **Unit charges.** RESP is fitted on the oligomer with the middle unit's charges constrained to sum to zero, and
  each end unit with its cap likewise. Every interior unit then carries the same charges, and a chain of any length
  is neutral without a correction.
- **A check.** MolForge also checks that a longer oligomer gets the same types, which is the assumption.

**Pack Box…** then packs copies of the chain like any molecule ([Chapter 5](05-boxes.md)).

A worked example, a melt of ten 20-unit PEO chains from the card to its density: [§13.4](13-examples.md#134-a-polymer-melt-polyethylene-oxide).

### Copolymers

**Build › Copolymer…** (or **New Copolymer…** on the **Copolymer** card) builds chains of several monomers, typed,
charged and packed in one task (ADR-0041). Each chain draws its own sequence, so the box samples sequences as a real
sample does.

**Monomers** are written one per line as `NAME=SMILES`, with `[*:1]` and `[*:2]` as for a homopolymer. **Library**
adds common ones. A **grafting monomer** also has `[*:3]` where its side chain joins, for example
`[*:1]CC(C)([*:2])C(=O)OCC[*:3]`.

| Architecture | You give | Each chain's sequence |
|---|---|---|
| **Random (Bernoulli)** | the composition, `S=0.25,B=0.75` | each unit drawn independently |
| **Terminal model** | reactivity ratios `S,B=0.52;B,S=0.46` with their source, the feed, the final conversion | each unit drawn by the previous unit (Mayo–Lewis); a chain made later in the batch sees the feed as it is then, so the composition drifts between chains |
| **Alternating or a pattern** | `A,B`, or any repeat such as `A,B,A,C` | the pattern repeated |
| **Blocks** | `A:50,B:50`, `A:20,B:60,A:20` | as given |
| **Gradient** | the head's and the tail's composition | drawn with the composition changing linearly along the chain |
| **Explicit sequences** | one per line, `S-S-B-S-B` | as given |

**Graft side chains** adds a side chain on the grafting monomer:
- **Placement:** wherever the backbone's statistics put it, or on every m-th unit (**Graft every**). The first and
  last backbone units are never grafted.
- **Side chains:** `E:10` for ten units of one monomer, or a composition such as `E=0.5,P=0.5` for random ones.
- **Building:** the side chains are built separately and joined at the angle that clears the backbone best, then the
  whole molecule is relaxed.

**Types and charges** (Chapter 4):
- **Charges:** each monomer's come from its own three-unit homopolymer, as for a homopolymer, so any sequence is
  neutral. A chain end takes its monomer's end block.
- **Junction types:** an atom can have another GAFF2 type next to another monomer (a C=C next to a CH₂ is `c2`, next
  to another C=C `ce`). MolForge types the cross-trimers A‑B‑A and B‑A‑B, which costs no QM. Such an atom takes the
  junction type when the neighbour on its side is that monomer. The report lists every change.
- **The grafting unit** takes its types and charges from a branched oligomer: X‑G‑X with a three-unit side chain,
  X the commonest other backbone monomer.
- **Also check the junctions with RESP** fits RESP on each pair's cross-trimers. It reports how far the junction
  moves each unit's charges and dipole, at two more RESP fits per pair. If the build is done without it, or it
  stops, the check can be run later on the project by itself: `molforge copolymer-check`. Its HF steps can run on
  a cluster: `molforge copolymer-check-bundle` writes one QM bundle per cross-trimer, and the README's last step
  finishes the check from the copied-back results (§11).
- **Allow analog parameters** is the same opt-in as on the Force Field page (§4.3).

**What you get:**
- the first chain as the molecule and all the chains packed as the box, ready for **Create Density Protocol**;
- `system/sequence.json`: every chain's sequence and seed, and the statistics against what the chosen statistics
  predicts (composition with its expected scatter, dyads, triads, run lengths, run number, and the grafting density
  and spacing);
- `system/copolymer_ff.json`: each homopolymer's types and charges with its charge method, the junction type
  changes and each chain's net charge.

The chains go into Packmol as rigid coils, so the box needs room around the longest one. When the box at the packing
density is less than 1.25 times the longest chain's span, MolForge packs at the density at which it is. When Packmol
cannot place all the chains, MolForge tries again at 0.6 of the density, three tries in all. Such a box is still
treated as bulk (tail correction); NPT compresses it.

On the command line: `molforge copolymer` (Chapter 11). `--charges-from` takes the homopolymers' types and
charges from an earlier copolymer project instead of fitting them again, when the SMILES, caps and charge method
are the same; a series of compositions then needs one RESP fit per monomer.

## 3.8 Periodic structures

A crystal, a slab or an INTERFACE FF mineral model has its own cell, so it can be the simulation box without packing:

- **Build › Use Structure as Box** makes the current periodic structure the box, once its force field is assigned.
- **Build › INTERFACE FF Model…** picks a mineral or interface model from INTERFACE FF's library.
- **Build › Build Interface…** packs a liquid or other molecules against a slab: the slab keeps its in-plane cell,
  and the molecules fill the layer between its top face and its periodic image, so both faces touch the liquid.

[Chapter 4, §4.12](04-force-fields.md#412-minerals-and-interfaces-interface-ff) explains these with the force
fields they need.

## 3.9 Crystals and surfaces

**Build › Crystal…** reads a crystal structure; **Build › Cleave Surface…** cuts it along any (h k l) into a slab with
vacuum above it; **Build › Stack Layers…** puts slabs on top of each other. If you have used the crystal builder, cleave
and layer tools of a commercial suite, these are the same steps; what differs is that MolForge tells you what each
possible surface costs, and what strain each stacking needs, before you choose, and never passivates or reconstructs a
surface on its own.

### What a crystal file gives

| File | Read as |
|---|---|
| CIF (`.cif`) | the sites expanded by the space group (or by the file's own symmetry operations), any space group |
| POSCAR, CONTCAR (`.vasp`) | the cell and atoms as written (VASP) |
| extended XYZ (`.extxyz`, or `.xyz` with `Lattice="…"` in its comment line) | the cell and atoms as written |

- **Partly occupied sites** (a disordered group, two hydroxyl arrangements) are never all kept: choose one
  **Arrangement**. A CIF with several data blocks is read from the first block with complete atoms.
- **Deuterium** sites (a neutron study of a deuterated crystal) are read as hydrogen.
- **Bonds** are found across the cell from covalent radii. Atoms of groups 1 and 2 (Li to Cs, Mg to Ba) are never
  bonded: their solids are ionic.
- **The space group** is named by spglib from the atoms as read, so a file with a wrong or missing symbol still gets
  the right one.

From the bonds, MolForge decides what kind of crystal it is, and that decides what happens next:

| Kind | Meaning | Example | How it is typed | How it is cleaved |
|---|---|---|---|---|
| molecular | separate molecules | urea, ice, a drug crystal | per molecule, like a liquid (below) | between whole molecules |
| ionic | single ions (with or without molecular ions) | NaCl | a force field that covers it | pymatgen (molecular ions: between whole ions) |
| chain | bonded along one direction | a polymer crystal | a force field that covers it | pymatgen |
| layered | bonded in sheets | graphite, a clay | a force field that covers it | pymatgen |
| framework | bonded in three directions | quartz, a zeolite | a force field that covers it | pymatgen |

### Build › Crystal…

![The Crystal dialog with urea: its space group, kind, density and species](img/bm-08-crystal.png)

| | Control | What it does |
|---|---|---|
| 1 | **File** and **Open…** | the crystal file |
| 2 | **Arrangement** | which arrangement of partly occupied sites to keep (greyed when the file has none) |
| 3 | **Cell** | *As read*, or the *Conventional* or *Primitive* standard cell (spglib, through pymatgen) |
| 4 | **Make the cell orthogonal** and **largest strain** | look for a supercell (up to 8 cells) that is orthorhombic, or nearly so |
| 5 | **Orthogonal cells** | the supercells found, best first, each with its edge lengths, angles, strain and volume change. Choosing one accepts its strain |
| 6 | **Repeat** | repeats along a, b, c (after the orthogonal cell, if one was chosen) |
| 7 | the report | formula, atoms, space group, cell, density, kind, molecules, and the distinct species with their SMILES |
| 8 | **Use Crystal** | build it (below) |

**The strain of an orthogonal cell.** A hexagonal cell (graphite, quartz) has exact rectangular supercells: their
strain is 0.00 %. A monoclinic or triclinic cell usually has none, and the nearest orthorhombic cell is a deformation.
The strain shown is the largest principal (Green–Lagrange) strain of that deformation, with the change in volume.
When you accept it, molecules move rigidly with their centres, so their bonds are not strained, and atoms of an
extended solid move with the cell. The report and the structure's record keep the strain you accepted.

**What Use Crystal makes.**
- *A molecular crystal*: each distinct molecule is typed and charged once, with the force field and charge method
  chosen on the Force Field page (RESP by default), as Pack Box types a liquid's species. Then every copy is put back
  at its place in the crystal. The result is a typed periodic structure: **Build › Use Structure as Box** makes it the
  box, and its NPT stages let each cell length relax on its own (`aniso`; `tri` for a triclinic cell) instead of
  scaling the box as a liquid's.
- *Any other kind*: the structure comes in untyped, with its cell. GAFF2 does not cover inorganic solids: give it a
  force field that does (INTERFACE FF, [§4.12](04-force-fields.md#412-minerals-and-interfaces-interface-ff), or an ML
  potential) before using it as a box.

### Build › Cleave Surface…

The dialog cuts the last crystal opened with **Crystal…** (or asks for a file).

![Cleave Surface on α-quartz (0001): two terminations, the symmetric one first](img/bm-09-cleave.png)

| | Control | What it does |
|---|---|---|
| 1 | **Miller indices** h, k, l | the surface. For a hexagonal crystal, (0001) is h k l = 0 0 1 (the command line also takes four indices) |
| 2 | **Thickness** | in interplanar periods d(hkl) of the cell: graphite (001) has d = 6.71 Å, two graphene sheets |
| 3 | **Vacuum** | empty space above the slab, in Å |
| 4 | **Surface repeats** | repeats of the surface cell along a and b |
| 5 | **Symmetric slab** | both faces the same termination, so the slab has no net dipole (on by default) |
| 6 | **Rectangular surface cell** | when the surface lattice is oblique, a rectangular surface supercell if an exact one exists |
| 7 | **Find Terminations** | list the distinct surfaces of these indices |
| 8 | the table | one row per termination: what it cuts, whether its faces are the same, its polarity, the atoms on each face |
| 9 | the line under the table | the slab to be built, and a warning when the choice will not give a symmetric slab |
| 10 | **Cleave** | build the slab |

**Reading the terminations table.**
- **What it cuts.** For a molecular crystal, the hydrogen bonds and the close contacts (atoms of different molecules
  within 3.5 Å) that cross the cut, per nm², and the gap between the atoms on either side (negative: the two faces
  interlock). For other solids, the bonds cut per nm² on each face. The fewest cut is usually the cleavage plane, and
  is listed first.
- **Faces.** *symmetric* when a symmetry of the slab takes one face onto the other; *different* otherwise.
- **Polarity.** The slab's dipole along the normal, per nm² of surface. For a molecular crystal it is estimated from
  Gasteiger charges, only to compare terminations: the force field's charges set the simulation's dipole. For other
  solids it comes from the oxidation states pymatgen guesses, named in the report. A polar slab needs care in a
  simulation (an Ewald slab correction, or a symmetric slab instead).
- **Top face, bottom face.** The atoms within 1 Å of each face, per surface cell.

**What the choices do.**
- A molecular crystal is always cut between whole molecules: a cut never breaks a molecule. If **Symmetric slab** is
  on and the chosen termination is not symmetric, Cleave refuses and names the ones that are. If none is symmetric
  (the molecules' dipoles add up along the normal), the slab is built polar and says so.
- For other solids, an asymmetric termination with **Symmetric slab** on is made symmetric by pymatgen, which removes
  atoms from one face; the report gives the composition. If that leaves the slab with a net charge (a polar ionic face
  such as NaCl (111)), Cleave refuses: turn **Symmetric slab** off to build the polar slab with its dipole stated, or
  choose another face.

**The slab.** Its x axis lies along the first surface vector, y in the surface, z along the normal. The atoms run from
z = 0 to the slab's thickness, with the vacuum above. A molecular crystal's slab is typed per species, as the crystal
is; another solid's comes untyped. **Build › Build Interface…** packs a liquid against it (§3.8).

![A cleaved slab of urea (001), typed with GAFF2, in the Build page](img/bm-10-slab.png)

### Crystal habit (BFDH and attachment energy)

`molforge morphology CRYSTAL.cif` predicts which faces a crystal grows and the shape (habit) they make (ADR-0048).
Use it to choose which faces are worth cleaving.

- **BFDH**, from the structure alone. Each face grows at a rate of 1/d_eff, where d_eff is its interplanar spacing
  after the space group's reflection conditions. α-Quartz gives its familiar prism {10-10}, capped by the two
  rhombohedra {10-11} and {01-11}. NaCl gives BFDH's well-known octahedron, where the real crystal grows as a cube:
  geometry alone misses what holds a crystal together.
- **Attachment energy** (`--attachment`, molecular crystals), from the force field. The crystal is first relaxed
  with GAFF2 (the strain against the CIF is reported, with a warning above 2 %). Each face then grows at a rate of
  |E_att|, the energy released when a new slice of thickness d_eff attaches. A face whose strong interactions, such
  as hydrogen bonds, lie within its own slice has a small |E_att|, grows slowly and dominates the habit.

Each habit is the Wulff construction of its rates. The command writes a report of the faces, their shares of the
surface, E_att and the aspect ratio, plus the shape as OBJ and a picture. Options are in §11.

- **The measured cell** (`--lattice measured`): the CIF's cell held fixed and only the positions minimised, as in
  published attachment-energy calculations (HABIT works on the measured structure). The report then gives the
  pressure the force field leaves in that cell instead of a strain. Comparing both runs shows how much of a face's
  E_att comes from the force field's own lattice.
- **Polar slices:** when a slice has a dipole along its normal, the report gives its depolarisation, 2π μ_n²/v per
  molecule, which E_att includes (each slice is an isolated slab beside the Ewald bulk). Urea is not polar (its
  molecules point both ways along c), so the term is zero for every urea face.
- **The measured structure as given** (`--lattice as-given`): the CIF's cell and positions, hydrogens included,
  nothing minimised, as HABIT sums a published potential over the measured structure.
- **A published intermolecular potential** (`--intermolecular FILE.mfinter.toml`): A/r¹² − C/r⁶ (or σ and ε) and a
  charge for every element or type, with the source, in place of the typed molecules' LJ and charges; A and C are
  combined geometrically. The bonded terms stay as typed: at a fixed geometry they cancel. Urea with Lifson, Hagler
  and Dauber's amide potential is `tests/fixtures/intermolecular/lifson_amide_12-6-1_urea.mfinter.toml`; it gives
  Docherty's lattice energy (−22.2 against −22.6 kcal/mol) and twice their bond energies, which HABIT lists split
  between the two molecules of each bond (ADR-0048). Its attachment energies for {110} and {001} come out twice
  Docherty's: MolForge keeps the textbook E_att (the full energy of a molecule with the half crystal below it), and
  HABIT's published values are half of that. A common factor does not change the habit.

### Build › Stack Layers…

Stacks two or more slabs along z: a graphite sheet on a salt, a coating on a mineral, a bilayer of two molecular
crystals. The slabs are the ones saved in the project by **Cleave Surface…** (the open one first, if it is a slab),
plus any added from a file.

![Stack Layers: NaCl (100) on graphite (001), the matches within 3 % strain](img/bm-11-stack.png)

| | Control | What it does |
|---|---|---|
| 1 | the slab list | the slabs, bottom first. The first keeps its cell; each one above is strained onto it |
| 2 | **Add File…** | a slab saved elsewhere (`.cjson`) |
| 3 | **Move Up**, **Move Down**, **Remove** | the order, which is the stacking order |
| 4 | **Gap between slabs** | the distance between the top atoms of one slab and the bottom atoms of the next, in Å (3.4 Å is graphite's own interlayer spacing) |
| 5 | **Vacuum** | empty space above the top slab, in Å |
| 6 | **Strain** | the largest strain a slab may take to fit the first one's cell |
| 7 | **Supercells** | the largest surface supercell tried for each slab, in surface cells |
| 8 | **Find Matches** | list the common lateral cells |
| 9 | the matches | one per line, the smallest area first: the area, and for each slab its surface supercell (a 2 × 2 matrix on its surface vectors), how many cells that is, and its strain |
| 10 | **Stack** | build the chosen match |

**How a match is found.** Every surface supercell of each slab up to the size allowed is compared with every
supercell of the first slab, and a pair matches when stretching one onto the other takes no more than the strain
allowed. The strain is the largest principal strain of that stretch; a turn in the plane costs nothing, so a slab may
be rotated about z to fit. Changing the list or its order clears the matches.

**What Stack makes.** The first slab is repeated to the match's cell; each slab above is repeated to its supercell,
strained onto the first slab's cell (molecules move rigidly, keeping their bonds; atoms of an extended solid move with
the cell) and placed above the last one with the gap. Slabs cleaved from a molecular crystal stay typed; other slabs
come untyped, and the stack is typed as a whole on the Force Field page. Put the stiffer slab first: in the picture,
graphite keeps its cell and NaCl, much softer, takes the 2.3 % strain.

![The stack side on: NaCl (100) 3.4 Å above four graphene sheets (two periods of graphite), vacuum above](img/bm-12-stacked.png)

### In the window and on the command line

| In the window | On the command line |
|---|---|
| **Build › Crystal…**, choose the file: the report | `molforge crystal urea.cif` |
| …**Repeat** 3 × 3 × 4, **Use Crystal**, then **Use Structure as Box** | `molforge crystal urea.cif --supercell 3,3,4 --directory myproject` (types the species, writes the box and an NPT protocol) |
| …**Make the cell orthogonal** | `molforge crystal graphite.cif --orthogonal --max-strain 0.02` |
| …**Cell**: Conventional | `molforge crystal quartz.cif --cell conventional` |
| **Build › Cleave Surface…**, indices, **Find Terminations** | `molforge cleave quartz.cif --hkl 0001 --list` |
| …choose a termination, **Cleave** | `molforge cleave quartz.cif --hkl 0001 --termination 1 --layers 3 --repeats 2,2 --directory myproject` |
| …**Symmetric slab** off | `molforge cleave nacl.cif --hkl 111 --asymmetric` |
| **Build › Stack Layers…**, the slabs bottom first, **Find Matches** | `molforge stack "graphite_(001)_slab.cjson" "nacl_(100)_slab.cjson" --max-strain 0.03 --max-cells 16 --list` |
| …**Gap** 3.4 Å, choose a match, **Stack** | `molforge stack "graphite_(001)_slab.cjson" "nacl_(100)_slab.cjson" --max-strain 0.03 --max-cells 16 --gap 3.4 --match 1 --directory myproject` |
| **Build › Carbon Nanostructure…**, **Graphite (001) slab**, 6 × 10 cells, 4 sheets, **Build** | `molforge carbon slab --repeats 6,10 --layers 4 --directory myproject` |
| …**Nanotube, multi-walled**, n = 5, 3 walls | `molforge carbon mwcnt --chirality 5,5 --walls 3` |

[Chapter 11](11-command-line.md) lists every option.

## 3.10 What is kept

The molecule is saved in the project as `structures/<name>.cjson` (Chemical JSON, readable by Avogadro 2). The file
holds the coordinates, bonds, and later the types and charges with where they came from. Reopening the project
restores it, with the box and the protocol ([§10.3](10-projects-and-files.md#103-opening-a-project-again)).
