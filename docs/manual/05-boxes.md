# 5. Boxes

A simulation box is the molecules of Chapter 3, typed as in Chapter 4, packed at a density into a periodic cell. This
chapter covers the **Pack Box** dialog: one liquid or a mixture, water, how much of each, the box size, and the checks
MolForge makes before and after packing. Boxes that are not packed are elsewhere: a crystal or slab that is its own
box ([§3.8](03-building-molecules.md#38-periodic-structures)), an interface ([Chapter 4,
§4.12](04-force-fields.md#412-minerals-and-interfaces-interface-ff)), and a crosslinked network or welded slabs
([Chapter 6](06-reactions-and-networks.md)).

[5.1 The Pack Box dialog](#51-the-pack-box-dialog) · [5.2 Species](#52-species) · [5.3 Water](#53-water) ·
[5.4 Mixtures and force fields](#54-mixtures-and-force-fields) · [5.5 Box size and packing](#55-box-size-and-packing) ·
[5.6 Checks](#56-checks) · [5.7 What is kept](#57-what-is-kept) · [5.8 From the command line](#58-from-the-command-line)

## 5.1 The Pack Box dialog

**Pack Box…**, on the **Amorphous box (Packmol)** card on the right of **Build**, opens the dialog. It starts with the
current molecule (200 copies) or, after a first box, with that box's species, counts and settings.

![The Pack Box dialog: 100 RESP ethanol and 400 TIP3P water at 0.85 g/cm³](img/bx-01-pack-dialog.png)

| | Control | What it does |
|---|---|---|
| 1 | **The table** | One row per species: its name, atom count, force field and charges (or *Not typed yet*), and the **Count**, how many copies go in the box. Type a new count in the last column. |
| 2 | **Add Species** | A menu of where the species comes from (§5.2). |
| 3 | **Remove** | Takes the selected row out of the box (not out of the project). |
| 4 | **Box size: Density** | The cubic edge follows from this density and the molecules listed (§5.5). |
| 5 | **Box size: Edge length** | A cube of this edge; the density follows. |
| 6 | **Minimum distance** | The closest two atoms of different molecules may be, across the periodic boundaries too (§5.5). |
| 7 | **Seed** | Packmol's random seed: the same species, counts, settings and seed give the same box. |
| 8 | **Force field, new species** | How a species marked *Not typed yet* is typed when you pack. Starts at the Force Field page's choice. |
| 9 | **Charges, new species** | Its charges, the same way. |
| 10 | **The totals** | Molecules, atoms, the box edge and the density. A message under it explains anything that stops the packing or deserves a look (§5.6). |
| 11 | **Pack Box** | Types the new species, then packs, in the background. Disabled while a message in red stands. |

**Pack Box** works in the background (**Window › Activity** shows it and can cancel it; the rest of the window stays
usable). Then:

![The packed ethanol-water box](img/bx-03-box.png)

| | |
|---|---|
| 1 | The 3D view switches to **Box**; **Molecule** shows the current molecule again. |
| 2 | The box, with its periodic cell drawn. The view's mouse controls are those of §2.8. |
| 3 | The card's result: the box edge, its density and the closest distance between two molecules across the periodic boundaries. |

## 5.2 Species

**Add Species** offers:

![The Add Species menu](img/bx-04-add-species.png)

| | |
|---|---|
| **Current Molecule** | the molecule on Build, as it is now (typed or not) |
| **Saved in Project** | any molecule in the project's `structures/` folder |
| **Water (TIP3P)** | the rigid water model (§5.3) |
| **From SMILES or Library…** | a molecule built from a SMILES string or the library, as on Build (§3.2) |
| **From File…** | a structure file, through the same Import window as Build (§3.5) |

Each species is one molecule. Some cannot be packed:
- **A polymer chain** must be typed on the Force Field page first, because its types and charges come from a
  three-unit oligomer ([§3.7](03-building-molecules.md#37-polymer-chains)); MolForge will not type it while packing.
- **A crosslinked network** is a box already.
- **Two species with the same name** cannot both be listed: the name names the species' file, so change the count
  instead, or rename one on Build.

**Typing while packing.** A species marked *Not typed yet* is typed when you press **Pack Box**, with the force field
and charge method chosen in the dialog, under the same rules as the Force Field page (the parameter policy of
[Chapter 4](04-force-fields.md)), with the opt-ins ticked on that page. If a parameter would need an opt-in that is
not ticked, the packing stops and names the species: open it on the Force Field page to review it there. RESP shows its cost estimate first, as on the Force
Field page; declining it leaves the box unpacked.

To see a species' types and charges before packing, type it on the Force Field page first; the table then shows its
force field and charge method.

## 5.3 Water

**Water (TIP3P)** adds the original rigid TIP3P model (Jorgensen et al., J. Chem. Phys. 79, 926 (1983)), with the
parameters of the LAMMPS manual's TIP3P page:

| | |
|---|---|
| charges | O −0.834 e, H +0.417 e |
| Lennard-Jones | O: ε 0.1521 kcal/mol, σ 3.1507 Å; H: none |
| geometry | O–H 0.9572 Å, H–O–H 104.52° |

- **Rigid.** The parameter file holds a `fix shake` line that keeps the O–H bonds and the H–O–H angle at the model's
  geometry. The bond and angle force constants in the file only matter if you remove it.
- **Its own types.** Water's atom types are `OW` and `HW`, so they never merge with an alcohol's `oh`/`ho`.
- **With GAFF and GAFF2** it uses their pair style, k-space solver and mixing rule (gaff2.dat carries TIP3P's own
  water types for the same purpose).

Water built from the SMILES `O` is not a water model: GAFF types it like an alcohol. The dialog warns when it sees
that molecule and points to **Water (TIP3P)**.

TIP3P is MolForge's only water model so far. A box of OPLS-AA, PCFF or COMPASS molecules cannot take it (§5.4).

## 5.4 Mixtures and force fields

A box with several species is packed the same way. MolForge checks the force fields first:

- **One force field** for every species is always allowed.
- **Two force fields** are allowed only in a combination that a published source defines, because the cross
  interactions (the mixing rule, the 1-4 scaling) must come from somewhere. MolForge knows:
  - GAFF2 or GAFF with TIP3P water;
  - PCFF with PCFF-IFF (INTERFACE FF), only where the two share identical parameters.
- **Anything else is refused**, with no opt-in: MolForge has no meaningful way to label an undefined mixture.

![GAFF2 ethanol and an untyped acetone for OPLS-AA: refused](img/bx-02-mixing-refused.png)

| | |
|---|---|
| 1 | The force field chosen for new species (OPLS-AA for the acetone) differs from the typed species' (GAFF2 for the ethanol). |
| 2 | The message in red: why, and the two ways out. |
| 3 | **Pack Box** stays disabled. |

The check applies to the species already typed and to the force field chosen for new ones, so it happens before
anything is typed. To fix it, retype a species on the Force Field page, or choose the matching force field for new
species.

**One label, one set of parameters.** In the box, species that share a type label share that type: two GAFF2
molecules with a `c3` carbon use one `c3` atom type, and the same goes for bonds, angles and dihedrals. MolForge
checks that the label means the same parameters in every species. If it does not (for example, one species has a
torsion fitted to a QM scan, [§4.9](04-force-fields.md#49-fitting-a-term-to-a-qm-scan), and another has the force field's own term under the same
label), the packing stops and names the label and both species.

**Charges.** Each species keeps its own charges. The dialog warns when species use different charge methods (RESP
for one, Gasteiger for another): a mixture's properties depend on charges derived the same way. A water model's
charges belong to the model and are not counted in that check.

**ML and many-body potentials** type a box by its elements. Choose **ML / many-body potential** for new species: the
molecules are packed as they are, then the potential chosen on the Force Field page is assigned to the whole box. One
box takes one potential.

## 5.5 Box size and packing

| Setting | Default | |
|---|---|---|
| **Box size: Density** | 0.7 g/cm³ | the cubic edge that gives this density for the listed molecules |
| **Box size: Edge length** | 30 Å | a cubic box of this edge; the density follows from it |
| **Minimum distance** | 2.0 Å | Packmol's tolerance: the closest two atoms of different molecules may be |
| **Seed** | 1234 | the same species, counts, settings and seed give the same box |

**Pack below the real density.** Packmol places rigid copies of each molecule, so a box packed at the liquid's density
is hard to fill and full of near-contacts. Packing at about 70-85 % of it is easy, and the NPT stage of the protocol
compresses the box to its real density ([Chapter 7](07-protocols.md)). The density protocol is built for that start.

**How the packing is done.** MolForge writes a Packmol input (Packmol 21.2.3, built with MolForge) with:
- the box as a cube from the origin, and Packmol's `pbc` keyword, so that the minimum distance holds across the
  periodic boundaries too (without it, molecules packed against opposite faces overlap once the box is periodic);
- each species as a structure with its count, `inside box` the cell.

Every copy keeps the molecule's geometry: only its position and orientation change. Optimise the molecule on Build
first (§3.6) so that every copy starts from a sensible structure.

Boxes are cubic. A slab for a welding test is packed between walls by the network form ([Chapter
6](06-reactions-and-networks.md)), and a liquid against a surface by **Build Interface…**.

**Big boxes.** Packmol's time grows quickly with the number of molecules and with the density. For a large box, pack
at a lower density and let NPT compress it. A packing that fails says so on the card and names Packmol's log
(§5.7).

## 5.6 Checks

**Before packing**, in the dialog:

| Message | Meaning |
|---|---|
| refused (red) | force fields that cannot be mixed (§5.4); **Pack Box** is disabled |
| *Typed when you pack…* | the species marked *Not typed yet* and how they will be typed |
| *different charge methods* | species charged by different methods (§5.4) |
| *Water from SMILES…* | an H₂O typed like an alcohol (§5.3) |
| *net charge* | the box carries a net charge: the sum of every copy's charge is not zero |

A net charge is allowed (a periodic Ewald sum adds a neutralising background), but it is rarely what you want for a
liquid; add counter-ions as species. MolForge has no ion parameters of its own, so an ion must come with a force field
that defines it.

**After packing**, MolForge checks the box itself: every pair of atoms of different molecules, across the periodic
boundaries, must be at least the minimum distance apart (within 2 %). A box that fails is not kept. The card reports
the closest such distance; it is a little above the minimum distance, as above.

## 5.7 What is kept

| File | What |
|---|---|
| `system/system.cjson` | the packed box: coordinates, cell, types, charges and their sources, the packing settings |
| `structures/<species>.cjson` | each species, with its types and charges, for the next box (an existing file of the same name is never overwritten) |
| `.molforge/session.json` | which molecule and box are open, the species and counts, the dialog's settings |
| `.molforge/cache/packmol/` | the last Packmol input (`pack.inp`), its log, the molecule files and the output (not in git) |

The box is the structure of record for the LAMMPS data file. **Create Density Protocol** (Chapter 7) writes
`system/data.<name>` and `forcefield/<name>.params` from it, named after the current molecule on Build (for the box
above, `data.ethanol`, even though it also holds water). Reopening the project restores the box, its species and the
dialog's settings ([§10.3](10-projects-and-files.md#103-opening-a-project-again)).

## 5.8 From the command line

`molforge slice` builds, types, packs and writes a protocol in one go. A mixture is a repeated `--species`:

```
molforge slice myproj --species CCO:100 --species tip3p:400 --density 0.85 --no-run
```

Each `--species` is `SMILES-or-file:COUNT`; `tip3p:COUNT` adds TIP3P water. Typing, charges (`--charges`, RESP by
default) and the opt-ins (`--allow-analogs`) work as on the Force Field page, and the same checks apply. `molforge
slice --help` lists every option; [Chapter 11](11-command-line.md#molforge-slice) has them with examples.

### In the window and on the command line

| In the window | On the command line |
|---|---|
| one species: the molecule, **Count** 200, **Density** 0.7 | `molforge slice myproj --smiles CCO --name ethanol --count 200 --density 0.7 --no-run` |
| **Add Species › Water (TIP3P)**, counts, **Density** 0.85 | `molforge slice myproj --species CCO:100 --species tip3p:400 --density 0.85 --no-run` |
| **Add Species › From File…** | `--species mymolecule.mol2:50` (or `--structure` for one species) |
| **Charges, new species** | `--charges resp` (the default), `chelpg`, or `gasteiger` (a preview only) |
| **Allow analog parameters** (Force Field page) | `--allow-analogs` |
| **Pack Box**, then **Create Density Protocol** | the same command without `--no-run` also runs the protocol here |
| **Edge length**, **Minimum distance**, **Seed**, **Force field, new species** | the window only (the command line packs by density, with the defaults of §5.5, and types with GAFF2) |
