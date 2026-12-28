# 13. Examples

One worked example for each way of building a system and for each protocol. Every example says what you make, how
to do it in the window, the same as `molforge` commands where there are any, and what came out when it was run for
this chapter.

**How the numbers were made.** Every example was run on 29 November 2026, on the PC this manual was written on: 12
CPU threads, LAMMPS 29 Aug 2024 with its GPU package (OpenCL), ORCA 6.0.1, RESP charges unless the example says
otherwise. Your times will differ with your computer. The MD lengths are kept short so that each example finishes
in minutes. They show the steps and the files, not converged properties: for a result you report, use the lengths of
Chapter 7 and replicas (Chapter 8).

**The pictures** are of the example projects themselves, reopened in the window: the box in **Build**, and each
property result in **Analyze** with its Property card and curves. Each one shows the numbers the text reports, so a
picture that differs from what you see after running an example is worth a look. They are retaken with
`scripts/manual_shots.py --part 13`.

The pictures are of two kinds, numbered the same way throughout the chapter:

| | A box in **Build** | A result in **Analyze** |
|---|---|---|
| 1 | **Box**: the 3D view shows the box, not the molecule | **Property**: the tab with the module's curves |
| 2 | The box, with its periodic cell (§2.8 for the mouse) | The curves and fits the text describes (for a result with no curve, such as a CED, the run's own plot) |
| 3 | The Molecule card: atoms, bonds and mass of the current structure | The module and its replica group |
| 4 | The card that made the box: its size, density and closest contact, or the network's conversion | **Version**: the import-time result or a re-analysis (§9.11) |
| 5 | | The report: the checks first, then the values with their SEs, then the labels |
| 6 | | **Analysis settings**: the module's fit ranges and windows, for **Re-analyse Group** |

**Trying them without touching your own settings.** Set `MOLFORGE_ISOLATED=1` before running the commands. Each run
then gets a new MolForge home, key folder and in-memory credential store, so your cluster profiles, allocations and
keys are not read or changed.

**Building** · [13.1 A liquid from SMILES](#131-a-liquid-from-smiles-methyl-methacrylate) ·
[13.2 A molecule from a file](#132-a-molecule-from-a-file-acetate) ·
[13.3 Drawing a molecule](#133-drawing-a-molecule-glycidyl-methyl-ether) ·
[13.4 A polymer melt](#134-a-polymer-melt-polyethylene-oxide) ·
[13.5 A mixture of two liquids](#135-a-mixture-of-two-liquids-ethylene-carbonate-and-dimethyl-carbonate) ·
[13.6 A mineral surface with water](#136-a-mineral-surface-with-water) ·
[13.7 An epoxy network](#137-an-epoxy-network) ·
[13.8 A vitrimer network and a weld stack](#138-a-vitrimer-network-and-a-weld-stack)

**Protocols** · [13.9 Changing the density protocol](#139-changing-the-density-protocol) ·
[13.10 Glass transition](#1310-glass-transition-of-the-epoxy-network) ·
[13.11 Stress relaxation](#1311-stress-relaxation-of-the-vitrimer) ·
[13.12 Exchange rate against temperature](#1312-exchange-rate-against-temperature) ·
[13.13 Welding](#1313-welding-two-vitrimer-slabs) ·
[13.14 Citing what you used](#1314-citing-what-you-used) ·
[13.15 Network mechanics](#1315-network-mechanics-tensile-test-elastic-constants-shape-memory) ·
[13.16 Interfaces](#1316-interfaces-an-epoxy-cured-against-silica) ·
[13.17 CED and thermal expansion](#1317-cohesive-energy-density-and-thermal-expansion) ·
[13.18 Self-diffusion and viscosity](#1318-self-diffusion-and-viscosity-of-ethanol) ·
[13.19 Thermal conductivity, dielectric constant and surface tension](#1319-thermal-conductivity-dielectric-constant-and-surface-tension) ·
[13.20 Cellulose Iβ](#1320-cellulose-iβ-from-a-crystal-file-to-a-fibre-surface) ·
[13.21 Epoxy on graphite](#1321-epoxy-on-graphite-a-carbon-fibre-surface) ·
[13.22 Simulated scattering](#1322-simulated-scattering-a-crystals-powder-pattern-and-a-liquids-sq) ·
[13.23 Creep](#1323-creep-of-the-epoxy-network) ·
[13.24 Gas adsorption in silicalite-1](#1324-gas-adsorption-in-silicalite-1-gcmc-isotherms-and-where-the-gas-sits) ·
[13.25 A random copolymer](#1325-a-random-copolymer-psconba-tg-across-the-composition-and-χ-of-the-blend) ·
[13.26 Coarse-graining](#1326-coarse-graining-natural-rubber-and-polystyrene-long-chains-entanglements-and-an-nrps-blend)

## 13.1 A liquid from SMILES: methyl methacrylate

### Introduction

Most projects start from a single molecule typed as a SMILES string, packed into a box and equilibrated to its
density. The density is the first thing to compare with experiment: if a force field gets the density of a pure
liquid wrong by more than a few per cent, every property built on it inherits the error.

This example builds liquid methyl methacrylate (MMA), the monomer of PMMA. MMA is also a molecule GAFF2 does not
fully cover, so it shows what MolForge does when a parameter is missing and what your options are. The same route
works for any small organic molecule: solvents, monomers, plasticisers, drug-like molecules, fragrance compounds.

### The theory

- **Typing.** GAFF2 gives each atom a type from its element, hybridisation and neighbours (antechamber), then looks
  up every bond, angle, dihedral and improper for those types. A combination GAFF2 does not list has no direct
  parameter.
- **Missing parameters.** AmberTools' parmchk2 can estimate a missing term from a similar one, with a **penalty**
  that grows with how different the borrowed types are. MolForge refuses estimates unless you allow them, labels
  every one it uses, and recommends a QM refit above a penalty of 50 (§4.3).
- **Charges.** RESP fits atomic charges to the molecule's quantum-mechanical electrostatic potential (HF/6-31G\*,
  the level GAFF was built around), with restraints that keep buried atoms' charges small (Bayly et al. 1993). The
  fit uses the lowest-energy conformer, found by an xtb conformer search and ranked at HF (§4.4–4.5).
- **Density.** An NPT run lets the box volume fluctuate at the target pressure. The density is the mean over the
  equilibrated part, with its standard error.

### What this example does

200 MMA molecules (3,000 atoms), GAFF2 with RESP charges, packed at 0.8 g/cm³ and run for 100 ps of NPT at 298 K.
The first attempt stops at the missing parameters; the second accepts parmchk2's estimates, labelled; the audit then
plans a QM fit for the worst of them.

### How to do it

**In the window:**
1. **Build**: **Library…** › *methyl methacrylate*, or type `C=C(C)C(=O)OC` in the **SMILES** field with the name
   `mma`, and **Build Molecule**.
2. **Force Field**: GAFF2, RESP, **Assign Force Field**. The page lists five terms GAFF2 has no parameter for and
   refuses them.
3. Tick **Allow analog parameters (penalty > 0, labelled)** and assign again.
4. **Pack Box…**: 200 molecules at 0.8 g/cm³. **Protocol › Create Density Protocol**, set the NPT to 100 ps, **Run
   Locally**.

**On the command line:**

```
molforge slice mma --smiles "C=C(C)C(=O)OC" --name mma --count 200 --density 0.8 --npt-ps 100
molforge slice mma --smiles "C=C(C)C(=O)OC" --name mma --count 200 --density 0.8 --npt-ps 100 --allow-analogs
molforge audit mma
```

### What came out

**The first attempt** stops after RESP (two conformers, under a minute), with exit code 2:

```
[error] dihedral c2-ce-c3-hc: no direct GAFF parameter; analog estimate (parmchk2 penalty 237.0); penalty > 50:
        recommend a QM torsion refit: same as c2-c2-c3-hc …
[error] dihedral c-ce-c3-hc: no direct GAFF parameter; analog estimate (parmchk2 penalty 324.0); penalty > 50: …
[error] improper ce-ha-c2-ha: … (parmchk2 penalty 40.3) …
[error] improper c-c2-ce-c3: … (parmchk2 penalty 37.0) …
[error] improper ce-o-c-os: … (parmchk2 penalty 49.6) …
Typing has errors (see above). Opt in with --allow-analogs (penalty > 0 estimates; labelled) or …
```

The two dihedrals turn the methyl group on the double bond; the three impropers keep the C=C and the ester planar.

**With the estimates allowed:** 15 minutes in all, 12.5 of them the MD.

| | |
|---|---|
| box | 3,000 atoms, 34.64 Å at 0.8 g/cm³ |
| density, 100 ps NPT | 0.924 ± 0.008 g/cm³, the mean of the last half (final value 0.932) |
| parameter file | each estimated term labelled ANALOG with its source types and penalty |

`audit` lists the estimates, how often each acts, and a plan:

```
kind     type              penalty  uses  bond     ring  state
dihedral c-ce-c3-hc          324.0   600  c3-ce    no    analog
dihedral c2-ce-c3-hc         237.0   600  c3-ce    no    analog
improper ce-o-c-os            49.6   200           no    analog
improper ce-ha-c2-ha          40.3   200           no    analog
improper c-c2-ce-c3           37.0   200           no    analog

Plans (analog terms above the refit penalty):
- dihedral c3-ce [scan]: c-ce-c3-hc, c2-ce-c3-hc
    one relaxed scan of the c3-ce bond sees all 2 types on it
```

![The MMA box in Build: 200 molecules, 3000 atoms in a 34.64 Å cube](img/ex-01-mma-box.png)

*The **Amorphous box** card says *200 × mma* and *Restored box: 3000 atoms, 34.64 Å*, the numbers of the table above.*

**How to read it:**
- **100 ps is a start, not a result.** The density was still drifting (0.924 mean, 0.932 final). For a density you
  report, run the density protocol at its default length with three replicas and compare with a measured value
  (suppliers give about 0.94 g/cm³ at 25 °C; use a source you can cite).
- **The impropers** (penalties below 50) are GAFF2's general terms for a planar centre and are usually left as they
  are. The two methyl dihedrals (penalties 237 and 324) control the methyl's rotation barrier, which matters for
  dynamics more than for density.

### Options and alternatives

- **Replace the worst estimates with a QM fit:** **Force Field › Penalty Audit…** › **Fit Term** sends one relaxed
  QM scan of the c3–ce bond to a cluster, fits both dihedrals to it and checks the fit (§4.9):
  `molforge fit-export mma --plan "dihedral c3-ce" --cluster mycluster --account hpc_alloc_A`.
- **Another force field:** OPLS-AA (through foyer) or UFF, each with its own approximations and checks (§4.11).
- **Quicker charges for a first look:** `--charges gasteiger` takes seconds instead of minutes. Such a box cannot
  run a property protocol.
- **More molecules:** `--count 500` gives a box of about 45 Å, needed for properties with a finite-size correction
  (self-diffusion, §13.18).

## 13.2 A molecule from a file: acetate

### Introduction

Often the molecule already exists as a file: a crystal structure, a QM-optimised geometry, a drawing exported from
another program. Files that carry their bonds (MOL, SDF, MOL2, PDB with CONECT orders, Chemical JSON) import
directly. An XYZ file has coordinates only, so MolForge must work out the bonds and their orders itself, and for that
it needs the molecule's total charge. This example imports the acetate anion, a case where the charge decides the
answer.

### The theory

MolForge uses RDKit's `rdDetermineBonds` (its implementation of xyz2mol, Kim and Kim 2015): connectivity from the
interatomic distances and covalent radii, then the bond orders and formal charges that give every atom a valid
valence **and** add up to the total charge you state. For a neutral C2H3O2 no such assignment exists, so the import
reports the problem instead of guessing.

### What this example does

Reads `acetate.xyz` twice: first with the default total charge 0, which fails, then with −1.

The file, `acetate.xyz`:

```
7
acetate anion
C     -0.6360    -0.0778    -0.0011
C      0.8723     0.1001     0.0008
O      1.5408    -0.9635    -0.1223
O      1.2646     1.2942     0.1258
H     -1.0540     0.2927     0.9397
H     -0.9133    -1.1305    -0.1121
H     -1.0745     0.4847    -0.8308
```

### How to do it

**In the window:** **File › Import Structure…** (Ctrl+I), choose `acetate.xyz`. The **Import** window reads it with
**Total charge** 0 and reports a problem. Set **Total charge** to −1; the report now shows `CC(=O)[O-]` with one
double bond. **Import** makes it the current molecule.

**On the command line:**

```
molforge import acetate.xyz
molforge import acetate.xyz --charge -1
```

### What came out

With charge 0 (nothing is changed):

```
- acetate: C2H3O2, charge +0, 6 single bonds
  SMILES C[C]([O])[O]
Problem: acetate anion: bond orders could not be found for a total charge of +0 (…); single bonds kept
The bond orders came from the geometry with an assumed total charge of 0. Repeat with --charge to confirm it
```

With charge −1:

```
- acetate: C2H3O2-, charge -1, 5 single, 1 double bonds
  SMILES CC(=O)[O-]
```

**How to read it:** always check the SMILES the import reports. It is the molecule MolForge will type and charge.
Radicals (`[C]`, `[O]`) in it mean the charge or the geometry is wrong.

### Options and alternatives

- **Into a project:** `molforge import acetate.xyz --charge -1 --directory my_project`.
- **Straight into a box:** `molforge slice box --structure ethanol.xyz --charge 0 --count 200`.
- **No hydrogens in the file** (a crystal structure, a PDB without H): tick **Add hydrogens (Open Babel)**, or
  `--add-h`.
- **A charged molecule in a box** needs counter-ions or a published ion set (§7.8, *Ionic conductivity*); MolForge's
  force fields do not type bare ions.

## 13.3 Drawing a molecule: glycidyl methyl ether

### Introduction

When a molecule is on paper rather than in a database, or is a small variation of one you already have, drawing it
is quicker than writing a SMILES. MolForge has two drawing routes: a 3D builder that joins fragments, and a 2D
sketcher (Ketcher) for drawing as on paper. This example draws glycidyl methyl ether, CH3–O–CH2–(epoxide), the model
compound MolForge uses for an epoxy resin's reactive end (§13.7).

### The theory

- **3D route:** each fragment replaces a hydrogen of the atom you click, at standard bond lengths; **Clean Up**
  removes clashes and **Optimize Geometry** relaxes the structure with UFF, MMFF94 or Open Babel's GAFF (§3.6).
- **2D route:** the sketcher gives connectivity only. RDKit adds the hydrogens and embeds the molecule in 3D
  (ETKDG), then optimises it.

Either way the result is a molecule with bonds and bond orders, ready to type.

### What this example does

Draws the same molecule twice, from two fragments in 3D and in the 2D sketcher, and checks that both match the SMILES
`COCC1CO1`.

### How to do it

**In 3D:**
1. **Build › New Drawing**, then **Draw** above the view.
2. **Fragment…** › *Groups* › **Methyl**, and click empty space: a methane.
3. **Fragment…** › *Groups* › **Glycidyl ether**, and click the carbon: the group replaces one of its hydrogens.
4. **Clean Up**, then **Optimize Geometry**.

**In 2D:** **Sketch…**, draw C–O–C–(three-membered ring of C, C, O) as on paper, without hydrogens, and **Use
Molecule**.

### What came out

Either way, a molecule of 14 atoms, C4H8O2, the same as from the SMILES `COCC1CO1`. The **Molecule** card shows the
formula and the SMILES; compare them. MolForge's tests check that these two fragments give exactly this molecule.

### Options and alternatives

- **Change one group of a molecule you have:** switch to **Draw** and click the atom to replace.
- **A variation of a library monomer:** **Fragment…** › *Monomers*.
- **Type a SMILES** when you know it: it is the most reproducible route, and the project records it.

## 13.4 A polymer melt: poly(ethylene oxide)

### Introduction

A polymer melt is the starting point for most polymer properties: density, Tg (§13.10), mechanics (§13.15), gas
transport, thermal expansion. Building one means making chains from a repeat unit, giving them charges and
parameters, packing them, and compressing the box to the melt's density.

This example builds poly(ethylene oxide) (PEO), a polymer used in solid electrolytes, hydrogels and drug delivery.
The same route builds polyethylene, polypropylene, polystyrene, PMMA and any vinyl or condensation polymer whose
repeat unit you can write.

### The theory

- **Chains from a repeat unit:** the repeat unit is written with two attachment points (`[*:1]` and `[*:2]`), and
  caps close the ends. For vinyl polymers the **tacticity** sets the side groups' arrangement.
- **Charges from an oligomer:** RESP on a whole chain is far too expensive. MolForge fits RESP on a three-unit
  oligomer, with each unit's charges constrained to sum to zero, and copies the central unit's charges and types
  onto the chain (§4.8). The chain is neutral without any correction.
- **Packing loose, then compressing:** chains are long and tangle, so Packmol places them at a low density and the
  NPT run brings the box to the melt's density. A real melt needs nanoseconds and often an anneal at high
  temperature to relax the chains (§13.9).

### What this example does

10 chains of CH3O–(CH2CH2O)20–CH3 (149 atoms each, 1,490 in all), GAFF2 with RESP charges from the 3-mer, packed at
0.5 g/cm³, then three replicas of the density protocol (minimise, 10 ps NVT, 200 ps NPT at 298 K) with their own
velocity seeds.

### How to do it

**In the window:**
1. **Build**, **Polymer chain** card: **Library** › *poly(ethylene oxide)*, or type the **Repeat unit**
   `[*:1]OCC[*:2]`. **Length** 20. **Head cap** `[*]C`, **Tail cap** `[*]OC`. **Build Chain**.
2. **Force Field**: GAFF2 and RESP. MolForge types and charges the three-unit oligomer and copies the result onto the
   chain.
3. **Pack Box…**: the chain, 10 copies, density 0.5 g/cm³.
4. **Protocol › Create Density Protocol**, then **Run Locally** with **Replicas** 3.

**On the command line:**

```
molforge polymer peo --repeat "[*:1]OCC[*:2]" --units 20 --chains 10 --name peo --head-cap "[*]C" --tail-cap "[*]OC"
molforge run peo
```

### What came out

`polymer` took 14 minutes, nearly all of it RESP on the oligomer:

```
typed peo-3mer with GAFF2: types ['c3', 'h1', 'os']; 0 errors, 0 equivalent-type (penalty 0) and 0 analog …
RESP: Estimated HF/6-31G* time: about 17 min (range 10 min to 33 min) on 8 cores: 19 single points +
      4 optimisations, 30 atoms, 204 basis functions.
chain of 20 units, 149 atoms: types and charges from the 3-mer; RESP HF/6-31G* … on the 3-mer; unit charges
      constrained to zero in the fit; block sums on the oligomer -0.0000, +0.0000, +0.0000 e …
packed 10 × peo: box 31.343 Å, ρ = 0.5000 g/cm³, min intermolecular distance 2.19 Å (PBC)
```

`run` ran the three replicas in 8 to 10 minutes each:

```
replica group G20261129-074008-eef3: 1.0981 ± 0.0033 g/cm³ (mean ± SE, 3 replicas)
```

![The PEO melt in Build: 10 chains of 20 units, 1490 atoms in a 31.34 Å cube](img/ex-04-peo-melt.png)

*Ten chains of 149 atoms (*10 × peo*, *1490 atoms, 31.34 Å*), packed at 0.5 g/cm³: the low density leaves room, and the NPT run closes it.*

**How to read it:** 200 ps of NPT from a loose packing is a start, not an equilibrated melt. Treat this density as
a check that the box compresses, not as PEO's density. §13.9 changes the protocol into an anneal.

### Options and alternatives

- **Another polymer:** the **Library** has polyethylene, polypropylene, polystyrene and poly(methyl methacrylate); for
  a vinyl polymer set **Tacticity** (`--tacticity atactic`).
- **Copolymers** (alternating, block, gradient, random, graft): **Build › Copolymer…** (§3.7, *Copolymers*; §13.25).
- **Longer chains, more of them:** `--units 50 --chains 20`. The RESP cost stays that of the three-unit oligomer;
  the MD cost and the equilibration time grow.
- **A quick preview:** `--charges gasteiger`, minutes instead of a quarter of an hour; not for property protocols.

## 13.5 A mixture of two liquids: ethylene carbonate and dimethyl carbonate

### Introduction

Mixtures are as common as pure liquids: solvent blends, electrolytes, resin formulations, plasticised polymers. A
mixture needs each species typed and charged on its own, then packed together at the chosen ratio.

This example builds a 1:1 mixture of ethylene carbonate (EC) and dimethyl carbonate (DMC), the solvent of many
lithium-battery electrolytes. EC is a high-permittivity cyclic carbonate that dissolves the salt; DMC is a
low-viscosity linear carbonate that keeps the blend fluid.

### The theory

- **Each species on its own:** MolForge types and charges each molecule separately (RESP on each), so the charges
  are those of the isolated molecule, as GAFF2 intends.
- **Packing:** Packmol places the stated number of each molecule in a box sized for the density you give, with a
  minimum distance between molecules.
- **Missing parameters** are handled as in §13.1: here GAFF2 has no improper for the carbonate carbon.

### What this example does

100 EC and 100 DMC (2,200 atoms), GAFF2 with RESP charges, packed at 1.0 g/cm³ and run for 100 ps of NPT at 298 K.

### How to do it

**In the window:**
1. On the **Force Field** page, tick **Allow analog parameters** (see below).
2. **Build › Pack Box…**. **Add Species** › **From SMILES or Library…** `C1COC(=O)O1`, then again with `COC(=O)OC`.
   Set both counts to 100 and the density to 1.0 g/cm³; GAFF2 and RESP. **Pack Box**: each species is typed and
   charged as it is packed (§5.2).
3. **Protocol › Create Density Protocol**, **Run Locally**.

**On the command line:**

```
molforge slice ec_dmc --species "C1COC(=O)O1:100" --species "COC(=O)OC:100" --density 1.0 --npt-ps 100 --allow-analogs
```

### What came out

Without `--allow-analogs` the command stops after the charges, with exit code 2:

```
[error] improper o-os-c-os: no direct GAFF parameter; analog estimate (parmchk2 penalty 49.6): Same as
        X -o -c -o , penalty score= 49.6 (use general term)) (all.frcmod:40)
```

parmchk2 takes GAFF2's general improper `X -o -c -o`, written for a carbonyl carbon between two oxygens. It keeps
the carbonate carbon planar, which is what the term is for, so it is safe to accept. With it, 14 minutes in all, a
minute of it RESP:

| | |
|---|---|
| species | EC, 10 atoms (types c, c5, h1, o, os); DMC, 12 atoms (c, c3, h1, o, os) |
| box | 2,200 atoms, 30.93 Å at 1.0 g/cm³ |
| density, 100 ps NPT | 1.169 ± 0.012 g/cm³, the mean of the last half of one run (final value 1.185) |

The improper is labelled ANALOG in `forcefield/species1.params`, with the GAFF2 line it came from.

**How to read it:** one short run gives a first density. For a value you report, run longer with replicas
(`molforge run ec_dmc --replicas 3`) and compare with a measured density of the same composition.

### Options and alternatives

- **Water:** `--species tip3p:400` adds rigid TIP3P water.
- **A molecule from a file** in the mixture: `--species mol.mol2:50`.
- **Other ratios:** the counts set it, `--species "C1COC(=O)O1:150" --species "COC(=O)OC:50"`.
- **An electrolyte:** add ions from a published parameter set (`--species FILE.mfparams.toml#NAME:COUNT`; §7.8,
  *Ionic conductivity*).
- **Properties of the mixture:** cohesive energy density (§13.17), self-diffusion of each species and viscosity
  (§13.18), dielectric constant (§13.19).

## 13.6 A mineral surface with water

### Introduction

Surfaces and interfaces control adhesion, wetting, corrosion, catalysis and the strength of composites. Modelling
one needs a crystal slab with a force field made for it, and a liquid or polymer layer in contact with it.

This example puts water against a hydroxylated silica surface, the surface of glass fibres and silica fillers. The
same route builds any surface from INTERFACE FF's model database (clays, oxides, minerals, metals) against a liquid.

### The theory

- **INTERFACE FF (IFF)** (Heinz et al.) gives surfaces parameters fitted to their surface energies and hydration,
  in a form compatible with PCFF, CHARMM, AMBER and OPLS-AA. Its model database holds ready-built slabs with their
  types and charges, including silica at different silanol densities and ionisation.
- **No vacuum:** the slab is periodic in the plane, and the liquid fills the layer between its top face and the
  bottom face of its periodic image. Both faces are wetted and there is no liquid–vacuum surface to disturb the
  result (§4.12).
- **NPT along z only:** the crystal keeps its in-plane cell, and only the box height adjusts to the liquid's
  density.

### What this example does

The *silica_Q3_4_7OH_0pct_ion* slab (α-cristobalite Q3 surface, 4.7 silanols per nm², none ionised, its point of
zero charge) with 800 PCFF-IFF waters at 1.0 g/cm³, and 2.5 Å gaps to each face.

### How to do it

**In the window:**
1. **Build › INTERFACE FF Model…**, type `silica_Q3` in the filter, choose **silica_Q3_4_7OH_0pct_ion**, **Open
   Model**. It opens typed and charged by IFF's authors; **Force Field** shows PCFF-IFF.
2. **Build › Build Interface…**: **Molecule (SMILES)** `O`, **Name** `water`, **Count** 800, **Layer by** density,
   **Density** 1.0 g/cm³, **Gap to each face** 2.5 Å. **Build Interface**.
3. **Protocol › Create Density Protocol**. For an interface box the NPT stages couple z only.

There is no command for this one; it is window-only (and `mf` in the Python console, Chapter 12).

### What came out

The slab: 2,184 atoms in a cell of 33.37 × 34.84 Å in the plane. After **Build Interface** (5 s):

| | |
|---|---|
| atoms | 4,584: the slab and 800 waters (2,400 atoms) |
| box | 33.37 × 34.84 × 51.53 Å: the in-plane cell kept, the height made to fit |
| slab | 25.95 Å thick |
| water layer | 20.59 Å at 1.0 g/cm³, between two 2.5 Å gaps |

The box records all of this in `system/system.cjson` (its `interface` record), with the slab's source file and its
sha256.

![The silica-water interface seen from the side: the slab below, 800 waters above](img/ex-05-silica-water.png)

*Seen from the side (**Front**): the slab, then the water layer with its two 2.5 Å gaps still empty, as packed. The card names the 800 waters; the water was built from its SMILES for the interface, so its molecule is not saved as a structure of the project, and the card says so.*

**How to read it:** the two gaps start empty, so the box shrinks fast at first: in a 20 ps check its height went
from 51.5 to 45.2 Å within 2 ps. Run the NPT until the height is steady before you measure anything.

### Options and alternatives

- **Another surface:** any model in **INTERFACE FF Model…** (quartz, clays, alumina, calcite, metals), or a slab
  from your own crystal file (**Build › Crystal…**; §3.9).
- **Another silica:** higher silanol density or ionised silanols (the models with `pct_ion` above 0) for silica at a
  higher pH.
- **A polymer instead of water:** cure a network against the surface (§13.16) for adhesion and interfacial shear.
- **Fibre surfaces:** cellulose Iβ (§13.20) and graphite (§13.21).

## 13.7 An epoxy network

### Introduction

Crosslinked networks (epoxies, polyurethanes, vulcanised rubbers) are formed by reactions, not packed as finished
molecules. Their properties (Tg, modulus, thermal expansion, interfacial strength) depend on how far the cure went
and on the network's topology, so the model must be cured in the simulation.

This example cures ethylene glycol diglycidyl ether (EGDGE) with hexamethylenediamine (HMDA), a simple aliphatic
epoxy–amine system. The same recipe cures DGEBA with aromatic or aliphatic amines, the resins of adhesives,
coatings and carbon-fibre composites.

### The theory

- **The chemistry:** each epoxide opens when a nitrogen's N–H adds across it. A primary amine reacts twice (to a
  secondary, then a tertiary amine), so HMDA, with two NH2 groups, has four reactive hydrogens. 40 EGDGE (80
  epoxides) and 20 HMDA (80 N–H) is stoichiometric.
- **Models and templates:** the reaction is defined on small model compounds (glycidyl methyl ether, butylamine).
  MolForge types and charges the reactants and the adducts and writes the before-and-after templates that LAMMPS's
  `fix bond/react` (the REACTER method, Gissinger et al. 2017) matches in the box. The atoms around each reacted
  site take the adduct's charges.
- **The cure:** the box is packed, heated to 500 K, and a reaction happens whenever a reacting N and C come within
  the reaction's cutoff. This is a simulation of topology, not of real cure kinetics: the time and temperature are
  set to reach a target conversion, not to follow a cure schedule (§6.1).

### What this example does

40 EGDGE and 20 HMDA (1,520 atoms), RESP charges on the six molecules involved, packed at 1.0 g/cm³ and cured with
`fix bond/react` at 500 K.

### How to do it

**In the window:** **Build**, **Crosslinked network** card, **New Network…**. Keep **Reaction** *Epoxy resin + amine
hardener*, **Epoxy** `C1OC1COCCOCC1CO1`, **Amine** `NCCCCCCN`, the models glycidyl methyl ether `COCC1CO1` and
butylamine `CCCCN`, the counts 40 and 20, **Charges** RESP, **Run the cure** here. **Build Network**.

**On the command line:**

```
molforge crosslink egdge_hmda --epoxy "C1OC1COCCOCC1CO1" --amine "NCCCCCCN" --epoxy-model "COCC1CO1" --amine-model "CCCCN" --n-epoxy 40 --n-amine 20
```

### What came out

66 minutes in all on this PC, most of it RESP:

| Step | Result |
|---|---|
| typing and RESP | six molecules: the two monomers, the two models and the two adducts (after the first and the second N–H has reacted) |
| templates | epoxy-amine-1 (primary amine) and epoxy-amine-2 (secondary): 21 and 27 atoms in the matching region |
| packing | 1,520 atoms in a 24.90 Å cube (1.0 g/cm³) |
| cure | fix bond/react at 500 K, 220 ps, 721 s: conversion 0.887 (71 of the 80 epoxides) |
| the amines | 0 primary, 9 secondary and 31 tertiary N left |
| written | `system/data.network`, `forcefield/network.params`, `protocol/in.network`; net charge +1×10⁻¹⁴ e |

![The cured EGDGE-HMDA network in Build: 1520 atoms](img/ex-06-epoxy-network.png)

*The **Amorphous box** card says the box is the cured network (1520 atoms): a network is not packed again.*

**How to read it:**
- **Conversion 0.887** is typical of a well-cured epoxy (0.85–0.95). Report it with every property of the network.
- **The epoxide-ring dihedrals:** the typing labels 8 ring dihedrals that parmchk2 filled by analogy with penalty
  above 50. They act only on the 9 epoxides left unreacted. **Force Field › Penalty Audit…** lists them, and Fit Term
  (§4.9) replaces them when the unreacted fraction matters.

### Options and alternatives

- **Cure on a cluster:** add `--cluster mycluster --account hpc_alloc_A --gpus 1 --walltime 240`; the cure becomes a
  job bundle, and `molforge import-cure egdge_hmda JOB_ID` reads it back (§6.5).
- **Further cure:** `--target 0.95 --max-ps 400`.
- **Other resins and hardeners:** any epoxy SMILES and amine SMILES, with their models; DGEBA with DETDA, for
  example. Larger molecules raise the RESP cost (§4.6 estimates it before it starts).
- **Replicas:** every property protocol builds its own replica networks from the same recipe (§13.10), so each
  replica has an independent topology.
- **A quick look first:** `--charges gasteiger` takes minutes instead of an hour, but such a network cannot run a
  property protocol.

## 13.8 A vitrimer network and a weld stack

### Introduction

Vitrimers are crosslinked networks whose bonds can exchange partners without breaking the network. At service
temperature they behave like thermosets; when heated, the exchange lets them relax stress, be reshaped, repaired or
welded, and recycled. Modelling one needs a network built with exchangeable bonds, and the exchange reaction itself.

This example cures EGDGE with 4-aminophenyl disulfide (4-AFD), which brings an aromatic S–S bond into the network.
Disulfides exchange by metathesis, a well-studied vitrimer chemistry. It then builds a **weld stack**, two slabs
cured separately, for the welding protocol of §13.13.

### The theory

- **The cure** is that of §13.7: epoxide opening by the amine's N–H.
- **The exchange:** two S–S bonds whose sulfurs come within 4.12 Å swap partners, R1S–SR2 + R3S–SR4 → R1S–SR3 +
  R2S–SR4, through `fix bond/react` templates. The exchange is off during the cure; the property protocols switch
  it on, so the same network can be compared with exchange on and off.
- **The weld stack:** each slab is packed and cured on its own between walls, then the two are stacked with a gap.
  A's top faces B's bottom, and B's top faces A's bottom through the periodic boundary, so there are two interfaces
  and no free surface.

### What this example does

40 EGDGE and 20 4-AFD (1,600 atoms), RESP charges, cured at 500 K. Then, in a new project, a weld stack of two
1,600-atom slabs from the same recipe.

### How to do it

**The network, in the window:** **Build**, **Crosslinked network** card, **New Network…**. Set **Reaction** to
*Epoxy + amine with an S–S bond: disulfide exchange*. The **Amine** field fills with 4-AFD,
`Nc1ccc(SSc2ccc(N)cc2)cc1`; keep **Epoxy** `C1OC1COCCOCC1CO1`, the counts 40 and 20, **Charges** RESP, **Run the cure**
here. **Build Network**.

**The weld stack:** **New Network…** again, in a new project, with the same settings and **Form** *Weld stack: two
slabs, each cured between walls (for the weld protocol)*. The counts become counts per slab. If the new project is a
copy of the first without its `jobs/` and `results/`, the typed and charged molecules in `structures/react_models/`
are reused and RESP is skipped.

There is no command for this recipe: `molforge crosslink` builds the epoxy–amine recipe of §13.7 only.

### What came out

**The network:** 3 h 38 min on this PC, all but 6 minutes of it RESP.

| Step | Result |
|---|---|
| typing and RESP | five molecules: 4-AFD (28 atoms; its own model), EGDGE (26), glycidyl methyl ether (14), and the adducts after the first and second N–H (42 and 56 atoms). The adducts took 1 h 51 min and 1 h 26 min: RESP's time grows steeply with size and with the number of conformers worth fitting |
| templates | the cure's epoxy-amine-1 and epoxy-amine-2, and the exchange *disulfide-metathesis* |
| packing | 1,600 atoms in a 27.06 Å cube (1.0 g/cm³) |
| cure | fix bond/react at 500 K, 6 min: conversion 0.90 (72 of the 80 epoxides) |
| the amines | 0 primary, 8 secondary and 32 tertiary N left |
| charges | 1,040 atoms recharged near reacted sites, at most 0.015 e per site; net charge 3×10⁻¹⁵ e |

The typing labels 17 terms: the 8 epoxide-ring dihedrals of §13.7, and terms around the aromatic amine and the S–S,
which parmchk2 filled from equivalent types, by analogy or from a general term. **Force Field › Penalty Audit…**
lists each.

**The weld stack:** 21 minutes, with no RESP.

| | |
|---|---|
| slabs | two of 1,600 atoms, cured between walls along z: 28.8 and 28.5 Å thick, conversions 0.81 and 0.89 |
| stack | 3,200 atoms in 27.06 × 27.06 × 63.29 Å, the slabs 3.0 Å apart at both interfaces |
| written | `system/data.network`, and `system/weld.groups`, which says which atoms are slab A's |

![The disulfide vitrimer network in Build: 1600 atoms, the S-S bonds in yellow](img/ex-09-vitrimer.png)

*1600 atoms, its disulfide bonds (yellow) the ones the exchange will swap.*

![The weld stack seen from the side: two slabs of 1600 atoms, 3 Å apart](img/ex-10-weld-stack.png)

*Seen from the side: slab A above slab B with the 3.0 Å gap between them; the second interface is across the periodic boundary, B's top against A's bottom.*

**How to read it:** the two slabs stopped at different conversions (0.81 and 0.89) because both reached **Longest
cure** (200 ps) before the 0.90 target. The stack is therefore not symmetric. The weld protocol compares exchange on
with off on the same stack, so the comparison is still fair, but raise **Longest cure** if you want both slabs at
the target.

### Options and alternatives

- **Other exchange chemistries:** thiol–disulfide, transimination and imine metathesis, and thiol–thioester exchange
  are among the **Reaction** recipes (§6.2, §6.7).
- **Exchange during a run:** stress relaxation (§13.11), exchange rate against temperature (§13.12), welding
  (§13.13) and the shape-memory cycle (§13.15) run with exchange on and off.
- **Reuse RESP:** copy a project without `jobs/` and `results/` to build variants (another count, a weld stack)
  without repeating the QM.

## 13.9 Changing the density protocol

### Introduction

Every protocol MolForge makes is a LAMMPS script whose stages you can change: their temperatures, lengths, output,
or extra commands. This example turns the plain NPT of the PEO melt (§13.4) into an **anneal**, a common way to
equilibrate a polymer that was packed loosely.

### The theory

A melt packed at low density has chains in unrealistic, stretched conformations. At room temperature they relax
slowly, so the density may settle before the chains do. Heating lets the chains rearrange quickly; cooling under
NPT then lets the box compress to the density at the final temperature. Heat at constant pressure, or after an NPT
has compressed the box: heating a loose box at constant volume makes segments collide at high speed.

Each stage's settings are LAMMPS variables named `<stage id>_<setting>` at the top of the script, so the Protocol
page's form and the script edit the same values (§7.4).

### What this example does

The PEO melt of §13.4, packed at 0.5 g/cm³. Its NPT stage starts at 450 K and cools to 298.15 K over its 200 ps.

### How to do it

**In the window** (the PEO project open, **Protocol**):
1. Select **NPT density equilibration** in the stage list.
2. In the inspector set **T_start** to 450 and leave **T_stop** at 298.15. The script's line changes as you type:
   `variable s3_T_start equal 450.0`.
3. **Run Locally**.

You can also edit the value in the script itself, in the editor or in any other editor. A value change keeps the
stage a stage.

**On the command line:** save the edited script under a new name in `protocol/` (`in.peo_anneal`; the system's own
protocol stays as it is), then run it:

```
molforge run peo --protocol in.peo_anneal --replicas 1
```

### What came out

13 minutes on this PC:

```
protocol in.peo_anneal: 3 recognised stages, 1 raw blocks, 210.0 ps of MD
run completed in 768.7 s; final density 1.1216712
density: final 1.1217, mean of last half 1.0600 +/- 0.0223 g/cm3
```

**How to read it:** read the final value, not the mean. The last half of a ramp spans about 375 K down to 298 K, so
its mean is not a density at 298 K. To measure one, add a stage after the anneal (**+ NPT** at 298.15 K) and read
its last half.

**A mistake to avoid:** heating the NVT warm-up stage instead (450 K → 298.15 K over 100 ps, before the NPT) stops
after about 36 ps with a GPU neighbour-list error:

```
ERROR on proc 0: Neighbor list problem on the GPU. Try increasing the value of 'neigh_modify one' or the GPU
neighbor list 'binsize'. (src/GPU/fix_gpu.cpp:340)
```

At 450 K in the loose box, segments collide faster than the GPU package's neighbour lists allow. `molforge run`
reports such a run as failed, with exit code 5.

### Options and alternatives

- **Longer stages:** **steps** (`s3_steps`); a polymer melt needs nanoseconds.
- **Several anneal cycles:** add stages (**+ NPT**) alternating hot and cold.
- **A trajectory:** **dump_every** in steps (0 for none), and **dump_netcdf** for NetCDF (§7.6).
- **An extra command** in a stage (another `fix`, a `compute`): type it into the stage's lines. The stage then
  becomes a **Raw LAMMPS** block, run exactly as written and never rewritten by MolForge.

## 13.10 Glass transition of the epoxy network

### Introduction

The **glass transition temperature** (Tg) is where an amorphous polymer changes from a rigid glass to a soft rubber.
It sets the highest service temperature of a structural epoxy, the processing window of a thermoplastic, and the
temperature at which a vitrimer's network can rearrange. Tg is usually the first property computed for a new resin
or polymer, because it responds to crosslink density, chain stiffness and free volume.

Systems you can study this way: cured thermosets (epoxies, polyurethanes, cyanate esters), amorphous thermoplastics
(PS, PMMA, PC), copolymers across their composition (§13.25), plasticised polymers, polymer blends.

### The theory

**Volume against temperature.** On cooling, a melt's specific volume falls steeply; below Tg, where segmental motion
freezes, it falls more slowly. Tg is where the two lines meet. MolForge cools in steps (here 10 K every 200 ps) under
NPT, takes the mean specific volume of the last half of each step, and fits:
- **Bilinear:** two straight lines, Tg at their crossing.
- **Hyperbola:** v = v0 + a (T − T0) + b √((T − T0)² + c²), whose asymptotes are the glass and rubber lines and whose
  centre T0 is Tg. It describes a gradual transition better than two lines.

It also refits over narrower ranges to show how much Tg moves with the fit range, and gives each line's volumetric
expansion coefficient α_V = (dv/dT)/v.

**The cooling rate.** A simulation cools at about 10¹⁰ K/s (here 50 K/ns), against about 10⁻¹ K/s in a DSC. Tg
rises with cooling rate (by roughly 3 K per decade for many polymers), so a simulated Tg is higher than a measured
one. Report the rate with every simulated Tg; compare trends (between resins, with conversion) more than absolute
values.

**Replicas.** A small network's Tg depends on its particular topology. MolForge builds a separate network for each
replica and reports the mean ± SE between them.

### What this example does

The EGDGE–HMDA network of §13.7, cooled from 600 to 300 K in 10 K steps of 200 ps, three replicas, each with its own
network. The example goes as far as the export: the preflight, the smoke test and the speed pilot.

### How to do it

**In the window** (the project of §13.7 open):
1. **Protocol**, **Property protocol** › **Glass transition (cooling scan)**. Its one job, *scan*, heats and
   equilibrates, then cools in steps.
2. Keep the settings (600 → 300 K in 10 K steps, 200 ps per step, so 50 K/ns), or change them in the form.
   **Replicas** is 3.
3. **Replica networks**: replica 1 uses the network you have. **Build Here** packs and cures the other two on this PC,
   or **Export Cure Bundles** sends their cures to a cluster.
4. **Run Smoke Test**. It runs the job here with every time length divided by about 2000.
5. Choose the **cluster**, **partition**, **LAMMPS** and **allocation**, read the cost in the preflight, and **Export
   Bundles**: one bundle per replica. Without measured speeds on that cluster, export the speed pilot first
   (Chapter 8).
6. **Fetch Results** when the jobs finish. The group's summary gives Tg from both fits, how much each moves with the
   fit range, and the expansion coefficients, as mean ± SE.
7. **Open a job of the group in Analyze.** The **Property** card shows the checks, then Tg and α_V, with the cooling
   rate among the labels; the **Property** tab shows the specific volume against T with the fit. To try another fit
   range, change **low shifts** or **high shifts** and **Re-analyse Group** (§9.11).

**On the command line:**

```
molforge property smoke egdge_hmda tg_scan
molforge property export egdge_hmda tg_scan --cluster mycluster --account hpc_alloc_A --speed-pilot
molforge property export egdge_hmda tg_scan --cluster mycluster --account hpc_alloc_A
```

### What came out

With a cluster `mycluster` that has no measured speeds, the preflight read:

```
✓ Charges: RESP HF/6-31G* (ORCA + AmberTools resp)
✕ Replica networks: 1 of 3 ready; build the others here or as cure bundles
✓ Smoke test: scan passed (46 s, LAMMPS 29 Aug 2024 - Update 3)
⚑ Cost: no measured speed fits this system on this cluster (md runs at about 1520 atoms on mycluster: not
  measured at 8, 16 and 32 cores). Export the pilot first (8, 16 and 32 cores, a few SUs); its speeds are
  recorded when its results come back, and then this export goes ahead.
```

The smoke test ran the whole scan in 46 s. **Export Pilot Bundles** wrote three short runs at 8, 16 and 32 cores,
for 4.6 SUs. Once they are back, **Export Bundles** projects the scan's cost from the measured speeds.

**How to read it:** ✕ blocks the export until fixed (here, the two missing replica networks); ⚑ asks you to confirm
or do something first. Thermal expansion from the same scan is shown in §13.17.

### Options and alternatives

- **A slower cooling rate** (longer **ps_per_step**) lowers Tg towards experiment but costs proportionally more.
  Running two rates and extrapolating along the rate is a common way to correct for it.
- **A wider scan** when the check **transition inside the scan** warns that Tg is near an end.
- **Bigger networks** reduce the scatter between replicas; more replicas reduce the SE.
- **Free volume against T:** set **dump_ps** to write snapshots, then **Analyze › Free volume** (Chapter 9).
- **Heating instead of cooling,** or dilatometry at fixed temperatures with long holds: build it from stages on the
  Protocol page; the Tg module analyses the cooling scan.

## 13.11 Stress relaxation of the vitrimer

### Introduction

A vitrimer relaxes stress because its crosslinks exchange partners: a strained network rearranges until the stress
is gone, as a liquid would, while the number of crosslinks stays the same. Stress relaxation is the standard
experiment that shows a material is a vitrimer and gives its relaxation time and how that depends on temperature.

Systems you can study this way: any network with an exchange reaction among MolForge's recipes: disulfide,
thiol–disulfide, imine and thioester vitrimers (§6.2), against the same network with exchange off.

### The theory

- **Step strain:** the box is stretched along x at constant volume and held; the deviatoric stress σ(t) is recorded.
- **Exchange off, two strains:** a permanent network holds a rubbery plateau, and its stress grows with strain as a
  rubber's does (neo-Hookean: σ ∝ λ² − 1/λ). Checking that first shows the simulation measures a rubber at all.
- **Exchange on:** the same strain with exchange; a vitrimer's plateau decays. The decay is compared with exchange
  off, replica by replica, with the 2 SE rule.
- **Paired baseline:** each strained hold has an unstrained hold of the same length from the same state; the stress
  reported is the difference, which removes the network's own residual stress.
- **Topological relaxation:** the fraction of original partnerships still intact, fitted with a stretched
  exponential (KWW). In a small box this is far easier to resolve than the stress, and it is the primary exchange
  result.
- **Temperature:** the holds run above Tg + 50 K, where the rubbery network can rearrange.

### What this example does

The disulfide network of §13.8. Two jobs per replica: *off* (strains 0.20 and 0.30, held 10 ns each) and *on* (0.30,
held 10 ns, with exchange), at 600 K. The example goes as far as the preflight and the feasibility check.

### How to do it

**In the window** (the vitrimer project open):
1. **Property protocol** › **Stress relaxation (step strain, exchange off and on)**.
2. The preflight asks for the network's Tg: run §13.10's protocol on this network first, or give a measured Tg with
   its source (**Reference values**, §7.8). A value without a source is refused.
3. **Replica networks**, **Run Smoke Test**, **Export Bundles**, as in §13.10.

**On the command line:**

```
molforge property check vitrimer step_strain --pilot
molforge property export vitrimer step_strain --cluster mycluster --account hpc_alloc_A
```

### What came out

The preflight:

```
✓ Charges: RESP HF/6-31G* (ORCA + AmberTools resp)
✓ Exchange: the recipe's exchange reactions run in the exchange holds; 1 of 1 templates have a site now
✕ Temperature: a relaxation protocol needs the system's Tg: run the Tg scan first, or enter a value with its source
✕ Replica networks: 1 of 3 ready; build the others here or as cure bundles
✓ Smoke test: off passed (57 s, LAMMPS 29 Aug 2024 - Update 3); on passed (42 s, LAMMPS 29 Aug 2024 - Update 3)
⚑ Cost: no measured speed fits this system on this cluster (md runs at about 1600 atoms on mycluster: not
  measured at 8, 16 and 32 cores). Export the pilot first …
```

The exchange line says the disulfide-metathesis template matches a site in this network. The speed pilot comes to
6.1 SUs.

**The feasibility check** (`property check --pilot`, with a 100 ps noise pilot here, 6 min 21 s on 4 threads):
- **The two-strain difference is not resolvable.** The network has 20 effective strands and 12 junctions in
  19,818 Å³, so its phantom-network modulus is 3.34 MPa at 600 K. The neo-Hookean signal σ(0.30) − σ(0.20) is
  1.05 MPa, against an SE of 6.92 MPa for three replicas of 1,600 atoms: 0.15 SE.
- **Exchange on against off is not resolvable** either, at 0.24 SE, even if the exchange relaxed the whole rubber
  stress.
- **The SE** comes mostly from the scatter between networks, scaled to this box from a 4,032-atom reference case.
- **To reach 4 SE** would need about 700 times the atoms at three replicas.

**How to read it:** at this size the stress cannot show the relaxation; the topology can. Measure the exchange
through its topological relaxation and rate (§13.12) instead, or build a much larger network for the stress.

### Options and alternatives

- **The rate instead of the stress:** §13.12 gives partner changes per bond against temperature, resolvable at this
  size.
- **An independent modulus:** a measured rubbery modulus in **Reference values** (with its source) is compared with
  the exchange-off plateau.
- **Real time from simulated time:** with τ_ref, T_ref and Ea in **Reference values**, the analysis maps the
  simulated relaxation to experimental time by Arrhenius, with its caveats.
- **The exchange probability** (**prob**) sets how fast the simulated exchange runs; it is an acceleration, so the
  simulated time scale is not the experiment's.

## 13.12 Exchange rate against temperature

### Introduction

How fast a vitrimer's bonds exchange, and how that rate changes with temperature, decides at what temperature it
can be reshaped or repaired and where its viscosity follows an Arrhenius law (its topology freezing temperature).
This protocol measures the simulated exchange rate directly from the network's topology at several temperatures.

### The theory

- **The rate:** the dynamic bonds are written out every 10 ps; a partner change is a bond whose atom has a new
  partner. The rate is partner changes per bond per ns.
- **Arrhenius:** ln k = ln A − Ea/RT, fitted over the temperatures.
- **What the Ea means:** the exchange runs with a fixed probability per encounter at every temperature, so the
  temperature dependence comes from how often reactive pairs meet, not from the chemistry's barrier. The rate is an
  accelerated simulation rate and the Ea that of the encounters (§6.7). QM barriers (`molforge
  barriers-export`, §6.7) are the groundwork for tying the probability to the chemistry; they cover silyl ether,
  siloxane and dioxaborolane exchange so far, not disulfides.
- **Conservation:** every run is checked for the same atoms, types, bond count and net charge, so the exchange does
  not create or destroy crosslinks.

### What this example does

The vitrimer of §13.8 at 500, 550, 600 and 650 K, each held 2 ns with exchange on, one job per temperature and
replica. The example goes as far as the smoke test.

### How to do it

**In the window:** **Property protocol** › **Exchange rate against temperature**, keep **T_low** 500 K, **T_high**
650 K, **T_step** 50 K, **hold_ns** 2. **Run Smoke Test**, **Export Bundles**.

**On the command line:**

```
molforge property export vitrimer exchange_rate --cluster mycluster --account hpc_alloc_A
molforge conservation vitrimer/results/JOB_ID          # after a job is back
```

### What came out

Four jobs, *T500* to *T650*; the smoke test ran each in 4 to 5 s. The preflight had the same ✓ for the charges and
the exchange as §13.11, the same ✕ for the replica networks, and offered the speed pilot first (6.1 SUs). It asks for
no Tg: the temperatures are the ones you set.

### Options and alternatives

- **Network conservation** for any run: **Analyze › Network Conservation Report**, or `molforge conservation
  DIRECTORY`.
- **A wider range** gives a better Ea; stay above Tg so the network can move.
- **Longer holds** for the lowest temperatures, where few exchanges happen in 2 ns.

## 13.13 Welding two vitrimer slabs

### Introduction

Vitrimers can be welded: two pieces pressed together above their exchange temperature bond across the interface
because exchanged bonds bridge it. Welding and self-healing are among the main reasons to use a vitrimer. This
protocol tests whether two separately cured slabs bond across their interfaces with exchange on, against the same
stack with exchange off.

### The theory

- **Closing the gaps:** pressure along z only brings the slabs into contact.
- **The hold:** at temperature T for 5 ns. With exchange on, bonds can form across the interface; with exchange off,
  none can, and only chains interdiffuse.
- **What is measured:** crossing bonds per nm² of interface; each slab's density profile along z, giving the
  interdiffusion width and overlap; then a **pull** along z to a strain of 1.5, giving the peak stress and the work
  of separation, and where it broke (at an interface or inside a slab).
- **The comparison:** exchange on against off, paired by replica stack, each quantity by the three-outcome rule
  (better, no different, or worse beyond 2 SE). The first check is that no bond crosses with exchange off.

### What this example does

The weld stack of §13.8 (3,200 atoms), two jobs per replica, *off* and *on*. The example goes as far as the smoke
test and the pilot.

### How to do it

**In the window** (the weld-stack project of §13.8 open): **Property protocol** › **Welding of two slabs**. **Replica
networks** builds two more stacks (each replica is a stack of its own), here or as cure bundles. **Run Smoke Test**,
**Export Bundles**.

**On the command line:**

```
molforge property export vitrimer_weld weld --cluster mycluster --account hpc_alloc_A
```

### What came out

The smoke test ran *off* in 23 s and *on* in 25 s, and the pilot, at about 3,200 atoms, came to 6.1 SUs.

### Options and alternatives

- **Hold temperature and time:** higher T and longer holds give more crossing bonds.
- **Pull rate:** **pull_rate** (1/ns) is fast by experiment's standards; the peak stress grows with rate, so compare
  on and off at the same rate.
- **Symmetric slabs:** raise the cure's **Longest cure** so both slabs reach the same conversion (§13.8).

## 13.14 Citing what you used

### Introduction

A simulation paper cites the force field, the charge method, the programs that built and ran the system, and their
own required papers. MolForge records each of these as it is used, so it can write the bibliography for a project.

### What this example does

Writes a BibTeX file for the epoxy network of §13.7: its force field and charges, the programs that built, packed
and cured it, and LAMMPS and ORCA.

### How to do it

**In the window:** **File › Export Citations…**, choose where to save it (the project folder by default). A window
lists the entries, one line each, with what each was used for.

**On the command line:**

```
molforge cite egdge_hmda
```

### What came out

`egdge_hmda/citations.bib`, 24 entries, from three sources:

| Where they come from | Entries |
|---|---|
| the project's records: force field, charges, packing, cure | GAFF (Wang 2004), antechamber (Wang 2006), AmberTools (Case 2023), RESP (Bayly 1993), xtb and GFN2-xTB (Bannwarth 2020, 2019), ORCA (Neese 2022), Packmol (Martínez 2009), fix bond/react and REACTER (Gissinger 2017, 2020), LAMMPS (Thompson 2022), LAMMPS's type labels (Gissinger 2024) |
| LAMMPS's own list, in the cure's `log.lammps` | the GPU package's six papers (Brown 2011, 2012, 2013; Nguyen 2015, 2017; Nikolskiy 2019) and REACTER's 2024 paper |
| ORCA's own `.bibtex` files, one beside each QM output | five more ORCA papers |

Each entry says what it was used for, and entries from MolForge's own list are checked against their DOI records:

```
% used for: RESP charges (structures/network.cjson)
% used for: RESP charges (system/system.cjson)
@article{Bayly1993,
  author = {Bayly, Christopher I. and Cieplak, Piotr and Cornell, Wendy and Kollman, Peter A.},
  title = {{A well-behaved electrostatic potential based method using charge restraints for deriving atomic
           charges: the RESP model}},
  …
```

The reaction's own literature, which the recipe records as text, is listed at the top of the file as a comment. A
citation MolForge has only as text, with no DOI record to check, is never turned into an entry.

### How to use it

Copy the file next to your paper's `.tex`, add `\bibliography{citations}`, and cite the keys. Drop what your paper
does not need; the comments say which step each entry belongs to. LAMMPS lists the GPU package's papers because the
cure ran with it; a run without the GPU package would not list them.

### Options and alternatives

- **Per job:** every job folder and job bundle has its own `citations.bib`. A QM bundle's names ORCA and the method
  it runs. After **Import Results**, the copy in `results/<job id>/` adds what LAMMPS or ORCA wrote in their output.
- **Potentials:** an imported potential (MACE, UMA, ReaxFF) is cited with the reference you gave when importing it.

## 13.15 Network mechanics: tensile test, elastic constants, shape memory

### Introduction

Stiffness, strength and the ability to hold and recover a shape decide where a thermoset can be used: in a
composite matrix, an adhesive joint, a coating, or a shape-memory actuator. MD gives these from the network itself,
so you can compare resins, hardeners and cure levels before making them.

- **Tensile test:** Young's modulus E, Poisson's ratio ν, yield and peak stress. For structural resins, adhesives,
  thermoplastics and their composites.
- **Elastic constants:** the full 6 × 6 stiffness matrix C_ij, and from it the bulk and shear moduli. For crystals,
  oriented or anisotropic materials, and to check an amorphous network is isotropic.
- **Shape-memory cycle:** shape fixity R_f and recovery R_r. For shape-memory polymers and vitrimers, comparing
  exchange on with off.

### The theory

**Tensile test.** The box is stretched along x at a constant engineering strain rate while the sides are held at
1 atm, so they can contract. E is the slope of σ_xx against ε_x over [0, **fit_strain**]. ν = −d ln(1 + ε_lateral) /
d ln(1 + ε_x), averaged over y and z. The yield is the first maximum of the smoothed stress; the peak the largest.
MD strain rates are about 10⁸–10⁹ s⁻¹, against 10⁻³ s⁻¹ in a test machine, so MD moduli and yield stresses are
higher than measured ones. Every result states its rate.

**Elastic constants.** Each of the six strain components is applied as +ε and −ε (12 boxes), each box is held at
temperature, and its stress is averaged: C_ij = [σ_i(+ε_j) − σ_i(−ε_j)] / 2ε. The bulk modulus K and shear modulus G
come as Voigt (uniform strain), Reuss (uniform stress) and Hill (their mean) averages; E and ν follow from the Hill
values. The signal is small (a strain of 0.01 in a glass changes the stress by tens of MPa) against thermal stress
fluctuations of similar size, so the averaging time decides whether the constants are resolved. Three checks guard
the result: **mechanical stability** (C positive definite), **symmetry** (C_ij against C_ji), and for an amorphous
network an **isotropy null test**: the 12 constants an isotropic material cannot have are pure noise, so their
scatter measures the real uncertainty.

**Shape-memory cycle.** The network is deformed above Tg (to strain ε_m), held, cooled under load below Tg,
unloaded (keeping ε_u), and reheated (recovering to ε_p). Fixity R_f = ε_u / ε_m says how well the temporary shape
is held; recovery R_r = (ε_m − ε_p) / ε_m how much of the original shape returns (Lendlein and Kelch 2002). In a
vitrimer, exchange during the hot hold relaxes stress, raising fixity and lowering recovery.

### What this example does

Each protocol on one network, with lengths kept short, run here in a copy of the example project
(`MOLFORGE_ISOLATED=1`). The short runs show what the checks say when a run is too short or too small:
- **Tensile:** the EGDGE–HMDA network of §13.7 (1,520 atoms) at 300 K. 10 ps of heating and 50 ps of NPT, then a
  pull along x at 1 /ns (10⁹ s⁻¹) to a strain of 0.10. 12 min 43 s on 4 threads.
- **Elastic constants:** the same network at ± 0.01 strain, 5 ps NVT and 20 ps of stress averaging per box (the
  defaults are 20 and 100 ps). 27 min 13 s.
- **Shape memory:** the disulfide vitrimer of §13.8 (1,600 atoms), as far as the smoke test and the feasibility
  check.

### How to do it

**In the window:** **Property protocol** › **Tensile test**, **Elastic constants** or **Shape-memory cycle**, set
the lengths, then **Run Locally** (or **Export Bundles**). For the shape-memory cycle, MolForge first prepares the
recipe's exchange templates.

**On the command line:**

```
molforge property run egdge_hmda tensile --set rate=1.0 --set strain_max=0.10
molforge property run egdge_hmda elastic_constants --set avg_ps=20
molforge property check vitrimer shape_memory --pilot
```

### What came out

#### Tensile test

```
starting stress: warning (the box was not stress-free when the test started (-64 ± 8 MPa): the modulus fitted
  from 0 is biased; equilibrate longer, or start the fit later (fit_start, a re-analysis))
lateral response: warning (the sides lag the extension at this rate: ν 0.19 early against 0.74 just after; lower
  the rate, or fit ν over a later range (poisson_start, a re-analysis))
replicas: reported (one network: the SEs are the fits' own, a lower bound (no scatter between networks))
Young's modulus E: 6.827 ± 0.971 GPa
Poisson's ratio ν: 0.1935
yield stress: 116.7 MPa
yield strain: 0.0375
peak stress: 189.6 MPa
```

Both warnings matter: 50 ps of NPT did not leave the box stress-free, and at 10⁹ s⁻¹ the sides start contracting
only after about 2 % strain. **Re-analyse Group** with the fits moved later (**fit start** 0.01, **fit strain**
0.04, **Poisson start** 0.02, **Poisson strain** 0.05) gave E = 4.89 ± 0.53 GPa and ν = 0.43, saved as re-analysis
1. The card shows the spread: E from 4.89 to 6.83 GPa across the two versions.

**How to read it:** the fit range changed E by 40 %, so the first result was not robust. For a result you report,
use the default rate (0.2 /ns), a longer equilibration, and three networks. Epoxies measure about 2.5–3.5 GPa; an MD
modulus at 10⁸–10⁹ s⁻¹ is expected to be higher.

#### Elastic constants

```
mechanical stability: fail (a replica's C has a negative eigenvalue: the box was not at equilibrium, or the strain
  is too large)
symmetry: warning (largest |C_ij − C_ji| 3.93 GPa (C12/C21) is 5.1 SE, the largest of 15 pairs (noise alone stays
  under 3 SE): more than noise; check the equilibration or the strain)
isotropy null test: warning (the 12 constants an isotropic network does not have scatter by 0.781 GPa, 2.2 times
  their block SE: the block SEs are too small (slow stress fluctuations, or a network anisotropic at this size);
  take 0.78 GPa as the uncertainty of each constant. …)
C11: 7.853 ± 0.492 GPa
C44: 1.8 ± 0.23 GPa
C55: -0.3471 ± 0.321 GPa
shear modulus G (Hill): -0.1692 GPa
```

**How to read it:** this run is not resolved, and the report says so before any modulus. A shear strain of 0.01
changes the stress by about 15 MPa, while the strained boxes' stresses differ by tens of MPa where they should not
differ at all. A 20 ps block error does not see this; the null test does, putting the real uncertainty at 0.78 GPa
per constant.

#### Shape-memory cycle

```
✓ Charges: RESP HF/6-31G* (ORCA + AmberTools resp)
✓ Exchange: the recipe's exchange reactions run in the exchange holds; 1 of 1 templates have a site now
✕ Temperature: a shape-memory cycle needs the system's Tg: run the Tg scan first, or enter a value with its source
✕ Replica networks: 1 of 3 ready; build the others here or as cure bundles
✓ Smoke test: off passed (3 s, LAMMPS 29 Aug 2024 - Update 3); on passed (3 s, LAMMPS 29 Aug 2024 - Update 3)
```

The smoke test ran the whole cycle (deform, hold, cool under load, unload, reheat, recover) for both jobs, the *on*
job with the disulfide exchange. Before an export, the cycle needs this network's Tg (T_high at least Tg + 50 K,
T_low at most Tg − 50 K) and two more networks.

The feasibility check (8 min 22 s for its noise pilot) gives the smallest difference resolvable between exchange on
and off from thermal noise alone: 0.0065 in R_f and 0.0041 in R_r, for three networks. That is a lower bound: the
scatter between networks is not known until a shape-memory group exists (§13.11 shows how much larger it can be).

### Options and alternatives

- **Tensile:** lower **rate** for a modulus closer to experiment (two or three rates show the trend); a longer NPT
  before the pull removes the starting stress; **fit_start**, **fit_strain**, **poisson_start** and
  **poisson_strain** move the fits on the same data, as a re-analysis.
- **Elastic constants:** the default 100 ps averaging, a larger box or more networks resolve them; **minimise** = 1
  gives 0 K constants from minimised boxes (no thermal noise, labelled "0 K, minimised"), useful for crystals.
- **Isotropic moduli from the tensile test** are usually easier to resolve in an amorphous network than the full C.
- **Shape memory:** set T_high and T_low around the network's Tg; run exchange on and off to see what the exchange
  does to fixity and recovery.

## 13.16 Interfaces: an epoxy cured against silica

### Introduction

In a fibre composite, load passes from the matrix into the fibres through their interface. Its adhesion and shear
strength decide whether a composite fails by fibre breakage (strong interface) or by fibre pull-out and debonding
(weak interface). MD can compare surface treatments, resins and cure levels at the interface before they are made.

Systems you can study this way: epoxies and other thermosets cured against silica (glass fibres), cellulose
(§13.20), graphite (carbon fibres, §13.21), or any IFF mineral or oxide surface; thermoplastics packed against a
surface.

### The theory

**Work of adhesion (W_int).** The interaction energy between the surface and the matrix, per area of contact:
W_int = −⟨U_surface–matrix⟩ / 2A (the sandwich has two faces). It is a potential energy, not the thermodynamic work
of adhesion: it has no entropy, and the surfaces do not relax as they would after separating. It ranks surfaces and
resins well.

**Interfacial shear strength (IFSS).** The matrix is pulled over the surface by a spring whose end moves at velocity
v; the shear stress τ = F / 2A is recorded against how far the matrix has moved. The IFSS is the first maximum of τ
(the matrix starts to slide); the sliding stress is the mean after it. The spring must be stiff enough that the
matrix follows it: a soft spring stores the displacement instead of passing it on. MolForge also checks where the
slide happened: if the matrix atoms near the face moved with the surface, the failure was inside the matrix
(cohesive), and the IFSS is a lower bound.

**Rate.** MD sliding at 1–10 m/s is many orders of magnitude faster than a fibre pull-out test (μm/s), so MD IFSS
values are higher than measured ones. Compare systems at the same velocity and spring.

**Curing in place.** The network is packed and cured against the surface, so its structure near the face is the
cured one, not a network placed next to the surface afterwards.

### What this example does

- **The box:** 80 EGDGE and 40 HMDA (the molecules of §13.7, reused) packed at 1.0 g/cm³ against
  `silica_Q3_4_7OH_0pct_ion` (2,184 atoms, 112 silanols on its two faces, 4.82 SiOH per nm²), cured at 500 K to a
  conversion of 0.90: 5,224 atoms in 33.37 × 34.84 × 58.47 Å, AMBER-IFF silica, a 12 Å cutoff and PPPM 1e-5 (IFF's
  validated settings for the silica).
- **Work of adhesion:** 10 ps heating, 100 ps NPT (z only), 50 ps of box averaging, then 200 ps of NVT recording the
  silica–matrix energy (the default is 500 ps).
- **IFSS:** the same equilibration, then the matrix pulled 10 Å along x at 1 atm normal pressure (the default is
  20 Å), at 10 and 1 m/s, with two spring stiffnesses; then three networks at one setting.
- All run here on 8 threads, in an isolated copy of the project.

### How to do it

**In the window:**
1. Open the silica model (§13.6), then **New Network…** with **Cure against the surface** to pack and cure the
   network in place (§6.1).
2. **Property protocol** › **Work of adhesion (surface–matrix interaction energy)** or **Interfacial shear strength
   (spring-driven sliding)**.
3. **Replica networks** › **Build Here** for more networks, cured against the same surface with their own seeds.
4. **Run Smoke Test**, then **Run Locally** or **Export Bundles**.

**On the command line:**

```
molforge property check ifss_silica interfacial_shear --replicas 1 --pilot --set v=10 --set slide_A=10
molforge property check ifss_silica adhesion --replicas 1 --set avg_ps=200
molforge property run ifss_silica adhesion --replicas 1 --set avg_ps=200
molforge property run ifss_silica interfacial_shear --replicas 3 --set v=10 --set slide_A=10
```

### What came out

![The epoxy network cured against the silica, seen from the side: 5224 atoms](img/ex-11-epoxy-on-silica.png)

*The network between the silica's two faces (the slab is cut by the periodic boundary, so it appears at the top and the bottom): 5224 atoms.*

**The cure:** 274 ps of bond/react, 67 min here; 79 first and 65 second amine reactions; the topology check passed
and the net charge is 0.

**The feasibility check** ran a 100 ps noise pilot (24 min). Its verdict for both protocols was *info*, "the SE is
not known yet": the pilot gives the thermal noise, but the scatter between networks needs a first group.

#### Work of adhesion (74 min)

```
W_int (interaction energy per area): 183.2 ± 0.6 mJ/m²
what it is: reported (potential-energy interaction, not the thermodynamic work of adhesion (no entropy, no surface
  relaxation after separation))
replicas: reported (one network: the SE is the run's own block error, a lower bound)
surface: reported (4.82 SiOH per nm²)
```

![The work-of-adhesion result in Analyze: the interaction energy per area against time](img/ex-12-adhesion.png)

*The Property card gives W_int 183.2 ± 0.571 mJ/m² and its labels; the curve is −U/2A over the 200 ps recorded, of which the first 100 ps are left out of the mean (**skip ps**).*

#### Interfacial shear strength: the spring stiffness

| Slide | Spring k (kcal/mol/Å²) | Time here | IFSS | Peak | Sliding stress | Δx reached | σ_zz |
|---|---|---|---|---|---|---|---|
| 10 m/s | 10 | 42 min | none found | 240 MPa, still rising | 195 ± 15 MPa | 1.4 Å | +0.2 ± 0.9 MPa |
| 1 m/s | 10 | 7 h 1 min | none found | 201 MPa, still rising | 179 ± 8 MPa | 3.1 Å | −0.1 ± 0.3 MPa |
| 10 m/s | 100 (default) | 55 min | **247.5 MPa** at 2.25 Å | 247.5 MPa | 161 ± 11 MPa | 9.2 Å | −0.3 ± 0.7 MPa |
| 1 m/s | 100 (default) | 6 h 27 min | **189.9 MPa** at 2.75 Å | 189.9 MPa | 113 ± 3 MPa | 9.6 Å | −0.1 ± 0.3 MPa |

Δx is how far the matrix moved over the silica, of the spring's 10 Å. All four slid at the silica face: the matrix
within 5 Å of the faces did not move with the silica (0.16 and 0.17 of the way, in the stiff-spring slides).

With k = 10 the matrix moved only 1.4 and 3.1 Å: the soft spring stored the displacement, and the stress was still
rising when the slide ended. The card says so:

```
IFSS: warning (no first stress maximum within the slide (the stress only rises: slide further, or the spring is
  too soft for this distance))
```

With k = 100 the matrix followed the spring. At 10 m/s the stress rose to 247.5 MPa, fell to 135–165 MPa, and rose
again: stick-slip. At 1 m/s it peaked at 189.9 MPa, fell to 84 MPa, then varied between about 90 and 165 MPa. The
card of the 10 m/s slide:

```
IFSS (first stress maximum): 247.5 MPa
sliding stress (after the peak): 160.6 ± 11.2 MPa
rate: reported (10 m/s with a 100 kcal/mol/Å² spring: MD sliding is many orders faster than a fibre test, so the
  IFSS is higher than a measured one)
surface: reported (4.82 SiOH per nm²; untreated surface; silane-treated fibres would bind more strongly)
```

#### Interfacial shear strength: three networks

Two more networks with their own packing and cure seeds (1235 and 1236), cured against the same silica (**Build Here**, 70 and 68
min; both stopped at the 300 ps cure limit). Then the 10 m/s, k = 100 slide on all three as one group (2 h 58 min):

| Network | Conversion | IFSS (first maximum) | Peak | Sliding stress | Δx reached | Matrix at the faces moved |
|---|---|---|---|---|---|---|
| 1 | 0.900 | 231.9 MPa at 1.25 Å | 240.3 MPa | 147 ± 22 MPa | 9.1 Å | 0.16 of the way |
| 2 | 0.881 | 244.2 MPa at 2.75 Å | 244.2 MPa | 136 ± 10 MPa | 9.3 Å | 0.25 |
| 3 | 0.875 | 252.7 MPa at 2.75 Å | 252.7 MPa | 150 ± 7 MPa | 9.3 Å | 0.23 |

```
IFSS (first stress maximum): 242.9 ± 6.1 MPa
peak shear stress: 245.7 ± 3.7 MPa
sliding stress (after the peak): 144.6 ± 4.4 MPa
where it slid: reported (at the silica face in 3 of 3 networks)
normal stress: reported (σ_zz during the slide -0.4 ± 0.8 MPa, -0.2 ± 0.7 MPa, +0.1 ± 1.0 MPa (held at 1 atm))
```

![The three-network IFSS in Analyze: the shear stress against displacement of network 1](img/ex-13-ifss-three.png)

*The card: 242.9 ± 6.06 MPa over the three networks. The curve is network 1's slide, its first maximum marked (232 MPa at 1.25 Å, the table's 231.9 MPa); open another replica's folder to see its own.*

**How to read it:**
- **Use three networks.** The group's SE (6.1 MPa, 2.5 %) covers both the scatter between networks and the
  run-to-run scatter of one network: network 1 here and the single slide above had identical inputs, yet gave
  231.9 and 247.5 MPa. Multi-threaded LAMMPS does not add forces in the same order every run, and MD amplifies the
  difference, so two runs are two samples.
- **Slower is weaker:** ten times slower, the IFSS fell by a quarter and the sliding stress by 30 %. A fibre test is
  many orders slower still. Compare systems at one velocity and spring.
- **The peak's significance:** a check asks whether each first maximum stands at least twice its slide's stress
  noise above the sliding stress. Networks 2 and 3 pass; network 1's does not (231.9 over a sliding 147.5 MPa, with a
  noise of 58.4 MPa), and the report carries the warning.
- **Network 1's first maximum** (231.9 MPa at 1.25 Å) came before its peak (240.3 MPa): a small slip, then more
  stress. The IFSS is the first maximum (§7.8), so it is the lowest of the three.
- **Conversion:** networks 2 and 3 stopped at 0.88, below network 1's 0.90. With one slide per network this example
  cannot separate conversion from run-to-run noise.
- **"Inconsistent image flags"** in the log when LAMMPS reads the cured box is harmless here: bonds use the nearest
  image, and the spring uses the continuous, unwrapped centres of mass.

### Options and alternatives

- **The spring:** keep the default 100 kcal/mol/Å²; if the card says the stress only rises, slide further
  (**slide_A**) or stiffen the spring (**k**).
- **Velocity:** run two or three velocities to see the trend; report the velocity with the IFSS.
- **Surface chemistry:** compare silica at different silanol densities or ionisation, cellulose (§13.20), or
  graphite (§13.21) with the same resin.
- **A pull test for adhesion:** the adhesion protocol's opt-in **pull** (1) adds a pull along z after the hold,
  for the work of separation; like any MD pull it depends on **pull_rate**.
- **A longer averaging window** for W_int (the default 500 ps) and three networks for its scatter.

## 13.17 Cohesive energy density and thermal expansion

### Introduction

**Cohesive energy density (CED)** is the energy needed to pull a liquid's molecules apart into the gas, per volume.
Its square root, the Hildebrand solubility parameter δ, ranks how well liquids and polymers mix: materials with
similar δ tend to dissolve each other. It is used to pick solvents and plasticisers, to estimate compatibility in
blends (§13.25 builds on it for χ), and to check a force field's intermolecular energy against ΔHvap.

**The thermal expansion coefficient** α says how much a material grows per kelvin. A mismatch in α between a resin
and a fibre, a substrate or a mould sets up stress on cooling, so it matters for composites, coatings, adhesives,
encapsulants and electronic packaging.

Systems you can study this way: CED for liquids, solvents, monomers and uncured mixtures (molecules that can be
separated into a gas); α for any amorphous solid or liquid, including cured networks, below and above Tg.

### The theory

**CED.** For each species, the mean potential energy of one isolated molecule in the gas, ⟨E_gas⟩, is taken from a
separate gas-phase run. Then

  CED = (Σ_i N_i ⟨E_gas,i⟩ − ⟨E_liquid⟩) / ⟨V_liquid⟩,  δ = √CED.

The gas molecule keeps the liquid's fixed charges, so the CED carries the force field's missing polarisation, as
ΔHvap does. MolForge labels it "raw (no polarisation correction)". CED is defined only where the molecules can be
separated, so it is offered for liquids and uncured mixtures, not for networks.

**Thermal expansion.** α_V = d ln V / dT. MolForge gives it two ways:
- **From a Tg scan:** the slopes of the two lines of the specific volume against T, each fitted over steps at least
  20 K from Tg. This is a cooling-scan value at the scan's rate, not an equilibrium one.
- **At equilibrium:** NPT at several temperatures below Tg, each settled then sampled, and ln V fitted against T,
  weighted by each volume's block error. A **linearity** check (χ²/dof) and a **settling** check (the two halves of
  each window) say whether the volumes are at equilibrium.

The linear coefficient is α_L = α_V / 3 (isotropic assumption) with either barostat; the three axes' own fits are
an isotropy diagnostic only. The volume of a small glass fluctuates by σ_V = √(k_B T V κ_T); when that is
comparable with the expansion over the range, α is not resolved.

### What this example does

- **CED** of the §13.1 MMA liquid (200 molecules, 3,000 atoms) and of the §13.5 EC/DMC mixture (100 + 100, 2,200
  atoms), three replicas each. Shortened: 20 ps of NVT, the settle in 50 ps blocks between 0.1 and 0.3 ns, 0.3 ns of
  production per replica; each gas-phase run 5 ns of one molecule. Run here on 8 threads.
- **α_L of the §13.7 epoxy network** four ways: from a shortened Tg scan; from equilibrium NPT on one network, first
  at shortened lengths and then at the defaults; on three networks on the cluster; and with fourfold longer windows
  on one network.

### How to do it

**CED, in the window** (the project of §13.1 or §13.5 open):
1. **Protocol**, **Property protocol** › **Cohesive energy density (liquids and uncured mixtures)**. For MMA set
   **liquid** to `mma`; for the mixture leave it empty and set **species** to `ec:100,dmc:100`, in packing order.
2. **Gas phase** card: **Run Gas Phase Here**. Each species' molecule is taken from the packed box and run alone at
   298.15 K, one run per replica.
3. **Run Smoke Test**, then run the three replicas here or export them as bundles (Chapter 8).

**α_L at equilibrium, in the window** (the project of §13.7 open, its Tg scan imported):
1. **Protocol**, **Property protocol** › **Thermal expansion (equilibrium NPT at each temperature)**. **Tg** is
   filled in from the Tg scan (386 K here), so **T_low** and **T_high** at 0 mean 236 and 356 K.
2. **Run Smoke Test**, then run it or export it.

**On the command line (cluster):**

```
molforge property export egdge_hmda_adr31 thermal_expansion --cluster mycluster --account hpc_alloc_A --set aniso=0
molforge import-results egdge_hmda_adr31 JOB_ID          # once per bundle, after copying it back
```

### What came out

#### CED of MMA and of EC/DMC

| System | Atoms | CED (raw) | δ (raw) | Per replica, J/cm³ | Time here |
|---|---|---|---|---|---|
| MMA, 200 molecules | 3,000 | 372 ± 1 J/cm³ | 19.29 ± 0.03 MPa^½ | 370.1, 374.5, 371.4 | 3 h 29 min (gas phase 99 s) |
| EC/DMC, 100 + 100 | 2,200 | 685 ± 2 J/cm³ | 26.18 ± 0.03 MPa^½ | 686.2, 682.1, 687.6 | 2 h 11 min (gas phase 80 s) |

![The MMA CED result in Analyze: the Property card](img/ex-02-mma-ced.png)

*CED (raw) 372 ± 1.29 J/cm³ and δ 19.29 MPa^½, labelled raw. The CED has no curve of its own, so the **Plot** tab stays in front with the run's density.*

![The EC/DMC CED result in Analyze, with the run's density](img/ex-03-ec-dmc-ced.png)

*685.3 ± 1.65 J/cm³. The plot is the density of this replica: the warm-up at the packing density (1.0 g/cm³), then NPT settling near 1.17 g/cm³.*

**How to read it:**
- **The SE** is the scatter of three independent liquids (1.3 and 1.7 J/cm³, below 0.3 %). The gas phase adds
  almost nothing: each molecule's ⟨E_pot⟩ is known to 0.03–0.05 kcal/mol.
- **No measured value** was in these projects' `references.json`, so neither result is compared with anything. Add
  `cohesive_energy_density` with its source to have the report compare.

#### α_L from the Tg scan

A shortened Tg scan of the §13.7 network (one network, 600 → 250 K in 25 K steps of 100 ps, so 250 K/ns; 1 h 21 min
here) gave Tg 386 K (bilinear and hyperbola). The same scan reports each line's expansion:

```
α_L glass (α_V / 3, isotropic assumption): 89.3 ppm/K over 250–350 K
α_L rubber (α_V / 3, isotropic assumption): 164.3 ppm/K over 425–600 K
expansion (glass): α fitted over 250–350 K, away from Tg; a cooling-scan α at 250 K/ns, not an equilibrium one
```

There is no SE: one network gives one value.

![The Tg scan in Analyze: specific volume against temperature with the bilinear fit](img/ex-07-epoxy-tg.png)

*Tg 386.1 K where the two lines meet; the card lists both lines' α (89.28 and 164.3 ppm/K) and that they are cooling-scan values at 250 K/ns.*

#### α_L at equilibrium, shortened: what the checks catch

100 ps of settling and 200 ps of sampling at each of the 5 temperatures (the defaults are 200 + 500 ps), with
anisotropic NPT, on one network of 1,520 atoms; 3 h 56 min here (an older smoke test at full length took 1 h 43 min
of it; the smoke test now scales this stage down). Both checks warned:

```
α_V: 4.66e-05 ± 2.64e-05 1/K
α_L (α_V / 3): 15.5 ± 8.8 ppm/K
α_x, α_y, α_z (isotropy diagnostic): −194 ± 206, +549 ± 114, −568 ± 178 ppm/K
linearity: warning (χ²/dof 17.6)
isotropy: warning (the axes differ by up to 1117.7 ppm/K, more than 3 SE)
```

**How to read it:** each box length of a 1,520-atom glass wanders under an anisotropic barostat by far more than it
expands over 30 K in 200 ps, so the axes are noise at this size and the run is not a result. The mean of the three
axis fits would give −71 ± 98 ppm/K against α_V / 3 = +15.5: each axis fit is weighted by its own SEs, so with
scattered points the three need not add up to α_V. That is why α_L is taken from α_V.

#### α_L at equilibrium, default lengths, one network

200 ps of settling and 500 ps sampled at each temperature, with **aniso** 0 (isotropic NPT): 4 h 26 min here, the
smoke test 7 s of it.

| T (K) | 236.2 | 266.2 | 296.0 | 326.0 | 356.0 |
|---|---|---|---|---|---|
| V (Å³), mean ± block SE | 13,820 ± 28 | 13,821 ± 21 | 13,875 ± 23 | 13,956 ± 37 | 13,976 ± 18 |

```
α_V: 1.091e-04 ± 1.69e-05 1/K
α_L (α_V / 3): 36.4 ± 5.6 ppm/K
route: equilibrium NPT at 5 temperatures, 236–356 K, heating; 200 ps then 500 ps sampled at each; Tg 386 K
replicas: one replica: the SE is the fit's own, a lower bound (no scatter between networks)
```

![The equilibrium thermal expansion in Analyze: V/V(T_low) at five temperatures and the fitted line](img/ex-08-epoxy-alpha.png)

*α_L 36.36 ± 5.63 ppm/K from α_V; the five volumes scatter about the line by about their SEs, as the passed linearity check says.*

**How to read it:**
- **The linearity check passed** (χ²/dof 0.78): with 500 ps windows the volumes follow one straight line within
  their SEs, where the 200 ps windows did not (17.6).
- **The SE is 15 %** of α_L, from one fit on one network: a lower bound. Each volume's block SE (18–37 Å³) is about a
  third of the total change over the range (156 Å³).
- **Lower than the Tg scan's glass line** (89 ppm/K): a fast cooling scan freezes in an unrelaxed glass, so its V(T)
  is not at equilibrium. The two are different measurements, and the report says which each one is.

#### α_L at equilibrium on three networks

The same lengths on three replica networks (§13.10), on the cluster: three bundles of 8 cores, 82–86 min each (34
SUs together; 30 projected).

```
α_V: 5.46e-05 ± 4.82e-05 1/K
α_L (α_V / 3): 18.2 ± 16.1 ppm/K
per network: 11.1 ± 10.9, 48.9 ± 9.7, −5.3 ± 19.2 ppm/K
linearity: warning (ln V is not a straight line in T within its SEs in replicas 1, 2, 3 (χ²/dof 8.2, 8.2, 13.3);
  the SE is scaled by √(χ²/dof))
```

![Three-network thermal expansion in Analyze: one network's five volumes and the fitted line](img/ex-20-epoxy-alpha-three.png)

*α_L 18.21 ± 16.1 ppm/K over three networks. The five volumes of the network opened scatter about the line by far more
than their SEs, as the linearity warning on all three networks says.*

**How to read it, from the run's own files.** Each temperature's `expansion_<k>.dat` holds the volume every
picosecond. Split into quarters, the volume wanders by 100–300 Å³ within a window. That is the size of the volume
fluctuation of a 1,520-atom glass (σ_V ≈ 120 Å³ for κ_T = 2.5 × 10⁻¹⁰ Pa⁻¹, an estimate for a glassy polymer), slow
enough to survive a 500 ps average, while the expansion over the whole range is only about 165 Å³. At 236 K all three
networks also shrank through the whole window (−141, −190 and −309 Å³): still densifying after being built, which
pushes the first volume up and α down.
- **The SE from the scatter between networks is the honest one**, and here it is as large as the value. One network
  alone passed every check with 36.4 ± 5.6 ppm/K.
- **The feasibility check** uses the block errors of runs like these, scaled to the window (and the √3 of three axes
  only for an anisotropic barostat). For these three networks with 1 ns + 2 ns windows it predicts an SE of
  14.5 ppm/K. A short noise pilot alone cannot see the slow wander; it predicted 0.46 ppm/K.
- **The settling check** flags 6 of the 15 windows here, including the first temperature of two networks; the
  one-network run above has one, at 236 K.

#### Longer windows on one network

1 ns to settle and 2 ns sampled at each temperature on network 1 alone, with the rule to run the other two only if
its windows settled and its SE fell to about 7 ppm/K. One bundle of 16 cores, 3 h 33 min (57 SUs; 54 projected):

```
molforge property export egdge_hmda_adr31 thermal_expansion --cluster mycluster --account hpc_alloc_A --replicas 1 \
    --set aniso=0 --set equil_ps=1000 --set avg_ps=2000
```

```
α_L (α_V / 3): 2.4 ± 16.5 ppm/K
linearity: warning (χ²/dof > 4 in replica 1)
settling: warning (the volume moved by more than 3 SE between the halves of the window at 296, 326 and 356 K)
```

| T | Mean V | V by quarter of the window |
|---|---|---|
| 236 K | 13,770 Å³ | 13,823 → 13,772 → 13,742 → 13,745 |
| 266 K | 13,667 Å³ | 13,748 → 13,653 → 13,616 → 13,650 |
| 296 K | 13,732 Å³ | 13,651 → 13,715 → 13,785 → 13,777 |
| 326 K | 13,754 Å³ | 13,990 → 13,783 → 13,703 → 13,541 |
| 356 K | 13,820 Å³ | 13,964 → 13,828 → 13,786 → 13,701 |

**How to read it:**
- **Longer windows did not help.** At 326 K the volume fell by 450 Å³ within the window, nearly three times the
  expansion expected over the whole 120 K; at 266 K the mean is below 236 K's. The network is still rearranging on
  the time scale of the run: the volume drifts, it does not only fluctuate about a mean.
- **Run one network first.** The settling check flagged three of the five windows, so the other two networks were
  not run: 57 SUs instead of about 170.
- **The conclusion:** a 1,520-atom box of this network does not give a usable equilibrium α_L at these lengths. The
  Tg scan's glassy slope (89.3 ppm/K) is a different quantity, a cooling-scan value with no SE, and not a substitute.

### Options and alternatives

- **CED:** add the measured value to `references.json` to have it compared; for a mixture, **species** lists every
  component in packing order. Polarisable or charge-scaled models are outside this protocol; the label says the
  value is raw.
- **α from the Tg scan** is cheap and comes with every Tg; use it to compare systems scanned at the same rate.
- **α at equilibrium:** for a resolvable value, use a larger box (the network replicated, so the relative volume
  noise falls as 1/√N), longer windows (**equil_ps**, **avg_ps**), and a hold at the highest temperature before the
  run so the first point is not still settling. Run one network first, and the others only when its windows settle.
- **aniso:** 1 (the default) runs anisotropic NPT and fits the three axes as an isotropy diagnostic; 0 runs
  isotropic NPT, as above, and suits an amorphous network. α_L is α_V / 3 either way.

## 13.18 Self-diffusion and viscosity of ethanol

### Introduction

**Self-diffusion** (D) says how fast a molecule wanders through its own liquid; **shear viscosity** (η) says how
strongly the liquid resists flowing. Together they describe transport. They decide how fast reactants meet in a
solvent, how quickly a plasticiser or a drug leaves a matrix, how fast ions carry current in a battery electrolyte
(through the Walden and Stokes–Einstein relations), and how a liquid pumps, sprays, coats or lubricates. Comparing a
force field's D and η with measured values is also one of the most sensitive checks of the force field, because
both depend on how well the molecules' interactions balance.

Systems you can study the same way:
- pure molecular liquids and solvents (alcohols, carbonates, glycols, ionic liquids);
- mixtures, where each species gets its own D (a solvent blend, a monomer and its plasticiser);
- electrolyte solvents, before the ions are added (§7.8, *Ionic conductivity*);
- oligomers and short polymer melts, for η at a chain length MD can equilibrate. Crosslinked networks are refused:
  their molecules do not flow.

This example measures both properties for ethanol at 298.15 K and compares them with experiment.

### The theory

**Self-diffusion from the mean-square displacement.** Over long times a molecule's centre of mass performs a random
walk, and its mean-square displacement grows linearly with time (Einstein):

D = lim (t→∞) ⟨|r(t) − r(0)|²⟩ / 6t

At short times the motion is ballistic (MSD ∝ t²), and in a viscous liquid the molecules are caged for a while
(MSD flatter than t). MolForge fits only the **diffusive range**, where the log–log slope of the MSD is within
**slope_tol** (0.1) of 1, and reports that range. A run that never reaches slope 1 is too short for its liquid.

**The box-size correction.** In a periodic box, a moving molecule drags its periodic images along through the
liquid's hydrodynamic flow, which slows it down. Yeh and Hummer (2004) showed that the infinite-system value is

D∞ = D(L) + ξ k_B T / (6π η L),   ξ = 2.837297 for a cubic box,

so a viscosity is needed to correct D. Here the correction is 18 % of D for a 36.6 Å box, so it is not optional.

**Viscosity from Green–Kubo.** The pressure tensor's off-diagonal (shear) components fluctuate even at equilibrium,
and how long those fluctuations remember themselves measures the viscosity:

η = V / (k_B T) ∫₀^∞ ⟨P_αβ(0) P_αβ(t)⟩ dt

MolForge averages the five independent shear components (P_xy, P_xz, P_yz, (P_xx − P_yy)/2, (P_yy − P_zz)/2). The
integral's tail is pure noise in a single run: the running integral never settles, and where you read it changes
the answer. The **time-decomposition method** (Zhang, Otani and Maginn 2015) handles this. It runs many independent
replicas, averages their running integrals, and measures how the replicas' standard deviation σ(t) grows (fitted as
A·t^b). It stops where σ(t) reaches **cut_fraction** (40 %) of the mean, then fits a double exponential to the mean
with weights 1/t^b. η is that fit's long-time limit, and its SE comes from resampling the replicas. Thirty replicas
is the method's default; fewer leave the cut too early.

### What this example does

- **System:** 500 ethanol molecules (4,500 atoms), GAFF2 with RESP charges, built as in §13.1.
- **Self-diffusion:** 3 replicas. Each settles its own density under NPT, is scaled to its mean volume, and runs a
  2 ns NVT production writing every molecule's centre of mass every 1 ps. NVT keeps the barostat out of the
  dynamics.
- **Viscosity:** 30 independent replicas, each settling its own start with its own velocities, writing the five shear components
  every 2 fs over a 2 ns NVT production.
- **Where:** on a cluster, 33 bundles on 16 cores each: 1,073 SUs (the projection was 1,242).

### How to do it

**In the window** (the ethanol project open):
1. **Protocol** › **Property protocol** › **Shear viscosity (liquids, time-decomposition method)**. Keep the
   defaults: 298.15 K, 30 replicas, 2 ns production.
2. **Run Smoke Test**, then choose the **cluster**, **partition**, **LAMMPS** and **allocation**, read the cost and
   **Export Bundles** (or **Submit to Cluster**). Without measured speeds for this size, export the speed pilot
   first (Chapter 8).
3. Repeat with **Self-diffusion (liquids)**: 3 replicas.
4. When the jobs are done, **Fetch Results** on the Jobs page. Each group is analysed on import.
5. Import viscosity first, or re-analyse the self-diffusion group after it (**Re-analyse Group**): D∞ uses this
   project's newest viscosity group at the same temperature.

**On the command line:**

```
molforge slice ethanol_transport --smiles CCO --name ethanol --count 500 --run
molforge property export ethanol_transport viscosity --cluster mycluster --account hpc_alloc_A
molforge property export ethanol_transport self_diffusion --cluster mycluster --account hpc_alloc_A
molforge fetch ethanol_transport                     # brings back and imports every finished bundle
molforge property analyse ethanol_transport GROUP_ID # the D group again, once the viscosity group exists
```

### What came out

Every replica settled at 0.779 g/cm³ on average (measured: 0.785).

**Shear viscosity** (30 replicas):

```
η (time-decomposition): 0.949 ± 0.020 mPa·s
η (Green–Kubo at 20 ps, mean of the runs): 0.920 ± 0.015 mPa·s
fit: A·α·τ₁(1 − e^(−t/τ₁)) + A(1 − α)τ₂(1 − e^(−t/τ₂)), α 0.969, τ₁ 0.047 ps, τ₂ 4.6 ps; σ(t) ∝ t^0.60
cut: σ(t) stayed below 40 % of the mean up to 100 ps (warning): the fit uses the whole kept integral
```

The single runs' Green–Kubo values spread from 0.59 to 1.46 mPa·s. No one run says much, which is why the method
uses thirty.

![The ethanol viscosity in Analyze: one replica's running Green-Kubo integral](img/ex-14-ethanol-viscosity.png)

*η 0.9487 ± 0.0203 mPa·s over 30 replicas, and the cut's warning. The curve is the running integral of the replica opened, one of the thirty that the fit averages.*

**Self-diffusion** (3 replicas):

```
D C2H6O (in the simulated box): 1.010 ± 0.018 × 10⁻⁹ m²/s
D∞ C2H6O (Yeh–Hummer): 1.188 ± 0.019 × 10⁻⁹ m²/s
box size: corrected, + 0.178 for L = 36.6 Å with η = 0.949 mPa·s (this project's viscosity group, 30 replicas)
diffusive range: from 72–93 ps to 1,000 ps in the three runs (log–log slope within 0.1 of 1)
```

![The ethanol self-diffusion in Analyze: one replica's MSD with the fitted diffusive range](img/ex-15-ethanol-diffusion.png)

*D∞ 1.188 ± 0.0186 × 10⁻⁹ m²/s with the Yeh–Hummer correction from this project's viscosity group. The dashed line is the diffusive range of the replica opened.*

**Against experiment:**

| | MolForge | Measured, 298 K | Difference |
|---|---|---|---|
| η (mPa·s) | 0.949 ± 0.020 | 1.082 (González et al. 2004), 1.084 (Chen and Tu 2005) | −12 % |
| D∞ (10⁻⁹ m²/s) | 1.188 ± 0.019 | 1.086 (Hurle et al. 1985), 1.069 (Bellaire et al. 2020) | +9 to +11 % |

**How to read it:**
- **The two errors agree:** GAFF2/RESP ethanol flows about 10 % too easily, so η is low and D is high by similar
  amounts (Stokes–Einstein: D ∝ 1/η). That is the force field, not the method.
- **The box correction matters:** +0.18 × 10⁻⁹ m²/s, ten times D's SE. Always compare D∞, not the box's D, with
  experiment.
- **The cut was not reached within 100 ps:** the replicas' scatter grew as t^0.60 but stayed below 40 % of the mean,
  so the fit used the whole kept integral. A longer **t_max_ps** re-analyses the same files and shows whether η
  moves; no new runs are needed.
- **Time decomposition and plain Green–Kubo agree within 3 %** (1.5 combined SEs) for a liquid this fluid. For a
  viscous liquid the plain value depends much more on where it is read.

### Options and alternatives

- **Fewer replicas for viscosity** save SUs but cut the integral earlier and widen the SE. The feasibility check in
  the preflight says whether the count you chose resolves η.
- **A more viscous liquid** (a glycol, an ionic liquid, an oligomer) needs a longer **prod_ns** and **t_max_ps**:
  its stress correlation decays over nanoseconds, not picoseconds. Check that the MSD reaches the diffusive range;
  if it does not, lengthen the production before adding replicas.
- **The viscosity for the box correction** can also come from experiment: give **eta_mPa_s** with **eta_source** in
  the self-diffusion group's analysis settings. A measured η corrects towards the real liquid; the project's own η
  corrects consistently with the model. The report says which was used.
- **Mixtures:** each species gets its own D from the same run. The Yeh–Hummer correction uses the mixture's η.
- **Other routes, not in MolForge:** non-equilibrium viscosity (Müller-Plathe's momentum swap, or a box under
  steady shear) gives η from one long run, but at shear rates far above any experiment, so a shear-thinning
  liquid needs several rates extrapolated to zero. Einstein–Helfand gives η from the mean-square "displacement" of
  the integrated stress; it carries the same information as Green–Kubo.
- **Comparing force fields:** run the same two protocols on another charge model or force field in a second
  project. The difference in D∞ and η is a direct test of the intermolecular interactions.

## 13.19 Thermal conductivity, dielectric constant and surface tension

### Introduction

Three properties that decide how a material behaves in a device or a process:
- **Thermal conductivity κ** says how well heat flows through the material. It matters for thermal-interface
  materials, electronics encapsulants, insulation, battery electrolytes and composite matrices (heat escaping a
  cure).
- **The dielectric constant ε** says how strongly the material screens an electric field. It sets how well a solvent
  dissociates salts (electrolytes, §13.18's transport and the ionic conductivity of Chapter 7) and how a polymer
  performs as an insulator or a capacitor film.
- **Surface tension γ** is the energy to make a free surface of a liquid. It governs wetting, coating, foaming,
  spraying and the spreading of a resin over a fibre.

Systems you can study this way: κ for liquids and for solids, cured networks included; ε for liquids and uncured
mixtures of neutral molecules (not for boxes with ions); γ for liquids, solvents, monomers and uncured resins.

### The theory

**κ by reverse non-equilibrium MD (Müller-Plathe).** The box is cut into slabs along z. At regular intervals the
hottest atom in the cold slab trades velocities with the coldest atom in the hot slab, half a box away. This pumps a
known amount of heat, and the box answers with a temperature gradient. The flux is J = (dE/dt) / 2A (the heat
leaves the hot slab in both directions), and κ = J / |dT/dz|, with dT/dz the mean of the two halves' fitted slopes,
each fitted away from the swap slabs. Two checks: ΔT between the swap slabs within 5–20 K (larger is non-linear,
smaller is lost in noise), and the two halves' slopes agreeing. κ depends on the box length along z, and MD is
classical: every vibration carries its full k_B T, including C–H and O–H stretches that are frozen at room
temperature, so κ of organics comes out high.

**ε from dipole fluctuations.** With Ewald sums and conducting boundaries (Neumann 1983),
ε = 1 + (⟨M²⟩ − ⟨M⟩²) / (3 ε₀ V k_B T), where M is the box's total dipole. It converges slowly, over nanoseconds,
so MolForge compares the two halves of each run. A fixed-charge model has no electronic polarisation and lacks about
ε∞ − 1 (ε∞ ≈ n²); give a refractive index with its source to have ε + (n² − 1) reported beside it.

**γ from a liquid slab (Kirkwood–Buff).** A slab of liquid with vacuum on both sides has two surfaces, and
γ = (L_z / 2) ⟨P_zz − (P_xx + P_yy) / 2⟩. Long-range dispersion across the surface matters, so the default is
`pppm/disp`. The checks read the slab's density profile: thick enough (at least 40 Å), a flat bulk middle, the middle
at the NPT density, and a thin vapour.

### What this example does

- The §13.18 ethanol (500 molecules, 4,500 atoms, GAFF2 with RESP charges) at 298.15 K: κ, ε and γ, each three
  replicas on the cluster, 16 cores per bundle, analysed in MolForge on import.
  - **κ:** the NPT box tripled along z (109.9 Å, 20 slabs), a swap every 1,500 steps, 1 ns to reach a steady state,
    then 2 ns sampled.
  - **ε:** 5 ns of NVT at the NPT mean volume.
  - **γ:** the NPT box repeated along z until at least 45 Å thick, as much vacuum again on each side; 0.5 ns to
    settle, then 2 ns of NVT.
- κ of the §13.7 epoxy network, one replica network per replica (§13.10), each tripled along z to 4,560 atoms and
  72.0 Å. Tripling a network rejoins the bonds that cross the box edges by the nearest image
  (`replicate ... bond/periodic`). Speed pilots at 8, 16 and 32 cores (62, 118 and 174 ns/day) chose 16 cores.

### How to do it

**In the window** (the project open, its density protocol done):
1. **Protocol**, **Property protocol** › **Thermal conductivity (rNEMD; Green–Kubo for liquids)**, **Dielectric
   constant (dipole fluctuations; liquids and uncured mixtures)** or **Surface tension (liquid slab,
   Kirkwood–Buff)**, each at its defaults.
2. **Run Smoke Test**, then **Export Bundles** with your cluster profile and allocation. The export prints each
   bundle's projected SUs from the feasibility check before it writes anything.
3. Run the bundles on the cluster, copy them back, and **Import Results** on the **Jobs** page. The group's result
   opens in **Analyze › Property**.

**On the command line:**

```
molforge property export ethanol_transport thermal_conductivity --cluster mycluster --account hpc_alloc_A
molforge property export ethanol_transport dielectric_constant --cluster mycluster --account hpc_alloc_A
molforge property export ethanol_transport surface_tension --cluster mycluster --account hpc_alloc_A
molforge import-results ethanol_transport JOB_ID          # once per bundle, after copying it back
molforge property analyse ethanol_transport GROUP_ID --version 0
molforge property analyse ethanol_transport GROUP_ID --set exclude_bins=2    # a re-analysis, no new runs
```

### What came out

#### Thermal conductivity of ethanol

```
κ (rNEMD, classical): 0.2274 ± 0.0139 W/(m·K)
ΔT: passed (between the swap slabs: 16.6, 17.1, 15.1 K; within 5–20 K wanted)
symmetry: warning (the two halves' gradients differ by 25, 17, 8 %; replica 1 beyond 20 %)
box length: reported (one box length: κ's dependence on L_z is not extrapolated)
classical: labelled (every vibrational mode at its full k_B T)
```

![The ethanol thermal conductivity in Analyze: the slab temperatures and the two halves' fits](img/ex-16-ethanol-kappa.png)

*κ 0.2274 ± 0.0139 W/(m·K). The dots are the slab temperatures of the replica opened; the two dashed lines are the
fits to each half, away from the swap slabs. Leaving out two bins beside each slab instead of one (the second
version) gives 0.2255, within 1 %.*

#### Dielectric constant of ethanol

```
ε (the model's, no electronic polarisation): 15.48 ± 0.795
convergence: warning (the halves of each run differ by 9, 30, 19 % of ε − 1; replica 2 beyond 20 %: not converged)
electronic polarisation: labelled (a fixed-charge model lacks about ε∞ − 1; not corrected, no refractive index given)
```

![The ethanol dielectric constant in Analyze: the running ε of one replica](img/ex-17-ethanol-epsilon.png)

*ε 15.48 ± 0.795. The running ε of the replica opened climbs for the first nanosecond and then wanders by about one
unit: the slow part of a dipole-fluctuation estimate, and why the convergence check compares each run's halves.*

To add the electronic part, give **n_refractive** and **n_source** in **Analysis settings** and **Re-analyse Group**.
The report then gives ε + (n² − 1) as well, labelled, beside the model's ε.

#### Surface tension of ethanol

```
γ: 23.28 ± 0.433 mN/m
thickness: passed (75, 75, 74 Å; at least 40 Å wanted)
bulk middle: passed (the middle half's density varies by 0.4, 0.5, 0.7 %)
against NPT: passed (the middle against the NPT density: −1.1, −1.3, −1.2 %; within 2 % wanted)
vapour: passed (0.05, 0.04, 0.02 % of the bulk density)
interfaces: reported (10–90 widths 5.7 to 6.1 Å)
```

![The ethanol surface tension in Analyze: the slab's density profile](img/ex-18-ethanol-gamma.png)

*γ 23.28 ± 0.433 mN/m. The density profile is flat in the middle (0.770 g/cm³) and near zero outside: a liquid slab
with a clean vapour on each side, as the four passed checks say.*

#### Thermal conductivity of the epoxy network

```
κ (rNEMD, classical): 0.2604 ± 0.0069 W/(m·K)
per replica: 0.258, 0.273, 0.250 W/(m·K)
ΔT: passed (17.5, 17.9, 17.7 K)
symmetry: warning (the halves differ by 12, 1, 25 %; replica 3 beyond 20 %)
with exclude_bins = 2: 0.277 ± 0.005 W/(m·K)
```

![The epoxy thermal conductivity in Analyze: the slab temperatures and the two halves' fits](img/ex-19-epoxy-kappa.png)

*κ 0.2604 ± 0.0069 W/(m·K) over three networks. The profile bends near the swap slabs, which is why leaving out two
bins instead of one moves κ by 6 % here, against under 1 % for ethanol.*

The three runs took 2 h 8 min to 2 h 22 min of LAMMPS each, about 108 SUs together (122 projected).

#### Against experiment

With measured values in the project's `system/references.json`, the report adds a **reference** line: *agrees*
within 2 combined SEs, else *differs*, with z. The ethanol values are from the papers cited at the end of this
section; the epoxy network has none.

| | MolForge | Measured, 298.15 K | Difference | Report |
|---|---|---|---|---|
| κ (W/(m·K)) | 0.227 ± 0.014 | 0.1669 ± 0.0042 (Assael et al. 2013, Eq. 13 at 0.101 MPa) | +36 % | differs, z = +4.2 |
| ε | 15.48 ± 0.80; 16.33 with n² − 1 | 24.35 ± 0.05 (Uosaki et al. 2006, 0.1 MPa) | −36 %; −33 % | differs, z = −10.1 |
| γ (mN/m) | 23.28 ± 0.43 | 21.74 ± 0.14 (Segade et al. 2003); 21.86 ± 0.27 (Giner et al. 2007) | +7 % | differs, z = +3.4 |

For ε, the refractive index 1.3596 (Uosaki et al. 2006, 298.15 K) was given in **Analysis settings**, so the report
compares ε + (n² − 1) rather than the model's ε alone.

**How to read it:**
- **Read the checks first.** The symmetry warnings are on one replica each, and those replicas' κ sit near the mean,
  so they do not pull the result; the report names the replica rather than dropping it. ε did not converge in one
  replica in 5 ns: run longer before reporting ε.
- **A re-analysis is free.** Changing **exclude_bins** re-fits the same profiles: under 1 % for ethanol, 6 % for the
  network, which says the network's profile is not straight next to the slabs. Both versions are kept, and the
  import-time one stays the headline.
- **κ is high by a third, as classical MD predicts:** in the simulation every C–H and O–H stretch carries heat that
  is frozen in the real liquid. The *classical* label says so; no quantum correction is applied.
- **ε is low by a third,** and the missing electronic part explains less than one unit of it. The rest is in the
  model's dipole fluctuations, most likely too little correlation along the hydrogen-bonded chains.
- **γ is 7 % high,** the closest of the three. All slab checks passed, so the difference is the force field's, not
  the method's.
- **With §13.18** (η 12 % low, D 10 % high), five properties describe what GAFF2/RESP ethanol gets right and wrong.
  That is the reason to run a model on a liquid with measured values before trusting it on a system without any.

### Options and alternatives

- **κ by Green–Kubo** (liquids only): the heat-flux autocorrelation instead of a swap; no gradient, but a slowly
  converging integral. rNEMD is the default and the one for solids.
- **κ's box-length dependence:** run two or three box lengths along z and extrapolate 1/κ against 1/L_z yourself;
  MolForge reports one length.
- **exclude_bins** moves the κ fit on the same data, as a re-analysis; **steady_ps** sets how long the swaps run
  before sampling starts (a new run).
- **ε:** a longer run when the convergence check warns; **n_refractive** with **n_source** for the electronic part.
  Boxes with ions are refused: their ε is not defined this way.
- **γ:** **pppm_disp** 0 (a plain cutoff instead of `pppm/disp`) is allowed but labelled, since it misses the long-range dispersion
  and lowers γ. A thicker slab if the bulk-middle check warns.

**References.** M. J. Assael, E. A. Sykioti, M. L. Huber, R. A. Perkins, *J. Phys. Chem. Ref. Data* **42**, 023102
(2013), doi:10.1063/1.4797368. Y. Uosaki, K. Ito, M. Kondo, S. Kitaura, T. Moriyoshi, *J. Chem. Eng. Data* **51**,
1915–1921 (2006), doi:10.1021/je060248p. L. Segade et al., *J. Chem. Eng. Data* **48**, 1251–1255 (2003),
doi:10.1021/je034053i. B. Giner et al., *J. Chem. Eng. Data* **52**, 1904–1907 (2007), doi:10.1021/je700215z.

## 13.20 Cellulose Iβ: from a crystal file to a fibre surface

### Introduction

Natural fibres (flax, hemp, wood pulp, cellulose nanocrystals) are mostly crystalline cellulose. In a bio-composite
the resin meets the crystal's faces, and as with glass fibres (§13.16) the interface decides how load passes
between them. This example builds a cellulose Iβ surface from its published crystal structure, checks that the
force field keeps that crystal, cures an epoxy against it, and compares its adhesion and shear strength with
silica's.

The same route works for any molecular crystal you have as a CIF and want as a surface: other cellulose
allomorphs, chitin, crystalline polymers or organic crystals. What it teaches in general: a force field not made
for a crystal must be checked on that crystal before its surface is used.

### The theory

**Charges for an infinite chain.** RESP charges are fitted on a capped cellotetraose cut from one chain, with each
glucose residue held at zero net charge, so the residue charges can be repeated along a chain of any length.
Cellulose's two common ring conformations are fitted together (equivalenced two-minimum RESP).

**The lattice check.** The bulk crystal runs in NPT with every cell parameter free (`tri`). The gates: each length
and the density within 2 % of the crystal's, the angle γ within 2°, and no chain more than 2 Å from its site. A force
field that fails here would put strained chains at the surface.

**Surface energy.** γ_s = (E_slab − n E_bulk) / 2A: the energy of the slab in vacuum against the same number of
molecules in the bulk crystal, over its two faces. The slab is cut at the cell the lattice check settled to, so it
carries no strain from the force field's own cell. A **peeling** check asks whether any chain left the slab.

**Adhesion and shear strength** are measured as in §13.16: the interaction energy per area, and spring-driven
sliding.

### What this example does

1. Fits RESP charges and checks the bulk crystal of Nishiyama, Langan and Chanzy (*J. Am. Chem. Soc.* 2002, 124,
   9074), which you supply as a CIF, with GAFF2: 4 × 4 × 4 cells (5,376 atoms), 500 ps of NPT at 298.15 K then 2 ns
   averaged; 7 h 36 min on 12 threads.
2. Cuts the (110) face, 4 × 3 × 6 cells (6,048 atoms, 32.2 Å thick), puts it in 30 Å of vacuum, runs 200 ps + 800
   ps of NVT at 298.15 K, with the bulk crystal (3 × 3 × 3 cells, 2,268 atoms) at the same pair settings as the
   reference; 4 h 46 min.
3. Cures the §13.16 EGDGE–HMDA resin against the face on three networks: 1.0 g/cm³ in a 27.0 Å layer between the
   slab and its periodic image, 2.5 Å from each face; 10,000 atoms in all (6,048 cellulose) over 14.86 nm², with 104
   EGDGE and 52 HMDA (silica's 80 and 40 scaled to the larger face). Each cure is 100 ps of NPT at 500 K (z only, so
   the crystal keeps its in-plane cell), then up to 200 ps of bond/react at 500 K, stopping at a conversion of 0.90.
4. Measures the work of adhesion and the shear strength on the three networks with silica's settings, so the two
   surfaces can be set side by side.

### How to do it

| Step | Command | In the window |
|---|---|---|
| Charges: RESP of a capped cellotetraose cut from one chain, each residue held at zero charge | `molforge cellulose-qm-bundle` (cluster) or `scripts/cellulose_lattice_check.py prepare CIF cellulose_ib.json` (here) | none |
| The lattice check: the bulk crystal in NPT, every cell parameter free | `scripts/cellulose_lattice_check.py check cellulose_ib.json lattice_check` | none |
| The surface step: the slab in vacuum, its surface energy and any peeling | `scripts/cellulose_lattice_check.py surface cellulose_ib.json surface_check` | none |
| The resin packed against the surface and cured | `recipes.surface_cure` from a script, or cure bundles (below) | **Build › Build Interface…**, **Surface** › cellulose Iβ |

The prepared file, `system/surfaces/cellulose_ib.json`, holds the residue charges, parmchk2's terms and each check's
result. **Build Interface…** lists it, and refuses a file whose lattice check has not passed.

![Build Interface with cellulose Iβ as the surface](img/ff-07b-interface-cellulose.png)

*The prepared file chosen as the surface, with the face, the periods along the chains and across them, and the
layers.*

**Curing on the cluster.** In the window, **Build Interface…** cures network 1 here, as in §13.16, and the Property
panel's **Replica networks** card exports networks 2 and 3 as cure bundles (**Export Cure Bundles**). At 10,000 atoms
a cure here takes several hours, so in this example all three were cured on the cluster: network 1 from a short
script (`recipes.export_cure_bundle` with the surface), networks 2 and 3 with `networks.export_cure`, the function
behind **Export Cure Bundles**. Three bundles of 8 cores, 21 SUs together. Then:

```
molforge import-cure epoxy_cellulose <cure job of network 1> --temperature 300
molforge import-cure epoxy_cellulose <cure job of network 2> --temperature 300
molforge import-cure epoxy_cellulose <cure job of network 3> --temperature 300
```

The first becomes the project's system; the others are stored as the networks of replicas 2 and 3
(`system/networks/net2`, `net3`), which every property group of three replicas then uses. Each import keeps the
cellulose's own types and charges (the net charge is zero to 10⁻¹³ e) and turns dispersion's tail correction off,
since the box is not bulk.

**A speed pilot first.** A box with no measured cluster speed at its size is refused for export until the
8/16/32-core pilot has run (`molforge property export epoxy_cellulose adhesion --speed-pilot`, 4.6 SUs here; it
measured 9.2, 15.6 and 27.4 ns/day). Then the property runs, with silica's settings (10 ps of heating, 100 ps NPT
z only, 50 ps of box averaging, then 200 ps recording or a 10 Å slide at 10 m/s on a 100 kcal/mol/Å² spring); six
bundles of 8 cores, 36.6 SUs together:

```
molforge property export epoxy_cellulose adhesion --replicas 3 --cluster mycluster --account hpc_alloc_A \
  --set heat_ps=10 --set hold_ps=100 --set box_avg_ps=50 --set avg_ps=200
molforge property export epoxy_cellulose interfacial_shear --replicas 3 --cluster mycluster --account hpc_alloc_A \
  --set heat_ps=10 --set hold_ps=100 --set box_avg_ps=50 --set v=10 --set k=100 --set slide_A=10
```

### What came out

#### The lattice check

| | a (Å) | b (Å) | c (Å) | γ | Density (g/cm³) |
|---|---|---|---|---|---|
| The crystal (CIF) | 7.784 | 8.201 | 10.380 | 96.55° | 1.636 |
| GAFF2, its own ring bonds | −0.78 % | +0.33 % | **+2.56 %** | −0.43° | **−2.13 %** |
| GAFF2, ring bonds fitted to QM | −0.95 % | −0.12 % | +1.35 % | −0.15° | −0.29 % |

**How to read it:** with GAFF2's own bond lengths the chains came out 2.6 % too long along c, the chain axis, within
the first picosecond, and the density 2.1 % low: the force field failed its gate. The fix was a fit of three ring
bonds' rest lengths (c6-c6, c3-c6, c6-os) to a quantum-chemistry optimisation of a cellotetraose, run as a cluster
bundle (30 SUs); GAFF2's force constants were kept. With the fitted lengths every gate passes, and the 32 chains
stay in their sheets (axis shift 0.1 Å at most, rotation 7° at most, every hydroxymethyl in the crystal's sector).

#### The surface

```
surface energy: 171.9 ± 0.5 mJ/m² (two faces of 14.97 nm²)
peeling: 0 of 36 chains (largest outward move of a chain centre 0.44 Å, mean 0.15 Å; limit 2.65 Å, half a layer)
dispersion: cut at 10 Å, no tail correction in either run (the surface energy is a little low)
```

**How to read it:**
- **Cut at the relaxed cell.** At the paper's cell the 1.35 % stretch along the chains would add about 19 mJ/m² to
  the surface energy, ten times its SE.
- **The surface holds together:** no chain left the slab in 1 ns, so the face can carry a resin.
- **No comparison with experiment:** a measured surface energy would include water and disorder that this dry,
  perfect crystal does not have.

#### The three networks

| Network | Packing seed | Conversion | Bonds formed (of 208) | Wall time (8 cores) |
|---|---|---|---|---|
| 1 | 1234 | 0.899 | 187 | 54 min |
| 2 | 1235 | 0.861 | 179 | 52 min |
| 3 | 1236 | 0.875 | 182 | 50 min |

![The epoxy network cured against the cellulose Iβ (110) face, seen from the side: 10,000 atoms](img/ex-21-epoxy-on-cellulose.png)

*Network 1, side on: the crystalline slab is the lower half, its chains running across the picture (x), and the
resin layer is above it. Across the top of the box the resin meets the slab's periodic image, so it touches the
cellulose on both faces.*

**The cell.** **Build Interface…** cuts the slab at the paper's cell, so it carries the +1.35 % stretch along the
chains that the lattice check found the force field relaxes away. The adhesion and shear-strength results carry it
as a label.

#### Adhesion and shear strength

The feasibility check, before the runs: an SE of at least 1.3 mJ/m² for the work of adhesion and 3.5 MPa for the
shear strength, both lower bounds. All six runs took 36–52 min each.

| Network | Conversion | W_int (mJ/m²) | IFSS (first maximum) | Peak | Sliding stress | Matrix at the faces moved |
|---|---|---|---|---|---|---|
| 1 | 0.899 | 181.7 ± 0.7 | 111.8 MPa at 2.25 Å | 121.1 MPa | 88.7 ± 7.6 MPa | 0.11 of the way |
| 2 | 0.861 | 160.3 ± 0.7 | 114.1 MPa at 1.75 Å | 120.3 MPa | 74.7 ± 5.6 MPa | 0.07 |
| 3 | 0.875 | 181.4 ± 1.2 | 179.2 MPa at 3.75 Å | 179.2 MPa | 82.8 ± 11.9 MPa | 0.05 |

```
W_int (interaction energy per area): 174.5 ± 7.08 mJ/m²
drift: warning (the interaction energy still changes between the halves of the run (+4.8 mJ/m²) ...)
IFSS (first stress maximum): 135 ± 22.1 MPa
peak shear stress: 140.2 ± 19.5 MPa
sliding stress (after the peak): 82.07 ± 4.04 MPa
where it slid: reported (at the cellulose (110) face in 3 of 3 networks)
surface: reported (cellulose Iβ (110), dry crystal, infinite chains, hydroxyl arrangement A)
cell: reported (the slab is cut at the crystal's cell: -1.34 % along the chains against the cell its lattice check
  relaxed to (c 10.380 Å, relaxed 10.521 Å))
```

![The work of adhesion on cellulose in Analyze: the interaction energy per area against time, network 1](img/ex-22-cellulose-adhesion.png)

*The Property card shows version 1, a re-analysis (**Version**); the curve is network 1's −U/2A over its 200 ps.*

![The shear strength on cellulose in Analyze: network 1's stress against displacement](img/ex-23-cellulose-ifss.png)

*Network 1's slide: the stress rises to its first maximum at 2.25 Å (the marked point, 112 MPa), then sticks and
slips over the rest of the 10 Å.*

| | Silica (§13.16) | Cellulose Iβ (110) |
|---|---|---|
| W_int | 183.2 ± 0.6 mJ/m² (one network) | 174.5 ± 7.1 mJ/m² (three) |
| IFSS | 242.9 ± 6.1 MPa | 135 ± 22 MPa |
| Sliding stress | 144.6 ± 4.4 MPa | 82.1 ± 4.0 MPa |
| Where it slid | at the silica face, 3 of 3 | at the cellulose face, 3 of 3 |

**How to read it:**
- **The same resin holds on to both surfaces with about the same energy, but slides over cellulose at about half
  the stress.** The interaction energies differ by 5 % (8.7 mJ/m², 1.2 times the cellulose result's SE; silica's SE
  is one network's lower bound). The IFSS and the sliding stress are 44 % and 43 % lower on cellulose. In all six
  slides the resin let go at the face: the matrix next to it moved 0.05–0.11 of the way with the surface.
- **The networks disagree more than the runs' own noise.** The feasibility check expected SEs of at least 1.3 mJ/m²
  and 3.5 MPa; the three networks gave 7.1 and 22. Network 2, the least cured, binds 21 mJ/m² less than the other
  two; network 3 held on to 179 MPa where the others let go at 112–114 MPa. With three networks the IFSS is known to
  about ±16 %.
- **Two surfaces, two force fields.** Silica is AMBER-IFF and cellulose GAFF2 with RESP charges, each checked on its
  own. The comparison is between two models, as an experiment compares two fibres; the rate (10 m/s) and spring are
  the same, so the IFSS is far above a measured one on both.
- **Network 3's interaction energy was still drifting** (+4.8 mJ/m² between the halves of its 200 ps), so its W_int
  is not settled; the others' drift was within 4 SE.
- **Network 1's maximum is within its slide's noise:** 111.8 over a sliding 88.7 MPa, with a noise of 17.4 MPa, so
  its first maximum may be one stick-slip among many. The report warns on it; networks 2 and 3 pass.
- **The report names the surface** from the project's interface record, counts silanols only on silica, and gives
  the cellulose slab's cell. Each re-analysis is a new version; the import-time result is always kept.

### Options and alternatives

- **Another crystal:** supply its CIF; the same prepare, check and surface steps apply. If the lattice check fails,
  fit the responsible terms to QM (Chapter 4) rather than accept a strained crystal.
- **Another face:** `prepare … --face` (110 by default); the peeling check tells you whether it holds together.
- **The hydroxyl arrangement** of the partly occupied sites: `prepare … --keep` (A by default).
- **Longer recording** (the default 500 ps) when the drift check warns.
- **Wet or disordered surfaces** are not built by this route; the result is for a dry, perfect crystal face.

## 13.21 Epoxy on graphite: a carbon-fibre surface

### Introduction

A carbon fibre's surface is graphitic: stacked sheets of aromatic carbon, with oxygen groups added when the fibre
is treated (oxidation, sizing). How well a resin grips that surface sets a carbon-fibre composite's interlaminar
and interfacial strength, and fibre treatments exist to improve it. This example cures the §13.16 epoxy against the
basal plane of graphite, the untreated surface, then against an oxidised one, the model of a treated fibre, and
sets both beside silica and cellulose.

Systems you can study this way: any resin or thermoplastic against graphite, graphene or carbon nanotubes; the
effect of surface oxygen groups (hydroxyl, carboxyl, epoxide) and their density.

### The theory

**The force field on graphite.** Graphite is typed with GAFF2's aromatic carbon `ca` at zero charge. Before a
surface is used, a **carbon check** runs bulk AB graphite with the cell free and compares it with the crystal
(Trucano and Chen 1975): the interlayer spacing and the density must each be within 2 %. A (10,10) nanotube is
checked for its diameter and for intact bonds. The interlayer spacing is set by the carbon's Lennard-Jones size, so
a force field with the wrong σ stacks the sheets too close.

**Oxidised surfaces.** Hydroxyl, carboxyl and epoxide groups are placed at random (with a seed) at the densities you
set, never on neighbouring carbons or on carbons that share a neighbour. Their charges come from RESP fits
(HF/6-31G\*) on coronene model compounds; the rest of the sheet stays at zero charge.

**Adhesion and shear strength** are measured as in §13.16. A flat, uncharged surface may give no clear first stress
maximum: the stress only fluctuates about the sliding stress. MolForge then checks whether each first maximum stands
at least twice its slide's stress noise (the scatter of the 0.5 Å stress bins while sliding) above the sliding
stress, and says in how many networks a maximum was found.

### What this example does

1. Checks GAFF2 on graphite: bulk AB graphite (2,688 atoms) at 298.15 K, 200 ps of NPT then 1 ns averaged.
2. Builds a graphite (001) slab of 9 × 16 cells and 4 sheets (15.1 nm² per face, about cellulose's area), packs the
   §13.20 resin (104 EGDGE and 52 HMDA) at 1.0 g/cm³ between the slab and its periodic image, and cures it: 6,256
   atoms. Each cure is 100 ps of NPT at 500 K (z only), then up to 200 ps of bond/react at 500 K, stopping at a
   conversion of 0.90. The graphite does not react.
3. Measures W_int and the shear strength on three networks with silica's settings (the commands of §13.20 with
   `epoxy_graphite`).
4. Repeats steps 2 and 3 with both outer sheets oxidised: 1 OH, 0.5 COOH and 0.5 epoxide per nm² of each face.

### How to do it

| Step | In the window | At the command line |
|---|---|---|
| Check the force field on graphite | (run from the command line) | `molforge carbon-check carbon` |
| Build the surface and cure against it | **Build › Build Interface…**, surface **Graphite (001), from a carbon check** (§4.12) | a cure bundle (`recipes.export_cure_bundle` with the surface) |
| Oxidise the surface | the same form, **Oxidise both outer sheets** | `molforge carbon-qm-bundle`, then `molforge carbon-charges` for the groups' charges |
| Speed pilot | Property panel, **Export Pilot Bundles** (shown when one is needed) | `molforge property export … --speed-pilot` |
| Work of adhesion and shear strength | Property panel | `molforge property export …` |
| Read the results back | Jobs page, **Import Results** | `molforge import-results` |

**Build Interface…** refuses a graphite surface whose carbon check did not pass. In the window, it cures network 1
here and the Property panel's **Replica networks** card exports networks 2 and 3; in this example all three were
cured on the cluster, three bundles of 8 cores. `import-results` reads a cure the way the Jobs page does: the first
becomes the project's system and the others the networks of replicas 2 and 3. The graphite keeps its own types.

```
molforge import-results epoxy_graphite <cure job of network 1>
molforge import-results epoxy_graphite <cure job of network 2>
molforge import-results epoxy_graphite <cure job of network 3>
```

### What came out

#### The carbon check

| | GAFF2 as it is | With GAFF1's `ca` Lennard-Jones | Graphite |
|---|---|---|---|
| Interlayer spacing | 3.289 Å (−1.99 %) | 3.373 Å (+0.54 %) | 3.356 Å |
| Density | 2.357 g/cm³ (**+4.27 %, failed**) | 2.288 g/cm³ (+1.22 %) | 2.261 g/cm³ |
| In-plane a | 2.437 Å (−1.08 %) | 2.443 Å (−0.87 %) | 2.464 Å |

```
molforge carbon-check carbon                    # GAFF1 ca Lennard-Jones on the graphite (the default): passes
molforge carbon-check carbon_gaff2 --lj gaff2   # GAFF2 as it is: fails on density
```

**How to read it:** GAFF2's `ca` has a smaller Lennard-Jones size than GAFF1's (σ 3.315 against 3.400 Å, from the
two parameter files that ship with AmberTools), so its sheets settle too close together. With GAFF1's `ca`
Lennard-Jones on the graphite only (`--lj gaff`, the default; σ 3.400 Å, ε 0.086 kcal/mol) the check passes: the
sheets are flat to 0.14 Å rms and the nanotube's diameter is 0.52 % below the ideal, with no broken bonds. The
graphite's types carry a `_gr` suffix, so the resin stays GAFF2. The in-plane cell is 0.9 % small either way, from
GAFF2's C–C rest length (1.3986 Å against graphite's 1.42 Å); no Lennard-Jones change can fix that, and the results
carry it as a label.

#### The three networks on pristine graphite

| Network | Packing seed | Conversion | Bonds formed (of 208) | Wall time (8 cores) |
|---|---|---|---|---|
| 1 | 1234 | 0.899 | 187 | 30 min |
| 2 | 1235 | 0.899 | 187 | 29 min |
| 3 | 1236 | 0.904 | 188 | 19 min |

Networks 1 and 2 stopped one bond short of 0.90 when their 200 ps ended; the import records the conversion reached.
The graphite carries no charge, so these cures ran in about a sixth of cellulose's time.

![The epoxy network cured against graphite (001), seen from the front: 6,256 atoms](img/ex-24-epoxy-on-graphite.png)

*Network 1, front on. The sheets are seen edge-on as the grey lines, and the resin layer is between them. The slab
is drawn split across the box's periodic boundary along z: one sheet at the top and three at the bottom, so the
resin touches graphite on both faces.*

The speed pilot (4.6 SUs) measured 17.2, 31.1 and 49.3 ns/day on 8, 16 and 32 cores, about 1.8 times cellulose's
speed. The six property bundles of 8 cores ran in 16–19 min (work of adhesion) and 13–15 min (shear strength).
Before the runs, the feasibility check used the scatter it measured between cellulose's three networks and
predicted SEs of about 9 mJ/m² and 28 MPa.

#### Adhesion and shear strength on pristine graphite

| Network | W_int (mJ/m²) | IFSS (first maximum) | Peak | Sliding stress | Stress noise |
|---|---|---|---|---|---|
| 1 | 188.3 | none: slid from the start | 21.1 MPa | 1.5 ± 2.2 MPa | 3.8 MPa |
| 2 | 181.4 | 4.2 MPa at 0.75 Å | 13.0 MPa | 2.5 ± 2.5 MPa | 5.5 MPa |
| 3 | 182.3 | 10.3 MPa at 2.25 Å | 10.3 MPa | 0.2 ± 1.3 MPa | 3.7 MPa |

```
W_int (interaction energy per area): 184 ± 2.15 mJ/m²
IFSS (first stress maximum, 2 of 3 networks): 7.25 ± 3.03 MPa
IFSS: warning (from 2 of 3 networks: in the others the stress rose to no first maximum (it slid from the start) ...)
IFSS above the noise: warning (in 1 of 2 networks with a first maximum (4.2 over a sliding 2.5, noise 5.5;
  10.3 over a sliding 0.2, noise 3.7 MPa) ...)
peak shear stress: 14.79 ± 3.26 MPa
sliding stress (after the peak): 1.362 ± 0.667 MPa
where it slid: reported (at the graphite (001) face in 3 of 3 networks)
surface: reported (graphite (001), 4 sheets, pristine (untreated surface), GAFF2 ca with GAFF1's ca (gaff.dat)
  Lennard-Jones, no π polarisation)
cell: reported (the slab is built at the crystal's cell: +0.70 % in-plane against the cell its carbon check relaxed
  to (a 2.460 Å, relaxed 2.443 Å))
```

![The work of adhesion on graphite in Analyze: the interaction energy per area against time, network 1](img/ex-25-graphite-adhesion.png)

*The import-time result: 184 ± 2.15 mJ/m² over three networks. The curve is network 1's −U/2A over its 200 ps,
steady at about 188 mJ/m².*

![The shear strength on graphite in Analyze: network 1's stress against displacement](img/ex-26-graphite-ifss.png)

*Re-analysis 2, with the noise check. Network 1's slide: the stress swings about zero by ±20–30 MPa from the
start, with no first maximum above it. Compare §13.20's curve, which rises to 112 MPa before it slips.*

| | Silica (§13.16) | Cellulose Iβ (§13.20) | Graphite (001) |
|---|---|---|---|
| W_int | 183.2 ± 0.6 mJ/m² (one network) | 174.5 ± 7.1 mJ/m² | 184 ± 2.2 mJ/m² |
| IFSS | 242.9 ± 6.1 MPa | 135 ± 22 MPa | 7.3 ± 3.0 MPa (2 of 3 networks) |
| Peak shear stress | 245.7 ± 3.7 MPa | 140.2 ± 19.5 MPa | 14.8 ± 3.3 MPa |
| Sliding stress | 144.6 ± 4.4 MPa | 82.1 ± 4.0 MPa | 1.4 ± 0.7 MPa |
| Where it slid | at the face, 3 of 3 | at the face, 3 of 3 | at the face, 3 of 3 |
| Above the noise | 2 of 3 | 2 of 3 | 1 of 2 |

**How to read it:**
- **The resin holds on to graphite as strongly as to silica, but hardly resists sliding over it.** The interaction
  energy is silica's within the errors; the sliding stress is about 1 % of silica's, and in network 1 the resin slid
  from the start. Only network 3's first maximum (10.3 MPa) stands clear of its noise, so for this model the shear
  strength of flat, uncharged graphite is close to zero.
- **Why:** this graphite has no charges, edges or defects, and its sheets are atomically flat, so the resin feels
  only a smooth Lennard-Jones surface with nothing to catch on. Silica's hydroxyls and charges, and cellulose's
  hydroxyls and grooves between chains, give the resin something to push against.
- **What it leaves out:** π polarisation and fibre texture. Real untreated fibres have edges, defects and some
  oxygen, so this is a lower bound.
- **The networks agree:** the SEs (2.2 mJ/m² and 3.0 MPa) came out well below the predictions from cellulose's
  scatter, 9 mJ/m² and 28 MPa.
- **Re-analyse** with the noise check on any older shear group (`molforge property analyse epoxy_graphite <shear
  group> --set smooth_A=0.5`); the values stay, the warnings are added.

#### Oxidised graphite: what the groups add

62 groups in all (30 OH, 16 COOH, 16 epoxide), O/C 0.068 over the two outer sheets; 6,396 atoms. (An XPS O/C
samples several nanometres, so it is not directly comparable with this figure.) The epoxide's five missing terms are
parmchk2 analogs, accepted for this surface only and named in every report. The groups do not react in the cure.

| Network | Conversion | Bonds formed (of 208) | Wall time (8 cores) |
|---|---|---|---|
| 1 | 0.870 | 181 | 30 min |
| 2 | 0.899 | 187 | 28 min |
| 3 | 0.904 | 188 | 27 min |

![The epoxy network cured against oxidised graphite, seen from the front: 6,396 atoms](img/ex-30-epoxy-on-oxidised-graphite.png)

*Network 1, front on. The red oxygens of the groups line the sheets next to the resin.*

The speed pilot measured 14.2, 26.0 and 41.8 ns/day on 8, 16 and 32 cores (the charged groups make it slower than
pristine graphite); the six property bundles ran at 16 cores in 13–19 min each.

![The work of adhesion on oxidised graphite in Analyze](img/ex-31-oxidised-adhesion.png)

![The shear strength on oxidised graphite in Analyze: network 1's stress against displacement](img/ex-32-oxidised-ifss.png)

*Network 1's slide. The stress swings by ±40–50 MPa about a mean well above zero: the resin now resists sliding,
but no first maximum stands clear of the noise.*

| | Pristine graphite | Oxidised graphite | Per network (oxidised) |
|---|---|---|---|
| W_int | 184 ± 2.2 mJ/m² | **237.1 ± 2.9 mJ/m²** | 238.1, 241.6, 231.7 |
| First stress maximum | 7.3 ± 3.0 MPa (2 of 3) | 44.9 ± 5.5 MPa, **not above the noise** | 55.8, 40.8, 38.2 |
| Sliding stress | 1.4 ± 0.7 MPa | **20.5 ± 3.1 MPa** | 23.9, 14.3, 23.3 |
| Above the noise | 1 of 2 | 0 of 3 | noise 20.3, 31.9, 22.1 MPa |

```
molforge property analyse epoxy_graphite_ox <adhesion group>
molforge property analyse epoxy_graphite_ox <shear group>
```

**How to read it:**
- **The groups raise the interaction energy by 29 %,** from 184 to 237 mJ/m², above silica's 183. The hydroxyls and
  carboxyls hydrogen-bond to the resin's amines and hydroxyls.
- **The resin now resists sliding:** the sliding stress rises from 1.4 to 20.5 MPa, about fifteen times. It is still
  a quarter of cellulose's (82 MPa) and a seventh of silica's (145 MPa) at this group density.
- **No static shear strength is resolved.** Each first maximum lies within twice its stress noise of the sliding
  stress, so the report gives the sliding stress as the result and keeps the first maxima only as information.
- **One point, not a trend:** only one group density was run, on a flat defect-free sheet without π polarisation,
  at a sliding rate many orders faster than a fibre test.

### Options and alternatives

- **Group densities:** set each group's density per nm² and the seed in **Oxidise both outer sheets**; run several
  densities for a trend.
- **π polarisation:** IFF's virtual-π model is an option once its parameter file is supplied.
- **Graphene and nanotubes:** **Build › Carbon Nanostructure…** (§3.9) also builds graphene and single- or
  multi-walled tubes; the carbon check includes a (10,10) tube.
- **Lower noise for the shear strength:** a larger face, a slower slide, or more networks.
- **GAFF2's own `ca`** (`--lj gaff2`) is available but fails the density gate, so **Build Interface…** will not use
  it for a surface.

## 13.22 Simulated scattering: a crystal's powder pattern and a liquid's S(q)

### Introduction

Diffraction is often the first measurement a structure model is checked against. An X-ray powder pattern
identifies a crystal and its cell; the amorphous halo of a glass or a liquid gives its typical spacing between
neighbours; and the pair distribution g(r) says how many neighbours sit at what distance. Laying a simulated pattern
beside a measured one shows whether a model's structure is right before you trust its properties.

Systems you can study this way: any crystal file (powder patterns), and any MD frame or trajectory (S(q) and g(r)):
liquids, glasses, cured networks, melts, mixtures.

### The theory

**Powder pattern.** Each reflection (hkl) lies at 2θ from Bragg's law, λ = 2 d_hkl sin θ, and its intensity is
|F_hkl|² with F_hkl = Σ_j f_j(q) exp(2πi (h x_j + k y_j + l z_j)), the X-ray form factors f_j of the atoms, times
the multiplicity and the Lorentz–polarisation factor (kinematic, from pymatgen, checked by MolForge's own direct
sum). Each reflection is given a pseudo-Voigt peak of the width you set, or of a Scherrer crystallite size.

**S(q) of a frame.** MolForge sums exactly over the atoms on the box's own reciprocal lattice (wave vectors that
are multiples of 2π/L), for every element pair, and combines the pairs with X-ray form factors or neutron scattering
lengths in the Faber–Ziman form: S(q) = 1 + [I(q)/N − ⟨w²⟩] / ⟨w⟩², so S → 1 at large q. This total over atoms tends
to about −0.8 at low q for water, not to the compressibility limit of a per-molecule normalisation. Nothing below the
smallest allowed q, 2π/L, is reported. Over a trajectory, each point gets an SE, and G(r) follows from S(q).

**g(r)** is the RDF modifier's pair distribution; integrating 4πρ r² g(r) to the first minimum counts the nearest
neighbours.

### What this example does

Three systems, none of which needs the cluster:
- **Cellulose Iβ** from the CIF of §13.20 (Nishiyama et al. 2002), compared with French's (2014) idealised powder
  pattern, computed from the same structure with Cu Kα (1.5418 Å) and peak widths of 0.1° and 1.5°.
- **The cured epoxy networks** of §13.17 (three stored networks, one frame each): the amorphous halo.
- **TIP3P water**, 1,000 molecules, three replicas with the standard density protocol at 298.15 K (20 ps NVT, then
  300 ps NPT at a 1 fs step, a frame every picosecond; about 25 min each here). g_OO(r) and S(q) are averaged over
  the last 200 frames of each replica and compared with Skinner et al. (2013).

### How to do it

| Step | In the window | At the command line |
|---|---|---|
| A crystal's powder pattern | Analyze, **Add Modifier › Scattering**, mode **powder**, on a run or data file of the crystal | `molforge xrd <crystal file>` (CIF, POSCAR or extended XYZ) |
| S(q) and G(r) of a run or a stored structure | Analyze, **Add Modifier › Scattering**, mode **S(q)** | `molforge sq <job folder or data file>` |
| g(r) of a pair of types | Analyze, **Add Modifier › RDF** | (in the window) |
| Lay a measured pattern beside either | the modifier's **measured** field | `--measured <two-column file>` |

For water in the window, add **RDF** (pair O-O) and **Scattering** (mode S(q), Q max 12) to the pipeline with
**Start** −200. The commands used here:

```
molforge xrd "cellulose Ib.cif" --wavelength 1.5418 --two-theta "5,40" --fwhm 1.5
molforge sq egdge_hmda_adr31/system/data.network
molforge sq water_tip3p/jobs/<job> --q-max 12 --frames=-200::2
```

### What came out

#### Cellulose Iβ against French's pattern

![Cellulose Iβ's powder pattern from MolForge, Cu Kα, 1.5° peaks](img/ex-27-cellulose-xrd.png)

*The pattern at French's 1.5° width, with the strongest reflections labelled (each label is the largest reflection
under its peak).*

| | MolForge | French 2014 | Difference |
|---|---|---|---|
| (1‑10) position | 14.87° | 14.88° | −0.01° |
| (110) position | 16.68° | 16.68° | 0.00° |
| (200) position | 23.00° | about 23.0° (read from Fig. 2a) | — |
| (1‑10) height, 1.5° peaks, (200) = 10 | 3.49 | about 3.05 (Fig. 2a) | about +14 % |
| (110) height | 2.91 | about 2.75 | about +6 % |
| Shoulder at 20.5° | 1.54 | about 1.8 | about −15 % |
| Composite peak near 34.5° | 1.98 | about 1.75 | about +13 % |

**How to read it:**
- **The positions agree to 0.01°.** Both come from the same cell, so this checks the indexing and the wavelength,
  not the force field.
- **The heights agree to about 15 %,** read from French's figure, so to about ±0.1 on the 0–10 scale. French added
  the hydroxyl hydrogens from the neutron study; the CIF used here has none (72 atoms per cell: C24 O20 H28), which
  changes the weak reflections most. The two programs also shape the peaks differently.
- **The peak near 34.5° is a composite,** as French notes: (023) is its largest contributor (integrated intensity
  6.1 against (004)'s 4.0, with (200) = 100), so the label says (0 2 3).
- **At the force field's own cell the pattern moves.** §13.20's lattice check relaxed c by +1.35 %, a by −0.95 % and
  γ by −0.15°. At that cell, (004) moves by −0.48° and (200) by +0.22° (Cu Kα), shifts a fibre diagram would show.

#### The epoxy network's amorphous halo

![The X-ray S(q) of the three epoxy networks](img/ex-28-epoxy-sq.png)

*The X-ray S(q) of the three networks of §13.17, one frame each (the stored network), drawn together.*

| | Network 1 | Network 2 | Network 3 |
|---|---|---|---|
| First peak, q | 1.35 Å⁻¹ | 1.25 Å⁻¹ | 1.35 Å⁻¹ |
| First peak, S | 3.54 | 3.68 | 3.63 |

**How to read it:**
- **The halo sits at q ≈ 1.3 Å⁻¹,** a spacing of 2π/q ≈ 4.7 Å and 2θ ≈ 19° with Cu Kα. The three networks agree to
  one 0.1 Å⁻¹ shell.
- **One frame is noisy:** the wiggles of ±0.1–0.2 are the noise of the direct sum on one 1,520-atom frame (500
  vectors per shell). A trajectory averages them away, and then the report gives an SE per point.
- **The lowest q is 2π/L,** about 0.25 Å⁻¹ for these boxes.

#### Water: g(r) and S(q) against X-ray diffraction

The density came out at 0.9863 ± 0.0003 g/cm³ (mean ± SE, 3 replicas).

![Water's X-ray S(q) in Analyze](img/ex-29-water-sq.png)

*The Scattering modifier (1) on one replica's last 200 frames: the sq table (2), column S (3), and its plot (4).*

![g_OO(r) of the three TIP3P replicas beside Skinner's recommended values](img/ex-33-water-goo.png)

*g_OO(r) of the three replicas (they overlap), with Skinner's Table I peak and minimum positions and heights and
their uncertainties.*

| | TIP3P (3 replicas, 298.15 K) | Skinner et al. 2013 (22 °C) |
|---|---|---|
| First peak position r1 | 2.77 Å (all three, 0.02 Å bins) | 2.80 ± 0.01 Å |
| First peak height g1 | 2.72 ± 0.02 | 2.57 ± 0.05 |
| First minimum r2 | 3.51 ± 0.05 Å | 3.45 ± 0.04 Å |
| First minimum height g2 | 0.922 ± 0.003 | 0.84 ± 0.02 |
| Second peak r3 | 4.56 ± 0.07 Å | 4.5 ± 0.1 Å |
| Second peak height g3 | 1.019 ± 0.003 | 1.12 ± 0.02 |
| Neighbours between 2.4 and 3.30 Å, n_OO | 4.40 ± 0.004 | 4.3 ± 0.1 |
| X-ray S(q), principal peak | a flat top of 1.90 ± 0.01 from q ≈ 2.2 to 2.6 Å⁻¹ | — (see below) |

**How to read it:**
- **The first shell is close.** TIP3P puts the nearest neighbours 0.03 Å too close and makes the peak 6 % too tall;
  it counts 4.4 neighbours in the first shell against the measured 4.3.
- **The second shell is missing.** The measured g_OO has a clear minimum (0.84) and a second peak (1.12) at 4.5 Å,
  the tetrahedral second neighbours. TIP3P's g_OO is nearly flat past 3.3 Å: 0.92 and 1.02. Because that part of the
  curve is so flat, its minimum and peak positions scatter by ±0.05–0.07 Å between replicas, while the heights are
  tight. This is the comparison telling you what this water model cannot do, not a fault in the run.
- **The S(q) has one broad peak** with no shoulder: the same missing second shell seen from q space. Skinner's
  point-by-point S(Q) is in their supplementary data file, not in the article; with that file, `--measured` lays it
  beside this one, scaled, with R_wp.
- **Units differ.** Read peak positions across the two normalisations; compare heights only within one.
- **Temperatures differ by 3 K** (298.15 K against 22 °C), far less than the differences above.

### Options and alternatives

- **Peak width and range:** `--fwhm`, `--two-theta`, `--wavelength` (Cu Kα by default in the examples; any λ).
- **A measured pattern:** `--measured` (or the modifier's **measured** field) overlays a two-column file, scaled,
  with R_wp.
- **A trajectory instead of one frame:** `--frames` (start:stop:step) averages S(q) and gives each point an SE.
- **Larger boxes** reach lower q (2π/L).
- **Neutron weighting:** the modifier's **radiation** setting (neutron coherent lengths, with H optionally
  deuterated); the report also gives each element pair's share of S(q) − 1.
- **The g(r) route:** S(q) from the Fourier transform of the partial g(r) (Lorch window) instead of the direct sum.

## 13.23 Creep of the epoxy network

### Introduction

A creep test holds a constant stress and records how the strain grows with time; unloading then shows how much
comes back. Creep decides whether a part keeps its shape under a sustained load: bolted joints, pressure vessels,
adhesive bonds, composite structures and, for vitrimers, whether exchange lets the network flow. MD reaches only
nanoseconds, so it gives the start of creep and how it depends on stress and structure, not long-term deformation.

Systems you can study this way: glassy and rubbery networks, thermoplastics, vitrimers (with exchange on and off).

### The theory

The stress σ is ramped on, held, ramped off, then the strain is followed through a recovery. The creep compliance
is D(t) = ε(t) / σ; its growth after loading, ΔD, is the creep. Recovery is the fraction of the creep strain that
comes back after unloading.

**Physical ageing.** An MD glass is very young, and its strain drifts even with no load. Every network therefore
also runs an unloaded **reference hold** of the same length from the same state, and its drift is subtracted from
the loaded strain, so ageing is not counted as creep.

**Stresses as fractions of yield.** Creep stresses are given as fractions of the network's yield stress from a
tensile test. MD yields are measured at 10⁸–10⁹ s⁻¹ and come out higher than a lab value, so the fraction is of the
simulated yield, and its rate is stated with the result.

**Models.** The Findley power law (ε = ε₀ + A tⁿ) and the Burgers model (a spring and a dashpot in series with a
Kelvin–Voigt element) are fitted on each network in log-spaced time bins. A model is reported only if every
parameter is determined (above 2 SE and not at a bound).

**Checks.** Creep is resolved if the creep strain is more than 2 SE above zero. The held stress is checked per
network. Recovery ("mostly recoverable" or "mostly permanent") and linearity (equal compliance at two stresses) are
decided only when the SEs allow it.

### What this example does

The three EGDGE–HMDA networks of §13.17 at 300 K:
1. **A tensile test** for the yield: each network pulled along x at 0.2 /ns (2 × 10⁸ s⁻¹) to 15 % strain, at the
   defaults; 16 cores and 1 h per network, 14.1 SUs projected.
2. **The creep runs** at the defaults: the stress ramped on over 10 ps, held 5 ns, ramped off, then 2.5 ns of
   recovery, at 0.3 and 0.6 of the yield, plus the reference hold. Each network is one job of 16 cores; 247 SUs
   projected for the three, 5.4–5.7 h each.

A local pilot first (one network, 50 MPa, 1 ns hold, 3.1 h here) showed that creep is resolved above the noise in a
1,520-atom network; ADR-0040 gives what it found.

### How to do it

| Step | In the window | At the command line |
|---|---|---|
| A tensile test for the yield stress | Property protocol › **Tensile test**, **Export Bundle** | `molforge property export <project> tensile` |
| The creep runs, at fractions of that yield | Property protocol › **Creep**, **Export Bundle** | `molforge property export <project> creep` |
| Bring the results in and read the report | Jobs, **Import Results**; Analyze, **Property** tab | `molforge import-results <project> <job>`, `molforge property analyse <project> <group>` |

The creep export looks for the project's newest tensile group with a yield (or a sourced `yield_stress` in
`references.json`) and refuses without it.

```
molforge property export egdge_hmda_adr31 tensile --cluster mycluster --account hpc_alloc_B --replicas 3
molforge property export egdge_hmda_adr31 creep --cluster mycluster --account hpc_alloc_B --replicas 3
```

### What came out

**The tensile test** gave E 4.72 ± 0.20 GPa, ν 0.43 ± 0.08 and a yield of 131 ± 20 MPa (3 of 3 networks), with two
warnings: up to 49 MPa of stress at the start, and sides that lag the extension at this rate (so ν is uncertain).
The creep stresses were therefore 39.32 and 78.64 MPa.

![Creep of the epoxy network in Analyze: network 1's strain against time at the two stresses, with the reference hold and the recoveries](img/ex-34-epoxy-creep.png)

*The Property tab (1) draws the network opened (network 1): its reference hold (blue), each stress's loaded strain
minus the reference, and each recovery (2). The report (3) shows re-analysis 1 (4), with the per-network checks; the
import-time result is kept as version 0. The log (5) names the job loaded.*

| Over the three networks (mean ± SE) | 39.32 MPa (0.3 of yield) | 78.64 MPa (0.6 of yield) |
|---|---|---|
| Creep strain after 5 ns, drift taken off | 4.03 ± 1.64 % | 8.46 ± 3.57 % |
| Creep compliance ΔD | 1.03 ± 0.42 GPa⁻¹ | 1.08 ± 0.45 GPa⁻¹ |
| σ/ε₀ (against the tensile E of 4.72 GPa) | 6.97 ± 1.55 GPa | 3.16 ± 0.86 GPa |
| Creep rate over the last half of the hold | 0.0030 ± 0.0092 ns⁻¹ | 0.0080 ± 0.0040 ns⁻¹ |
| Recovered 2.5 ns after unloading | 0.50 ± 0.36 | 0.42 ± 0.15 |
| Creep strain, networks 1, 2, 3 | 3.4, 1.6, 7.1 % | 15.3, 6.9, 3.2 % |
| Recovered, networks 1, 2, 3 | 0.04, 1.21, 0.24 | 0.30, 0.71, 0.25 |
| Stress held, networks 1, 2, 3 | at target | 92.8, 85.4, 79.5 MPa |

The reference holds drifted by +0.49 % on average over the same 5 ns.

**How to read it:**
- **Creep is resolved** at both stresses: each creep strain is more than 2 SE above zero, and a few percent in 5 ns
  is well above the unloaded drift.
- **The stress held at 39.32 MPa but not at 78.64 MPa.** In networks 1 and 2 the mean σ_xx over the hold was 18 % and
  9 % above target: the barostat lags a box that is still extending fast, as a yielding one is. Those networks'
  strains belong to the stress they actually held, which is why the check names them.
- **0.6 of an MD yield is already flow.** σ/ε₀ at 78.64 MPa is well below the tensile modulus, so the network was
  creeping within the first 20 ps. For recoverable creep, start at 0.3 or lower.
- **Recovery is not determined:** both means are within 2 SE of one half, and the networks disagree widely. Network
  2 recovered more than all its creep (1.21) at 39.32 MPa: it shrank past its starting length, beyond what the
  reference drift accounts for.
- **Linearity is not determined.** The compliances at the two stresses agree (1.03 and 1.08 GPa⁻¹), but only
  because their errors are as large as the values.
- **No model fits:** neither Findley nor Burgers was determined on every network, so neither is reported; the strain
  curve is still shown.
- **Network-to-network scatter sets the SEs,** not the length of the run: network 1 crept 15 % at 78.64 MPa and
  network 3 only 3 %. Recovery and linearity need more networks or larger ones.

### Options and alternatives

- **Stress fractions:** lower fractions (0.1–0.3 of yield) for recoverable, possibly linear creep; several
  fractions for a stress dependence.
- **More or larger networks** for recovery and linearity; a longer hold changes less than more networks here.
- **A sourced yield** in `references.json` (`yield_stress`) instead of a tensile group, labelled with its source.
- **Temperature:** creep near Tg is faster and better resolved; set T with the network's Tg in mind.
- **Vitrimers:** run the creep with exchange on and off to see the exchange's flow.

## 13.24 Gas adsorption in silicalite-1: GCMC isotherms and where the gas sits

### Introduction

An adsorption isotherm gives how much gas a porous material holds at each pressure. It is the basic number for
gas separation (CO₂ capture, natural-gas upgrading), storage and catalysis, and it is how zeolites, metal–organic
frameworks and porous carbons are compared. The heat of adsorption says how strongly the gas binds, and a site map
says where it sits in the pores.

Systems you can study this way: rigid porous crystals (zeolites, MOFs, COFs) with small gases (CH₄, CO₂, N₂ and
other TraPPE molecules). For gases dissolved in polymers, see the gas-transport protocol (Chapter 7).

### The theory

**Grand-canonical Monte Carlo (GCMC).** The framework is held fixed and exchanges gas with a reservoir at a set
temperature and fugacity (from the pressure). Each step makes trial insertions, deletions, translations and
rotations of whole molecules, accepted with the Metropolis rule of the μVT ensemble; the mean number of molecules
is the loading at that pressure. Points at several pressures make the isotherm.

**The isosteric heat** q_st is computed from the fluctuations of N and the energy U at each pressure:
q_st = RT − (⟨UN⟩ − ⟨U⟩⟨N⟩) / (⟨N²⟩ − ⟨N⟩²), with a block-jackknife SE.

**Equilibration.** At high loadings few insertions are accepted, so a point can take many steps to settle. The
report compares each replica's two halves and flags those that differ by more than 2 SE.

**The site map** folds every molecule's centre into one unit cell, copies it by the crystal's symmetry operations
(found from the framework itself), and smooths the centres into a density; its maxima are the adsorption sites.

### What this example does

CH₄ at 308 K and CO₂ at 305 K in silicalite-1, the all-silica MFI zeolite, with the TraPPE-zeo framework (Bai,
Tsapatsis and Siepmann 2013, *J. Phys. Chem. C* 117, 24375) and TraPPE CH₄ and CO₂. The same paper's Supporting
Information tabulates its own simulated isotherms for these models, so the comparison checks MolForge's GCMC against
the published one for the same model, not the model against experiment.

- **The host:** van Koningsveld et al. 1987 (Pnma, a = 20.022, b = 19.899, c = 13.383 Å) in a 2 × 2 × 3 box,
  40 × 40 × 40 Å, so each width is above twice the 14 Å cutoff. The framework is rigid, and its own pairs are left
  out of the energy.
- **CH₄:** 8 pressures × 3 replicas, 20,000 steps each.
- **CO₂:** first 8 pressures × 3 replicas at 20,000 steps; from 1 bar up those had not settled (only 0.3 % of
  insertions accepted), so 1–30 bar were rerun with 60,000 steps, insertions and deletions weighted 15 : 5 over
  moves. The rerun's 15 runs took 16.5–23.4 h each, about 375 SUs for the job.

Each trial recomputes the whole system's energy with PPPM, so each point runs on one core: a bundle packs the points
and replicas one per core, 15 runs in one 16-core job here.

### How to do it

| Step | In the window | At the command line |
|---|---|---|
| The isotherm's runs, as a cluster bundle | — | `molforge sorption <folder> --framework MFI.cif --model trappe-zeo … --bundle` |
| Bring the results in | Analyze, **Open Job Folder…** on the returned bundle | `molforge sorption-import <folder> <bundle id>` |
| Points that have not settled | — | `molforge sorption-continue <folder> <bundle id>` |
| Where the gas sits | Analyze, **Property** tab, `show = site_map` (§9.11) | `molforge sorption-sitemap <bundle folder>` |

```
molforge sorption runs --framework MFI_vanKoningsveld1987.cif --model trappe-zeo --sorbate co2 --T 305 \
    --pressures 1,3,5,10,30 --replicas 3 --steps 60000 --exchanges 15 --moves 5 --sample 30 \
    --reference co2_305K_trappezeo.csv --bundle --cluster mycluster --account hpc_alloc_B
molforge sorption-import runs sorption-20261211-142413 --reference co2_305K_trappezeo.csv
molforge sorption-sitemap runs/results/sorption-20261211-142413 --pressure 1
```

**Size the bundle from cluster logs.** `--timing-from` sizes a new bundle from earlier runs' cluster logs. A local
pilot times a nearly empty framework, and here it projected half the real time.

### What came out

#### CH₄ at 308 K

![CH₄ in silicalite-1 at 308 K: MolForge (points, ± SE) against TraPPE-zeo's own isotherm (open squares)](img/ex-35-sorption-ch4.png)

| P (bar) | per unit cell | mol/kg | q_st (kJ/mol) | vs the paper |
|---|---|---|---|---|
| 0.3 | 0.945 ± 0.014 | 0.164 | 19.7 | −2.5 % |
| 1 | 2.68 ± 0.04 | 0.465 | 19.8 | −6.1 % |
| 3 | 6.22 ± 0.15 | 1.078 | 20.2 | −1.8 % |
| 5 | 7.95 ± 0.07 | 1.378 | 20.4 | −1.7 % |
| 10 | 10.32 ± 0.10 | 1.790 | 20.6 | −3.4 % |
| 20 | 12.57 ± 0.12 | 2.179 | 19.9 | −1.5 % |
| 30 | 13.48 ± 0.08 | 2.336 | 20.9 | −1.6 % |
| 50 | 14.46 ± 0.11 | 2.507 | 20.9 | −1.8 % |

The difference is interpolated on log P and log loading between the paper's points. These CH₄ runs used the COD
2300642 structure of silicalite-1 (the same cell as the paper's); a Widom Henry constant in the paper's own 1987
structure agreed with it within 1 % (ADR-0039 part 3).

#### CO₂ at 305 K

![CO₂ in silicalite-1 at 305 K, the rerun (points, ± SE) against TraPPE-zeo's own isotherm (open squares)](img/ex-36-sorption-co2.png)

| P (bar) | per unit cell | mol/kg | q_st (kJ/mol) | vs the paper |
|---|---|---|---|---|
| 1 | 7.38 ± 0.06 | 1.280 | 26.6 | −2.8 % |
| 3 | 11.55 ± 0.10 | 2.003 | 26.9 | −1.7 % |
| 5 | 13.28 ± 0.19 | 2.302 | 25.7 | +1.0 % |
| 10 | 14.80 ± 0.06 | 2.566 | 27.4 | −0.1 % |
| 30 | 16.45 ± 0.09 | 2.851 | 26.8 | (the paper stops at 18 bar) |

The first runs' 0.1 and 0.3 bar points, which had settled, were +1.4 % and −4.8 % from the paper.

**How to read it:**
- **Agreement:** every point is within 3.4 % of the paper except CH₄ at 1 bar (−6.1 %). MolForge sits slightly
  below the paper almost everywhere.
- **Equilibration:** the report flags CH₄ at 3, 5 and 30 bar and CO₂ at 3, 10 and 30 bar. In each case it is one
  replica of three drifting up or down while the other two pass and agree with it: slow fluctuation, not a rising
  loading. `sorption-continue` carries such points on; these did not need it.
- **The isosteric heat** is about 20 kJ/mol for CH₄ and 26–27 kJ/mol for CO₂. MolForge takes the fluctuations
  inside each checkpoint chunk and fixes the PPPM grid in the inputs: LAMMPS re-sizing PPPM between chunks shifts
  the framework's energy by a constant (1805 kcal/mol in one CO₂ run), which would otherwise wreck q_st (ADR-0039
  part 5).

#### Where the CO₂ sits

![The CO₂ site map at 1 bar: the density of CO₂ centres in one unit cell, projected along a, b and c, with the framework's Si atoms (white) and the densest sites numbered](img/ex-37-sorption-sitemap.png)

- **Viewed along b** (centre panel): the straight channels run along b, so they show as the round spots at
  (a, c) = (0, ½) and (½, 0).
- **Site 1** (0.99, 0.51, 0.50) ×4 is the densest at 1 bar: on a straight channel's axis, midway between two
  channel intersections, with 20 % of the molecules within 1.5 Å.
- **Site 2** (0.27, 0.75, 0.36) ×4 lies in the y = ¾ mirror plane, which holds the sinusoidal channels: 14 %.
- **At 3–30 bar** the same sets lead.
- **The populations are rough** for these runs, and the report says so: the map is built from each run's final
  configuration and last checkpoint, 6 configurations and 526 molecules at 1 bar. Runs that save frames (200
  configurations each, the default now) give a full map.

### Options and alternatives

- **Other frameworks:** any CIF of a rigid framework with a supported model; other TraPPE sorbates.
- **More steps or a different move mix** (`--steps`, `--exchanges`, `--moves`) for dense loadings, where few
  insertions are accepted.
- **`molforge henry`** gives the Henry constant at low loading by Widom insertion into the empty host, without a
  full isotherm; with helium, the void fraction and pore volume.
- **`--reference`** lays a measured or published isotherm beside the result, with the difference at each point.
- **Flexible frameworks** and mixtures are not covered by this protocol.

## 13.25 A random copolymer: P(S‑co‑nBA), Tg across the composition and χ of the blend

### Introduction

Copolymerising two monomers tunes a polymer between its homopolymers' properties: a hard and a soft monomer give a
copolymer of intermediate Tg, the basis of acrylic coatings, adhesives and impact modifiers. Whether two polymers
mix in a blend is set by the Flory–Huggins χ: χ near or below zero mixes, positive χ above a small threshold
separates. Styrene (S) and n-butyl acrylate (B) are the textbook pair: their homopolymers' measured Tg are about
373 K and 219 K (typical handbook values).

Systems you can study this way: random, alternating, block, gradient and graft copolymers of any monomers with two
attachment points (§3.7); χ of any pair of polymer melts.

### The theory

**The Fox equation** predicts a random copolymer's Tg from its homopolymers': 1/Tg = w_S/Tg,S + w_B/Tg,B, with
weight fractions w. Deviations above or below it point to sequence or interaction effects.

**Tg from a cooling scan** (§13.10): the specific volume against T on cooling, two lines fitted, Tg where they meet.
MD cools about 10¹¹ times faster than a lab scan, so simulated Tg runs high; compare copolymers with Fox using the
simulated homopolymer Tg.

**χ from mixing energies.** The energy of mixing per volume, Δe_mix, is the blend's cohesive energy against the
volume-weighted pure melts' (§13.17): Δe_mix = φ_A CED_A + φ_B CED_B − CED_blend. Then
χ = Δe_mix V_ref / (R T φ_A φ_B), with V_ref the geometric mean of the
two repeat units' molar volumes. This χ is purely energetic. The solubility-parameter route,
χ_δ = V_ref (δ_A − δ_B)² / RT, is always ≥ 0 and blind to specific interactions; it is reported beside the
mixing-energy χ, not instead of it.

**Charges for any sequence.** One RESP fit per monomer, on its homopolymer trimer, keeps every sequence neutral. A
**junction check** fits the cross-trimers (B‑S‑B, S‑B‑S) and reports how much the middle unit's charges shift.

### What this example does

- Builds PS, PnBA and random copolymers at 25, 50 and 75 % styrene: 10 chains of 30 units each, atactic, GAFF2 with
  RESP charges; the junction check on both cross-trimers.
- Runs melt densities at 450 K and Tg scans (heat to the top, hold 350 ps, cool in 10 K steps of 200 ps, 50 K/ns),
  three replicas each, 16 cores on the cluster; each scan 3.3–4.7 h, 57–61 SUs per replica.
- Computes χ of 25 % and 50 % PS/PnBA blends from 5 ns melt runs at 450 K (a frame every 10 ps).

### How to do it

| Step | In the window | At the command line |
|---|---|---|
| Build the chains and pack the melt | **Build › Copolymer…** | `molforge copolymer <project> --monomer ... --random ...` |
| Melt densities at 450 K, three replicas | Property protocol › **Density**, **Export Bundle** | `molforge property export <project> density` |
| Tg scans, three replicas | Property protocol › **Tg scan**, **Export Bundle** | `molforge property export <project> tg_scan` |
| Bring the results in and read them | Jobs, **Fetch Finished Jobs**; Analyze, **Property** tab | `molforge fetch <project>`, `molforge property analyse <project> <group>` |
| Check that χ can be resolved | (command line) | `molforge chi-check …` (§7.8) |
| χ of the blends | (command line) | `molforge chi --a A --b B --blend BLEND ...` |

The monomers are written with their two attachment points:

```
molforge copolymer psba50 --monomer "S=[*:1]CC([*:2])c1ccccc1" --monomer "B=[*:1]CC([*:2])C(=O)OCCCC" \
  --random "S=0.5,B=0.5" --units 30 --chains 10 --tacticity atactic --charges resp --allow-analogs --temperature 450
molforge chi --a ps --b pnba --blend blend25 --blend blend50
```

- **Reuse charges:** the other four systems took the 50 % build's fits (`--charges-from psba50`), so they needed no
  QM of their own.
- **Atom types at the junctions** come from typing the cross-trimers B‑S‑B and S‑B‑S.
- **Junction check on the cluster:** S‑B‑S's optimisations took over 6 h here, so they ran as a QM bundle (7 SUs
  projected), and `molforge copolymer-check psba50 --qm S-B-S=<returned folder>` finished the fit here.
- **Analog parameters:** the acrylate ester needs one parmchk2 analog improper, so `--allow-analogs` is required
  (§3.7); the force-field report lists it.
- **Set each scan's range from the expected Tg,** starting at least 100 K above it (below).

### What came out

#### The chains

Each chain draws its own sequence, saved in `system/sequence.json`. The compositions came out at 25.7, 51.3 and
75.7 % styrene, each within the expected scatter (± 2.5 % at 25 and 75 %, ± 2.9 % at 50 %).

| Cross-trimer | Middle unit | Largest charge shift | Mean shift | Unit dipole, homopolymer → junction |
|---|---|---|---|---|
| B‑S‑B | styrene | 0.35 e (atom 1) | 0.05 e | 0.18 → 1.25 D |
| S‑B‑S | n-butyl acrylate | 0.15 e (atom 6) | 0.03 e | 1.71 → 1.93 D |

The mean shifts are small, but a styrene unit between two acrylates carries a clearly larger dipole than in PS. The
copolymers keep the homopolymer charges; this is the size of what they leave out.

![The 50 % copolymer box in Build: ten 30-unit chains as packed](img/ex-38-psba50-box.png)

*The box (1, 2) is the 50 % system as packed. The Molecule card (3) shows one of its chains (542 atoms); the box
card (4) gives the whole box, 5550 atoms in a 60.11 Å cell.*

#### Tg across the composition

![The 50 % copolymer's Tg scan in Analyze: replica 1's specific volume against temperature, with its bilinear fit](img/ex-39-psba50-tg.png)

*The Property tab (1) draws the replica opened, replica 1: its specific volume at each step and its bilinear fit,
393 K (2). The card names the module and the group (3) and the version shown (4). The report (5) gives the
group's Tg over the three replicas, 411 ± 13 K, both expansion coefficients, and the range each was fitted over;
the analysis settings (6) are below it.*

| System | Styrene (mol %) | Tg, mean ± SE (K) | Replicas (K) | Fox, simulated ends (K) | Fox, measured ends (K) | Scanned (K) |
|---|---|---|---|---|---|---|
| PS | 100 | 451 ± 14 | 424, 460, 470 | | 373 (measured) | 540 → 300 |
| 75 % | 75.7 | 427 ± 16 | 432, 452, 397 | 370 | 311 | 540 → 300 |
| 50 % | 51.3 | 411 ± 13 | 393, 437, 404 | 318 | 271 | 520 → 280 |
| 25 % | 25.7 | 270 ± 31 | 212, 278, 320 | 280 | 241 | 410 → 170 |
| PnBA | 0 | 253 ± 12 | 246, 277, 237 | | 219 (measured) | 390 → 150 |

Weight fractions of styrene: 0.717, 0.461 and 0.219 for the three copolymers. "Simulated ends" puts the simulated
PS and PnBA Tg in Fox; "measured ends", the measured ones.

**How to read it:**
- **Simulated Tg runs high,** as expected at 50 K/ns: PS by 78 K and PnBA by 34 K. Compare the copolymers with Fox
  from the simulated ends.
- **The order follows the composition,** from PS at 451 K down to PnBA at 253 K, but neighbouring systems are not
  resolved from each other: 75 % and 50 % differ by 16 ± 21 K.
- **25 % agrees with Fox** (270 ± 31 K against 280 K). **50 % and 75 % sit above it,** by 93 K and 57 K, more than
  2 SE each. MolForge's checks flag nothing in those runs; this example does not show why.
- **The scan window moves Tg when the kink is weak.** Scans of the 50 % and 75 % systems that started lower
  (440 → 200 K and 480 → 240 K) gave 385 ± 8 K and 393 ± 27 K: their rubbery lines spanned only a few points, and
  the report's "Tg over the fit ranges tried" ran from 235 to 420 K for the 50 % system. Where both scans covered
  the same temperatures they gave the same densities. The copolymers' glass and rubber slopes differ by only a
  factor of about 1.4 (1.8 for PS), so the fitted Tg rests on which points the fit uses. The table shows the
  rescans, which start at least 100 K above Tg. Look at that range in the report before trusting a copolymer Tg.

#### χ of PS/PnBA blends

| | 25 % PS blend | 50 % PS blend |
|---|---|---|
| Volume fraction of PS | 0.249 (3 + 7 chains) | 0.482 (6 + 5 chains) |
| Mixing energy Δe_mix | −1.4 ± 2.7 J/cm³ | +1.8 ± 2.7 J/cm³ |
| χ at V_ref 123.3 cm³/mol | −0.25 ± 0.47, not resolved | +0.24 ± 0.36, not resolved |

The pure melts gave CED 187.3 ± 2.6 J/cm³ (PS) and 170.7 ± 0.6 J/cm³ (PnBA), densities 0.959 and 0.915 g/cm³, and
χ from their solubility parameters 0.013 ± 0.004.

**How to read it:**
- **χ is not resolved at this size.** A χ of 0.03 is a mixing energy of only 0.23 J/cm³ at 50/50, against SEs of
  2.7 J/cm³. `molforge chi-check` predicts this from the pure melts alone: three replicas of these boxes resolve only
  |χ| above about 0.5. Run it before exporting blends.
- **No 75 % blend is reported:** its runs crashed in the compression stage, and `chi-check` predicts ± 0.5 for it
  as well.
- **The δ route gives a number, but only half the story:** 0.013 is always ≥ 0 and blind to specific interactions.
- **One tangled pair in the PS and 75 % S boxes:** these boxes were built before the tangle check (§3.7). Each has
  two phenyl rings, three units apart in one chain, threaded through each other (ring bonds 2.0–2.6 Å), in every
  replica. That is one locked pair of 150 in PS, and the blends are clean. The CED counts only intermolecular energy,
  and an intrachain pair cancels exactly in it, so χ is unaffected apart from local packing. Rebuild the boxes now and
  the builder embeds such a chain again.

### Options and alternatives

- **Other architectures:** alternating, block, gradient and graft copolymers from the same builder (§3.7), with
  per-chain sequences.
- **Junction charges:** the junction check reports the shift; the copolymers keep homopolymer charges by design.
- **Slower cooling or more replicas** to resolve neighbouring compositions' Tg.
- **χ for strongly interacting pairs** (|χ| ≥ 0.5 at this size) or larger boxes and more replicas, sized by
  `chi-check` before any export.
- **Three compositions** are the default for χ; drop the ones `chi-check` says cannot be resolved.

## 13.26 Coarse-graining: natural rubber and polystyrene, long chains, entanglements and an NR/PS blend

### Introduction

An atomistic melt of ten 40-unit chains stops at a few nanometres and a few nanoseconds. Chain size of long chains,
entanglement and blend structure sit beyond that. A coarse-grained (CG) model replaces groups of atoms by beads,
fitted so that the beads keep the atomistic melt's structure; it then runs boxes of 20,000–200,000 beads on a PC.
Dissipative particle dynamics (DPD) goes one step further: soft beads that each stand for a fixed volume, used
here to look at whether natural rubber (NR) and polystyrene (PS) mix.

Systems you can study this way: any linear homopolymer melt that a mapping covers (built in: polyisoprene, PS in
two resolutions, the EGDGE–HMDA epoxy network; your own mapping as a .json file); blends of two polymers by DPD.

### The theory

**Iterative Boltzmann inversion (IBI).** The bonded potentials are the Boltzmann inverses of the atomistic
distributions, U(x) = −kT ln P(x). The pair potentials start from −kT ln g(r) and are refined until the CG run's
g(r) matches the atomistic one: U_{i+1} = U_i + α kT ln(g_i/g_target) (Reith, Pütz and Müller 2003). A pressure
ramp keeps the pressure at the target.

**Two models.** Matched RDFs fix the pair potential (Henderson's theorem), so its long-range tail can match the
pressure or the compressibility, not both. MolForge fits a **constant-pressure** model and, from it, a
**fixed-density** model that matches the small-angle S(q) and hence κ_T (Kirkwood–Buff IBI in spirit). Use the
first for NPT and density, the second for big melts, scattering and blends at the atomistic density.

**Long chains.** In a melt, chains are ideal beyond a few units, so chains grown bead by bead from the model's own
bond, angle and dihedral distributions start near their equilibrium size (Auhl et al. 2003). Their size is compared
with ⟨R²⟩₀/M measured by SANS (Fetters et al. 1994).

**Entanglement.** Primitive path analysis (Everaers et al. 2004) fixes the chain ends, shrinks the bonds to zero
length and keeps chains from crossing. The chains contract to their primitive paths, whose length gives the
entanglement spacing N_e and M_e.

**DPD.** Soft beads at ρ = 3 per r_c³ with a_ii = 25 k_BT (Groot and Warren 1997); unlike pairs repel more,
a_ij = 25 + χ_bead/0.286, which sets the Flory–Huggins χ per bead. Chains are joined by springs. A symmetric blend
of N-bead chains is unstable when χN > 2. Below that, its composition structure factor follows the random-phase
approximation (RPA): 1/S(q) = 1/(φN_A g_D(q²Rg_A²)) + 1/((1 − φ)N_B g_D(q²Rg_B²)) − 2χ, with g_D the Debye
function.

### What this example does

- **NR (cis-1,4-polyisoprene):** builds an atomistic melt of 10 chains × 40 units by the chain walk (GAFF2, RESP),
  runs it 4 ns NPT at 298 K on this PC, maps it to one bead per isoprene unit, and fits both CG models.
- **PS:** takes the PS melt of §13.25 (10 chains × 30 units, 450 K) and maps it 2:1 (a backbone bead and a phenyl
  bead per unit, after Harmandaris et al. 2006).
- Checks each model against its atomistic run: structure, chain size, density, κ_T.
- Grows big melts: NR 100 chains × 200 units (20,000 beads), PS 64 chains × 400 units (51,200 beads), runs them
  2 ns and 1 ns, and measures chain size and M_e.
- Takes χ of NR/PS at 450 K from the two melts' solubility parameters and runs an NR/PS blend by DPD at two chain
  lengths, χN 1 and 4, on either side of the spinodal at χN = 2.

### How to do it

Every step is a command (Chapter 11, §11.11), and **Build › Mesoscale (Coarse-Graining)…** runs the same commands
in a window. In the window:
1. Set the working folder at the top. Relative paths in the forms are read from it.
2. Pick the step on the left (Targets, Fit, Check, Scattering, Big melt, Entanglements, Back to atoms, DPD blend).
3. Fill its form. The fields are the command's own options, with the same defaults; hover over one for its help.
4. Press **Run**. The line under the form is the command it runs: **Copy** it to run the step in a terminal or on
   another machine.

The output streams into the log. **Cancel** stops the step and the LAMMPS run it started. Each step writes its
folder, which the next step reads.

| Step | Command |
|---|---|
| Build the atomistic NR melt (chain walk, melt placement) | `molforge polymer nr --repeat "[*:1]C/C=C(C)\C[*:2]" --units 40 --chains 10 --temperature 298 --npt-ps 4000` |
| Run it on this PC | `molforge run nr` |
| Map it to beads and store the targets | `molforge cg-target nr/jobs/<job> nr_cg --mapping polyisoprene-1 --frames 2000: --T 298` |
| Fit the constant-pressure model | `molforge cg-ibi nr_cg --cores 2` |
| Check it | `molforge cg-check nr_cg --cores 2` |
| Fit the fixed-density model from it | copy `nr_cg` to `nr_cg_fd`, then `molforge cg-ibi nr_cg_fd --fixed-density --from 9 --iterations 60 --cores 2` |
| Check it, with its scattering | `molforge cg-check nr_cg_fd --cores 2`, `molforge cg-saxs nr_cg_fd --compare` |
| A big melt | `molforge cg-melt nr_cg_fd nr_melt --chains 100 --units 200 --run-ps 2000 --dump-ps 20 --cores 3 --ref-r2m 0.679` |
| Entanglement | `molforge cg-ppa nr_melt --sigma 2 --ref-me 2347` (and `--sigma 3`, `--sigma 4`) |
| χ for the blend | `molforge chi --a nr450 --b ps --temperature 450 --unit-mass-a 68.119` |
| Back to atoms (a test melt of 20 chains × 100 units) | `molforge cg-backmap nr_melt_test nr_melt_aa --cores 6` |
| The DPD blend | `molforge cg-dpd nrps400 --chi 0.0099 --v-ref 96.7 --names NR,PS --beads 400 --cores 3` |
| The big blend, inputs for a cluster | `molforge cg-dpd nrps40 --chi 0.0099 --v-ref 96.7 --names NR,PS --beads 400 --box 40 --steps 2500000 --dump-every 50000 --no-run` |
| Its report, after the run (the job's dump copied in as `dpd.dump`, its log as `log.lammps`) | `molforge cg-dpd-report nrps40` |

PS follows the same steps with `--mapping polystyrene-2` on the §13.25 PS melt, `--T 450` and `--ref-r2m 0.434`.
`nr450` is the NR melt run at 450 K, so that both solubility parameters are at the blend's temperature.

The `--from 9` is the constant-pressure fit's converged iteration (`cg-ibi` prints it). Run `cg-saxs --compare` on
the constant-pressure model too: it shows how far its κ_T is off.

### What came out

#### The CG models

| Model | RDF RMS | Rg CG / atomistic (Å) | κ_T CG / atomistic (GPa⁻¹) | P at the atomistic volume |
|---|---|---|---|---|
| NR constant pressure (iteration 9) | 0.009 | 16.6 / 16.4 | 3.17 / 0.58 | 40 atm (density 0.871 vs 0.888) |
| NR fixed density (iteration 43) | 0.017 | 16.2 / 16.4 | 0.69 / 0.58 | 12,500 atm |
| PS constant pressure | 0.007–0.017 | 12.5 / 11.1 | 3.85 / 1.57 | ≈ 1 atm (density 0.951 vs 0.954) |
| PS fixed density | 0.008–0.014 | 12.0 / 11.1 | 1.71 / 1.57 | 3,377 atm |

**How to read it:**
- **Both models keep the structure.** The constant-pressure models are 2.5–5× too compressible, a known limit of
  IBI with a pressure correction. The fixed-density models fix that, at the cost of a large pressure at the
  atomistic volume. That pressure is why MolForge refuses an NPT run with them.
- **The PS small-angle intensity** at q = 0.167 Å⁻¹: 0.066 cm⁻¹ (fixed density) and 0.162 (constant pressure),
  against 0.052 atomistic.

#### Long chains and entanglement

| Melt | ⟨R²⟩/M CG (Å² mol/g) | Fetters 1994 | M_e by PPA, σ = 2 / 3 / 4 Å (g/mol) | Fetters M_e |
|---|---|---|---|---|
| NR, 100 × 200 units, 298 K | 0.748 ± 0.055 | 0.679 | 2,030 / 1,560 / 1,190 | 2,347 |
| PS, 64 × 400 units, 450 K | 0.353 ± 0.037 | 0.434 (413 K) | 10,520 / 9,560 / 8,440 | 13,309 |

**How to read it:**
- **NR chain size is within 10 % of the measurement.** ⟨R²(n)⟩/n levels off at about 50 Å² per unit from n ≈ 12,
  and the first and last fifth of the run agree within 2 %.
- **PS chains are 19 % too compact,** and that comes from the atomistic model, not the walk: walked 30-mers give
  Rg² 136 Å² against the atomistic melt's 124 Å². A CG model inherits its atomistic model's chain statistics, so
  check the atomistic chain size first.
- **M_e depends on the WCA diameter σ,** because a thicker chain makes the primitive path longer. Quote M_e with σ.
  The thinnest chains come closest: NR 14 % and PS 21 % below Fetters' values. Fetters define M_e = 4ρRT/(5G_N⁰);
  without the 4/5, measured values are 25 % higher.

#### χ and the NR/PS blend

`molforge chi` without a blend gives χ from the two melts' solubility parameters at 450 K: NR δ 14.30 MPa^½ (CED
204.6 ± 3.2 J/cm³), PS δ 13.68 (187.3 ± 2.6), **χ_δ = 0.0099 ± 0.0047** at V_ref 96.7 cm³/mol. One DPD bead stands
for V_ref, so χ_bead = χ_δ and r_c = 7.84 Å.

MolForge's own coexistence runs of A/B monomers give χ/Δa = 0.282 at Δa = 15 (0.268 at Δa = 10, where the box is
too short for the interfaces), against Groot and Warren's 0.286 ± 0.002 for monomers at ρ = 3 (their Eq. 24). For
chains of 2–10 beads they found χ/Δa = 0.306 ± 0.003 (Eq. 27), about 7 % higher, but keep 0.286 as the mapping;
MolForge does the same, so the chains' effective χ may be up to 7 % above the target.

The blends, 20³ r_c (24,000 beads), 200,000 steps at T* 1.03, S(q) on the box's lowest wave vector (q = 0.314 r_c⁻¹):

| Chains | χN | Rg (r_c) | S measured | ideal mixing | RPA | χ_fit |
|---|---|---|---|---|---|---|
| 100 beads | 0.99 | 4.17 | 16.4 | 15.2 | 21.8 | 0.002 |
| 400 beads | 3.98 | 8.22 | 54.0 | 25.5 | 51.8 | 0.010 |

**How to read it:**
- **The N = 400 blend follows the RPA** at its lowest q (χ_fit 0.010 against the 0.0099 set). The N = 100 blend,
  far below the spinodal, is close to ideal mixing; its χ is too small to resolve.
- **The box is too small to de-mix.** χN = 4 is twice the spinodal, but the RPA goes unstable only at q Rg ≲ 1.5,
  and this box's lowest q gives q Rg = 2.6. To see de-mixing, the box edge must be at least about 4 Rg: 40 r_c for
  these chains (192,000 beads, about two days on a PC; export it with `--no-run` for a cluster).

The N = 400 blend in a 40³ r_c box (192,000 beads), 100,000 τ (4,000 τ here, the rest on 32 cluster cores in 7.8 h),
T* 1.028. `cg-dpd-report` on the second half (25 frames):

| q (r_c⁻¹) | q Rg | wave vectors | S measured | ideal mixing | RPA | χ_fit |
|---|---|---|---|---|---|---|
| 0.157 | 1.3 | 6 | 139 | 60 | unstable | 0.0047 |
| 0.222 | 1.9 | 12 | 75 | 41 | 230 | 0.0055 |
| 0.272 | 2.3 | 8 | 59 | 31 | 80 | 0.0078 |
| 0.314 | 2.6 | 6 | 32 | 24 | 48 | 0.0048 |
| 0.351 | 2.9 | 24 | 26 | 20 | 34 | 0.0052 |
| 0.385 | 3.2 | 24 | 24 | 17 | 26 | 0.0086 |
| 0.444 | 3.7 | 12 | 14 | 13 | 18 | 0.0009 |
| 0.483 | 4.0 | 54 | 11 | 11 | 15 | 0.0003 |

Chains: D 8.5 × 10⁻⁴ r_c²/τ, so Rg²/D = 83,000 τ; the run spans 1.16 diffusion times. Against time, S on the lowest
wave vectors went from 50 (τ 4,000) to 210 (τ 100,000), and the spread of the NR fraction over 5 r_c blocks from
0.144 to 0.173 (local fractions 0.02–0.98).

**How to read it:**
- **The blend is de-mixing, slowly.** The lowest mode, the only one the RPA calls unstable, holds S 2.3 times ideal
  over the second half and is still growing; so is the composition spread. A blend that had settled would keep
  both flat.
- **It is early.** In 1.16 chain diffusion times the domains have not coarsened to the box: the local fractions
  reach 0.02 and 0.98, but the spread (0.17) is far from that of two separated phases (close to 0.5: Flory–Huggins puts the
  coexisting fractions at 0.02 and 0.98 for χN 4). Reaching
  that takes several more diffusion times: several times this run.
- **χ from the stable shells is uncertain by a factor of about two.** Where the RPA is stable (q Rg 1.9–4),
  χ_fit is 0.0003–0.0086 against the 0.0099 set; S on each shell is uncertain by tens of percent, and at high q a
  10 % error in S moves χ_fit by 0.004. The 20³ box's single χ_fit of 0.010 sat inside the same scatter.
- **χ_δ is enthalpic only and always ≥ 0.** Whether NR and PS separate in this model depends only on the size of
  that χ; specific interactions that would lower it are not in it.

### Options and alternatives

- **Your own mapping:** a .json file of SMARTS rules to beads (`cg-target --mapping`), for any linear polymer.
- **Transferability:** `cg-check --potentials` runs a model fitted on one system on another with the same mapping
  (a second network, another temperature).
- **Networks:** the cured epoxy maps with `egdge-hmda`. `cg-melt` builds linear chains only, so a network's CG
  model runs on the mapped network.
- **Neutron contrast:** `cg-saxs --radiation neutron --deuterate` for SANS of blends.
- **χ from a blend run** (mixing energies, §13.25) where it can be resolved, instead of χ_δ.
- **Other blends:** `cg-dpd --beads 200,400 --phi 0.3` for unequal chains or an off-critical blend.
- **Back to atoms for production:** `cg-backmap` writes `relaxed.data` after 100 ps of NPT. In the NR test (20
  chains × 100 units, 26,040 atoms) the chains kept their size (⟨R²⟩/M 0.716 → 0.737 Å² mol/g), every bonded
  distribution matched the atomistic run to 0.91 or better, and the density was 0.877 g/cm³ against 0.885 and still
  rising. In the PS test (16 chains × 100 units of the 2:1 model, 25,632 atoms, relaxed at 450 K) ⟨R²⟩/M went
  from 0.374 to 0.378, every bonded distribution matched to 0.93 or better, and the density was 0.945 against
  0.947. Run a production NPT on it before measuring anything that depends on the density.
