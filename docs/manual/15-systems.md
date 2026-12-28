# 15. Systems MolForge can run

This chapter lists the kinds of system you can build, type and run in MolForge, grouped by class. For each one it
gives the builder, the force fields that apply, the properties you can measure on it, and where the manual shows it.
Each row with a § is covered there or in a worked example.

Every class runs in LAMMPS, on this PC or on a cluster (Chapter 8). The MD itself is not limited to these lists: any
system you can write as a LAMMPS data file with a force field MolForge supports can be opened (§3.5) and run with
the stages of Chapter 7. The rows below are the ones MolForge builds, types and checks for you.

[15.1 Molecules and molecular liquids](#151-molecules-and-molecular-liquids) ·
[15.2 Mixtures, solutions and electrolytes](#152-mixtures-solutions-and-electrolytes) ·
[15.3 Water and solvation](#153-water-and-solvation) ·
[15.4 Polymer melts and glasses](#154-polymer-melts-and-glasses) ·
[15.5 Copolymers and blends](#155-copolymers-and-blends) ·
[15.6 Crosslinked networks (thermosets)](#156-crosslinked-networks-thermosets) ·
[15.7 Vitrimers and dynamic networks](#157-vitrimers-and-dynamic-networks) ·
[15.8 Molecular and organic crystals](#158-molecular-and-organic-crystals) ·
[15.9 Inorganic crystals and minerals](#159-inorganic-crystals-and-minerals) ·
[15.10 Carbon materials](#1510-carbon-materials) ·
[15.11 Surfaces and interfaces](#1511-surfaces-and-interfaces) ·
[15.12 Porous materials and gases](#1512-porous-materials-and-gases) ·
[15.13 Coarse-grained and mesoscale systems](#1513-coarse-grained-and-mesoscale-systems) ·
[15.14 Reactive and machine-learned potentials](#1514-reactive-and-machine-learned-potentials) ·
[15.15 Quantum calculations that feed MD](#1515-quantum-calculations-that-feed-md) ·
[15.16 What MolForge does not cover](#1516-what-molforge-does-not-cover)

## 15.1 Molecules and molecular liquids

**Build:** a SMILES, the library, the 2D sketcher, drawing in 3D, or a file (§3.1–3.5); then **Pack Box** (Chapter 5).
**Force fields:** GAFF2 or GAFF with RESP charges (the default), OPLS-AA (foyer or LigParGen), PCFF, COMPASS (a typed
file), UFF, DREIDING (§4.1–4.11).

| System | Examples | Properties | Where |
|---|---|---|---|
| Neutral organic liquids | methyl methacrylate, ethanol, glycidyl methyl ether, DGEBA | density, CED and δ, thermal expansion, D, η, κ, ε, γ, S(q) | §13.1, §13.3, §13.17–13.19 |
| Ions and charged molecules | acetate from a file | charges fitted on the ion | §13.2 |
| Liquids with elements GAFF2 lacks | silicones and other main-group molecules | as above, with UFF or DREIDING (QEq or RESP charges) | §4.11 |
| Monomers, crosslinkers and hardeners | epoxies, amines, thiols, isocyanates, dioxaborolanes | as above; also the inputs of Chapter 6 | §6.2 |
| Single molecules in vacuum | any of the above | geometry optimisation; QM energies and charges | §3.6, §4.5 |

Liquid properties come with a check against measured values where MolForge holds them (**Liquid validation**, §7.8).

## 15.2 Mixtures, solutions and electrolytes

**Build:** **Pack Box** with several species, counts or a composition (§5.1–5.5). MolForge refuses a box that mixes
force fields that do not belong together (§5.4).

| System | Examples | Properties | Where |
|---|---|---|---|
| Binary and multicomponent liquid mixtures | ethylene carbonate + dimethyl carbonate | density, mixing, D of each species, η | §13.5, §7.8 |
| Battery electrolytes | LiPF₆ in carbonate solvents (LP57): OPLS-AA solvents, Åqvist Li⁺, rigid PF₆⁻ | ionic conductivity, D of each ion, η | §7.8 (Ionic conductivity) |
| Salts and ions from your own parameter file | any ion given as a species file | as above | §7.8 |
| Solutes in solvents | small molecules in water or an organic liquid | solvation free energy (water), D | §7.8 |

## 15.3 Water and solvation

| System | Examples | Properties | Where |
|---|---|---|---|
| Liquid water | TIP3P (rigid, with SHAKE) | density, D, ε, γ | §5.3 |
| Aqueous solutions | organics in TIP3P water | hydration free energy ΔG (decoupling + BAR, 3 replicas) | §7.8 (Hydration free energy) |
| Water against a surface | water on hydroxylated silica | density profile, work of adhesion | §13.6, §13.16 |

## 15.4 Polymer melts and glasses

**Build:** **Build › Polymer** from a repeat unit or the library: tacticity, end caps, chain length, number of
chains (§3.7). Long chains are built as random walks, so their size starts near the unperturbed value. Charges come
from an oligomer, so every chain length is neutral (§4.8).

| System | Examples | Properties | Where |
|---|---|---|---|
| Amorphous homopolymer melts | poly(ethylene oxide), polystyrene, poly(n-butyl acrylate), PMMA, natural rubber (cis-polyisoprene), PDMS | density, Tg (cooling scan), thermal expansion, CED, Rg, Ree, C∞, D, S(q) | §13.4, §7.8 |
| Polymer glasses | any melt cooled below Tg | Tg, α in glass and rubber, tensile test, elastic constants, creep | §7.8 |
| Polymers with functional side groups | PMMA with pendant dioxaborolanes | as above; the precursor of a vitrimer | §6.7 |
| Polymers with gases dissolved | O₂, N₂, CO₂, CH₄ in natural rubber | solubility S (Widom), diffusion D, permeability P, Arrhenius fits | §9.11 (Gas transport) |
| Large equilibrated atomistic melts | natural rubber and polystyrene rebuilt from coarse-grained chains | as melts | §13.26 (backmapping) |

## 15.5 Copolymers and blends

**Build:** **Build › Copolymer** (§3.7, Copolymers). Each chain draws its own sequence.

| System | Architectures | Properties | Where |
|---|---|---|---|
| Statistical copolymers | random (Bernoulli), terminal model from reactivity ratios | Tg against composition, density | §13.25 |
| Sequence-defined copolymers | alternating, any repeat pattern, explicit sequences | as above | §3.7 |
| Block copolymers | diblock, triblock and more (`A:50,B:50`) | as above | §3.7 |
| Gradient copolymers | composition changing from head to tail | as above | §3.7 |
| Graft copolymers | side chains on a grafting monomer (`[*:3]`) | as above | §3.7 |
| Polymer blends | P(S-co-nBA) blends, PS/PnBA, NR/PS | Flory–Huggins χ (mixing energy and solubility parameters) | §13.25, §7.8 (Miscibility) |

## 15.6 Crosslinked networks (thermosets)

**Build:** **Build › Crosslinked Network** from a recipe, with fix bond/react or the Monte Carlo engine, to a target
conversion (Chapter 6). The cure can run on a cluster (§6.5).

| System | Examples | Properties | Where |
|---|---|---|---|
| Epoxy–amine networks | DGEBA + DETDA, EGDGE + HMDA, DGEBA + DDM | conversion, gel point, crosslink density, Tg, thermal expansion, tensile test, elastic constants, creep, shape memory | §13.7, §13.10, §13.15, §13.23 |
| Networks from other chemistries | thiol–epoxy, imine, thiol–ene, urethane, vinylogous urethane, furan–maleimide | as above | §6.2 |
| Your own reaction | any reaction defined by picking the reacting atoms | as above | §6.6 |
| Networks cured against a surface | epoxy on silica, on cellulose, on graphite | interface properties (§15.11) | §13.16, §13.20, §13.21 |
| Thermal degradation of a network | DGEBA/DETDA with ReaxFF | products and mass loss against temperature | §7.8 (Thermal degradation) |

## 15.7 Vitrimers and dynamic networks

**Build:** a recipe with an exchange reaction (§6.2, §6.7). Exchange runs inside the property protocols, with a
probability per attempt and, optionally, an activation energy from a measurement.

| Exchange chemistry | Kind | Where |
|---|---|---|
| Disulfide metathesis | associative | §13.8, §13.11 |
| Thiol–disulfide exchange | associative | §6.2 |
| Transesterification | associative | §6.2 |
| Transimination and imine metathesis | associative | §6.2 |
| Thiol–thioester exchange | associative | §6.2 |
| Transcarbamoylation | associative | §6.2 |
| Vinylogous urethane transamination | associative | §6.2 |
| Dioxaborolane metathesis (PMMA V1, Röttger 2017) | associative | §6.7 |
| Diels–Alder / retro-Diels–Alder | dissociative | §6.2 |

**Properties:** stress relaxation (exchange off against on), exchange rate against temperature (Arrhenius), welding
of two slabs, topology conservation (§13.11–13.13). Only the dioxaborolane exchange has run a full exchange hold
so far. For any other chemistry, run a 20 ps hold on this PC first (§6.7, Limits on one-step exchanges).

## 15.8 Molecular and organic crystals

**Build:** **Build › Crystal** from a CIF; supercells with their strain reported; **Cleave Surface**; **Stack
Layers** (§3.9).

| System | Examples | Properties | Where |
|---|---|---|---|
| Molecular crystals | urea | lattice with the force field, crystal habit (BFDH and attachment energy) | §3.9 |
| Polymer crystals | cellulose Iβ from the paper's CIF, periodic chains | lattice check, (110) fibre surfaces | §13.20 |
| Powder diffraction | any crystal | simulated powder pattern with instrument settings, peak table with hkl | §9.13, §13.22 |

## 15.9 Inorganic crystals and minerals

| System | Examples | Force field | Where |
|---|---|---|---|
| Minerals from INTERFACE FF's database | silica surfaces at several pH, clays, cement minerals, hydroxyapatite, calcium sulfates, fcc metals | PCFF-IFF, or AMBER-IFF for silica with a GAFF2 resin | §4.12 |
| Inorganic crystals from a CIF | oxides, salts, metals | ML or many-body potentials (§15.14), or CP2K (§15.15) | §3.9 |
| Zeolites | silicalite-1 (rigid framework) | TraPPE gases with the framework's LJ | §13.24 |

## 15.10 Carbon materials

**Build:** **Build › Carbon Nanostructure** (§3.3).

| System | Variants | Properties | Where |
|---|---|---|---|
| Graphene | sheets of any size | interfaces with resins | §3.3 |
| Graphite | bulk AB stacking, (001) slabs | lattice check, interfaces | §13.21 |
| Oxidised graphite | OH, COOH and epoxide groups at a set density | work of adhesion with an epoxy | §13.21 |
| Carbon nanotubes | single-walled (any chirality), multi-walled armchair | as above | §3.3 |

## 15.11 Surfaces and interfaces

**Build:** **Build › Build Interface** packs a liquid or resin against an open slab as a periodic sandwich, with no
vacuum (§4.12); a network can then be cured in place (§6.1).

| System | Examples | Properties | Where |
|---|---|---|---|
| Liquid–solid | water on silica | density profiles, wetting | §13.6 |
| Polymer–solid | epoxy on silica, on cellulose Iβ, on graphite, on oxidised graphite | work of adhesion, interfacial shear strength (spring-driven sliding) | §13.16, §13.20, §13.21 |
| Liquid–vapour | any liquid as a slab | surface tension | §13.19 |
| Polymer–polymer | two vitrimer slabs | welding strength | §13.13 |

## 15.12 Porous materials and gases

| System | Examples | Properties | Where |
|---|---|---|---|
| Gas adsorption in rigid frameworks | CO₂, CH₄, N₂ in silicalite-1 (GCMC) | isotherms, heat of adsorption, site maps | §13.24, §9.11 (Sorption) |
| Gas transport in polymers | O₂, N₂, CO₂, CH₄ in natural rubber | S, D, P and their Arrhenius fits | §9.11 (Gas transport) |
| Free volume | any polymer or network | free-volume fraction and cavity sizes | §9.3 |

## 15.13 Coarse-grained and mesoscale systems

| System | Examples | Method | Where |
|---|---|---|---|
| Coarse-grained polymer melts | natural rubber (1 bead per unit), polystyrene (2:1), mapped epoxy networks | IBI from atomistic runs, with pressure or compressibility matching | §13.26 |
| Long-chain melts | 100 chains × 200 units and larger | CG MD; entanglement, C∞, low-q S(q) | §13.26 |
| Polymer blends at the mesoscale | NR/PS blend, 40³ r_c | DPD (Groot–Warren) with a_ij from χ; de-mixing against time | §13.26 |
| Back to atoms | NR and PS from CG chains | backmapping and relaxation | §13.26 |

## 15.14 Reactive and machine-learned potentials

**Choose:** **ML / many-body potential** on the Force Field page; potentials live in the Potential Manager (§4.13).
A potential types by element and cannot share a box with force-field molecules.

| System | Potentials | Where |
|---|---|---|
| Thermal degradation and pyrolysis | ReaxFF (with charge equilibration) | §7.8 |
| Metals and alloys | EAM, MEAM | §4.13 |
| Covalent solids (Si, C, SiC) | Tersoff | §4.13 |
| Materials and molecules with ML potentials | MACE (MP-0b3, MPA-0, MACE-OFF24, OMAT-0, your own), UMA and other fairchem models, ACE, SNAP, POD, UF3, HDNNP, RANN | §4.13 |
| Fine-tuned ML potentials | MACE fine-tuned on your QM data | §4.13 |

## 15.15 Quantum calculations that feed MD

MolForge runs QM only where it feeds MD (a charge set, a fitted term, a barrier, a check of a potential).

| Calculation | Code | Used for | Where |
|---|---|---|---|
| RESP and CHELPG charges | ORCA (here or on a cluster) | GAFF2, UFF and DREIDING charges | §4.4–4.7 |
| Torsion and bond scans, Hessians | ORCA | fitting missing terms | §4.9 |
| Reaction barriers | ORCA (DFT and DLPNO-CCSD(T)) | the temperature dependence of exchange | §6.7 |
| Periodic DFT | CP2K | single points, relaxations, binding energies, frames for ML potentials, periodic REPEAT charges | §4.15 |
| Reading other QM output | Gaussian, ORCA files | geometries, charges | §3.5 |

## 15.16 What MolForge does not cover

- **Biomolecules.** There is no protein, nucleic-acid or lipid force field (AMBER ff14SB, CHARMM36). A small
  biomolecule can be typed with GAFF2 like any organic molecule, but not a protein.
- **Open-shell and charged reaction intermediates.** Every reaction is closed-shell and done in one step; catalysts
  and the real kinetics are folded into the probability per encounter (§6.2).
- **Electronic and excited-state properties.** QM is used to make MD inputs, not as a result in itself.
- **Force fields and potentials in one box.** A box is either force-field molecules or one ML or many-body potential.
- **Polarisable force fields** (Drude, AMOEBA) are not offered.
