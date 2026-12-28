# Release notes

## Next release (draft; changes since 0.5.0)

0.5.0 (2026-11-28) was the first installer, for the beta. This list groups what has changed since then by what you
can do; [CHANGELOG.md](../CHANGELOG.md) has every change with its date. Version number and date are set at release.

### New platforms

- **Linux** (x86_64, glibc 2.34 or newer: RHEL 9, Ubuntu 22.04, Debian 12 and later) as a `.tar.gz` with an install
  script, and **macOS** (Apple Silicon, macOS 15 or newer) as a `.dmg`. Manual §1.1.
- On Linux and macOS, Tools Setup installs conda-forge's LAMMPS, or builds LAMMPS on your computer with every
  package MolForge uses (**LAMMPS built here**, about 20–30 min). conda-forge's build has no REACTION package, so
  curing, welding and bond exchange need the build or your own LAMMPS.

### Boron in GAFF2

- Neutral trigonal boron (boronic acids and esters, dioxaborolanes) is typed in GAFF2 with a new `b3` type; every
  other atom keeps antechamber's GAFF2 type. Boron's LJ is UFF's (labelled borrowed); its bonded terms come from a
  fitted set: `molforge boron-fit-export` (two QM bundles on the cluster), `boron-fit-import` (Modified Seminario
  bonds and angles matched to QM through the MM Hessian, the improper, the Ph–B and B–O torsions, and a ring check)
  and `boron-fit-accept`. Without an accepted set, Assign Force Field names each missing term.

### Fixes

- A bundle for a box on a ReaxFF or other many-body potential now carries the potential's files (the ffield): before,
  it ran here and failed on the cluster. The smoke test no longer finds LAMMPS's own Potentials folder, so it fails
  here when a file is missing.
- A RESP optimisation stopped by its 6 h limit (or a closed window) now continues from its last geometry when the
  charges are run again, instead of starting over; the charge record notes it.

### Dioxaborolane vitrimers

- `molforge dioxaborolane-network` builds a dioxaborolane network (Röttger 2017 PMMA V1 by default: 8 chains, 16
  crosslinkers, ~27,000 atoms) and exports its cure to a cluster: compression at 1 atm, then dioxaborolane metathesis
  with the crosslinker; the released dioxaborolane is removed on import (§6.7).
- Byproducts are recognised by bond graph, so they are removed from networks LAMMPS wrote back too.
- Large molecules type faster in GAFF2: parmchk2 sees one fragment per local environment.
- Exchange holds and property protocols run on a network cured from a prebuilt box: its exchange reactions are typed
  with the network's own type set, and `--replica K` (or the Replica networks card) builds and cures replica K's
  network with shifted seeds.
- The Exchange rate protocol takes a measured activation energy (**Ea_kJ_mol**, with **T_ref**): the probability per
  attempt then follows it with temperature, and the report lists the probability at each temperature (§7.8).

### New properties (each a protocol and a module in the Property panel)

| Property | Method | Manual |
|---|---|---|
| Self-diffusion, viscosity | MSD with the Yeh–Hummer correction; Green–Kubo by time decomposition | §7.8, §13.18 |
| Thermal conductivity | reverse NEMD; Green–Kubo for liquids | §7.8 |
| Dielectric constant | dipole fluctuations, with a sourced ε∞ | §7.8 |
| Surface tension | liquid slab, Kirkwood–Buff, long-range dispersion | §7.8 |
| Cohesive energy density, thermal expansion | liquids and uncured mixtures; equilibrium NPT at each temperature | §7.8, §13.17 |
| Creep | constant tensile stress with recovery and an unloaded reference; Findley and Burgers fits | §7.8 |
| Work of adhesion, interfacial shear strength | surface–matrix interaction energy; spring-driven sliding | §7.8, §13.20 |
| Sorption | grand-canonical Monte Carlo on rigid hosts; water uptake of flexible hosts | §7.8, §13.24 |
| Gas transport in polymers | solubility by Widom insertion, diffusion in the checked diffusive regime, permeability in Barrer | §7.8 |
| Ionic conductivity | Einstein–Helfand, beside Nernst–Einstein and the ionicity; compared with a project reference | §7.8 |
| Thermal degradation (ReaxFF) | heating ramp or isothermal holds, species analysis, first-stage kinetics as Li et al. 2021 | §7.8 |

Outside the Property panel: Flory–Huggins χ from mixing energies (`molforge chi`), hydration free energy by
decoupling (`molforge solvation`), simulated X-ray and neutron scattering (`molforge xrd`, `molforge sq`, Analyze ›
Scattering), and crystal habit by BFDH and attachment energies (`molforge morphology`).

### Building

- **Copolymers:** alternating, block, gradient, random and graft, each chain its own sequence (Build › Copolymer…).
- **Surfaces:** cellulose Iβ, graphite (pristine or oxidised), graphene and carbon nanotubes; a network cured against
  a surface.
- **Electrolytes:** ions from a published parameter set you write as a `*.mfparams.toml` file (with its source),
  polyatomic ions held rigid, and opt-in, labelled charge scaling.

### Force fields and potentials

- **UFF and DREIDING** beside GAFF2, with QEq charges as published.
- **OPLS-AA from LigParGen:** your own LigParGen 3 install (BOSS inside) types molecules on your computer with
  1.14\*CM1A-LBCC or CM1A charges; terms BOSS estimates are an opt-in, labelled; foyer's and LigParGen's OPLS-AA
  molecules can share a box.
- **ML potentials:** fairchem (UMA) checkpoints in the Potential Manager, run in LAMMPS on a cluster GPU; MACE
  fine-tuning from the project's QM data.
- **ReaxFF:** `molforge potential-assign` puts a box on a ReaxFF `ffield`.
- **Periodic DFT with CP2K:** single points, relaxations, binding energies and frames as cluster bundles; periodic
  charges (REPEAT) and charge sets scored against the DFT potential.

### Clusters

- **Submit Bundle** on the Jobs page and `molforge submit-bundle`, `jobs --bundles` and `fetch`: MolForge uploads,
  submits, follows and fetches bundles with your SSH profile, when you ask.
- **Never the same runs twice:** submitting a bundle takes a lock on the cluster, so two submissions at the same
  moment cannot both go; a multi-job bundle that stopped part-way submits only its missing jobs; and a bundle with
  the same runs as one already submitted from the folder is refused (the window asks; `submit-bundle --again`).
  Manual §8.7.
- **Submit QM to Cluster** for RESP from the Force Field page.
- **LAMMPS environments:** several LAMMPS builds per cluster (modules, conda, custom), with build kits and probe
  scripts; a property export chooses one (the Property panel's **LAMMPS** field, `--env`).
- **Speed pilots** (`--speed-pilot`) measure each kind of run on 8, 16 and 32 cores before the cost is projected.

### Changes you may notice

- Thermal expansion reports α_L = α_V / 3.
- QM bundles name their account and show their SUs, like MD bundles.
- GAFF2 alkene impropers that GAFF2 doesn't list are left out, not estimated.
- fairchem runs default to TF32 on the GPU; activation checkpointing switches on above 3,072 atoms.
- The user manual opens in your browser.
- A tool path setting (`MOLFORGE_LAMMPS`, `MOLFORGE_ORCA` and the others) that points to nothing is reported by name;
  MolForge no longer quietly uses another copy it finds.
- Force-field refusals say what to use instead: GAFF2 refuses Si, B, metals, lone ions and radicals by element, and
  OPLS-AA and PCFF name the force fields that cover the atom. A placeholder parameter is never accepted, even with an
  opt-in.
- A box whose molecules all have zero charge runs without Coulomb or k-space.

### Known limitations

- The installers and packages are not code-signed: Windows SmartScreen and macOS ask once (manual §1.1).
- LAMMPS (on Windows), ORCA and LigParGen are installed by you.
- Gaussian `.fchk` files and Gaussian ESP charges are read but not yet checked against a real file.
- GAFF2's epoxide ring: the C–C bond is 0.040 Å long and one ring mode 11.7 % high against QM (unreacted rings
  only; manual §4).
- Plugin API v1 is frozen as ADR-0036 records it and is marked stable at 1.0.
- ReaxFF degradation needs a cluster LAMMPS with REAXFF and QEQ, and QTB for the quantum thermal bath.
