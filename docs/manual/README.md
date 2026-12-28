# MolForge User Manual

MolForge is a desktop workbench for molecular simulation of materials, built around LAMMPS. It builds the systems
you need:
- molecules, polymer chains and liquid mixtures;
- cured networks and vitrimers;
- crystals and their surfaces, graphite and nanotubes;
- interfaces between a surface and a resin.

It gives them a force field and fitted charges, then runs them on this PC or on a cluster. It measures materials
properties with stated uncertainties, from a liquid's density to an interface's shear strength, and analyses the
trajectories. Every step writes ordinary files (LAMMPS data, parameter and input files, ORCA inputs, SLURM scripts)
that you can read and edit, and every project is a folder kept under git.

This manual is for people who already know molecular dynamics (force fields, partial charges, ensembles, a batch
scheduler) and are new to MolForge. It explains how MolForge does things and what it decides on your behalf; it does
not teach MD.

In MolForge itself: **Help › User Manual** (F1) opens this manual in your web browser, where it stays open on its
own. The browser pages have a search box (press **/**) and list the open chapter's sections in the sidebar. They are
built from these Markdown files the first time you open them, and again after the manual changes.

## What MolForge does

The six pages of the window follow the work: **Build**, **Force Field**, **Protocol**, **Jobs**, **Analyze**, and
**Code** (a Python console). Each step can also be run from the command line, `molforge …` (Chapter 11), so a
whole study can be scripted.

### Build a system

| What | How | Where |
|---|---|---|
| Molecules | SMILES, a built-in library, the 2D sketcher, drawing in 3D, or a file (PDB, MOL2, SDF, CIF, LAMMPS data, ORCA or Gaussian output…); geometry clean-up | §3.1–3.6 |
| Polymer chains | a repeat unit (or a library polymer) joined head to tail, with tacticity and end caps; charges from an oligomer so every chain length is neutral | §3.7 |
| Liquids and mixtures | Packmol boxes of any species, TIP3P water, a guard against mixing force fields that don't belong together | Chapter 5 |
| Crystals and surfaces | a crystal from a CIF, supercells with their strain reported, cleaved surfaces, stacked layers; a cellulose Iβ fibre surface | §3.9, §13.20 |
| Carbon | graphene, AB graphite, single- and multi-walled nanotubes; graphite with OH, COOH and epoxide groups at a density you set | §3.3, §13.21 |
| Networks | curing with fix bond/react or a Monte Carlo engine, recipes for epoxy–amine and other chemistries, reactions defined by picking atoms; curing against a surface | Chapter 6 |
| Vitrimers and welds | bond-exchange reactions (transesterification, disulfide and others), two-slab weld stacks | §6.7–6.8 |

### Force fields and charges

| What | Where |
|---|---|
| GAFF2 and GAFF typing with AmberTools; a policy that refuses estimated (analog) terms unless you accept each one, labelled | §4.1–4.3 |
| RESP charges at HF/6-31G\* from ORCA (single or multi-conformation), CHELPG; conformer search with xtb; the QM here or on a cluster | §4.4–4.7 |
| Fitting a missing term to an ORCA scan; an audit of every estimated term | §4.9, §4.12 |
| OPLS-AA, PCFF, COMPASS (published subset), INTERFACE FF for minerals and their interfaces | §4.11–4.12 |
| ML and many-body potentials: MACE (MP, OFF24 and your own models), fine-tuning MACE on ORCA labels | §4.13 |

### Run

| What | Where |
|---|---|
| Protocols built from stages (minimisation, NVT, NPT and the property modules' own stages), shown as a thermodynamic path and as the LAMMPS script; edit either | Chapter 7 |
| Runs on this PC, or on a SLURM cluster: submitted from MolForge, or as job bundles you upload yourself; results copied back and checked | Chapter 8 |
| Before anything is spent: a smoke test of every job, a feasibility check (can this box resolve the property?), and the projected cost in SUs, named against the allocation | §7.8, §8.9 |
| Replicas (independent networks or starting states), with statistics across them | §8.3 |

### Measure: the property modules

A property module is a protocol plus its analysis. It sets up the jobs, checks that the property can be resolved at
your box size, and reports a mean ± SE over replicas, with checks (pass or warning) that say when a number should not
be trusted. Any result can be analysed again with other settings, keeping the original.

| Property | Gives | Example |
|---|---|---|
| Liquid validation | density, heat of vaporisation | Chapter 1, §13.9 |
| Glass transition | Tg from a cooling scan (bilinear and hyperbola fits), with the expansion of glass and rubber | §13.10 |
| Thermal expansion | α_V and α_L by equilibrium NPT at several temperatures | §13.17 |
| Cohesive energy density | CED and the Hildebrand solubility parameter (liquids, uncured mixtures) | §13.17 |
| Miscibility | the Flory–Huggins χ of two polymers from mixing energies, and χ from solubility parameters | [§7.8](07-protocols.md#miscibility-χ) |
| Self-diffusion | D, corrected for the box size (Yeh–Hummer) | §13.18 |
| Shear viscosity | η by the time-decomposition method | §13.18 |
| Thermal conductivity | κ by reverse NEMD, or Green–Kubo for liquids | §13.19 |
| Dielectric constant | ε from dipole fluctuations, with a sourced ε∞ | §13.19 |
| Surface tension | γ of a liquid slab | §13.19 |
| Tensile test | Young's modulus, Poisson's ratio, yield | §13.15 |
| Elastic constants | the full stiffness matrix from finite strains | §13.15 |
| Shape memory | fixity and recovery over a programming cycle | §13.15 |
| Creep | strain under constant stress, compliance, recovery, Findley and Burgers fits | [§7.8](07-protocols.md#creep), [§13.23](13-examples.md#1323-creep-of-the-epoxy-network) |
| Stress relaxation | stress plateaus after a step strain, with bond exchange off and on | §13.11 |
| Exchange rate | partner changes per bond per ns at each temperature, an Arrhenius fit | §13.12 |
| Welding | bonds across the interface, interdiffusion, and a pull test of the weld | §13.13 |
| Work of adhesion | surface–matrix interaction energy per area | §13.16, §13.20, §13.21 |
| Interfacial shear strength | spring-driven sliding of a resin on a surface | §13.16, §13.20, §13.21 |

Besides the modules:
- **Sorption:** adsorption isotherms by grand-canonical Monte Carlo, Henry constants and helium pore volumes
  (`molforge sorption`, `molforge henry`, Chapter 11).
- **Scattering:** a crystal's powder XRD pattern and a liquid's or amorphous network's S(q) and G(r), with X-ray or
  neutron weighting and a measured pattern overlaid (§13.22).

### Analyse

The **Analyze** page opens any run and applies a pipeline of modifiers to its trajectory (Chapter 9):
- **Structure:** selection, colouring, computed properties and expressions, coordination, clusters, the radial
  distribution function, density and composition profiles, scattering.
- **Dynamics:** the mean squared displacement, and time series from the trajectory or from LAMMPS's thermo output.
- **Networks and polymers:** crosslink density with percolation, loops and dangling ends, the gel point, the radius
  of gyration, free volume, bond-exchange events, and density against T for a Tg.

Pipelines are saved and run without the window. Images and videos come from any viewport. The property modules'
reports, plots and every version of their analysis are in the **Property** panel beside the results.

### Reproduce and extend

- **Recorded:** every project is a git repository, so each build, assignment and run is a commit you can go back to
  (Chapter 10).
- **Cited:** **File › Export Citations…** writes the papers for the force fields, charges and programs you used
  (§13.14).
- **Scripted:** the **Code** page is a Python console with the open project at hand.
- **Extended:** plugins add analysis modifiers, protocol stages, file readers and job schedulers (Chapter 12).
- **Worked examples:** Chapter 13 works through each of the above on a real system, with the commands, screenshots
  and the numbers MolForge reported.

### Programs you install yourself

MolForge installs Packmol, AmberTools, Open Babel, xtb and the sketcher for you (§1.1). Two programs you install
yourself, because their licences do not allow MolForge to pass them on or because you choose their build:
- **ORCA**, the quantum chemistry behind RESP charges and every QM step. Free for academic use; download it from the
  [ORCA Forum](https://orcaforum.kofo.mpg.de) after registering. Its manual is the
  [ORCA 6.0 Manual](https://www.faccts.de/docs/orca/6.0/manual/). How MolForge finds it:
  [§1.1 Installing ORCA](01-getting-started.md#installing-orca).
- **LAMMPS**, which runs the MD: the official [Windows packages](https://packages.lammps.org/windows.html), with
  its manual at [docs.lammps.org](https://docs.lammps.org) ([§1.1](01-getting-started.md#installing-lammps)).

## Chapters

| Chapter | Status |
|---|---|
| [1. Getting started](01-getting-started.md): install (including ORCA and LAMMPS), a first density run on this PC, the same job on a cluster | written |
| [2. The window](02-the-window.md): the parts of the window, the six pages, every menu command, keyboard shortcuts, the command palette, background tasks, undo, the 3D views | written |
| [3. Building molecules](03-building-molecules.md): SMILES, the library, the 2D sketcher, carbon nanostructures, drawing in 3D, importing files, geometry optimisation, polymer chains, periodic structures, crystals and surfaces | written |
| [4. Force fields and charges](04-force-fields.md): GAFF2 typing, the parameter policy (equivalent, analog, refit), charge methods, RESP and its cost, QM on a cluster, fitting a term to a QM scan, the parameter file; OPLS-AA, PCFF, COMPASS, INTERFACE FF minerals and interfaces, ML and many-body potentials | written |
| [5. Boxes](05-boxes.md): the Pack Box dialog, species, TIP3P water, mixtures and the force-field guard, box size and packing, checks, what is kept, the command line | written |
| [6. Reactions and networks](06-reactions-and-networks.md): building a network, the recipes, where types and charges come from, the two engines, curing on a cluster, reactions defined by picking atoms, exchange reactions (vitrimers), welding, checks | written |
| [7. Protocols](07-protocols.md): stages and the script, editing both ways, long-range dispersion, NetCDF output, validation, property protocols (the modules listed above, the feasibility check, reference values), checkpoints | written |
| [8. Running jobs](08-running-jobs.md): this PC, replicas and statistics, what a job keeps, clusters, submitting, job bundles, bringing results back, what it costs, terminals and remote files, the command line | written |
| [9. Analysis](09-analysis.md): the pipeline, general and polymer & network modifiers, expressions, presets, exports, saved pipelines, viewports, images and videos, large trajectories and NetCDF, property modules | written |
| [10. Projects and files](10-projects-and-files.md): the folder layout, opening a project again, editing files outside MolForge, the git history, moving and sharing a project, what MolForge keeps outside projects | written |
| [11. Command-line reference](11-command-line.md): every `molforge` command with its options, defaults, examples and variations; exit codes; environment variables | written (generated) |
| [12. The Python console and plugins](12-console-and-plugins.md): the console's `mf` function by function, recipes, enabling plugins, writing a modifier, stage, reader or scheduler, `molforge.api` | written |
| [13. Examples](13-examples.md): a worked example for each way of building a system (SMILES, a file, drawing, a polymer melt, a mixture, a mineral surface, an epoxy network, a vitrimer and a weld stack, a cellulose fibre surface, graphite) and for each measurement (density, Tg, stress relaxation, exchange rate, welding, network mechanics, interfaces with silica, cellulose and graphite, CED and thermal expansion, transport, κ, ε and γ, scattering, coarse-grained melts and a DPD blend), and citing what you used | written |
| [14. Security](14-security.md): files that run code and your trusted list, cluster sign-in and host keys, what bundles and fetches check, cleaning up on the cluster, when something fails, checking a download, the pre-commit scan | written |
| [15. Systems MolForge can run](15-systems.md): every class of system it builds and runs, from molecular liquids, electrolytes and polymer melts to networks, vitrimers, crystals, minerals, carbon, interfaces, porous materials, coarse-grained melts and ML potentials, with the force fields, the properties and where each is shown; and what it does not cover | written |

## Conventions

- **Bold** names a button, menu item or field exactly as MolForge shows it; **A › B** is a menu path.
- Keyboard shortcuts are written for Windows (Ctrl). [Chapter 2](02-the-window.md#24-keyboard-shortcuts) lists
  them all; each menu also shows them.
- Commands are written `molforge …`; with the installed MolForge the program is `molforge-cli.exe`
  ([§11.1](11-command-line.md#111-calling-molforge-from-a-terminal)).
- Pictures come from the real application (`scripts/manual_shots.py` takes them again after a change). They use a
  made-up cluster, `mycluster` at `login.hpc.example.edu`; yours will show your own.
