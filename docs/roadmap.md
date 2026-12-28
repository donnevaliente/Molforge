# MolForge roadmap: from 0.5 to a complete materials-simulation suite

**Written 2026-12-05; status updated 2026-12-20.** This is the plan the work queue in `docs/STATE.md` draws from. Each item becomes an ADR
with questions for the user before it is built, and every module ships with a validation example in Chapter 13, a
manual section and tests (the rule since ADR-0028).

**The goal:** MolForge should cover what a researcher reaches for in a commercial suite such as Materials Studio
(build, assign a force field, simulate, compute properties, analyse, hand off to QM), on the user's own cluster,
with every number traceable to its source and its uncertainty.

## Where MolForge stands

| Area | Commercial-suite equivalent | MolForge now | Gap |
|---|---|---|---|
| Visualiser, sketcher, editing | Visualizer | 3D view, draw tool, Ketcher, undo, rendering, videos | measurement tools on the 3D view, a study table / chart view of many jobs |
| Molecules and conformers | Conformers | RDKit + MMFF + xtb conformer search, RESP on the lowest minimum | a stand-alone conformer search with results browser |
| Polymers | Polymer Builder | homopolymers with tacticity, chain caps, oligomers for RESP | **copolymers** (random, block, alternating, graft), branched chains, dendrimers |
| Crosslinked networks | (Perl scripts in Forcite) | scripted loop and `fix bond/react`, 10 mechanisms, replica networks | a stronger offering than the commercial one already |
| Amorphous packing | Amorphous Cell | Packmol, several species, target density | packing into confined geometries (pores, between surfaces) |
| Crystals and surfaces | Crystal Builder, Cleave Surface, Layer Builder | any CIF/POSCAR, supercells, any (hkl) cleave, layers (ADR-0035); cellulose Iβ; IFF surface models; interfaces | none at this level |
| Nanostructures | Nanostructure Builder | graphene, graphite, slabs, SW/MW nanotubes, pristine and oxidised graphite surfaces (ADR-0037) | IFF virtual-π (needs its SI file) |
| Force fields | COMPASS, PCFF, CVFF, Dreiding, UFF | GAFF/GAFF2, OPLS-AA, PCFF, COMPASS (user file), PCFF-IFF, AMBER-IFF, TIP3P, MACE, fitted QM terms | **Dreiding and UFF** (generic coverage of any element), ReaxFF set-up for reactive work, ion sets |
| Classical MD and minimisation | Forcite, Discover | LAMMPS on the cluster and here, protocols, checkpoints, smoke test, speed registry | an editor of LAMMPS stages for advanced users (the console covers part) |
| Properties | Forcite Plus analyses, Synthia | density, ΔHvap, Tg, CED, α, tensile, elastic constants, shape memory, stress relaxation, exchange rate, welding, D, η, work of adhesion, IFSS, thermal conductivity, dielectric constant, surface tension | creep, water uptake, gas permeability; ionic conductivity built, waits for an ion file |
| Sorption | Sorption, Adsorption Locator | none | **GCMC adsorption isotherms, Henry constants, adsorption sites** |
| Miscibility | Blends | CED of liquids and uncured mixtures | **Flory–Huggins χ** from mixing energies (MD route), phase diagrams |
| Free energies | (limited in Forcite) | none | **solvation free energy** (TI/FEP), partition coefficients |
| Mesoscale | Mesocite, MesoDyn | none | **coarse-grained and DPD** simulation of polymers and blends |
| Scattering | Reflex | none | **simulated XRD powder patterns, S(q)**, from crystals and MD frames |
| Crystal habit | Morphology | none | BFDH and attachment-energy morphology |
| QM | DMol3, CASTEP, DFTB+, VAMP, Gaussian interface | ORCA bundles (RESP, fits, barriers, labels), ORCA and Gaussian import, xtb, MACE fine-tuning | **periodic DFT hand-off** (Quantum ESPRESSO or CP2K, run as separate programs), DFTB+ |
| Scripting | MaterialsScript | Python console with `mf`, plugin API v1 (provisional), CLI | API reference and developer guide; API v1 frozen at 1.0 |
| Platforms | Windows | Windows installer 0.5.0, CI on Linux and macOS | Linux and macOS installers |

What MolForge already does better than a commercial suite: crosslinking and bond exchange, the replica and
feasibility discipline (every property with its SE and a check before SUs are spent), interfaces cured in place,
MACE, and running on the user's own cluster with every SU shown.

## The plan

Sizes: **S** one working session, **M** a few sessions, **L** many sessions plus cluster validation.

### Phase 6: finish what is running, then 1.0

| # | Item | Size | Needs from the user | Status |
|---|---|---|---|---|
| 6.1 | Ethanol D and η worked example (ADR-0033 ⚑ f) | S | your check of the D and η references | done 2026-12-05 (§13.18): η −12 %, D∞ +10 % |
| 6.2 | Epoxy α on three networks (§13.17) | S | submit the epoxy archive | closed 2026-12-09 (§13.17): three networks 18.2 ± 16.1 ppm/K with linearity warnings; network 1 with 1 + 2 ns windows still failed the settling check, so no usable equilibrium α_L for the 1520-atom network; the module stands |
| 6.3 | Cellulose Iβ: charges, lattice check, worked example (ADR-0032) | M | none (refit chosen 2026-12-05) | done 2026-12-09 (§13.20): lattice check, (110) surface energy, epoxy cured on the face, work of adhesion 174.5 ± 7.1 mJ/m² and IFSS 135 ± 22 MPa on three networks |
| 6.4 | The beta (5.6): labmates install 0.5.0 and run a real project | M | one or two testers | in progress |
| 6.5 | **Developer guide** (5.7): writing a force-field, modifier, stage, io or backend plugin; the tested example plugin; the console | M | none to start | done 2026-12-06: six chapters in `docs/developer/`; the guide's code is the example plugin's and a tested headless script's (`tests/test_developer_guide.py`) |
| 6.6 | **API reference** (5.7): generated from `molforge.api`'s docstrings, checked in CI so every public name has one | S | the tool (Sphinx with MyST, recommended; BSD) | done 2026-12-06: `docs/api/`, built in CI with warnings as errors and every signature type resolved (`-n`) |
| 6.7 | Freeze plugin API v1 (ADR-0027 says frozen at 1.0); deprecation rules for 2.0 | S | approve the frozen list | done 2026-12-07: ADR-0036 accepted (promised tier, `Bonds`, the console's §12.2, `"1.N"` = `>=1.N,<2`, deprecation until 2.0); the API is marked stable in the 1.0.0 release |
| 6.8 | Linux and macOS packages | M | decided 2026-12-07: required for 1.0; started 2026-12-21 (local builds, tar.gz + .dmg, conda-forge LAMMPS via pixi) | **Linux built and passing its clean-install test** 2026-12-21 (WSL Ubuntu 26.04: install.sh, self-test, LAMMPS/AmberTools/Open Babel/xtb from the lock, ethanol density run, report, uninstall). Its glibc floor is 2.34 (PySide6's Qt) since the build leaves out the build machine's own libraries (was 2.43); macOS .dmg built by the hand-started CI workflow package-macos (2026-12-22; pushes allowed for CI): self-test passed; floor macOS 15 (PySide6 6.11 on macOS, user 2026-12-22), checked from the bundled binaries. **LAMMPS built here** (Linux, macOS; Tools Setup or `tools install lammps-build`): 29Aug2024 update 3 from its pinned source with LAMMPS's *most* package set (REACTION, FEP, QEQ, DRUDE), 5 min on 12 cores in WSL |
| 6.9 | 1.0 release: release notes, manual pass, screenshots regenerated | S | the go-ahead | last |

### Phase 7: the remaining properties (the deferred list of ADR-0028 and ADR-0033)

| # | Property | Method (to be proposed in its ADR) | Size | Needs |
|---|---|---|---|---|
| 7.1 | Thermal conductivity | Green–Kubo on the heat flux and reverse NEMD (Müller-Plathe), with the box-length check | M | done (ADR-0034; ethanol and epoxy, §13.19) |
| 7.2 | Dielectric constant | dipole-moment fluctuations; the high-frequency part stated as missing in a fixed-charge model | S | done (ADR-0034; ethanol, §13.19) |
| 7.3 | Surface tension | pressure-tensor anisotropy of a liquid slab, tail correction | S | done (ADR-0034; ethanol, §13.19) |
| 7.4 | Water uptake and gas solubility | GCMC / Widom insertion (shares 8.3's engine) | M | built (ADR-0039 water uptake, ADR-0047 Widom S); epoxy uptake at 6 ns analysed 2026-12-19 (1.1 / 1.4 / 2.2 wt % at 30 / 60 / 87 % RH of TIP3P's f_sat), redo waiting for the new allocation; natural-rubber pilot rerunning 2026-12-21 after three fixes (gas placement, drift-corrected MSD, Widom frame count) |
| 7.5 | Gas permeability | solubility × diffusivity in a polymer | S | built (ADR-0047: MSD D with a regime check, P in Barrer, Property panel); the MSD is taken relative to the polymer's centre of mass since 2026-12-21; natural-rubber pilot rerunning |
| 7.6 | Creep | constant-stress runs on networks, with the time-scale caveat stated | M | done (ADR-0040, §7.8); the epoxy example returned 2026-12-11 (§13.23) |
| 7.7 | Ionic conductivity (ADR-0033 ⚑ d) | Einstein–Helfand and Nernst–Einstein, the ionicity | S (built) | built 2026-12-22 (ADR-0051: ion parameter files, rigid ions, charge scaling); the LP57 example (1 M LiPF₆ in EC:EMC 3:7, OPLS-AA, ζ 0.8) is exported, 3 replicas, waiting to be submitted |

### Phase 8: the missing modules, in recommended order

| # | Module | What it gives | Size | Needs |
|---|---|---|---|---|
| 8.1 | **General crystal and surface builder** | any CIF, supercells, cleave any (hkl), vacuum slabs and layers | M | done (ADR-0035) |
| 8.2 | **Carbon nanostructures** | graphene, multilayer graphite, CNTs, a carbon-fibre surface model for interfaces | M | built 2026-12-09/10 (ADR-0037): builders, `molforge carbon-check` (GAFF1 `ca` LJ on graphite), pristine and oxidised graphite surfaces; pristine example done (§13.21: W_int 184 ± 2.2 mJ/m², IFSS 7.3 ± 3.0 MPa from 2 of 3 networks); oxidised example done (W_int 237.1 ± 2.9 mJ/m², sliding stress 20.5 ± 3.1 MPa); IFF virtual-π waits for the SI file |
| 8.3 | **Sorption (GCMC)** | adsorption isotherms, Henry constants, heats of adsorption (LAMMPS `fix gcmc`; or RASPA, MIT) | L | ADR-0039 accepted 2026-12-10; parts 1–2 built; silicalite validation: CH₄ within ~3 % and CO₂ (rerun, 1–10 bar) within 2.8 % of TraPPE-zeo's own isotherm; TIP3P's μ_sat and the epoxy water uptake (lower bounds; the redo waits for the new allocation) |
| 8.4 | **Copolymer builder** | random, block, alternating, graft; sequence control and statistics: **built** (ADR-0041, §3.7); P(S-co-nBA) example: melts and Tg scans of PS, PnBA and 25/50/75 % done on the cluster (the 50 % and 75 % rescanned from 520–540 K), manual §13.25 with χ of the 25 % and 50 % blends | M | none |
| 8.5 | **Miscibility (χ)** | Flory–Huggins χ from mixing energies of the pure components and the blend | M | ADR-0042 accepted 2026-12-12; `molforge chi` and `molforge chi-check` built; PS / PnBA at 450 K: χ not resolved from the 25 % and 50 % blends (±0.36–0.47, as `chi-check` predicts for 3 replicas), the 75 % blend dropped |
| 8.6 | **Simulated scattering** | XRD powder patterns, S(q) from frames; the cellulose CIF as the first check | S | built 2026-12-10 (ADR-0038): `molforge xrd`, `molforge sq`, Analyze › Scattering; examples done (cellulose vs French 2014, epoxy halo, TIP3P water vs Skinner 2013; §13.22) |
| 8.7 | **Generic force fields** | Dreiding and UFF (published parameters, sourced), for elements GAFF2 lacks | M | ADR-0043 accepted 2026-12-12; UFF built (RDKit, checked term by term) and DREIDING built 2026-12-13 (32 of the paper's 35 Table XI barriers within 0.07 kcal/mol); UFF liquid validation done 2026-12-16 (UFF overbinds Si/B and nonpolar liquids: densities +4 to +31 %, ΔHvap 1.6–2.6×); PDMS density 2026-12-18: UFF +16 %, DREIDING +14 %; QEq built 2026-12-13 (the published method, fixed charges; Tables II–IV reproduced, SiH4 and LiH not) |
| 8.8 | **Solvation free energy** | TI/FEP with soft-core potentials; hydration free energies against FreeSolv. ADR-0044 accepted 2026-12-13; built (`molforge solvation`, `solvation-export`, `solvation-analyse`); pilot done (methane +2.24 ± 0.04 vs +2.00 measured, ethanol −4.18 ± 0.05 vs −5.00); the 8-molecule set waits for the new allocation | L | none |
| 8.9 | **Periodic DFT hand-off** | Quantum ESPRESSO or CP2K inputs as bundles, results imported (run as separate programs, no linking); ADR-0045 accepted 2026-12-13 (single point, relaxation, binding energy; PBE-D3(BJ); the cluster's own parameter files; Si, graphite, cellulose Iβ examples). **Built 2026-12-13 with CP2K** (2022.1 native on the cluster; Si −0.29 %, graphite spacing −1.6 % with D3, +21 % without; frames as MACE training data). Quantum ESPRESSO dropped (user 2026-12-13: MolForge is an MD tool; it would repeat CP2K). Periodic charges from CP2K (ADR-0046): REPEAT built and validated against Campañá 2009; cellulose crystal charges stored as a labelled second set and scored on the potential; graphite pristine and oxidised checked | M | none |
| 8.10 | **Reactive MD set-up** | ReaxFF runs with published parameter files (the potential kind exists) | M | built 2026-12-22 (ADR-0052): thermal degradation protocol (ramp, isothermal holds), species analysis, Arrhenius, `reaxff` speed kind; tested on LAMMPS's RDX example. Chemistry chosen: epoxy degradation; the example waits for Li et al. 2021 / Diao et al. 2013 (the parameter set and the numbers to check) |
| 8.11 | **Mesoscale** | coarse-graining from atomistic runs (iterative Boltzmann inversion), DPD | L | a target system |
| 8.12 | **Crystal morphology** | BFDH and attachment energy | M | built 2026-12-17 (ADR-0048: `molforge morphology`, BFDH + `--attachment`); measured-lattice option added 2026-12-22 and compared with Docherty 1993: same E_latt and {110} prism, {111} missing (force field); reproduced with Lifson's potential 2026-12-22 (E_latt −22.2 vs −22.6, bond energies, face ranking); E_att twice HABIT's by convention (textbook definition kept, user); closed |
| 8.13 | **UMA (fairchem) MD and fine-tune frames** | UMA in the Potential Manager, a fairchem cluster route, protocols as chained single-run `lmp_fc` stages, bonds from distances in Analyze, frame export with charge and spin | M | ADR-0050 proposed 2026-12-18: Part A (MD) first, A1 (the `fairchem` build route) built 2026-12-18 and probed on the cluster's A100 2026-12-19; A2 (fairchem checkpoints in the Potential Manager, local ASE route) built 2026-12-19, its gate passed 2026-12-20 on UMA-S 1.2.1 (3e-7 eV against fairchem's calculator); A3 (chained `lmp_fc` stages: one input per stage, restart files between them, minimisation through ASE, the energy under the usual thermo names; Export Bundle and `molforge bundle`) built 2026-12-19 and run on this PC with the tiny checkpoint; A4 (Bonds from Distances and Molecules by Formula in Analyze) built 2026-12-20, its gate passed (perceived bonds equal four GAFF2 topologies in all 424 frames); the checkpoint kept once per cluster (2026-12-19); A5 (Export Frames: extended XYZ with charge and spin, rules count / every / random) built 2026-12-20; an NVE stage and `molforge nve-drift` added 2026-12-20 for the cluster gate runs (FP32 and TF32: hand-off energy, drift, time per step); gates run 2026-12-20 (TF32 0.90 ns/day at 384 atoms on an A100, FP32 0.43); A6 (the pilot for the proposal) started 2026-12-20 with a water size-scaling pilot (1,536–24,576 atoms) and a 50 ps TF32 NVE check: TF32 conserves energy (−0.0003 meV/atom/ps) and is the production default since 2026-12-21; 1,536 atoms run at 0.28 ns/day, larger boxes ran out of GPU memory and are rerunning with activation checkpointing (a run option since 2026-12-21); labels, carving, fine-tuning and active learning when the project needs them; checkpoint UMA-S 1.2.1, `omol` NVT only, FP32 gates and TF32 production decided 2026-12-19; frame rules open |

### Also on the queue (from earlier decisions)

- **NCMC energy-based exchange** (ADR-0049): closed 2026-12-21 by its stop rule (work spread 6.2 kT at 200 ps, rule ≤ 2 kT); `fix bond/react` stays.
- **Si/B exchange** stage 1: waits for your route decision (`docs/si_b_plan.md`).
- **Submit to Cluster for every bundle type**, after your RESP try: the QM route worked on 2026-12-05.

## What can start now

Without any input from you (as of 2026-12-10):
1. Phase 6 is done except 6.4 (testers) and 6.8–6.9 (last by design).
2. 7.1–7.3, 8.1, 8.2 and 8.6 are done (8.2 except the IFF option, which needs its parameter file).
3. **Next: 8.3
   sorption**, which unlocks 7.4 and 7.5; 7.6 creep needs nothing else and can go alongside.

Waiting on you: the reference checks (6.1, ethanol κ/ε/γ), the ion file (7.7), the IFF virtual-π SI file (8.2),
beta testers (6.4), the Si/B route, and which Phase 8 modules matter most to the lab.

## Recommended order of work

1. Close Phase 6.1–6.3 as results come back (cluster time, little coding).
2. In parallel: 6.5 and 6.6, then 6.7.
3. Phase 7.1–7.3 (one ADR, one session each to build, one cluster example each).
4. 8.1 → 8.2 (carbon fibre completes the interfaces work) → 8.6 (cheap, checks 8.1).
5. 8.3 sorption → 7.4, 7.5.
6. 8.4 → 8.5, then 8.7, 8.8, 8.9.
7. 6.8, 6.9: 1.0 once Phase 6 and the beta are done; Phases 7 and 8 continue as 1.x releases, since the frozen API
   lets them arrive as additions.
8. 8.10–8.12 as the lab's projects need them.

## Licensing (ADR-0016)

MolForge stays BSD-3. GPL programs (LAMMPS today; Quantum ESPRESSO or CP2K later) run only as separate programs,
never linked. Every parameter set (Dreiding, UFF, ReaxFF, ion sets, coarse-grained models) comes from its published
source, with that source shown; none is invented.
