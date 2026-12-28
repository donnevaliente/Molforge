# Architecture Decision Records

Status key: Proposed · **Accepted** · Superseded. All ADRs were accepted on 2026-11-15; amended ones have an *Amendment* section with the user's decisions. Each ADR is short: context → decision → alternatives → consequences. Items marked **⚑** need your sign-off because they are irreversible or opinionated.

| # | Title | Status |
|---|---|---|
| [0001](0001-environment-and-tools.md) | Environment, venv and external tools ⚑ | Accepted |
| [0002](0002-gui-toolkit.md) | GUI toolkit: PySide6 / Qt 6 | Accepted |
| [0003](0003-rendering.md) | 3D rendering: VTK with instanced glyphs and impostors ⚑ | Accepted |
| [0004](0004-core-model.md) | Core/GUI split, canonical `System` model, undo stack | Accepted |
| [0005](0005-files-source-of-truth.md) | Files are the source of truth: project layout, protocol↔script round-trip, git | Accepted |
| [0006](0006-forcefields-and-charges.md) | Force-field typing, parameter sources, charges, provenance ⚑ | Accepted |
| [0007](0007-local-execution.md) | Local LAMMPS execution ⚑ | Accepted |
| [0008](0008-concurrency.md) | Concurrency model | Accepted |
| [0009](0009-remote-and-terminal.md) | Remote access: asyncssh, sessions, credentials, embedded terminal ⚑ | Accepted |
| [0010](0010-job-db-and-hashing.md) | Job database and input-set hashing | Accepted |
| [0011](0011-visualizer-pipeline.md) | Visualizer pipeline and trajectory I/O | Accepted |
| [0012](0012-plugin-api.md) | Plugin API via entry points | Accepted |
| [0013](0013-crosslinking.md) | Crosslinking strategy | Accepted; Amendment 1 (see 0019) |
| [0014](0014-mace-mliap.md) | MACE / ML-IAP integration path ⚑ risk | Accepted |
| [0015](0015-packaging-ci.md) | Packaging and CI | Accepted |
| [0016](0016-licence.md) | MolForge licence ⚑ irreversible | Accepted |
| [0017](0017-potential-manager.md) | Potential Manager: user potentials, local ASE or cluster LAMMPS, compatibility checks | Accepted (build: Phase 5) |
| [0018](0018-cluster-onboarding.md) | Generic Add Cluster onboarding and auto-detected cluster profiles | Accepted (build: Phase 2) |
| [0019](0019-crosslinking-engine.md) | Crosslinking engine: `fix bond/react` by default, the scripted loop as an option | Accepted 2026-11-18 |
| [0020](0020-builder-input.md) | Builder input: structure files, the 3D draw tool, the 2D sketcher | Accepted |
| [0021](0021-bond-exchange.md) | Bond exchange in vitrimers: `fix bond/react`; Monte Carlo dropped (Amendment 1) | Accepted 2026-11-19; Amendment 1 2026-11-20 |
| [0022](0022-forcefield-plugins.md) | Force fields as plugins: conventions, typing, charges, mixing guard, download-on-request data | Accepted 2026-11-22 (build after 3b) |
| [0023](0023-property-protocols.md) | Property protocols for any system: stage kinds, preflight and smoke test, checkpoints, cost, analysis (Phase 3b.5) | Accepted 2026-11-23 |
| [0024](0024-cluster-lammps-environments.md) | Cluster LAMMPS environments (module, conda, custom), detection without connecting, the build kits, MACE on the cluster | Accepted 2026-11-25; Amendment 1 2026-11-25 |
| [0025](0025-welding.md) | Welding of two slabs: wall-cured slabs, periodic stack, crossing bonds + interdiffusion + pull, paired exchange-off | Accepted 2026-11-25 |
| [0026](0026-analysis-pipeline-build.md) | The analysis pipeline as built in Phase 4: sources, topology over time, modifier set, network metrics | Accepted 2026-11-26 (amends 0011: ovito development-only) |
| [0027](0027-plugin-api-v1.md) | Plugin API v1 (provisional): `molforge.api`, five entry-point groups, plugins disabled until the user approves them, failure isolation, schedulers as backends | Accepted 2026-11-27 (builds 0012) |
| [0028](0028-property-modules.md) | Property modules: one owner for each property's jobs, needs, analysis, feasibility check and report; liquid validation from the charge benchmark | Accepted 2026-11-29 |
| [0029](0029-network-mechanics.md) | Network mechanics: the tensile test (strain rate in every result, sides at P), elastic constants by finite ± strains (0 K labelled), the shape-memory cycle (exchange off and on) | Accepted 2026-11-29 |
| [0030](0030-interfaces.md) | Interfaces: AMBER-IFF silica (bond_style special refuses k-space), a network cured in place, work of adhesion as the labelled interaction energy (pull opt-in), interfacial shear strength by spring-driven sliding at a held normal stress | Accepted 2026-11-30 |
| [0031](0031-cohesive-energy-thermal-expansion.md) | Cohesive energy density (liquids and uncured mixtures through the gas-phase route; networks refused or a labelled non-bonded density) and thermal expansion (α_L from the Tg scan, an equilibrium NPT protocol) | Accepted 2026-12-03 |
| [0032](0032-cellulose-surface.md) | A cellulose Iβ surface: GAFF2 from a RESP-charged oligomer mapped onto periodic chains, the user's CIF, a chosen face, admitted by a bulk-lattice check | Accepted 2026-12-03 |
| [0033](0033-liquid-transport.md) | Transport in liquids: self-diffusion with the Yeh–Hummer correction, shear viscosity by the time-decomposition method; ionic conductivity once ion parameters exist | Accepted 2026-12-03 |
| [0034](0034-thermal-dielectric-surface-tension.md) | Thermal conductivity (rNEMD, Green–Kubo with the centroid stress), dielectric constant (dipole fluctuations, the electronic part labelled), surface tension (slab, `pppm/disp`) | Accepted 2026-12-05 |
| [0035](0035-crystal-surface-builder.md) | A general crystal and surface builder: any CIF/POSCAR, supercells, cleave any (h k l) with its terminations listed, a layer builder | Accepted 2026-12-05 |
| [0036](0036-freezing-plugin-api-v1.md) | Freezing plugin API v1: a promised tier on each exported class, minor versions within 1.x, deprecation until 2.0, a promise for the console's `mf`; the surface recorded and guarded by a test | Accepted 2026-12-07 |
| [0037](0037-carbon-nanostructures.md) | Carbon nanostructures: graphene, graphite, slabs and nanotubes typed GAFF2 `ca` (GAFF1 `ca` LJ on graphite after the check), pristine and oxidised graphite surfaces | Accepted 2026-12-09 |
| [0038](0038-simulated-scattering.md) | Simulated scattering: crystal powder patterns (pymatgen, own direct-sum check), S(q) from frames by MolForge's own fixed-k direct sum, X-ray and neutron weighting, a measured overlay with R_wp | Accepted 2026-12-10 |
| [0039](0039-sorption-gcmc.md) | Sorption by GCMC: isotherms, Henry constants, heats of adsorption; LAMMPS `fix gcmc` (pure MC on rigid hosts, hybrid MC/MD on swelling ones), fugacity from Peng–Robinson, excess from the helium void fraction | Accepted 2026-12-10 |
| [0040](0040-creep.md) | Creep: a constant tensile stress by the barostat's target, recovery after unloading, an unloaded reference hold for ageing; stresses as fractions of a measured yield; Findley and Burgers fits inside the hold, only when determined | Accepted 2026-12-10 |
| [0041](0041-copolymer-builder.md) | Copolymer builder: random, terminal-model, alternating or pattern, block, gradient, explicit and graft chains, each chain its own sequence with statistics against prediction; charges from each monomer's homopolymer, junction types from the cross-trimers, an opt-in RESP junction check | Accepted 2026-12-11; built |
