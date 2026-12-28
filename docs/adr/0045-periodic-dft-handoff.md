# ADR-0045: Periodic DFT hand-off (Quantum ESPRESSO or CP2K)

**Status:** Accepted 2026-12-13 (*Answers*, at the end): CP2K 2024.1 first, from the cluster's module list. Proposed 2026-12-13. Roadmap 8.9 (`docs/roadmap.md`): Quantum ESPRESSO or CP2K inputs as bundles,
results imported, run as separate programs, no linking. It follows 8.8 (solvation, ADR-0044).

## Context

**What a researcher wants from it:** a periodic DFT number to set beside, or check, what the force field gives, on
the same structure MolForge built:
- a crystal's lattice (cellulose Iβ, graphite, an inorganic filler) relaxed at a stated functional, against the
  force field's lattice and experiment;
- a surface or interface energy, or a molecule's binding energy on a slab (the adhesion and sorption work);
- energies and forces on MD frames, as checks of a force field or as training data for a MACE fine-tune (ADR-0027,
  Step 5);
- a force field gap filled from first principles (Si, B; ADR-0043), where the molecular RESP route does not reach.

**What MolForge has to build on:**
- **Structures:** periodic boxes, crystals from CIF and the crystal builder (ADR-0035), slabs and interfaces, MD
  frames from trajectories.
- **The QM route for molecules:** ORCA here or as a cluster bundle (`qm-bundle`, `import-qm`, Submit QM to
  Cluster), the RESP and fit workflows, `qmcost` estimates and SU projections.
- **Bundles:** account, partition, cores and SUs named in every bundle; `submit-bundle`, `jobs --bundles` and
  `fetch` now work on the cluster (2026-12-13).
- **ASE (LGPL, already a dependency)** writes and reads both codes' files: `ase.io.espresso` (pw.x input and output:
  energies, forces, stress, relaxed cells); for CP2K, ASE has a calculator that writes its input and readers for its trajectory files, and its plain-text output is easy to parse directly. Both codes are
  GPL and run only as separate programs (ADR-0016), as LAMMPS does.
- **Not known:** which of the two codes the cluster has, which versions, and where their pseudopotential or basis
  files live. I can't look (no agent access to the cluster); the user can, with one command (⚑ a).

**The two codes, for what MolForge needs:**

| | Quantum ESPRESSO (pw.x) | CP2K (Quickstep, GPW) |
|---|---|---|
| Basis | plane waves + pseudopotentials | Gaussian basis + plane-wave density, GTH pseudopotentials |
| Strong for | small cells, crystals, lattices and stresses; converges systematically with the cut-off | larger cells (hundreds of atoms), MD frames, interfaces with vacuum, AIMD |
| Weak for | cells beyond ~200 atoms with vacuum (cost grows with the box volume) | stress and lattice relaxations need care (basis-set superposition, the plane-wave cut-off) |
| Parameter files | SSSP (efficiency or precision sets, Materials Cloud), each pseudopotential under its own licence; not shipped by MolForge | `BASIS_MOLOPT`, `GTH_POTENTIALS` from CP2K's own `data/` folder on the cluster |
| Dispersion | DFT-D3(BJ) built in (`vdw_corr='dft-d3'`, `dftd3_version=4`) | DFT-D3(BJ) built in (`&VDW_POTENTIAL`) |

## Decision (proposed)

### 1. Which code (⚑ a)

**Recommended:** whichever the cluster has; if it has both, **CP2K first** for MolForge's typical systems (boxes and
slabs of hundreds of atoms, MD frames), then Quantum ESPRESSO for small crystals and lattice relaxations. The answer
comes from the cluster's module list, which the user reads.

### 2. What it runs (⚑ b)

**Recommended:** three tasks, each a bundle with its SUs:
1. **Single point:** energy, forces and stress of a structure or of N frames from a trajectory (frames chained in one
   job).
2. **Relaxation:** positions only, or positions and cell (lattice), with the convergence criteria written in the
   README.
3. **Binding energy:** slab + molecule, slab alone, molecule alone in the same cell (three single points, or three
   relaxations), with the counterpoise correction as an option for CP2K.

Ab initio MD is left for later: its cost needs its own decision.

**Defaults:** PBE with D3(BJ); k-points from a density (about 0.25 Å⁻¹ spacing, Γ only for cells over 20 Å a side);
QE cut-offs from SSSP's recommendation for the elements present (the largest of them); CP2K DZVP-MOLOPT-SR-GTH,
CUTOFF 400 Ry, REL_CUTOFF 50 Ry, with a convergence check of the cut-off offered as a first, cheap bundle. Every
default is written in the input and the README, and every one can be changed.

### 3. Parameter files (⚑ c)

**Recommended:** MolForge ships none. The bundle points to the cluster's own: the CP2K module's `data/` folder; for
QE, a folder of SSSP files the user downloads once to the cluster (the README gives the link and the one `wget`
line). Each result records the files' names and checksums.

### 4. Results

`fetch` brings the bundle back and the import reads energies, forces, stress and the final structure (ASE's
readers), into `results/<job id>/` and a report: the relaxed lattice against the input and against the force field's,
the binding energy with its parts, per-frame energy and force differences against the force field (RMS and largest),
and an `extxyz` of frames with DFT energies and forces for a MACE fine-tune. The DFT result is labelled with code,
version, functional, dispersion, cut-offs, k-points and parameter files.

### 5. The worked example (⚑ d)

**Recommended:** two small, cheap checks first, then one research-shaped case:
1. **Silicon** (8 atoms, conventional cell): lattice constant at PBE-D3, against PBE's known 5.47 Å and the measured
   5.431 Å. Minutes on one node; it shows the code, pseudopotentials and import work.
2. **Graphite** (4 atoms, AB): interlayer spacing with and without D3, against 3.35 Å, beside MolForge's GAFF1-LJ
   graphite (ADR-0037's check).
3. **Cellulose Iβ** (84 atoms): lattice at PBE-D3 against the user's CIF and the GAFF2 relaxed lattice (ADR-0032).

The SUs of each are estimated from the atom count and k-points before export, then measured on the first.

## Consequences

- A new `dft` package (inputs, bundles, import, report), `molforge dft-bundle` and `molforge dft-import`, and a
  Structure › Periodic DFT… dialog, with the manual's Chapter 4 or 9 section.
- No new dependency (ASE is already one); no GPL code linked.
- Not covered now: AIMD, hybrid functionals, phonons, band structures, VASP (licensed per group; could follow the same
  pattern if the lab has it).

## Answers (2026-12-13)

- **a:** whichever code the cluster has; if both, CP2K first, then Quantum ESPRESSO. The cluster's module list
  (2026-12-13): `cp2k/2024.1`, `cp2k/2022.1`, `quantum-espresso/6.7`, and VASP 6.5–6.6 (CPU and GPU builds). So
  **CP2K 2024.1 first**, Quantum ESPRESSO 6.7 after it. VASP is licensed per research group; it would follow the same
  pattern only if the lab holds a licence.
- **Why not ORCA:** ORCA is a molecular code with no periodic boundary conditions, so it cannot treat a crystal, a
  slab or a periodic box. It stays MolForge's QM route for molecules (RESP, term fits, cluster models).
- **b:** single point (structures or MD frames), relaxation (positions, or positions + cell), binding energy; PBE-D3(BJ)
  defaults, a cut-off convergence bundle offered first; AIMD later.
- **c:** the cluster's own parameter files; MolForge ships none, results record names and checksums.
- **d:** silicon, graphite (with and without D3), then cellulose Iβ, on the lab's newer allocation, with SUs shown first.
