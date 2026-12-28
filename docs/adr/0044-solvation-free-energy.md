# ADR-0044: Solvation free energy by alchemical decoupling

**Status:** Accepted 2026-12-13 (*Answers*, at the end). Proposed 2026-12-13. Roadmap 8.8 (`docs/roadmap.md`): TI/FEP with soft-core potentials; hydration free
energies against FreeSolv. It follows 8.7 (generic force fields, ADR-0043), whose UFF part is built and whose
validation is held up by the UFF liquids' crashes (under investigation).

## Context

**What a researcher wants from it:** the free energy of moving a molecule from the gas into a solvent (water first):
ΔG_hyd, and from it a partition coefficient (log P from water and octanol), a solubility estimate, or a check of
a force field's charges. A good fixed-charge force field reaches about 1 kcal/mol RMS error on small neutral
molecules (FreeSolv's GAFF + AM1-BCC + TIP3P values: Mobley & Guthrie, *J. Comput.-Aided Mol. Des.* 28, 711, 2014).

**What the method is:** the solute's interactions with its surroundings are switched off in steps (λ windows), in the
solvent and, for the charges, in the gas phase. Each window is an ordinary MD run; the free-energy differences
between neighbouring windows are summed. Soft-core potentials keep the vdW steps finite when the solute is nearly
gone (atoms of the solvent can then overlap it).

**What MolForge has to build on:**
- **LAMMPS, both builds:** the FEP package is installed here and in the cluster's `lammps/29Aug2024` module:
  `pair lj/cut/coul/long/soft` (with `/omp`, and here `/gpu`), `fix adapt/fep`, `compute fep`. Checked 2026-12-13
  from `lmp -h` here and the cluster jobs' `molforge_lmp_help.txt`.
- **TIP3P** (`ff/water.py`), GAFF2 + RESP, packing, property modules with replicas, feasibility, versions and the
  Property panel (ADR-0028), speed registry and SU projections.
- **Analysis libraries:** none installed. `pymbar` (MIT) gives BAR and MBAR with their uncertainties; `alchemlyb`
  (BSD-3) reads several engines' outputs and wraps pymbar. Both licences are compatible with BSD-3.
- **FreeSolv:** experimental hydration free energies with their references (Mobley & Guthrie 2014; Duarte Ramos
  Matos et al., *J. Chem. Eng. Data* 62, 1559, 2017). Its licence is not stated in what I found; MolForge would
  quote individual experimental values with their original references, not ship the database.

**How LAMMPS does it (FEP package, Padua's tutorials and the package docs):**
- Solute atoms get their own atom types. **vdW:** `fix adapt/fep` scales λ in the soft-core `pair_coeff` lines of
  solute–solvent type pairs only, so the solute's interactions with itself stay (decoupling, not annihilation).
- **Charges:** `fix adapt/fep` scales the solute's charges. With PPPM this also switches off the solute's
  intramolecular electrostatics, so the same charge step is run in the gas phase and subtracted.
- **Each window:** `compute fep` gives the energy change to the neighbouring λ (forward and back) on the stored
  configurations; BAR between neighbours follows. dU/dλ for TI comes from the same compute with a small δλ.

## Decision (proposed)

### 1. Thermodynamic cycle and estimator (⚑ a)

**Recommended:** decoupling in three legs:
1. **Charges off in water,** at full vdW, linear in λ (6 windows: 1.0, 0.8, 0.6, 0.4, 0.2, 0.0).
2. **vdW off in water,** with the charges already off, soft-core LJ (n = 1, α_LJ = 0.5; 13 windows, closer
   together near 0).
3. **Charges off in the gas phase:** the same 6 windows, one molecule, no PPPM (cut-off Coulomb over the whole
   molecule), run here in minutes.

ΔG_hyd = ΔG_charges,gas − ΔG_charges,water − ΔG_vdW,water. Estimator: **BAR between neighbouring windows** from
`compute fep` forward and back, with pymbar (MIT) as a dependency; its SE per window from decorrelated samples; TI
from dU/dλ beside it as a check. A BAR–TI difference above twice their combined SE is a warning: windows too far
apart.
- Alternatives: MBAR over all windows (needs each window's frames rerun at every λ, here, as `molforge chi` reruns
  them); TI only (no extra library, less accurate with few windows); MolForge's own BAR in NumPy with pymbar only in
  the tests.

### 2. Windows, lengths and replicas (⚑ b)

**Recommended:** each window 0.2 ns equilibration plus 1 ns production in NPT at 298.15 K and 1 atm, energies every
0.1 ps. 19 water windows per molecule, about 23 ns. **Three replicas** (ADR-0028), each its own box and velocities,
so the SE comes from three independent cycles; the BAR SE of each replica is shown beside it. The feasibility check
predicts the SE from a noise pilot before export. Every window can be its own job, or all of a leg's windows one job
(one bundle, chained).
- Alternative: one replica with the BAR SE alone (a third of the cost; the BAR SE underestimates the error when
  slow solvent motions are not sampled).

### 3. Box and water (⚑ c)

**Recommended:** TIP3P (the only water model MolForge has, and FreeSolv's calculated values use it), about 800
waters, at least 12 Å from the solute to the box edge, a 10 Å cut-off, PPPM. Labelled with the water model and
charge method. Other water models (OPC, TIP4P/2005) and other solvents (octanol for log P) later, each its own
decision.

### 4. Where it runs, and the worked example (⚑ d)

**The cost, estimated, not measured:** about 2,500 atoms; the speed registry gives roughly 80 ns/day on 16 cores
at that size for ordinary MD; the soft-core pair style is slower by an unmeasured factor, assumed 1.5, so about
55 ns/day. About 23 ns per replica and molecule is then about 10 h on 16 cores: **roughly 170 SUs per replica and
molecule, about 500 SUs per molecule with three replicas.** A speed pilot would replace these numbers before any
export. The local GPU has `lj/cut/coul/long/soft/gpu`; its speed here is not measured either.

**Recommended:** a pilot first, here: methane and ethanol, one replica each, on the local GPU, to measure the speed
and check the cycle against FreeSolv's experimental values (methane +2.00, ethanol −5.0 kcal/mol, to be read from
FreeSolv with their original references). Then a FreeSolv subset of 8 molecules spanning the chemistry (methane,
ethanol, acetone, benzene, toluene, phenol, acetic acid, ethyl acetate), three replicas each, on the cluster or
here, depending on the measured speed, with the SUs shown before any export.

## Consequences

- A new property module `solvation` (protocol, analysis, feasibility, Property panel), its own atom types for the
  solute, and a gas-phase leg run here.
- `pymbar` (MIT) becomes a dependency (option a), recorded in `THIRD_PARTY.md`.
- The worked example shows GAFF2 + RESP's hydration free energies, labelled with the water model and charges, against
  experiment; FreeSolv's own GAFF + AM1-BCC calculated values beside them as a reference point.
- Not covered now: charged solutes (finite-size corrections), solvents other than water, absolute binding free
  energies, MBAR reruns (option), enhanced sampling.

## Answers (user, 2026-12-13)

- **a.** Decoupling in three legs; BAR between neighbouring windows with pymbar (MIT) as a dependency; TI beside it,
  with a warning when the two disagree.
- **b.** Three replicas per molecule, the SE between them reported with each replica's BAR SE beside it; the
  feasibility check before export.
- **c.** TIP3P, about 800 waters, at least 12 Å from the solute to the box edge, 10 Å cut-off, PPPM.
- **d.** A local pilot first (methane and ethanol, one replica each, this PC's GPU) to measure the speed and check
  the cycle; then the 8 molecules, three replicas, here or on the cluster depending on the measured speed, with the
  SUs shown before any export.

## As built (2026-12-13)

- `core/solvation.py`, with the commands `molforge solvation`, `solvation-export` and `solvation-analyse`. The
  Property panel entry comes after the pilot.
- **Windows:** the charge leg's last state (charges off, full vdW) is also the vdW leg's first, so the water leg
  has 18 windows, not 19.
- **Time step:** 1 fs, with TIP3P rigid and the solute flexible. SHAKE cannot hold methane's four C–H bonds in one
  cluster, and a 2 fs step would need them held.
- **Each window is a one-core run** from its replica's packed box: minimisation, 2 ps of NVT at 0.5 fs, 200 ps of
  NPT, then 1 ns of production. The cluster bundle packs them one per core, as sorption's runs are.
- **The solute's own types:** `read_data … extra/atom/types`, one type per solute atom, and every pair coefficient
  written explicitly (Lorentz–Berthelot). At full coupling the energy equals that of MolForge's own parameter file
  to the last digit, checked here.
- **A trap in `compute fep`:** it perturbs type pairs I ≤ J only. With the solute's types (numbered after the
  water's) given first, it reported ΔU = 0 for every vdW step. The water's range now goes first, and a test runs
  LAMMPS to compare `compute fep` against direct energy differences for a charge step and a soft-core step.
- **TI:** dU/dq on the charge windows and dU/dλ on the vdW windows, by a 0.001 step, integrated by the trapezoid
  rule. **Overlap:** each neighbouring pair's from a two-state MBAR on the same samples.
- **Sampling and PPPM:** a sample every 0.5 ps (the ADR proposed 0.1 ps) and PPPM at 1e-4. Each sample recomputes
  the energy three times (back, forward, TI). On one core, methane in 800 TIP3P took 23 ms/step at 0.1 ps and 1e-5,
  21 ms at 0.5 ps and 1e-5, and 13 ms at 0.5 ps and 1e-4 (the PC loaded with other runs). 2,000 samples per window
  remain, and BAR decorrelates them first.
- **No GPU for the water windows:** this LAMMPS build's `lj/cut/coul/long/soft/gpu` stops without a message at the
  first step when `compute fep` changes λ (λ = 0.05 and 0, 2026-12-13). The water windows run on the CPU, here
  side by side (`--parallel`) or as a bundle's one-core runs.
- **The feasibility check before export:** from a finished one-replica pilot's BAR SE, inflated by 1.5 and divided
  by √replicas (`solvation-export --pilot`).

## Pilot result (run 2026-12-13 to 16, written up 2026-12-20)

One replica each, GAFF2 with RESP charges, TIP3P, 298.15 K, BAR (TI beside it). References from FreeSolv v0.52
(`database.txt`, MobleyLab/FreeSolv on GitHub, read 2026-12-20), with the experimental reference each entry gives:

| Solute | ΔG_hyd, BAR (kcal/mol) | TI | charge / vdW parts | Measured (FreeSolv) | FreeSolv's GAFF + AM1-BCC |
|---|---|---|---|---|---|
| methane | +2.24 ± 0.04 | +2.18 | −0.04 / +2.28 | +2.00 ± 0.20 (doi 10.1039/P29900000291) | +2.45 |
| ethanol | −4.18 ± 0.05 | −4.22 | −6.18 / +1.99 | −5.00 ± 0.60 (doi 10.1021/ct050097l) | −3.39 |

- BAR and TI agree within 0.06 kcal/mol. The smallest neighbour overlap in water is 0.52 (methane) and 0.43
  (ethanol); the box densities 0.984 and 0.985 g/cm³.
- Methane is 0.24 kcal/mol above experiment, within 1.2 of the experiment's own 0.20 uncertainty, and closer than
  FreeSolv's GAFF value. Ethanol is 0.82 kcal/mol less favourable than measured (within the 0.60 uncertainty
  FreeSolv assigns by default, at 1.4 of it), and 0.79 closer than FreeSolv's AM1-BCC value; the RESP charges
  bind it to water more strongly than AM1-BCC.
- The ± are BAR's single-replica errors. The cycle is sound; the 8-molecule set waits for the new allocation.
