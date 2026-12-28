# ADR-0049: Energy-based bond exchange by NCMC

**Status:** Closed 2026-12-21 by its stop rule (*Diagnostic result*, at the end): `fix bond/react` stays MolForge's exchange engine. Accepted 2026-12-17 (*Answers*). Proposed 2026-12-17. Roadmap "NCMC energy-based exchange" (STATE 10a; ADR-0021 Amendment 1). 

## Context

**Why.** `fix bond/react` exchanges bonds with a probability per attempt that the user sets (ADR-0021 decision 3):
it never looks at the energy change, so the network's exchanged state is not Boltzmann-weighted. The Metropolis
Monte Carlo built in 3b.2 failed its detailed-balance test (ADR-0021 Amendment 1): a swapped S–S bond starts about
2 Å from its equilibrium length, so raw energies are useless, and a local minimisation is not invertible, so
relaxed energies break detailed balance (⟨exp(−ΔE/kT)⟩ = 3.8 instead of 1 in liquid dimethyl disulfide).

**NCMC** (Nilmeier, Crooks, Minh and Chodera, *PNAS* 108, E1009, 2011) drives the proposed change over a short
switching protocol instead of making it at once. The Hamiltonian goes from the old topology to the new one in
n steps of λ, with MD propagation between them. The move is accepted with probability min(1, exp(−β W)), where W
is the protocol work: the sum of the energy jumps at each λ change. With a time-symmetric protocol and propagation
steps that keep the canonical distribution, this satisfies detailed balance exactly, however short the protocol.
A short protocol only lowers the acceptance.

**What LAMMPS (29 Aug 2024, this PC) can switch with `fix adapt`** (measured 2026-12-17 on a four-atom test):

| Term | `fix adapt` | Note |
|---|---|---|
| bond harmonic k | yes | |
| angle harmonic k | yes | |
| dihedral (fourier, charmm) | **no** ("Nothing to adapt") | change by `dihedral_coeff` between run segments |
| improper cvff | **no** | same |
| pair LJ epsilon, atom charge | yes | |
| bond special (explicit pair terms) | not tested to the end | needs `special_bonds lj 0 1 1`-type settings |

**The hard part: exclusions.** A swap changes which pairs count as 1-2, 1-3 and 1-4 neighbours. LAMMPS takes
those from the bond list at setup and applies them by atom ID. At the old endpoint, the atoms of a new bond must
interact as non-bonded neighbours; at the new endpoint, they must not. Keeping both topologies present and scaling
their force constants is therefore not enough. The pairs whose exclusion changes (a few dozen around one swap) must
be taken out of the pair style and put back as explicit pair terms weighted by λ.

**The engine.** LAMMPS's Python library cannot be loaded into MolForge's own process on Windows (DLL clash with
RDKit and SciPy), and MolForge links no GPL code. The 3b.2 Monte Carlo therefore drove LAMMPS in a separate worker
process over a pipe (`engine/lammps_worker.py`, removed with it; in commit c762c7b). NCMC needs the same worker: it
switches coefficients between short `run` segments and reads the energies.

## Decision (proposed)

1. **Method** (⚑ a): NCMC with a symmetric protocol, run by MolForge through the LAMMPS worker process (restored
   from c762c7b). For each attempt:
   - Pick a site pair that `fix bond/react`'s template would match.
   - Remove the pairs whose exclusion changes from the pair style (`neigh_modify exclude`); add them back as
     explicit λ-weighted pair terms.
   - Switch the old bonded terms from full to zero and the new ones from zero to full: bonds and angles by
     `fix adapt`, dihedrals and impropers by coefficient updates between segments.
   - Over n λ steps, run m MD steps between them (NVT, Langevin).
   - Accept on W.
   - Then plain MD continues.
2. **Validation first** (⚑ b): the detailed-balance test the Monte Carlo failed, in liquid dimethyl disulfide at
   400 K, with 500 or more attempts:
   - ⟨exp(−β W)⟩ = 1 within 2 SE (Jarzynski).
   - The forward and reverse work distributions cross at ΔF = 0 (Crooks; the swap is degenerate).
   - Acceptance reported against protocol length.
   - Nothing reaches the GUI before this passes.
3. **Scope** (⚑ c): disulfide metathesis first, the degenerate exchange of 3b.2. Then the other associative
   mechanisms, one at a time.
4. **Where it runs** (⚑ d): locally first. A cluster bundle later would carry the worker and the LAMMPS Python
   module, which the cluster's LAMMPS may not have.
5. **Reported as** an energy-weighted exchange: accepted swaps per site per ns, acceptance, ⟨W⟩. Like bond/react's
   rates, it makes no kinetic claim: NCMC samples the equilibrium, not the rate.

## Questions ⚑

a. Build NCMC this way (worker process, `fix adapt` plus coefficient updates, explicit pair terms for the changed
   exclusions)? Or keep `fix bond/react` only and close the roadmap item?
b. Is the validation gate the detailed-balance test above, before anything reaches users?
c. Disulfide metathesis first?
d. Local only to start?

## Answers (2026-12-17)

The user chose "Build it, validate first" (the recommended option), which answers all four questions:

- a: NCMC as proposed, through the LAMMPS worker process.
- b: the detailed-balance test in liquid dimethyl disulfide is the gate; nothing reaches the GUI before it passes.
- c: disulfide metathesis first.
- d: local only to start.

## Built (2026-12-17; the gate has not run yet)

Code: `engine/lammps_worker.py` (restored from c762c7b and extended), `react/ncmc.py`,
`scripts/ncmc_detailed_balance.py`, `tests/test_ncmc.py`. Nothing is in the GUI or the CLI.

How it differs from the proposal above, and why:

1. **Everything that switches is computed in the worker, not by `fix adapt` or coefficient commands.** The box is
   loaded with the union topology. The terms of one side only keep switch types at zero force constant: LAMMPS
   keeps them only for its special list. One `fix external` callback (`Switch`) computes:
   - the switched bonds, angles, dihedrals and impropers;
   - the pairs whose special weight differs between the old, new and union graphs. The weight is the shortest
     bond-graph distance, as LAMMPS builds it.

   The first version changed coefficients between `run` commands. It spent about 4.7 ms of each step re-initialising
   LAMMPS (PPPM included) 800 times per attempt. Now the whole protocol is one `run N`, with the weights changed by
   the callback every 10 steps.
2. **Soft forms.** The switched pair terms take LAMMPS's `lj/cut/soft` and `coul/cut/soft` forms (n = 1,
   α_LJ = 0.5, α_C = 10 Å²). The switched harmonic bonds and angles take a pseudo-Huber form,
   E = 2hKd²/(1 + q) with q = √(1 + (1 − h)d²/c²), and c = 0.1 Å and 0.1 rad. Both forms are exact at h = 0 and
   h = 1.
3. **Acceptance on the total-energy change.** Velocity Verlet with the perturbations between drift and kick is
   reversible and volume-preserving. So min(1, e^(−βΔE) q_rev/q_fwd) is exact, with ΔE the kinetic-plus-potential
   change over the protocol. The integrator's own energy error is included; it is reported separately ("shadow").
4. **The gate's identities, stated exactly.** Sites are proposed from the configuration (`fix bond/react`'s cutoff
   and constraints), so q_fwd ≠ q_rev, and a reverse swap is sometimes not among the end state's sites. With
   W′ = ΔE − kT ln(q_rev/q_fwd) and v = 1 when the reverse swap is proposable, detailed balance in a degenerate
   exchange gives:
   - ⟨e^(−βW′) v⟩ = ⟨v⟩ (the Jarzynski form of the proposal's "⟨exp(−βW)⟩ = 1");
   - ⟨v [W′ < 0]⟩ = ⟨v e^(−βW′) [W′ > 0]⟩ (a bounded form of Crooks).

   Each must hold within 2 SE, with SEs from block averages. The proposal's "crossing at ΔF = 0" is automatic in a
   degenerate exchange, so the bounded form replaces it.

Checks that pass (`tests/test_ncmc.py`, 7 tests):
- The union box with its worker terms has the old topology's energy at the old end and the new one's at the new
  end, at the same coordinates, within 1e-3 kcal/mol. Measured: 6e-5 to 4e-4 kcal/mol in every attempt so far.
  Without the explicit pair terms it is off by more than 1 kcal/mol.
- The worker's derivatives (soft forms, angle, dihedral) agree with finite differences. This caught a sign error
  in the middle atoms' dihedral gradient.
- The statistics detect a biased work distribution.

Work per attempt in liquid dimethyl disulfide: 64 molecules, 1.05 g/mL, 400 K, GAFF2 with RESP, kT = 0.79 kcal/mol.
These are single attempts at a few configurations.

| Switch | Protocol | ΔE or W (kcal/mol) |
|---|---|---|
| harmonic terms, linear, all at once | 1 ps / 10 ps | 80–100 / 55–64 |
| soft (rational) bonds and angles | 2 ps | 108 (dissipated at the end) |
| pseudo-Huber, c = 0.3 | 2 ps / 5 ps | 30–35 / 17–21 |
| pseudo-Huber, c = 0.1, pair window 0.5 | 5 ps | 9–15 |
| same | 10 ps | 4.9–5.7 |
| same | 20 ps | 3.1–4.0 |

Cost: LAMMPS alone runs this 640-atom box at about 11 ms per step on one busy core of this PC (78 % in the pair
loop, normal for a 10 Å cutoff with PPPM), and the callback adds about 1 ms. A 20 ps attempt takes about 4–6
minutes, so a 500-attempt gate is 1.5–2 days of local CPU. The box cannot be smaller: it must be wider than twice
the 10 Å cutoff.

## The gate on the cluster (user, 2026-12-17)

Given that cost, the user chose to run the gate on the cluster instead of this PC: four independent chains of 125
attempts, 8 cores each, so this PC stays free. This replaces "local only" for the gate; it does not change what the
gate tests.

- **Environment.** The cluster's existing LAMMPS builds don't fit. The MACE environment is a GPU build without
  EXTRA-MOLECULE, so it has no `dihedral_style fourier`. The conda-forge `lammps` package needs glibc ≥ 2.38.
  The build helper therefore has a new route, `python-cpu`: official stable LAMMPS compiled as a shared library with
  its Python module, EXTRA-MOLECULE and OPENMP. It has no MPI, because the worker is one process. The conda side is
  Python 3.12 with numpy, scipy and RDKit. The user builds and probes it (`molforge cluster env-build ... --route
  python-cpu --accelerator none`). The probe runs on a CPU node and now also checks that the library starts and has
  `dihedral fourier` and `fix external`.
- **Retyping without AmberTools.** After each swap, `ncmc.TypeSet` looks every term's label up in the network's
  closed type tables, following GAFF2's own rules:
  - bond and angle labels must be in the tables;
  - a dihedral label GAFF2 gives an all-zero barrier is left out, as `gaff._assign_dihedrals` leaves it out;
  - an improper gets the first permutation of the type-sorted outer atoms whose label is in the tables.

  Its result equals `NetworkFF.retype` on dimethyl disulfide and on diphenyl disulfide. Diphenyl disulfide has
  aromatic impropers and leaves out `ca-ss-ss-ca`.
- **Bundles** (`react/ncmc_gate.py`, `scripts/ncmc_detailed_balance.py --cluster`):
  - The box is prepared here (RESP, packing, minimisation, 20 ps of MD) and pickled with the templates, the
    `TypeSet` and the settings.
  - Each chain's job unpacks MolForge's own source from the bundle, runs 50 ps of warm-up MD with its own seed, then
    its attempts. It writes `ncmc_progress.json` every 10 attempts, so a job stopped at its wall time keeps its
    attempts.
  - The worker uses OpenMP threads (`-sf omp`).
  - `scripts/ncmc_gate_combine.py` pools the chains into `ncmc.balance_stats`.

## Gate result (chains run 2026-12-18, read 2026-12-20): not passed

Four chains of 125 attempts (20 ps protocol at 1 fs, 400 K, 64 dimethyl disulfide molecules), 8 cores each; wall
times 20–30 min (about 13 SU in all, far under the 2.3 h per chain projected from this PC). Pooled by
`scripts/ncmc_gate_combine.py`:

| | |
|---|---|
| attempts with a site / accepted | 282 / 1 (0.35 %) |
| end-point energy checks | start ≤ 7.0e-4, end 2.6e-5 kcal/mol (pass) |
| ΔE (work + shadow) | 6.35 ± 4.80 kcal/mol (σ = 6.0 kT); shadow 0.09 ± 1.43 kcal/mol |
| reverse swap proposable (v = 1) | 33 of 282 (11.7 %) |
| ⟨e^(−βW′) v⟩ against ⟨v⟩ | 0.0035 against 0.117, difference −0.114 ± 0.019 (6 SE): **fails** |
| bounded Crooks | 0 against 0.0035 ± 0.0022: passes, but carries no information |

Two causes, both in the design, neither shown to be an error in the engine:

1. **The reverse swap is rarely proposable.** The proposal uses the published criterion (S1···S3 within 4.12 Å and
   S2···S4 within 4.12 Å). After a swap the reverse needs the old partners S1···S2 and S3···S4 back within
   4.12 Å; with their bonds switched off over 20 ps they drift apart in 88 % of attempts, and those moves can never
   be accepted (q_rev = 0). All 25 attempts with negative work were among them. A longer protocol, which would lower
   the work, makes this worse.
2. **The work spreads too widely for the identity to be tested.** With σ_W ≈ 6 kT, ⟨e^(−βW′)⟩ is set by rare
   low-work attempts that ~300 samples almost never contain, so the estimate falls far below its true value even for
   an exact method. The gate as written needs σ_W of about 1–2 kT.

So the gate neither shows a bias nor rules one out, and at 0.35 % acceptance the exchange is too slow to use.

## Redesign (user, 2026-12-20: redesign, diagnose first)

- **Weighted proposal** (`NCMCSettings.proposal = "weighted"`, now the default). Each matched site gets weight 1
  inside the reaction's window (initiators between rmin and the cutoff, constraints within their bounds) and
  exp(−(excess / w)²) per distance outside it, w = 1.0 Å (MolForge's choice), listed out to 4.5 Å beyond the
  window (weight < 2e-9). One site is drawn with probability weight / total. q_fwd and q_rev are these
  probabilities at the start and end states, recorded per attempt, and enter the acceptance and the gate
  statistics exactly. The reverse swap stays proposable when the old partners drift a few Å out of the window.
  `"cutoff"` keeps `fix bond/react`'s hard window.
- **Diagnostic before any new gate.** On the cluster: the same 640-atom box, protocols of 50, 100 and 200 ps, two
  chains of 15 attempts each. It measures the work's spread σ_W and the reverse-proposal probability at each
  length. **Stop rule:** if σ_W is still above 2 kT at 200 ps, NCMC is closed and `fix bond/react` stays the
  exchange engine. Otherwise the gate is rerun at the shortest length with σ_W ≤ 2 kT.

## Diagnostic result (chains run 2026-12-20, read 2026-12-21): NCMC closed

Liquid dimethyl disulfide, 64 molecules (640 atoms), 400 K (kT = 0.795 kcal/mol), weighted proposal, two chains of
15 attempts per protocol length (`scripts/ncmc_gate_combine.py`). W is the total work of an attempt (ΔE in
`ncmc.json`), split into the protocol work and the integrator's shadow work:

| switch | accepted | reverse proposable | σ_W | σ of protocol work | σ of shadow work | mean protocol work | mean shadow work |
|---|---|---|---|---|---|---|---|
| 50 ps | 1/30 | 100 % | 4.7 kT | 4.6 kT | 1.4 kT | 6.3 kT | 0.7 kT |
| 100 ps | 6/30 | 97 % | 4.2 kT | 3.5 kT | 2.0 kT | 3.2 kT | 1.0 kT |
| 200 ps | 3/30 | 100 % | 6.2 kT | 3.5 kT | 6.3 kT | 2.2 kT | 2.7 kT |

End-point energy checks: at most 9e-4 kcal/mol at every length. **σ_W at 200 ps is 6.2 kT, above the 2 kT of the stop
rule, so NCMC is closed.** The redesign did what it was for: the reverse swap is now proposable in 97–100 % of
attempts (12 % before). But the protocol work's spread stops falling at 3.5 kT between 100 and 200 ps, while the
shadow work's spread grows with the switch length (the integrator's error accumulates over the longer protocol). No
switch length brings σ_W near 2 kT. The NCMC code stays in `react/ncmc.py` with its tests, unreleased (not in the
GUI or the command line). Exchange in MolForge stays `fix bond/react`: a probability per attempt, labelled as not
energy-weighted (ADR-0021).
