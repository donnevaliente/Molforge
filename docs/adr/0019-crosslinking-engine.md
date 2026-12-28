# ADR-0019: Crosslinking engine for network building: `fix bond/react` by default, the scripted loop as an option

**Status:** Accepted 2026-11-18 by the user (proposed 2026-11-17), on two conditions, both met: one
replica per engine rerun with the release, minimise and relax fix (`docs/phase3a.md` §8), and network
property protocols building each replica's own network by default. It amends ADR-0013, which proposed
the scripted loop as the default and left the choice open ("⚑ To confirm in Phase 3").

**Context.**

- ADR-0013 chose to support both approaches from one reaction definition: (A) a scripted loop that
  stops MD, forms bonds in MolForge and restarts, and (B) LAMMPS `fix bond/react` (the REACTER
  protocol: Gissinger, Jensen & Wise, *Polymer* 2017, 128, 211–217, doi:10.1016/j.polymer.2017.09.038;
  *Macromolecules* 2020, 53(22), doi:10.1021/acs.macromol.0c02012). Both are now built
  (`core/react/crosslink.py`, `core/react/bondreact.py`) and share the reaction definitions, the
  templates from model compounds, the charge scheme and the closed type set (`docs/phase3a.md` §3).
- **New since ADR-0013:** agents may not connect to the user's cluster. Cluster work is a job bundle
  that the user uploads, submits and copies back (2026-11-16). A bundle is one batch job.
  - **bond/react** is one LAMMPS run: it fits a bundle as it is (`molforge crosslink --cluster`).
  - **The loop** needs MolForge between LAMMPS runs, tens to a hundred times per cure. On the
    cluster that would mean Python, RDKit, SciPy, AmberTools' parmchk2 and MolForge itself inside
    the job, a driver script, and a much larger bundle to set up and debug without access.
- Both the local install and the user's cluster have the REACTION package, release 29 Aug 2024
  (Update 3 here, Update 4 on the cluster, from the recorded `lmp -h`).

**Measurements** (`docs/phase3a.md` §4). 40 EGDGE + 20 HMDA, 1520 atoms, GAFF2 with RESP from model
compounds, cure at 500 K, both engines from the same packed box, 3 replicas, target 85 % conversion:

| | Scripted loop | `fix bond/react` |
|---|---|---|
| Per-site result (types, charges, bonds; angles and dihedrals vs a rebuild) | reference | identical (test, both reactions) |
| Net charge | conserved exactly | conserved exactly |
| Reached 85 % | 3 of 3 | 3 of 3 |
| Density at 298 K (mean ± SE, 3 replicas) | 1.1196 ± 0.0079 g/cm³ | 1.1247 ± 0.0033 g/cm³ |
| Difference | | +0.005 ± 0.009 g/cm³ (z = 0.6): no difference detectable at about 1.5 % (2σ) |
| Wall time, fixed 20 ps cure (two runs) | 64, 62 s (22 LAMMPS starts) | `Nevery` 1: 125, 98 s; 10: 59, 57 s; 100: 37, 40 s |
| Same box, plain NVT, no reaction | 33 s | 33 s |
| Runs on the cluster as a bundle | no (needs MolForge between runs) | yes, as one job |

The kinetics are not compared, because the two were not set up alike: the loop searched every 1,000
steps and bond/react every step; only bond/react has the 3 Å limit on the moving hydrogen; the loop
minimises and redraws velocities after each batch. Neither is a model of cure kinetics.

**Decision.**

1. **Default engine for building networks: `fix bond/react`**, with `Nevery 10` (it costs about
   half of `Nevery 1` and converted as fast in the timing runs; the replicas ran at `Nevery 1`).
2. **The scripted loop stays as an option** (`--engine loop`, GUI "Scripted loop"), local only. It
   is the reference the bond/react templates are tested against, and the place for reactions a
   template cannot express (below).
3. Both engines keep sharing everything but the driving: one reaction definition, templates from
   real model compounds, the template charge scheme, one closed type set. A change in one cannot
   drift from the other unnoticed: the single-site equivalence test compares them on every run.
4. Every cure from bond/react is checked after the run: LAMMPS's angles and dihedrals against a
   rebuild from the bonds, the net charge, and the types against the closed set.

**Consequences.**

- Network building on the cluster works with the user-run bundle workflow, with no agent access.
- A pre-reaction template fixes the state of every reactive group inside it (LAMMPS matches atom
  types). With the 3-bond depth used here, the templates for this chemistry contain no second
  reactive group, which MolForge checks. A chemistry where two reactive groups are within the
  template depth would need one template per neighbour state; that is where the loop is the
  simpler tool, and it is the first thing to check for each new recipe (Phase 3b).
- The cure's search interval changes the history (which pairs react first), not the bookkeeping.
  Densities of the cured networks agreed within the replica spread.
- The replica spread (0.024 g/cm³ between loop networks) is larger than the engine difference.
  Property protocols on networks should build each replica as its own network (packing and cure),
  not only redraw velocities.

**Alternatives considered.** The loop as the default (ADR-0013's proposal): rejected for network
building because it cannot run as one cluster job, and the measurements show no benefit that would
outweigh that. A two-step bond/react reaction as in LAMMPS's `tiny_epoxy` example: not used, because
its intermediate (a charged ammonium/alkoxide pair) has no closed-shell model compound to take
types and charges from; the single step with a distance constraint on the moving hydrogen and the
fix's stabilisation ran without problems in every cure.

**Follow-up (2026-11-18).** The rerun with the fix: loop 1.1259 ± 0.0016 g/cm³, bond/react
(`Nevery 10`) 1.1102 ± 0.0021 g/cm³; all eight networks built so far give 1.1211 ± 0.0095 g/cm³
(sd between networks), so both reruns lie within the network-to-network spread. Every check passed.
Property replicas of a network now each build their own network (`workflow.replica_inputs`).
