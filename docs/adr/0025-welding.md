# ADR-0025: Welding of two slabs (the last Phase 3 property protocol)

**Status:** Accepted 2026-11-25. The design choices are the user's; the defaults below are MolForge's and can be
changed in each protocol's settings.

## Context

ADR-0021 listed welding of two slabs among the vitrimer properties. ADR-0023 (⚑ c) deferred it until after Phase 3c,
because it needs slabs, and MolForge had none. Phase 3c is done (2026-11-25), and the user asked for the Phase 3
carry-overs to be finished before Phase 4: welding first, then Si/B exchange through MACE.

A crosslinked network cannot be cut without breaking bonds, and the surface is exactly where welding happens. So how
the slabs are made decides what the protocol measures.

## Decisions (user, 2026-11-25)

1. **Slabs.** Each slab is packed and cured on its own, in a box closed along z by repulsive walls (`boundary p p f`,
   `fix wall/lj93`). No bond is ever cut: each slab has two real free surfaces, like a separately cured piece. The
   two slabs of a weld are two independent cures with different packing and cure seeds. The walls are removed when
   the slabs are joined.
2. **Geometry: a periodic stack.** Slab A is below slab B in a box periodic in all three directions. This gives two
   interfaces per box (A top / B bottom, and B top / A bottom through the boundary), no vacuum and no free surfaces,
   so twice the statistics per run. It is the same periodic-sandwich idea as the interface builder.
3. **Observables, each with a paired exchange-off baseline**, as for stress relaxation:
   - **bonds across the interface:** network bonds with one atom from each slab, against time (the topological
     weld);
   - **interdiffusion:** density profiles along z of atoms from slab A and from slab B, against time, giving the
     interpenetration width;
   - **a pull test across the weld:** after the hold, a tensile run along z, with peak stress and work of
     separation. At about 4,000 atoms this may be inconclusive, as stress relaxation was (docs/phase3b.md §19).
     The three-outcome rule of 2026-11-24 applies.

## Design

**Where the slabs and the stack come from.** A weld needs its stack before the protocol runs, so that the exchange-off
and exchange-on jobs of a replica start from the same stack (as replica networks do, ADR-0023 §6). The stack is a
replica's "network":
- **built here:** pack and cure both slabs locally, then stack them;
- **a cure bundle:** both slab cures run in one cluster job, and Import Results stacks them;
- **an existing stack.**

The stacking is done in Python, on cured structures: slab B is shifted above slab A by the slab thickness plus a gap,
and the box is made periodic in z.

**Slab cure.** This is the recipe's own cure (`bondreact.cure_script`) with three additions:
- `boundary p p f`;
- `fix wall/lj93` at both z faces;
- `kspace_modify slab 3.0` when the force field uses PPPM.

The box keeps the in-plane size it was packed with, and both slabs of a weld get the same one, so the stack needs no
lateral rescaling. The packed height follows from the recipe's density. The walls keep the slab from spreading, and
the slab's own surfaces relax inside them.

**Which atom came from which slab.** Slab A's atoms keep ids 1..n_A and slab B's become n_A+1..N. The stack records
n_A (`weld.json`). Exchange reactions do not renumber atoms, so every dump can be split by id.

**The jobs of a replica**, each a Protocol of stages:
- **off:** equilibrate (NPT along z only, keeping the slabs' in-plane cell; this closes the gaps), then the weld
  hold, then the pull. An anisotropic barostat was tried first: in the first trial (2026-11-25) a weakly cured,
  liquid-like stack drifted in shape at constant volume (x 19.8 → 14.6 Å, z 49 → 72 Å in 20 ps), and the interface
  area drifted with it;
- **on:** the same, with the recipe's exchange reactions during the weld hold.

**New stage kinds:**
- `weld_hold`: a zero-strain hold, NVT at the equilibrated box. It records:
  - z density profiles of slab A and slab B, from `compute chunk/atom bin/1d` in reduced units and `fix ave/chunk`,
    every `profile_ps`;
  - the dynamic-bond dump, when exchange runs;
  - checkpoints every `ckpt_ns`.
- `pull`: tension along z at a constant engineering strain rate (`fix deform z erate`), with x and y held by a
  barostat at P. It records the stress pzz against strain (`pull_<tag>.dat`), up to `pull_strain`.

**Analysis on import:**
- **Crossing bonds:** bonds between an atom ≤ n_A and an atom > n_A, against time. Exchange-off has none by
  construction, and the analysis checks that.
- **Interdiffusion width:** for each interface, the width over which both slabs' densities exceed 10 % of the bulk
  value, against time. It is also reported as the overlap integral of the two profiles.
- **Pull:** peak stress, the strain at the peak, and the work of separation per interface area (∫σ dz over the
  interface area, in mJ/m²). It also records where the stack broke (the gap in the final density profile): at an
  interface, or inside a slab.
- **Replicas:** mean ± SE over replicas, exchange on against off. The outcome is pass, fail or inconclusive by the
  rule of 2026-11-24. The difference must exceed 2 SE for "the exchange welds", and the off baseline must show no
  crossing bonds.

**Defaults** (protocol settings):

| Setting | Default |
|---|---|
| T | 600 K |
| weld hold | 5 ns |
| profile_ps | 50 ps |
| ckpt_ns | 1 ns |
| pull rate | 1 per ns, to strain 1.5 |
| gap when stacking | 3 Å |
| wall | ε 0.5 kcal/mol, σ 3.0 Å, cutoff 7.5 Å |
| slab thickness | from the packed count and density (the recipe's counts, per slab) |

The smoke test, the Tg + 50 K warning, checkpoints with `continue.sh`, the cost from the speed registry and the
explicit account apply as for every property protocol (ADR-0023).

## Build steps

1. Slab cure: wall option in the cure script, slab packing, local test on a small recipe (free surfaces in the density
   profile, no atom past a wall).
2. Stacking: two cured slabs to a periodic stack with `weld.json`.
3. Stage kinds `weld_hold` and `pull`, with generator and matcher round-trip tests.
4. The `Weld` property protocol: the off and on jobs, the smoke test, the cost.
5. Analysis on import: crossing bonds, interdiffusion, pull, replicas, outcome.
6. Replica stacks in the Protocol page and Preflight (built here, cure bundle, existing), and the GUI.
7. Software check on the reference vitrimer (DGEBA + 4-AFD, thiol–disulfide exchange), with Gasteiger charges and a
   small box, here. Then docs and the manual.

## Consequences

- The cure gains one option (walls) and keeps its default unchanged.
- The protocol framework gains two stage kinds and one protocol.
- A weld replica costs about two cures plus two jobs. The SU projection in Preflight counts all of it.

## As built (2026-11-25)

All seven build steps are done, with two changes from the design above.
- **Barostat:** the equilibration's barostat acts along z only; the slabs keep their in-plane cell. An anisotropic
  barostat was tried first, and the stack drifted in shape at constant volume.
- **Slab A's atom count:** it travels with each replica's data file as `weld.groups` (`variable weld_n_a equal N`),
  not in the script. A condensation cure removes its byproduct, so the count can differ between replicas.

The pieces:
- `react/weld.py`: the stack and the slab membership;
- `react/recipes.py`: `slab_cure`, `weld_stack` (independent seeds: slab B's are slab A's + 1000) and slab cure
  bundles;
- `react/bondreact.py`: `wall_lines` (`boundary p p f`, `wall/lj93` at both z faces, `kspace_modify slab 3.0`);
- `build/packmol.py`: `pack_slab`;
- `protocol/property_stages.py`: the `weld_hold`, `pull` and `restore_from` stages;
- `protocol/properties.py`: `Weld`;
- `analysis/weld.py` and `protocol/analysis.py`: `weld_job` and `weld_group`;
- `protocol/networks.py`: replica stacks built here, or as two slab bundles per replica, stacked when both are back;
- the GUI: Build › Crosslinked Network › **Form: Weld stack**; the Protocol page refuses Welding on anything else.

**Software check on the reference vitrimer** (`scripts/weld_check.py`, 2026-11-25): DGEBA + 4-AFD, disulfide
metathesis, Gasteiger charges, 8 DGEBA + 4 AFD per slab, 1,008 atoms, run here.
- **Slabs:** conversions 56 % and 75 %.
- **Smoke tests:** both jobs passed.
- **Weld hold (100 ps at 600 K, exchange probability 1, an accelerated test):**

| | exchange off | exchange on |
|---|---|---|
| bonds across the interfaces at the end | 0 | 4 (two metathesis events: 0, 2, 4) |
| per nm² of interface | 0 | 0.63 |
| interdiffusion width / overlap | 7.8 / 1.7 Å | 9.1 / 2.0 Å |
| pull (10/ns to strain 1.0): peak stress, work of separation | 193 MPa, 279 mJ/m² | 169 MPa, 187 mJ/m² |
| network conserved (S–S bonds 8 → 8, nothing retyped) | | yes |

- **Outcomes:** the baseline check passes. With one replica, every on/off comparison is inconclusive, as the
  three-outcome rule requires.
- **Pull:** neither stack broke by strain 1.0 at this size and rate. The protocol's default pull goes to strain 1.5.

This checks the software, not a property.
