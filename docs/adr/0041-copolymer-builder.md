# ADR-0041: Copolymer builder

**Status:** Accepted 2026-12-11 (*Answers*, at the end). Proposed 2026-12-11. Roadmap 8.4 (`docs/roadmap.md`): random, block, alternating and graft copolymers,
with sequence control and statistics. It comes before 8.5 (miscibility χ), which needs polymer blends.

## Context

**What a researcher wants from it:**
- **Statistical copolymers:** a melt of chains at a set composition. Each chain has its own sequence drawn from a
  stated statistics, so that the box samples sequences the way a real sample does. The properties are then
  compared across compositions: density, Tg (Fox or Gordon–Taylor), CED.
- **Block copolymers:** di-, tri- and multiblocks of set block lengths, for interfacial and mechanical work. At MD
  sizes a block copolymer does not microphase-separate within a run; the builder only makes the chains.
- **Alternating and gradient copolymers,** and a sequence given explicitly (for example from a kinetic model or an
  NMR-derived sequence).
- **Statistics:** the composition, the dyad and triad fractions, and the mean run lengths of what was built,
  against what the chosen statistics predicts.

**What MolForge has (ADR-0019, §3.7):**
- **A repeat unit** is a SMILES with a head `[*:1]` and a tail `[*:2]`, joined head to tail, with caps and
  tacticity.
- **Types and charges come from a three-unit oligomer** (`polymer.parametrize_chain`). Antechamber types it, and
  RESP is fitted with the middle unit, and the first unit with its cap, constrained to zero charge. The middle
  unit's types and charges are copied to every interior unit, so a chain of any length is neutral.
- **`check_oligomer`** confirms that a five-unit oligomer gets the same types as the copies, which is the
  assumption.
- **Packing:** Packmol packs any number of distinct molecules (one species per chain).

**What is new for a copolymer** is that a unit's neighbours vary. Its atom types near a junction can depend on
whether the neighbour is A or B (for example, an ester carbonyl next to an aromatic ring). Its RESP charges
depend on its neighbours a little, through the fit. With k monomers there are k³ distinct triads, one per middle
unit and pair of neighbours.

## Decision (proposed)

### 1. Architectures (⚑ a)

`CopolymerSpec`: two to four monomers, each a repeat unit with head and tail (as §3.7). Caps and tacticity are as
for a homopolymer, and the chain length is in units.

| Architecture | Given | Sequence |
|---|---|---|
| **Random (Bernoulli)** | the composition | each unit drawn independently |
| **Terminal model** | reactivity ratios r_ij with their source, the feed composition, the conversion | each unit drawn with a probability set by the previous unit (Mayo–Lewis); the feed is used up as the chain grows, so the composition drifts with conversion, as in a batch copolymerisation |
| **Alternating** | two monomers, or a repeating pattern (`ABAC`) | the pattern repeated |
| **Block** | the blocks in order, with their lengths (`A50-B50`, `A20-B60-A20`) | as given |
| **Gradient** | the composition at the two ends | the probability of B rises linearly along the chain |
| **Explicit** | a sequence string, or a file with one sequence per chain | as given |

**Graft copolymers** (user 2026-12-11: in this ADR) are a linear backbone of any architecture above, some of whose
units carry a side chain:

- **The grafting monomer** is given like any other, with a third attachment point `[*:3]` where the side chain
  joins: for example a methacrylate whose ester carries the link. It enters the backbone sequence like any monomer.
  Its share of the backbone sets the grafting density. **Regular** places it every m-th unit instead of drawing it.
- **The side chain** is a linear chain of its own repeat unit, or a linear copolymer of §1, of a set length. Its
  head is joined to `[*:3]` and its tail is capped. Every side chain draws its own sequence and seed.
- **Combs and brushes** are the same with a high grafting density; a brush is every backbone unit grafted.
- **Geometry:** a whole branched chain embedded at once often fails. The backbone is built as a linear chain (as
  now), and each side chain is built separately. Each side chain is placed on its `[*:3]` bond, rotated about that
  bond to the orientation that clears the atoms already placed, then joined. A short relaxation of the whole
  molecule removes the strain of the joins. A side chain that cannot be placed without overlap is reported, not
  forced.
- **Types and charges:** the side chain's units take their own homopolymer's types and charges (§2). The grafting
  unit takes them from a **branched oligomer**: a backbone trimer whose middle unit is the grafting monomer, carrying
  a three-unit side chain with its cap. RESP is fitted with the grafting unit, each side-chain unit and each end
  block constrained to zero. Antechamber types the same oligomer, which gives the types at the graft junction. That
  is one more RESP per grafting monomer and side-chain monomer pair.
- **Statistics:** the grafting density achieved, the spacing between grafts along the backbone against what the
  statistics predicts, and the side chains' lengths and compositions.

### 2. Types and charges (⚑ b)

The recommended scheme keeps every chain neutral without a correction, needs no more QM than one homopolymer per
monomer, and checks its own assumption:

- **Charges:** each monomer's charges come from its homopolymer three-unit oligomer, fitted as now (the middle unit
  constrained to zero, the first unit with its cap likewise). Every unit of monomer A carries A's middle-unit
  charges whatever its neighbours. A chain end takes the end block of the monomer that is there. Any sequence is
  then neutral.
- **Types:** for each ordered pair of monomers, antechamber types the cross-trimers A‑B‑A and B‑A‑B (typing only, no
  QM; seconds each). Atoms whose type differs from the homopolymer's at a junction take the cross-trimer's type, and
  the report lists them. Their parameters come from the usual policy (§4.3): a missing term is refused unless
  accepted as an analog.
- **The check (reported, opt-in):** RESP on the two cross-trimers of a pair, A‑B‑A and B‑A‑B, with the middle unit
  and each end block constrained to zero. Each middle unit's charges are compared atom by atom with that monomer's
  homopolymer charges. The largest difference and the change in the unit's dipole are reported, so a reader knows
  how much the junction matters. This costs two RESP fits per pair, priced before they run (§4.6).

### 3. Chains and their sequences (⚑ c)

- **Each chain draws its own sequence** from the statistics, with its own seed recorded. Each chain is then a
  distinct molecule, packed as its own species.
- **The sequences are saved** in `system/sequence.json` (monomer names, statistics, seeds, one string per chain),
  so a box can be rebuilt and analysed.
- **The statistics report** gives, over all chains and per chain:
  - the composition;
  - the dyad and triad fractions;
  - the mean run length of each monomer;
  - the blockiness (the run-number fraction).

  Each comes with what the chosen statistics predicts: Bernoulli p², 2p(1 − p) and so on, or the terminal model's
  conditional probabilities. A box of a few chains samples few sequences, so the report states the expected scatter
  of the composition for that number of units.
- **Tacticity** applies to every unit that has a backbone stereocentre, as for a homopolymer.

### 4. Window and command line

- **Polymer chain card:** a **Copolymer** switch, the monomer list (SMILES or library), the architecture with its
  settings, the chain length, the number of chains, and **Build Chains**. Then **Pack Box…** as for any species
  (Chapter 5).
- **Command line:** `molforge copolymer DIR --monomer A=SMILES --monomer B=SMILES --random 0.3 ... --chains 10`.
  Also `--blocks A50-B50`, `--alternating`, `--terminal r_AB,r_BA --feed 0.3 --conversion 0.8`, `--gradient 0.1,0.9`
  and `--sequence FILE`.
- **Console:** `mf.copolymer(...)`.

### 5. Validation and worked example (⚑ d)

- **Tests:**
  - sequence statistics against theory on long chains: Bernoulli dyads, the Mayo–Lewis instantaneous composition,
    block and pattern sequences exact;
  - an AB copolymer with no junction type changes equals the homopolymers unit by unit;
  - a junction type change is detected (an aromatic-ester pair);
  - every chain is neutral to 1e-6 e.
- **Worked example (§13.24):** poly(styrene‑*co*‑n‑butyl acrylate). Its two homopolymers' Tgs are far apart (about
  100 °C and about −50 °C), and its random copolymers' Tg is the textbook case for the Fox and
  Gordon–Taylor equations. Five systems: the two homopolymers
  and random copolymers at 25, 50 and 75 % styrene.
  - **Here:** the builds, the RESP of the two homopolymer trimers and the junction check (two cross-trimers), and
    the melt densities.
  - **On the cluster:** a Tg scan of each on three replicas, against the Fox equation from the homopolymers'
    simulated Tgs and against measured values with their sources. The export projects the SUs before anything is
    submitted.

## Alternatives

- **Per-triad charges** (RESP on each of the k³ triads, the middle unit's charges chosen by its neighbours). This is
  more faithful at junctions, but needs 8 RESP fits for two monomers (27 for three), and a unit's charge sum is no
  longer the same in every context, so chains need a neutralising shift. It stays possible later if the check of
  §2 shows junctions matter for a pair.
- **One statistical oligomer** (RESP on a single mixed oligomer): its charges depend on the sequence drawn, and it
  is not neutral per unit.
- **One sequence copied to every chain:** simpler, but a box of identical chains under-samples a statistical
  copolymer.
- **Graft in a later ADR:** recommended at first, to keep this one small; the user chose graft now (§1).
- **Side chains embedded with the backbone in one go:** fails often for long or dense side chains (§1, geometry).

## Consequences

- A copolymer melt needs one homopolymer RESP per monomer, and one branched-oligomer RESP per grafting monomer. Typing the
  cross-trimers is free. The check costs two RESP fits per pair.
- `polymer.py` gains per-monomer blocks; `_copy_blocks` maps each unit to its monomer's middle unit. Homopolymers
  are unchanged.
- 8.5 (χ) can build blends of homopolymers and copolymers from the same code.

## Questions for the user

- **⚑ a** Architectures: random, terminal model, alternating, block, gradient and explicit, with graft later
  (recommended); or graft now as well; or random, alternating and block only.
- **⚑ b** Types and charges: homopolymer unit charges, junction types from typed cross-trimers, the RESP check per
  pair opt-in (recommended); or per-triad charges; or homopolymer charges and types only, no junction check.
- **⚑ c** Chains: each chain its own sequence, saved and reported against theory (recommended); or one sequence for
  all chains.
- **⚑ d** Worked example: P(S‑*co*‑nBA), densities here and a Tg scan on the cluster (recommended); or densities
  only; or another pair you name.

## Answers (2026-12-11)

- **⚑ a** All the linear architectures (random, terminal model, alternating or pattern, block, gradient, explicit)
  **and graft copolymers now**, with combs and brushes as dense grafts (§1).
- **⚑ b** Homopolymer unit charges, junction types from typed cross-trimers, the RESP check per pair opt-in
  (recommended). Graft junctions take theirs from the branched oligomer (§1).
- **⚑ c** Each chain draws its own sequence, saved in `system/sequence.json` and reported against theory
  (recommended).
- **⚑ d** P(S‑*co*‑nBA): builds, charges and melt densities here; a Tg scan of the five systems on three replicas
  on the cluster, SUs shown before submission (recommended).

## As built (2026-12-11)

- **Code:** `core/build/sequence.py` (the statistics) and `core/build/copolymer.py` (chains, types and charges,
  packing); **Build › Copolymer…**; `molforge copolymer`. Manual §3.7 *Copolymers*.
- **Checks in the tests:**
  - The terminal model's composition matches the Mayo–Lewis equation to 7 digits.
  - Bernoulli dyads and run lengths match their predictions within the stated scatter.
  - Every chain is neutral to 1e‑16 e.
  - The junction typing finds the expected change: a vinyl carbon next to an ethylene unit is `c2`, next to
    another vinyl `ce`/`cf`.
- **Graft chains are built in pieces:** the backbone with H at the graft sites, then each side chain joined on the
  graft bond and turned in 10° steps to the angle with the fewest heavy-atom contacts under 3 Å, then the whole
  molecule relaxed (MMFF, UFF if MMFF has no types). Embedding a whole comb at once failed or tangled.
- **Graft points are never the first or last backbone unit,** so a chain end keeps its monomer's end block.
- **Analog parameters:** an acrylate ester needs a parmchk2 analog improper (`c3-o-c-os` in the trials), so a
  copolymer with an acrylate is refused unless **Allow analog parameters** is ticked, as on the Force Field page.
  The window refuses to adopt the box while any typing check fails.
- **Long chains:** when the longest chain spans more than the box at the packing density, the box is packed at
  the density at which it fits and marked as a dilute melt. Automatic dispersion then keeps the tail correction,
  because NPT compresses the box to bulk; without the mark the dilute box would have chosen no tail correction.
- **Long chains are embedded in segments** of 10 units (the last at least 3), joined like side chains:
  - **Why:** distance-geometry embedding of a whole 30-unit, 540-atom chain took 3 to 17 minutes per chain.
  - **Stereo:** each segment carries the whole chain's chiral tags. A unit's bonds are in the same order whether
    its neighbour is the next unit or a temporary hydrogen, so a tag means the same arrangement. The test checks
    every stereocentre across a junction against the 3D structure.
  - **Relaxation:** the joined chain gets 300 MMFF steps (non-bonded pairs within 9 Å above 200 atoms); LAMMPS
    minimises the packed box afterwards.
  - **Time:** about a minute per 30-unit chain here.
