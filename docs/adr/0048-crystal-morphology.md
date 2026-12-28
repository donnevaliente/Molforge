# ADR-0048: Crystal morphology (BFDH and attachment energy)

**Status:** Accepted 2026-12-17 (*Answers*, at the end). Proposed 2026-12-17. Roadmap 8.12. It builds on ADR-0035 (crystal reader, `cleave.terminations`,
whole-molecule slabs) and the force fields MolForge already types (GAFF2 with RESP, UFF, DREIDING). Nothing here is
built until the questions marked ⚑ are answered.

## Context

**What a researcher wants from it:** the shape a molecular crystal grows in (its *habit*): which faces appear, how
large each is, and the aspect ratio (needles, plates, blocks). The habit sets how a crystal filters, flows,
dissolves and packs, and which faces a polymer or solvent meets. It is the usual first step before modelling a
crystal–polymer or crystal–solvent interface: it says which faces are worth building.

**Two standard predictions, from the crystal structure alone:**

- **BFDH** (Bravais 1866; Friedel, *Bull. Soc. Fr. Minéral.* 30, 326, 1907; Donnay and Harker, *Am. Mineral.* 22,
  446, 1937). A face's growth rate is inversely proportional to its interplanar spacing d_hkl, after the space
  group's reflection conditions (a face whose reflection is systematically absent takes the spacing of its first
  allowed multiple, e.g. (002) instead of (001) in a 2₁ screw axis along c). Geometry only: no energies, so no force
  field. It is quick, and often right about which faces appear, but not about their relative sizes in crystals held
  by hydrogen bonds.
- **Attachment energy** (Hartman and Perdok, *Acta Cryst.* 8, 49, 1955; Hartman and Bennema, *J. Cryst. Growth* 49,
  145, 1980). The crystal is cut into slices of thickness d_hkl. The *slice energy* E_slice is the energy per
  molecule of one molecule with the rest of its own slice; the *attachment energy* E_att = E_latt − E_slice is the
  energy released per molecule when a new slice attaches to the face. A face's growth rate is taken proportional to
  |E_att|: faces whose strong interactions lie in the slice grow slowly and dominate the habit. It needs a force
  field, and is the method of the HABIT program (Clydesdale, Docherty and Roberts, *Comput. Phys. Commun.* 64, 311,
  1991) and of Materials Studio's Morphology module.

In both, the habit is the **Wulff construction**: each face's plane at a distance from the centre proportional to its
growth rate (1/d_hkl, or |E_att|); the crystal is the inner envelope. pymatgen's `WulffShape` (MIT, already a
dependency) builds it and gives each face's area fraction and the shape's dimensions.

**What exists that this reuses:**

- **Crystals** (ADR-0035): CIF read with symmetry, molecules perceived across the cell, `conventional` /
  `primitive`, pymatgen's space group (spglib).
- **Terminations** (`cleave.terminations`): for a molecular crystal and any (h k l), the distinct cuts that keep
  molecules whole, with the hydrogen bonds and contacts each cuts. A slice of thickness d_hkl is one layer of the
  oriented cell between two such cuts.
- **Typing and energies:** GAFF2 (RESP charges on the isolated molecule), UFF, DREIDING; LAMMPS single points with
  PPPM, including the slab correction for a 2D-periodic system.
- **The lattice check** (cellulose, ADR-0032): the force field's relaxed cell against the measured one, 2 % gate.

**What makes it hard:**

- **The slice boundary is a choice.** For a molecular crystal there are several whole-molecule cuts per d_hkl; each
  gives a different E_att. HABIT and most published work take the cut with the smallest |E_att| (the most stable
  face), and list the others.
- **Electrostatics in a slice.** E_slice is the energy of a 2D-periodic layer: Ewald/PPPM with a slab correction (Yeh
  and Berkowitz, *J. Chem. Phys.* 111, 3155, 1999), and a slab dipole only if the slice is polar.
- **The crystal must hold together in the force field.** If the force field's lattice is off by more than a few
  per cent, E_att is computed on a crystal the force field does not favour.
- **Vacuum habits.** Both methods predict growth from the vapour. Solvent changes the habit; the modified attachment
  energy (a solvent layer on each face) is a further step, not part of this one.

## Decision (proposed)

1. **Both methods, one report** (⚑ a). `molforge morphology CIF` lists the faces with d_hkl after the reflection
   conditions (BFDH), and, when a force field is chosen, E_latt, each face's E_slice and E_att for every termination,
   and the habit from each. Output: a table (face, multiplicity, d_hkl, E_att, termination, area %), the aspect
   ratio, and the shapes as OBJ for the 3D viewer and PNG.
2. **Which faces** (⚑ b): the unique face families (symmetry-equivalent faces grouped by the point group) with the
   largest d_hkl, up to the 15th family or d_hkl ≥ d_max/3, whichever is fewer. The number is a setting.
3. **Energies** (⚑ c): with the crystal's own force field, on the force field's relaxed lattice (cell and positions
   minimised at 0 K; the strain against the CIF reported, the 2 % gate warning above it). E_latt from the periodic
   bulk per molecule minus the relaxed isolated molecule; E_slice from one slice, 2D-periodic, vacuum ≥ 30 Å,
   PPPM with the slab correction, at the bulk geometry (no relaxation of the slice, as HABIT). The cut with the
   smallest |E_att| is used; the others are listed. Cut-off 12 Å for LJ (a lattice sum, so long-range tail per
   direction rather than the liquid tail).
4. **Local only.** A few single points per face on a few hundred atoms: seconds to minutes on this PC. No bundle.
5. **Validation** (⚑ d): a published attachment-energy calculation reproduced first (structure from the paper's
   CIF, faces and E_att against its table, habit against its figure), with the force-field difference stated.
6. **Not now:** solvent-modified attachment energies; surface-energy (equilibrium) Wulff shapes for inorganic
   crystals; growth on kinks and steps (kinetic Monte Carlo).

## Questions ⚑

a. Both BFDH and attachment energy, or BFDH only (no force field needed)?
b. Faces: the largest-d families up to 15 (setting), or every face up to a set Miller index?
c. The lattice the energies use: the force field's relaxed lattice (recommended), or the CIF's as read?
d. The validation case: which published attachment-energy morphology, with its paper in `articles/`?

## Answers (2026-12-17)

The user took the recommended option of each question:

a. **BFDH and attachment energy**, one report, Wulff shapes from each.
b. **The largest-d face families**, up to 15 or d ≥ d_max/3 (a setting).
c. **The force field's relaxed lattice**, strain against the CIF reported, warning above 2 %.
d. **Urea first**: a published urea attachment-energy paper, placed in `articles/` by the user, reproduced before
   any other crystal.

## Built (2026-12-17)

**BFDH** is built: `core/build/morphology.py` and `molforge morphology`. Reflection conditions come from the
crystal's own symmetry operations (spglib), equivalent faces from its Laue group, and the Wulff shape from SciPy's
half-space intersection. It does not use pymatgen's `WulffShape`, because that takes the lattice's symmetry, which
can be higher than the crystal's (for example, a −42m crystal in a 4/mmm lattice). Checked results:

- NaCl: (100) and (110) take n = 2, giving the octahedron.
- Graphite: (001) takes n = 2.
- α-Quartz: (001) takes n = 3; the habit is the prism plus two rhombohedra.
- Urea: (100) takes n = 2; the habit is {110}, {101} and {001}.


**Attachment energy** is built: `molforge morphology --attachment`. Three implementation points:

- **Supercells.** Every bulk cell and every slice is repeated until each periodic width is at least 24 Å, twice the
  pair cutoff. In urea's own cell (c = 4.69 Å), atoms sit within the cutoff of periodic images of their own bonded
  neighbours. LAMMPS excludes those pairs by atom ID, so on identical geometry the unit cell's energy came out
  5.3 kcal/mol per molecule too high, and its cell relaxation ran away (24 % strain).
- **Cell relaxation.** Positions are minimised at a fixed cell. The cell is then strained by each pressure component
  over that component's stiffness: 10 GPa at first, then the secant of the last two cycles, at most 2 % per cycle.
  This repeats until the norm of the pressure components is below 20 atm. LAMMPS's `fix box/relax` stopped with the
  positions unrelaxed (−6,000 atm once they relaxed).
- **Slices.** Each slice sits in a 3D-periodic cell 3 × (thickness + 40 Å) tall, with the Yeh–Berkowitz term
  2π M_z²/V added by hand, because LAMMPS refuses `kspace_modify slab` in a triclinic cell. On (001), (110) and
  (101) of urea, where both can run, it agrees with LAMMPS's slab correction to 0.01 kcal/mol.

**Urea with GAFF2 and RESP (HF/6-31G*):**

- The cell relaxation converges in 19 cycles: a = 5.292 Å, c = 4.667 Å. Against the CIF (5.584, 4.689 Å, neutron
  structure at 123 K) that is −5.2 % on a, so the 2 % warning fires. It agrees with the published GAFF2 minimum,
  5.321 / 4.774 Å with AM1-BCC charges, against 5.565 / 4.684 Å measured at 12 K (Anker et al., *Cryst. Growth
  Des.* 24, 143, 2024, Table 4).
- E_latt is −23.85 kcal/mol (−99.8 kJ/mol), intermolecular.
- E_att: {110} −6.58, {001} −11.08, {100} −9.67, {101} −16.86, {111} −17.24 kcal/mol.
- Habit: a {110} prism along c capped by {001}; areas 77 % and 23 %.
- The comparison with a published attachment-energy calculation waits for the paper.

**The comparison with Docherty (2026-12-22).** Docherty, Roberts, Saunders, Black & Davey, *Faraday Discuss.* 95,
11 (1993), Table 4, HABIT with Lifson's amide potential on the measured cell: {110} −4.5, {001} −5.2, {111} −5.7,
{−1−1−1} −5.7 kcal/mol (E_latt −22.6; sublimation 21.0); habit a {110} prism with {001} and {111} caps.

- **The measured-lattice option** (`--lattice measured`, the CIF's cell held fixed, positions minimised) is added for
  this check. Urea with GAFF2/RESP on the measured cell: E_latt −23.07; {110} −5.92, {001} −24.85, {111} −16.98,
  {101} −16.62, {100} −9.02, {102} −16.87 kcal/mol. The force field leaves 20,240 atm (pressure norm) in that cell.
  Habit {110} 83 %, {102} 17 %, aspect 2.18.
- **What agrees:** E_latt (−23.1 against −22.6), {110} as the slowest face and so the prism, and {110} below {001}
  below {111} on the relaxed cell.
- **What does not:** {111} is missing from both habits, and {001} depends strongly on the cell (−11.1 relaxed,
  −24.9 measured). Urea is not polar (half its molecules point each way along c, net dipole 0), so no slab-dipole
  term is involved; the difference is the force field: GAFF2/RESP against Lifson's potential. Each face's slab-dipole
  term 2πμ_n²/v is now reported for polar crystals; it is 0 for every urea face.
- **Decision (user, 2026-12-22): reproduce with Lifson's potential.** Docherty's scan does not give the potential in
  full (Table 2's exponents are cut off, no C–C row, no charges), so the source is Lifson, Hagler & Dauber, *J. Am.
  Chem. Soc.* 101, 5111 (1979). Set up for urea and run on the measured cell, matching Docherty's numbers tests
  MolForge's method itself. Waits for the paper.

**Docherty's potential reproduced (2026-12-22).** Lifson, Hagler & Dauber, *J. Am. Chem. Soc.* 101, 5111 (1979),
Table II part A, 12-6-1 amide set: A/r¹² − C/r⁶ + q_i q_j/r, A and C combined geometrically. Urea takes O (O_C:
A 275 × 10³, C 502, q −0.38), C (C_O: 3022 × 10³, 1340, +0.38), N (prim: 2271 × 10³, 1230, −0.83) and H (H_N: no
van der Waals term, +0.415), the C and H charges from the neutrality of the amide CO and NH₂ groups (footnote b).
These are Docherty's: Table 6 lists the same bulk charges, and Table 2's pair coefficients are these A and C
combined, its dispersion column in kJ despite its kcal label (O–O 2098 = 502 × 4.184; C–O 3428 = √(1340·502) ×
4.184; N–N 5141 = 1230 × 4.184).

- **Built:** `molforge morphology --intermolecular FILE.mfinter.toml` (published A/C or σ/ε and charges per element
  or type, `core/ff/intermolecular.py`; LJ with ε = C²/4A, σ = (A/C)^(1/6), `mix geometric`) and
  `--lattice as-given` (the CIF's cell and positions, nothing minimised, as HABIT).
- **Pair energies:** with the COD neutron structure, the bonds of Docherty's Table 3 come out at twice the listed
  values (a −7.23, b −5.99, c −1.36 kcal/mol against −3.64, −3.00, −0.65; attraction, repulsion and Coulomb each
  doubled, within 2–8 %, the two measured structures differing). HABIT lists each bond's energy split between its
  two molecules, so the potential and structure are Docherty's.
- **E_latt:** −22.16 kcal/mol against Docherty's −22.6 (pair cutoff 12 Å here, a ~30 Å sphere in HABIT).
- **E_att (kcal/mol), as given / Docherty:** {110} −8.88 / −4.5, {001} −10.21 / −5.2, {111} −15.66 / −5.7. The
  first two are twice Docherty's (ratios 1.97 and 1.96), as the bond energies are; {111} is 2.75 times. MolForge's
  E_att is E_latt − E_slice with E_latt and E_slice the half-sums of pair energies, so E_att is the full energy of
  one molecule with the half crystal it attaches to (Hartman and Bennema). Docherty's {110} and {001} values fit
  half of that. Their {111} slice boundaries were adjusted per site to maximise E_slice (their Fig. 5), whereas
  MolForge cuts between whole molecules by their centres and finds one cut for {111}.
- **Habit:** {110} prism 64 %, {001} 29 %, small {101} and {100}; Docherty's {110} prism with {001} and {111} caps.
  The ranking {110} < {001} < {111} is Docherty's; {111} is too slow-growing here to appear.
- **Decision (user, 2026-12-22): MolForge keeps the textbook definition** (Hartman and Bennema: E_att is the full
  energy of a molecule with the half crystal it attaches to, E_latt = E_slice + E_att with both E_latt and E_slice
  half-sums). The factor of 2 against Docherty's {110} and {001} is recorded as a convention difference with HABIT's
  published numbers, not corrected; no HABIT-style option is added. Growth rates ∝ |E_att| are unchanged by a
  common factor, so the habit is not affected by it. The urea validation is closed: potential and structure
  reproduced (E_latt, bond energies), face ranking reproduced, {111} absent (slice definition).
