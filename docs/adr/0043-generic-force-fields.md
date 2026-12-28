# ADR-0043: Generic force fields: UFF and Dreiding

**Status:** Accepted 2026-12-12 (*Answers*, at the end). Proposed 2026-12-12. Roadmap 8.7 (`docs/roadmap.md`): Dreiding and UFF, with published and sourced
parameters, for elements GAFF2 lacks.

## Context

**What a researcher wants from it:** a force field for a molecule GAFF2 cannot type: silicon (siloxanes, silane
coupling agents, POSS), boron (boronic esters, among the Phase 3b vitrimer chemistries), phosphorus beyond GAFF2's
few types, metals in organometallics and MOF linkers. Today MolForge refuses these molecules. The other route, a
fine-tuned MACE potential (Phase 4 order, "Si/B via MACE"), is far more accurate but costs QM data and runs 100–1000
times slower than a classical force field.

**What the two force fields are:**

| | UFF (Rappé et al., *J. Am. Chem. Soc.* 114, 10024, 1992) | Dreiding (Mayo, Olafson, Goddard, *J. Phys. Chem.* 94, 8897, 1990) |
|---|---|---|
| Elements | the whole periodic table (126 types) | main-group elements of rows 1–5 (H, B, C, N, O, F, Al, Si, P, S, Cl, Ga–Br, In–I) and a few ions (Na, Ca, Fe, Zn); to be checked against the paper's Table 1 |
| Parameters | generated from per-element rules (radii, electronegativities, hybridisation) | per type, a few general rules (one bond k, one angle k, torsions by hybridisation) |
| Charges | none of its own (the paper uses QEq) | Gasteiger in the paper; QEq common |
| Hydrogen bonds | none | an explicit 12-10 or Morse H-bond term (LAMMPS `hbond/dreiding`) |
| LJ mixing | geometric for σ and ε | geometric (its X6 option aside) |
| Known quality (literature, to be measured here) | geometries fair; energetics and liquid densities weak for organics | organic liquid and polymer densities often within a few % |

Neither is accurate enough to replace GAFF2 where GAFF2 works. Both are standard for a first look at a system
nothing else covers, and both appear widely in the polymer and MOF literature.

**What MolForge has to build on:**
- **RDKit** (BSD-3, already a dependency) types UFF and returns every term's parameters
  (`GetUFFBondStretchParams`, `GetUFFAngleBendParams`, `GetUFFTorsionParams`, `GetUFFInversionParams`,
  `GetUFFVdWParams`), from Rappé 1992 as RDKit implements it (its version recorded). Writing them as LAMMPS styles is the only
  new code: bond `harmonic`, angle `fourier` / `cosine/periodic` (by the centre's geometry), dihedral `harmonic` /
  `charmm`, improper `fourier` (UFF's inversion).
- **Dreiding** has no permissive typer in MolForge's dependencies. `lammps-interface` (Boyd et al., MIT) types
  Dreiding for periodic frameworks; its rules could be followed, but its typing is built for MOFs. MolForge's PCFF
  typing (decision of 2026-11-24: own SMARTS rules from the published type descriptions) is the model: own
  rules from the paper's Table 1, tested against the paper's examples.
- **LAMMPS**: this PC's build (29 Aug 2024) has `hbond/dreiding/lj` and `/morse`, angle `fourier` and
  `cosine/periodic`, improper `umbrella` and `fourier`. The cluster builds must be checked with the probe script
  (EXTRA-MOLECULE and MOLECULE packages).
- **Charges**: RESP (HF/6-31G\*, ORCA) covers H–Kr, so Si, B, P and S are fine; transition metals need another basis
  and are not covered. LAMMPS `fix qeq/point` gives QEq charges for any element with published χ and J (Rappé &
  Goddard 1991).

## Decisions to make

**⚑ a. Which first.**
- *Recommended:* **UFF first**, from RDKit's typing and parameters: every element, no typing rules to write, and a
  check that MolForge's LAMMPS energies equal RDKit's for the same geometry (term by term, to 10⁻⁴ kcal/mol). Then
  **Dreiding** with its own typing rules from the paper, checked against the paper's examples and against
  `lammps-interface` on the same molecules.
- Alternatives: Dreiding first (better densities for organic polymers, but typing to write); both at once.

**⚑ b. Charges.**
- *Recommended:* **RESP by default** where HF/6-31G\* covers every element (H–Kr), as for GAFF2, so a UFF or Dreiding
  molecule mixes with GAFF2 molecules on the same footing. **QEq** (`fix qeq/point`, Rappé–Goddard parameters, sourced)
  as an option, and the only route for elements past Kr; labelled as such. **Gasteiger** only where MolForge already
  allows it for GAFF2 (quick tests).
- Alternative: QEq by default (what UFF's paper did; no QM, but charges that respond to geometry only at set-up and
  are often too large for organics).

**⚑ c. Mixing with GAFF2 molecules in one box.**
- *Recommended:* **allowed, whole molecules only**: each molecule is typed in one force field (a silane coupling agent
  in UFF, the epoxy resin around it in GAFF2). Cross-interactions use the box's GAFF2 rule (Lorentz–Berthelot), with
  the difference from UFF's own geometric rule reported for the cross pairs, and the run labelled *mixed force
  fields*. A molecule with one Si among GAFF2 atoms is typed wholly in UFF, never split.
- Alternatives: one force field per box (simplest, but rules out the main use, a Si or B unit in an organic matrix);
  splitting a molecule by atom (refused: there are no consistent bonded terms across the seam).

**⚑ d. Variants.**
- *Recommended:* UFF as published (RDKit's set) now; **UFF4MOF** (Addicoat et al., *J. Chem. Theory Comput.* 9, 5590,
  2013; Coupry et al., *J. Chem. Theory Comput.* 12, 5215, 2016) later, when a MOF project needs it; Dreiding with the
  12-10 H-bond term off by default and as an option (the published densities and most later work leave it off;
  it needs `hbond/dreiding` on the cluster).

**⚑ e. Validation and the worked example.**
- *Recommended:* local runs, no SUs. **Liquid densities and heats of vaporisation** with sourced experimental values,
  through the existing liquid-validation module (ADR-0031), for:
  - Si: tetramethylsilane, hexamethyldisiloxane (HMDSO), octamethylcyclotetrasiloxane (D4);
  - B: trimethyl borate;
  - controls GAFF2 also covers: benzene, ethanol, so the size of each force field's error is clear beside GAFF2's.
  
  Then one polymer, **PDMS** (density at 298 K against the measured 0.965–0.97 g/cm³), in UFF and Dreiding. I would
  collect the reference values with sources for you to check, as for ethanol.
- Alternatives: you name the systems (a lab compound, a boronic-ester vitrimer unit).

## What the result reports

- Each molecule's force field, its parameter source (paper, table, RDKit version) and its charge method, in the
  parameter file header and the run record, as GAFF2's are.
- For UFF: the energy check against RDKit for each molecule type (passes or refuses).
- For Dreiding: the typing of every atom with the rule that gave it; an atom no rule types is refused, never guessed.
- Mixed boxes: the label, and the cross-pair LJ under both rules.

## What it does not do

- No fitting of new UFF or Dreiding parameters (the Fit Term feature stays GAFF2-only).
- No reactive chemistry with these force fields (bond/react templates stay GAFF2/PCFF).
- No metals' charges by RESP (basis set), and no polarisation.

## Answers (2026-12-12)

All four as recommended:
- **a.** UFF first, from RDKit's typing and parameters with the term-by-term energy check; then Dreiding with
  MolForge's own typing rules from the paper.
- **b.** RESP by default where HF/6-31G\* covers every element; QEq (`fix qeq/point`) as a labelled option and the
  route past Kr; Gasteiger only where MolForge allows it for GAFF2.
- **c.** Mixed boxes allowed, whole molecules only, Lorentz–Berthelot cross pairs with UFF's geometric rule reported,
  labelled *mixed force fields*.
- **d/e.** UFF as published now, UFF4MOF later; Dreiding's H-bond term off by default. Validation here, no SUs:
  tetramethylsilane, HMDSO, D4, trimethyl borate, with benzene and ethanol as GAFF2 controls, then PDMS at 298 K;
  I collect the sourced reference values for you to check.

**Follow-up (2026-12-12), 1-4 pairs in a mixed box.** LAMMPS's `special_bonds` is one setting per box, and
`bond_style special` refuses PPPM (ADR-0030 §1). A pure UFF box counts 1-4 pairs in full, as UFF defines them. A box
that mixes UFF and GAFF2 molecules uses GAFF2's scaling (LJ 0.5, Coulomb 5/6) for every molecule. The run is labelled,
and the check reports the size of the change: the UFF molecule's pure-liquid density and conformer energies under
both scalings, side by side.

## As built (2026-12-13, UFF, Dreiding and QEq)

- **UFF plugin** (`core/ff/plugins/uff.py`, commit 3638d2a): RDKit's labels and parameters, the LAMMPS forms in the
  module text, hybrid bonded styles where a kind needs two. `energy_check` holds MolForge's LAMMPS energy to RDKit's
  UFF energy: 13 molecules at the built geometry and 33 distorted, worst difference 6 × 10⁻⁴ kcal/mol.
- **Mixed UFF + GAFF2 boxes** (c and the follow-up): a documented `Combination` with GAFF2 as the main force field.
  Cross pairs mix by the box's arithmetic rule. Pairs of two UFF types keep UFF's geometric rule through explicit
  `pair_coeff i j` lines (`Combination.own_mixing`, `lammps_params.own_mixing_lines`); a test shows the UFF molecules'
  van der Waals energy is then the geometric one to 10⁻⁶ kcal/mol. The parameter file's header carries the
  combination, the cross rule and the label. Preview charges on one side only are refused.
- **The 1-4 measurement:** `molforge uff-scaling-check` (conformer energies under both scalings). Trimethyl borate
  (RESP): its two minima move against each other by 0.61 kcal/mol, about RT, the lowest unchanged; tetramethylsilane
  does not move. The pure-liquid density under GAFF2's scaling follows the validation runs.
- **Polymers:** `molforge polymer --forcefield uff` types the 3-mer with UFF, charges it, types the chain with UFF
  directly and refuses it if its types differ from the 3-mer's (PDMS, the validation's polymer).
- **References for liquids outside the benchmark:** `system/references.json` key `liquid`, with a ΔHvap at its own
  temperature when the measurement is not at the run's (HMDSO 315 K, trimethyl borate 319 K); the report says the
  comparison is then approximate.
- **A GPU failure seen once:** trimethyl borate's build run stopped in the minimisation with "Neighbor list problem on
  the GPU"; the same input runs on the CPU. The validation runs use the CPU; the cause is not yet known.
- **Dreiding plugin** (`core/ff/plugins/dreiding.py`): every number from Mayo, Olafson, Goddard 1990 (Tables I-IV,
  eq 4-29); typing rules MolForge's own from the paper's description of its labels (resonance: aromatic atoms, the
  amide N and C, and footnote 8's N or O on an aromatic ring). Forms are the paper's **tested standard** (its Tables
  VIII-XI): harmonic bonds (700 n), **harmonic θ** angles (100) — section D introduces the cosine-harmonic angle,
  but every result the paper reports uses harmonic θ — torsions eq 13-23 shared about each bond, inversions eq 28c
  (`improper_style umbrella`, 40/3 on each of the three axes), LJ from Table II with D0 geometric and R0 arithmetic
  (= Lorentz-Berthelot, so a Dreiding + GAFF2 box needs no own-mixing lines), 1-4 pairs in full.
- **Hydrogens on N, O, F are H___HB** (Table II, D0 0.0001), whether or not the hydrogen-bond term is on. Found by
  the barrier check: with H_ on those hydrogens CH3-NH2 came out 2.97 against the paper's 2.085 kcal/mol and CH3-OH
  2.68 against 2.117; with H___HB, 2.11 and 2.117. The hydrogen-bond term itself (eq 38) is off by default (d) and
  not offered yet.
- **Checks.** `energy_check`: the LAMMPS terms against the paper's formulas written out separately in NumPy, 14
  molecules at the built geometry and distorted, worst difference 0.001 kcal/mol (the umbrella term needs the paper's
  convention that Ψ counts from the direction away from the bisector of the other two bonds). `barrier_scan`:
  relaxed dihedral scans in LAMMPS against the paper's own Table XI (its DREIDING column): 32 of 35 within 0.07
  kcal/mol (butane's anti to eclipsed barrier 3.823 against 3.822). Outside: CH3-PH2 2.60 against 1.957 (only a
  nine-fold share of the C-P barrier would give the paper's value; the paper's rule gives six-fold, which reproduces
  CH3-NH2), (CH3)2N-CHO 19.99 against 21.04, CH3-SeCH3 2.75 against 2.60, CH3-SeH 2.07 against 2.18.
- **Scan notes for anyone repeating it:** LAMMPS's `fix restrain dihedral` (29Aug2024) holds the dihedral 180° from
  the angle it is given, as the dihedral styles measure it; each point starts from the first geometry with one side
  turned rigidly (plus a 0.01 Å nudge), and relaxes under a soft then a stiff restraint.
- **Polymers:** `molforge polymer --forcefield dreiding`, as for UFF.
- **QEq** (`core/ff/qeq.py`, user decision 2026-12-13: the published method with fixed charges, the paper's 16
  elements). Not `fix qeq/point` as first planned: that fix uses bare 1/R between bonded atoms, which the paper says
  is not valid, and no LAMMPS QEq fix has the paper's ns Slater shielding or charge-dependent hydrogen. MolForge
  solves eqs 7–13 and 20–21 itself, once, on the build geometry. J_AB is the exact Coulomb integral of two ns Slater
  densities, done in reciprocal space (the densities' Fourier transforms are analytic); it matches the analytic 1s–1s
  form to 1e-9 hartree and 14.4/R at long range.
- **λ = ½.** The paper fitted λ = 0.4913 (Table II's Q_QEq column, Table I's ζ column) and rounded it to ½ (eq 17').
  Its Tables III and IV come out only with ½ (with 0.4913 the hydrogens are 0.005–0.015 e low); hydrogen's
  ζ°_H = 1.0698 is the ½ value too. MolForge uses ½ and reproduces both Table II columns to 0.001 e.
- **Checks (tests/test_qeq.py):** Table II, 20 alkali halides, both columns, 0.001 e. Table III, H in HF, H2O, NH3,
  CH4, 0.002 e. Table IV, 14 molecules on MMFF geometries, 0.015 e (CO2 at its experimental 1.16 Å; MMFF's gives
  −0.40 against −0.45).
- **Not reproduced, pinned as known gaps.** SiH4: Table I's Si (χ 4.168 eV, below H's 4.528) gives H −0.05 e; the
  paper reports +0.13. Molecules with Si get a warning in their charge note. LiH: no self-consistent solution inside
  −1 < Q_H < 1 near the paper's −0.767 (the denominator J_Li + J_HH − 2J_LiH nearly vanishes there, the regime the
  paper calls unphysical); eq 13 holds H at −1.
- **Range limits (eq 5).** The paper gives Li, C and O and "etc."; MolForge applies its stated reason, between filling
  and emptying the valence s/p shell (H ±1, eq 5').
- **Offered by UFF and DREIDING only** (`charges.GENERIC_METHODS`); polymers take QEq on the 3-mer and shift each
  block to zero, as for Gasteiger.

## Validation: liquids (2026-12-13 to 12-16)

`liquid_validation` at 298.15 K, three replicas each (on the cluster, 16 cores; tetramethylsilane
and benzene here). Charges RESP HF/6-31G*, UFF as published (geometric mixing, 1-4 pairs in full), ΔHvap from the
liquid's energy and a gas phase of one molecule cut from each replica's box (`molforge property gas`). ± is the
standard error between replicas. References are in each project's `system/references.json`, sourced there.

| Liquid | Density, g/cm³ (measured) | Error | ΔHvap, kJ/mol (measured) | Error |
|---|---|---|---|---|
| tetramethylsilane | 0.817 ± 0.003 (0.641) | +28 % | 57.7 ± 0.5 (26.0) | +122 % |
| trimethyl borate | 0.953 ± 0.000 (0.915) | +4 % | 60.1 ± 0.1 (34.2 at 319 K) | +76 % |
| HMDSO | 0.997 ± 0.001 (0.760) | +31 % | 97.1 ± 0.3 (36.9 at 315 K) | +163 % |
| D4 | 1.202 ± 0.003 (0.956) | +26 % | 148.6 ± 1.6 (57.0) | +161 % |
| benzene | 0.964 ± 0.001 (0.874) | +10 % | 55.1 ± 0.1 (33.8) | +63 % |
| ethanol | 0.742 ± 0.000 (0.785) | −5 % | 34.6 ± 0.0 (42.5) | −18 % |
| benzene, GAFF2 (control) | 0.888 ± 0.002 (0.874) | +2 % | 34.7 ± 0.1 (33.8) | +2.5 % |

- **UFF overbinds every nonpolar or Si/B liquid**, worst for the siloxanes. ΔHvap comes out 1.6–2.6 times the
  measured value.
- **Ethanol is underbound.** UFF has no hydrogen-bond term, and with RESP charges the network is too weak.
- **GAFF2 benzene, analysed the same way, is within 2.5 %.** So the ΔHvap analysis is sound and the error is UFF's.
- **The two references not at 298 K** move ΔHvap by about 1–2 kJ/mol, small next to these errors.
- **Not separated here: how much comes from UFF's van der Waals terms and how much from RESP charges on Si/B.**
  QEq charges, or Dreiding on the same liquids, would separate them.
- **The runs needed a protocol fix.** Liquids packed at 0.5 g/cm³ shrink fast (D4 from 0.74 to 0.91 g/cm³ in 15 ps).
  PPPM's stencil is sized when each run starts, so the settle stage now runs every density block in pieces of at
  most 10 ps (commits 4970c2a, 21f7563).
- **PDMS (2026-12-16 to 18, here on 3 threads each, about 20 h per replica).** A trimethylsilyl-ended 20-mer
  (about 1,570 g/mol), three separately packed boxes per force field, `liquid_validation` at 298.15 K, RESP charges:

  | Force field | Replicas, g/cm³ | Mean ± SE | Error vs 0.943 ± 0.008 |
  |---|---|---|---|
  | UFF | 1.0702, 1.0923, 1.1162 | 1.093 ± 0.013 | +16 % |
  | DREIDING | 1.0712, 1.0840, 1.0752 | 1.077 ± 0.004 | +14 % |

  The reference interpolates Gelest's DMS-T11 (1,250 g/mol, 0.935) and DMS-T12 (2,000 g/mol, 0.95) in 1/M. Both
  force fields overbind the siloxane polymer much as UFF overbinds the siloxane liquids (HMDSO +31 %, D4 +26 %),
  so DREIDING's different van der Waals terms do not rescue it; the shared RESP charges on Si–O may be part of
  the cause (not separated). The UFF replicas spread more (0.046 g/cm³ between them) than DREIDING's (0.013).
- **Conclusion, in the manual (§4, UFF):** UFF in MolForge puts a Si or B molecule into a box with sensible
  structure. It is not for densities or cohesive energies, and GAFF2 is used wherever it covers the molecule.
