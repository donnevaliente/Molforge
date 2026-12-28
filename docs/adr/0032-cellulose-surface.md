# ADR-0032: A cellulose Iβ surface for interfaces

**Status:** Accepted 2026-12-03: the user took the recommended option of each question (*Answers*, at the end).
Proposed 2026-12-03. The scope is ADR-0030 ⚑ e (user, 2026-11-30): "The next fibre is a cellulose Iβ
surface (natural fibres), before carbon." The work of adhesion and the IFSS protocols (ADR-0030) are reused
unchanged; this record is about the surface, its force field, and the validation that admits it.

## Context

**What exists:**

- **Interfaces** (ADR-0030):
  - `build/interface.py` packs a layer between a periodic slab's top face and its image's bottom face. Bonds may
    cross the slab's a and b edges, as the IFF silica's do; a bond across c is refused.
  - A network is cured in place against the slab. Then come `adhesion` (the labelled interaction energy) and
    `interfacial_shear` (spring-driven sliding at a held normal stress; k = 100 kcal/mol/Å² since 2026-12-03).
- **The force-field rule of ADR-0030:**
  - one `special_bonds` setting holds for the whole box;
  - `bond_style special` is refused with k-space, so the slab's force field must share GAFF2's 1-4 scaling
    (0.5 LJ, 5/6 Coulomb);
  - for silica that is IFF's AMBER version, accepted only after the immersion check.
- **CIF import** (`io/importers.py`, ASE): a symmetry-expanded unit cell, with bonds perceived across the cell.
- **GAFF2 typing and charges** (antechamber; RESP, AM1-BCC or Gasteiger) of finite molecules.

**What is missing:**

- **No cellulose:**
  - no carbohydrate force field, and no polymer crystal builder;
  - no way to type or charge a chain that is bonded to its own periodic image.
  - Antechamber types finite molecules only.

**The crystal (to be read from the paper before building):**

- **Source:** Nishiyama, Langan and Chanzy, *J. Am. Chem. Soc.* 2002, 124, 9074, from synchrotron X-ray and neutron
  fibre diffraction of tunicin.
- **Cell:** monoclinic P2₁, two chains per cell, a = 7.784 Å, b = 8.201 Å, c = 10.380 Å (the chain axis, two
  glucose units), γ = 96.5°.
- **Density:** four glucose residues (C₆H₁₀O₅, 162.14 g/mol) in 658.4 Å³ give 1.636 g/cm³.
- **Hydrogen atoms:** the neutron data place the hydroxyl hydrogens in two partly occupied hydrogen-bond
  arrangements. A model has to choose one.
- **Temperature:** the cell contracts only along a, by 0.9 %, on cooling to 100 K (Nishiyama et al., later
  synchrotron work), so a room-temperature comparison is with the room-temperature cell.

**Three cautions:**

1. **General force fields do not reliably keep the Iβ lattice.** A US Forest Service comparison of reactive and
   non-reactive force fields, GLYCAM among them, found none that predicts the Iβ lattice parameters and
   thermo-mechanical properties accurately. Long runs drift in chain conformation and cell shape. A cellulose
   surface therefore has to pass a bulk-crystal check before it is used, as the silica passed the immersion check.
2. **Carbohydrate force fields scale 1-4 pairs differently:**
   - GLYCAM06 uses no 1-4 scaling (SCEE = SCNB = 1.0);
   - CHARMM36's carbohydrates include 1-4 pairs in full, with their own switched non-bonded scheme.
   - Neither can share a box with GAFF2 under one `special_bonds`. This is the same problem as IFF's CHARMM silica
     in ADR-0030, which `bond_style special` cannot solve with k-space.
3. **Real natural fibres are not a perfect crystal.** They carry amorphous cellulose, hemicellulose, lignin and
   adsorbed water. The model surface is one crystal face of dry Iβ. It is labelled so, as the silica is labelled
   "Q3, 4.7 SiOH/nm², 0 % ionised".

## Decision (proposed)

### 1. The force field: GAFF2 for cellulose, admitted by a lattice check (⚑ a)

**The route (recommended):**

- **Types and charges from an oligomer.** Cellotetraose (four glucose units, capped ends) is typed by antechamber.
  Its charges are fitted by RESP on the lowest-energy conformer, which is the project's default for networks, run
  locally or as a QM bundle (ADR-0019).
- **The middle residues set the repeating unit.** The two middle residues' types and charges are copied onto every
  residue of the crystal. Each residue is made exactly neutral by spreading the small remainder over its atoms (the
  offset is reported), as the cure templates do.
- **The terms crossing a residue boundary** come from the oligomer's own GAFF2 typing: the glycosidic C1–O4–C4'
  bond, angles and torsions. These are GAFF2 terms, assigned by parmchk2 if missing, with their penalty shown.
  - Nothing is fitted or invented.
  - A term with a penalty above 50 is listed, as for every GAFF2 system.
- **The same 1-4 scaling as the network.** One `special_bonds amber`, so the box stays consistent.

**Accepted only after the lattice check (§3).** If GAFF2 fails it, the surface is not offered, and the record
returns to the user with the numbers.

**Not proposed:**

- **GLYCAM06 or CHARMM36:** caution 2. Either would need per-dihedral 1-4 weights (LAMMPS's `dihedral_style
  charmm` with `lj/charmm/coul/long`). That changes the network's non-bonded scheme from GAFF2's plain cutoff to a
  switched one, and would need its own check that GAFF2's liquids are unchanged.

### 2. The structure: the user's CIF, built into a periodic slab (⚑ b)

- **Input:**
  - the user gives the paper's CIF; MolForge ships no coordinates;
  - hydroxyl hydrogens: arrangement A by default (⚑ b).
  - Missing hydrogens are refused with the reason, not added by guesswork.
- **Infinite chains:** the cell is replicated, and each chain is bonded to its own image along c. The chains have no
  ends, so the slab has no reducing ends.
  - The lateral size is a whole number of cells.
  - The slab's c-axis (the chain axis) lies in the surface plane.
- **The face (⚑ c):** a new slab orientation puts the chosen crystal plane normal to z:
  - **(1-10) or (110):** the hydroxyl-rich faces of a microfibril;
  - **(100):** the flat ring face, hydrophobic, with inter-sheet spacing a·sinγ/2 ≈ 3.9 Å.
  - The cut is between hydrogen-bonded sheets, so no covalent bond is cut.
  - The slab thickness is a whole number of layers (default ≥ 3 nm, as the silica's).
- **Sliding direction:** the IFSS runs along the chain axis by default, or across it as a setting. The spring and
  rates are ADR-0030's.

### 3. The lattice check (the gate)

- **Bulk Iβ:** 4 × 4 × 4 cells (about 5,400 atoms) at 298 K, anisotropic NPT with the cell's angles free
  (`tri`), 0.5 ns of equilibration, then 2 ns averaged.
- **Compared with the paper's cell:** a, b, c, γ and the density, mean ± block SE.
- **Acceptance (⚑ d), recommended:**
  - each cell length within 2 %;
  - γ within 2°;
  - density within 2 % (1.60–1.67 g/cm³);
  - no chain leaves its sheet. The check measures this as each chain's rotation about its axis and its
    hydroxymethyl conformation, reported against the crystal's.
- **Then the surface:** a 1 ns NVT run of the slab in vacuum along z. The surface energy is reported, and so is any
  chain that peels.
- **The check is a script and a test** (`scripts/cellulose_lattice_check.py`), as the silica's immersion check is.
  Its results go in this record.

### 4. The worked example (⚑ e)

- **The system:** §13.16's epoxy (EGDGE–HMDA) cured against cellulose Iβ's chosen face.
- **What it reports:** the work of adhesion, and the IFSS at 10 m/s with k = 100.
- **Replicas:** three networks, cured against the same surface, as the silica example now does.
- **The comparison:** shown beside the silica result, with each surface's labels. The two numbers come from the
  same protocol, but the surfaces are different models.

## Alternatives

- **A cellulose force field with GAFF2 networks via per-dihedral 1-4 weights:** see §1, *not proposed*. Kept as the
  fallback if GAFF2 fails the lattice check, under its own ADR.
- **cellulose-builder** (Gomes and Skaf, *J. Comput. Chem.* 2012) generates Iβ coordinates. It is freely available,
  but its source states no licence, it is written in Bash, and it needs Octave. It is not linked or shipped.
- **CelluloseBuilder.jl** (MIT) is a separate Julia reimplementation. A Julia dependency is not proposed. Its output
  could be imported as a PDB.
- **Finite chains with reducing ends:** closer to short fibrils, but every end is a defect at the interface. Not
  proposed.
- **Epoxide reacting with cellulose hydroxyls during the cure:** etherification needs catalysts or heat, and is not
  among the network's mechanisms. The surface is inert in the cure, and this is labelled. A reactive surface would
  be a new mechanism, under its own decision.

## Consequences

- **New code:**
  - **typing periodic chains:** an oligomer typed and charged, its middle residues mapped onto a periodic chain;
  - **the slab:** cutting a crystal along a chosen plane into a slab with periodic bonds in a and b;
  - **the check:** the lattice check.
- **No new force-field parameters:** GAFF2's own, with their penalties listed.
- **The cost:** the RESP fit of cellotetraose (as a QM bundle if it is too large to run here), the 2.5 ns lattice
  check, and the example's three cures and slides, about as much as the silica example.

## Questions for the user (answered below)

- **⚑ a. Force field:**
  - (1) GAFF2 from a RESP-charged cellotetraose, admitted by the lattice check (recommended);
  - (2) GLYCAM06 with per-dihedral 1-4 weights and a switched non-bonded scheme for the whole box;
  - (3) something your group uses for cellulose.
- **⚑ b. Structure source:**
  - (1) you supply the CIF of Nishiyama et al. 2002, with arrangement A of the hydroxyl hydrogens by default
    (recommended);
  - (2) both arrangements as a setting;
  - (3) another structure file you have.
- **⚑ c. The face:**
  - (1) (110) by default, with (1-10) and (100) available (recommended);
  - (2) (100) by default;
  - (3) only one face.
  - In each case the slide is along the chain axis by default.
- **⚑ d. Lattice acceptance:**
  - (1) cell lengths and density within 2 %, γ within 2° (recommended);
  - (2) tighter (1 %);
  - (3) report only, with no gate.
- **⚑ e. The worked example:** the §13.16 epoxy on the default face, with work of adhesion and IFSS (three
  networks), shown beside silica?

## Answers (user, 2026-12-03)

"Take the recommended options":

- **a.** GAFF2 from a RESP-charged cellotetraose, its middle residues mapped onto periodic chains, admitted only by
  the lattice check.
- **b.** The user supplies the CIF of Nishiyama et al. 2002; hydroxyl arrangement A by default.
- **c.** (110) by default, (1-10) and (100) available; the slide along the chain axis by default.
- **d.** Cell lengths and density within 2 %, γ within 2°.
- **e.** The worked example as proposed: the §13.16 epoxy on (110), work of adhesion and IFSS on three networks,
  beside silica.

## As built (2026-12-03)

- **`build/chain_crystal.py`:**
  - `read_crystal`: the CIF's sites expanded by its space group (ASE).
    - The partly occupied sites need `keep`, which matches the disorder group, or the label suffix when the file has
      no groups. Without it the reader stops and lists the sites.
    - Bonds are perceived across the cell. An atom with an incomplete valence is refused: hydrogens are not added.
  - `chains_along_c`: every molecule must close on its own image along c only, and c must be perpendicular to a
    and b.
  - `chain_slab`:
    - **The axes:** x is the chain axis (`n_c` periods, the chains bonded across x); y is the shortest lattice vector
      in the face (`n_lateral` periods); z is the normal (`layers` layers of whole chains, axes within 0.3 Å counted
      as one layer).
    - **The cell:** orthorhombic, with 30 Å of vacuum.
    - Tested on a polyethylene-like cell built in the test.
- **`build/cellulose.py`:**
  - **Naming:** `name_residues` finds each pyranose ring and names its 21 atoms, plus the end caps HO4, O1 and HO1.
    H61 and H62 are told apart by their handedness.
  - **The oligomer:** `cut_oligomer` takes four consecutive residues at the crystal's geometry. The caps sit where
    the next residue's atoms were.
  - **The residue table:** `parametrize_oligomer` and `residue_table` fit RESP with three groups constrained to zero
    (the fourth is then zero too). They require the middle residues' types to agree, average their charges, and
    shift them to zero, reporting the shift.
  - **Applying it:** `parametrize_crystal` applies the table by name, then GAFF2's terms with the oligomer's
    parmchk2 result. `surface_labels` adds the `_cel` suffix.
  - **Preparing:** `prepare` and `save_prepared` write the JSON: the CIF's path and sha256, the arrangement, the
    table and the parmchk2 text.
  - **The lattice check:** `lattice_check` runs the bulk crystal through LAMMPS (`cella`–`cellgamma` and the
    density, averaged every 1 ps, block SE). It writes its verdict into the JSON. Besides the cell, it reports each
    chain's displacement from its site after the box's affine change, its rotation about its axis (the C3→O5
    direction, mod 180°), and the share of ω rotamers kept.
- **`ff/plugins/cellulose.py`** (`gaff2_cellulose`, combined with `gaff2`):
  - `load_model(prepared JSON, reps = (chain periods, lateral periods, layers))` refuses a file without a passing
    lattice check;
  - the surface record carries the label "cellulose Iβ (face), dry crystal, infinite chains, hydroxyl arrangement
    X".
- **Checked on an RDKit cellotetraose:**
  - β-D-glucose units were joined with `molzip`, and the configuration at C1–C5 matches β-D-glucose in every
    residue.
  - GAFF2 types the ring carbons `c6`, C6 `c3`, O4 and O5 `os`; the two middle residues agree.
  - No analog terms are needed. Only equivalent-type substitutions (penalty 0) are used, labelled as usual.
- **The charges (2026-12-05):** the QM bundle ran on the cluster (64 cores, 53 min: two HF/6-31G* optimisations
  of 12 and 29 cycles; the second minimum 5.5 kcal/mol above the first).
  - **A fit to the lowest minimum alone** left the two identical middle residues' buried ring atoms up to 0.34 e
    apart (C3 +0.44 / +0.11, C5 +0.01 / +0.34, O5 −0.22 / −0.48, C1 −0.22 / −0.05); averaging them hid the scatter.
  - **Amended (user, 2026-12-05): the fit holds the two middle residues equal atom by atom** (`resp.tie_atoms`,
    21 pairs, in both stages) **over both HF minima with equal weights** (Boltzmann weights would give the second
    minimum 10⁻⁴; no mirror images: the mirror of a D-sugar is the other enantiomer). Residue 3's zero-sum
    constraint is left out, since the ties imply it (keeping it makes resp's system singular). Standard RESP
    practice (Cieplak, Cornell, Bayly and Kollman, J. Comput. Chem. 1995, 16, 1357).
  - **Result:** the middle residues agree exactly; ESP RRMS 0.173 (the single-minimum fit: 0.120); C1 −0.252, H1
    +0.245, O5 −0.282, the hydroxyl oxygens −0.61 to −0.68, their hydrogens +0.42 to +0.44.
- **The lattice check (2026-12-05): failed.** 4 × 4 × 4 cells, 5,376 atoms, 0.5 + 2 ns at 298.15 K, the amended
  charges; 6 h 43 min here (10 OpenMP threads). Its first run stopped at once (PPPM set before the triclinic box
  was read), and the second ran on one core (no accelerator suffix); both fixed, with tests.

  | | a (Å) | b (Å) | c (Å) | γ | density (g/cm³) |
  |---|---|---|---|---|---|
  | crystal (the user's CIF) | 7.784 | 8.201 | 10.380 | 96.55° | 1.636 |
  | GAFF2, 2 ns mean | 7.723 | 8.228 | 10.646 | 96.12° | 1.6012 |
  | deviation | −0.78 % | +0.33 % | **+2.56 %** | −0.43° | **−2.13 %** |

  - **No chain left its sheet;** the chains rotated by at most 8.2° (mean 1.4°) and moved 0.16 Å at most along
    their axes.
  - **c is the chain axis**, and it lengthened within the first picosecond of NPT (10.38 to 10.62 Å) and then
    stayed: the chain's own geometry under GAFF2, not drift. The density follows from it.
  - **Where (the crystal against the run's last frame):** the glycosidic C1–O4–C4 angle opened from 115.6° to
    118.2° ± 2.7° (GAFF2's θ₀ for `c6-os-c6` is 113.3°), the ether C–O bonds from 1.429 to 1.441 Å, and the
    O4···O4 step along the chain from 5.459 to 5.604 Å (+2.7 %).
  - **Diagnostic runs, 20 ps each (not candidates):** with the 1–4 Lennard-Jones off, c was 10.547 Å; with the
    1–4 electrostatics off, 10.613 Å; as is, 10.644 Å. The 1–4 terms give about half of the excess (0.26 Å), not
    all of it.
- **The user's choice (2026-12-05):** a QM fit of the glycosidic torsions on the cluster, after a local check.
- **The local check (2026-12-05): the torsions are not what stretches the chain.**
  - **Model:** cis-2-(cyclohexyloxy)-6-methyloxane (36 atoms), both substituents equatorial, GAFF2 + RESP, against
    ORCA at the fit level (B3LYP-D3BJ/def2-TZVP). Each was optimised once with φ (O5–C1–O4–C4) and ψ_H
    (C1–O4–C4–H4) held at the crystal's means, and once free.

    | | C1–O4–C4 | C1–O4 (Å) | O4–C4 (Å) | φ | ψ_H |
    |---|---|---|---|---|---|
    | QM, held | 117.4° | 1.386 | 1.431 | −93.6° | −27.1° |
    | GAFF2, held | 114.5° | 1.418 | 1.428 | −93.4° | −27.3° |
    | QM, free | 115.7° | 1.384 | 1.436 | −65.5° | −12.0° |
    | GAFF2, free | 115.3° | 1.419 | 1.432 | −84.1° | −46.1° |

  - **In the failed run, φ and ψ_H stayed at the crystal's values.** Over the 256 links: φ −91.1° ± 5.3°
    (crystal −93.6°), ψ_H −29.9° ± 6.7° (crystal −27.1°). What changed is the link itself: C1–O4–C4 118.2° (crystal
    115.6°), C1–O4 1.439 Å (1.420), O4–C4 1.443 Å (1.438). The opened link lengthens C1···C4 by 0.054 Å, about
    40 % of the excess per residue (0.133 Å); the rest is in the rings.
  - **So a torsion fit would not shorten c.** GAFF2's isolated minimum is off QM's by 19° in φ and 34° in ψ_H,
    which matters for chains away from the crystal, but the crystal holds φ and ψ_H where they belong. In
    isolation GAFF2 closes the link angle more than QM (114.5° against 117.4°); in the crystal it opens it to
    118.2°. Something in the crystal (the O3–H···O5′ hydrogen bond and the 1–4 terms are the candidates; the model
    has no hydroxyls) pushes it open, and the Fit Term machinery does not fit angles.
  - **Not temperature, hardly packing (2 × 2 × 4 cells, 100 + 200 ps NPT each):** c is 10.639, 10.642, 10.643 and
    10.644 Å at 10, 100, 200 and 298 K; the CIF's cell was measured at 293 K. One chain alone in vacuum (8
    residues, periodic along c, NPT along c only) has c 10.612 Å at 10 K (+2.23 %): packing adds 0.03 Å. At 10 K the
    crystal's link is as open as at 298 K (C1–O4–C4 118.1°, ether C–O 1.438–1.442 Å, ring C5–O5–C1 115.6° against
    114.1°, O4···O4 5.604 Å). The stretch is in GAFF2's bond and angle geometry, with φ and ψ unchanged.
  - **QM agrees with the crystal; GAFF2 does not (cellobiose, 45 atoms, 2026-12-05).** Two residues cut from the
    crystal with `cut_oligomer` and OH caps. φ, ψ, both ω and every hydroxyl torsion were held at the crystal's
    values; rings, bonds and angles were free. QM at the fit level; GAFF2 with the piece's RESP charges, and again
    with the lattice's residue charges (the same within 0.01 Å).

    | | O4···O4 step (Å) | C1···C4 across the ring (Å) | C1–O4–C4 | C1–O4 (Å) | ring C–C (Å) |
    |---|---|---|---|---|---|
    | crystal | 5.482 | 2.855 | 115.1° | 1.414 | 1.497–1.535 |
    | QM | 5.449 (−0.6 %) | 2.862 | 118.1° | 1.387 | 1.515–1.536 |
    | GAFF2 | 5.586 (+1.9 %) | 2.925 | 116.8° | 1.435 | 1.548–1.567 |

    GAFF2's ring C–C bonds sit 0.02–0.05 Å longer than QM and past their own r₀ (`c6-c6` 1.538 Å, k 227): the 1–4
    forces of the crowded ring pull the soft bonds apart. The C–O bonds are 0.01–0.02 Å long too. QM's link angle is
    wider than GAFF2's, so the angle is not the cause.
  - **Diagnostic (not a candidate):** with r₀ of `c6-c6` shortened by 0.03 Å and of `c6-os` by 0.015 Å (about
    the gap to QM), the 2 × 2 × 4 box at 298 K gives c 10.543 Å (+1.57 %), a −0.87 %, b +0.12 %, γ −0.15°,
    density −0.81 %: within every tolerance. The bond lengths, not the torsions, decide the gate.
  - **Box minimisations do not answer this:** `fix box/relax` stopped with "linesearch alpha is zero" after a
    few dozen steps (370 to 3,600 atm left) and gave 10.51 Å; a 10 K NPT run is the reliable 0 K estimate.
  - **A trap found on the way:** this LAMMPS build's `fix restrain dihedral` holds the angle 180° from the IUPAC
    value it is given. MolForge does not use it; any future MM restraint must add 180° and test it.
- **The user's choice (2026-12-05): fit the ring bond lengths to QM, and fix the two traps.** The fit runs here; the
  user wants the cluster used for its QM checks.
- **The ring-bond fit (as built, `ff/bond_fit.py`, `cellulose.fit_ring_bonds`).**
  - **The method:**
    - r₀ of `c6-c6`, `c3-c6` and `c6-os` is fitted to a held QM geometry of an oligomer cut from the crystal; k stays
      GAFF2's.
    - The force field side holds the same dihedrals at the same values: φ and ψ of each link, ω, the three
      hydroxyls of each residue, and the caps (`held_dihedrals`; 12 for cellobiose, 24 for cellotetraose).
    - Each iteration moves each r₀ by the mean QM − MM difference of its bonds and minimises again, until no r₀ moves
      by 0.0005 Å.
    - The fit is kept in the prepared file (`table.bond_fit`, `set_bond_fit`). `parametrize_crystal` applies it to
      every bulk crystal, slab and surface. On a surface the labels carry `_cel`, so no other molecule gets these
      values.
    - Keeping a fit moves the old lattice check to `lattice_checks_before`, so the surface is refused until the
      check is run again.
  - **The first fit (cellobiose, the held QM optimisation made here; MM with the cellobiose's RESP charges):** it
    converged in 4 iterations.

    | type | n | r₀ GAFF2 (Å) | r₀ fitted (Å) | MM − QM before (mean, Å) | after |
    |---|---|---|---|---|---|
    | c6-c6 (ring C–C) | 8 | 1.5384 | 1.5030 | +0.031 | +0.000 |
    | c3-c6 (C5–C6) | 2 | 1.5428 | 1.5038 | +0.036 | +0.000 |
    | c6-os (ring and glycosidic C–O) | 6 | 1.4300 | 1.4061 | +0.021 | +0.000 |
    | c6-oh (C2–O2, C3–O3, caps), kept | 6 | 1.4241 | — | +0.024 | +0.025 |
    | c3-oh (C6–O6), kept | 2 | 1.4242 | — | +0.009 | +0.009 |

    - **What one r₀ per type leaves:** the anomeric glycosidic C1–O4 stays +0.028 Å, because a single `c6-os` cannot
      also carry the anomeric shortening (QM 1.387 Å against 1.43 Å for the other ether bonds). Single ring C–C bonds
      are left within ±0.017 Å.
    - **The hydroxyl type is not fitted:** `c6-oh` is as far off as the fitted types. It was not in the agreed
      scope, so it is tested separately below.
- **The traps, fixed (`engine/held.py`).**
  - **The restraint convention:**
    - `dihedral_offset` measures the local LAMMPS's `fix restrain dihedral` convention on four atoms, once per
      executable. Asked for +50°, this PC's LAMMPS (29 Aug 2024, Update 3) holds −130°, so the offset is −180°.
    - `restrain_lines` writes targets corrected by that offset.
    - `held_error` checks every held dihedral after the run; more than 1° off refuses the result.
  - **The stopping criteria:**
    - `min_stats` reads every minimisation's stopping criterion and final forces.
    - `require_minimum` accepts a minimum only by its largest final force. "Linesearch alpha is zero" occurs both at
      2 × 10⁻⁷ kcal/mol/Å (the probe) and far from a minimum (the box relaxations), so the criterion alone proves
      nothing.
    - The bond fit's held minima and the Hessian ring check's MM minimum (`hessian.MIN_FMAX`, 10⁻³) now go through
      it.
    - No cell is taken from `fix box/relax`: a 0 K cell is a low-temperature NPT run.
- **The quick box with the fit (2 × 2 × 4 cells, 298 K, 100 + 200 ps):**

  | fitted types | a | b | c | γ | density |
  |---|---|---|---|---|---|
  | none (GAFF2) | −0.76 % | +0.35 % | +2.54 % | −0.44° | −2.13 % |
  | c6-c6, c3-c6, c6-os | −0.90 % | −0.17 % | +1.16 % | −0.10° | −0.09 % |
  | the same and c6-oh | −1.03 % | −0.44 % | +1.14 % | −0.23° | +0.32 % |

  Fitting `c6-oh` as well changes c by 0.003 Å, so the agreed three types are kept. The remaining +1.2 % in c is
  in line with QM's own step: QM's cellobiose is 0.6 % shorter than the crystal, and the force field matches QM's
  bonds, not the crystal's.
- **The cluster QM checks (bundle `ringqm-…`, `build/cellulose_qm.py`; `molforge cellulose-ring-bundle` and
  `cellulose-ring-import`), at the fit level:**
  1. **The cellotetraose with its 24 dihedrals held.** The fit is repeated on its two interior residues, which have
     no cap near them; the first fit used cellobiose, where both residues are chain ends.
  2. **The cellobiose optimised freely, then analytic frequencies.** MolForge's ring check (`ff.hessian.check`:
     ring bonds, angles and ring modes against QM) is run with GAFF2's r₀ and with the fitted r₀.

  - **The projection:** about 88 core-hours (53–177). It is built from the held cellobiose measured here, scaled to
    1,647 def2-TZVP functions by the 2.5th power.
  - **The cellotetraose's RESP charges:** done again from the cellulose QM bundle. Before export they must give the
    prepared residue table back within 10⁻⁴ e, and they did.
  - **The import:** a report only. `--apply` keeps the cellotetraose fit.
- **The cluster QM checks ran (2026-12-05):** 64 cores, 1 h 52 min. The held cellotetraose took 52 min and the
  cellobiose frequencies 60 min; both ended normally. The actual cost was 29.96 SUs against about 88 core-hours
  projected. The cellobiose has no imaginary frequencies.
  - **The cellotetraose fit** (interior residues, 24 dihedrals held on both sides, 4 iterations, converged):

    | Type | n | GAFF2 r₀ | Cellobiose fit | Cellotetraose fit | MM − QM after (Å) |
    |---|---|---|---|---|---|
    | c6-c6 | 8 | 1.5384 | 1.5030 | **1.5087** (+0.0057) | +0.0001 |
    | c3-c6 | 2 | 1.5428 | 1.5038 | **1.5055** (+0.0017) | 0.0000 |
    | c6-os | 7 | 1.4300 | 1.4061 | **1.4082** (+0.0021) | 0.0000 |
    | c6-oh (kept) | 4 | 1.4241 | — | — | +0.0192 |
    | c3-oh (kept) | 2 | 1.4242 | — | — | +0.0044 |

    The cellobiose fit set the rings' C–C rest length 0.006 Å short: both of its residues are chain ends, and the
    caps pull the ring bonds. c6-c6 moved more than the 0.003 Å agreed, so the cellotetraose fit is kept
    (`cellulose-ring-import --apply`). The earlier file is `cellulose_ib.before-tetrafit.json`.
  - **The ring check** (`ff.hessian.check` on the freely optimised cellobiose, ring modes within 10 %):

    | | Ring bonds MM − QM | Ring geometry | Ring modes within 10 % | Mean mode difference |
    |---|---|---|---|---|
    | GAFF2 r₀ | +0.011 to +0.049 Å | 2 bonds fail | 15 / 25 | −8.4 % |
    | Fitted r₀ | −0.009 to +0.023 Å | passes | 17 / 25 | −7.5 % |

    The fit fixes the ring geometry; GAFF2's ring modes stay low. The modes that fail are the 1000–1150 cm⁻¹ C–O
    and C–C stretches (10–14 % low) and two ring deformations near 640 and 710 cm⁻¹ (17 % and 11 % low). These are
    force constants, which the fit keeps. The QM frequencies are harmonic B3LYP and unscaled; B3LYP's harmonic
    frequencies run a few percent high, so part of the gap is QM's. **Known limitation:** the lattice and density
    depend on the geometry, which is fitted. Vibrational quantities of cellulose (its thermal conductivity, heat
    capacity, IR) inherit GAFF2's soft ring force constants.
  - **User decision (2026-12-05): keep GAFF2's k.** The planned uses (the surface, interfaces with epoxy) rest on the
    fitted geometry and the surface chemistry. A k fit to the cellobiose Hessian, refitted together with r₀ and
    followed by a new lattice check, is done only if cellulose's own vibrational or along-chain properties (κ, axial
    modulus, IR) are to be reported. Such a result is labelled with GAFF2's ring force constants until then.
- **The full lattice check with the cellotetraose fit passed (2026-12-06):** 4 × 4 × 4 cells (5,376 atoms), 500 +
  2000 ps at 298.15 K, here (7 h 36 min, 12 threads). Mean ± block SE against the paper's cell:

  | | a (Å) | b (Å) | c (Å) | γ | Density (g/cm³) |
  |---|---|---|---|---|---|
  | MD | 7.710 ± 0.001 | 8.191 ± 0.000 | 10.521 ± 0.000 | 96.40° | 1.6312 ± 0.0001 |
  | Against the crystal | −0.95 % | −0.12 % | +1.35 % | −0.15° | −0.29 % |
  | GAFF2's r₀ (failed, 2026-12-05) | −0.78 % | +0.33 % | +2.56 % | −0.43° | −2.13 % |

  Every gate passes (lengths and density within 2 %, γ within 2°). The 32 chains stay in their sheets: axis shift
  0.055 Å mean (0.105 max), rotation 0.29° mean (7.1° max), every hydroxymethyl in the crystal's sector. The run
  with the cellobiose fit was stopped after 0.8 of 2.5 ns, once the cellotetraose fit had superseded it (files in
  `lattice_check_bondfit_n2_stopped/`).
- **The surface step (§3), built 2026-12-09** (`cel.surface_check`, `scripts/cellulose_lattice_check.py surface`):
  - **The slab:** the window's default, (110), 4 chain periods × 3 lateral periods × 6 layers (6,048 atoms, 36
    chains, 32.2 Å thick, 15.0 nm² per face), 30 Å of vacuum, NVT at 298.15 K for 1 ns (200 ps, then 800 ps
    averaged). z is not periodic (`boundary p p f`, slab PPPM with `slab 3.0`).
  - **The bulk reference:** 3 × 3 × 3 cells (2,268 atoms), NVT, 100 + 400 ps.
  - **One cell for both:** both are cut from the crystal rescaled to the lattice check's averaged cell. Cut at the
    paper's cell, both would carry the +1.35 % along the chains, cellulose's stiffest direction: about 19 mJ/m² of
    strain energy in the slab for an axial modulus near 130 GPa.
  - **The same pair settings for both:** no tail correction (a slab is not homogeneous), dispersion cut at 10 Å.
    The surface energy is therefore that of a truncated dispersion, a little low.
  - **The numbers:** γ_s = (⟨E_slab⟩ − N_slab ⟨E_bulk⟩ / N_bulk) / 2A, potential energies at one temperature (the
    kinetic energies cancel), with both block SEs. A chain has **peeled** when its centre moves outward by more
    than half the layer spacing (2.65 Å for (110)).
  - Recorded in the prepared file as `surface_check`. Tests: the inputs (and a LAMMPS run of the slab's), the
    energy arithmetic and the peeling count.
- **The worked example (§4), started 2026-12-09:** project `epoxy_cellulose`. The §13.7 RESP molecules with the
  accepted epoxide fits; 104 EGDGE and 52 HMDA (§13.16's 80 and 40 scaled to this face's area, 15.0 against 11.6 nm²,
  for the same resin thickness) packed at 1.0 g/cm³ against the window's default (110) slab (4 × 3 × 6, 6,048 atoms):
  10,000 atoms in 41.5 × 35.8 × 64.4 Å. Cured as three cure bundles (packing seeds 1234–1236), as §13.16: 100 ps of
  z-only NPT, then bond/react at 500 K to 0.90 or 200 ps. The slab is cut at the paper's cell, as the window cuts it.
- **The surface step's result (2026-12-09, here, 12 threads, 4 h 46 min):** (110), 6,048 atoms, 32.2 Å thick, two
  faces of 14.97 nm² each; surface energy **171.9 ± 0.5 mJ/m²** (block SEs of both runs), dispersion cut at 10 Å
  with no correction (a little low). **No chain peeled:** the largest outward move of a chain centre was 0.44 Å
  (mean 0.15 Å), against the limit of half a layer spacing (2.65 Å). The slab's potential energy moved by at most
  5 kcal/mol between quarters of the 800 ps average (about 1 mJ/m²), the bulk's by 2. No sourced surface energy for
  this face is in the project, so none is compared.
- **The worked example's result (2026-12-09, cluster bundles; manual §13.20):** conversions 0.899, 0.861, 0.875.
  W_int **174.5 ± 7.1 mJ/m²** (181.7, 160.3, 181.4; network 3 still drifting, +4.8 mJ/m²); IFSS **135 ± 22 MPa**
  (111.8, 114.1, 179.2), sliding stress 82.1 ± 4.0 MPa, slipped at the cellulose face in 3 of 3 (the matrix next to
  it moved 0.05–0.11 of the way with it). Beside silica's (§13.16): W_int 5 % lower (1.2 SE), IFSS 44 % and the
  sliding stress 43 % lower; two force fields (AMBER-IFF silica, GAFF2 cellulose). The scatter between networks was
  5–6 times the feasibility check's lower bounds. The import-time reports called the surface silica (hydroxyls as
  SiOH, the silane note): fixed the same day, the reports name the project's surface and give the slab's cell
  (−1.34 % along the chains against the lattice check's); version 1 of each group carries the corrected labels.
- **The window (user, 2026-12-03):** **Build › Build Interface…** has a **Surface** choice:
  - the open slab;
  - or cellulose Iβ from a prepared file. The project's `system/surfaces/*.json` are listed, or the user browses.
    The user sets the face and the chain periods, lateral periods and layers.
  - The slab is cut in the background task. The new molecules are typed with GAFF2, and the box records the
    cellulose label.
  - `tests/test_gui_cellulose_interface.py` covers the dialog, the refusal of an unchecked file, and a box built
    against a stand-in.

## Sources

- Nishiyama, Langan, Chanzy, *J. Am. Chem. Soc.* 2002, 124, 9074–9082 (the Iβ structure; the cell as quoted in
  later reviews, e.g. PMC3371382 Table 1).
- The US Forest Service comparison of force fields for cellulose Iβ: research.fs.usda.gov, treesearch 49230.
- GLYCAM06's 1-4 scaling: the AMBER mailing list archive, 2007 (K. Kirschner), and the NAMD list, 2015
  (L. Foley).
- Gomes and Skaf, *J. Comput. Chem.* 2012, 33, 1338 (cellulose-builder).
