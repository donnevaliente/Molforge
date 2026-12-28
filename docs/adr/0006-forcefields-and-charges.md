# ADR-0006: Force-field typing, parameter sources, charges and provenance ⚑

**Status:** Accepted 2026-11-15 (amended per user decisions, see *Amendment* below)

**Context.**
- "Never invent force-field parameters: source them from published files and cite each source."
- Phase 1 needs GAFF typing.
- The usual route (AmberTools antechamber/parmchk2/sqm) has **no Windows build**.

**What the probes established.**
- **Open Babel's GAFF typer works natively.** Its SMARTS rules live in `gaff.prm`, and it produced the correct types for `CC(O)CN`.
- GAFF 1.4 parameters ship as Open Babel `gaff.dat` and as moltemplate `gaff.lt`. GAFF2 ships as moltemplate `gaff2.lt`.
- Public BIOSYM files ship with LAMMPS in `frc_files/` (pcff, compass_published, cff91, cvff, oplsaa, clayff).
- ORCA 6.0.1 is installed. xtb can be installed via pixi.

**Decision.**
1. **Typing:**
   - GAFF: Open Babel typer (in an isolated worker process, see ADR-0016).
   - **GAFF2 needs its own typer. The GAFF1 typer is not enough.** I probed this by diffing moltemplate's `gaff.lt` (84 types) against `gaff2.lt` (99 types). GAFF2 adds `cs Cu n+ n5 n6 n7 n8 n9 ns nt nu nv nx ny nz`, which mostly **split nitrogen by hydrogen count**:
     - `n7` and `n8` are `n3`-like with 1 or 2 H, and `n9` is NH₃;
     - `nx`, `ny` and `nz` are `n4`-like with 1, 2 or 3 H;
     - `nu` and `nv` are `nh`-like with 1 or 2 H;
     - `ns` and `nt` are amide N with 1 or 2 H;
     - `n5` and `n6` are `n7` in 3- and 4-membered rings.

     **A primary amine such as IPDA's NH₂ is `n8` in GAFF2, but the GAFF1 typer returns `n3`.** Because `n3` also exists in GAFF2, a simple type-list check would pass **silently with the wrong parameters**, in exactly the epoxy–amine chemistry of the definition of done.
   - Therefore GAFF2 = the GAFF1 typer **plus an explicit GAFF2 refinement pass**: rules keyed on the GAFF1 type, the attached-H count and ring size, with descriptions taken from `gaff2.lt`.
   - This pass is **validated against antechamber output** (`-at gaff2`) for a reference set of monomers: DGEBA, IPDA, DETA, Jeffamine D230, MHHPA, 4-AFD, a vanillin imine and others. The reference outputs are generated once on the cluster, or provided by you.
   - Until the GAFF2 pass is validated, **GAFF (1.4) is the MVP default**, and GAFF2 is marked "experimental".
   - An optional **"verify with antechamber on cluster"** action runs AmberTools remotely and diffs the types for any molecule.
2. **Parameters** are looked up only from the bundled published files. Each `TypeTable` row records `(file, line, sha256, citation)`, and every row lands in `forcefield/provenance.csv` and as comments in `*.params`.
3. **Missing parameters** are **errors** in the validation panel. Analogy substitution (what parmchk2 does) is offered **only as an explicit opt-in per term**. Those terms are tagged `ESTIMATED (analogy of X–Y from <file:line>)` in red in the UI and in the files. The default never fills gaps silently.
4. **Charges.** The user picks a method per molecule or fragment:

   | Method | Where it runs | Quality / use |
   |---|---|---|
   | ~~**AM1-BCC** (standard for GAFF)~~ | ~~remote AmberTools via the job manager~~ | **Superseded** by the amendment: typing and charges never run on the cluster. The local antechamber build has no `sqm`, so AM1-BCC is not offered |
   | **RESP (HF/6-31G\*)** (the original GAFF-consistent method) | local ORCA ESP on a grid, then our own RESP fit (Bayly et al., *J. Phys. Chem.* 1993, 97, 10269) | recommended local route. Slower. Validated against published RESP charges in tests. **Probe:** ORCA 6.0.1 ran HF/6-31G\* + CHELPG on water locally (O −0.808, H +0.404), and `orca_vpot.exe` (ESP at user points, needed for RESP) is present. The RESP fit itself is still to be built |
   | CHELPG (HF/6-31G\*) | local ORCA, built in | available today with no fitting code. A reasonable interim local ESP method |
   | CM5 (xtb GFN2) | local xtb | quick, decent. Not GAFF-native, so flagged |
   | Gasteiger / MMFF94 / EEM / QEq | local Open Babel | **preview only**, with a warning badge |
   | From file | mol2 / user CSV | user responsibility, cited as "user-supplied" |

   For networks, charges are computed on **capped monomers or fragments** and transferred. Net-charge fixes ("distribute residual") are explicit and logged.
5. **Other families**, each by its file source:
   - OPLS-AA 2024 and L-OPLS (moltemplate `.lt`);
   - PCFF / COMPASS-published (`.frc`; class2 cross-terms written to the class2 data sections);
   - CHARMM-style (user-supplied CGenFF/CHARMM `.prm`/`.str`; CHARMM licence terms mean we never bundle);
   - ReaxFF (user `ffield`);
   - MACE (ADR-0014).

   The typers for OPLS and PCFF/COMPASS are SMARTS rule sets built and validated in Phase 3. They are not in the MVP.

**Consequences.**
- *(Superseded by the amendments below.)* Phase 1 shipped **GAFF2** via the local antechamber, with **ORCA CHELPG** charges (Gasteiger as a labelled preview).
- Phase 2: **RESP HF/6-31G\*** (ORCA + AmberTools `respgen`/`resp`, local) is the default charge model. No AM1-BCC (no remote typing or charges).

**⚑ Sign-off:**
- (a) The MVP charge default. Recommended: **ORCA CHELPG** now and RESP in Phase 2. RESP in Phase 1 goes beyond the brief's MVP slice and would add roughly the work of one slice step (a Merz–Kollman point generator, `orca_vpot`, a two-stage restrained fit, and validation tests).
- (b) Is analogy substitution allowed at all (opt-in, labelled), or forbidden outright?

## Amendment (2026-11-15, user decisions)
- **All typing and charge work runs locally** (Avogadro-style). The cluster is used only for simulations.
- **GAFF2:** generated locally with **antechamber `-at gaff2`** (the native build or WSL2 per ADR-0001). The Open Babel GAFF typer stays only as a fast preview and a cross-check. Parameters come from AmberTools `gaff2.dat`, taken from the same tarball, which gives a verifiable citation. GAFF 1.4 stays available.
- **Charges:** ORCA **CHELPG** in Phase 1, **RESP** in Phase 2, run locally on monomer-sized molecules. Gasteiger remains a labelled preview.
- **Missing parameters / analogy (final rule):**
  - Filling by analogy is **opt-in only**. It uses `parmchk2`'s analogy search, with its penalty score recorded.
  - Every analog-derived term is labelled **in the GUI** (badge), **in the output files** (a trailing comment `# ANALOG from <source atom types> via parmchk2 (penalty <p>), gaff2.dat:<line>`), and **in `provenance.csv`**.
  - Each one appears in the validation panel as a **Warning**.
  - It is never filled silently. Without the opt-in, a missing term is an **Error**.

## Amendment 2 (2026-11-15, Phase 1.5 user decisions)
- **Penalty-0 equivalent-type substitutions are accepted by default.**
  - These are parmchk2 type equivalences from PARMCHK.DAT, e.g. GAFF2 ring carbon `c6` → `c3`.
  - They are still labelled `EQUIVALENT (penalty 0.0) from …` in the GUI, the `.params` file and the CJSON provenance.
  - They are listed as **Info** in the validation panel. `--strict-equivalents` / the unchecked box rejects them.
- **Analog terms (penalty > 0) stay opt-in.**
  - Penalty 1–50: Warning.
  - Penalty > 50: Warning, plus "recommend a QM torsion refit". This appears in the panel and in the `.params` header.
  - Refitting is on the roadmap (architecture §7).
- **Non-bonded / long-range dispersion** (new module `ff/nonbonded.py`):
  - **Default for homogeneous bulk:** `pair_style lj/cut/coul/long 10.0` + `pair_modify mix arithmetic tail yes`. This is AMBER's own treatment: a hard cutoff plus a continuum correction for energy and pressure, `vdwmeth = 1` (the default in the Amber Reference Manual's `&ewald` namelist).
  - **The Phase 1 style `lj/charmm/coul/long 9 10` (moltemplate convention) cannot be tail-corrected.** The LAMMPS docs say: "None of the lj/charmm … pair styles support the pair_modify tail option". This was verified here: `etail = 0` and the pressure was unchanged. It stays selectable as `switched`.
  - **Automatic off, with a warning,** for non-periodic cells and for any empty region ≥ 4 Å in the per-axis density profile (slabs, vacuum gaps).
  - **Liquid–liquid interfaces are not detectable** from geometry. The user chooses `cut` or `pppm/disp` (`lj/long/coul/long` + `pppm/disp` + `kspace_modify force/disp/real 0.0001 force/disp/kspace 0.002`, the values LAMMPS's Howto_dispersion page gives for real units; until 2026-12-06 it was `disp/auto yes`, which that page calls "not recommended" and which chose a 2 × 2 × 2 dispersion grid for the ethanol slab).
  - Mixing: `arithmetic` (Lorentz–Berthelot, as in AMBER/GAFF) in every mode.
  - **Per-run provenance:** pair style, cutoff, mixing rule, tail state and kspace are parsed from the **staged** `in.protocol` (so hand edits are recorded) and stored in the job DB.

## Amendment 3 (2026-11-15, Phase 2): RESP is the default charge model
> Superseded in part by Amendment 4: the default is now the lowest-energy conformer, not the builder's.

- **Protocol:** `core/ff/resp.py`. It follows AmberTools' own Gaussian RESP template (`antechamber/gcrt.c`: HF/6-31G\* SCF=tight, Pop=MK, iop(6/33=2), iop(6/42=6), opt):
  - geometry optimisation at HF/6-31G\* in ORCA;
  - Merz–Kollman points (4 shells at 1.4–2.0 × MK radii, 6 points/Å²) evaluated by `orca_vpot`;
  - an ESP file in exactly `espgen.c`'s layout (bohr);
  - two-stage inputs from AmberTools `respgen`, fitted by AmberTools `resp` (built locally, `-O0`, maxq = 2000).
- **One conformation by default** (AmberTools' protocol). Multi-conformation fitting (up to 3 conformations, `respgen -n`) is an explicit option. Measured on liquid ethanol with 3 replicas each:
  - single-conformation RESP: 0.7914 ± 0.0018 g/cm³ (+0.8 %), the same as CHELPG's 0.7892 ± 0.0018;
  - multi-conformation: 0.7638 ± 0.0014 (−2.7 %; hydroxyl charges about 10 % smaller).
- **Validation** (what "validated" meant before the default was switched; numbers in `docs/phase2.md`):
  1. **Grid, units and sign:** an unrestrained least-squares fit to MolForge's ESP reproduces ORCA's QM dipole within 3 %, and `orca_vpot`'s far-field potential equals μ/r².
  2. **Fit:** both `resp` stages agree with an independent NumPy re-implementation of `resp.F` within 2 × 10⁻⁴ e (ethanol, methyl acetate).
  3. **Invariants:** exact net charge; methyl and methylene hydrogens equal.
  4. **Physical:** ethanol liquid density, 3 replicas, Auto pair style: +0.8 % (single conformation).
- **CHELPG stays available** (faster, single conformation).

## Amendment 4 (2026-11-16): RESP on the lowest-energy conformer
- **User decision:** charges come from the lowest-energy conformer and must be deterministic. The pipeline:
  1. **Conformer search:** ETKDG → MMFF94 → GFN2-xTB (`ff/conformers.py`; CREST has no Windows build).
  2. **HF/6-31G\* optimisation** of every xtb conformer within 3 kcal/mol of the xtb minimum.
  3. **Fit** the lowest HF minimum.

  The window exists because GFN2-xTB misorders ethanol's conformers (gauche below anti by 1.55 kcal/mol). HF/6-31G\* puts anti lowest by 0.087 kcal/mol, as does gas-phase microwave spectroscopy (gauche 41.2 ± 5.0 cm⁻¹ higher; Kakar & Quade, J. Chem. Phys. 1980).
- **The window is a deviation from the user's literal pipeline** ("HF-optimise xtb's best"). That pipeline is `hf_window=0`, deterministic, and fits gauche for ethanol (≈ +0.83 %, inferred). The choice was put back to the user (`docs/phase2_1.md`).
- **Measured** (ethanol, 3 replicas):
  - lowest-energy RESP: 0.7789 ± 0.0012 g/cm³ (−0.76 %);
  - the Phase 2 default, which fitted whatever conformer the builder produced (gauche): +0.83 %.
- **Determinism:** bit-identical for the same input; ≤ 4 × 10⁻⁵ e across atom orders and starting geometries.
- **Multi-conformation (option)** now includes mirror images and uses Boltzmann weights with wtmol = √(n·p). This is required because `resp` weights by wtmol² but restrains unscaled. Per-conformation RRMS is computed by MolForge, since `resp`'s own RRMS is wrong when wtmol ≠ 1.
  - Measured: 0.7696 ± 0.0012 (−1.95 %).
  - The lower density comes from shrunken hydroxyl charges: one charge set cannot fit both OH orientations. Diagnosis in `docs/phase2_1.md`.

## Amendment 5 (2026-11-16: the window is confirmed; QM cost pipeline)
- **The 3 kcal/mol HF window is confirmed by the user** (2026-11-16): the ranking is done at the level of theory of the charges. This closes the question raised in Amendment 4.
- **Pipeline for larger molecules:** HF/6-31G\* single points on all xtb conformers in the window; full optimisation of the best 2 to 4 by single-point energy (best two always; third and fourth only within 1 kcal/mol, a MolForge choice); RESP on the lowest. With one or two candidates the single points are skipped.
- **A cost estimate is shown before any HF calculation** and can be declined. Above 40 atoms MolForge offers to export the QM steps as a job bundle for the user to run; local stays the default. The ESP and the fit always run locally, on a wavefunction regenerated locally at the cluster-optimised geometry.
- **Multi-conformation RESP** with anti, g+ and g−, Boltzmann-weighted from HF energies, gives 0.7696 ± 0.0012 g/cm³ for ethanol (−1.95 %), 13 standard errors below experiment. It stays a non-default option.
- Details: `docs/phase2_2.md`.
