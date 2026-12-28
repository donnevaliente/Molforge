# ADR-0022: Force fields as plugins (conventions, typing, parameter sources, mixing guard)

**Status:** Accepted 2026-11-22 with the user's answers (end of this record). It is built after Phase 3b, before
Phase 3c.

## Context

Today GAFF/GAFF2 is wired through the code:

- typing by antechamber and parmchk2 (`core/ff/gaff.py`, `amber.py`);
- the non-bonded rules chosen in `core/ff/nonbonded.py` (`lj/cut/coul/long`, `mix arithmetic`, tail correction in bulk,
  `special_bonds amber`);
- the bonded styles written by `core/ff/lammps_params.py` (`harmonic`, `fourier`, `cvff`);
- the charge methods in `core/ff/charges.py`;
- the water models in `core/ff/water.py`, combined with GAFF2.

The user wants OPLS-AA, class II force fields (PCFF and the published COMPASS subset), INTERFACE FF for silica and
minerals (regolith composites), and the ML potentials. Each force field brings its own conventions:

- the mixing rule;
- the 1–4 scaling;
- the functional forms;
- the charge model.

A wrong convention runs without any error and gives wrong physics. GAFF parameters with geometric mixing, or class II
terms with AMBER 1–4 scaling, are examples. Mixing two force fields in one box is a second silent error, unless the
combination was designed for it.

ADR-0012 already reserves the entry-point group `molforge.forcefields`. ADR-0017 defines the Potential Manager for
user potential files. This ADR fills in what a force-field plugin must provide.

## Decision

### 1. The plugin interface

A force field is a plugin (`molforge.forcefields` entry point, or the drop-in folder of ADR-0012) implementing
`ForceFieldPlugin`:

| Member | What it gives |
|---|---|
| `id`, `name`, `version`, `family` | e.g. `gaff2` / "GAFF2" / "2.2.30" / `amber`; families: `amber`, `opls`, `class2`, `charmm`, `iff`, `mlip` |
| `citation`, `licence`, `sources` | literature to cite; the licence text or "not stated", with the URL it was read from; for each data file, bundled or downloaded on request, with its URL and sha256 |
| `conventions()` | a `Conventions` record, see §2. Fixed by the force field and not chosen separately in the GUI |
| `requires()` | external tools (antechamber, foyer, msi2lmp-style reader…) and LAMMPS packages/styles (`CLASS2`, `MOLECULE`, `EXTRA-MOLECULE`, `ML-IAP`…) checked against the local build and the cluster profile (ADR-0018) before a run |
| `type(system, options)` | atom types and every parameter with provenance `(file, line, sha256, citation)`, plus issues on MolForge's tiers: direct, equivalent (penalty 0), analog (penalty > 0, opt-in), refit recommended (> 50). A plugin whose source has no penalties maps "missing" to an error |
| `charge_methods()` | the charge models valid for this force field (§3); the GUI offers only these |
| `install(dest, accept)` | for download-on-request data: fetches from the stated URL after the user has seen and accepted the licence or terms; records version, URL, date and sha256 |
| `combines_with` | the documented combinations it allows (§4) |

GAFF/GAFF2 becomes the first plugin, refactored out of the current code. **Acceptance test for the refactor:** every
existing test passes, and the parameter files of the benchmark molecules and the vitrimer network are byte-identical
before and after.

### 2. Conventions set automatically

`Conventions` holds:

- `pair_style` family: `lj/cut/coul/long`, `lj/class2/coul/long`, `lj/charmm/coul/long`…
- `mix`: arithmetic, geometric or sixthpower.
- `special_bonds`: the LJ and Coulomb weights at 1–2, 1–3 and 1–4.
- The bonded styles, including class II cross terms (bond–bond, bond–angle, middle- and end-bond–torsion,
  angle–torsion, angle–angle–torsion, bond–bond 1–3, angle–angle).
- `units`.
- The tail-correction policy and the default `kspace`.

The box's input header (`network.header`, `nonbonded.apply_to_styles`) and the parameter file take these from the plugin
of the molecules in the box; nothing in the GUI overrides them. The user can still edit the written files (ADR-0005).
Validation then compares the edited styles with the plugin's conventions and shows a Warning naming the line.

| Force field | Mixing | 1–4 (LJ / Coulomb) | Bonded styles | Charges |
|---|---|---|---|---|
| GAFF / GAFF2 | arithmetic | 0.5 / 0.8333 (`amber`) | harmonic, harmonic, fourier, cvff | RESP (default), RESP multi-conf., CHELPG, Gasteiger preview |
| OPLS-AA | geometric | 0.5 / 0.5 | harmonic, harmonic, opls, harmonic/cvff as the source writes them (checked against reference inputs) | the published atom-type charges, or CM1A-LBCC from LigParGen |
| PCFF, COMPASS (published subset) | sixthpower | 1 / 1 (class II keeps 1–4) | class2 throughout, pair `lj/class2/coul/long` | bond increments from the .frc file |
| PCFF-IFF / CVFF-IFF / CHARMM-IFF | the parent's | the parent's | the parent's | IFF's charges for the inorganic phase, the parent's for organics |
| ML potentials | none | none | none (no topology) | none |

Each row is checked against the force field's own reference LAMMPS inputs (for example the msi2lmp output for
class II and foyer/LigParGen output for OPLS-AA) before that plugin is accepted. The table above is the design, not
yet a verified result.

### 3. Charges belong to the force field

A plugin lists its valid charge models. RESP is not offered with OPLS-AA or PCFF by default, because neither was
parametrised with it. A user may still apply it as an explicit option, labelled as not native to the force field in
the parameter file and the run record, like the analog terms. Gasteiger stays preview-only everywhere.

### 4. The mixing guard

Every molecule records the plugin id and version that typed it. Validation **refuses** a box whose molecules come from
different plugins, unless the pair is in the table of documented combinations. Each entry in that table states:

- the citation that defines the combination;
- how the cross interactions are computed (which mixing rule wins);
- any conditions.

| Combination | Status |
|---|---|
| GAFF/GAFF2 + TIP3P (`water.py`; gaff2.dat itself carries `TIP3P_Water`) | allowed (exists today); other water models only when added with their source |
| PCFF-IFF + PCFF, CVFF-IFF + CVFF, CHARMM-IFF + CHARMM | allowed once IFF is installed, with IFF's own statement as the citation |
| OPLS-AA + TIP3P/TIP4P | to be added only with a citation that defines it; refused until then |
| any ML potential + any classical force field in one box | refused (hybrid/overlay schemes are out of scope) |

Anything else is an Error whose message names the two force fields. The user cannot opt in, because no penalty or
label can make an undefined combination meaningful.

### 5. Data that MolForge does not bundle

MolForge is BSD-3 (ADR-0016). Data files whose terms are not stated, or whose terms restrict use or redistribution, are
**downloaded on request**, never shipped. Before the download, the user sees the source URL and the licence or terms as
read; the run provenance then records them. The licence facts were read from the official pages on 2026-11-22:

| Resource | Licence / terms as read | Consequence |
|---|---|---|
| INTERFACE FF (bionanostructures.com/interface-md/) | no licence or redistribution statement on the download page | download on request; cite IFF's papers |
| foyer (mosdef-hub/foyer) | MIT; README: sub-portions "may be independently distributed under different licenses"; its `oplsaa.xml` says its types are imported from GROMACS's `oplsaa.ff/atomtypes.atp`, with no licence notice in the file | foyer as an optional dependency in its own process; the OPLS-AA data downloaded with it, not bundled, until the GROMACS file's terms are checked |
| LigParGen (jorgensenresearch.com/ligpargen) | download page "free for everyone"; no statement on redistribution of generated parameters | import of files the user generates; MolForge never redistributes them; cite Dodda et al. 2017 |
| LAMMPS `tools/msi2lmp/frc_files` | README: Accelrys files are not distributed "since they are proprietary"; the files that are part of the distribution "are in the public domain", but pcff.frc and compass_published.frc are not attributed individually; LAMMPS itself is GPL-2.0 | download on request from the LAMMPS repository at a pinned commit; MolForge's own .frc reader (no GPL code linked); the README statement shown to the user |
| COMPASS II | proprietary (encrypted in Materials Studio) | not attempted |
| MACE code | MIT | optional dependency |
| MACE-MP-0a/0b/0b2/0b3, MACE-MPA-0 weights | MIT (mace-foundations table) | download on request |
| MACE-OFF23/OFF24, OMAT-0, MATPES-*, OMOL-0, MH-0/1 weights | Academic Software Licence: "free to use them for academic purpose, but not for commercial purposes" | download on request after the user accepts the ASL; every run records "ASL, non-commercial" |
| NequIP, Allegro | MIT | optional, run in LAMMPS builds that have them, or through ASE |
| DeePMD-kit | LGPL-3.0-or-later | optional, never linked into MolForge |
| ML-PACE (lammps-user-pace) | GPL-2.0 or GPL-3.0 | used only inside LAMMPS builds |
| LAMMPS ML-SNAP, ML-IAP | part of LAMMPS (GPL-2.0) | used only inside LAMMPS builds |

As with Open Babel (ADR-0016), MolForge never imports GPL code; GPL programs run as separate processes or inside
LAMMPS.

### 6. ML potentials: the Potential Manager generalised

ADR-0017's kind plugins cover MACE (`pair_style mace`, or `mliap unified`), NequIP/Allegro (`pair_style
nequip`/`allegro` where the build has them), DeePMD (`pair_style deepmd`), ACE (`pair_style pace`) and SNAP
(`pair_style snap`), each with:

- `inspect`;
- `lammps(build, type_map)`;
- `ase(device)` for local runs.

Foundation models appear as download-on-request entries with their licence shown at download (§5). An ML potential
is a force-field plugin of family `mlip`. Its conventions say "no topology, no charges". The mixing guard therefore
refuses classical molecules in the same box.

### 7. Order of work (each step committed and reported)

1. Interface, conventions, mixing guard, GAFF/GAFF2 refactored (byte-identical outputs).
2. OPLS-AA (foyer typing and LigParGen import), with the six-liquid benchmark rerun against GAFF2 as cluster bundles
   (an SU estimate and the account before export).
3. PCFF and the published COMPASS subset (frc reader, class II styles), checked against msi2lmp output for reference
   molecules.
4. INTERFACE FF (PCFF-IFF first, for silica and minerals), download on request.
5. ML potentials through the generalised Potential Manager.

## Consequences

- The force field becomes a property of each molecule, with conventions that cannot drift from it; the parameter file
  and the run record name the plugin, its version and every data file's sha256.
- Existing projects open unchanged: molecules without a plugin record are GAFF/GAFF2 (the only force field so far).
- Several resources are download-on-request, so offline installs need a one-time download step; the GUI says which.

## Decisions (user, 2026-11-22)

1. **Allocation for the OPLS-AA benchmark:** hpc_alloc_A if at least 300 SUs remain in it once plans A and B
   (stress relaxation, Phase 3b) are budgeted; otherwise hpc_alloc_B. Every bundle README shows the running total
   of its allocation (`core/remote/allocations.py`).
2. **PCFF-IFF first.** CHARMM-IFF is deferred, because typing organics for CHARMM needs CGenFF, which has its own
   licence.
3. **OPLS-AA typing:**
   - **foyer is the default.** Charges: the OPLS-AA atom-type charges from foyer's force-field file (the published
     values, per atom type).
   - **LigParGen is an opt-in import only.** Before use, MolForge warns that the structure is sent to an external
     server (Yale's LigParGen service), which is an intellectual-property risk for unpublished monomers. Charges: the
     1.14×CM1A charges LigParGen writes for neutral molecules (CM1A-LBCC where the user chose it there); the parameter
     file records which.
   - **OPLS-AA with RESP charges is flagged as a non-standard combination** (§3): allowed only as an explicit option,
     labelled in the parameter file and the run record.
   - **The six-liquid benchmark runs with both routes** wherever both can type the molecule, against GAFF2 and
     experiment, with raw and polarisation-corrected ΔvapH.

## As built: step 1 (2026-11-24)

**Interface** (`core/ff/plugins/base.py`):

- `ForceFieldPlugin`, with `id`, `name`, `version`, `family`, `citation`, `licence`, `conventions()`, `sources()`,
  `requires()`, `charge_methods()`, `type(system, ...)`, `install(dest, accept)`, `combines_with` and `record()`;
- `Conventions`, with the styles, the mixing rule, `special_bonds` with its 1-4 LJ/Coulomb weights, k-space and the
  tail policy;
- `Source` and `Combination`.

**Registry** (`core/ff/plugins/__init__.py`):

- **Loading.** The built-in plugins, the `molforge.forcefields` entry-point group, and `*.py` files in
  `~/.molforge/plugins/` (or `MOLFORGE_PLUGIN_DIR`) that define `PLUGINS`.
- **Failure isolation (ADR-0012).** A plugin that fails to import, has no conventions, an unknown family or another
  major API version is disabled and listed in `problems()`.

**GAFF2, GAFF and TIP3P are the first plugins** (`plugins/amber_family.py`):

- the conventions MolForge has written since Phase 1 (`AMBER_CONVENTIONS`; `gaff.STYLES` and `gaff.STYLE_SOURCE`
  now come from it);
- typing through `ForceFieldPlugin.type` (`workflow.parametrize` calls the plugin named by `version`);
- charge methods from `ff/charges.py`. A method the plugin does not offer is refused.
- Each typed molecule records `plugin` and `plugin_version` in `meta["forcefield"]`. Molecules from before have no
  record and are read as GAFF2, or as the force-field name they recorded (`plugin_id_of`).

**Mixing guard** (`check_mixture`):

- `build.packmol.pack` refuses a box whose molecules come from different plugins, unless one of them documents the
  combination. A documented mixture records its citation and cross rule on the box (`meta["forcefields"]`).
- Documented today: GAFF2 + TIP3P and GAFF + TIP3P. GAFF + GAFF2 in one box is refused.
- There is no opt-in.

**Edited styles** (`check_styles`):

- With the force field's conventions, `nonbonded.lint_script` reports each line whose bonded style, `special_bonds`,
  units or mixing rule differs from them, as a Warning naming the line.
- The per-box non-bonded choice (cutoff, tail, `pppm/disp`, the switched LJ) is MolForge's own and is not flagged.
- The local dry run (`engine.lammps.validate`) and the cluster export (`remote.jobs.stage`) find the force field
  from the parameter file the input includes (`plugin_of_script`).

**Acceptance test:** passed. `tests/test_ff_plugins.py` regenerates the parameter files of the seven benchmark
liquids and of the vitrimer network's closed type set (its RESP models and fitted terms), plus the style header, and
compares them with the files the code wrote before the refactor (`tests/ff_golden.py`, committed separately as the
baseline, 0d72374). All nine are identical. The full suite passes.

**Not yet:**

- **GUI charge menus.** They still list `charges.METHODS`. With GAFF the only typer, that is the list
  `charge_methods()` gives. They will follow the molecule's plugin when a second typer exists.
- **`requires()` checks.** It states the tools and LAMMPS styles a plugin needs. Checking them against the local build
  and the cluster profile before a run still goes through the existing style check of the written input
  (`remote.scheduler.check_compatibility`).

## As built: step 2, OPLS-AA through foyer (2026-11-24)

**Installation** (user, 2026-11-24: install foyer). PyPI has only foyer 0.7.6. The current foyer, 1.3.0, needs gmso
and OpenMM, which are conda-forge only. foyer therefore lives in its own pixi environment (`tools/pixi.toml`
environment `foyer`, about 1.6 GB, `bootstrap_tools.py foyer`). MolForge runs it as a separate process
(`core/ff/foyer_worker.py`, JSON in and out) and imports nothing from it. Installed: foyer 1.3.0, gmso 0.18.0,
OpenMM 8.6.1, ParmEd 4.3.1.

**Terms checked (§5, read 2026-11-24):**

- foyer is MIT.
- Its `oplsaa.xml` (sha256 `c78ccb76…c163e4`) states its atom types are "imported from the gromacs atomtypes file"
  (`share/top/oplsaa.ff/atomtypes.atp`, GROMACS commit aa66efd).
- GROMACS's COPYING places the whole package under the LGPL-2.1-or-later; the OPLS files carry no other notice.
- MolForge bundles neither file. The XML arrives with foyer, and its sha256 is recorded on every typed molecule.

**The plugin** (`plugins/opls.py`, id `oplsaa`):

- **Typing.** foyer's SMARTS types. Every parameter in the parameter file cites its `oplsaa.xml` line.
- **No estimates.** A molecule foyer cannot type, or a term with no parameter, is an error. Benzophenone imine has no
  OPLS-AA type for its imine N and is refused.
- **Conventions**, from GROMACS `forcefield.itp` [defaults]: comb-rule 3, fudgeLJ 0.5, fudgeQQ 0.5. So the plugin
  writes `pair_modify mix geometric` and `special_bonds lj/coul 0.0 0.0 0.5`. Bonds and angles are harmonic (parmed's
  AMBER form, which is LAMMPS's).
- **Torsions.** foyer's Ryckaert–Bellemans torsions are converted exactly to `dihedral_style opls`:
  - K1 = −2C1 − 3/2 C3, K2 = −C2 − C4, K3 = −C3/2, K4 = −C4/4;
  - a torsion with C5 ≠ 0, or with C0 + … + C4 ≠ 0, is refused.
- **No impropers.** foyer's `oplsaa.xml` has none; GROMACS defines OPLS-AA impropers in residue topologies. So
  sp² centres stay planar through their torsions alone, and each typed molecule reports how many it has. This is a
  limitation of the foyer route; the LigParGen import will carry impropers.
- **Charges.** The published atom-type charges (method `opls`); their sum must be an integer. RESP, multi-conformation
  RESP and CHELPG are allowed only as an explicit non-native option (`parametrize(..., non_native_charges=True)`),
  labelled `[NOT NATIVE to OPLS-AA: explicit option]` in the parameter file and the run record. Gasteiger is not
  offered.
- **Mixing.** None documented: OPLS-AA + GAFF2 and OPLS-AA + TIP3P are refused.
- **The non-bonded choice.** It now takes the mixing rule from the box's force field (`nonbonded.choose`, the
  benchmark's gas-phase input). GAFF2 output is unchanged: the step-1 golden files still match.

**Reference check (§2):** passed (`plugins/opls.energy_check`, `tests/test_opls.py`). For each benchmark liquid
foyer can type:

- LAMMPS evaluates MolForge's data and parameter files: one molecule, cutoff Coulomb and LJ at 90 Å, the plugin's
  special_bonds and mixing.
- OpenMM evaluates foyer's own typed structure, with no cutoff.
- Bonds, angles, torsions and the non-bonded energy agree within 6×10⁻⁵ kcal/mol for all six (tolerance 10⁻³).

In the non-bonded sum, parmed puts the geometric-combined LJ in a `CustomNonbondedForce`. Leaving it out gave a false
mismatch of up to 2.8 kcal/mol, and arithmetic mixing in LAMMPS would also have disagreed. So the check does tell the
mixing rules apart.

**The six-liquid benchmark, foyer route** (`scripts/charge_benchmark.py --ff oplsaa`):

- **Molecules:** methanol, ethanol, acetone, ethyl acetate, dimethyl disulfide and diethylamine typed. Benzophenone
  imine left out, as foyer cannot type it.
- **Gas phase:** the 18 runs ran locally, 15–44 s each.
- **Bundle `20261124-154532-29460d`** (in `.demo/charge_benchmark/bundles/`):
  - 18 array tasks on 8 CPU cores each, the same protocol as GAFF2's run of 2026-11-18;
  - every input passed a local LAMMPS dry run and the style check against the cluster profile;
  - charged to hpc_alloc_A (decision 1: at least 300 SUs remained once plans A and B were budgeted);
  - **projected 538.6 SUs**, which is what the same liquids took with GAFF2 on the same cores. That GAFF2 run was
    projected at 461–767.
  - The ledger then shows about 162 SUs left on hpc_alloc_A, shared.
  - Not submitted: the user submits.

**The LigParGen route** (decision 3). As built 2026-12-22, on the user's choice: LigParGen 3.0.1 has a desktop version
(Windows, macOS, Linux) with BOSS inside, so the route runs the user's own install on their computer instead of
reading files made on Yale's server, and no structure leaves the machine. It is plugin `oplsaa_lpg`, "OPLS-AA
(LigParGen, local)" on the Force Field page.

- **Not bundled.** BOSS's licence (Cemcomco, version 2026-11) gives free use to academic and commercial users but
  forbids passing any part of BOSS on (clause 4). MolForge treats LigParGen like ORCA: `tools.ligpargen` finds it
  (Program Files, `/Applications`, PATH or `MOLFORGE_LIGPARGEN`), Tools Setup lists it as installed by the user, and
  the BOSS files LigParGen copies beside its output are deleted after each run. No LigParGen output is in the
  repository; its tests run the local install and are skipped without it.
- **Reading.** LigParGen's LAMMPS data file holds every term in LAMMPS's forms (harmonic, opls, cvff impropers), one
  type per atom and per term. The GROMACS topology maps each atom to BOSS's z-matrix (types opls_8NN), whose last block
  gives the atom's OPLS-AA class. Atoms are matched to MolForge's by position (LigParGen runs with 0 optimisation
  rounds and only rounds the coordinates).
- **Provenance and estimates.** Every bond and angle is looked up in the install's `oplsaa.sb` and every torsion's
  values in `oplsaa.par`. A term without a matching entry is *estimated by BOSS*: analog tier, refused without the
  opt-in, labelled when allowed (ADR-0006). Labels name the source line (`CT-CT:sb258`), so a label means one set of
  values in any molecule and never meets foyer's labels.
- **Combination.** OPLS-AA (foyer) and OPLS-AA (LigParGen) may share a box (same mixing and 1-4 scaling); the box takes
  the LigParGen conventions (cvff impropers; foyer's molecules have none).
- **Checks (2026-12-22).** Ethanol, EMC, DMC: the LAMMPS energy from MolForge's files equals that from LigParGen's own
  data file in every term (difference 0.0 kcal/mol). Ethanol against foyer: LJ, bonds and angles identical; four
  torsions differ (BOSS's newer OPLS/2020 values). EMC and DMC: one estimated term each, the carbonate OS-C-OS angle.
  Hexamethyldisiloxane types from BOSS's silane and siloxane entries with no estimate. A mixed EMC (LigParGen) +
  ethanol (foyer) box packs and runs. Tests: `tests/test_ligpargen.py`, two GUI tests in `tests/test_gui_ff_breaking.py`.
- **Output made elsewhere** (2026-12-22): **Build › Import LigParGen Output…** (`ligpargen.import_folder`) builds the
  molecule from the LAMMPS data file (elements from masses, bond orders by RDKit from the geometry and net charge) and
  reads it as above. Without the class files or a local BOSS, every term is labelled *unchecked* and needs the opt-in.
- **Not built.** PolyParGen-style splitting of molecules over LigParGen's size limit.

## As built: step 3, PCFF and the published COMPASS subset (2026-11-24)

**Typing (user decision 2026-11-24):** MolForge's own typing rules, validated against references. The force field's
own type-assignment templates became the rules: `pcff_templates.dat`, MSI's template language, shipped beside
`pcff.frc` in LAMMPS `tools/msi2lmp/frc_files`. MolForge interprets them (`plugins/pcff_typing.py`):

- one template per type, plus atom tests and a precedence tree;
- `( )` means "at least these neighbours" and `[ ]` "exactly these";
- RDKit's hybridisation, aromaticity and ring perception for the atom tests;
- the deepest matching type in the precedence tree wins.

The manual of the template language was not found, so these readings are MolForge's, and the tests check them.
pysimm's PCFF typer (MIT) was not used: its sulphur branch never assigns a type (`==` for `=`), and it has a misspelt
attribute. MolSSI SEAMM's `pcff2018.frc` SMARTS (BSD-3) is a simplified 60-type set that disagrees with Materials Studio
(it types ethane `c3` and puts `o_2` on an ester's C=O oxygen), so it was not used as a reference.

**Data (§5).** `pcff.frc`, `compass_published.frc` and `pcff_templates.dat` are downloaded on request from LAMMPS at
commit 098ffde (stable, 2026-10-29), sha256-checked, into `tools/frc/` (`bootstrap_tools.py pcff`, or
`plugins.get("pcff").install(accept=True)`). The terms the user sees are the README of that folder: "All the files in
this directory that are part of the LAMMPS distribution are openly available files that are in the public domain." The
files are not attributed individually, and MolForge bundles none of them.

**Parameters** (`core/ff/frc.py`, MolForge's own reader; no GPL code copied or linked). It follows msi2lmp's rules,
read from its source:

- the first section of each keyword;
- the highest version of a repeated entry;
- missing columns repeated from the ones given;
- exact before wildcard, forwards before backwards, then the `#equivalence` types for the term's kind;
- cross terms take their reference lengths and angles from the system's own bond and angle types;
- bond-bond 1-3 only on dihedrals with the first `cp`-like type.

Every value cites its `.frc` line. The class II LAMMPS styles (`plugins/pcff.py`):

- bonds, angles, dihedrals and impropers are `class2`, with every cross term (`bb`, `ba`, `mbt`, `ebt`, `at`, `aat`,
  `bb13`, `aa`) written as further coefficient lines of the same type (`TypeRow.extra`);
- out-of-plane terms sit on 3-connected atoms, and angle-angle-only impropers on 4-connected ones;
- non-bonded is `lj/class2/coul/long` with `mix sixthpower`;
- `special_bonds lj/coul 0.0 0.0 1.0`: class II keeps 1-4 interactions whole.

The per-box choice writes the class II pair style and refuses `pppm/disp` and the switched LJ, which have no 9-6 form.
LAMMPS's `lj/class2` supports the tail correction.

**Charges:** the `.frc` file's bond increments; a pair without an entry uses the `#auto_equivalence` bond-increment
type. Ethane gives C −0.159 and H +0.053, water O −0.7982 and H +0.3991, benzene C −0.1268 and H +0.1268. msi2lmp has
no bond increments, so these were checked against the table by hand.

**Missing terms.** A missing valence or non-bond term is an error. PCFF's tables lack the needed parameters for
acetonitrile (`c3-ct`) and benzophenone imine (`c=1-n=`), so both are refused. Missing **cross** terms are common:

| Molecule | Missing cross terms |
|---|---|
| acetone | 1 (`c_0-c3-hc` bond-angle) |
| acetic acid | 10 |
| ethyl acetate | 23 |
| N-methylacetamide | 30 |

They are refused by default. With the opt-in (`allow_analogs`, as for GAFF2's analog terms) they are zero, one warning
each, and labelled on their line (`MISSING from the .frc file: set to zero`). msi2lmp stops on the same first missing
term, unless `-ignore`, which zeroes them silently.

**Reference check: passed** (`tests/test_pcff.py`). MolForge's data and parameter files and msi2lmp's data file for
the same types, charges and coordinates are evaluated in LAMMPS term by term:

- bonds;
- angles with bond-bond and bond-angle;
- dihedrals with their cross terms;
- impropers with angle-angle;
- 9-6 LJ;
- Coulomb.

msi2lmp was built from the same commit with WinLibs gcc (`tools/msi2lmp/`, GPL-2.0, a separate program). Its output
matches LAMMPS's own reference data files for the seven class II tests number for number.

- **PCFF**, typed by MolForge from SMILES: 17 molecules: methanol, ethanol, dimethyl disulfide,
  diethylamine, toluene, phenol, aniline, pyridine, propene, ethanethiol, water, benzene, ethane, and acetone, acetic
  acid, ethyl acetate and N-methylacetamide with the opt-in. Every term agrees within 5×10⁻⁵ kcal/mol.
- **Materials Studio-typed references** (`tools/msi2lmp/test`, class2b): ethane, benzene, naphthalene, water, H₂–H₂O
  and the 88-atom hydroxyapatite crystal agree within 2×10⁻⁴.
- **COMPASS (published)**, on the class2a references (ethane, benzene, naphthalene, hydrogen): exact.
- **Typing against Materials Studio.** MolForge's types give the same energy in every term as Materials Studio's
  types, with the same geometry and charges (< 10⁻⁶ kcal/mol), for ethane, benzene, naphthalene, water and H₂–H₂O. The
  names differ (`c3`/`hc` against `c`/`h`, `hw` against `h*`), but `pcff.frc` makes them equivalent for every term and
  has no entry for the specific types.

**Two msi2lmp problems found**, worked around in the check, not copied:

1. **Angle-angle equilibrium angles swapped (an upstream bug).** LAMMPS's `improper_class2.cpp` at this commit, and
   its manual, read θ₀₂ as angle I–J–L and θ₀₃ as K–J–L. msi2lmp writes K–J–L second and I–J–L third. That order
   matched the LAMMPS code of 2011: a 2011 mailing-list thread quotes the code pairing them that way and proposes the
   swap that LAMMPS has now. So msi2lmp's output gives the wrong reference angle whenever the two angles differ, as on
   an out-of-plane centre with three different neighbour types, such as an ester carbonyl.
   - MolForge writes what LAMMPS reads now.
   - The check undoes msi2lmp's swap and records its effect: up to 0.06 kcal/mol per molecule at the test
     geometries (aniline −0.059, toluene −0.034, ethanethiol +0.034).
2. **Out-of-plane angle-angle lookup.** msi2lmp looks these terms up with the equivalences only at print level 3 or
   higher (`GetParameters.c`). Without that it stops, as on diethylamine's `c2-na-c2-hn`. The check runs it with
   `-print 3`.

**Windows.** msi2lmp seeks in its input files, and on LF-only files the C runtime's text-mode positions are wrong. Its
inputs (the `.frc` copy, `.car` and `.mdf`) are therefore written with CRLF.

**Not yet:**

- **COMPASS typing.** There is no template file for it, so COMPASS takes typed `.car`/`.mdf` structures
  (`io/msi.read_car_mdf`) and assigns their parameters; `type()` explains.
- **Periodic `.car` cells.** Non-orthogonal cells (the hexagonal CNT test) are not read. *Done in step 4: the CNT test agrees with msi2lmp for PCFF and COMPASS.*
- **No class II liquid benchmark.** ADR-0022 asks for the msi2lmp check here, not a benchmark.

## As built: step 4, INTERFACE FF (PCFF-IFF) (2026-11-24)

**Data (§5).** INTERFACE FF 1.5 (`interface_ff_1_5.zip`) is downloaded on request from
bionanostructures.com, sha256-checked (`42b26c36…`; the `.frc` inside, `3ad5a1be…`), into `tools/frc/iff_1_5`.
It is installed with `plugins.get("pcff_iff").install(accept=True)`, or with `archive=` for a zip already
downloaded. The terms shown to the user are "not stated": neither the download page nor the archive gives a licence or
redistribution statement. MolForge bundles none of it. Every parameter file cites Heinz et al., Langmuir 2013, 29,
1754, and PCFF. The install extracts four things:

- `pcff_interface_v1_5.frc`;
- its templates, byte-identical to `pcff_templates.dat`;
- the documentation;
- the model database: 133 `.car`/`.mdf` structures of silica, clays, cement minerals, hydroxyapatite, calcium
  sulfates, fcc metals and PEO, typed and charged by IFF's authors.

**What the IFF file changes in PCFF**, entry by entry against LAMMPS's `pcff.frc`:

- **New:** 89 atom types, the entries of versions 3.2–3.5 (inorganic, plus IFF's own PEO types), with their bonds,
  angles, torsions and non-bond terms.
- **Re-fitted:** the nonbond entries of the fcc metals (Ag, Al, Au, Cu, Ni, Pb, Pd, Pt), of chloride (ε 0.305 → 0.32),
  and of water: `o*` r₀/ε 3.608/0.274 → 3.61/0.26, and the `h*–o*` bond increment 0.3991 → 0.41.
- **Everything else is identical** for PCFF's organic types, in every section. The exception is PCFF 4.0's phosphate
  `o-p`/`o-p-o` entries (2013), which IFF lacks.
- **Cross terms:** IFF adds **no** cross-term entry at all.

The IFF documentation (2.1) states the same: "metal parameters supercede the previous metal parameters … and some
organic parameters are updated … The atom types for new compounds and the atom types for (bio)organic compounds in the
original pcff have no overlap."

**The plugin** (`plugins/pcff.py`, `PcffIff`, family `iff`) uses PCFF's class II conventions.

- **Organic molecules** are typed by the templates and take IFF's parameters, so water is IFF's water.
- **Inorganic phases** come from the model database (`models()`, `load_model("SILICA/…")`). They keep their authors'
  types and charges; the record says "INTERFACE FF model charges (the .car file)", and a net charge other than zero
  is a warning.
- **Charge methods:** `increments` for organic molecules, `model` for inorganic phases.

**Zero by design** (user, 2026-11-24: "zero-by-design for IFF types is fine"). For IFF's own types, missing cross
terms and out-of-plane terms are zero. Each is an `info` issue and is labelled on its line in the parameter file. The
evidence:

- the IFF authors' class II data files (`SILICA/*.lammps05`) write every cross term as zero;
- their readme runs msi2lmp with "Warnings can be ignored" (the old msi2lmp writes a missing term as zero).

Bonds, angles, torsions and non-bond terms are never zeroed. Gaps among PCFF's own types stay refused by default (step
3).

**Combination PCFF + PCFF-IFF** (§4), with IFF's statement as the citation and sixthpower mixing:

- The box takes IFF's force-field record (`Combination.main`).
- Its condition is checked when the box is built (`Combination.verify`, in `build.packmol.pack`): a PCFF molecule is
  allowed only where `pcff_interface_v1_5.frc` gives it the same parameters and charges.
- A PCFF ethanol joins IFF water. A PCFF-typed water is refused, naming `o*` and the charges, with the fix "type it
  with PCFF-IFF".

**Cells.** `.car` cells are now read in every shape, as msi2lmp builds them (`io/msi.cell_from_parameters`: a along
x, b in the xy plane). Two kinds of file are refused:

- symmetry other than P1 (the eight `*_Fm3m` metal cells; their P1 cells are given);
- four IFF model pairs whose `.mdf` lists more atoms than the `.car`:
  - `c3s_040_surface` (986/972);
  - `c3a_010_surface_hydrated_large` (3834/3816);
  - `hap_001_pH14_PO4` (2817/2816);
  - `silica_Q3_amorph_4_7OH_0pct_ion` (2934/2928).

**Reference check: passed.** All 121 readable models were checked:

| Folder | Models | Agree with msi2lmp |
|---|---|---|
| Silica | 23 | 23 |
| Clay minerals | 24 | 24 |
| Cement minerals | 26 | 26 |
| Hydroxyapatite | 19 | 19 |
| Calcium sulfates | 3 | 3 |
| fcc metals (P1) | 24 | 24 |
| PEO | 2 | 2 |

- **msi2lmp:** MolForge's data and parameter files and msi2lmp's (`-ignore`, which zeroes as IFF does) agree in
  every term within **2.6×10⁻⁵ kcal/mol**.
- **The IFF authors' own data files:** the 16 class II silica files that LAMMPS can read agree with MolForge within
  9×10⁻⁴ kcal/mol, on totals near 1.8×10⁵. That residue is the 6-decimal coordinates of MolForge's data file; the
  authors' files have 9. Three of the authors' files do not run in LAMMPS at all:
  - `Q3_4_7OH_27pct_ion`: pair coefficients are missing;
  - `Q3_Q4_2_4OH_15pct` and `_30pct`: an improper names atom 2689 in a 2100-atom file.

**The check** (`msi2lmp_check`) gained three fixes:

- **Same coordinates.** Both programs read the same rounded coordinates, so no pair sits within 10⁻⁶ Å of the
  Coulomb cutoff in only one file.
- **Cutoff.** Periodic cells use 9.8765 Å; a round number can equal a lattice length, and LAMMPS's ghosts cover any
  cell.
- **Supercells for small cells.** A cell narrower than twice the cutoff is checked as a supercell
  (`model.system.supercell`, bonds across the boundary rejoined). LAMMPS excludes 1-2 and 1-3 pairs only for images
  within half a box length, so in a small tilted cell the result depends on the wrapping. Quartz's unit cell disagreed
  by 103 kcal/mol until checked as 5×5×4. 63 of the 121 models were checked as supercells.

LAMMPS's hexagonal CNT reference (step 3's "not yet") now agrees with msi2lmp for PCFF and COMPASS.

**The missing PCFF cross terms (asked 2026-11-24).** No openly available file supplies them:

- IFF's `.frc` has PCFF's cross-term tables unchanged (or one entry shorter).
- MolSSI SEAMM's `pcff2018.frc` has the same entry counts.
- `pcff.frc`'s own fallback (`cff91_auto`) defines no cross-term sections: only bond increments, quadratic bonds and
  angles, `torsion_1` and out-of-plane terms. Those sections would supply the two refused valence terms (`c3-ct`
  1.40 Å, `c=1-n=` 1.26 Å, Shi's "automatic parameter assignment"), but msi2lmp does not read them for class II, so
  there is no reference to check them against.

What remains is a QM fit of class II cross terms (research-level) or Materials Studio's commercial file.

**Not yet:**

- **The GUI.** The Force Field view offers GAFF2/GAFF only. OPLS-AA, PCFF, COMPASS and PCFF-IFF are API-only so far.
- **CVFF-IFF** and **CHARMM-IFF** (CHARMM-IFF deferred, decision 2).

## As built: the interface builder (2026-11-24)

`build/interface.build_interface(slab, specs, density_g_cm3= | thickness=, gap=2.5)` packs molecules against a typed
periodic slab, such as an IFF model (`load_model(..., reps=(3, 3, 1))` for a supercell).

**Geometry: the periodic sandwich.** The slab keeps its in-plane lattice (a, b, tilted or not), and c becomes
perpendicular. The molecules fill the layer between the slab's top face and its periodic image, so both faces are
wetted, and there is no vacuum and no slab Ewald correction.

**Refused:**

- a slab bonded across c, since a bulk crystal has no surface (quartz's unit cell, for example);
- a slab with less than 5 Å of empty c. An ionic crystal shows no bonds across c, and cutting it gives a termination
  and ion distribution that are not the model's; IFF provides `*_surface` / `*_single_layer` models for this. The
  user may cut it anyway with `allow_cleave=True`, which is recorded.

**Packing.** The slab is unwrapped along c with its bonded groups whole, and the largest empty range of c is put at
the boundary. Packmol fills the in-plane rectangle, which is a fundamental domain of the 2-D lattice. On a tilted cell
the rectangle keeps half the tolerance from its y faces, because Packmol's periodic images are rectangular. Contacts
are then checked against every atom and its images in the true cell.

The force-field record and the mixing guard are `pack`'s, now shared as `packmol.combine_forcefields`.

**Barostat.** An interface box's NPT stages couple z only (`fix npt … z P P Pdamp`), because an isotropic barostat
would strain the crystal in its plane. The protocol context key `barostat` (`workflow.barostat_for`) sets this for the
NPT stage, the property heat-equilibrate stage and the Tg ladder.

**Check:** IFF silica (Q3, 0 % ionised, 2184 atoms) with 800 PCFF-IFF waters, packed at 1.00 g/cm³ (a 20.6 Å layer
over 1162.6 Å², closest contact 2.18 Å). In local LAMMPS:

- **Minimisation:** −169,313 → −186,902 kcal/mol (621 steps).
- **NVT, 10 ps:** runs, but at fixed volume the water stays liquid near the top face (about 1.0–1.2 g/cm³) and leaves
  a low-density region (about 0.6) below the slab image. Packing at the nominal density leaves the gaps (2 × 2.5 Å)
  empty.
- **NPT on z, 20 ps (298 K, 1 atm):** the height relaxes 51.5 → 45.2 Å within 2 ps and holds; the water is layered at
  the surface and averages 1.02 g/cm³ in the middle of the layer.

No atoms were lost. The only warning is "Inconsistent image flags", which a slab bonded through x and y always gives;
msi2lmp's files give it too. This is a check that the box runs, not an equilibration: Pzz still averaged about
−1,300 ± 500 atm over the 20 ps.

Also built: a tilted in-plane cell, tobermorite 3×3×1 (xy = −12.2 Å), cleaved explicitly, with 150 waters (closest
contact 2.02 Å).

## As built: step 5, ML and many-body potentials (2026-11-24)

**User decisions (2026-11-24):**

- MACE runs locally through ASE now; MACE on the cluster comes later.
- Foundation models: MACE-MP-0b3 and MACE-MPA-0 (MIT), MACE-OFF24 and MACE-OMAT-0 (ASL), and the user's own files.
- Local runs: single point, relaxation and short MD.
- Then every plugin goes into the GUI.

**What the builds can run.** Neither this machine's LAMMPS (29Aug2024) nor the cluster's (29Aug2024, read from the
profile file) has a `mace`, `nequip` or `deepmd` style, or the PYTHON package that `mliap unified` needs. Both have
SNAP, POD, UF3, EAM, MEAM, Tersoff and ReaxFF. ML-PACE (ACE) is on the cluster only.

**The Potential Manager** (ADR-0017, built here; `core/potentials/`):

- **Library.** `library.add(files)` copies a potential into `~/.molforge/potentials/<sha256>/` with `potential.toml`.
  The identity is the file's sha256, or a hash of the files' names and hashes for multi-file kinds; options such as
  MEAM's entries are part of it.
- **What a format declares** is read from it: elements, cutoff, and units and citation from LAMMPS's `# DATE: …
  UNITS: … CONTRIBUTOR: … CITATION: …` header line.
- **Restricted licences.** A potential under a restricting licence is added only with `accept=True`. The acceptance
  date is recorded and repeated in every parameter include and run record.
- **Kinds** (`kinds.py`), each with its packages, styles and LAMMPS lines:
  - EAM (funcfl, setfl, Finnis–Sinclair);
  - SNAP, with the optional `.snap` definition: a ZBL core repulsion it overlays is written as `hybrid/overlay zbl
    … snap`, with `zbl` coefficients from each element's atomic number, checked against the file's;
  - ACE (`pace`);
  - Tersoff;
  - MEAM: a parameter file is written for particular library entries, which neither file records, so the import
    names them (`entries=["Si", "C"]`);
  - ReaxFF, in units real, with `fix qeq/reaxff` and atom style charge;
  - MACE, read in the MACE environment: atomic numbers, `r_max`, dtype.
- **Foundation models** (`CATALOG`), downloaded on request and checked against a pin:

  | Model | Size | Licence | Pin |
  |---|---|---|---|
  | MP-0b3 medium | 79 MB | MIT | sha256, measured here |
  | MPA-0 medium | 79 MB | MIT | sha256, measured here |
  | OMAT-0 small | 68 MB | ASL | sha256 (GitHub's digest) |
  | OMAT-0 medium | 79 MB | ASL | none published: recorded at first download, noted |
  | OFF24 medium | 18 MB | ASL | git blob hash, at commit 91a78c5 of ACEsuit/mace-off |

  ASL: "free to use them for academic purpose, but not for commercial purposes". MolForge downloaded no ASL model:
  that is the user's acceptance to give.

**The force-field side** (`ff/plugins/mlip.py`, plugin `potential`, family `mlip`):

- **Typing.** `assign(system, potential)` gives one atom type per element and no topology types. Charges are zero,
  or equilibrated each step for ReaxFF.
- **Mixing guard.** A potential with classical molecules has no combination and is refused. Two potentials in one
  box are refused in `combine_forcefields`.
- **Checks:**
  - elements;
  - units;
  - build: a missing package or style is an error naming it, for example "lacks the PYTHON package … MACE runs
    locally through ASE";
  - a cell narrower than twice the cutoff (noted);
  - GPU memory for local MACE.
- **`write_lammps`** writes the data file (atomic or charge), the include (`pair_style`/`pair_coeff` and a header
  with every file's sha256, the source, citation and licence), and the potential's files beside it.
- **Project.** `workflow.write_project_files` and `job_inputs` carry the potential's files into jobs and bundles; a
  bundle is flat, so the files sit beside the include.
- **Protocols.** `nonbonded.choose` makes no cutoff, mixing, tail or kspace choice for a potential. Protocol stages
  convert to the box's units in the LAMMPS line (`timestep $(v_s2_timestep*0.001)`, P atm → bar, ftol kcal/mol/Å →
  eV/Å), so a metal-units box runs the standard minimise → NVT → NPT protocol and its script reads back unchanged.
  Real-units scripts are byte-identical to before. Property stages are written for real units and refuse others.

**Local ASE runs** (`ase_run.py`; `ase_worker.py` runs in the MACE environment as a separate process):

- tasks: single point; relaxation (positions, or positions and cell, FIRE/BFGS); short MD (NVT Langevin, NPT
  Berendsen);
- engines: MACE (`MACECalculator`), and EAM through ASE's EAM;
- dtype: float64 for single points and relaxations, float32 for MD;
- each run folder keeps `run.json`: the potential, its licence and acceptance, device, dtype, task, parameters and
  result.

**References: all passed.**

| Kind | MolForge | Reference |
|---|---|---|
| SNAP + ZBL (Ta06A, bcc Ta, 128 atoms) | −1517.000964 eV | LAMMPS `examples/snap` log −1517.00096 |
| MEAM (Si–C, `examples/meam`) | −636.38118 eV | log −636.38121 |
| ReaxFF (RDX, `examples/reaxff`) | −1884.30808 kcal/mol | log −1884.3081 |
| Tersoff (Si diamond) | −4.6304 eV/atom | Tersoff 1988: 4.63 |
| EAM (Mishin Cu, fcc 3.615 Å) | −3.540218 eV/atom | Mishin 2001: 3.54 |
| EAM in ASE | equal to LAMMPS within 6×10⁻¹¹ eV | |
| MACE-MP-0b3: Si relaxed with its cell | a = 5.471 Å, −5.384 eV/atom | PBE ≈ 5.47 Å (experiment 5.431) |

- **ACE** is refused on this machine, naming ML-PACE; the cluster has it.
- **The standard protocol with EAM Cu in metal units** (NVT then NPT at 300 K, 1 atm) gives 8.79–8.83 g/cm³. Mishin
  Cu at 300 K should be about 8.83 (a ≈ 3.628 Å); experiment is 8.93.

**GPU memory of local MACE**, measured on the RTX 4050 (6 GB) with MP-0b3 medium:

| Water | float64 single point | float32 MD |
|---|---|---|
| 192 atoms | 2.6 GB, 1.9 s | 1.3 GB, 0.48 s per step |
| 768 atoms | 10.1 GB, 24 s | 5.0 GB, 6.7 s per step |

At 768 atoms the run spills into shared memory and slows about tenfold. Memory follows the number of atom pairs
within r_max: 0.143 MiB per pair in float64 and 0.072 in float32. The check warns above 4.5 GB. In practice, local
MACE suits up to about 300 atoms of dense liquid in float64, or about 600 in float32; more needs the CPU, the cluster
(later), or cuEquivariance (not installed).

**Not yet:**

- **MACE on the cluster:** a build with `mliap unified` (PYTHON + KOKKOS CUDA) or ASE jobs; the user's decision,
  later.
- **POD, UF3, HDNNP, RANN, tabulated and other kinds:** both builds have their styles; each is added as a kind with a
  reference.
- **The GUI** (next, by the user's order).

## As built: every plugin in the GUI (2026-11-24)

The user's order was step 5, then everything in the GUI.

**Force Field page.** **Force field** lists every plugin (`core/ff/choices.py`, Qt-free and tested): GAFF2, GAFF,
OPLS-AA, PCFF, PCFF-IFF, COMPASS (published) and ML / many-body potential. Each choice sets the rest of the page:

- its charge methods (OPLS-AA's non-native RESP/CHELPG only behind a labelled option);
- its opt-in: GAFF's equivalent and analog terms, or class II's "Set missing cross terms to zero (labelled)";
- the QM controls, shown only where QM charges apply;
- a potential picker with the Potential Manager;
- **Install…**, which shows the source's terms and downloads only on acceptance.

GAFF keeps its path (chains, QM bundles, cost question); every other plugin types through `workflow.parametrize`,
which now returns the native charges of class II and IFF with the typing. A typed `.car`/`.mdf` keeps its types and
charges. A potential types the structure, or the packed box when there is one.

**Build.** New entries:

- **Import Typed Structure (.car/.mdf)…**, choosing PCFF, PCFF-IFF or COMPASS for the file's types;
- **INTERFACE FF Model…**: the model database with a filter and a supercell;
- **Build Interface…**: the slab with a SMILES molecule typed by the slab's force field; density or thickness, gap,
  explicit cleave;
- **Use Structure as Box**: a periodic typed structure is its own box.

**Pack Box.** Its force-field list comes from the installed plugins. The charges follow the force field. The mixing
check is the core's guard (PCFF + PCFF-IFF allowed, PCFF + GAFF2 refused). With a potential, Pack Box packs the
molecules and gives the box the potential.

**Potentials.** The **Potential Manager** imports files (asking for MEAM's entries) and downloads foundation models
(a licence checkbox for ASL ones). **Run › Run with ML Potential Here (ASE)…** runs a single point, relaxation or
short MD, with the memory and licence checks shown first. Results go to `runs/ase-…/`.

**Protocols.** A potential box's parameter file is `<name>.potential.in` (`workflow.params_name`); its files travel
with jobs and bundles.

**Fixed while taking the manual's pictures:**

- `build/interface.unwrap_slab` unwrapped the bonded network along a and b too. A network periodic in the plane then
  walked several cells away, harmless to LAMMPS (it remaps) but wrong in the viewport and in image flags. Only c is
  unwrapped now (tested).
- The potential picker showed clipped labels.

**Tests:** `tests/test_gui_plugins.py` (5) passes, and the existing GUI tests pass unchanged (41). The manual's
chapter 4 has §4.11–4.13 with pictures from the real window (`scripts/manual_shots.py --part 4b`).


## As built: more potential kinds (2026-11-25)

The user asked for the other potential kinds after the GUI. Eight more kinds, each read from its own format
(`core/potentials/kinds.py`), with its package and styles checked against the build:

| Kind | Files | What the import states, where the format does not |
|---|---|---|
| POD (`pod`, ML-POD) | parameter `*param*.pod` and coefficient file | nothing; environment-adaptive POD (more than one environment cluster, needing fitpod's projection matrix and centroids) is refused |
| UF3 (`uf3 2` or `uf3 3`, ML-UF3) | one file in LAMMPS's combined format (`#UF3 POT UNITS: …` before each 2B/3B block) | nothing; a missing 2B pair is an error |
| RANN (`rann`, ML-RANN) | one `.rann` file | nothing; a warning goes with every use (below) |
| HDNNP (`hdnnp`, ML-HDNNP) | n2p2's `input.nn`, `scaling.data`, `weights.<Z>.data` per element | the network's length and energy units (n2p2 does not record them); `maxew` 0 by default: LAMMPS stops at the first extrapolation warning |
| ML-IAP (`mliap`, ML-IAP) | `.model` and `.descriptor`, and optionally the `.mliap` definition | the model type (linear or quadratic) when there is no definition and no `NET` line; the definition's ZBL overlay is kept as for SNAP |
| Tabulated pair (`table linear N`) | one `.table` file | which element pair each section is for, unless its keyword is two element symbols (`WHe`, `He_He`), which is read as that pair and noted |
| Stillinger-Weber (`sw`, MANYBODY) | one `.sw` file | nothing |
| Vashishta (`vashishta`, MANYBODY) | one `.vashishta` file | nothing |

The SNAP definition reader became shared (`definition_text`, `zbl_overlay`, `with_zbl`), so ML-IAP gets the same ZBL
handling and checks. Python ML-IAP models (`mliappy`, `.pt`) need the PYTHON package, which neither build has, and
are refused.

**Where they run.** This PC's build has every one of these packages. The cluster's (read from the saved profile, no
connection) has all but ML-HDNNP, so HDNNP runs on this PC only; a cluster bundle with an HDNNP box is refused,
naming the package.

**Checks** (`tests/test_potentials.py`), on each example's own structure as LAMMPS builds it (`write_data`), against
the log LAMMPS ships with the example, within its printed digits:

| Case | MolForge | Example log |
|---|---|---|
| POD Ta, bcc, 128 atoms (eV/atom) | -11.8429711 | -11.842971 |
| POD InP, 512 atoms | -4.83927774 | -4.8392777 |
| UF3 Nb, 128 atoms | -4.42568322 | -4.4256832 |
| HDNNP, 360 waters (eV, total) | -750069.4788 | -750069.48 |
| ML-IAP linear + ZBL, Ta06A | -11.85157003 | -11.85157 |
| ML-IAP nn + ZBL, Ta06A | -11.85157003 | -11.85157 |
| ML-IAP nn, Cu | -4.09355811 | -4.0935581 |
| ML-IAP nn on so3, Si | -3.83763740 | -3.8376374 |
| ML-IAP explicit multi-element + ZBL, InP | -3.48057936 | -3.4805794 |
| ML-IAP quadratic + ZBL, W | -1.16027282 | -1.1602728 |
| Vashishta InP, 8 atoms (eV, total) | -24.63395818 | -24.633958 |
| Vashishta SiO2, 576 atoms (eV, total) | -5280.87503 | -5280.875 |
| Stillinger-Weber Si, a = 5.431 Å | -4.33660000 | -4.3366 (2ε, Stillinger and Weber 1985) |

The HDNNP case runs with MolForge's strict default (`maxew 0`), so it raised no extrapolation warning. A tabulated
Lennard-Jones pair (20000 rows) reproduces the analytic sum over 46 atoms within 3e-7 eV.

**RANN.** The example's `TiZr_2.rann` is not a usable reference. Its energy, about -1616 eV/atom, moves by 0.4 eV when
the coordinates are rounded to 6 decimals and by 0.6 eV under a random 1e-6 Å displacement. A 2×2×2 replica is 1.5 eV
off eight times the cell. `Ti.rann` behaves, but LAMMPS's `pair rann` (29 Aug 2024, the version on this PC and on the
cluster) still gives energies that depend on settings that must not matter:

- **Cell size.** A perfect hcp Ti crystal gives -4.92891, -4.93024 and -4.93071 eV/atom in 4×4×4, 6×6×6 and 8×8×8
  cells (all but the first wider than twice the 8 Å cutoff).
- **Neighbour skin.** -4.930627 eV/atom with a skin of 0.3 or 1 Å, -4.930710 with 2 Å, -4.930669 with 4 Å.

None of the RANN files states a citation or a reference value. So the check is that MolForge's include and LAMMPS's own
pair lines give the same energy on the same data file.

**RANN cause (2026-11-25, `docs/upstream/lammps-rann/`).**
- **Unequal atoms.** In a 4×4×4 cell, 248 of 256 equivalent atoms sit at -4.93131 eV and 8 at -4.87658 or -4.81726.
- **Translation.** A rigid translation by (0.1, 0.2, 0.3) Å changes the total by 1.95 eV and leaves 72 atoms off.
- **Cause.** In `PairRANN::screening` the two right-angle tests (`rik+rjk<=rij`, `rik+rij<=rjk`) and the sign of the
  ellipse denominator `Cd`, which is exactly 0 at a right angle, are rounded separately. A triple can pass the tests
  with `Cd` ≥ 0, giving C → −∞, and neighbour k is dropped as fully screened. Also, a dropped atom no longer screens
  later pairs, which makes the result depend on the neighbour order and so on the skin.
- **Replay.** A NumPy replay of the arithmetic puts the 256 atoms in 4 screened environments, and the energies follow
  them. The RANN developers' fork (ranndip/ML-RANN 8e456cd, 2024-11-11) uses a 1e-13 tolerance, `Sik = 0` and no
  masking. Its logic gives 1 environment.
- **Releases.** The bundled code is identical from stable_23Jun2022 to stable_22Jul2025_update6. ML-RANN left LAMMPS
  in July 2026 (PR #5090).
- **What MolForge does.** The warning now names the cause and the fork, and the matsci.org post is in that folder. A
  cluster environment built with the fork would be the way to run RANN.

**GUI.** **Import Files…** asks for what a format does not record: HDNNP's units, an ML-IAP model type, a table's
element pairs, as for MEAM's entries; tested in `tests/test_gui_plugins.py`.
