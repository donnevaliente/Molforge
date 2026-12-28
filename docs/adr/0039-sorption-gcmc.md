# ADR-0039: Sorption by grand-canonical Monte Carlo (isotherms, Henry constants, heats of adsorption)

**Status:** Accepted 2026-12-10: the user took the recommended option of each question (*Answers*, at the end).
Proposed 2026-12-10. Roadmap 8.3 (`docs/roadmap.md`). It also provides the engine for 7.4 (water uptake,
gas solubility) and 7.5 (gas permeability). Nothing here is built until the questions at the end are answered.

## Context

**What a researcher wants from it:**
- **Adsorption isotherms:** loading against pressure at a temperature, for a gas in a porous crystal or on a surface,
  compared with a measured isotherm.
- **The low-pressure end:** the Henry constant and the heat of adsorption at zero loading.
- **Heats of adsorption:** the isosteric heat along the isotherm.
- **Where the molecules sit:** the adsorption sites, from a density map of the sorbate's centres.
- **Uptake by a polymer or a network:** water at a relative humidity, or a gas's solubility. The host swells, so it
  cannot be held rigid.

**What exists that this reuses:**
- **Crystals and surfaces (ADR-0035, ADR-0037):** any CIF read into a periodic cell, supercells, graphite slabs and
  the cellulose crystal.
- **Typing and data files:** GAFF2/RESP, TIP3P, AMBER-IFF; the `molecule` templates `fix bond/react` already writes.
- **Replica networks and the property modules (ADR-0028):** the feasibility check, the noise pilot, re-analysis
  versions and the Property panel.
- **The analysis pipeline (ADR-0026):** a 3D histogram of positions, which becomes the site map.
- **LAMMPS's MC package, here and on the cluster:**
  - Checked in this build (29 Aug 2024) on 2026-12-10: `fix gcmc`, `fix widom` and `fix atom/swap` are present, and
    so are `fix rigid/nvt/small` and `fix shake`. The cluster build lists the MC package (STATE.md).

**What the engines can and cannot do.** Checked 2026-12-10 against the error strings in this build's
`liblammps.dll` and the `stable_29Aug2024` source of `src/MC/fix_gcmc.cpp`:
1. **`fix gcmc` takes a pressure and one constant fugacity coefficient.** It does not compute the fugacity, so
   MolForge must supply it.
2. **`full_energy` switches on by itself in most MolForge set-ups.**
   - It switches on with any k-space style, with `pair hybrid` or `eam`, with a pair style that has no `single()`,
     and with tail corrections (`pair_modify tail yes`, MolForge's bulk default).
   - With it, every move recomputes the whole system's energy.
3. **Molecule MC moves with `full_energy` are serial.**
   - The source refuses `full_energy` with molecule translation or rotation moves (`movemode == MOVEMOL`) on more
     than one MPI process.
   - A rigid host's CO₂ or water isotherm, which needs those moves, therefore runs each point on one core.
   - Allowed on many cores:
     - insertion and deletion of molecules alone (no MC moves);
     - single-site sorbates (TraPPE-UA CH₄), whose moves are atom moves.
   - `fix widom` has the same one-process limit for molecules under `full_energy`.
4. **`fix gcmc` with `rigid` or `shake` refuses MC moves.**
   - In hybrid MC/MD, GCMC only inserts and deletes; the MD moves the molecules.
5. **`fix gcmc` has no configurational-bias insertion.**
   - Small, rigid sorbates (CH₄, CO₂, N₂, H₂O) are inserted well.
   - Chain molecules (n-alkanes beyond propane, alcohols) would be inefficient.
6. **RASPA3** (Ran et al. 2024, J. Chem. Phys. 161, 114106; conda-forge 3.1.0 for Windows, Linux and macOS) is
   MIT-licensed. RASPA2 is GPL.
   - It is the field's standard code for rigid porous crystals.
   - It has configurational-bias and fractional-component moves, incremental Ewald and Widom insertion.
   - It runs MD as well as MC.
   - It would be a second engine, with its own input and force-field formats. MolForge's GAFF2, IFF and crosslinked
     networks (bonded terms, `fix bond/react` topologies) would have to be translated into those formats and
     checked against LAMMPS before any swelling-host result could be trusted.

**Three cautions:**
1. **Measured isotherms report excess adsorption.** GCMC counts every molecule in the cell (absolute). The two
   differ by the bulk gas density times the pore volume, which matters above a few bar.
   - The pore volume is the helium void fraction: a Widom insertion of helium at 298 K (Myers and Monson 2002,
     Langmuir 18, 10261–10273).
2. **The fugacity is not the pressure.**
   - At 1 bar the difference is under 1 % for CH₄, CO₂ and N₂.
   - At 10–50 bar it reaches several percent to tens of percent, and an isotherm built on the pressure is wrong
     by that much.
3. **Water's relative humidity must be measured against the model's own saturated liquid.**
   - TIP3P's vapour pressure is not water's.
   - Putting the experimental saturation pressure into a TIP3P simulation sets a different chemical potential than
     the stated humidity. It can make a 50 % humidity run condense, or stay dry.

## Decision (proposed)

### 1. Engine (⚑ a)

- **LAMMPS `fix gcmc` and `fix widom` for every host now.**
- **Rigid hosts** (crystals, slabs) run as **pure Monte Carlo**:
  - no integrator, and framework–framework interactions excluded from the neighbour list;
  - sorbates are inserted, deleted, translated and rotated whole from their `molecule` template, so their geometry
    never changes. This also avoids SHAKE's trouble with linear CO₂.
  - Charged sorbates run on one core per point (Context 3). CH₄ runs in parallel.
  - The dispersion treatment (cutoff, tail or not) is the sorbate and framework force fields' own, as their
    papers state it. Tail corrections force `full_energy` and are noted in the label.
- **Flexible hosts** (polymers, networks) run **hybrid MC/MD**: GCMC insertions and deletions between MD steps, so
  the host can swell.
  - Water is held by `shake` (`fix gcmc ... shake`) and the whole box by one `fix npt`. This avoids putting a
    second barostat on rigid bodies.
  - Insertion and deletion alone are allowed on many cores (Context 3), so the MD keeps the usual core rule.
  - Whether LAMMPS treats SHAKE-held, GCMC-inserted water correctly under NPT is the first thing the tests check.
  - CO₂ in a swelling host (linear, which SHAKE cannot hold) is left out of this ADR.
- **RASPA3 is a later option for rigid porous crystals** (MOFs, once Dreiding/UFF arrive in 8.7). It would run as a
  separate program and be checked against the LAMMPS route on the validation case.

### 2. The sorption module (`sorption`)

- **Inputs:** host, sorbate, temperature, a pressure list (or humidity list for water), cycles, replicas.
- **Outputs at each point:**
  - absolute loading (molecules per cell, mol/kg, mmol/g, cm³(STP)/g) and the excess loading (§4), each with its SE;
  - acceptance rates of insertion, deletion, translation and rotation;
  - the isosteric heat by the fluctuation formula (Nicholson and Parsonage 1982, *Computer Simulation and the Statistical
    Mechanics of Adsorption*; edition and page to be checked):
    q_st = RT − (⟨UN⟩ − ⟨U⟩⟨N⟩)/(⟨N²⟩ − ⟨N⟩²).
- **Henry constant and zero-loading heat:** Widom insertion (`fix widom`) into the empty host, with its SE.
- **Fits (offered, labelled as fits):** Langmuir and dual-site Langmuir to the isotherm, with their parameters and
  residuals.
- **The site map:** the sorbate centres' 3D density from the saved frames, in Analyze, with the densest sites listed.
- **Statistics:** the standing rules.
  - Drop the first 25 % of cycles. Block-averaged SE within each run.
  - 3 replicas (independent seeds on a rigid host; separate networks on a flexible one, the replica-network rule).
  - A drift check: the two halves of production must agree within 2 SE, or the point is labelled "not equilibrated".

### 3. Feasibility (ADR-0028)

- **A short pilot at the highest and lowest pressures, run here.** It measures the insertion and deletion
  acceptance, the time for N to forget its start, and the cost per cycle.
- **Prediction:** each point's SE for the planned cycles, then the ADR-0028 thresholds on the loading
  (≥ 4 SE resolvable, 2–4 marginal, < 2 needs confirmation).
- **Refusals and offers:**
  - If the lowest pressure holds fewer than about one molecule per cell on average, the module says the point is
    in the Henry regime and offers the Widom route instead.
  - If the insertion acceptance is below 10⁻⁵ (a dense glassy host), it warns before any SUs are spent.

### 4. Sorbates, fugacity and excess (⚑ c, ⚑ d)

- **A sorbate library with published models only:**
  - CH₄ TraPPE-UA (Martin and Siepmann 1998, J. Phys. Chem. B 102, 2569);
  - CO₂ and N₂ TraPPE (Potoff and Siepmann 2001, AIChE J. 47, 1676; to be checked against the article). N₂'s massless centre charge needs checking in
    LAMMPS's templates; the test says how it is handled;
  - water TIP3P (shipped);
  - helium for the void fraction (a cited LJ model, chosen to match the void-fraction reference used);
  - a user-supplied rigid molecule typed by MolForge's usual route, labelled.
- **Fugacity:** the Peng–Robinson equation of state with critical constants and acentric factors from a cited table
  (Poling, Prausnitz and O'Connell, *The Properties of Gases and Liquids*, 5th ed., Appendix A; to be checked
  against the book, or NIST values used instead, each cited).
  - The fugacity coefficient used at each point is shown.
  - Pure gases first. Mixtures (one `fix gcmc` per species) come after the pure-gas validation.
- **Water at a relative humidity (⚑ d):**
  - The saturated chemical potential is the model's own: Widom insertion into TIP3P bulk liquid at the same
    temperature, run once per temperature and stored.
  - Humidity h then sets μ = μ_sat + kT ln h, and the label says so.
  - **μ_sat must carry its SE, and the SE is propagated:** δh/h ≈ δμ/kT. At 298 K, 0.06 kcal/mol is 10 % of the
    humidity and 0.2 kcal/mol is 40 %.
  - Insertion into a dense hydrogen-bonded liquid converges slowly, so above 10 % humidity uncertainty the module
    warns and offers the fallback.
  - **Fallback:** a published TIP3P saturation property (vapour pressure or self-solvation free energy at that
    temperature), collected with its source and labelled.
- **Excess loading:** absolute loading minus the bulk gas density (from the same equation of state) times the helium
  pore volume. Both are reported, and the excess is the one laid beside a measured isotherm.

### 5. Cluster bundles (⚑ f)

- **Packing:** a rigid host's charged-sorbate points and replicas are independent one-core runs (Context 3), packed one per core into
  a single 8-, 16- or 32-core job on the `single` partition, which charges per core-hour. Each pack names its
  allocation and shows its SUs, as every bundle does.
- **Small isotherms run here:** uncharged sorbates on small cells run here by default, as do the validation pilots.

### 6. Validation and worked examples (⚑ b, ⚑ e)

- **Rigid crystal: silicalite-1 (MFI, all-silica).**
  - The framework comes from the IZA structure database (the user's download, not shipped unless its terms allow
    it), as a 2 × 2 × 3 supercell (each width above twice the cutoff).
  - Framework model: TraPPE-zeo (Bai, Tsapatsis and Siepmann 2013, J. Phys. Chem. C 117, 24375): framework LJ and
    charges, a rigid framework, Lorentz–Berthelot mixing with TraPPE sorbates. It is added as a small force-field
    plugin, with each parameter cited.
  - **CH₄ at 300 K** (uncharged, the parallel path) and **CO₂ at 300 K** (charged, the serial path), from 0.1 to
    30 bar.
  - Compared with the experimental isotherms that the TraPPE-zeo paper compares against. I collect them with
    their sources; you check them, as for the transport references.
  - Also checked, if the paper reports them (to be confirmed when it is read): the Henry constants against the
    paper's, and the helium void fraction against its published value.
- **Flexible host: water uptake of the §13.7 EGDGE–HMDA network** (insertion and deletion only, SHAKE water, one `fix npt`,
  multi-core MD) at 30, 60 and 90 % humidity, 298 K, 3 networks,
  hybrid MC/MD.
  - It is compared with a measured equilibrium uptake only if one is found for this chemistry with a source.
    Otherwise it is reported as the model's result, with the swelling (volume change) beside it.
  - This is the first piece of 7.4.
- **Tests:**
  - an ideal gas in an empty box (⟨N⟩ = βfV; Widom's mean Boltzmann factor = 1);
  - a single LJ site in a cubic cage against direct numerical integration of its Boltzmann factor;
  - Peng–Robinson against tabulated fugacity coefficients;
  - excess = absolute − ρ_bulk·V_pore on a hand case;
  - the feasibility estimate against a short run.

### 7. Command line and window

- `molforge sorption <project> --sorbate co2 --T 300 --pressures 0.1,0.3,1,3,10,30 [--replicas 3] [--bundle]` and
  `molforge henry <project> --sorbate co2 --T 300`.
- **Build › Add Sorbate…** picks from the library.
- The **Property panel** gets a Sorption module: the isotherm (absolute and excess) with its error bars, a measured
  isotherm overlaid, the q_st curve and the site map.

## Alternatives

- **RASPA3 as the only engine:** faster on rigid crystals and with configurational bias. It runs MD too, but every
  MolForge host would have to be translated into its formats and re-validated against LAMMPS. The lab's interest
  (networks, water) is in the hosts LAMMPS already runs.
- **Both engines now:** twice the input writers, force-field translation and tests before any result. The second
  engine is better added when MOFs or chain sorbates need it.
- **Pressure instead of fugacity:** simpler, and wrong at high pressure. Refused.
- **Experimental saturation pressure for water:** easier to explain, and inconsistent with the model (caution 3).
  It can be offered as a labelled option if you want it.

## Consequences

- No new dependency for the recommended route (LAMMPS's MC package is in both builds).
- Charged sorbates on rigid hosts are slow in LAMMPS (serial, full-energy). The pilot measures it before any
  export, and the packing keeps the SU cost per point low. Hybrid runs (insertion and deletion only) are not
  restricted to one core.
- Chain sorbates and MOFs wait for RASPA3 (and 8.7).
- Out of scope for now: mixtures beyond the pure-gas validation, framework flexibility in crystals, and osmotic
  ensembles beyond hybrid MC/MD.

## Questions for the user

- **⚑ a Engine.**
  - **Recommended:** LAMMPS `fix gcmc`/`fix widom` for everything now: pure MC on rigid hosts, hybrid MC/MD on
    swelling ones. RASPA3 later, for rigid porous crystals (MOFs, chain sorbates).
  - Or: RASPA3 for rigid hosts and LAMMPS for flexible ones, both now.
  - Or: LAMMPS only, permanently.
- **⚑ b Validation crystal.**
  - **Recommended:** CH₄ and CO₂ in silicalite-1 with TraPPE-zeo, against the experimental isotherms the TraPPE-zeo
    paper uses. It needs the MFI CIF from the IZA database (a free download).
  - Or: gases on the graphite slab already built (fewer clean measurements).
  - Or: skip crystals and go straight to the polymer case.
- **⚑ c Sorbate library.**
  - **Recommended:** TraPPE CH₄, CO₂ and N₂, TIP3P water, helium for the void fraction, and user molecules labelled.
  - Or: add H₂, Ar or others now (name them).
- **⚑ d Fugacity and humidity.**
  - **Recommended:** Peng–Robinson with cited critical constants, and the humidity measured against the model's
    own saturated liquid.
  - Or: the experimental saturation pressure as the default (labelled).
- **⚑ e Flexible-host example.**
  - **Recommended:** water uptake of the §13.7 epoxy network at 30/60/90 % humidity in this ADR, as the start of
    7.4.
  - Or: a gas solubility in a polymer instead (which polymer and gas?).
  - Or: leave flexible hosts to a separate 7.4 ADR.
- **⚑ f Bundles.**
  - **Recommended:** serial points packed one per core into 8/16/32-core `single` jobs, on which allocation?
  - Or: one job per point.

## Answers (2026-12-10)

- **⚑ a:** LAMMPS first (`fix gcmc`/`fix widom`: pure MC on rigid hosts, hybrid MC/MD on swelling ones); RASPA3 can be
  added in a later version.
- **⚑ b:** CH₄ and CO₂ in silicalite-1 with TraPPE-zeo, against the experimental isotherms TraPPE-zeo uses.
- **⚑ c:** TraPPE CH₄, CO₂, N₂, TIP3P water, helium for the void fraction, user molecules labelled.
- **⚑ d:** Peng–Robinson with cited constants; humidity against the model's own saturated liquid, its SE propagated,
  a published TIP3P value as the fallback.
- **⚑ e:** water uptake of the §13.7 network at 30/60/90 % humidity, in this ADR, as the start of 7.4.
- **⚑ f:** one-core points packed one per core into 8/16/32-core `single` jobs; the user submits the bundles.

## As built (part 1, 2026-12-10)

- `core/sorption`: Peng–Robinson (`eos.py`), TraPPE CH₄/CO₂/N₂ read from the TraPPE site's parameter tables
  (`sorbates.py`), rigid hosts from any crystal file plus a per-element model file with its source
  (`framework.py`), `fix gcmc`/`fix widom` inputs as pure Monte Carlo (`inputs.py`), statistics (`analysis.py`),
  prepare/execute/finish (`run.py`), packed one-core bundles (`bundle.py`), and the steps the command line calls
  (`workflow.py`). Commands: `molforge sorption` (here, or `--bundle --cluster --account` after a pilot here),
  `molforge sorption-import`, `molforge henry` (helium: void fraction and pore volume).
- **Checked against exact answers** (`tests/test_sorption.py`, 21 tests):
  - Widom in an LJ cage against a grid-integrated Boltzmann factor: 0.96443 ± 0.00099 vs 0.96432.
  - GCMC in the same cage against βfV⟨W⟩, with translation moves on (three seeds, 40 000 steps): 4.673, 4.637,
    4.619 (± 0.04) vs 4.656. Ideal molecular CO₂ with rotations and translations: 6.747, 6.713, 6.613 (± 0.05–0.09)
    vs 6.675.
  - Tail corrections: ⟨W⟩ with `tail yes` 1.04685 ± 0.0020 vs grid × exp(−β·2e₁₂/V) = 1.04959.
  - Framework electrostatics (type exclusions, special bonds and Ewald together): one CO₂ among ±0.8 e ions,
    LAMMPS −1.35535 vs pymatgen's Ewald sum −1.35536 kcal/mol.
  - Peng–Robinson density against the NIST WebBook at 300 K, 1–31 bar: within 1.6 % for CO₂, 1.4 % for CH₄,
    0.7 % for N₂.
  - TraPPE CO₂ bulk gas at 20 bar: 7.21 ± 0.24 molecules vs the PR prediction of 7.53 (TraPPE is not PR).
- **Helium:** no built-in helium–framework values. A model file gives helium's framework terms under `cross` with
  their source, and the void fraction is refused without them. For silicalite, Talu and Myers (AIChE J. 2001, 47,
  1160) are reported to use He–O ε/k = 28.0 K, σ = 2.952 Å and a helium pore volume of 0.175 cm³/g. This comes from
  a search summary, not the paper, so it is still to be checked.
- **For the water step:** set the humidity through `pressure` with a fugacity coefficient of 1, using
  f_sat = ρ_liq·kT·exp(βμ_ex,liq), instead of `chemical_potential`. This avoids LAMMPS's thermal-wavelength
  convention and compares directly with a published TIP3P vapour pressure.

## As built (part 2, 2026-12-11)

- **TraPPE-zeo** read from the paper the user supplied (Bai, Tsapatsis and Siepmann, J. Phys. Chem. C 2013, 117,
  24375, Table 2): O ε/k_B = 53 K, σ = 3.30 Å, q = −0.75; Si ε/k_B = 22 K, σ = 2.3 Å, q = +1.50 (−2q_O). The
  subscripts give the fit's precision (±2 K, ±0.04 Å, ±0.02 e; ±2 K, ±0.1 Å). Methods from the same paper: 14 Å
  cutoff, analytic tail corrections, Ewald, Lorentz–Berthelot, rigid framework, MFI from van Koningsveld et al. 1987
  (Acta Cryst. B43, 127) in a 2 × 2 × 3 box. `checked=False` until the user confirms the transcription.
- **MFI structure:** the 1987 coordinates are not in the COD. COD 2300642 (2018 electron-diffraction refinement of
  calcined silicalite-1, public domain) has exactly the paper's cell (20.022 × 19.899 × 13.383 Å) and is used, as a
  P1 copy in `tests/fixtures/sorption/`. The IZA file is DLS-idealised with a different cell (20.090 × 19.738 ×
  13.142 Å) and is not used for this validation.
- **Cost:** in `fix gcmc`'s whole-system mode every trial rebuilds the neighbour list over the framework and redoes
  the k-space sum. In the 3456-atom silicalite box: CO₂ 1.46 s/step with Ewald, 0.88 with PPPM (both at 1e-5;
  20 trials per step); CH₄ (no k-space; tail corrections force the mode) 0.85 s/step. A zero neighbour skin saved
  ~15 % but was not adopted.
- **PPPM for charged hosts** (`kspace auto`). With the k-space parameters fixed, the energy of inserting CO₂ into
  silicalite agrees between PPPM 1e-5, Ewald 1e-5 and Ewald 1e-7 within 0.0004 kcal/mol (test). Letting LAMMPS
  size each static run separately had shown constant offsets of up to 1.67 kcal/mol. These came from the framework's
  large reciprocal energy changing with the parameters, not from the physics, and cannot occur inside one GCMC run.
  `run.kspace_probe` fixes the parameters for such comparisons and records a lone molecule's own k-space error
  (3e-5 kcal/mol for CO₂), warning above 0.01.
- **Bulk TraPPE CO₂** at 300 K and 20 bar: 0.873 ± 0.010 mol/L against Peng–Robinson's 0.905 (NIST about 0.90). It
  is explained by the model: TraPPE CO₂'s second virial coefficient, integrated here over distance and orientation,
  is −115 cm³/mol at 300 K, against about −121 for real CO₂ (from NIST's 1-bar density). The virial series at the
  run's fugacity gives about 0.863 plus small higher-order terms.
- **Bundles** for a host ask for 2× the pilot's projected time, because the pilot times a nearly empty framework.
  A run stopped by the wall time is kept, and labelled, when at least half its samples were written.
- **Figures:** `sorption` and `sorption-import` draw the isotherm with SE bars and reference overlays.

## As built (part 3, 2026-12-11): the first cluster results

The user ran the three bundles on the newer allocation: 56 one-core runs, all exit 0, about 249 core-hours of the
498 SU held. Analysed with `molforge sorption-import` and its figures; the references are the paper's own simulated
isotherms (its SI, same model) and NIST.

- **Bulk TraPPE CO₂, 300 K** (2 replicas): 0.0803 ± 0.0010, 0.4152 ± 0.0026, 0.8655 ± 0.0040 and 1.3612 ± 0.0074
  mol/L at 2, 10, 20 and 30 bar, against Peng–Robinson's 0.0811, 0.4243, 0.9048 and 1.4620 (NIST about 1.44 at 30
  bar). The model's second virial coefficient (part 2) explains the deficit; nothing to fix in the engine.
- **CH₄ in silicalite, 308 K** (3 replicas, COD 2300642): 0.3–50 bar all within 1.5–3.4 % below the SI's isotherm
  (interpolated), except 1 bar at −6.1 %. Three points fail the drift check narrowly: slow fluctuations, not a
  trend.
- **CO₂ in silicalite, 305 K:** 0.1 and 0.3 bar are equilibrated (+1.4 % and −4.8 %). From 1 bar up the loading was
  still rising at the end: insertion acceptance is about 0.3 % at these loadings, so 20 000 steps of 10 exchanges
  gave only a few hundred accepted exchanges for 90–190 molecules. The values (−0.7 to −3.0 % from 1 to 10 bar;
  15.1 per cell at 20 bar against the SI's 15.9 at 18 bar) are lower bounds.
- **Structure.** The Widom Henry constant of CH₄ at 308 K is 0.637 ± 0.044 mol/(kg·bar) in COD 2300642 and 0.643 ±
  0.046 in the rebuilt van Koningsveld 1987 structure (same seed, so the 1 % difference is mostly paired). The SI's
  lowest point gives about 0.59 before curvature. So the structure is not the cause of the small systematic offset;
  the rerun uses the 1987 structure anyway, to match the paper. The 1987 coordinates were typed from the paper's
  Table 1 (Pnma; 96 Si + 192 O, Si–O 1.568–1.606 Å, every O two-coordinated).
- **Run-time projection.** The local pilot (near-empty framework) said 5.6 h per 20 000-step run; the slowest
  cluster run took 7.9 h. `sorption --timing-from <returned bundle>` now projects from the slowest returned run's
  cluster seconds per Monte Carlo attempt (71 ms at 30 bar here), with the 1.3× margin of a continuation.
- **CO₂ rerun** (bundle `sorption-20261211-142413`): 1, 3, 5, 10 and 30 bar × 3 replicas on the 1987 structure,
  60 000 steps with exchanges and moves 15 : 5 (4.5× the accepted exchanges of the first runs at the same cost per
  attempt), checkpoints every 5000 steps and `final.data` for `sorption-continue`. 15 runs fill one 16-core job:
  31 h, at most 496 SU. 20 bar was left out so the runs fit one job.

## As built (part 4, 2026-12-11): the Property panel

- **The Sorption (GCMC) module** (`core/properties/sorption.py`) is the first property module with no protocol: it
  reads the folders `molforge sorption` makes, a returned bundle (`runs/`) or a local isotherm folder. It analyses
  each run as `sorption-import` does and combines the replicas. References are every `reference*.csv` in the folder,
  or the file its `reference` setting names. Each reference's difference in % comes per pressure, interpolated on log
  P and log loading inside the reference's range.
- **Analyze:** **Open Job Folder…** on such a folder opens the module by itself. The report shows the drift check
  first (with the `sorption-continue` advice), then an unchecked framework model, then the loading ± SE, q_st and
  difference per pressure. The Property tab draws the isotherm with SE bars and references as open squares, on a log
  pressure axis when the points span two decades, or q_st (`show`). With no trajectory, the curves get most of the
  centre and the inspector opens at the card. **Re-analyse** applies a folder's module again with the form's settings
  (for every module opened on a folder alone).
- **Fixed-choice settings** (`analysis_choices`) are drop-down lists in the form.
- **Command line:** `molforge property analyse PROJECT FOLDER --module sorption` prints the same report.
  `property list` and `property check` accept a module with no protocol.
- **Not built yet:** the site map (§7), which now has the runs' `final.data` to work from (built in part 6).
- **Manual:** §9.11 "Sorption isotherms", with two pictures taken by `manual_shots.py --part 13`
  (`MOLFORGE_SHOTS=sorption`) from the returned CH₄ bundle in `workspace/examples/sorption_silicalite`.

## As built (part 5, 2026-12-12): the CO₂ rerun, and a k-space offset between checkpoint chunks

The user ran `sorption-20261211-142413`: 15 runs, all exit 0, 16.5–23.4 h each on one core (about 300 core-hours
of the 496 SU held). Reference: the SI's TraPPE-zeo isotherm at 305 K.

| P (bar) | loading per cell | mol/kg | q_st (kJ/mol) | vs SI |
|---|---|---|---|---|
| 1 | 7.38 ± 0.06 | 1.280 ± 0.010 | 26.6 | −2.8 % |
| 3 | 11.55 ± 0.10 | 2.003 ± 0.017 | 26.9 | −1.7 % |
| 5 | 13.28 ± 0.19 | 2.302 ± 0.034 | 25.7 | +1.0 % |
| 10 | 14.80 ± 0.06 | 2.566 ± 0.010 | 27.4 | −0.1 % |
| 30 | 16.45 ± 0.09 | 2.851 ± 0.016 | 26.8 | (above the SI's 18 bar) |

- **Equilibrated.** Insertion acceptance 1.5 % at 1 bar down to 0.14 % at 30 bar, with three times the steps and
  1.5× the exchanges per step of the first runs. One replica each at 3, 10 and 30 bar fails the two-halves check,
  in both directions (+0.29, +0.46, −0.36 per cell), while its two partners pass and agree with it: slow
  fluctuations, not a rise. The first runs' 1–10 bar values (lower bounds) were within 2 % of these.
- **A k-space offset between checkpoint chunks.** `run N every K "write_data …"` makes LAMMPS set up again at every
  chunk, and its PPPM estimate (from the charges present) switched between two sizes as molecules came and went
  (g_ewald 0.22754 with a 30 × 30 × 30 mesh, 0.22504 with 30 × 27 × 30). The framework's own pairs are excluded
  from the real-space sum, so each size put the total energy at a different constant: 1805.3 kcal/mol apart, the
  same at every loading. Monte Carlo acceptance uses energy differences inside one chunk, so the moves and the
  loadings were unaffected, but the q_st fluctuation formula mixed the two levels (−86 kJ/mol at 1 bar).
  - **Analysis:** q_st now comes from the fluctuations inside each chunk (`analysis.segments` from the steps and
    the input's `every K`; N and U centred per chunk, the within-chunk regression of U on N), so a constant offset
    drops out. `read_samples` keeps the second of a boundary's two rows, the next chunk's setup. This also covers a
    continued run, whose own setup starts a new chunk.
  - **Inputs:** `run.kspace_probe` now fixes the k-space for every charged system (`kspace_modify gewald … mesh …
    order …`, sized by LAMMPS for the empty host), and the production and Widom inputs use it. A local check
    (CO₂, 10 bar, 8 chunks, loading 0 → 70) saw one PPPM size at every setup and no energy step above 17 kcal/mol.
  - The first bundles ran as one `run` (no chunks) and are unchanged; their q_st values stand (CO₂ 25–28 kJ/mol,
    CH₄ 19.7–20.9 kJ/mol).

## As built (part 6, 2026-12-12): the site map

- **`core/sorption/sitemap.py`.** Each molecule's centre of mass (made whole by the minimum image), folded into one
  unit cell. The repeats are found from the framework itself (the shift by 1/n that maps every atom onto one of its
  own kind). The centres are then copied by the framework's space-group operations (spglib on the unit cell's
  atoms, so a P1 file of a symmetric crystal gets them), binned at 0.4 Å and smoothed by a periodic 0.6 Å
  Gaussian. The density is in molecules per Å³, and its integral is the mean loading per unit cell (tested to 1e-6).
- **Sites** are the map's local maxima, refined to the density centroid of their neighbourhood. They are grouped
  into symmetry-equivalent sets (images within max(0.6 Å, 1.8 voxels) count as one). Each set has a
  representative, a multiplicity and the molecules within 1.5 Å, per unit cell. Shoulders within 1.5 Å of a
  higher set are merged.
- **Configurations:** GCMC inputs now save 200 frames of the sorbate's atoms (`sites.lammpstrj`, `MCSettings.frames`),
  read from the run's production start on. Older runs give `final.data` and the last `checkpoint.data`, and the
  report warns that the populations are then rough. A local run checked the dump while molecules came and went.
- **Outputs:** `molforge sorption-sitemap FOLDER` writes per pressure a Gaussian cube with the framework, the sites
  as CSV and projections along a, b and c (PNG, SVG). In the Property panel, `show = site_map` draws the
  projection along `map_axis` at `map_pressure`, with the T atoms and the numbered sites. The tab gained images
  and equal-aspect plots for this.
- **CO₂ in silicalite, 305 K** (6 configurations per pressure from the rerun): the densest set at 1 bar is
  (0.99, 0.51, 0.50) ×4, on the straight channel's axis midway between intersections (20 % of the molecules
  within 1.5 Å). Next is (0.27, 0.75, 0.36) ×4 in the y = ¾ plane of the sinusoidal channels (14 %). The same sets
  lead at 3–30 bar.
- **Manual:** §9.11 gained the site map and its picture (`an-11-sorption-sitemap.png`, from
  `workspace/examples/sorption_silicalite/co2_305K`, now the rerun's 15 runs with their configurations).

## As built (part 7, 2026-12-12): TIP3P's saturated chemical potential, by decoupling instead of Widom

The first step of the water uptake (§6) is the model's own μ_sat at 298 K (§2, caution 3).

- **Widom was tried first and is not usable for water.** A 512-molecule NPT box with GAFF's settings (10 Å, tail,
  PPPM 1e-5): each `fix widom` insertion under `full_energy` costs a whole energy evaluation and a neighbour-list
  build, about 0.1 s on one core here. After 4800 insertions μ_ex was 0.0 ± 1.1 kcal/mol, with one 100-insertion
  event holding 71 % of the weight (TIP3P's μ_ex is near −6). Water's average is ruled by rare insertions into
  cavities with a good hydrogen-bond orientation; the ±0.06 kcal/mol the humidity needs (§2) would take far more than
  10⁷ insertions, months of core time.
- **Decoupling instead** (`core/sorption/water.py`): one molecule (its own atom types, the same parameters) loses its
  charges in 10 steps at full LJ, then its LJ through a soft core (n = 2, α = 0.5) in 11 steps: 22 windows. Each window
  is an NPT run (298 K, 1 atm, SHAKE, 2 fs): 100 ps of equilibration, then 500 ps writing U(neighbour) − U(here) to
  both neighbours every 100 steps (`compute fep`, k-space and tail included). BAR joins neighbours; μ_ex is minus the
  decoupling free energy (the solute's own pairs are excluded, so its gas leg is zero); f_sat = ρ k_B T exp(βμ_ex).
  The SE comes from (replica, time block) estimates. BAR was checked on Gaussian works with a known answer, and the
  whole analysis on synthetic windows.
- **`pair_style hybrid`:** the soft core only between the solute and the rest; with the soft style for every pair a
  step cost 58 ms instead of 39 here (it has no tables).
- **Bundle** `sorption-20261212-164010` (`molforge water-mu`): 22 windows × 2 replicas = 44 one-core runs, 32 + 16
  cores, 8.75 h each from a 69 ms/step pilot here, at most 420 SU on the newer allocation; read back with
  `molforge water-mu-import`.


## As built (part 8, 2026-12-12): water uptake of the epoxy networks, hybrid GCMC/MD

The second step of §6: TIP3P water in the three EGDGE–HMDA networks (§13.7), at fixed water fugacities. Humidities
come later, from part 7's f_sat.

- **Runs** (`core/sorption/uptake.py`, `molforge water-uptake`):
  - **Host and styles:** each network's own data file and parameter include, with GAFF's styles (10 Å, tail,
    Lorentz–Berthelot, amber special bonds). PPPM is at 1e-5, as in the f_sat run. TIP3P is added as two new atom
    types plus one bond and one angle type.
  - **Dry stage:** 200 ps of NPT on the dry network (298 K, 1 atm, 1 fs). Its second half is the dry volume that
    swelling is measured against.
  - **Exchange stage:** `fix gcmc` makes 5 insertion or deletion attempts every 100 MD steps (`full_energy`, no MC
    moves, as LAMMPS requires with SHAKE). One `fix npt` moves the host and the water, so the network can swell.
  - **Production:** 2 ns, checkpointed every 100 ps.
  - **Grid:** 8 fugacities from 6 to 70 mbar. They cover 30–90 % humidity for any TIP3P f_sat between about 20
    and 75 mbar.
  - **Replicas:** the three networks are the replicas.
- **A LAMMPS limit, and the anchor water:**
  - **The failure:** the first pilot stopped with "Out of range atoms". The water inserted at step 1701 had its two
    hydrogens 0.1 Å apart by step 1702, with both O–H bonds intact.
  - **The cause:** `fix shake` sets a SHAKE angle's H–H distance at each run's setup, from the angle clusters then in
    the box, and sets it to 0 when there are none (`FixShake::init()`, stable_29Aug2024, read 2026-12-12). It does not
    read the molecule template. A run that starts dry, or any checkpoint chunk that starts with no water, therefore
    collapses the next inserted molecule.
  - **The fix:** one extra TIP3P molecule, with charges 0 and every pair excluded (`neigh_modify exclude`), kept out
    of the GCMC group. It interacts with nothing and is never counted, but keeps a cluster in the box at every setup.
  - **Its cost:** 6 kinetic degrees of freedom, and an ideal-gas pressure kT/V of about 3 atm in the 14 nm³ box. That
    changes the volume by about 1e-4.
  - **Check:** a 20-bar test with a setup every 1000 steps kept every water at O–H 0.957 Å and H–H 1.514 Å.
- **Cost of an attempt:** each full-energy attempt rebuilds the neighbour list and the k-space. Here that is about
  115 ms against 7.5 ms per MD step on one core, about 16 steps' worth. So the attempts were set to 5 per 100 steps,
  and bundles count them at 16 steps each.

## As built (part 9, 2026-12-19): the uptake continued to 6 ns, swelling by fit

- **Continuation:** all 24 runs (`molforge water-uptake-continue`, +4 ns, 6 ns in all) ended normally. Their water
  counts in 1 ns blocks level off by 3–6 ns in most runs. By the halves test, 9 of 24 are still drifting, but with 3
  to 22 molecules in a 13,600 Å³ box the test is strict: a change of 1–2 molecules fails it.
- **Humidity:** part 7's TIP3P saturation fugacity is 43.8 ± 2.8 mbar at 298 K, against 31.7 mbar for real water.
  The grid was set before f_sat was known, so its 50 and 70 mbar points lie at 114 % and 160 % of the model's own
  saturation. There the vapour would condense, so those points are not humidities. `water-uptake-import` now labels
  them and leaves them out of the humidity interpolation. The highest usable point is 38 mbar (87 % RH).
- **Swelling against the dry run was wrong:**
  - **What it showed:** −2 % at the lowest fugacity, as if water shrank the network.
  - **Why:** the networks' data files start at 1.00 g/cm³. The 200 ps dry NPT stage was still compacting at its end
    (its halves disagree in 9 of 24 runs, and fall in nearly all of them). The GCMC runs carried on compacting to
    about 1.13 g/cm³.
  - **The fix:** the importer now fits each host's runs as V = V0 + v_w·N. Every run of a host starts from the same
    dry host with the same protocol, so the host's own relaxation shifts V0, not v_w. Swelling is 100·v_w·N/V0. The
    dry-run swelling is kept, starred when its reference drifts.
  - **Fit results:** water adds 24.8 ± 5.2, 24.3 ± 5.2 and 19.4 ± 3.9 Å³ per molecule (14.9, 14.7 and 11.7 cm³/mol)
    in networks 1–3, against 30 Å³ in bulk TIP3P. The V0 values are 13,622, 13,597 and 13,701 Å³, about 2.3 % below
    the dry references.
- **Result** (mean of 3 networks, SE the larger of the spread and the runs' own):

  | f (mbar) | RH (% of TIP3P f_sat) | uptake (wt %) | swelling (%, fit) |
  |---:|---:|---:|---:|
  | 6 | 14 | 0.70 ± 0.26 | 0.57 ± 0.17 |
  | 10 | 23 | 0.61 ± 0.13 | 0.54 ± 0.14 |
  | 15 | 34 | 1.36 ± 0.46 | 1.17 ± 0.43 |
  | 20 | 46 | 1.06 ± 0.07 | 0.91 ± 0.12 |
  | 28 | 64 | 1.44 ± 0.17 | 1.26 ± 0.22 |
  | 38 | 87 | 2.15 ± 0.11 | 1.86 ± 0.23 |

  Interpolated (with f_sat's SE): 1.08 ± 0.32 wt % at 30 % RH and 1.36 ± 0.16 wt % at 60 % RH.
- **Lesson for later uptake bundles:** the host was still densifying while it took up water. A host should come in
  at its equilibrated 298 K density, or the dry stage should run until its volume passes the drift test.
