# ADR-0028: Property modules: one owner for each property's jobs, analysis, feasibility and report

**Status:** Accepted 2026-11-29, with the user's answers to ⚑ a–e (*Answers*, at the end); the text below is
amended to them. The user set the plan on 2026-11-29 (*Context*, last part). Liquid validation, the feasibility check
and the Property panel come next; their results go to the user before the network-mechanics protocols are built.

## Context

**What exists** (ADR-0023, ADR-0025, ADR-0026):

- **Four property protocols** (`core/protocol/properties.py`): the Tg scan, step-strain relaxation, the exchange rate
  against temperature, and welding of two slabs. Each makes a replica's jobs from the system's settings. The preflight,
  the smoke test, the cost and the export use those jobs.
- **Their analysis** is one module, `core/protocol/analysis.py`, which holds per job (`tg_job`, `strain_job`, `rate_job`,
  `weld_job`) and per replica group (`tg_group`, …, `group_summary`). It runs on Import Results and after a local
  run. Its result is stored in the job's summary (`protocol_result`) and in the group's summary, and the window
  shows it only as text on the Jobs page and in the property panel.
- **The Analyze page** is a pipeline of modifiers over frames (RDF, MSD with D, profiles, crosslink density, gel
  point, free volume, bond exchange, density against T). It knows nothing of protocols: it cannot show a Tg fit,
  change its range, or show the replicas of a group.
- **The charge benchmark** (`core/benchmark.py`, `scripts/charge_benchmark.py`, `docs/benchmark.md`) measures the
  density and ΔHvap of seven liquids (the six first reported, then benzophenone imine) against experiment. It is a
  script with its own bundles, gas-phase runs and analysis, outside the property-protocol machinery.

**What it costs that the parts are separate:**

- the analysis of a property lives in a different place from its jobs, from what it needs the jobs to write, and from
  its report;
- an analysis cannot be repeated with other settings (a fit range, a plateau window) without code;
- a run made outside a protocol cannot be analysed as a property;
- a new property means editing four files that do not know about each other.

**The lesson that the feasibility check is for** (docs/phase3b.md §6, §19). Stress relaxation of the DGEBA + 4-AFD
vitrimer at 4,032 atoms, three networks:

- the two-strain check and exchange on against off were both inconclusive, at a cost of 716 SUs;
- the block error alone gave the two-strain difference an SE of 1.8 MPa, but the scatter between networks made
  it 4.4 MPa (SE 4–8 MPa across the comparisons). A residual stress was frozen into each network, so a longer run
  would not have helped;
- the neo-Hookean signal, σ(30 %) − σ(20 %) ≈ 3.8 MPa, was smaller than 2 SE.

The scatter could not have been known from one network. The signal could have been estimated, from the network's
strand count (G = νkT). A check before the export, stating the expected signal against the expected SE, would have
shown that it was not resolvable at this size.

**The user's plan (2026-11-29):**

1. This record and the migration: the four protocols and the charge benchmark (as **liquid validation**) become
   property modules.
2. A feasibility check in every module before a bundle is exported (§4).
3. Then network mechanics: a tensile test, elastic constants, a shape-memory cycle.
4. Then interfaces: work of adhesion, and interfacial shear strength by sliding or pull-out.
5. Cheap extras: cohesive energy density, and thermal expansion from the Tg scan.
6. Deferred: creep, transport and electrolytes, thermal conductivity, the dielectric constant, water uptake.

The priorities are network mechanics, then interfaces, then liquids.

## Decision

### 1. A property module

A property module is one class in `core/properties/<id>.py`, registered in `core/properties/PROPERTIES`. It owns
everything about one property:

| Member | What it gives | Today |
|---|---|---|
| `id`, `name`, `property`, `version` | e.g. `tg_scan`, "Glass transition (cooling scan)", `tg`, "2" | `PropertyProtocol` |
| `protocol` | the `PropertyProtocol` that makes the jobs (unchanged: same schema, same inputs) | `properties.py` |
| `needs` | the files each job must leave and what they hold (§2) | implicit in the analysis |
| `analysis_schema` | settings of the analysis alone (fit ranges, plateau window, block length), with defaults, units and help (§3) | constants in the code |
| `analyse_run(folder, run_settings, analysis_settings)` | the result of one job (§5) | `*_job` |
| `summarise(results, project, analysis_settings)` | the group: per replica, mean ± SE, the checks first (§5) | `*_group` |
| `feasibility(system, run_settings, replicas, noise)` | the expected signal and SE before export (§4) | none |
| `labels(result)` | what defines the result: the rate, T, atoms, replicas, charges, "accelerated", "0 K" (§5) | partly in text |
| `references` | the reference values it compares with (`system/references.json`, each with its source) | `references.py` |
| `report(group)` | lines, tables and plots for the window, the CLI and the export | text only |
| `cites` | the papers for its method, for `molforge cite` | none |

- **The jobs do not change.** Each module wraps the existing `PropertyProtocol`. Its inputs stay identical, and the
  signature tests of ADR-0023 §7 keep passing unchanged.
- **Stored results stay readable.** `protocol/analysis.analyse_job` and `group_summary` remain as thin calls into
  the modules. A job analysed before this change still has its `protocol_result`, and the module reads it as it is.
  New results add `module` and `module_version`.
- **The network-conservation report** stays a project report (**Analyze › Network Conservation Report**,
  `molforge conservation`). Every module with an exchange job runs the same check on each of its holds, as today.

### 2. What a module needs from a run

`needs` lists, per job, each file with the quantity it holds, how often it is sampled, and the setting that makes
the protocol write it. For example, step strain needs `stress_<tag>.dat` (the stress diagonal, every 1 ps); an
exchange hold also needs `bonds.<tag>.dump` (the dynamic bonds, every `bond_dump_ps`).

- **The protocol writes exactly what the module needs.** A test checks that each module's protocol, at its defaults,
  produces every file in `needs`.
- **A run that lacks a file is refused,** with the file named and the setting that writes it. The module never
  reports a number from partial input; this is already the rule of the Free-volume-against-T preset (ADR-0026).
- **Any run folder, not only a protocol's,** can be analysed by a module when it has the files (§6). An imported
  run or a hand-edited protocol qualifies if it writes them.

### 3. Analysis settings and re-analysis

Analysis settings are separate from run settings. Changing an analysis setting costs no simulation.

- Each module declares them in `analysis_schema`, as stages declare theirs:
  - the Tg fit ranges (the lows and highs of the sensitivity scan);
  - the step-strain plateau window and block length;
  - the KWW fit range;
  - the weld profile window.
- **Import and local runs** analyse with the defaults, as today.
- **Re-analysis** (in the window, §6, or `molforge property analyse`) runs `analyse_run` and `summarise` again with
  other settings. The result is stored as a new version beside the import-time one, never over it (⚑ c). The
  group's summary names the settings it used, and says when they differ from the defaults.
- **Every report names its version** (user, 2026-11-29): which one it shows (the import-time result, or re-analysis
  *n*) and why (the default; chosen by the user, with the settings that differ). It lists how many versions exist
  and the spread of their results (the range of each headline value across them). The import-time result is never
  hidden: it is always listed, and is the one shown unless the user picks another.

### 4. The feasibility check

Every module estimates, before an export, **the signal it is trying to measure** and **the SE it will have** for the
box, the run lengths and the replica count. The estimate becomes a preflight check (ADR-0023 §3), between the
replica networks and the smoke test.

**The SE has two parts,** because §19 showed that one alone misleads:

1. **Thermal noise within a run.** It comes from the fluctuation of the measured quantity (its standard deviation s
   and its correlation time τ), as SE ≈ s·√(2τ / t_window). s scales with the box as 1/√V.
   - It is measured, not assumed: a **noise pilot** runs automatically before a system's first export of a module.
     This is a short NVT (or NPT) run at the protocol's temperature on replica 1's network, 100 ps by default (6 min 21 s
     here for the 1,600-atom vitrimer of Chapter 13 on 4 OpenMP threads, measured 2026-11-29). Skipping it is allowed and recorded, as a skipped smoke test is. For a large box the
     pilot can instead be a small **cluster bundle** (one job, its account and SUs shown); its result is imported
     like any other (user, 2026-11-29).
   - The pilot records s and τ of every quantity the module needs: the stress components, the density, the potential
     energy.
   - The smoke test cannot replace it: its runs are about 1/2000 of the real lengths, too short to give τ.
2. **Scatter between replicas.** This is a property of different networks: residual stress, a different topology. It
   does not fall with run length. One network cannot show it.
   - It comes from the **noise registry**: the per-replica scatter of every analysed group, kept per module and
     quantity, and scaled to the new box.
   - **The scaling is stated, and checked.** It assumes that the residual stress (or density, or energy) of a network
     averages over independent regions, so the scatter of an intensive quantity falls as N_atoms^(−1/2). Every check
     prints that assumption. Once the registry holds groups of one module at two box sizes, it fits the exponent and
     reports it against −1/2; a measured exponent then replaces the assumed one, labelled as measured.
   - A module with no group in the registry uses its reference case, labelled as such. For step strain that is the
     4–8 MPa SE at 4,032 atoms of §19. A module with neither says that the scatter is unknown and reports the
     thermal part alone, labelled a lower bound.
   - Analysed groups correct the registry, so it improves as the user runs.

The SE for the replica count n combines the two: SE² = (SE_thermal² + s_rep²) / n. For a paired contrast, the SE of
the per-replica differences is used.

**The signal comes from something real, or it is not stated:**
- from the system's structure, where physics allows it:
  - stress relaxation's rubber stress σ = G(λ² − 1/λ), with the **phantom-network** modulus G = (ν − μ)kT: ν the
    elastically effective strands and μ the effective junctions per volume, from the crosslink-density analysis on
    the network (user, 2026-11-29). It is the lower bound of the two classical estimates; the affine G = νkT is
    the upper. The check uses the phantom one, and says so in its text;
  - the neo-Hookean difference between the two strains;
- from a reference value with its source (`references.json`): a measured modulus, a Tg;
- from an earlier group of the same module in the project.

When none exists, the check states the SE and **the smallest signal it could resolve** (2 SE, the rule of the
three-outcome checks), and says that the signal is unknown. It never invents one.

**The verdict,** from the ratio of signal to SE (⚑ a, accepted):

| Signal / SE | Level | Text |
|---|---|---|
| ≥ 4 | ok | resolvable: a 2 SE test passes with high probability |
| 2–4 | warning | marginal: a real signal may still come out inconclusive |
| < 2 | warning, to confirm | not resolvable at this size; the check says what would make it resolvable (atoms × k, n replicas, a longer window where the thermal part dominates) and what that costs in SUs from the speed registry |
| signal unknown | info | the SE and the smallest resolvable signal |

The confirmation is written into the run record and the bundle's README, as a skipped smoke test is.

**Validation against §19.** Applied to the inputs of the 2026-11-24 step-strain jobs, the check must report:
- the neo-Hookean difference (from ν of those networks) against an SE dominated by the network scatter;
- the verdict "not resolvable".

This is a test (`tests/test_feasibility.py`) on the stored networks and results.

### 5. The result

Every result, per run and per group, holds the same parts:
- **values**, each with its unit and SE;
- **checks**, in the order they are reported, each with the three outcomes where it compares (pass, fail,
  inconclusive; user rule of 2026-11-24);
- **labels**: what defines the number. Each module must state its own:
  - the cooling rate of a Tg;
  - the strain rate of a tensile test (user, 2026-11-29);
  - "0 K, minimised" for elastic constants from a minimised box (user, 2026-11-29);
  - "accelerated" for an exchange above its production range;
  - the atom count, the replica count, the charge method and the force field;
- **the settings**: run and analysis, and whether they are the defaults;
- **provenance**: the module and its version, the input files' checksums.

The group's text leads with its checks, as today ("report first").

### 6. The Analyze page

**A Property panel** in Analyze, beside Results (⚑ d):

- **Opening a protocol's job** (from Jobs, or with Open in Analyze) opens its module:
  - the run's curves and fits (specific volume against T with the two Tg fits; σ(t) with its plateau window; the
    fraction of partnerships intact with the KWW fit; the weld profiles and the pull);
  - the analysis settings, editable, with **Re-analyse**;
  - a **Group** tab: per replica, mean ± SE, the checks first, and the comparison with a reference value.
- **Analyze › Property Modules › <module>** applies a module to any open run folder that has the files of `needs`
  (§2), and names the files that are missing.
- **Exports:** the result as JSON and CSV, the plots as PNG and SVG, and `citations.bib` with the module's `cites`.
- The pipeline and its modifiers stay as they are. A module can use modifiers inside (the weld analysis uses the
  density profiles, the exchange analysis the bond-exchange modifier's code). A module is not a modifier: it reads
  the files of a run and of a group, not frames, and its results belong to jobs and groups, not to a frame cache.

**On the command line:**
- `molforge property list`;
- `molforge property analyse DIR|GROUP [--set key=value]`;
- `molforge property check PROJECT PROTOCOL` (the feasibility check alone).

### 7. Liquid validation, from the charge benchmark

The benchmark becomes the module `liquid_validation`, for any liquid in a project, not only the seven:

- **Jobs:**
  - *liquid*: NPT with the benchmark's equilibration rule (blocks of 250 ps until two block means differ by less
    than 0.1 %, at least 1 ns, at most 3 ns), then production;
  - *gas*: one molecule, no periodic box, run here on the CPU (user decision 2026-11-18).
- **Analysis:**
  - the density;
  - ΔHvap = ⟨E_gas⟩ − ⟨E_liq⟩/N + RT, raw, with the polarisation correction of
    `scripts/polarisation_correction.py` reported beside it where its inputs exist;
  - each against a reference value with its source.
- **Its reference case** is the seven liquids. Re-analysing their stored results with the module must reproduce
  `docs/benchmark.md`'s numbers.
- `scripts/charge_benchmark.py` stays, as the record of what ran, and calls the module for its analysis.

### 8. Plugins

Property modules are MolForge's own in this step. They join the plugin API as a sixth group,
`molforge.properties`, only after the new protocols have tried the interface on real cases (⚑ e).

## Order of work (each step committed and reported)

1. **Modules for the four protocols:** the `core/properties/` package, the result parts (§5), `needs`, analysis
   settings and re-analysis. `protocol/analysis.py` becomes thin calls into it. The existing analysis tests pass
   unchanged, and `docs/phase3b_tg.json` and the §19 step-strain numbers are reproduced from stored results.
2. **The feasibility check:** the noise pilot, the noise registry, the estimates for the four modules, the
   preflight check, the confirmation in the run record and README, and the §19 validation test.
3. **Liquid validation** (§7), with the seven-liquid reference test.
4. **The Property panel** in Analyze (§6), and the CLI.
5. **Manual and examples:** Chapter 9 (the panel), Chapter 7 (the feasibility check), Chapter 13 (the panel on the
   Tg example). Then this record goes back to the user before step 6.
6. *After the user's review:* network mechanics (tensile test, elastic constants, shape-memory cycle), then
   interfaces (work of adhesion, interfacial shear strength), then cohesive energy density and thermal expansion.
   Each is its own record or amendment, with its feasibility estimate and a worked example.

## The new modules, as the user set them (for step 6; not built here)

| Module | What it reports | Rules set on 2026-11-29 |
|---|---|---|
| Tensile test | Young's modulus, yield stress and strain, Poisson's ratio | the strain rate in every result; Poisson's ratio with the barostat controlling the side directions; replicas are separate networks (the three axes of one network are not independent) |
| Elastic constants | the stiffness matrix, bulk and shear moduli | finite ± strains with the stress time-averaged at temperature; constants from a minimised box labelled "0 K"; no Born / fluctuation route |
| Shape-memory cycle | shape fixity Rf, recovery Rr | heat above Tg → deform → cool under load → unload → reheat; exchange off and on |
| Work of adhesion | W_adh of an interface | |
| Interfacial shear strength | the peak shear stress by sliding or pull-out | fibre–matrix and silica–matrix systems (IFF); a worked example in Chapter 13 |
| Cohesive energy density | CED, the solubility parameter | |
| Thermal expansion | α_V of glass and rubber | reuses the Tg scan's analysis |

**Deferred:** creep (it needs the larger box, and has the same noise problem as stress relaxation in the rubbery
state), transport and electrolytes, thermal conductivity, the dielectric constant, water uptake.

## Alternatives

- **Modules as pipeline modifiers.** Rejected. A modifier works on frames and is cached per frame. A property works on
  the files of a run and on a group of runs, and its result belongs to jobs and groups.
- **Feasibility from the smoke test.** Rejected: at about 1/2000 of the lengths it cannot give a correlation time,
  and no single run can give the scatter between networks.
- **Feasibility from thermal noise alone.** Rejected by §19. It gives an SE of 1.8 MPa for the two-strain
  difference, and with the scatter between networks it was 4.4 MPa.
- **A fixed prior for the signal** (a typical epoxy modulus). Rejected: it would be an invented number. The signal
  comes from the structure, a sourced reference value or an earlier group, or it is not stated.

## Consequences

- A property has one place: its jobs, what they must write, its analysis, its feasibility, its labels and its report.
- The protocols' inputs do not change, and every stored result stays readable.
- Every export of a property protocol states what it can resolve before SUs are spent. The noise pilot adds a few
  minutes here before the first export of a system.
- The noise registry, like the speed registry, gets better with every group the user analyses.
- The new mechanics and interface protocols start with the feasibility check built in.

## Questions for the user (answered below)

- **⚑ a. The verdict thresholds:** ≥ 4 SE resolvable, 2–4 marginal, < 2 not resolvable (a Warning to confirm).
  Recommended as written; the migration builds it this way.
- **⚑ b. The noise pilot:** automatic before the first export of a system for a module (100 ps here, a few
  minutes), or only when asked? Recommended: automatic, with an explicit skip that is recorded, like the smoke
  test.
- **⚑ c. Re-analysis:** keep the import-time result and add re-analyses as versions (recommended; the migration
  builds it this way), or replace it.
- **⚑ d. Where the modules appear:** a Property panel in Analyze beside Results (recommended), or entries in the
  modifier list.
- **⚑ e. Plugins:** property modules join the plugin API (`molforge.properties`) after the mechanics protocols
  have tried the interface (recommended), or now.

## Step 1 as built (2026-11-29)

- **`core/properties/`**: `base.py` (`PropertyModule`, `Need`, `NeedsMissing`), `runfiles.py` (continuations, dynamic
  bonds, conservation, topology, atom count), one module each for `tg_scan`, `step_strain`, `exchange_rate` and
  `weld`, and `reanalyse.py` (versions in `analysis/properties/<group>/<n>.json`, any run folder).
- **`protocol/analysis.py`** keeps `analyse_job`, `group_summary`, the conservation report and every name older
  code and scripts import. Each is now the module's own.
- **Analysis settings:**
  - Tg: the averaged fraction of each step, the bilinear margin, the steps and counts of the range scan;
  - step strain: the plateau window, the plot blocks, the partner changes wanted per bond;
  - exchange rate: the partner changes wanted per bond;
  - weld: none yet.

  The defaults reproduce the earlier results exactly.
- **Reference cases:**
  - `docs/phase3b_tg.json` is reproduced (`test_protocol_analysis`, unchanged);
  - the 2026-11-24 step-strain acceptance test, re-analysed from the stored jobs of the local `.demo` project, gives
    §19's numbers: two-strain difference +0.69 ± 4.36 MPa and on against off +2.28 ± 7.95 MPa, both inconclusive;
    τ* 1.054 ± 0.395 ns; 9.93 ± 1.18 partner changes per bond (`test_property_modules`, skipped without `.demo`).
- **Found by `needs`:** a weld job without the stack's end state (`weld_<job>.data`) counted no crossing bonds, so its
  baseline check passed on no data. The module now refuses such a run and names the file.
- **Fixed on the way:** the bilinear Tg fit failed on noise-free data (an empty confidence set); it now falls back to
  the best breakpoint.

## Answers (user, 2026-11-29)

- **a. Thresholds:** accepted (≥ 4 SE resolvable, 2–4 marginal, < 2 needs the user's confirmation). A signal from the
  strand count uses the phantom-network G = (ν − μ)kT, the lower bound, not the affine νkT, and the check says which
  was used. The box-size scaling assumed for the replica scatter is stated, and checked once groups exist at two box
  sizes (§4).
- **b. Noise pilot:** automatic before a system's first export, with a recorded skip. For large boxes it can be a
  small cluster bundle instead of a local run (§4).
- **c. Re-analyses:** kept as versions beside the import-time result. Every report states which version it uses and
  why, how many versions exist and the spread of their results. The import-time result is never hidden (§3).
- **d. Property panel** in Analyze, beside Results (§6).
- **e. Plugins:** after the mechanics protocols have tried the interface (§8).
- **Also:** an isolated MolForge home is mandatory for the tests, the examples and the documentation scripts, and a
  test fails if any of them touches the real home (cluster profiles, keys).

## Steps 2–4 as built (2026-11-29)

**Liquid validation** (`core/properties/liquid.py`, protocol `liquid_validation`, stage `settle_produce`):

- the charge benchmark's analysis is now the module's; `core/benchmark.py`'s `analyse_task` and `summarise` call it;
- the stage writes the benchmark's equilibration rule and markers, and it ran through LAMMPS (the argon smoke test,
  and a 30-molecule methanol box with its gas phase here);
- the gas phase runs here (`run_gas_here`) for any liquid, with the benchmark's seeds;
- references come from the seven liquids, else the project's `references.json` key `liquid`, with its source; a
  liquid without one is reported without a comparison.

The seven liquids' stored task folders reproduce `docs/benchmark.md` (`tests/test_liquid_validation.py`):

- density, ΔHvap, their SEs, the deviations and the NPT times per replica;
- ⟨E_pot,gas⟩ with its SE, combined like ΔHvap's (the larger of the replicas' scatter and their block SEs);
- the polarisation-corrected ΔHvap;
- every z-score but one. Methanol's density z is −58, not −56: the table had used u = 0.5 kg/m³, and the source
  states 0.47. `docs/benchmark.md` is corrected, with a note.

The benzophenone-imine density, a 3-figure supplier value, keeps the ±5 kg/m³ the table took. It is now written in
the reference with its basis (`uncertainty_basis`), not only in the text.

**The feasibility check** (`core/properties/feasibility.py`):

- **The noise pilot** (protocol `NoisePilot`, stage `noise_sample`):
  - it runs here before a system's first export, or exports as one small cluster bundle (**Export Noise Pilot**,
    `export_noise_pilot`) above 40,000 atoms; a fetched one is recorded on import;
  - a skip needs a reason, recorded for the system, in the run record and in the README;
  - the record is kept per system (the data file's checksum), temperature and ensemble in
    `analysis/noise/<key>.json`.
- **The noise registry** (`~/.molforge/noise.json`):
  - every imported group adds its per-replica scatter: s_rep = √(s_obs² − ⟨SE_th²⟩), with the block error and the
    window;
  - a check takes the groups nearest the box in size. A project's rerun replaces its earlier group at the same size
    (the check names the one it leaves out); groups of different projects at that size are pooled over their
    replicas − 1 (2026-12-07: the epoxy κ check had taken the ethanol run set aside over its rerun);
  - the scaling assumption is printed in every check; with groups at two box sizes, the exponent is fitted and used,
    labelled as measured.
- **Each module's estimate:**
  - *step strain*: the two-strain difference and exchange on − off, with the phantom-network signal; its reference
    case is the §19 group;
  - *Tg*: the SE of Tg from the registry, and the density SE of a step;
  - *liquid validation*: the density SE and the smallest deviation it resolves, as a percentage of the reference;
  - *exchange rate, weld*: no estimate yet (no thermal model of their quantities), and the check says so.
- **The export:**
  - it raises `Unresolvable` below 2 SE until the user confirms; the confirmation goes into the run record
    (`protocol.feasibility`) and the README;
  - the preflight shows the check as **Feasibility**, with its state.

**On the Chapter 13 vitrimer** (1,600 atoms, a copy of the example project, `molforge property check … step_strain
--pilot`, isolated): the noise pilot ran here in 6 min 21 s. The check says not resolvable for both comparisons:
- **the two-strain difference:** signal 1.05 MPa (phantom G 3.34 MPa from 20 strands and 12 junctions) against an
  SE of 6.92 MPa, 0.15 SE;
- **exchange on against off:** 3.08 MPa against 12.6 MPa.

Two 100 ps pilots of the same network gave thermal estimates of 0.88 and 1.33 MPa per replica, both well below the
5.0 MPa that the §19 block error gives when scaled to this box. The measured block error is the one the check uses.

**Validation on the 2026-11-24 jobs** (`tests/test_feasibility.py`, from the stored networks and results). The check
calls both comparisons **not resolvable**:

| Comparison | Signal (phantom G = (ν − μ)kT) | SE | Signal / SE |
|---|---|---|---|
| Two-strain difference | 0.67 MPa | 4.36 MPa | 0.15 |
| Exchange on against off (upper bound: complete relaxation) | 1.97 MPa | 7.95 MPa | 0.25 |

- **The network:** replica 1's network has 30 effective strands and 18 junctions in 46,560 Å³, so G = 2.14 MPa at
  600 K (affine νkT: 5.34 MPa).
- **Reaching 4 SE** would take about 680 times the atoms at three replicas.
- **Before any group existed,** the thermal part alone (a lower bound, labelled) put the two-strain signal at 1.1 SE:
  the check would still have flagged the export before its 716 SUs.
- **A finding:** a 200 ps series gives a third of the block error the 10 ns holds measured (1.0 against 3.2 MPa per
  network), because slow stress fluctuations do not show in a short run. The check therefore uses the larger of the
  pilot's estimate and the registry's measured block error, and says which it used.

**The Property panel** (`gui/views/property_results.py`):

- a **Property** card beside Results, with a **Property** tab beside Plot and Table;
- opening a property job shows its module, the version shown and why, the versions with the spread of their headline
  values (the import-time result always listed), the checks first, the analysis settings with **Re-analyse Group**,
  and the run's curves and fits (Tg, σ(t), the exchange topology, the liquid's settling blocks);
- **Export Property Result…** writes JSON, CSV and `citations.bib`;
- **Analyze › Property Modules** applies a module to any open folder, with the run settings read from its
  `in.protocol`;
- the Protocol page has **Run Noise Pilot Here**, **Export Noise Pilot**, a recorded skip, and the confirmation of an
  unresolvable export.

**The command line:** `molforge property list`, `molforge property analyse PROJECT GROUP|FOLDER [--set k=v]
[--version n] [--export DIR]` and `molforge property check PROJECT PROTOCOL [--pilot | --skip-pilot REASON]`
(exit code 4 when not resolvable).

**The isolated home** (`core/home.py`, the user's addition to the answers):

- **The guard:** tests, examples and documentation scripts cannot reach `~/.molforge`, `~/.ssh` or the credential
  store. A Python audit hook refuses the access before the file is reached, and a lost `MOLFORGE_HOME` never falls
  back to the real one.
- **Enforcement:**
  - conftest turns the guard on for every test and its subprocesses, and the session fails if anything reached the
    real home, even where a test caught the error;
  - every script in `scripts/` that uses MolForge calls `isolate()`, except six of the user's own bundle tools,
    which say so in their first lines;
  - `MOLFORGE_ISOLATED=1` isolates a command-line run.
- **What the guard found:** two tests reached the real home. `test_ff_plugins` restored the home by deleting the
  variable, and the MACE fine-tune test read the user's potentials library; it now takes
  `MOLFORGE_TEST_POTENTIAL_DIR` instead.
- **What the guard found next, in MolForge itself:** two places read every default key in `~/.ssh`, so the
  mock-cluster tests read the real key folder:
  - the host-key check before each sign-in;
  - a jump host and a password sign-in, which offered those keys (asyncssh reads `client_keys=[]` as "load the
    default keys").

  Both now use no key (`RemoteSession._keys_for`, and bare options for `get_server_host_key`). A key profile without
  a key file keeps the default keys in the user's own window, as OpenSSH does, but never under the guard.
