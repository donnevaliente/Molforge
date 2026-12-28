# 4. Property modules

A property module owns one property end to end: the jobs that measure it, the files those jobs must leave, the
analysis and its settings, the checks, the labels that define a result, the feasibility check before SUs are spent,
and the report (ADR-0028). Property modules are part of MolForge itself, not of plugin API v1; adding one means a
contribution with an ADR and a Chapter 13 example (chapter 5).

## The two classes

| Class | Module | Role |
|---|---|---|
| `PropertyProtocol` | `core/protocol/properties.py` | makes the jobs: `schema` (run settings), `default_replicas`, `jobs(settings, ctx, **values)` -> LAMMPS jobs built from stages |
| `PropertyModule` | `core/properties/base.py` | everything after the run: `needs`, `analysis_schema`, `analyse_run`, `summarise`, `values`, `checks`, `labels`, `feasibility`, `series`, `report` |

A module names its protocol in `protocol = MyProtocol`; `PROPERTIES` in `core/properties/__init__.py` registers it.

## From a run to a reported number

1. **`needs(run, job) -> [Need]`**: each file a job must leave (`pattern`, what it `holds`, how often it is sampled,
   the run `setting` that writes it, `optional`). `analyse` checks them first and stops with `NeedsMissing`, naming
   each missing file and the setting that writes it.
2. **`analyse_run(folder, run, job, analysis) -> dict`**: one job's result from its files. `run` holds the run
   settings (the protocol's defaults under what the job was run with); `analysis` the analysis settings. The base
   class adds `module`, `module_version`, the analysis settings and whether they are the defaults, the atom count
   and the charges.
   `job` is the job's name in the protocol (`rnemd`, `transport`); `default_job()` names the one analysed when a run
   record names none. A module with two routes (thermal conductivity: rNEMD or Green–Kubo) picks the job and the
   files from the run settings (`route(run)` in `thermal_conductivity.py`), so `needs` and `analyse_run` follow it.
3. **`summarise(project, results, analysis) -> dict`**: the replica group: mean ± SE between replicas
   (`mean_se`), and `scatter` (per-replica values with their thermal SEs) for the noise registry.
4. **`values(group)`** and **`checks(group)`**: the numbers as `{name, value, se, unit}` and the checks as
   `{name, outcome, text}`, in report order. Checks come first in every report: a number is read with the checks
   that qualify it.
5. **`labels(results, group)`**: what defines the result (replicas, atoms and charges always; the rate, the
   temperature, "accelerated", "0 K", "box correction"…). Two results with different labels are different results.

### Read what ran, not what was asked for

`run` is the protocol's settings with its defaults filled in, so every key is present whether or not the job set
it. Two cases need the job's own input instead:
- **A run folder analysed on its own** (`molforge property analyse PROJECT FOLDER --module ...`, a smoke test, a
  run from outside a protocol group). `settings_from_input` in `core/properties/reanalyse.py` recovers the settings
  whose names the stages share with the protocol; the rest stay at their defaults.
- **Stage settings named differently from the protocol's.** The ReaxFF degradation protocol has `mode`, `T_iso` and
  `iso_ps`; its stage has `T_end`, `ramp_ps` and `hold_ps`. Its module reads the stage that wrote its output file
  straight from `in.protocol` (`stage_settings` in `core/properties/reaxff_pyrolysis.py`), so a smoke test's scaled
  times and a folder's real temperature are used. Test this path: a folder analysed with the defaults gave a
  300 → 3,000 K ramp for a 2,000 K hold until it did (2026-12-22).

## Another engine's speed

The cost projection reads measured speeds per **kind** (`core/remote/speeds.py`): `md`, `exchange`, `reaxff`,
`fairchem-<precision>`. A protocol on a potential with its own speed needs its own kind in three places:
`split_ns` (`core/protocol/checkpoint.py`) puts the protocol's ns under it, `runs_from_log` recognises its runs in a
LAMMPS log, and the export's `_kind` picks it for the bundle. Without one, the cost uses classical-MD speeds that may
be tens to hundreds of times too fast (ReaxFF: about 0.1–1 ns/day against 20 for classical MD at
the same size). Give the speed pilot (`Pilot` in `core/protocol/properties.py`) a branch for it too, so
the pilot measures the engine at the production timestep and thermostat.

## Analysis settings and re-analysis

- `analysis_schema` `{name: (default, unit, help)}` holds settings of the analysis alone (a fit range, a cut). They
  are not run settings: changing one re-analyses the stored files (`molforge property analyse`, the Property panel)
  without a new run, and the result says when its settings differ from the defaults.
- **Version:** bump `version` when the analysis changes what it reports; stored groups record the version they were
  made with and change on re-analysis. Keep the result's keys readable by older code where possible.

## The feasibility check (ADR-0028 §4)

Before a bundle is exported, the module states what it expects:
- `noise_run(run)` names the noise pilot it needs (the temperature, NVT or NPT), or None when no thermal model exists
  for its quantity yet;
- `feasibility(project, run, replicas, atoms, noise, structure, cost_su)` gives, per quantity, the expected signal
  against its predicted SE (`feasibility.verdict`): resolvable, marginal or not, with the SUs it would cost;
- after a group is analysed, the noise registry learns the scatter between replicas (`scatter_quantities`), and
  later checks of the same kind use it.

## What a new module needs before it is accepted

- An ADR with its method, defaults, cautions and questions (chapter 5).
- The protocol's stages shrunk by the smoke test (`test_the_smoke_scaling_shortens_every_stage_kind`).
- Tests: the analysis on synthetic files with a known answer; a short real LAMMPS run (marked `slow`); the report.
- A worked example in manual Chapter 13, run on a real system, with its numbers against a sourced reference and what
  the checks showed.
- Its references in `references.json` keys, each with source and temperature; none shipped unchecked.

The transport modules (`core/properties/transport.py`, ADR-0033) are a compact model to copy: two modules, one shared
stage, analysis from files, a bootstrap SE, and the correction that needs another module's result (the Yeh–Hummer
correction reads the project's viscosity group).
