# ADR-0027: Plugin API v1 (provisional), as built in Phase 5.1

**Status:** Accepted 2026-11-27. The scope, the disabled-until-approved rule and the provisional label are the user's
decisions (docs/phase5.md, Decisions). The details below (what an approval is tied to, the conflict rules, built-ins
without entry points) are design choices made while building; the user may still change them during 0.x. This ADR
builds ADR-0012; where they differ, this one holds.

## Context
ADR-0012 planned six entry-point groups, a versioned façade module and failure isolation. Before Phase 5 only force
fields had plugins (ADR-0022), and a drop-in file ran as soon as MolForge started. The user decided (2026-11-27):
- stages, modifiers, readers/writers and backends now, builders later;
- newly found plugins start disabled, with a prompt showing name and source path before enabling;
- the API is "v1 (provisional)" during 0.x and frozen at 1.0.

## Decision

### 1. One module for plugins: `molforge.api`
- **Exports:**
  - the base classes: `Stage`, `Modifier`, `StructureReader`, `StructureWriter`, `TrajectoryReader`, `Backend`,
    `ForceFieldPlugin`;
  - the types they use: `System`, `Frame`, `Table`, `DumpFrame`, `StructureRecord`, `Cell`, `Resources`, …;
  - the helpers `lammps_value` (a setting in the box's units) and `walltime`.
- **Version:** `API_VERSION = "1.0"`, `API_LABEL = "v1 (provisional)"`.
- **Imports:** it imports no Qt (an import-linter contract), so plugins run in the CLI and in saved scripts too.

### 2. Groups and what a class must do

| Group | Base | Checked at registration |
|---|---|---|
| `molforge.stages` | `Stage` | a new lower-case `kind`; `body()` defined and working on the defaults |
| `molforge.modifiers` | `Modifier` | a dataclass, every setting with a default; a new class name |
| `molforge.io` | `StructureReader`, `StructureWriter`, `TrajectoryReader` | extensions not read or written by MolForge or another plugin; `read`/`write`/`frame` defined |
| `molforge.backends` | `Backend` | a new lower-case `name`; every method; `template`, `submit_exe`, `script_name` |
| `molforge.forcefields` | `ForceFieldPlugin` | ADR-0022's checks |

- **API version.** A third-party class must declare `molforge_api` itself (a version, "1.0", or a specifier,
  ">=1,<2"); one that only inherits the base class's value is refused.
- **No replacements.** A plugin cannot replace MolForge's own stages, modifiers, formats or schedulers, so a saved
  protocol or pipeline means the same thing with or without plugins.

### 3. Discovery without running code, and the approval
- **What a source is:** one entry point of an installed distribution, or one `*.py` file in the drop-in folder that
  lists its classes in `PLUGINS`.
- **Listing:** sources are listed from the distributions' metadata and the folder's file names. **Nothing is
  imported.**
- **Approvals** live in `~/.molforge/plugins.json` (`MOLFORGE_HOME`). Each one is tied to the source's
  **fingerprint**:
  - a drop-in file's SHA-256;
  - a distribution's name and version.
- **Changes:** a changed file or a new version is shown as *changed* and stays disabled until the user approves it
  again.
- **Declining:** a source the user declined is not asked about again until it changes.
- **Disabling** takes effect at the next start. Classes already in use (in a protocol or pipeline) are not torn out
  of a running session.
- **Limit:** an editable install that changes code without changing its version keeps its approval. The approval is
  consent to run that distribution, not a sandbox: an enabled plugin runs with the user's permissions, as the prompt
  says.

### 4. Failure isolation
- An import that fails, `SystemExit` included, marks its source *failed* with the error. A class that fails its checks
  is left out with the reason.
- In both cases the other classes and sources still load, and MolForge starts.
- Problems show in Window › Plugins and `molforge plugins list`.

### 5. Built-ins
- MolForge's own stages, modifiers, schedulers and force fields are registered through the same registries and
  checks. They are not discovered through entry points, so an editable install whose metadata is stale cannot lose
  them.
- **SLURM and PBS are now `Backend` classes like any plugin's.** Everything that differed per scheduler is a method or
  attribute of the class, not an `if` on the scheduler's name:
  - the bundle's submit lines and queue command;
  - the account directive;
  - the QM job header;
  - the scheduler's output files.
- The built-in formats keep their own code paths. A plugin format goes through the same import pipeline afterwards:
  bond orders worked out from the geometry, the total-charge question, the report.

### 6. Where plugins appear

| Kind | Where it appears |
|---|---|
| Stages | Protocol page, **+ Plugin Stage**; recognised when a script is read back |
| Modifiers | Analyze › Add Modifier, under their own group; recognised in saved pipelines |
| Readers | the Import window's file filter |
| Writers | `write_structure` by extension |
| Trajectory readers | an Analyze source picks one when its `detect()` matches; NetCDF first, then plugins, then the text dump |
| Schedulers | the cluster form; job scripts rendered from the class's template; bundles and QM bundles |

**Window › Plugins…** lists every source with a switch, its status, what it adds, its path and any problem. At start,
a non-blocking **New Plugins Found** window lists undecided sources with nothing ticked. The CLI has
`molforge plugins list | enable [--yes] | disable`.

### 7. The example package
`examples/molforge-example-plugin` contains:
- a centre-of-mass modifier;
- an NVE stage;
- a Turbomole `coord` reader and writer;
- a GROMACS `.gro` trajectory reader;
- an LSF scheduler (written from LSF's documentation, not run on an LSF cluster).

It is built and installed with `uv pip` in the 5.1 check. The tests install it as pip would (a dist-info with its
entry points) without network access.

## Consequences
- A drop-in force-field file that used to load at start now asks once.
- Not in v1:
  - the builders group;
  - trajectory writers;
  - unloading a plugin without a restart.
- The API may change before 1.0.0; each change is named in the CHANGELOG.
