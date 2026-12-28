# 2. Plugins

A plugin adds a protocol stage, an analysis modifier, a file format, a batch scheduler or a force field. It imports
only `molforge.api`, and MolForge treats it exactly as one of its own once the user has enabled it (ADR-0027).

## The life of a plugin

1. **Discovery, without running code.** MolForge lists two kinds of source:
   - an **installed distribution's entry point**, in one of the groups below (read from the distribution's metadata);
   - a **drop-in file**, `~/.molforge/plugins/*.py` (`MOLFORGE_HOME` moves the folder), which lists its classes in a
     module-level `PLUGINS = [...]`.
   Nothing is imported while listing.
2. **Approval.** A new source is shown with its name and path in **Window › Plugins** (or `molforge plugins list`)
   and stays disabled until the user enables it. The approval is tied to a fingerprint: a drop-in file's SHA-256, a
   distribution's name and version. A changed file or a new version is shown as *changed* and is disabled again
   until re-approved. An approval is consent to run the code with the user's permissions, not a sandbox.
3. **Registration and its checks.** On the next start an enabled source is imported and each class is checked
   (below). A class that fails is left out with the reason; an import that fails (even with `SystemExit`) marks the
   whole source *failed*. Either way the rest of MolForge starts normally.
4. **Use.** A registered class appears where MolForge's own of that kind appear: stages under the Protocol page's
   **+ Plugin Stage** button, modifiers in the Analyze page, formats in the file dialogs, schedulers in the cluster form,
   force fields in the Force Field page.

## The groups and what each class must do

| Entry-point group | Base class (`molforge.api`) | Checked at registration |
|---|---|---|
| `molforge.stages` | `Stage` | a new lower-case `kind`; `body()` defined and working on the defaults |
| `molforge.modifiers` | `Modifier` | a dataclass, every setting with a default; a new class name |
| `molforge.io` | `StructureReader`, `StructureWriter`, `TrajectoryReader` | extensions no other reader or writer claims; `read` / `write` / `frame` defined |
| `molforge.backends` | `Backend` | a new lower-case `name`; every method; `template`, `submit_exe`, `script_name` |
| `molforge.forcefields` | `ForceFieldPlugin` | ADR-0022's checks (chapter 3) |

Two rules for every kind:
- **Declare the API version yourself:** `molforge_api = "1.0"` (the version whose additions you use; see
  *Versions*), or a specifier such as `">=1,<2"`. A class that only
  inherits the base class's value is refused, so a plugin never claims a version by accident.
- **No replacements.** A plugin cannot take a name MolForge already uses (a stage kind, a modifier class name, an
  extension, a scheduler name). A saved protocol or pipeline therefore means the same with or without plugins.

## A protocol stage

A stage renders LAMMPS input lines. Its settings live in `schema`, `{name: (default, unit, help)}`; `var_lines`
writes them as LAMMPS variables named `<stage id>_<setting>`, so the Protocol page edits the stage and the script
both ways. `lammps_value(ctx, name, unit)` converts a setting to the box's unit system (a timestep in fs becomes ps
in a metal-units box).

```python
from dataclasses import dataclass
from typing import ClassVar

from molforge.api import Schema, Stage, lammps_value


@dataclass
class NVELimit(Stage):
    molforge_api: ClassVar[str] = "1.0"
    kind: ClassVar[str] = "nve_limit"
    title: ClassVar[str] = "NVE/limit (capped displacement)"
    schema: ClassVar[Schema] = {
        "timestep": (1.0, "fs", "integration timestep"),
        "steps": (5000, "steps", "run length"),
        "xmax": (0.1, "Å", "largest distance an atom moves in one step"),
        "thermo_every": (100, "steps", "thermo output interval"),
    }

    def body(self, ctx: dict) -> list[str]:
        i = self.id
        return self.var_lines(list(self.schema)) + [
            f"timestep        {lammps_value(ctx, f'{i}_timestep', 'fs')}",
            f"thermo          ${{{i}_thermo_every}}",
            f"fix             {i}_int all nve/limit {lammps_value(ctx, f'{i}_xmax', 'Å')}",
            f"run             ${{{i}_steps}}",
            f"unfix           {i}_int",
        ]
```

Name every fix and compute after the stage id (`{i}_int`) and unfix what you fix: stages follow one another in one
input, and a leftover fix changes the next stage's dynamics.

## An analysis modifier

A modifier is a dataclass whose fields (each with a default) are its settings; the settings make the cache key and
are what a saved pipeline stores. Two kinds:
- **`kind = "frame"`** (the default): `evaluate(frame, ctx) -> Frame`, called per frame, cached per frame. Write
  per-atom results into `frame.particles` and global ones into `frame.attributes` (Time series plots any global
  attribute).
- **`kind = "trajectory"`**: `compute(pipeline, index, progress, cancel) -> {name: Table}`, called once over the
  trajectory. Call `progress(fraction)` and return early when `cancel.is_set()`; the Analyze page's Cancel sets it.

```python
from dataclasses import dataclass

import numpy as np

from molforge.api import Frame, Modifier


@dataclass
class CenterOfMass(Modifier):
    mass_weighted: bool = True          # a setting: a dataclass field with a default

    molforge_api = "1.0"
    title = "Centre of mass"
    group = "Example plugin"

    def evaluate(self, frame: Frame, ctx) -> Frame:
        sel = frame.selection()
        pos = frame.unwrapped()[sel]
        m = frame.particles.get("mass")
        w = np.asarray(m, float)[sel] if (m is not None and self.mass_weighted) else np.ones(len(pos))
        if not len(pos) or w.sum() <= 0:
            raise ValueError("no atoms selected")
        com = (pos * w[:, None]).sum(axis=0) / w.sum()
        frame.attributes.update(com_x=float(com[0]), com_y=float(com[1]), com_z=float(com[2]))
        return frame
```

Raise an ordinary exception with a sentence a user can act on: the pipeline shows it on the modifier's row
(`ModifierError`) and the modifiers above it keep their results. Set `cites` to the ids of the libraries the
modifier runs, so `molforge cite` lists them for any saved pipeline that uses it.

## File formats

- **`StructureReader`**: `name`, `description`, `extensions` (".coord"), and `read(path) -> [StructureRecord]`. A
  record holds elements (symbols or atomic numbers), positions in Å, and what the file states: bonds with orders,
  total charge, multiplicity, cell, partial charges. Leave out what the file does not give: MolForge works out bond
  orders from the geometry and asks the user for a total charge the file does not state, never guessing silently.
- **`StructureWriter`**: `write(system, path)` from a `System`.
- **`TrajectoryReader`**: constructed as `Reader(path, timestep_fs)`; `timesteps` lists the frames' timesteps in file
  order and `frame(k)` returns a `DumpFrame`. Override `detect(path)` when the extension alone is ambiguous.

The example package's `formats.py` has a Turbomole `coord` reader and writer and a GROMACS `.gro` trajectory reader.

## A batch scheduler

A `Backend` holds everything MolForge does differently per scheduler; SLURM and PBS are built-in classes of the same
kind. Set `name` (stored in cluster profiles), `label`, `script_name`, `submit_exe`, `directive`, `workdir_var`,
`output_globs` and `template` (a Jinja2 job-script template), and implement:

| Method | Returns |
|---|---|
| `account_directive(account)` | the job-script line that charges an allocation |
| `bundle_submit()` | the `submit.sh` lines that submit the job and set `$id`, and the queue command; use `checked_submit(command, id_regex)` so a refused submission is never recorded as a job |
| `queue_command(user)` | the command that lists a user's jobs |
| `qm_header(name, res)` | the directives of a one-node QM or training job |
| `submit_command(remote_dir)`, `parse_submit(stdout)` | Submit to Cluster's command and the job id in its output |
| `status_commands(job_id)`, `parse_status(i, stdout)` | how a job's state is read, and the state |
| `cancel_command(job_id)` | how a job is cancelled |

The example package's `lsf.py` is an LSF backend written this way.

## Versions

The rules of ADR-0036 (accepted 2026-12-07):

- `API_VERSION` is "1.0"; `API_STATUS` is "provisional" until the MolForge 1.0.0 release, where it becomes
  "stable". During 0.x a change to the API is named in the CHANGELOG.
- **What is promised.** Every name `molforge.api` exports, and on each class the members a plugin implements or calls
  (`core/plugins/contract.py`; the reference marks the others *Not part of plugin API v1*). From 1.0.0 a promised
  member keeps its name, its signature (new optional keyword arguments allowed), its meaning and its units until 2.0.
  The other public members are reachable but may change in a 1.x release.
- **Versions within 1.x.** The minor number rises when names or members are added (1.1, 1.2…). Declare the version
  whose additions you use: `"1.N"` means `">=1.N,<2"`, so a plugin that needs 1.3 is refused, with both versions
  named, by a MolForge whose API is 1.2. A specifier (`">=1,<2"`) is read as written. `api_compatible(spec)` tells
  whether a declaration fits the running MolForge.
- **Deprecation.** A promised member that is to go is deprecated first: it keeps working until 2.0 and raises a
  `MolForgeDeprecationWarning` once per plugin, naming its replacement, pointed at your plugin's line. MolForge shows
  it on the plugin's row in Window › Plugins and in `molforge plugins list`, until the plugin changes. Overriding a
  deprecated hook is reported when the plugin loads. In a test, `warnings.simplefilter("error",
  MolForgeDeprecationWarning)` turns any use into a failure.
- **2.0** removes what 1.x deprecated, and refuses a plugin that declares 1.x with a message naming the API it was
  written for.

## Testing a plugin

Test the class the way MolForge will use it:
- **Registration:** `molforge.api.register(MyClass)` runs the same checks as loading and raises `PluginError` with the
  reason.
- **Behaviour:** a stage's `body(ctx)` on its defaults; a modifier's `evaluate` on a small `Frame`; a reader's `read`
  on a fixture file; a backend's `parse_submit` and `parse_status` on captured scheduler output (refusals included).
- **End to end:** `tests/test_plugin_api.py` shows how MolForge's own tests install the example package into a
  temporary site folder, approve it and load it; copy that pattern for a package's CI.

## Packaging

A package lists its classes under the entry-point groups in `pyproject.toml`:

```toml
[project.entry-points."molforge.modifiers"]
center_of_mass = "molforge_example.modifiers:CenterOfMass"

[project.entry-points."molforge.stages"]
nve_limit = "molforge_example.stages:NVELimit"
```

Declare no dependency on MolForge itself (it provides `molforge.api`), and state the licence. A single file can
instead go in the drop-in folder with `PLUGINS = [CenterOfMass]`.
