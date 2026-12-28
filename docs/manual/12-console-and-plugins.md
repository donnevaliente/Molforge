# 12. The Python console and plugins

MolForge can be extended in two ways. The **Python console** runs code on the open project: build, edit, pack,
analyse, and loop over anything the window does once. **Plugins** add things to MolForge itself: protocol stages,
analysis modifiers, file readers and writers, and job schedulers, which then appear in the window and on the command
line like MolForge's own.

Contents: [12.1 The console](#121-the-console) · [12.2 `mf`, function by function](#122-mf-function-by-function) ·
[12.3 Recipes](#123-recipes) · [12.4 Plugins: finding, enabling, trusting](#124-plugins-finding-enabling-trusting) ·
[12.5 Writing a plugin](#125-writing-a-plugin) · [12.6 `molforge.api`](#126-molforgeapi) ·
[12.7 In the window and on the command line](#127-in-the-window-and-on-the-command-line)

## 12.1 The console

**Window › Python Console** opens IPython in a window of its own. It runs in MolForge's own process, so it works on
the same objects as the window: change the molecule in the console and the Build page redraws it; open a job on
Analyze and the console's `pipeline` is that job's pipeline.

![The Python console after four lines](img/cp-01-console.png)

| | |
|---|---|
| 1 | Which console this is: IPython, in MolForge's own process. |
| 2 | **Save Session as Script…** (below). |
| 3 | The console. The first lines list the names and the most used calls. Here `mf` shows the session (the project, the molecule, whether there is a box), the molecule has 9 atoms and the box 990, and `mf.build` made propanol (12 atoms) the current molecule, which the Build page then shows. |

| Name | What it is |
|---|---|
| `mf` | the session: the window's objects and the actions that keep them consistent (§12.2). `help(mf)` lists them. |
| `project` | the open project (`project.root` is its folder), or `None` |
| `molecule` | the current molecule, a `System` (atoms, bonds, positions, types once assigned) |
| `box` | the packed box, a `System`, or `None` |
| `protocol` | the protocol on the Protocol page |
| `pipeline` | the Analyze page's pipeline, or `None` before a run is opened |
| `api` | `molforge.api` (§12.6) |

These names follow the window: after you build a new molecule or open another job, `molecule` and `pipeline` are
the new ones in the next line you type.

Two rules keep the window and the console consistent:

1. **Edits go through `mf.edit`**, so they are one step of **Edit › Undo**, and the window redraws after them.
2. **Long work goes to a background task** (`mf.run`, `mf.pack`, `mf.compute`), because code typed in the console
   runs on the window's thread: a long loop typed directly freezes the window until it ends. Tasks show in
   **Activity** with **Cancel**, and `mf.wait(task)` waits for one while the window keeps responding.

**Save Session as Script…** writes everything you typed to `<project>/scripts/console_<date-time>.py`, a record of
what you did and a start for a script.

When IPython cannot be loaded, a simpler console built on Python's `code` module opens instead, with the same names.

## 12.2 `mf`, function by function

The functions and names in this section keep working through every MolForge 1.x release. If one is to change, it is
deprecated first: it still works, and the console prints a warning naming its replacement, for at least one minor
release. `mf.state` and `mf.analyze` stay too, but what they hold is the window's own and may change. A script that
keeps to this section keeps working after an upgrade.

### The live objects

`mf.project`, `mf.molecule`, `mf.box`, `mf.protocol`, `mf.pipeline` are always the window's current ones (the plain
names above are copies refreshed after each line). `mf.state` is the window's whole state, `mf.undo_stack` the
molecule's undo history, `mf.analyze` the Analyze page itself.

```python
mf                       # <MolForge session: C:\...\ethanol_box; molecule ethanol; box yes>
mf.molecule.n_atoms      # 9
mf.box.cell              # the box's cell
mf.project.root          # WindowsPath('C:/.../ethanol_box')
```

### `mf.build(smiles, name="molecule")`

A molecule from SMILES (RDKit ETKDG, then MMFF94), made the current molecule, as **Build Molecule** does. It starts
its own undo history. Returns the `System`.

```python
mf.build("CCO", "ethanol")
mf.build("c1ccccc1O", "phenol")
```

### `mf.set_molecule(system)`

Make any `System` the current molecule: one you read from a file, built in a loop, or took from a QM result.

```python
from molforge.core.io.importers import read_structure
r = read_structure("ligand.mol2")
mf.set_molecule(r.combined)          # everything in the file; r.molecules[0] for the first molecule alone
```

### `with mf.edit(label):`

Change the current molecule as one undo step. Inside the block the molecule is yours to change; after it the window
redraws, and the force-field assignment is dropped because it no longer matches (as after a drawing edit).

```python
with mf.edit("rename") as m:          # m is the current molecule
    m.name = "etoh"

with mf.edit("move up 2 Å") as m:
    m.positions[:, 2] += 2.0
```

An edit that raises an error inside the block is undone at once and leaves no step behind.

**Edit › Undo** (or `mf.undo()`) reverts the whole block. `mf.redo()` does it again.

### `mf.run(fn, *args, name=None, **kwargs)`

Run any function as a background task. Returns a task with `done`, `result`, `error` and `cancel()`. If `fn` has a
parameter called `cancelled`, it receives a function that returns `True` once **Cancel** was pressed, so a loop can
stop cleanly.

```python
def scan(n, cancelled):
    out = []
    for k in range(n):
        if cancelled():
            break
        out.append(k * k)          # one long step per iteration
    return out

t = mf.run(scan, 100, name="my scan")
mf.wait(t)                          # [0, 1, 4, ...]
```

### `mf.wait(task, timeout=None)`

Wait for a task while the window keeps responding. Returns its result, or raises its error. With `timeout` (seconds)
it raises `TimeoutError` instead of waiting longer.

### `mf.pack(species, density=0.7, edge=None, tolerance=2.0, seed=1234, forcefield="gaff2", charges="resp")`

Pack a box as **Pack Box…** does. `species` is a list of `(System, count)`. Species that are not typed yet are typed
first with `forcefield` and `charges`. Give `density` (g/cm³) or `edge` (Å, a cubic box); `edge` wins. The box
becomes the window's box when the task ends.

```python
etoh = mf.build("CCO", "ethanol")
t = mf.pack([(etoh, 200)], density=0.7)
mf.wait(t)

# a mixture, previewed with Gasteiger charges
water = mf.build("O", "water")
mf.wait(mf.pack([(etoh, 100), (water, 300)], density=0.9, charges="gasteiger"))

# a fixed 40 Å box
mf.wait(mf.pack([(etoh, 300)], edge=40.0))
```

### `mf.open_job(folder)`

Open a job folder (or a results folder) on the Analyze page, as **Open Job Folder…**. Returns its pipeline.

```python
mf.open_job(project.root / "jobs" / "20261128-101500-3fa2c1")
```

### `mf.add_modifier(name, **settings)`

Add a modifier by its class name with the settings you give, and return its index in the pipeline. The class
names are the ones in the table below; an unknown name lists them all.

```python
j = mf.add_modifier("RDF", cutoff=8.0, bins=160, pairs=["O-O", "O-H"])
mf.add_modifier("Select", expression='element == "O"')
```

| Class name | In the window |
|---|---|
| `Select`, `AssignColor`, `ComputeProperty`, `Coordination`, `Clusters`, `BondsFromDistances` | General, per frame |
| `RDF`, `MSD`, `Profile`, `TimeSeries`, `ThermoSeries`, `Scattering`, `Species` | General, whole trajectory |
| `CrosslinkDensity`, `LoopsAndDanglingEnds`, `GelPoint`, `RadiusOfGyration`, `FreeVolume`, `BondExchange`, `CoolingScanDensity` | Polymer & Network |

Each setting is a field of the modifier: `help(api.Modifier)` and, for one modifier,
`help(type(pipeline.modifiers[j]))` list them with their defaults.

### `mf.compute(j)` and `mf.results(j)`

`mf.compute(j)` computes whole-trajectory modifier `j` in the background (as **Compute**) and returns the task.
`mf.results(j)` returns its tables once computed (a dict of name → `Table`, `None` before).

```python
mf.wait(mf.compute(j))
rdf = mf.results(j)["rdf"]
rdf.columns["r"], rdf.columns["g_O-O"]
```

### `mf.frame(i=0)`

Frame `i` (from 0) after every per-frame modifier: its `particles` (per-atom columns) and `attributes` (timestep,
time, volume, values modifiers added). It runs at once, which is fine for one frame.

```python
fr = mf.frame(0)
fr.particles["coordination"].mean()
fr.attributes["n_selected"]
```

## 12.3 Recipes

**The RDF at several cutoffs:**

```python
mf.open_job(project.root / "jobs" / "20261128-101500-3fa2c1")
for rc in (6.0, 8.0, 10.0):
    j = mf.add_modifier("RDF", cutoff=rc, pairs=["O-O"])
    mf.wait(mf.compute(j))
    t = mf.results(j)["rdf"]
    print(rc, t.columns["r"][t.columns["g_O-O"].argmax()])
```

**Three alcohols, one box each, in turn:**

```python
for smi, name in (("CO", "methanol"), ("CCO", "ethanol"), ("CCCO", "propanol")):
    m = mf.build(smi, name)
    mf.wait(mf.pack([(m, 200)], density=0.7))
    # the window now holds this box: create the protocol and run it from the Protocol and Jobs pages,
    # or keep a copy: box.copy()
```

**Count the oxygen atoms within 3.5 Å of each other in every frame:**

```python
mf.add_modifier("Select", expression='element == "O"')
mf.add_modifier("Coordination", cutoff=3.5, only_selected=True)
j = mf.add_modifier("TimeSeries", quantities=["mean(coordination)"])
mf.wait(mf.compute(j))
mf.results(j)["series"].columns["mean(coordination)"]
```

**Anything without the window:** the same modules work in a plain Python script, without `mf`. A saved pipeline
(`analysis/analysis_NAME.py`) is such a script, and `molforge analyse` runs it (Chapter 11).

## 12.4 Plugins: finding, enabling, trusting

A plugin is Python code that adds to MolForge:

| Kind | What it adds | Where it appears |
|---|---|---|
| Protocol stage | a new kind of stage, with its settings and the LAMMPS lines it writes | **+ Plugin Stage** on the Protocol page |
| Analysis modifier | a per-frame or whole-trajectory analysis | **Analyze › Add Modifier ›** its group |
| Reader or writer | a structure format to import or export, or a trajectory format to analyse | **File › Import Structure…**, the Analyze page's **Open Job Folder…** |
| Job scheduler | a batch system other than SLURM and PBS | the scheduler choice of a cluster profile |
| Force field | a force field (ADR-0022) | the Force Field page |

MolForge finds plugins in two places:

- **Installed packages** that declare entry points in the groups `molforge.stages`, `molforge.modifiers`,
  `molforge.io`, `molforge.backends`, `molforge.forcefields`. This needs MolForge installed from the source
  (Chapter 1, "From the source"): `pip install` the package into MolForge's environment.
- **Drop-in files**: a `.py` file in `~\.molforge\plugins\` (or the folder `MOLFORGE_PLUGIN_DIR` names) that lists its
  classes in `PLUGINS`. This works with the installed MolForge too; such a file can import what MolForge ships
  (NumPy, SciPy, RDKit, ASE…) but nothing else.

**A plugin runs with your permissions**: it can read and change your files and use your network connections, as any
program you start can. So MolForge lists the plugins it found *without running them*, and every new plugin starts
**disabled**. **Window › Plugins…** (or `molforge plugins list`) shows each one's name and the path of its code; a
plugin runs only after you enable it. Enabling loads it at once; disabling takes effect at the next start of
MolForge. When MolForge starts and finds a plugin you have not decided on, it shows it in the **New Plugins** dialog:

![The New Plugins dialog: a drop-in file found](img/cp-02-new-plugins.png)

| | |
|---|---|
| 1 | Each plugin found, not ticked: its name, whether it is a drop-in file or part of a package, and under it the path of its code. |
| 2 | **Enable Selected** runs the ticked ones from now on. |
| 3 | **Keep All Disabled** records that you said no; MolForge asks again only if the code changes. |
| 4 | **Decide Later** closes the dialog; MolForge asks again at its next start. |

**Window › Plugins…** lists every plugin found and changes your decisions:

![The Plugins window, the plugin enabled](img/cp-03-plugins.png)

| | Column or control | What it shows |
|---|---|---|
| 1 | **On** | Tick to enable (MolForge first shows the plugin's name and path and asks); untick to disable. |
| 2 | **Plugin** | Its name: a drop-in file's name without `.py`, or the entry point's name. |
| 3 | **Adds** | What it registered: here an analysis modifier, *Centre of mass*. A plugin not enabled says *(not loaded)*. |
| 4 | **Status** | *New: not enabled*, *Changed since enabled: not enabled*, *Disabled*, *Enabled* or *Failed to load*. |
| 5 | **Where** | The path of its code. |
| 6 | **Drop-in folder** | Where drop-in files are looked for. |
| 7 | **Open Folder** | Opens that folder in Explorer. |
| 8 | **The note** | Disabling waits for the next start. |

The box under the table lists the problems: a plugin that failed to load or whose classes did not pass the checks,
with the reason (*No problems.* here).

Your decision is tied to the code you approved: a drop-in file's checksum, or a package's name and version. When the
file changes or the package is updated, the plugin is disabled again until you approve it again. Decisions are kept
in `~\.molforge\plugins.json`.

A plugin that fails to load, or whose classes do not pass MolForge's checks, is reported (in **Window › Plugins…** and
the Log) and left out; MolForge and the other plugins carry on. A plugin cannot replace one of MolForge's own stages,
modifiers, formats or schedulers.

```
molforge plugins list
molforge plugins enable center_of_mass
molforge plugins disable center_of_mass
```

## 12.5 Writing a plugin

Every plugin class derives from a base class in `molforge.api` and declares the API version it was written for:
`molforge_api = "1.0"`. The API is **v1 (provisional)**: until MolForge 1.0 it may still change, and every change is
listed in the CHANGELOG. From 1.0 the names in `molforge.api` and the members a plugin uses keep working until 2.0.
A member that is to go is deprecated first: it keeps working, and **Window › Plugins** says *uses deprecated API* on
the plugin's row, with the replacement in the box below. A plugin that needs a later API (`"1.3"`) is refused by an
older MolForge with both versions named.

The example package `examples/molforge-example-plugin` in MolForge's repository has one plugin of each kind, and is
the best starting point. Its pieces:

### An analysis modifier

A dataclass: its fields, all with defaults, are its settings, and MolForge builds the settings form from them.
A per-frame modifier (`kind = "frame"`, the default) implements `evaluate(frame, ctx)` and returns the frame.

```python
# ~/.molforge/plugins/centre_of_mass.py
from dataclasses import dataclass

import numpy as np

from molforge.api import Frame, Modifier


@dataclass
class CenterOfMass(Modifier):
    """The centre of mass of the selected atoms (all atoms when nothing is selected)."""
    mass_weighted: bool = True          # a setting

    molforge_api = "1.0"
    title = "Centre of mass"
    group = "My modifiers"              # the sub-menu of Add Modifier

    def evaluate(self, frame: Frame, ctx) -> Frame:
        sel = frame.selection()
        pos = frame.unwrapped()[sel]
        m = frame.particles.get("mass")
        w = np.asarray(m, float)[sel] if (m is not None and self.mass_weighted) else np.ones(len(pos))
        com = (pos * w[:, None]).sum(axis=0) / w.sum()
        frame.attributes.update(com_x=float(com[0]), com_y=float(com[1]), com_z=float(com[2]))
        return frame


PLUGINS = [CenterOfMass]
```

`frame.particles` holds the per-atom columns (`position`, `id`, `type`, `mol`, `mass`, `charge`, `image`, `element`,
`type_label` and what earlier modifiers added); `frame.set(name, values)` adds or replaces one. `frame.attributes`
holds the frame's global values; a **Time series** can plot what you put there (`com_z` above).

Saved as `centre_of_mass.py` in the drop-in folder and enabled, it appears under its group in **Add Modifier**:

![Add Modifier with the plugin's group](img/cp-04-plugin-modifier.png)

A whole-trajectory modifier sets `kind = "trajectory"` and implements `compute(pipeline, index, progress, cancel)`,
returning named `Table`s, which the window plots, tabulates and exports:

```python
from dataclasses import dataclass

import numpy as np

from molforge.api import Cancelled, Modifier, Table


@dataclass
class MeanZ(Modifier):
    every: int = 1

    molforge_api = "1.0"
    title = "Mean height"
    group = "My modifiers"
    kind = "trajectory"

    def compute(self, pipeline, index, progress=None, cancel=None):
        frames = range(0, len(pipeline), self.every)
        t, z = [], []
        for k, i in enumerate(frames):
            if cancel is not None and cancel.is_set():
                raise Cancelled()
            fr = pipeline.frame(i, upto=index)          # the frame after the modifiers above this one
            t.append(float(fr.attributes.get("time_ps") or 0.0))
            z.append(float(fr.unwrapped()[fr.selection(), 2].mean()))
            if progress:
                progress((k + 1) / len(frames))
        return {"mean_z": Table("mean_z", {"time_ps": np.array(t), "z": np.array(z)},
                                {"time_ps": "ps", "z": "Å"}, {"frames": f"every {self.every}"})}


PLUGINS = [MeanZ]
```

### A protocol stage

`kind` (a short id), `title`, `schema` (each setting's default, unit and help) and `body(ctx)`, the LAMMPS lines.
Name the stage's variables `<stage id>_<setting>` with `var_lines`: the Protocol page then edits the stage and the
script both ways, as it does for MolForge's own stages. `lammps_value` writes a setting in the box's units.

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


PLUGINS = [NVELimit]
```

### A structure reader or writer

A reader sets `name`, `description` and `extensions`, and `read(path)` returns a list of `StructureRecord`s (elements,
positions in Å, and when the file has them: bonds, total charge, multiplicity, cell, partial charges). Without bonds,
MolForge finds them from the distances and asks for the total charge, as for an XYZ file. A writer implements
`write(system, path)`.

```python
import numpy as np

from molforge.api import StructureReader, StructureRecord


class XYZNm(StructureReader):
    """XYZ with coordinates in nanometres."""
    molforge_api = "1.0"
    name = "XYZ (nm)"
    description = "XYZ file in nanometres"
    extensions = (".xyznm",)

    def read(self, path):
        lines = open(path, encoding="utf-8").read().splitlines()
        n = int(lines[0])
        rows = [ln.split() for ln in lines[2:2 + n]]
        return [StructureRecord([r[0] for r in rows], np.array([[float(v) for v in r[1:4]] for r in rows]) * 10.0,
                                title=lines[1].strip())]


PLUGINS = [XYZNm]
```

A trajectory reader (`TrajectoryReader`) is constructed as `Reader(path, timestep_fs)`, lists `timesteps`, and
returns frame `k` as a `DumpFrame`; the example package reads GROMACS `.gro` files this way.

### A job scheduler

A `Backend` holds everything MolForge does differently per scheduler: the job-script template, how a job is
submitted, followed and cancelled, and what bundles write. The example package's `Lsf` (IBM Spectrum LSF: `bsub`,
`bjobs`, `bkill`) implements every method; start from it rather than from scratch. The methods:

| Method | Returns |
|---|---|
| `account_directive(account)` | the job-script line that charges an allocation (`#BSUB -P …`) |
| `submit_command(remote_dir)`, `parse_submit(stdout)` | the command that submits, and the job id read from its output |
| `status_commands(job_id)`, `parse_status(i, stdout)` | the commands that ask about a job, and the state read from each (`pending`, `running`, `completed`, `failed`, `unknown`) |
| `cancel_command(job_id)` | the command that cancels |
| `queue_command(user)` | the command that lists a user's jobs (for the bundle README) |
| `bundle_submit()` | the shell lines a bundle's `submit.sh` uses |
| `qm_header(name, res)` | the directives of a one-node QM or training job |

### Packaging it

A drop-in file is enough for yourself. To share a plugin, make it a package and list each class under its group's
entry point:

```toml
[project.entry-points."molforge.modifiers"]
center_of_mass = "my_plugin.modifiers:CenterOfMass"

[project.entry-points."molforge.stages"]
nve_limit = "my_plugin.stages:NVELimit"
```

The entry point's name (`center_of_mass`) is the name `molforge plugins enable` takes. One entry point can list
several classes (`COORD = [CoordReader, CoordWriter]`).

## 12.6 `molforge.api`

The one module a plugin imports. Every name in it is part of API v1; on each class, the API reference marks the
members that are not (they may change in a 1.x release).

| Name | What it is |
|---|---|
| `API_VERSION`, `API_STATUS`, `API_LABEL` | `"1.0"`, `"provisional"`, `"v1 (provisional)"` |
| `GROUPS` | the entry-point group of each kind |
| `api_compatible(spec)` | whether a plugin's `molforge_api` fits this MolForge (`"1.N"` means 1.N or later, below 2; `">=1,<2"` as written) |
| `register(cls)` | register a class directly (what MolForge does for its own) |
| `PluginError` | raised for a class that cannot be registered; its message says why |
| `MolForgeDeprecationWarning` | the warning a deprecated member gives, naming its replacement |
| `Modifier`, `Frame`, `Bonds`, `Table`, `Context`, `Pipeline`, `Cancelled` | analysis modifiers |
| `Stage`, `Schema`, `lammps_value` | protocol stages |
| `StructureReader`, `StructureWriter`, `StructureRecord`, `TrajectoryReader`, `DumpFrame` | readers and writers |
| `Backend`, `Resources`, `walltime` | job schedulers: a job's resources (partition, nodes, tasks, GPUs, wall time, account) and wall-time formatting |
| `ForceFieldPlugin`, `Source`, `Combination`, `Conventions` | force fields |
| `System`, `Cell`, `TypeTable`, `TypeRow`, `Provenance` | MolForge's structures: atoms, bonds, cell, types, and where each parameter came from |

In the console, `help(api.Modifier)`, `help(api.Stage)` and so on print each one's full description.

## 12.7 In the window and on the command line

| In the window | On the command line |
|---|---|
| **Window › Python Console** | a Python script that imports MolForge's modules (it has no `mf`); a saved pipeline runs with `molforge analyse myproj NAME` |
| **Save Session as Script…** | the saved file runs again in the console with `%run -i "path"` (it uses `mf`, so it needs the window) |
| **Window › Plugins…** | `molforge plugins list` (each plugin, its status and what it adds) |
| **On** ticked, or **Enable Selected** | `molforge plugins enable NAME` (it shows the name and path and asks first) |
| **On** unticked | `molforge plugins disable NAME` |
| **Open Folder** | the folder itself: `~\.molforge\plugins\`, or the one `MOLFORGE_PLUGIN_DIR` names |
| **New Plugins** at start | `molforge plugins list` shows the plugins you have not decided on |

`NAME` is the plugin's name as `molforge plugins list` and the **Plugin** column show it: `centre_of_mass` for the
drop-in file of §12.5, `center_of_mass` for the example package's modifier.
