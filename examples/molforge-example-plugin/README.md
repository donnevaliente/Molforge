# molforge-example-plugin

One MolForge plugin of each kind, written against the plugin API `v1 (provisional)` (`molforge.api`):

| Entry-point group | Name | Class | What it adds |
|---|---|---|---|
| `molforge.modifiers` | `center_of_mass` | `CenterOfMass` | **Analyze › Add Modifier › Example plugin › Centre of mass**: `com_x`, `com_y`, `com_z` per frame |
| `molforge.stages` | `nve_limit` | `NVELimit` | **NVE/limit (capped displacement)** on the Protocol page |
| `molforge.io` | `turbomole_coord` | `CoordReader`, `CoordWriter` | Import and export of Turbomole `coord` files (named `*.coord` here) |
| `molforge.io` | `gro_trajectory` | `GroTrajectory` | GROMACS `.gro` trajectories as an Analyze source |
| `molforge.backends` | `lsf` | `Lsf` | **LSF** in the cluster form: `bsub`, `bjobs`, `bkill` (written from LSF's documentation; not run on an LSF cluster) |

## Install

Into the environment MolForge runs in:

```
pip install ./examples/molforge-example-plugin
```

MolForge then lists the five sources in **Window › Plugins** (or `molforge plugins list`), **disabled**. Each one
runs only after you enable it, having seen its name and path:

```
molforge plugins enable center_of_mass
```

To try a plugin without packaging it, put a `.py` file in the drop-in folder (`~/.molforge/plugins/`) that lists its
classes:

```python
from molforge_example.modifiers import CenterOfMass
PLUGINS = [CenterOfMass]
```

## Writing your own

- Derive from a base class in `molforge.api` and declare `molforge_api = "1.0"`.
- Stage settings are the `schema` dictionary; modifier settings are dataclass fields with defaults. MolForge builds
  the forms from them, as it does for its own stages and modifiers.
- A plugin cannot replace one of MolForge's own stages, modifiers, file formats or schedulers; pick new names.
- The API is provisional until MolForge 1.0.0: changes are listed in MolForge's CHANGELOG.
