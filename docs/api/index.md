# MolForge plugin API reference

Every name in `molforge.api`, the one module a plugin imports (ADR-0027). The developer guide
(`docs/developer/`) explains how the pieces fit; this page is generated from the docstrings, and a test checks that
every exported class, method and function has one.

**What is promised (ADR-0036).** Every name on this page is part of plugin API v1. On each class, the members a
plugin implements or calls are promised: from MolForge 1.0.0 each keeps its name, its signature (new optional
keyword arguments allowed), its meaning and its units until 2.0. The other members are marked *Not part of plugin
API v1*: they are reachable but may change in a 1.x release.

**Versions.** `molforge_api = "1.0"` declares the API a plugin was written for. A version `"1.N"` means
`">=1.N,<2"`: the API's minor number rises when names or members are added, and a plugin that uses them needs that
version. A specifier (`">=1,<2"`) is read as written.

**Deprecation.** A promised member that is to go is first deprecated: it keeps working until 2.0 and raises a
`MolForgeDeprecationWarning` once per plugin, naming its replacement. The warning is shown on the plugin's row in
Window › Plugins and in `molforge plugins list`, and the member is listed under *Deprecated* in the CHANGELOG.

```{eval-rst}
.. automodule:: molforge.api
   :no-members:
```

## Version

```{eval-rst}
.. autodata:: molforge.api.API_VERSION
.. autodata:: molforge.api.API_STATUS
.. autodata:: molforge.api.API_LABEL
.. data:: molforge.api.GROUPS

   The entry-point group of each plugin kind, ``{kind: group}``: ``forcefields``, ``stages``, ``modifiers``, ``io``
   and ``backends``, each ``molforge.<kind>``. A package lists its plugin classes under these groups.

.. autofunction:: molforge.api.api_compatible
.. autofunction:: molforge.api.register
.. autoexception:: molforge.api.PluginError
.. autoexception:: molforge.api.MolForgeDeprecationWarning
```

## Protocol stages

```{eval-rst}
.. autoclass:: molforge.api.Stage
.. data:: molforge.api.Schema

   The settings a stage or a module declares: ``{name: (default, unit, help)}``. The default's type (int, float,
   bool, str) gives the field in the window; the unit and the help are shown beside it.

.. autofunction:: molforge.api.lammps_value
```

## Analysis modifiers

```{eval-rst}
.. autoclass:: molforge.api.Modifier
.. autoclass:: molforge.api.Context
.. autoclass:: molforge.api.Pipeline
   :no-undoc-members:
.. autoclass:: molforge.api.Frame
.. autoclass:: molforge.api.Bonds
.. autoclass:: molforge.api.Table
.. autoexception:: molforge.api.Cancelled
```

## File formats

```{eval-rst}
.. autoclass:: molforge.api.StructureReader
.. autoclass:: molforge.api.StructureWriter
.. autoclass:: molforge.api.StructureRecord
.. autoclass:: molforge.api.TrajectoryReader
.. autoclass:: molforge.api.DumpFrame
```

## Batch schedulers

```{eval-rst}
.. autoclass:: molforge.api.Backend
.. autoclass:: molforge.api.Resources
.. autofunction:: molforge.api.walltime
```

## Force fields

```{eval-rst}
.. autoclass:: molforge.api.ForceFieldPlugin
.. autoclass:: molforge.api.Conventions
.. autoclass:: molforge.api.Source
.. autoclass:: molforge.api.Combination
```

## The structure model

```{eval-rst}
.. autoclass:: molforge.api.System
.. autoclass:: molforge.api.Cell
.. autoclass:: molforge.api.Provenance
.. autoclass:: molforge.api.TypeTable
.. autoclass:: molforge.api.TypeRow
```

## Types you meet but do not import

A plugin receives these from MolForge or passes them back, but never imports them: they are not part of
`molforge.api`, and their module may move. Nothing on them is promised beyond what the exported names say.

```{eval-rst}
.. autoclass:: molforge.core.plugins.Registered

   What ``register`` returns: the kind, the id and the title of the class it registered.

.. autoclass:: molforge.core.analysis.pipeline.pipeline.DiskCache
   :members: __init__

   The folder where a ``Pipeline`` keeps whole-trajectory results (``Pipeline(..., disk_cache=...)``): ``True`` for
   the default folder, a path, or ``None`` for no disk cache.
```
