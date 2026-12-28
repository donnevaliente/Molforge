"""What plugin API v1 promises (ADR-0036, accepted 2026-12-07).

Every name ``molforge.api`` exports is promised. On each exported class, the members below are **promised**: from
MolForge 1.0.0 each keeps its name, its signature (new optional keyword arguments allowed), its meaning and its
units until 2.0, and is deprecated before it goes (``deprecated``). Every other public member is **reachable, not
promised**: it may change in a 1.x release, named in the CHANGELOG. ``ALL`` promises every public member of a class.

``scripts/api_snapshot.py`` records the tiers with the surface; ``tests/test_api_surface.py`` checks that every
promised member exists, and the API reference marks the members that are not promised.
"""
from __future__ import annotations

ALL = "*"

PROMISED: dict[str, str | tuple[str, ...]] = {
    # protocol stages: the hooks and the fields a saved protocol holds; not how a script is written and read back
    "Stage": ("molforge_api", "kind", "title", "schema", "body", "var_lines", "id", "name", "params", "enabled"),
    "Schema": ALL,
    # analysis modifiers: the hooks and the settings; not the cache key or the figure writer
    "Modifier": ("molforge_api", "title", "group", "kind", "cites", "enabled", "evaluate", "compute", "settings"),
    "Context": ALL,
    "Pipeline": ("frame", "frames", "results", "source", "modifiers", "name"),
    "Frame": ("particles", "attributes", "positions", "cell", "bonds", "timestep", "n_atoms", "selection",
              "unwrapped", "set", "copy"),
    "Bonds": ("pairs", "types", "source", "source_step", "vectors", "note", "empty"),
    "Table": ("name", "columns", "units", "meta"),
    "Cancelled": ALL,
    "PluginError": ALL,
    "MolForgeDeprecationWarning": ALL,
    # file formats: every member is a hook or a field the formats exchange
    "StructureReader": ALL, "StructureWriter": ALL, "TrajectoryReader": ALL, "StructureRecord": ALL,
    "DumpFrame": ALL,
    # schedulers: every member of Backend is a hook; Resources is what a job asks for
    "Backend": ALL, "Resources": ALL,
    # force fields: ADR-0022's contract
    "ForceFieldPlugin": ALL, "Conventions": ALL, "Source": ALL, "Combination": ALL,
    # the structure model: what a plugin reads and the edits it makes; not topology perception or summaries
    "System": ("name", "elements", "symbols", "positions", "cell", "types", "meta", "n_atoms", "n_bonds", "masses",
               "net_charge", "total_mass_amu", "molecule_ids", "neighbors", "copy", "add_atoms", "add_bonds",
               "delete_atoms"),
    "Cell": ALL, "TypeTable": ALL, "TypeRow": ALL, "Provenance": ALL,
    # functions and values
    "api_compatible": ALL, "register": ALL, "lammps_value": ALL, "walltime": ALL,
    "API_VERSION": ALL, "API_STATUS": ALL, "API_LABEL": ALL, "GROUPS": ALL,
}

# The console's promise (ADR-0036 §4, manual §12.2): these ``mf`` members keep working through 1.x, and a change is
# deprecated (a warning printed in the console) for at least one minor release first. ``state`` and ``analyze`` are
# the window's own objects: they stay, but what they hold is not promised.
CONSOLE_PROMISED: tuple[str, ...] = (
    "project", "molecule", "box", "protocol", "pipeline", "undo_stack", "state", "analyze", "build", "set_molecule",
    "edit", "undo", "redo", "run", "wait", "pack", "open_job", "add_modifier", "compute", "results", "frame",
)


def promised(name: str, member: str) -> bool:
    """Whether ``member`` of the exported ``name`` is promised (every public member when the class is ``ALL``)."""
    tier = PROMISED.get(name)
    return tier == ALL or (isinstance(tier, tuple) and member in tier)
