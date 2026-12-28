"""A protocol stage: NVE with each atom's step capped (LAMMPS fix nve/limit), for relaxing a freshly packed box
whose close contacts would blow up an ordinary integrator. MolForge has no stage of its own for it."""
from __future__ import annotations

from dataclasses import dataclass
from typing import ClassVar

from molforge.api import Schema, Stage, lammps_value


@dataclass
class NVELimit(Stage):
    """``fix nve/limit xmax`` for ``steps`` steps. Its variables are named ``<stage id>_<setting>``, as the built-in stages',
    so the Protocol page edits the stage and the script both ways. ``lammps_value`` writes a setting in the box's units
    (the timestep is given in fs; a metal-units box needs ps)."""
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
