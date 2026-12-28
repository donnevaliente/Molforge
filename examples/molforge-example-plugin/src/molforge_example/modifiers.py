"""An analysis modifier: the centre of mass of the selected atoms in every frame."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from molforge.api import Frame, Modifier


@dataclass
class CenterOfMass(Modifier):
    """The centre of mass of the selected atoms (all atoms when nothing is selected), from unwrapped positions.
    Writes the global attributes ``com_x``, ``com_y`` and ``com_z`` (Å), which Time series can plot. Without a
    ``mass`` column every atom weighs the same (``mass_weighted`` off gives the centroid on purpose)."""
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
