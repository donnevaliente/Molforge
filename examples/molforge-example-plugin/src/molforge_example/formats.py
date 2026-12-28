"""Readers and a writer: Turbomole ``coord`` structures (read and write) and GROMACS ``.gro`` trajectories (read).

The Turbomole file is usually called ``coord`` with no extension; this example uses ``.coord`` so that MolForge can
tell it by its name. Coordinates are in bohr (1 bohr = 0.529177210903 Å, CODATA 2018).
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from molforge.api import DumpFrame, StructureReader, StructureRecord, StructureWriter, TrajectoryReader

BOHR = 0.529177210903          # Å


class CoordReader(StructureReader):
    molforge_api = "1.0"
    name = "Turbomole coord"
    description = "Turbomole coord file ($coord block, bohr)"
    extensions = (".coord",)

    def read(self, path: Path) -> list[StructureRecord]:
        elements, pos, inside = [], [], False
        for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
            s = line.strip()
            if s.startswith("$"):
                inside = s.split()[0] == "$coord"
                continue
            if inside and s:
                x, y, z, el = s.split()[:4]
                elements.append(el.capitalize())
                pos.append([float(x), float(y), float(z)])
        if not elements:
            raise ValueError("no $coord block")
        # no bonds in the file: MolForge finds them from the distances and asks for the total charge
        return [StructureRecord(elements, np.array(pos) * BOHR, bonds=None, title=Path(path).stem)]


class CoordWriter(StructureWriter):
    molforge_api = "1.0"
    name = "Turbomole coord"
    description = "Turbomole coord file ($coord block, bohr)"
    extensions = (".coord",)

    def write(self, system, path: Path) -> None:
        lines = ["$coord"] + [f"{x / BOHR:20.14f} {y / BOHR:20.14f} {z / BOHR:20.14f}  {el.lower()}"
                              for el, (x, y, z) in zip(system.symbols(), system.positions)] + ["$end"]
        Path(path).write_text("\n".join(lines) + "\n", encoding="ascii")


COORD = [CoordReader, CoordWriter]          # one entry point can list several classes


class GroTrajectory(TrajectoryReader):
    """A GROMACS ``.gro`` file with one or more frames (nm, converted to Å). The atom names become the types, in
    order of first appearance; their first letter is the element. The timestep is the ``step=`` in a frame's title,
    or the frame's number."""
    molforge_api = "1.0"
    name = "GROMACS gro"
    description = "GROMACS .gro trajectory"
    extensions = (".gro",)

    def __init__(self, path: Path, timestep_fs: float | None = None):
        super().__init__(path, timestep_fs)
        self._offsets, self._steps = [], []
        with open(self.path, "rb") as f:
            k = 0
            while True:
                at = f.tell()
                title = f.readline()
                if not title.strip():
                    break
                n = int(f.readline())
                for _ in range(n + 1):
                    f.readline()
                m = re.search(rb"step=\s*(\d+)", title)
                self._offsets.append(at)
                self._steps.append(int(m.group(1)) if m else k)
                k += 1
        self._names: dict[str, int] = {}

    @property
    def timesteps(self) -> list[int]:
        return self._steps

    def frame(self, k: int) -> DumpFrame:
        with open(self.path, "rb") as f:
            f.seek(self._offsets[k])
            f.readline()
            n = int(f.readline())
            rows = [f.readline().decode() for _ in range(n)]
            box = [float(v) * 10.0 for v in f.readline().split()]
        names = [r[10:15].strip() for r in rows]
        for nm in names:
            self._names.setdefault(nm, len(self._names) + 1)
        xyz = np.array([[float(r[20:28]), float(r[28:36]), float(r[36:44])] for r in rows]) * 10.0
        lx, ly, lz = box[:3]
        tilt = np.array([box[5], box[7], box[8]]) if len(box) == 9 else np.zeros(3)   # v2(x), v3(x), v3(y)
        data = {"id": np.arange(1, n + 1), "type": np.array([self._names[nm] for nm in names]),
                "element": np.array([nm[0] for nm in names], dtype=object),
                "x": xyz[:, 0], "y": xyz[:, 1], "z": xyz[:, 2]}
        return DumpFrame(self._steps[k], np.array([[0.0, lx], [0.0, ly], [0.0, lz]]), tilt, list(data), data)
