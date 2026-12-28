"""Reader and writer plugins (plugin API v1, ``molforge.io``): structure readers for Import, structure writers for
export, and trajectory readers for the analysis pipeline.

A **structure reader** returns ``StructureRecord`` objects: elements, coordinates and whatever the file says about
bonds, charge and the cell. MolForge then does what it does for its own formats (``io/importers.py``): bond orders
worked out from the geometry where the file has none, the total-charge question, one molecule per bonded fragment,
and the import report. A plugin cannot take over an extension MolForge reads or writes itself.

A **trajectory reader** gives the frames of one file in the LAMMPS dump's terms (``DumpFrame``: the timestep, the
box and named per-atom columns such as ``id``, ``type``, ``x``/``y``/``z``), so every source feature (topology from
the data file, bonds over time, units) works with it. It is chosen for a file when its ``detect()`` says so.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar

import numpy as np

from ..model.system import Cell


@dataclass
class StructureRecord:
    """One structure as a file gives it."""
    elements: list                         # symbols ("C") or atomic numbers
    positions: np.ndarray                  # (n, 3), Å
    bonds: list | None = None              # [(i, j, order)] with 0-based i, j; order None = not given; None = none
    charge: int | None = None              # total charge the file states
    multiplicity: int | None = None
    title: str = ""
    cell: Cell | None = None
    partial_charges: np.ndarray | None = None


class StructureReader:
    """Base of a structure-reader plugin. Set ``name``, ``description`` and ``extensions`` (".coord"), and implement
    ``read``."""
    molforge_api: ClassVar[str] = "1.0"
    name: ClassVar[str] = ""
    description: ClassVar[str] = ""
    extensions: ClassVar[tuple[str, ...]] = ()

    def read(self, path: Path) -> list[StructureRecord]:
        """Every structure in the file at ``path``, one ``StructureRecord`` each, with only what the file states."""
        raise NotImplementedError


class StructureWriter:
    """Base of a structure-writer plugin: ``write(system, path)`` writes ``system`` (a ``System``) to ``path``."""
    molforge_api: ClassVar[str] = "1.0"
    name: ClassVar[str] = ""
    description: ClassVar[str] = ""
    extensions: ClassVar[tuple[str, ...]] = ()

    def write(self, system, path: Path) -> None:
        """Write ``system`` to ``path`` in this format."""
        raise NotImplementedError


class TrajectoryReader:
    """Base of a trajectory-reader plugin, constructed as ``Reader(path, timestep_fs)``. ``timesteps`` lists the
    frames' timesteps in file order; ``frame(k)`` returns frame ``k`` as a ``DumpFrame``."""
    molforge_api: ClassVar[str] = "1.0"
    name: ClassVar[str] = ""
    description: ClassVar[str] = ""
    extensions: ClassVar[tuple[str, ...]] = ()

    @classmethod
    def detect(cls, path: Path) -> bool:
        """Whether this reader reads ``path``; by default, by its extension."""
        return path.suffix.lower() in cls.extensions

    def __init__(self, path: Path, timestep_fs: float | None = None):
        self.path = Path(path)
        self.timestep_fs = timestep_fs

    @property
    def timesteps(self) -> list[int]:
        raise NotImplementedError

    def __len__(self) -> int:
        return len(self.timesteps)

    def frame(self, k: int):
        """Frame ``k`` (file order) as a ``DumpFrame``."""
        raise NotImplementedError


READERS: dict[str, type[StructureReader]] = {}          # extension -> reader
WRITERS: dict[str, type[StructureWriter]] = {}          # extension -> writer
TRAJECTORY_READERS: list[type[TrajectoryReader]] = []


def _builtin_extensions() -> tuple[set[str], set[str]]:
    from .importers import FORMATS, WRITE_FORMATS
    reads = set(FORMATS) | {".nc", ".lammpstrj", ".dump"}
    writes = {e for e, f in FORMATS.items() if f in WRITE_FORMATS}
    return reads, writes


def _extensions(cls) -> tuple[str, ...]:
    exts = tuple(e.lower() if e.startswith(".") else "." + e.lower() for e in cls.extensions)
    if not exts:
        raise ValueError(f"{cls.__name__} lists no extensions")
    return exts


def _same(a, b) -> bool:
    return a is b or (a.__module__, a.__qualname__) == (b.__module__, b.__qualname__)


def register(cls) -> str:
    """Add a reader or writer class; returns its name. A plugin cannot replace one of MolForge's own formats."""
    builtin_read, builtin_write = _builtin_extensions()
    name = cls.name or cls.__name__
    if issubclass(cls, StructureReader):
        if cls.read is StructureReader.read:
            raise ValueError(f"{cls.__name__} does not define read()")
        exts = _extensions(cls)
        taken = [e for e in exts if e in builtin_read or (e in READERS and not _same(READERS[e], cls))]
        if taken:
            raise ValueError(f"{cls.__name__}: {', '.join(taken)} is read by MolForge or another plugin already")
        READERS.update(dict.fromkeys(exts, cls))
    elif issubclass(cls, StructureWriter):
        if cls.write is StructureWriter.write:
            raise ValueError(f"{cls.__name__} does not define write()")
        exts = _extensions(cls)
        taken = [e for e in exts if e in builtin_write or (e in WRITERS and not _same(WRITERS[e], cls))]
        if taken:
            raise ValueError(f"{cls.__name__}: {', '.join(taken)} is written by MolForge or another plugin already")
        WRITERS.update(dict.fromkeys(exts, cls))
    elif issubclass(cls, TrajectoryReader):
        if cls.frame is TrajectoryReader.frame:
            raise ValueError(f"{cls.__name__} does not define frame()")
        TRAJECTORY_READERS[:] = [c for c in TRAJECTORY_READERS if not _same(c, cls)] + [cls]
    else:
        raise ValueError(f"{cls.__name__} is not a reader or writer")
    return name


def reader_for(path: Path) -> type[StructureReader] | None:
    return READERS.get(Path(path).suffix.lower())


def writer_for(path: Path) -> type[StructureWriter] | None:
    return WRITERS.get(Path(path).suffix.lower())


def trajectory_reader_for(path: Path) -> type[TrajectoryReader] | None:
    for cls in TRAJECTORY_READERS:
        try:
            if cls.detect(Path(path)):
                return cls
        except Exception:
            continue
    return None


def read_filter_patterns() -> list[str]:
    """``*.ext`` patterns of the plugin readers, for the Import window's file filter."""
    return [f"*{e}" for e in sorted(READERS)]
