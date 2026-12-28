"""The data one pipeline step hands to the next (ADR-0011, ADR-0026).

A :class:`Frame` is a property container: per-atom columns, the bonds, the cell, global attributes and tables.
Columns are copy-on-write. :meth:`Frame.copy` shares every array, and a modifier replaces only the columns it changes
(:meth:`Frame.set`), so the step before it keeps its own data intact and the cache can hold both.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

# where a frame's bonds came from (ADR-0026 §1), reported with every bond-dependent result
TOPOLOGY_SOURCES = ("event log", "bond dump", "bond dump (carried forward)", "data file", "none")


@dataclass(frozen=True)
class Bonds:
    """Bonds as atom indices into the frame's columns (``pairs[:, 0] < pairs[:, 1]``), with LAMMPS bond types
    (1-based, 0 = unknown) and where they came from. ``vectors``: the minimum-image vector from ``pairs[:, 0]`` to
    ``pairs[:, 1]`` at this timestep, when a bond dump gave them (``dx dy dz``); network modifiers need them when
    the frame has no positions of its own."""
    pairs: np.ndarray
    types: np.ndarray
    source: str = "none"
    source_step: int | None = None      # the timestep of the bond dump used (carried forward: an earlier one)
    vectors: np.ndarray | None = None
    note: str = ""                      # e.g. how the event log compared with the bond dump at this step

    @classmethod
    def empty(cls) -> Bonds:
        return cls(np.zeros((0, 2), np.int64), np.zeros(0, np.int32))

    def __len__(self) -> int:
        return len(self.pairs)

    @property
    def nbytes(self) -> int:
        return int(self.pairs.nbytes + self.types.nbytes + (self.vectors.nbytes if self.vectors is not None else 0))


@dataclass
class Table:
    """A result table: named columns of equal length, their units, and what defined them (written into the CSV's
    provenance lines)."""
    name: str
    columns: dict[str, np.ndarray]
    units: dict[str, str] = field(default_factory=dict)
    meta: dict[str, object] = field(default_factory=dict)

    def __post_init__(self):
        self.columns = {k: np.asarray(v) for k, v in self.columns.items()}
        lens = {len(v) for v in self.columns.values()}
        if len(lens) > 1:
            raise ValueError(f"table {self.name!r}: columns of different lengths {sorted(lens)}")

    def __len__(self) -> int:
        return len(next(iter(self.columns.values()))) if self.columns else 0

    @property
    def nbytes(self) -> int:
        return int(sum(v.nbytes for v in self.columns.values()))


@dataclass
class Cell:
    """The periodic cell: rows of ``matrix`` are the cell vectors a, b, c (Å); ``origin`` is the lower corner."""
    matrix: np.ndarray
    origin: np.ndarray
    pbc: tuple[bool, bool, bool] = (True, True, True)

    @property
    def volume(self) -> float:
        return float(abs(np.linalg.det(self.matrix)))

    @property
    def lengths(self) -> np.ndarray:
        return np.linalg.norm(self.matrix, axis=1)

    def is_orthogonal(self) -> bool:
        m = self.matrix
        return bool(np.allclose(m - np.diag(np.diag(m)), 0.0))


class Frame:
    """One timestep as the pipeline sees it.

    ``particles`` holds per-atom columns (``position`` (n, 3), ``id``, ``type``, ``mol``, ``mass``, ``charge``,
    ``image`` (n, 3), ``element``, ``type_label``, and anything a modifier adds). ``attributes`` holds global values
    (``timestep``, ``time_ps``, …); ``tables`` the results modifiers attach.
    """

    def __init__(self, particles: dict[str, np.ndarray] | None = None, bonds: Bonds | None = None,
                 cell: Cell | None = None, attributes: dict | None = None, tables: dict[str, Table] | None = None):
        self.particles: dict[str, np.ndarray] = dict(particles or {})
        self.bonds = bonds if bonds is not None else Bonds.empty()
        self.cell = cell
        self.attributes: dict = dict(attributes or {})
        self.tables: dict[str, Table] = dict(tables or {})
        for v in self.particles.values():
            if isinstance(v, np.ndarray):
                v.flags.writeable = False

    # ------------------------------------------------------------------ copy-on-write
    def copy(self) -> Frame:
        """A new frame sharing every array; containers are new, so adding or replacing a column leaves this one
        alone."""
        return Frame(self.particles, self.bonds, self.cell, self.attributes, self.tables)

    def set(self, name: str, values) -> None:
        """Replace (or add) a column. The frame takes the array and freezes it: a later step that wants to change it
        calls ``set`` again with a new array instead of writing into a shared one."""
        a = np.asarray(values)
        if self.particles and len(a) != self.n_atoms:
            raise ValueError(f"column {name!r}: {len(a)} values for {self.n_atoms} atoms")
        a.flags.writeable = False
        self.particles[name] = a

    # ------------------------------------------------------------------ access
    @property
    def n_atoms(self) -> int:
        return len(next(iter(self.particles.values()))) if self.particles else 0

    @property
    def positions(self) -> np.ndarray:
        return self.particles["position"]

    @property
    def timestep(self) -> int | None:
        return self.attributes.get("timestep")

    def unwrapped(self) -> np.ndarray:
        """Positions unwrapped with the image flags (``image``), or the positions as given when there are none
        (an ``xu yu zu`` dump is already unwrapped)."""
        pos = self.positions
        img = self.particles.get("image")
        if img is None or self.cell is None or self.attributes.get("unwrapped"):
            return pos
        return pos + np.asarray(img, float) @ self.cell.matrix

    def selection(self) -> np.ndarray:
        """The current selection as a boolean mask (everything when no Select modifier ran)."""
        s = self.particles.get("selection")
        return np.ones(self.n_atoms, bool) if s is None else np.asarray(s, bool)

    def nbytes(self, exclude: Frame | None = None) -> int:
        """Bytes of the arrays this frame holds, less those shared with ``exclude`` (the cache counts each array
        once: a modifier's output shares most of its input's columns)."""
        shared = set()
        if exclude is not None:
            shared = {id(v) for v in exclude.particles.values()} | {id(t) for t in exclude.tables.values()}
            shared.add(id(exclude.bonds))
        n = sum(v.nbytes for v in self.particles.values() if id(v) not in shared and hasattr(v, "nbytes"))
        n += sum(t.nbytes for t in self.tables.values() if id(t) not in shared)
        if id(self.bonds) not in shared:
            n += self.bonds.nbytes
        return int(n)
