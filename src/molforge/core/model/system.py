"""Canonical structure-of-arrays ``System`` model (ADR-0004).

Design notes (see docs/teardowns/avogadro2.md §6 for the REA evidence behind them):

* Per-atom data lives in NumPy columns (``System.atoms``), like Avogadro's ``Core::Molecule`` and
  OVITO's property containers.
* Every atom and bond has a **stable unique id** (``uid``) that is never reused, so selections,
  measurements, undo commands and reaction maps can refer to uids instead of row indices.
* Unlike Avogadro (which iterates angles/dihedrals on the fly), angles, dihedrals and impropers
  are **stored, typed** topology because LAMMPS data files need persistent typed records.
"""
from __future__ import annotations

import copy
import re
import unicodedata
from collections.abc import Iterable
from dataclasses import dataclass, field

import numpy as np

from .elements import MASS, SYMBOL, Z_OF

ATOM_COLUMNS_REQUIRED = ("uid", "element", "position")
_TOPO_WIDTH = {"bonds": 2, "angles": 3, "dihedrals": 4, "impropers": 4}


# --------------------------------------------------------------------------- cell
@dataclass
class Cell:
    """Simulation cell. ``matrix`` rows are the a, b, c edge vectors (Å)."""

    matrix: np.ndarray = field(default_factory=lambda: np.eye(3))
    origin: np.ndarray = field(default_factory=lambda: np.zeros(3))
    pbc: tuple[bool, bool, bool] = (True, True, True)

    @classmethod
    def orthorhombic(cls, lx: float, ly: float, lz: float, origin=(0.0, 0.0, 0.0)) -> Cell:
        return cls(np.diag([lx, ly, lz]).astype(float), np.asarray(origin, float))

    @classmethod
    def from_lammps(cls, xlo, xhi, ylo, yhi, zlo, zhi, xy=0.0, xz=0.0, yz=0.0) -> Cell:
        m = np.array([[xhi - xlo, 0, 0], [xy, yhi - ylo, 0], [xz, yz, zhi - zlo]], float)
        return cls(m, np.array([xlo, ylo, zlo], float))

    @property
    def volume(self) -> float:
        return float(abs(np.linalg.det(self.matrix)))

    @property
    def is_orthogonal(self) -> bool:
        m = self.matrix
        return bool(np.allclose(m - np.diag(np.diag(m)), 0.0))

    def lammps_bounds(self) -> dict[str, float]:
        """LAMMPS restricted-triclinic bounds. Requires a lower-triangular matrix (a along x, b in xy)."""
        m = self.matrix
        if not np.allclose([m[0, 1], m[0, 2], m[1, 2]], 0.0):
            raise ValueError("cell must be in LAMMPS restricted-triclinic (lower-triangular) form")
        o = self.origin
        return dict(xlo=o[0], xhi=o[0] + m[0, 0], ylo=o[1], yhi=o[1] + m[1, 1], zlo=o[2], zhi=o[2] + m[2, 2],
                    xy=m[1, 0], xz=m[2, 0], yz=m[2, 1])

    def to_fractional(self, pos: np.ndarray) -> np.ndarray:
        """Cartesian positions (n, 3), Å, as fractional coordinates of this cell (its origin subtracted)."""
        """Cartesian positions (n, 3), Å, as fractional coordinates of this cell (its origin subtracted)."""
        return (np.asarray(pos) - self.origin) @ np.linalg.inv(self.matrix)

    def to_cartesian(self, frac: np.ndarray) -> np.ndarray:
        """Fractional coordinates (n, 3) as Cartesian positions, Å (the cell's origin added)."""
        """Fractional coordinates (n, 3) as Cartesian positions, Å (the cell's origin added)."""
        return np.asarray(frac) @ self.matrix + self.origin

    def minimum_image(self, d: np.ndarray) -> np.ndarray:
        """Apply the minimum-image convention to displacement vectors ``d`` (…,3)."""
        f = np.asarray(d) @ np.linalg.inv(self.matrix)
        f -= np.where(self.pbc, np.round(f), 0.0)
        return f @ self.matrix


# --------------------------------------------------------------------------- types / provenance
@dataclass(frozen=True)
class Provenance:
    """Where a parameter came from. ``analog`` terms are opt-in only (ADR-0006 amendment)."""

    source: str                 # e.g. "gaff2.dat v2.2.30 (AmberTools 26)"
    line: int | None = None     # 1-based line in the source file
    sha256: str | None = None   # of the source file
    citation: str | None = None
    analog: bool = False        # True for any parmchk2-filled term (equivalent or analog); opt-in only
    note: str | None = None     # e.g. parmchk2 comment "same as c3-c3-c3-oh, penalty score=179.1"
    penalty: float | None = None
    tier: str = "direct"        # "direct" | "equivalent" (penalty 0) | "analog" (penalty > 0) | "fitted" | "generic"
    #                             | "checked" (an analog value kept after a QM check)
    charges: dict | None = None  # fitted/generic/checked terms: the charge set they were fitted or checked with

    def comment(self) -> str:
        """Direct: ``<source>:<line>``. EQUIVALENT/ANALOG: the note first (tier, penalty, source atom
        types), then where the value was read (parmchk2's frcmod line)."""
        loc = self.source + (f":{self.line}" if self.line else "")
        if self.analog:
            return " | ".join(p for p in (self.note or self.tier.upper(), loc) if p)
        return " | ".join(p for p in (loc, self.note) if p)


@dataclass
class TypeRow:
    label: str
    params: tuple = ()
    style: str = ""
    mass: float | None = None
    provenance: Provenance | None = None
    # class II cross terms (ADR-0022 step 3): (keyword, values, provenance comment) written as further coefficient lines
    # of the same type, "angle_coeff 3 bb 7.1 1.53 1.10"; empty for every other force field
    extra: tuple = ()


class TypeConflict(ValueError):
    """Two species give one type label different parameters, so merging them would silently keep one set."""


def same_parameters(a: TypeRow, b: TypeRow) -> bool:
    """The rows mean the same interaction: style, parameters, mass and class II cross terms (provenance aside)."""
    return (a.style, tuple(a.params), a.mass, tuple(a.extra)) == (b.style, tuple(b.params), b.mass, tuple(b.extra))


def label_conflict(kind: str, a: TypeRow, b: TypeRow, a_from: str, b_from: str) -> TypeConflict:
    return TypeConflict(f"{kind} type {a.label} has different parameters in {a_from} ({a.style} {tuple(a.params)}) "
                        f"and {b_from} ({b.style} {tuple(b.params)}); one system needs one set: retype one of them "
                        "with the other's parameters")


class TypeTable:
    """Ordered table of interaction types; row index + 1 is the LAMMPS numeric type."""

    def __init__(self, rows: Iterable[TypeRow] = ()):
        self.rows: list[TypeRow] = list(rows)
        self._index = {r.label: i for i, r in enumerate(self.rows)}

    def __len__(self) -> int:
        return len(self.rows)

    def __iter__(self):
        return iter(self.rows)

    def __getitem__(self, i: int) -> TypeRow:
        return self.rows[i]

    def index(self, label: str) -> int:
        """The index of the type ``label`` (``KeyError`` when absent)."""
        return self._index[label]

    def get_or_add(self, row: TypeRow) -> int:
        """The index of ``row``'s label, adding the row when the label is new."""
        if row.label in self._index:
            return self._index[row.label]
        self.rows.append(row)
        self._index[row.label] = len(self.rows) - 1
        return len(self.rows) - 1

    def labels(self) -> list[str]:
        """The type labels, in index order."""
        return [r.label for r in self.rows]

    def copy(self) -> TypeTable:
        """An independent copy of the table."""
        return TypeTable(copy.deepcopy(self.rows))


# --------------------------------------------------------------------------- system
_RESERVED = {"con", "prn", "aux", "nul", *(f"{d}{k}" for d in ("com", "lpt") for k in range(1, 10))}


def file_safe(name: str, empty: str = "molecule") -> str:
    """``name`` as it can stand in a file name and in a LAMMPS script. A structure's name becomes ``data.<name>``,
    ``in.<name>`` and ``<name>.params``: until 2026-12-26 a space, # or a letter LAMMPS cannot open on Windows gave a
    script that did not run, a / or : files that could not be written, and ../ files outside the project."""
    raw = str(name)
    t = "".join(c for c in unicodedata.normalize("NFKD", raw) if not unicodedata.combining(c))
    t = re.sub(r"[^A-Za-z0-9._+(),=-]+", "_", t)[:80].lstrip(".-").rstrip(".")
    if t != raw:
        t = t.strip("_.-")
    t = t or empty
    return "_" + t if t.split(".")[0].lower() in _RESERVED else t


class System:
    """Atoms, bonded topology, interaction types, cell and metadata."""

    def __init__(self, name: str = "system"):
        self.name = name
        self.atoms: dict[str, np.ndarray] = {
            "uid": np.zeros(0, np.int64),
            "element": np.zeros(0, np.int16),
            "position": np.zeros((0, 3), float),
        }
        self.topology: dict[str, dict[str, np.ndarray]] = {
            k: {"atoms": np.zeros((0, w), np.int64), "type": np.zeros(0, np.int32)} for k, w in _TOPO_WIDTH.items()
        }
        self.topology["bonds"]["order"] = np.zeros(0, np.float32)
        self.topology["bonds"]["uid"] = np.zeros(0, np.int64)
        self.types: dict[str, TypeTable] = {k: TypeTable() for k in ("atom", "bond", "angle", "dihedral", "improper")}
        self.cell: Cell | None = None
        self.meta: dict = {"units": "real"}
        self._next_uid = 1
        self._next_bond_uid = 1

    # ---- basic properties
    @property
    def name(self) -> str:
        """The structure's name, always usable in file names and scripts (``file_safe``)."""
        return self._name

    @name.setter
    def name(self, value: str) -> None:
        self._name = file_safe(value)

    @property
    def n_atoms(self) -> int:
        return len(self.atoms["uid"])

    @property
    def n_bonds(self) -> int:
        return len(self.topology["bonds"]["atoms"])

    @property
    def positions(self) -> np.ndarray:
        return self.atoms["position"]

    @property
    def elements(self) -> np.ndarray:
        return self.atoms["element"]

    def symbols(self) -> list[str]:
        """The element symbol of every atom, in order."""
        return [SYMBOL[int(z)] for z in self.atoms["element"]]

    def masses(self) -> np.ndarray:
        """Every atom's mass, amu: its type's mass when every atom type has one, otherwise the element's."""
        if "type" in self.atoms and len(self.types["atom"]) and all(r.mass for r in self.types["atom"]):
            tm = np.array([r.mass for r in self.types["atom"]])
            return tm[self.atoms["type"]]
        return np.array([MASS[int(z)] for z in self.atoms["element"]])

    def total_mass_amu(self) -> float:
        """The sum of the masses, amu."""
        return float(self.masses().sum())

    def net_charge(self) -> float:
        """The sum of the partial charges, e (0 when the system has none)."""
        return float(self.atoms["charge"].sum()) if "charge" in self.atoms else 0.0

    def index_of_uid(self, uid: int) -> int:
        """The current index of the atom with the stable id ``uid`` (ids survive deletions; indices do not)."""
        idx = np.flatnonzero(self.atoms["uid"] == uid)
        if not len(idx):
            raise KeyError(f"no atom with uid {uid}")
        return int(idx[0])

    # ---- construction
    def add_atoms(self, elements, positions, **columns) -> np.ndarray:
        """Append atoms. ``elements`` may be symbols or atomic numbers. Returns the new row indices."""
        z = np.array([Z_OF[e] if isinstance(e, str) else int(e) for e in elements], np.int16)
        pos = np.asarray(positions, float).reshape(-1, 3)
        if len(z) != len(pos):
            raise ValueError("elements and positions differ in length")
        n0, n = self.n_atoms, len(z)
        uids = np.arange(self._next_uid, self._next_uid + n, dtype=np.int64)
        self._next_uid += n
        new = {"uid": uids, "element": z, "position": pos}
        for k, v in columns.items():
            new[k] = np.asarray(v)
        for k in set(self.atoms) | set(new):
            old = self.atoms.get(k)
            add = new.get(k)
            if old is None:
                old = _blank_like(add, n0)
            if add is None:
                add = _blank_like(old, n)
            self.atoms[k] = np.concatenate([old, add.astype(old.dtype, copy=False)])
        return np.arange(n0, n0 + n)

    def add_bonds(self, pairs, order=None) -> None:
        """Add bonds between the atom index pairs ``pairs`` (n, 2), with bond orders ``order`` (default 1)."""
        pairs = np.asarray(pairs, np.int64).reshape(-1, 2)
        if len(pairs) and (pairs.min() < 0 or pairs.max() >= self.n_atoms):
            raise IndexError("bond refers to a non-existent atom")
        b = self.topology["bonds"]
        b["atoms"] = np.vstack([b["atoms"], pairs])
        b["order"] = np.concatenate([b["order"], np.ones(len(pairs), np.float32) if order is None
                                     else np.asarray(order, np.float32)])
        b["type"] = np.concatenate([b["type"], np.zeros(len(pairs), np.int32)])
        uids = np.arange(self._next_bond_uid, self._next_bond_uid + len(pairs), dtype=np.int64)
        self._next_bond_uid += len(pairs)
        b["uid"] = np.concatenate([b["uid"], uids])

    def set_column(self, name: str, values) -> None:
        """Set the per-atom column ``name`` (one value per atom; raises ``ValueError`` on a length mismatch)."""
        values = np.asarray(values)
        if len(values) != self.n_atoms:
            raise ValueError(f"column {name!r} has {len(values)} rows, system has {self.n_atoms} atoms")
        self.atoms[name] = values

    def delete_atoms(self, indices) -> None:
        """Delete atoms (by row index) and every bonded term that touches them."""
        kill = np.zeros(self.n_atoms, bool)
        kill[np.asarray(indices, np.int64)] = True
        remap = np.cumsum(~kill) - 1
        for k in self.atoms:
            self.atoms[k] = self.atoms[k][~kill]
        for kind, t in self.topology.items():
            if not len(t["atoms"]):
                continue
            keep = ~kill[t["atoms"]].any(axis=1)
            for col in t:
                t[col] = t[col][keep]
            t["atoms"] = remap[t["atoms"]]

    # ---- topology
    def neighbors(self) -> list[list[int]]:
        """Each atom's bonded neighbours, as lists of indices."""
        nb: list[list[int]] = [[] for _ in range(self.n_atoms)]
        for i, j in self.topology["bonds"]["atoms"]:
            nb[i].append(int(j))
            nb[j].append(int(i))
        return nb

    def perceive_topology(self) -> None:
        """Generate angles and proper dihedrals from bonds (impropers are force-field specific)."""
        nb = self.neighbors()
        angles = []
        for j in range(self.n_atoms):
            ns = sorted(nb[j])
            for a in range(len(ns)):
                for c in range(a + 1, len(ns)):
                    angles.append((ns[a], j, ns[c]))
        dihedrals = []
        for j, k in self.topology["bonds"]["atoms"]:
            for i in nb[j]:
                if i == k:
                    continue
                for l in nb[k]:
                    if l in (j, i):
                        continue
                    dihedrals.append((i, int(j), int(k), l))
        self._set_topo("angles", angles)
        self._set_topo("dihedrals", dihedrals)

    def _set_topo(self, kind: str, rows) -> None:
        w = _TOPO_WIDTH[kind]
        arr = np.asarray(rows, np.int64).reshape(-1, w)
        self.topology[kind] = {"atoms": arr, "type": np.zeros(len(arr), np.int32)}

    def set_impropers(self, rows) -> None:
        """Replace the impropers with ``rows``, (n, 4) atom indices in LAMMPS order (their types reset)."""
        self._set_topo("impropers", rows)

    def molecule_ids(self) -> np.ndarray:
        """Connected components of the bond graph, numbered from 1 in atom order."""
        parent = np.arange(self.n_atoms)

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for i, j in self.topology["bonds"]["atoms"]:
            ri, rj = find(i), find(j)
            if ri != rj:
                parent[max(ri, rj)] = min(ri, rj)
        roots = np.array([find(i) for i in range(self.n_atoms)])
        _, inv = np.unique(roots, return_inverse=True)
        # renumber in order of first appearance
        order = {}
        out = np.empty(self.n_atoms, np.int64)
        for i, r in enumerate(inv):
            out[i] = order.setdefault(r, len(order) + 1)
        return out

    # ---- composition
    def replicate_molecule(self, other: System, positions_list: list[np.ndarray], check_types: bool = True) -> None:
        """Append copies of ``other`` (with its typed topology) at the given coordinate sets.

        Type tables of ``other`` are merged by label, so a label already here must carry the same parameters in
        ``other``; ``TypeConflict`` otherwise (one label, one set: the merged system cannot keep both). Used to
        assemble packed boxes, interfaces, reaction models, welded stacks and multi-molecule imports.
        ``check_types=False`` only where the caller re-types the merged system at once (a crosslinking type set is
        built from all its molecules together, so its rows are consistent by construction).
        """
        if not positions_list:
            return
        for kind in (self.types if check_types else ()):
            for r in other.types[kind]:
                if r.label in self.types[kind]._index:
                    mine = self.types[kind][self.types[kind].index(r.label)]
                    if not same_parameters(mine, r):
                        raise label_conflict(kind, mine, r, self.name, other.name)
        tmap = {}
        for kind in self.types:
            tmap[kind] = np.array([self.types[kind].get_or_add(copy.deepcopy(r)) for r in other.types[kind]], np.int32)
        mol0 = int(self.atoms["mol"].max()) if ("mol" in self.atoms and self.n_atoms) else 0
        for m, pos in enumerate(positions_list):
            n0 = self.n_atoms
            cols = {k: v for k, v in other.atoms.items() if k not in ATOM_COLUMNS_REQUIRED}
            if "type" in cols and len(tmap["atom"]):
                cols["type"] = tmap["atom"][other.atoms["type"]]
            cols["mol"] = np.full(other.n_atoms, mol0 + m + 1, np.int64)
            self.add_atoms(other.atoms["element"], pos, **cols)
            for kind, t in other.topology.items():
                if not len(t["atoms"]):
                    continue
                dst = self.topology[kind]
                dst["atoms"] = np.vstack([dst["atoms"], t["atoms"] + n0])
                tk = _kind_type(kind)
                types = tmap[tk][t["type"]] if len(tmap[tk]) else t["type"]
                dst["type"] = np.concatenate([dst["type"], types])
                if kind == "bonds":
                    dst["order"] = np.concatenate([dst["order"], t["order"]])
                    nb = len(t["atoms"])
                    dst["uid"] = np.concatenate([dst["uid"], np.arange(self._next_bond_uid, self._next_bond_uid + nb)])
                    self._next_bond_uid += nb

    def copy(self) -> System:
        """An independent deep copy."""
        return copy.deepcopy(self)

    def summary(self) -> str:
        """One line: atoms, topology counts, type counts and the net charge."""
        t = self.topology
        return (f"{self.name}: {self.n_atoms} atoms, {len(t['bonds']['atoms'])} bonds, {len(t['angles']['atoms'])} angles, "
                f"{len(t['dihedrals']['atoms'])} dihedrals, {len(t['impropers']['atoms'])} impropers; "
                f"types a/b/an/d/i = {len(self.types['atom'])}/{len(self.types['bond'])}/{len(self.types['angle'])}/"
                f"{len(self.types['dihedral'])}/{len(self.types['improper'])}; net charge {self.net_charge():+.4f} e")


def perpendicular_widths(cell: Cell) -> np.ndarray:
    """The distances between opposite faces of a cell (Å): what a cutoff must stay below twice of."""
    m = np.asarray(cell.matrix, float)
    v = abs(np.linalg.det(m))
    return np.array([v / np.linalg.norm(np.cross(m[1], m[2])), v / np.linalg.norm(np.cross(m[2], m[0])),
                     v / np.linalg.norm(np.cross(m[0], m[1]))])


def supercell(s: System, reps) -> System:
    """``s`` repeated ``reps = (na, nb, nc)`` times along its cell vectors: atoms with their per-atom columns, and
    bonds, those that cross the periodic boundary joined to the right copy (minimum image). Angles, dihedrals,
    impropers and types are not copied: the force field assigns them again."""
    if s.cell is None:
        raise ValueError("a supercell needs a periodic cell")
    na, nb, nc = (int(x) for x in reps)
    m = np.asarray(s.cell.matrix, float)
    frac = s.cell.to_fractional(s.positions)
    n = s.n_atoms
    out = System(f"{s.name}_{na}x{nb}x{nc}")
    shifts = [(a, b, c) for a in range(na) for b in range(nb) for c in range(nc)]
    skip = {"type", "mol", "image"}
    cols = {k: v for k, v in s.atoms.items() if k not in ATOM_COLUMNS_REQUIRED and k not in skip}
    for sh in shifts:
        out.add_atoms(s.atoms["element"], (frac + np.array(sh)) @ m + s.cell.origin,
                      **{k: np.array(v, copy=True) for k, v in cols.items()})
    index = {sh: k * n for k, sh in enumerate(shifts)}
    pairs, orders = [], []
    b = s.topology["bonds"]
    for (i, j), o in zip(b["atoms"], b["order"]):
        d = frac[j] - frac[i]
        off = -np.round(d).astype(int)                     # j's image nearest to i is j + off
        for sh in shifts:
            sj = ((sh[0] + off[0]) % na, (sh[1] + off[1]) % nb, (sh[2] + off[2]) % nc)
            pairs.append((index[sh] + int(i), index[sj] + int(j)))
            orders.append(o)
    if pairs:
        out.add_bonds(pairs, np.array(orders, np.float32))
    out.cell = Cell(m * np.array([[na], [nb], [nc]], float), np.array(s.cell.origin, float))
    out.meta = copy.deepcopy(s.meta)
    return out


def _kind_type(kind: str) -> str:
    return {"bonds": "bond", "angles": "angle", "dihedrals": "dihedral", "impropers": "improper"}[kind]


def _blank_like(arr: np.ndarray, n: int) -> np.ndarray:
    shape = (n,) + arr.shape[1:]
    if arr.dtype == object:
        return np.full(shape, "", dtype=object)
    return np.zeros(shape, arr.dtype)
