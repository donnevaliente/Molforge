"""Pipeline sources (ADR-0026 §2): where frames come from, streamed one at a time.

A source holds an index, never the frames. Paths are kept as given (relative to the project root when saved in an
``analysis_<name>.py``) and resolved against ``root``.

The topology (types and their labels, masses, molecules, charges, bonds) comes from a LAMMPS data file. Bonds that
change during the run come from bond dumps (ADR-0026 §1): :class:`BondTimeline`.
"""
from __future__ import annotations

import hashlib
import io
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ...io import lammps_dump as ld
from .frame import Bonds, Cell, Frame


def _resolve(p: str | Path, root: Path | None) -> Path:
    q = Path(p)
    return q if q.is_absolute() or root is None else Path(root) / q


def _stamp(paths: list[Path]) -> list:
    out = []
    for p in paths:
        try:
            st = p.stat()
            out.append([str(p), st.st_size, st.st_mtime_ns])
        except OSError:
            out.append([str(p), None, None])
    return out


# --------------------------------------------------------------------------- topology from a data file
@dataclass
class Topology:
    """What a data file says about the atoms, by row (rows are atom IDs ascending)."""
    ids: np.ndarray
    type: np.ndarray          # LAMMPS atom types, 1-based
    type_labels: list[str]    # label of type t at index t - 1
    masses: np.ndarray        # per type, index t - 1
    mol: np.ndarray
    charge: np.ndarray
    element: np.ndarray       # atomic numbers
    bond_pairs: np.ndarray    # rows (i < j)
    bond_types: np.ndarray    # 1-based
    bond_type_labels: list[str]
    cell: Cell | None
    positions: np.ndarray

    @classmethod
    def from_data(cls, path: Path) -> Topology:
        from ...io.lammps_data import atom_ids, read_data
        s = read_data(path)
        pairs = np.sort(np.asarray(s.topology["bonds"]["atoms"], np.int64).reshape(-1, 2), axis=1)
        cell = None
        if s.cell is not None:
            cell = Cell(np.asarray(s.cell.matrix, float), np.asarray(s.cell.origin, float))
        return cls(ids=atom_ids(path), type=np.asarray(s.atoms["type"], np.int64) + 1,
                   type_labels=s.types["atom"].labels(), masses=np.array([r.mass or 0.0 for r in s.types["atom"]]),
                   mol=np.asarray(s.atoms.get("mol", np.zeros(s.n_atoms)), np.int64),
                   charge=np.asarray(s.atoms.get("charge", np.zeros(s.n_atoms)), float),
                   element=np.asarray(s.atoms["element"], np.int64), bond_pairs=pairs,
                   bond_types=np.asarray(s.topology["bonds"]["type"], np.int32) + 1,
                   bond_type_labels=s.types["bond"].labels(), cell=cell, positions=np.asarray(s.positions, float))

    def rows_of(self, ids: np.ndarray) -> np.ndarray:
        """Rows of atom IDs (-1 where an ID is not in the data file)."""
        ids = np.asarray(ids, np.int64)
        k = np.searchsorted(self.ids, ids)
        k = np.clip(k, 0, max(len(self.ids) - 1, 0))
        ok = (len(self.ids) > 0) & (self.ids[k] == ids) if len(self.ids) else np.zeros(len(ids), bool)
        return np.where(ok, k, -1)


# --------------------------------------------------------------------------- bonds over time
def read_local_dump(path: str | Path) -> list[tuple[int, np.ndarray]]:
    """Frames of a ``dump local`` file as ``(timestep, rows)``; rows are the entries as numbers (n, columns)."""
    return [(ts, rows) for ts, rows, _ in read_local_dump_columns(path)]


def read_local_dump_columns(path: str | Path) -> list[tuple[int, np.ndarray, list[str]]]:
    """Frames of a ``dump local`` file as ``(timestep, rows, column names)``."""
    frames = []
    r = ld.DumpReader(path, save_index=False)
    for i in range(len(r)):
        blk = r._block(i)
        lines = blk.split(b"\n", 9)
        ts = int(lines[1].split()[0])
        n = int(lines[3].split()[0])
        k = 4
        while not lines[k].startswith(b"ITEM: ENTRIES"):
            k += 1
        cols = lines[k].decode(errors="replace").split()[2:]
        body = b"\n".join(lines[k + 1:])
        rows = (np.loadtxt(io.BytesIO(body), dtype=np.float64, comments=None, ndmin=2, max_rows=n)
                if n else np.zeros((0, max(3, len(cols)))))
        frames.append((ts, rows, cols))
    return frames


def _vector_columns(cols: list[str]) -> bool:
    """True when entries 4-6 are a second compute's three values after a first compute's three (the cure's bond
    dump: ``property/local batom1 batom2 btype``, then ``bond/local dx dy dz``)."""
    if len(cols) < 6:
        return False
    base = [c.split("[")[0] for c in cols[:6]]
    return len(set(base[:3])) == 1 and len(set(base[3:6])) == 1 and base[0] != base[3]


class BondTimeline:
    """The bonds at each timestep (ADR-0026 §1), from the first of: the bond/react event log rebuilt from the
    starting topology (``events``, an ``eventlog.Rebuild``); a bond dump at that step; the nearest earlier one
    (carried forward); the data file. Where the event log and a bond dump cover the same step they are compared,
    and the dump wins (``differences``).

    ``dynamic_types`` (1-based bond types): the dumps hold only those bonds (as the exchange stages write them: every
    bond between dynamic-bond atom types, read for the dynamic bond types). A frame's bonds are then the data file's
    other bonds plus the dump's dynamic ones. ``None``: the dumps hold every bond.

    A bond dump with ``dx dy dz`` after ``batom1 batom2 btype`` (what cures write) gives each bond's vector too.
    """

    def __init__(self, topology: Topology, dumps: list[Path], dynamic_types: list[int] | None = None, events=None):
        self.topology = topology
        self.dynamic = None if dynamic_types is None else {int(t) for t in dynamic_types}
        self.events = events
        self.differences: dict[int, int] = {}        # dump step -> bonds that differ from the event log's
        merged: dict[int, tuple[np.ndarray, bool]] = {}
        for p in dumps:                     # a continuation replaces the stopped run's frames from its first step
            fr = read_local_dump_columns(p)
            if not fr:
                continue
            first = fr[0][0]
            merged = {s: b for s, b in merged.items() if s < first}
            merged.update({ts: (rows, _vector_columns(cols)) for ts, rows, cols in fr})
        self.steps = np.array(sorted(merged), np.int64)
        self._rows = [merged[s] for s in self.steps]
        if self.dynamic is not None:
            keep = ~np.isin(topology.bond_types, list(self.dynamic))
            self._static = (topology.bond_pairs[keep], topology.bond_types[keep])

    def _dump(self, k: int) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
        """Pairs (rows, i < j, unique), types and vectors of the bonds in dump frame ``k`` (dynamic types only when
        the dumps hold only those)."""
        t = self.topology
        rows, has_vec = self._rows[k]
        a = t.rows_of(rows[:, 0].astype(np.int64)) if len(rows) else np.zeros(0, np.int64)
        b = t.rows_of(rows[:, 1].astype(np.int64)) if len(rows) else np.zeros(0, np.int64)
        ty = rows[:, 2].astype(np.int32) if len(rows) else np.zeros(0, np.int32)
        vec = -rows[:, 3:6] if has_vec and len(rows) else None      # bond/local: dx = x(atom1) - x(atom2)
        ok = (a >= 0) & (b >= 0)
        if self.dynamic is not None:
            ok &= np.isin(ty, list(self.dynamic))
        a, b, ty = a[ok], b[ok], ty[ok]
        if vec is not None:
            vec = np.where((a > b)[:, None], -vec[ok], vec[ok])
        pairs = np.column_stack([np.minimum(a, b), np.maximum(a, b)]) if len(a) else np.zeros((0, 2), np.int64)
        if len(pairs):
            pairs, first = np.unique(pairs, axis=0, return_index=True)
            ty = ty[first]
            vec = None if vec is None else vec[first]
        return pairs.astype(np.int64), ty.astype(np.int32), vec

    def at(self, step: int | None) -> Bonds:
        t = self.topology
        k = int(np.searchsorted(self.steps, step, side="right") - 1) if step is not None and len(self.steps) else -1
        exact = k >= 0 and int(self.steps[k]) == step
        if self.events is not None and step is not None and not exact:
            pairs, ty = self.events.at(step)
            return Bonds(pairs, ty, "event log")
        if k < 0:
            return Bonds(t.bond_pairs, t.bond_types, "data file")
        pairs, ty, vec = self._dump(k)
        note = ""
        if self.events is not None:
            n = self.compare(k)
            note = ("the event log's bonds equal the bond dump's" if n == 0 else
                    f"{n} bonds differ between the event log and the bond dump; the dump's are used")
        if self.dynamic is not None:
            pairs = np.vstack([self._static[0], pairs])
            ty = np.concatenate([self._static[1], ty])
            vec = None if vec is None else np.vstack([np.full((len(self._static[0]), 3), np.nan), vec])
            if len(pairs):
                pairs, first = np.unique(pairs, axis=0, return_index=True)
                ty = ty[first]
                vec = None if vec is None else vec[first]
        src = "bond dump" if exact else "bond dump (carried forward)"
        return Bonds(pairs.astype(np.int64), ty.astype(np.int32), src, int(self.steps[k]), vec, note)

    def compare(self, k: int) -> int:
        """Bonds that differ between the event log's rebuild and bond dump frame ``k`` (dynamic bond types only,
        when the dumps hold only those)."""
        st = int(self.steps[k])
        if st not in self.differences:
            pairs, ty = self.events.at(st)
            if self.dynamic is not None:
                pairs = pairs[np.isin(ty, list(self.dynamic))]
            a = {tuple(r) for r in pairs.tolist()}
            b = {tuple(r) for r in self._dump(k)[0].tolist()}
            self.differences[st] = len(a ^ b)
        return self.differences[st]

    def compare_all(self) -> dict:
        """The event log against every bond dump: steps compared, steps that differ, and the largest difference."""
        for k in range(len(self.steps)):
            self.compare(k)
        d = self.differences
        return {"steps": len(d), "differ": sum(1 for v in d.values() if v), "max_difference": max(d.values(), default=0)}


# --------------------------------------------------------------------------- sources
class Source:
    """A trajectory: ``len(source)`` frames, ``source.frame(i)`` one of them, ``source.key()`` its identity for the
    cache (the files' paths, sizes and modification times, and the settings)."""
    kind = "source"
    root: Path | None = None
    units: str | None = None
    _units_map: tuple | None = None

    def units_file(self) -> Path | None:
        """The ``units`` file given, else the sidecar MolForge wrote (``<data>.units``, or the one ``*.units`` file
        in the data file's folder: a job's own data files share its input's atom IDs)."""
        if self.units:
            return _resolve(self.units, self.root)
        data = getattr(self, "data", None)
        return find_units(_resolve(data, self.root)) if data else None

    def unit_ids(self, ids: np.ndarray) -> np.ndarray | None:
        """The precursor molecule (unit) of each atom ID, from the ``units`` data file (its molecule IDs, matched by
        atom ID): for a run whose own data file has the molecule IDs of a cured network. None without one."""
        f = self.units_file()
        if f is None:
            return None
        if self._units_map is None:
            from ...io.lammps_data import UNITS_SUFFIX, atom_ids, read_data, read_units
            if f.name.endswith(UNITS_SUFFIX):
                self._units_map = read_units(f)
            else:
                d = read_data(f)
                self._units_map = (atom_ids(f), np.asarray(d.atoms.get("mol", np.zeros(d.n_atoms)), np.int64))
        uid, umol = self._units_map
        ids = np.asarray(ids, np.int64)
        k = np.clip(np.searchsorted(uid, ids), 0, max(len(uid) - 1, 0))
        if not len(uid) or (uid[k] != ids).any():
            raise ValueError(f"{f.name} does not have every atom of this frame (units are matched by atom ID)")
        return umol[k]

    def __len__(self) -> int:
        raise NotImplementedError

    def frame(self, i: int) -> Frame:
        raise NotImplementedError

    def timesteps(self) -> list[int]:
        return list(range(len(self)))

    def files(self) -> list[Path]:
        return []

    def settings(self) -> dict:
        return {}

    def key(self) -> str:
        files = self.files()
        blob = {"kind": type(self).__name__, "settings": self.settings(), "files": _stamp(files)}
        if not files:
            # held in memory (a plugin's or the console's source): no file stamp can tell two of them apart, so the
            # key is this object's own. Until 2026-11-28 every such source of one class shared a key, and the disk
            # cache handed one source's results to another (CI, macOS).
            blob["memory"] = memory_token(self)
        return hashlib.sha1(json.dumps(blob, sort_keys=True, default=str).encode()).hexdigest()

    def in_memory(self) -> bool:
        """True for a source that reads no files: its results are never kept on disk."""
        return not self.files()

    def folder(self) -> Path | None:
        f = self.files()
        return f[0].parent if f else None


def memory_token(obj) -> str:
    """A token unique to ``obj`` for its whole life, and never reused by a later object (``id()`` is)."""
    tok = getattr(obj, "_molforge_memory_token", None)
    if tok is None:
        import uuid
        tok = uuid.uuid4().hex
        try:
            obj._molforge_memory_token = tok
        except AttributeError:                    # __slots__ without room for it: the key still differs per call
            pass
    return tok


class DumpSource(Source):
    """A LAMMPS ``dump custom`` trajectory (text or ``.gz``) or ``dump netcdf`` file (stage 4.6), and its restart
    continuations, with the topology of ``data`` and the bonds of ``bonds`` (bond dumps). ``log``: the run's
    ``log.lammps`` (for time series)."""

    def __init__(self, dump: str | Path | list, data: str | Path | None = None, bonds: str | Path | list | None = None,
                 dynamic_types: list[int] | None = None, log: str | Path | list | None = None,
                 timestep_fs: float | None = None, join_continuations: bool = True, root: str | Path | None = None,
                 events: str | Path | None = None, script: str | Path | None = None,
                 units: str | Path | None = None):
        self.root = Path(root) if root is not None else None
        self.units = str(units) if units is not None else None
        self.events = str(events) if events is not None else None
        self.script = str(script) if script is not None else None
        self._rebuild = None
        self.dump = [str(d) for d in (dump if isinstance(dump, list | tuple) else [dump])]
        self.data = str(data) if data is not None else None
        self.bonds = [str(b) for b in (bonds if isinstance(bonds, list | tuple) else [bonds])] if bonds else []
        self.dynamic_types = list(dynamic_types) if dynamic_types is not None else None
        self.log = [str(x) for x in (log if isinstance(log, list | tuple) else [log])] if log else []
        self.timestep_fs = timestep_fs
        self.join_continuations = join_continuations
        self._readers: list[ld.DumpReader] | None = None
        self._frames: list[tuple[int, int, int]] = []
        self._topology: Topology | None = None
        self._timeline: BondTimeline | None = None

    # ------------------------------------------------------------------ files
    def _expand(self, names: list[str]) -> list[Path]:
        out = []
        for n in names:
            p = _resolve(n, self.root)
            out += ld.continuations(p) if self.join_continuations else ([p] if p.exists() else [])
        return out

    def dump_files(self) -> list[Path]:
        return self._expand(self.dump)

    def bond_files(self) -> list[Path]:
        return self._expand(self.bonds)

    def log_files(self) -> list[Path]:
        return self._expand(self.log)

    def data_file(self) -> Path | None:
        return _resolve(self.data, self.root) if self.data else None

    def event_files(self) -> list[Path]:
        if not self.events:
            return []
        ev = _resolve(self.events, self.root)
        return [ev, script_for(ev, _resolve(self.script, self.root) if self.script else None)]

    def files(self) -> list[Path]:
        return (self.dump_files() + ([self.data_file()] if self.data else []) + self.bond_files() + self.log_files()
                + self.event_files() + ([self.units_file()] if self.units_file() else []))

    def settings(self) -> dict:
        return {"dump": self.dump, "data": self.data, "bonds": self.bonds, "dynamic_types": self.dynamic_types,
                "log": self.log, "timestep_fs": self.timestep_fs, "join_continuations": self.join_continuations,
                "events": self.events, "script": self.script, "units": self.units}

    def folder(self) -> Path | None:
        f = self.dump_files()
        return f[0].parent if f else _resolve(self.dump[0], self.root).parent

    # ------------------------------------------------------------------ index
    def _open(self) -> None:
        if self._readers is not None:
            return
        files = self.dump_files()
        if not files:
            raise FileNotFoundError(f"no dump file {self.dump}")
        from ...io.lammps_netcdf import NetCDFReader, is_netcdf
        self._readers = [self._reader(p, NetCDFReader, is_netcdf) for p in files]
        frames: list[tuple[int, int, int]] = []
        for fi, r in enumerate(self._readers):
            if not len(r):
                continue
            first = r.timesteps[0]
            frames = [e for e in frames if e[2] < first]
            frames += [(fi, k, t) for k, t in enumerate(r.timesteps)]
        self._frames = frames

    def _reader(self, p: Path, netcdf, is_netcdf):
        """The reader of one trajectory file: NetCDF, a trajectory-reader plugin that recognises it, or the text dump."""
        if is_netcdf(p):
            return netcdf(p, self.timestep_fs)
        from ...io import formats
        from ...plugins import load
        load()
        cls = formats.trajectory_reader_for(p)
        return cls(p, self.timestep_fs) if cls is not None else ld.DumpReader(p)

    def topology(self) -> Topology | None:
        if self._topology is None and self.data:
            self._topology = Topology.from_data(self.data_file())
        return self._topology

    def rebuild(self):
        """The event log's rebuild (``eventlog.Rebuild``), or None without an event log."""
        if self._rebuild is None and self.events and self.topology() is not None:
            ev, script = self.event_files()
            self._rebuild = rebuild_from(self._topology, ev, script)
        return self._rebuild

    def timeline(self) -> BondTimeline | None:
        if self._timeline is None and self.topology() is not None:
            self._timeline = BondTimeline(self._topology, self.bond_files(), self.dynamic_types, self.rebuild())
        return self._timeline

    def __len__(self) -> int:
        self._open()
        return len(self._frames)

    def timesteps(self) -> list[int]:
        self._open()
        return [t for _, _, t in self._frames]

    # ------------------------------------------------------------------ frames
    def frame(self, i: int) -> Frame:
        self._open()
        fi, k, ts = self._frames[i]
        df = self._readers[fi].frame(k)
        return self._to_frame(df)

    def _to_frame(self, df: ld.DumpFrame) -> Frame:
        d = df.data
        part: dict[str, np.ndarray] = {}
        unwrapped = all(c in d for c in ("xu", "yu", "zu"))
        part["position"] = df.positions()
        if "id" in d:
            part["id"] = d["id"]
        if all(c in d for c in ("ix", "iy", "iz")) and not unwrapped:
            part["image"] = np.column_stack([d["ix"], d["iy"], d["iz"]]).astype(np.int64)
        topo = self.topology()
        rows = topo.rows_of(d["id"]) if topo is not None and "id" in d else None
        if rows is not None and (rows < 0).any():
            rows = None                     # atoms the data file does not know: no topology for this frame
        if "type" in d:
            part["type"] = d["type"].astype(np.int64)
        elif rows is not None:
            part["type"] = topo.type[rows]
        if "mol" in d:
            part["mol"] = d["mol"].astype(np.int64)
        elif rows is not None:
            part["mol"] = topo.mol[rows]
        u = self.unit_ids(np.asarray(d["id"], np.int64)) if "id" in d and self.units_file() else None
        if u is not None:
            part["mol0"] = u
        elif rows is not None:            # the precursor molecules (units) of the data file the run started from
            part["mol0"] = topo.mol[rows]
        if "q" in d:
            part["charge"] = d["q"]
        elif rows is not None:
            part["charge"] = topo.charge[rows]
        if "element" in d:
            part["element"] = d["element"]
        elif rows is not None:
            part["element"] = _symbols(topo.element[rows])
        if "type_label" in d:
            part["type_label"] = d["type_label"]
        if topo is not None and "type" in part:
            part["mass"] = topo.masses[np.clip(part["type"] - 1, 0, len(topo.masses) - 1)]
            if "type_label" not in part and topo.type_labels:
                labels = np.array(topo.type_labels, dtype=object)
                part["type_label"] = labels[np.clip(part["type"] - 1, 0, len(labels) - 1)]
        skip = {"id", "type", "mol", "q", "element", "type_label", "x", "y", "z", "xu", "yu", "zu", "xs", "ys", "zs",
                "ix", "iy", "iz"}
        for c in df.columns:
            if c not in skip:
                part[c] = d[c]
        cell = Cell(df.cell_matrix(), df.box[:, 0].copy())
        attrs = {"timestep": int(df.timestep), "unwrapped": unwrapped, "n_atoms": df.n_atoms}
        if self.timestep_fs:
            attrs["time_ps"] = df.timestep * self.timestep_fs / 1000.0
        elif getattr(df, "time_fs", None) is not None:      # a NetCDF dump records the time itself
            attrs["time_ps"] = df.time_fs / 1000.0
        bonds = Bonds.empty()
        if rows is not None:
            tl = self.timeline()
            b = tl.at(df.timestep)
            if len(rows) != len(topo.ids) or not np.array_equal(rows, np.arange(len(rows))):
                # a dump of a subset (or another order): keep the bonds whose atoms are both in this frame
                where = np.full(len(topo.ids), -1, np.int64)
                where[rows] = np.arange(len(rows))
                p = where[b.pairs] if len(b.pairs) else b.pairs
                ok = (p >= 0).all(axis=1) if len(p) else np.zeros(0, bool)
                b = Bonds(np.sort(p[ok], axis=1), b.types[ok], b.source, b.source_step)
            bonds = b
        return Frame(part, bonds, cell, attrs)


def find_units(data: Path) -> Path | None:
    """The units sidecar of a data file: ``<data>.units``, else the only ``*.units`` file in its folder."""
    q = data.with_name(data.name + ".units")
    if q.exists():
        return q
    found = sorted(data.parent.glob("*.units")) if data.parent.is_dir() else []
    return found[0] if len(found) == 1 else None


def script_for(events: Path, script: Path | None = None) -> Path:
    """The input script that defines an event log's reactions: ``script``, else ``in.cure`` or ``in.protocol`` (the
    first that runs bond/react) beside the event log."""
    if script is not None:
        return script
    for name in ("in.cure", "in.protocol"):
        q = events.parent / name
        if q.exists() and "bond/react" in q.read_text(encoding="utf-8", errors="replace"):
            return q
    return events.parent / "in.cure"


def rebuild_from(topology: Topology, events: Path, script: Path):
    from . import eventlog
    rx = eventlog.reactions(script)
    return eventlog.Rebuild(topology, eventlog.read(events, {n: r.limit for n, r in rx.items()}), rx)


def sites_from_script(script: Path) -> int | None:
    """The limiting-site count of a MolForge cure (``variable conversion equal v_reacted/N``)."""
    import re
    if not script.exists():
        return None
    m = re.search(r"variable\s+conversion\s+equal\s+v_reacted/(\d+)", script.read_text(encoding="utf-8",
                                                                                          errors="replace"))
    return int(m.group(1)) if m else None


def _symbols(z: np.ndarray) -> np.ndarray:
    """Element symbols for atomic numbers (``X`` where the data file's mass matched no element)."""
    from ...model.elements import SYMBOL
    return np.array([SYMBOL.get(int(v), "X") for v in z], dtype=object)


class DataSource(Source):
    """A LAMMPS data file as a one-frame trajectory, with its topology."""

    def __init__(self, data: str | Path, root: str | Path | None = None, units: str | Path | None = None):
        self.root = Path(root) if root is not None else None
        self.data = str(data)
        self.units = str(units) if units is not None else None
        self._frame: Frame | None = None

    def files(self) -> list[Path]:
        return [_resolve(self.data, self.root)] + ([self.units_file()] if self.units_file() else [])

    def settings(self) -> dict:
        return {"data": self.data, "units": self.units}

    def __len__(self) -> int:
        return 1

    def frame(self, i: int) -> Frame:
        if i not in (0, -1):
            raise IndexError(i)
        if self._frame is None:
            t = Topology.from_data(self.files()[0])
            labels = np.array(t.type_labels, dtype=object)
            part = {"position": t.positions, "id": t.ids, "type": t.type, "mol": t.mol, "charge": t.charge,
                    "mass": t.masses[t.type - 1] if len(t.masses) else np.zeros(len(t.ids)),
                    "type_label": labels[t.type - 1] if len(labels) else np.array([""] * len(t.ids), object),
                    "element": _symbols(t.element)}
            u = self.unit_ids(t.ids)
            part["mol0"] = t.mol if u is None else u
            self._frame = Frame(part, Bonds(t.bond_pairs, t.bond_types, "data file"), t.cell, {"timestep": 0})
        return self._frame.copy()


class XYZSource(Source):
    """An XYZ or extended-XYZ trajectory, read through ASE (positions and the cell only)."""

    def __init__(self, path: str | Path, root: str | Path | None = None):
        self.root = Path(root) if root is not None else None
        self.path = str(path)
        self._n: int | None = None

    def files(self) -> list[Path]:
        return [_resolve(self.path, self.root)]

    def settings(self) -> dict:
        return {"path": self.path}

    def __len__(self) -> int:
        if self._n is None:
            from ase.io import iread
            self._n = sum(1 for _ in iread(str(self.files()[0]), index=":"))
        return self._n

    def frame(self, i: int) -> Frame:
        from ase.io import read
        a = read(str(self.files()[0]), index=i)
        cell = None
        if a.cell.rank == 3:
            cell = Cell(np.asarray(a.cell[:], float), np.zeros(3), tuple(bool(x) for x in a.pbc))
        part = {"position": a.get_positions(), "element": np.array(a.get_chemical_symbols(), dtype=object),
                "mass": a.get_masses()}
        return Frame(part, Bonds.empty(), cell, {"timestep": i, "unwrapped": True})


class LogSource(Source):
    """A run without a trajectory dump: its ``log.lammps`` (for time series) and, optionally, a data file as the one
    frame (a cure, a weld hold or a Tg run that wrote no dump)."""

    def __init__(self, log: str | Path | list, data: str | Path | None = None, join_continuations: bool = True,
                 root: str | Path | None = None):
        self.root = Path(root) if root is not None else None
        self.log = [str(x) for x in (log if isinstance(log, list | tuple) else [log])]
        self.data = str(data) if data is not None else None
        self.join_continuations = join_continuations
        self._data_source = DataSource(self.data, root) if self.data else None

    def log_files(self) -> list[Path]:
        out = []
        for n in self.log:
            p = _resolve(n, self.root)
            out += ld.continuations(p) if self.join_continuations else ([p] if p.exists() else [])
        return out

    def files(self) -> list[Path]:
        return self.log_files() + ([_resolve(self.data, self.root)] if self.data else [])

    def settings(self) -> dict:
        return {"log": self.log, "data": self.data, "join_continuations": self.join_continuations}

    def folder(self) -> Path | None:
        return _resolve(self.log[0], self.root).parent

    def __len__(self) -> int:
        return 1 if self._data_source else 0

    def frame(self, i: int) -> Frame:
        if self._data_source is None:
            raise IndexError("this source has no frames (a log only)")
        return self._data_source.frame(i)


class TopologySource(Source):
    """A run's bonds over time without an atom trajectory: what a cure writes (bond dumps every few ps and, where
    LAMMPS supports it, the bond/react event log; ADR-0026 §1). One frame per bond-dump step; with an event log and
    no bond dumps, one every ``interval`` steps up to the last event.

    The atoms are the data file's, and so are the positions: they are the start of the run, marked as such
    (``positions`` attribute). Bond vectors come from the bond dumps (``dx dy dz``), so the network modifiers can
    check percolation without positions. ``log``: the run's ``log.lammps``, for the conversion at each frame when
    there is no event log (its ``v_conversion`` column)."""

    def __init__(self, data: str | Path, bonds: str | Path | list | None = None, events: str | Path | None = None,
                 script: str | Path | None = None, log: str | Path | list | None = None,
                 timestep_fs: float | None = None, interval: int = 1000, dynamic_types: list[int] | None = None,
                 join_continuations: bool = True, root: str | Path | None = None, units: str | Path | None = None):
        self.root = Path(root) if root is not None else None
        self.units = str(units) if units is not None else None
        self.data = str(data)
        self.bonds = [str(b) for b in (bonds if isinstance(bonds, list | tuple) else [bonds])] if bonds else []
        self.events = str(events) if events is not None else None
        self.script = str(script) if script is not None else None
        self.log = [str(x) for x in (log if isinstance(log, list | tuple) else [log])] if log else []
        self.timestep_fs = timestep_fs
        self.interval = int(interval)
        self.dynamic_types = list(dynamic_types) if dynamic_types is not None else None
        self.join_continuations = join_continuations
        self._topology: Topology | None = None
        self._timeline: BondTimeline | None = None
        self._rebuild = None
        self._steps: list[int] | None = None
        self._conv: tuple[np.ndarray, np.ndarray] | None = None

    def _expand(self, names: list[str]) -> list[Path]:
        out = []
        for n in names:
            p = _resolve(n, self.root)
            out += ld.continuations(p) if self.join_continuations else ([p] if p.exists() else [])
        return out

    def script_file(self) -> Path | None:
        if self.script:
            return _resolve(self.script, self.root)
        if self.events:
            return script_for(_resolve(self.events, self.root))
        for name in ("in.cure", "in.protocol"):
            q = _resolve(self.data, self.root).parent / name
            if q.exists():
                return q
        return None

    def files(self) -> list[Path]:
        out = [_resolve(self.data, self.root)] + self._expand(self.bonds) + self._expand(self.log)
        if self.events:
            out += [_resolve(self.events, self.root), self.script_file()]
        return out + ([self.units_file()] if self.units_file() else [])

    def settings(self) -> dict:
        return {"data": self.data, "bonds": self.bonds, "events": self.events, "script": self.script, "log": self.log,
                "timestep_fs": self.timestep_fs, "interval": self.interval, "dynamic_types": self.dynamic_types,
                "join_continuations": self.join_continuations, "units": self.units}

    def folder(self) -> Path | None:
        return _resolve(self.data, self.root).parent

    def topology(self) -> Topology:
        if self._topology is None:
            self._topology = Topology.from_data(_resolve(self.data, self.root))
        return self._topology

    def rebuild(self):
        if self._rebuild is None and self.events:
            self._rebuild = rebuild_from(self.topology(), _resolve(self.events, self.root), self.script_file())
        return self._rebuild

    def timeline(self) -> BondTimeline:
        if self._timeline is None:
            self._timeline = BondTimeline(self.topology(), self._expand(self.bonds), self.dynamic_types,
                                          self.rebuild())
        return self._timeline

    def timesteps(self) -> list[int]:
        if self._steps is None:
            tl = self.timeline()
            steps = tl.steps.tolist()
            if not steps and self.rebuild() is not None:
                last = int(self._rebuild.steps[-1]) if len(self._rebuild.steps) else 0
                steps = list(range(0, last + self.interval, self.interval))
            self._steps = [int(s) for s in steps] or [0]
        return self._steps

    def __len__(self) -> int:
        return len(self.timesteps())

    def _timestep_fs(self) -> float | None:
        if self.timestep_fs:
            return float(self.timestep_fs)
        sc = self.script_file()
        if sc is not None and sc.exists():
            import re
            m = re.search(r"^\s*timestep\s+([0-9.eE+-]+)", sc.read_text(encoding="utf-8", errors="replace"), re.M)
            if m:
                return float(m.group(1))
        return None

    def _conversion(self, step: int) -> float | None:
        rb = self.rebuild()
        sc = self.script_file()
        sites = sites_from_script(sc) if sc is not None else None
        if rb is not None and sites:
            return rb.reacted(step) / sites
        if self._conv is None:
            from ...io.lammps_log import parse_log
            st, cv = [], []
            for f in self._expand(self.log):
                for b in parse_log(f).blocks:
                    if "v_conversion" in b.columns and "Step" in b.columns:
                        a = b.array()
                        st.append(a[:, b.columns.index("Step")])
                        cv.append(a[:, b.columns.index("v_conversion")])
            self._conv = (np.concatenate(st), np.concatenate(cv)) if st else (np.zeros(0), np.zeros(0))
        st, cv = self._conv
        if not len(st):
            return None
        k = int(np.searchsorted(st, step, side="right") - 1)
        return float(cv[k]) if k >= 0 else None

    def frame(self, i: int) -> Frame:
        step = self.timesteps()[i]
        t = self.topology()
        labels = np.array(t.type_labels, dtype=object)
        u = self.unit_ids(t.ids)
        part = {"position": t.positions, "id": t.ids, "type": t.type, "mol": t.mol, "mol0": t.mol if u is None else u,
                "charge": t.charge,
                "mass": t.masses[t.type - 1] if len(t.masses) else np.zeros(len(t.ids)),
                "type_label": labels[t.type - 1] if len(labels) else np.array([""] * len(t.ids), object),
                "element": _symbols(t.element)}
        attrs = {"timestep": int(step), "positions": "data file (the start of the run)"}
        dt = self._timestep_fs()
        if dt:
            attrs["time_ps"] = step * dt / 1000.0
        c = self._conversion(step)
        if c is not None:
            attrs["conversion"] = c
        if self.rebuild() is not None:
            attrs["reactions"] = self._rebuild.reacted(step)
        return Frame(part, self.timeline().at(step), t.cell, attrs)


SOURCES = {c.__name__: c for c in (DumpSource, DataSource, XYZSource, LogSource, TopologySource)}
