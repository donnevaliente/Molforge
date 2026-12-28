"""LAMMPS text ``dump custom`` reader, text or ``.gz``, with a byte-offset frame index (random access, ADR-0011).

Streaming (ADR-0026 §2): the reader holds the index, never the frames. Each frame is read as one block (from its
offset to the next frame's) and parsed with NumPy. The index is saved beside the dump (``<dump>.mfidx``, keyed by
the dump's size and modification time), so reopening a large dump does not rescan it.
"""
from __future__ import annotations

import gzip
import io
import json
import mmap
import os
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

INDEX_VERSION = 1
MARK = b"ITEM: TIMESTEP"
STRING_COLUMNS = ("element", "type_label")
INT_COLUMNS = ("id", "mol", "type", "ix", "iy", "iz", "proc")
CONTINUATION = re.compile(r"\.c(\d+)\.")


@dataclass
class DumpFrame:
    timestep: int
    box: np.ndarray            # (3,2) lo/hi
    tilt: np.ndarray           # (3,) xy xz yz
    columns: list[str]
    data: dict[str, np.ndarray]

    @property
    def n_atoms(self) -> int:
        return len(next(iter(self.data.values()))) if self.data else 0

    def positions(self, unwrap: bool = False) -> np.ndarray:
        """Positions (n, 3), Å, from whichever columns the dump has: unwrapped (``xu``), wrapped (``x``, unwrapped with
        the image flags when ``unwrap`` and the dump has them) or scaled (``xs``)."""
        """Positions (n, 3), Å, from whichever columns the dump has: unwrapped (``xu``), wrapped (``x``, unwrapped with
        the image flags when ``unwrap`` and the dump has them) or scaled (``xs``)."""
        if all(k in self.data for k in ("xu", "yu", "zu")):
            return np.column_stack([self.data["xu"], self.data["yu"], self.data["zu"]])
        if all(k in self.data for k in ("x", "y", "z")):
            pos = np.column_stack([self.data["x"], self.data["y"], self.data["z"]])
            if unwrap and all(k in self.data for k in ("ix", "iy", "iz")):
                img = np.column_stack([self.data["ix"], self.data["iy"], self.data["iz"]])
                pos = pos + img @ self.cell_matrix()
            return pos
        if all(k in self.data for k in ("xs", "ys", "zs")):
            frac = np.column_stack([self.data["xs"], self.data["ys"], self.data["zs"]])
            return frac @ self.cell_matrix() + self.box[:, 0]
        raise KeyError("dump has no position columns")

    def cell_matrix(self) -> np.ndarray:
        """Rows a, b, c of the cell (Å): a = (lx, 0, 0), b = (xy, ly, 0), c = (xz, yz, lz)."""
        lx, ly, lz = self.box[:, 1] - self.box[:, 0]
        xy, xz, yz = self.tilt
        return np.array([[lx, 0.0, 0.0], [xy, ly, 0.0], [xz, yz, lz]])


def continuations(path: str | Path) -> list[Path]:
    """``path`` and its restart continuations, in step order. A continuation puts ``.c<step>`` before the last
    extension, as the protocols write them (ADR-0023): ``dump.prod.lammpstrj`` -> ``dump.prod.c50000.lammpstrj``,
    ``bonds.hold.dump`` -> ``bonds.hold.c50000.dump`` (``.gz`` kept at the end)."""
    p = Path(path)
    name, gz = (p.name[:-3], ".gz") if p.name.endswith(".gz") else (p.name, "")
    if "." not in name:
        return [p] if p.exists() else []
    head, ext = name.rsplit(".", 1)
    found = []
    for q in p.parent.glob(f"{head}.c*.{ext}{gz}"):
        m = CONTINUATION.search(q.name)
        if m and q.name == f"{head}.c{m.group(1)}.{ext}{gz}":
            found.append((int(m.group(1)), q))
    return ([p] if p.exists() else []) + [q for _, q in sorted(found)]


class DumpReader:
    def __init__(self, path: str | Path, save_index: bool = True):
        self.path = Path(path)
        self.gz = self.path.suffix == ".gz"
        self.offsets: list[int] = []
        self.timesteps: list[int] = []
        self.end = 0                        # uncompressed size: the last frame ends here
        self._gz_handle = None
        if not self._load_index():
            self._index()
            if save_index:
                self._save_index()

    # ------------------------------------------------------------------ the index
    def _index_path(self) -> Path:
        return self.path.with_name(self.path.name + ".mfidx")

    def _stamp(self) -> dict:
        st = self.path.stat()
        return {"version": INDEX_VERSION, "size": st.st_size, "mtime_ns": st.st_mtime_ns}

    def _load_index(self) -> bool:
        try:
            d = json.loads(self._index_path().read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return False
        if {k: d.get(k) for k in ("version", "size", "mtime_ns")} != self._stamp():
            return False
        self.offsets, self.timesteps, self.end = d["offsets"], d["timesteps"], d["end"]
        return True

    def _save_index(self) -> None:
        try:
            self._index_path().write_text(json.dumps({**self._stamp(), "end": self.end, "offsets": self.offsets,
                                                      "timesteps": self.timesteps}), encoding="utf-8")
        except OSError:
            pass                            # a read-only folder: index again next time

    def _index(self) -> None:
        if self.gz:
            self._index_stream()
            return
        size = self.path.stat().st_size
        if size == 0:
            return
        with open(self.path, "rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as mm:
            pos = mm.find(MARK)
            while pos >= 0:
                if pos == 0 or mm[pos - 1] in (10, 13):
                    nl = mm.find(b"\n", pos)
                    nl2 = mm.find(b"\n", nl + 1)
                    self.offsets.append(pos)
                    self.timesteps.append(int(mm[nl + 1:nl2 if nl2 > 0 else size].split()[0]))
                pos = mm.find(MARK, pos + len(MARK))
            self.end = size

    def _index_stream(self) -> None:
        """The index of a compressed dump: one pass over the decompressed lines (offsets are positions in the
        decompressed stream)."""
        pos, expect = 0, False
        with gzip.open(self.path, "rb") as f:
            for line in f:
                if expect:
                    self.timesteps.append(int(line.split()[0]))
                    expect = False
                elif line.startswith(MARK):
                    self.offsets.append(pos)
                    expect = True
                pos += len(line)
        self.end = pos

    # ------------------------------------------------------------------ frames
    def __len__(self) -> int:
        return len(self.offsets)

    def _block(self, i: int) -> bytes:
        a = self.offsets[i]
        b = self.offsets[i + 1] if i + 1 < len(self.offsets) else self.end
        if not self.gz:
            with open(self.path, "rb") as f:
                f.seek(a)
                return f.read(b - a)
        # gzip: forward seeks decompress from the current position; a backward one starts again from the top
        h = self._gz_handle
        if h is None or h.tell() > a:
            if h is not None:
                h.close()
            h = self._gz_handle = gzip.open(self.path, "rb")
        h.seek(a)
        return h.read(b - a)

    def frame(self, i: int) -> DumpFrame:
        if i < 0:
            i += len(self)
        return parse_block(self._block(i))

    def __iter__(self):
        for i in range(len(self)):
            yield self.frame(i)

    def close(self) -> None:
        if self._gz_handle is not None:
            self._gz_handle.close()
            self._gz_handle = None

    def __del__(self):
        try:
            self.close()
        except Exception:
            pass


def parse_block(block: bytes) -> DumpFrame:
    """One frame of a ``dump custom`` file (from its ``ITEM: TIMESTEP`` line to the next frame)."""
    f = io.BytesIO(block)
    f.readline()
    ts = int(f.readline().split()[0])
    f.readline()
    n = int(f.readline().split()[0])
    head = f.readline().decode().split()
    tilt = np.zeros(3)
    box = np.zeros((3, 2))
    for d in range(3):
        vals = [float(v) for v in f.readline().split()]
        box[d] = vals[:2]
        if len(vals) > 2:
            tilt[d] = vals[2]
    cols = f.readline().decode().split()[2:]
    rows = f.read()
    data = _columns(rows, cols, n)
    if "id" in data:
        order = np.argsort(data["id"], kind="stable")
        if not np.all(order[:-1] < order[1:]):
            data = {k: v[order] for k, v in data.items()}
    if "xy" in head:  # triclinic: bounds are bounding-box values; convert to lo/hi of the cell
        xy, xz, yz = tilt
        box[0] -= [min(0, xy, xz, xy + xz), max(0, xy, xz, xy + xz)]
        box[1] -= [min(0, yz), max(0, yz)]
    return DumpFrame(ts, box, tilt, cols, data)


def _columns(rows: bytes, cols: list[str], n: int) -> dict[str, np.ndarray]:
    nc = len(cols)
    if n == 0:
        return {c: np.zeros(0, object if c in STRING_COLUMNS else np.int64 if c in INT_COLUMNS else float)
                for c in cols}
    strings = [k for k, c in enumerate(cols) if c in STRING_COLUMNS]
    if not strings:             # NumPy's C parser (faster here than np.fromstring: 0.10 s against 0.24 s at 100k atoms)
        table = np.loadtxt(io.BytesIO(rows), dtype=np.float64, comments=None, ndmin=2, max_rows=n)
        if table.shape != (n, nc):
            raise ValueError(f"dump frame: {table.shape} values for {n} atoms x {nc} columns")
    else:                       # string columns (element, type_label): NumPy's C parser, numbers and strings apart
        num = [k for k in range(nc) if k not in strings]
        out = {}
        for k in strings:
            out[cols[k]] = np.loadtxt(io.BytesIO(rows), dtype=str, usecols=[k], comments=None, ndmin=1,
                                      max_rows=n).astype(object)
        if num:
            table = np.loadtxt(io.BytesIO(rows), dtype=np.float64, usecols=num, comments=None, ndmin=2, max_rows=n)
            for j, k in enumerate(num):
                c = cols[k]
                out[c] = table[:, j].astype(np.int64) if c in INT_COLUMNS else table[:, j].copy()
        return {c: out[c] for c in cols}
    out = {}
    for k, c in enumerate(cols):
        out[c] = table[:, k].astype(np.int64) if c in INT_COLUMNS else table[:, k].copy()
    return out


def joined(paths: list[str | Path]) -> list[tuple[int, int, int]]:
    """Frames of a run and its continuations as ``(file index, frame index, timestep)``. A later file (a restart from
    a checkpoint) replaces every earlier frame from its own first timestep on, because those frames belong to the
    run that was stopped (the rule of ``react.exchange.read_bond_dumps``)."""
    out: list[tuple[int, int, int]] = []
    for fi, p in enumerate(paths):
        r = DumpReader(p)
        if not len(r):
            continue
        first = r.timesteps[0]
        out = [e for e in out if e[2] < first]
        out += [(fi, k, t) for k, t in enumerate(r.timesteps)]
    return out


def index_size(path: str | Path) -> int:
    """Bytes of the saved index of ``path`` (0 when none)."""
    q = Path(path).with_name(Path(path).name + ".mfidx")
    return os.path.getsize(q) if q.exists() else 0
