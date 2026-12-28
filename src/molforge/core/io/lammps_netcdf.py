"""LAMMPS ``dump netcdf`` reader (ADR-0026 §2; docs/phase4.md stage 4.6), with the text reader's interface.

The format was taken from a real file before this reader was written (LAMMPS 30 Sep 2026, ``dump netcdf`` and
``dump_modify double yes thermo yes``; ``workspace/netcdf_check``):

- AMBER conventions (``Conventions = "AMBER"``), dimensions ``frame`` (unlimited), ``atom``, ``spatial``;
- ``time`` per frame, in the run's time unit (its ``units`` attribute: femtosecond for ``units real``);
- the cell as ``cell_origin``, ``cell_lengths`` (a, b, c) and ``cell_angles`` (alpha, beta, gamma, degrees);
- ``x y z`` as ``coordinates`` (frame, atom, 3); ``xu yu zu`` as ``unwrapped_coordinates``; ``xs ys zs`` as
  ``scaled_coordinates``; ``vx vy vz`` as ``velocities``; ``fx fy fz`` as ``forces``; ``mux muy muz`` as ``mu``;
- every other per-atom column under its own name (``id``, ``mol``, ``type``, ``q``, ``ix``…);
- with ``thermo yes``, the thermo keywords per frame (``Step``, ``Temp``…). These are only fresh on thermo steps: a
  frame between them repeats the last thermo output (in the real file, ``Step`` read 1000, 1000, 1100 for frames at
  1000, 1050, 1100). They are not used for anything but a fallback timestep, and the log stays the thermo source.

Floats are single precision unless the dump says ``double yes``. The timestep is ``time`` over the timestep given
(``timestep_fs``); without one, ``Step`` if it rises at every frame; else the frame's index (and the reader says so). A frame is read by
slicing, never the whole file. netCDF4 is not safe for concurrent access, so reads are serialised per reader.
"""
from __future__ import annotations

import threading
from pathlib import Path

import numpy as np

from .lammps_dump import DumpFrame

VECTORS = {"coordinates": ("x", "y", "z"), "unwrapped_coordinates": ("xu", "yu", "zu"),
           "scaled_coordinates": ("xs", "ys", "zs"), "velocities": ("vx", "vy", "vz"), "forces": ("fx", "fy", "fz"),
           "mu": ("mux", "muy", "muz")}
FS_PER = {"femtosecond": 1.0, "femtoseconds": 1.0, "fs": 1.0, "picosecond": 1000.0, "picoseconds": 1000.0,
          "ps": 1000.0, "nanosecond": 1e6, "nanoseconds": 1e6, "second": 1e15, "seconds": 1e15}
INT_COLUMNS = ("id", "mol", "type", "ix", "iy", "iz", "proc")
SKIP = {"spatial", "cell_spatial", "cell_angular", "time", "cell_origin", "cell_lengths", "cell_angles"}


def is_netcdf(path: str | Path) -> bool:
    p = Path(path)
    if p.suffix.lower() in (".nc", ".ncdf", ".netcdf"):
        return True
    try:
        with open(p, "rb") as f:
            head = f.read(4)
    except OSError:
        return False
    return head[:3] == b"CDF" or head == b"\x89HDF"


def cell_from_lengths_angles(lengths, angles) -> tuple[np.ndarray, np.ndarray]:
    """LAMMPS's (lx, ly, lz) and tilts (xy, xz, yz) from a, b, c and alpha, beta, gamma (degrees)."""
    a, b, c = (float(v) for v in lengths)
    al, be, ga = (np.radians(float(v)) for v in angles)
    lx = a
    xy = b * np.cos(ga)
    xz = c * np.cos(be)
    ly = np.sqrt(max(b * b - xy * xy, 0.0))
    yz = (b * c * np.cos(al) - xy * xz) / ly if ly > 0 else 0.0
    lz = np.sqrt(max(c * c - xz * xz - yz * yz, 0.0))
    tilt = np.array([xy, xz, yz])
    tilt[np.abs(tilt) < 1e-9 * max(a, b, c, 1.0)] = 0.0             # 90° in float32 gives cos ~ 1e-8, not 0
    return np.array([lx, ly, lz]), tilt


class NetCDFReader:
    def __init__(self, path: str | Path, timestep_fs: float | None = None):
        try:
            import netCDF4
        except ImportError as e:            # a dependency since stage 4.6; a clear message if an install lacks it
            raise ImportError("reading a NetCDF dump needs the netCDF4 package (pip install netCDF4)") from e
        self.path = Path(path)
        self._lock = threading.Lock()
        self.ds = netCDF4.Dataset(str(self.path), "r")
        self.ds.set_auto_mask(False)
        v = self.ds.variables
        if "frame" not in self.ds.dimensions or "atom" not in self.ds.dimensions:
            raise ValueError(f"{self.path.name}: not a LAMMPS/AMBER NetCDF trajectory (no frame or atom dimension)")
        n = len(self.ds.dimensions["frame"])
        self.time_unit = v["time"].getncattr("units") if "time" in v and "units" in v["time"].ncattrs() else ""
        self.time = np.asarray(v["time"][:], float) if "time" in v else np.zeros(n)
        self.timestep_note = ""
        step = np.asarray(v["Step"][:], np.int64) if "Step" in v else None
        if timestep_fs and self.time_unit.lower() in FS_PER:
            fs = self.time * FS_PER[self.time_unit.lower()]
            self.timesteps = [int(round(t / timestep_fs)) for t in fs]
        elif step is not None and (len(step) < 2 or (np.diff(step) > 0).all()):
            self.timesteps = [int(s) for s in step]
        else:
            self.timesteps = list(range(n))
            self.timestep_note = "the frame's index: the file has no Step and no timestep was given"
        self.atom_columns: list[tuple[str, str, int | None]] = []        # (variable, column, component)
        self.thermo: list[str] = []
        for name, var in v.items():
            if name in SKIP:
                continue
            dims = var.dimensions
            if dims == ("frame",):
                self.thermo.append(name)
            elif dims[:2] == ("frame", "atom") and len(dims) == 2:
                self.atom_columns.append((name, name, None))
            elif dims[:2] == ("frame", "atom") and len(dims) == 3:
                names = VECTORS.get(name) or tuple(f"{name}[{k + 1}]" for k in range(var.shape[2]))
                for k, col in enumerate(names):
                    self.atom_columns.append((name, col, k))
        self.columns = [c for _, c, _ in self.atom_columns]

    def __len__(self) -> int:
        return len(self.timesteps)

    def time_fs(self, i: int) -> float | None:
        f = FS_PER.get(self.time_unit.lower())
        return float(self.time[i] * f) if f is not None else None

    def frame(self, i: int) -> DumpFrame:
        if i < 0:
            i += len(self)
        v = self.ds.variables
        data: dict[str, np.ndarray] = {}
        with self._lock:
            read: dict[str, np.ndarray] = {}
            for var, col, k in self.atom_columns:
                if var not in read:
                    read[var] = np.asarray(v[var][i])
                a = read[var] if k is None else read[var][:, k]
                data[col] = a.astype(np.int64) if col in INT_COLUMNS else np.ascontiguousarray(a, dtype=np.float64)
            lengths = np.asarray(v["cell_lengths"][i], float)
            angles = np.asarray(v["cell_angles"][i], float) if "cell_angles" in v else np.full(3, 90.0)
            origin = np.asarray(v["cell_origin"][i], float) if "cell_origin" in v else np.zeros(3)
        if "id" in data:
            order = np.argsort(data["id"], kind="stable")
            if not np.all(order[:-1] < order[1:]):
                data = {k: a[order] for k, a in data.items()}
        ll, tilt = cell_from_lengths_angles(lengths, angles)
        box = np.column_stack([origin, origin + ll])
        fr = DumpFrame(self.timesteps[i], box, tilt, list(self.columns), data)
        fr.time_fs = self.time_fs(i)
        return fr

    def __iter__(self):
        for i in range(len(self)):
            yield self.frame(i)

    def close(self) -> None:
        ds = getattr(self, "ds", None)
        if ds is not None and ds.isopen():
            ds.close()

    def __del__(self):
        try:
            self.close()
        except Exception:
            pass
