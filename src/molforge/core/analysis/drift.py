"""Energy conservation in an NVE run (ADR-0050 gates): how far the total energy drifts and how much it fluctuates.

The drift is the slope of a least-squares line through TotEng against time, per atom (meV/atom/ps); the fluctuation
is the RMS of TotEng about that line (meV/atom), set beside the RMS of the kinetic energy (what a thermostat-free
run moves around). Both come from the thermo rows of one stage's log: an lmp_fc chain's ``log.<stage>.lammps``, or
the last thermo block of a ``log.lammps``.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np


def _rows(log: Path) -> tuple[list[str], np.ndarray]:
    from ..potentials.fc_run import thermo_rows
    cols, rows = thermo_rows(Path(log))
    if not rows:
        raise ValueError(f"{Path(log).name}: no thermo rows")
    return cols, np.asarray(rows, float)


def nve_log(folder: Path) -> Path:
    """The log of a job's NVE stage: the lmp_fc stage whose input runs ``fix … nve``, else ``log.lammps``."""
    folder = Path(folder)
    for inp in sorted(folder.glob("stage.*.in")):
        if re.search(r"^fix\s+\S+\s+all\s+nve\b", inp.read_text(encoding="utf-8", errors="replace"), re.M):
            return folder / f"log.{inp.name.split('.')[1]}.lammps"
    if (folder / "log.lammps").exists():
        return folder / "log.lammps"
    raise FileNotFoundError(f"{folder}: no NVE stage log")


def atoms_in(folder: Path) -> int:
    """The atom count from the job's data file (``N atoms`` in its header)."""
    for p in sorted(Path(folder).glob("data.*")):
        for ln in p.read_text(encoding="utf-8", errors="replace").splitlines()[:20]:
            m = re.match(r"^\s*(\d+)\s+atoms\s*$", ln)
            if m:
                return int(m.group(1))
    raise FileNotFoundError(f"{folder}: no data file with an atom count")


def nve_drift(log: Path, n_atoms: int, skip_ps: float = 0.0) -> dict:
    """Drift and fluctuation of TotEng in ``log`` (metal units: eV, ps), per atom, after ``skip_ps``."""
    cols, a = _rows(log)
    need = [c for c in ("Time", "TotEng", "KinEng") if c not in cols]
    if need:
        raise ValueError(f"{Path(log).name}: no {', '.join(need)} column (thermo_style needs time, ke and etotal)")
    t, e, k = (a[:, cols.index(c)] for c in ("Time", "TotEng", "KinEng"))
    keep = t >= t[0] + skip_ps
    t, e, k = t[keep], e[keep], k[keep]
    if len(t) < 3:
        raise ValueError(f"{Path(log).name}: fewer than 3 thermo rows to fit")
    slope, icpt = np.polyfit(t - t[0], e, 1)
    resid = e - (icpt + slope * (t - t[0]))
    per = 1000.0 / n_atoms                                   # eV -> meV per atom
    out = {"log": Path(log).name, "atoms": n_atoms, "rows": len(t), "span_ps": float(t[-1] - t[0]),
           "drift_meV_atom_ps": float(slope * per), "fluct_rms_meV_atom": float(resid.std() * per),
           "net_change_meV_atom": float((e[-1] - e[0]) * per), "ke_rms_meV_atom": float(k.std() * per)}
    if "Temp" in cols:
        out["T_mean_K"] = float(a[keep, cols.index("Temp")].mean())
    return out
