"""Minimisations MolForge can trust: held dihedrals and stopping criteria (2026-12-05; two traps found in the
cellulose lattice investigation, ADR-0032).

* **fix restrain dihedral.** The LAMMPS on the development PC holds a dihedral 180° away from the value it is given
  (a cellobiose held at its crystal torsions came out with every one of them turned by 180°). The documentation says
  the minimum is at the value given. ``dihedral_offset`` measures what the local LAMMPS does, on four atoms, once per
  executable; ``restrain_lines`` writes targets that the local LAMMPS holds at the values asked for; ``held_error``
  measures the result, because a held minimisation is only used once every held dihedral is checked.
* **Stopping criteria.** A minimisation that stops on "linesearch alpha is zero", or on its iteration or evaluation
  limit, has not necessarily reached a minimum. With ``fix box/relax`` the cell it leaves is not the 0 K cell: the
  cellulose crystal stopped at c 10.51 Å and at 10.416 Å, where a 10 K NPT run gives 10.61 Å. ``min_stats`` reads every
  minimisation's stopping criterion and final forces from a log; ``require_minimum`` raises when the last one ends
  above a force limit. MolForge never takes a cell from ``box/relax``: a 0 K estimate of a cell is a low-temperature NPT
  run.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

PROBE_TARGET = 50.0                       # degrees; the probe starts at -60, so both conventions are a clear move away
HELD_TOL_DEG = 1.0
CONVERGED = ("energy tolerance", "force tolerance")


class HeldError(RuntimeError):
    pass


def dihedral(x: np.ndarray, i: int, j: int, k: int, m: int) -> float:
    """IUPAC dihedral i-j-k-m in degrees, (-180, 180]."""
    b0, b1, b2 = x[i] - x[j], x[k] - x[j], x[m] - x[k]
    b1n = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1n) * b1n, b2 - (b2 @ b1n) * b1n
    return float(np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w)))


def wrap(a: float) -> float:
    return (a + 180.0) % 360.0 - 180.0


_OFFSETS: dict[str, float] = {}


def _probe_geometry(phi: float) -> np.ndarray:
    """Four atoms 1.5 Å apart, 110° angles, dihedral ``phi``: b-c along x, a in the xy plane, d turned about x."""
    th = np.radians(110.0)
    for sgn in (1.0, -1.0):
        p = sgn * np.radians(phi)
        x = np.array([[1.5 * np.cos(th), 1.5 * np.sin(th), 0.0], [0.0, 0.0, 0.0], [1.5, 0.0, 0.0],
                      [1.5 - 1.5 * np.cos(th), 1.5 * np.sin(th) * np.cos(p), 1.5 * np.sin(th) * np.sin(p)]]) + 20.0
        if abs(wrap(dihedral(x, 0, 1, 2, 3) - phi)) < 1e-6:
            return x
    raise AssertionError("probe geometry")


def dihedral_offset(workdir: Path, lmp: Path | None = None) -> float:
    """Degrees to add to a target so that the local LAMMPS's ``fix restrain dihedral`` holds the target: 0 where it
    follows its documentation, -180 where it holds the value + 180°. Measured on four atoms (no bonds, ``pair_style
    zero``) started at -60° and restrained to +50°; cached per executable. Raises ``HeldError`` for anything else."""
    from .. import tools
    from . import lammps as engine
    exe = Path(lmp) if lmp else tools.lammps().require()
    st = exe.stat()
    key = f"{exe}|{st.st_size}|{int(st.st_mtime)}"
    if key in _OFFSETS:
        return _OFFSETS[key]
    wd = Path(workdir)
    wd.mkdir(parents=True, exist_ok=True)
    x = _probe_geometry(-60.0)
    (wd / "data.probe").write_text(
        "MolForge restrain probe\n\n4 atoms\n1 atom types\n\n0 40 xlo xhi\n0 40 ylo yhi\n0 40 zlo zhi\n\nMasses\n\n"
        "1 12.011\n\nAtoms # atomic\n\n" + "".join(f"{k + 1} 1 {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}\n" for k, p in enumerate(x)),
        encoding="ascii", newline="\n")
    (wd / "in.probe").write_text("\n".join([
        "units real", "atom_style atomic", "atom_modify map array", "boundary f f f", "read_data data.probe", "pair_style zero 3.0",
        "pair_coeff * *", f"fix hold all restrain dihedral 1 2 3 4 500.0 500.0 {PROBE_TARGET:.1f}",
        "fix_modify hold energy yes", "thermo_style custom step pe", "min_style cg", "minimize 0.0 1.0e-10 10000 100000",
        "write_dump all custom probe.dump id x y z modify sort id format float %.10f", ""]), encoding="ascii",
        newline="\n")
    r = engine.run(wd, "in.probe", accel="cpu", threads=1)
    if r.returncode != 0 or r.errors:
        raise HeldError(f"the fix restrain probe failed in {wd}: {r.errors[:3]}")
    got = dihedral(read_dump(wd / "probe.dump", 4), 0, 1, 2, 3)
    if abs(wrap(got - PROBE_TARGET)) <= HELD_TOL_DEG:
        off = 0.0
    elif abs(wrap(got - PROBE_TARGET - 180.0)) <= HELD_TOL_DEG:
        off = -180.0
    else:
        raise HeldError(f"fix restrain dihedral held {got:.2f}° when given {PROBE_TARGET:.0f}°: neither the documented "
                        "convention nor the 180° one; held minimisations are refused with this LAMMPS")
    _OFFSETS[key] = off
    return off


def restrain_lines(holds, offset: float, k: float = 2000.0, fix_id: str = "hold") -> list[str]:
    """``fix restrain`` lines holding ``holds`` [((i, j, k, m) 0-based, degrees), ...] at their values with the local
    LAMMPS (``offset`` from ``dihedral_offset``). The restraint's energy enters the minimiser (``fix_modify``)."""
    if not holds:
        return []
    parts = " ".join(f"dihedral {a + 1} {b + 1} {c + 1} {d + 1} {k:.1f} {k:.1f} {wrap(v + offset):.4f}"
                     for (a, b, c, d), v in holds)
    return [f"fix             {fix_id} all restrain {parts}", f"fix_modify      {fix_id} energy yes"]


def held_error(x: np.ndarray, holds) -> tuple[float, int]:
    """The largest |held - target| (degrees) and its index in ``holds``."""
    errs = [abs(wrap(dihedral(x, *q) - v)) for q, v in holds]
    if not errs:
        return 0.0, -1
    k = int(np.argmax(errs))
    return float(errs[k]), k


def read_dump(path: Path, n: int) -> np.ndarray:
    """Positions of the first frame of a ``write_dump ... id x y z modify sort id`` file."""
    lines = Path(path).read_text().splitlines()
    i = next(k for k, ln in enumerate(lines) if ln.startswith("ITEM: ATOMS"))
    return np.array([[float(v) for v in ln.split()[1:4]] for ln in lines[i + 1:i + 1 + n]])


# --------------------------------------------------------------------------- stopping criteria
@dataclass
class MinStats:
    criterion: str
    fnorm: float                          # force two-norm, final (kcal/mol/Å)
    fmax: float                           # force max component, final
    iterations: int

    @property
    def converged(self) -> bool:
        return self.criterion in CONVERGED


def min_stats(log_text: str) -> list[MinStats]:
    """Every minimisation's "Minimization stats" block of a LAMMPS log, in order."""
    out = []
    for blk in log_text.split("Minimization stats:")[1:]:
        crit = re.search(r"Stopping criterion = (.+)", blk)
        fn = re.search(r"Force two-norm initial, final = \S+ (\S+)", blk)
        fm = re.search(r"Force max component initial, final = \S+ (\S+)", blk)
        it = re.search(r"Iterations, force evaluations = (\d+)", blk)
        if crit and fn and fm:
            out.append(MinStats(crit.group(1).strip(), float(fn.group(1)), float(fm.group(1)),
                                int(it.group(1)) if it else -1))
    return out


def require_minimum(log: Path | str, fmax_tol: float, what: str = "the minimisation") -> MinStats:
    """The last minimisation of ``log`` (a path or the log's text). It counts as a minimum when its largest final force
    component is at most ``fmax_tol`` kcal/mol/Å, whatever the stopping criterion says: "linesearch alpha is zero"
    near a minimum is fine, far from one it is not. Raises ``HeldError`` otherwise."""
    text = Path(log).read_text(errors="replace") if isinstance(log, Path) else str(log)
    st = min_stats(text)
    if not st:
        raise HeldError(f"{what}: the log has no minimisation statistics")
    last = st[-1]
    if last.fmax > fmax_tol:
        raise HeldError(f"{what} stopped on '{last.criterion}' with a largest force of {last.fmax:.3g} kcal/mol/Å "
                        f"(limit {fmax_tol:g}): not a minimum")
    return last
