"""Bond rest lengths fitted to a QM geometry (2026-12-05, user decision: cellulose's ring bonds; ADR-0032).

GAFF2's soft ring C–C bond (``c6-c6``, k 226.81 kcal/mol/Å²) sits 0.02–0.05 Å longer than QM in cellulose: the 1–4
forces of the ring stretch it past its r₀, and the chain comes out 2.5 % too long. A dihedral fit cannot change that.
This module fits r₀ of chosen bond types so that the force field's geometry of a molecule matches the QM geometry of
the same molecule; the force constants stay.

* **Both sides held alike.** The QM geometry is an optimisation with some dihedrals held (for cellulose: the
  crystal's glycosidic, ω and hydroxyl torsions). The MM side is minimised with the same dihedrals held at the same
  values (``engine.held``: the local LAMMPS's ``fix restrain`` convention measured, every held dihedral checked within
  1°, the minimum checked by its largest force).
* **The fit.** For each fitted type, r₀ moves by the mean QM − MM difference of its bonds (the ``select``-ed ones),
  then MM is minimised again, until no r₀ moves by more than ``TOL`` Å. Each step solves the least-squares problem of
  that type's bonds for a fixed environment; it converges because a bond follows its own r₀ more than its
  neighbours'. No other parameter changes.
* **What it reports.** Every selected bond of every heavy-atom type, QM, MM before and MM after, so the types that were
  not fitted are seen too.
"""
from __future__ import annotations

import datetime as _dt
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from ..engine import held as H
from ..model.system import Provenance, System, TypeRow, TypeTable

TOL = 5e-4                                # Å: stop when no r0 moves more than this
MAX_ITER = 15
HOLD_K = 2000.0                           # kcal/mol (fix restrain's K: E = K[1 + cos(φ - d)])
FMAX = 1e-3                               # kcal/mol/Å: the largest force a held minimum may keep


class BondFitError(RuntimeError):
    pass


@dataclass
class BondFit:
    labels: list[str]
    k: dict[str, float]
    r0_start: dict[str, float]
    r0: dict[str, float]
    rows: list[dict]                      # {label, atoms, names, qm, mm_start, mm_fit}
    iterations: int
    converged: bool
    level: str
    molecule: str
    source: str
    held: int
    charges: str
    date: str = field(default_factory=lambda: _dt.date.today().isoformat())
    notes: list[str] = field(default_factory=list)
    charge_set: dict | None = None        # charges.charge_set of the MM side, compared by the preflight

    def summary(self) -> dict[str, dict]:
        """Per bond type: n, mean and RMS of MM − QM before and after (Å), r0 before and after."""
        out = {}
        for lab in sorted({r["label"] for r in self.rows}):
            d0 = np.array([r["mm_start"] - r["qm"] for r in self.rows if r["label"] == lab])
            d1 = np.array([r["mm_fit"] - r["qm"] for r in self.rows if r["label"] == lab])
            out[lab] = {"n": len(d0), "fitted": lab in self.labels,
                        "mean_before": float(d0.mean()), "rms_before": float(np.sqrt((d0 ** 2).mean())),
                        "mean_after": float(d1.mean()), "rms_after": float(np.sqrt((d1 ** 2).mean())),
                        "r0_before": self.r0_start.get(lab), "r0_after": self.r0.get(lab)}
        return out

    def text(self) -> str:
        lines = [f"bond fit to the {self.level} geometry of {self.molecule} ({self.held} dihedrals held on both sides; "
                 f"MM charges: {self.charges}); {self.iterations} iterations, "
                 + ("converged" if self.converged else "NOT converged"),
                 f"{'type':10s}{'n':>4s}{'r0 GAFF2':>10s}{'r0 fit':>9s}{'MM-QM before':>14s}{'after':>9s}   (mean, Å)"]
        for lab, v in self.summary().items():
            r0a = f"{v['r0_after']:9.4f}" if v["fitted"] else f"{'(kept)':>9s}"
            lines.append(f"{lab:10s}{v['n']:4d}{(v['r0_before'] or 0):10.4f}{r0a}{v['mean_before']:+14.4f}"
                         f"{v['mean_after']:+9.4f}")
        return "\n".join(lines)

    def to_dict(self) -> dict:
        return asdict(self)


def from_dict(d: dict) -> BondFit:
    return BondFit(**{k: v for k, v in d.items() if k in BondFit.__dataclass_fields__})


def label_of(a: str, b: str) -> str:
    return "-".join(sorted((a, b)))


def bonds_of(s: System) -> list[tuple[int, int, str]]:
    """(i, j, label) of every bond of a typed system."""
    labels = s.types["bond"].labels()
    b = s.topology["bonds"]
    return [(int(i), int(j), labels[int(t)]) for (i, j), t in zip(b["atoms"], b["type"])]


def with_r0(s: System, r0: dict[str, float], provenance: dict[str, Provenance] | None = None) -> System:
    """A copy of ``s`` whose bond types in ``r0`` have those rest lengths (k kept)."""
    m = s.copy()
    rows = []
    for row in m.types["bond"]:
        if row.label in r0:
            k = row.params[0]
            prov = (provenance or {}).get(row.label, row.provenance)
            row = TypeRow(row.label, (k, float(r0[row.label])), row.style, row.mass, prov, row.extra)
        rows.append(row)
    m.types["bond"] = TypeTable(rows)
    return m


def held_minimum(s: System, start: np.ndarray, holds, workdir: Path, k: float = HOLD_K, fmax: float = FMAX) -> np.ndarray:
    """The force field's minimum of molecule ``s`` (no box, every pair) from ``start``, with ``holds``
    [((i, j, k, m), degrees), ...] held. Checked: every held dihedral within ``engine.held.HELD_TOL_DEG`` of its
    value, and the largest force at most ``fmax``."""
    from ..benchmark import gas_input
    from ..engine import lammps as engine
    from ..ff.lammps_params import write_params
    from ..io.lammps_data import write_data
    from ..model.system import Cell
    wd = Path(workdir)
    wd.mkdir(parents=True, exist_ok=True)
    off = H.dihedral_offset(wd / "restrain_probe")
    m = s.copy()
    shift = 50.0 - start.mean(0)
    m.atoms["position"] = start + shift
    m.cell = Cell.orthorhombic(100.0, 100.0, 100.0)
    write_data(m, wd / "data.gas", "full")
    write_params(m, wd / "ff.params")
    head = gas_input(m, 298.15, 1).split("thermo_style", 1)[0]
    (wd / "in.min").write_text(head + "\n".join([
        *H.restrain_lines(holds, off, k), "thermo_style    custom step pe", "thermo          1000",
        "min_style       cg", "minimize        0.0 1.0e-8 100000 1000000",
        "min_style       fire", "minimize        0.0 1.0e-8 100000 1000000",
        "write_dump      all custom min.dump id x y z modify sort id format float %.12f", ""]),
        encoding="utf-8", newline="\n")
    r = engine.run(wd, "in.min", accel="cpu", threads=1)
    if r.returncode != 0 or r.errors:
        raise BondFitError(f"LAMMPS minimisation failed in {wd}: {r.errors[:3]}")
    H.require_minimum(wd / "log.lammps", fmax, f"the held minimisation in {wd}")
    x = H.read_dump(wd / "min.dump", s.n_atoms) - shift
    err, i = H.held_error(x, holds)
    if err > H.HELD_TOL_DEG:
        raise BondFitError(f"held dihedral {[a + 1 for a in holds[i][0]]} ended {err:.2f}° from {holds[i][1]:.2f}° "
                           f"in {wd}")
    return x


def fit_r0(s: System, x_qm: np.ndarray, holds, labels, workdir: Path, select=None, level: str = "",
           source: str = "", charges: str = "", names=None, log=None, tol: float = TOL,
           max_iter: int = MAX_ITER, charge_set: dict | None = None) -> BondFit:
    """Fit r0 of the bond types ``labels`` of the typed, charged molecule ``s`` to its QM geometry ``x_qm`` (held as
    ``holds`` on both sides). ``select(i, j) -> bool`` picks the bonds that count (default: all); ``names[i]``
    labels atoms in the report."""
    say = log or (lambda msg: None)
    wd = Path(workdir)
    labels = [label_of(*lb.split("-")) for lb in labels]
    have = {row.label: row for row in s.types["bond"]}
    missing = [lb for lb in labels if lb not in have]
    if missing:
        raise BondFitError(f"{s.name} has no bond of type {', '.join(missing)}")
    if any(have[lb].style not in ("harmonic", "") for lb in labels):
        raise BondFitError("only harmonic bonds are fitted")
    bonds = [(i, j, lb) for i, j, lb in bonds_of(s) if (select is None or select(i, j))]
    heavy = [(i, j, lb) for i, j, lb in bonds if s.elements[i] > 1 and s.elements[j] > 1]
    for lb in labels:
        if not any(b[2] == lb for b in heavy):
            raise BondFitError(f"no selected bond of type {lb}")
    rq = np.array([np.linalg.norm(x_qm[i] - x_qm[j]) for i, j, _ in heavy])
    k = {lb: float(have[lb].params[0]) for lb in labels}
    r0_start = {row.label: float(row.params[1]) for row in s.types["bond"]
                if row.label in {b[2] for b in heavy} and len(row.params) >= 2}
    r0 = {lb: r0_start[lb] for lb in labels}
    first = None
    converged = False
    it = 0
    for it in range(1, max_iter + 1):
        x = held_minimum(with_r0(s, r0), x_qm, holds, wd / f"iter{it:02d}")
        rm = np.array([np.linalg.norm(x[i] - x[j]) for i, j, _ in heavy])
        if first is None:
            first = rm
        step = {}
        for lb in labels:
            sel = [n for n, b in enumerate(heavy) if b[2] == lb]
            step[lb] = float(np.mean(rq[sel] - rm[sel]))
        say(f"bond fit iteration {it}: " + ", ".join(f"{lb} r0 {r0[lb]:.4f} (MM-QM {-step[lb]:+.4f})" for lb in labels))
        if max(abs(v) for v in step.values()) < tol:
            converged = True
            break
        if it == max_iter:                                # report the r0 the last minimisation used
            break
        for lb in labels:
            r0[lb] += step[lb]
    nm = (lambda i: f"{s.symbols()[i]}{i + 1}") if names is None else (lambda i: str(names[i]))
    rows = [{"label": lb, "atoms": [i + 1, j + 1], "names": f"{nm(i)}-{nm(j)}", "qm": float(rq[n]),
             "mm_start": float(first[n]), "mm_fit": float(rm[n])} for n, (i, j, lb) in enumerate(heavy)]
    return BondFit(labels, k, r0_start, {lb: round(v, 4) for lb, v in r0.items()}, rows, it, converged, level,
                   s.name, source, len(holds), charges, charge_set=charge_set)


def provenance(fit: BondFit, row: TypeRow) -> Provenance:
    """The provenance of a fitted bond row: r0 from the fit, k from the row it replaces."""
    base = row.provenance.comment() if row.provenance else "GAFF2"
    return Provenance(source=f"MolForge bond fit ({fit.date}): r0 to the {fit.level} geometry of {fit.molecule}",
                      note=f"k and the starting r0 {fit.r0_start[row.label]:.4f} from {base}; {fit.source}",
                      tier="fitted", charges=fit.charge_set)


def apply(s: System, fit: BondFit | dict) -> list[str]:
    """Put the fitted r0 into ``s``'s bond types in place (k kept); the labels changed."""
    fit = from_dict(fit) if isinstance(fit, dict) else fit
    rows, done = [], []
    for row in s.types["bond"]:
        if row.label in fit.r0:
            row = TypeRow(row.label, (row.params[0], float(fit.r0[row.label])), row.style, row.mass,
                          provenance(fit, row), row.extra)
            done.append(row.label)
        rows.append(row)
    s.types["bond"] = TypeTable(rows)
    return done
