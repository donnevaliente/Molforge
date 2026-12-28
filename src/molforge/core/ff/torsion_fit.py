"""Torsion parameters fitted to a QM dihedral scan (Phase 3c, brought forward on 2026-11-18 for the
benchmark imine, whose GAFF2 torsions parmchk2 could only estimate with penalties of 160 and 551).

For one dihedral type (for example ``ca-ca-ce-n2``):

1. **Scan.** One dihedral of that type is set to each angle of the scan (a rigid rotation about its
   central bond) and the rest of the molecule is optimised by ORCA with that dihedral constrained,
   each point starting from the previous one's optimised geometry (``%geom Constraints``).
2. **MM without the term.** GAFF2 energies of the QM geometries with every dihedral of the type set
   to zero (LAMMPS, no periodic box, every pair; ``rerun`` over the scan).
3. **Fit.** The difference ΔE_QM − ΔE_MM is fitted by linear least squares with the Fourier terms
   ``K_n [1 + cos(n φ − δ_n)]`` summed over every dihedral of the type in the molecule, δ_n = 0 or 180°
   (the sign of the fitted coefficient), for the multiplicities given. Equivalent dihedrals of a
   symmetric fragment (the two ortho carbons of a phenyl) cancel the odd terms, so only the
   multiplicities that the symmetry allows are fitted.

The QM level is a MolForge choice (``LEVEL``), stated in the result: dispersion-corrected hybrid DFT
with a triple-zeta basis. No published protocol is claimed. The fitted parameters replace the
analog estimates in the molecule's type table, with provenance "fitted to an ORCA scan".

Phase 3b (user decision 2026-11-20, "3c-lite"):

* **Impropers** (``ScanSpec.kind = "improper"``): the improper's own four atoms (central atom third) are scanned
  about planarity, and the cvff term K [1 + d cos(2 phi)] is fitted (d = -1 when the fitted phase is 180 deg).
* **Several types on one bond** (Phase 3c, user decision 2026-11-25, the epoxide's ring-C–CH2 bond). One scan of a
  bond sees the sum of every dihedral type about it. ``ScanSpec.carriers`` names the types the fitted correction
  goes on (each with its own coefficients, least squares with the minimum-norm split where two carriers' columns
  coincide, which the result states); ``ScanSpec.fixed`` sets the others to stated terms before the fit (the
  epoxide's four H types: GAFF2's generic X -c3-c3-X). ``split_fit`` gives one result per type, for the type set.
* **Dihedrals GAFF2 leaves out.** A type whose only GAFF2 match is a generic term with a zero barrier (the aryl
  disulfide ``ca-ss-ss-ca`` matches only ``X -ss-ss-X``, 0 kcal/mol) has no dihedral in the topology, since a
  zero-barrier term is omitted from the energy as AMBER does. ``ensure_instances`` adds them from the bond graph
  before the scan; after the fit they carry the fitted terms. ``gaff`` keeps such dihedrals whenever the type set
  it is given (a network's) already holds a row for the label.
"""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from .. import tools
from ..model.system import System, TypeRow

LEVEL = "B3LYP D3BJ def2-TZVP def2/J RIJCOSX TightSCF"
HARTREE_KCAL = 627.509474                  # kcal/mol per hartree (CODATA 2018 hartree energy / thermochemical kcal)


class TorsionFitError(RuntimeError):
    pass


@dataclass
class ScanSpec:
    label: str                             # the dihedral type, as in the molecule's type table
    atoms: tuple[int, int, int, int]       # the dihedral that is scanned (0-based)
    angles: list[float]                    # degrees
    multiplicities: tuple[int, ...]        # Fourier terms fitted (impropers: (2,))
    kind: str = "dihedral"                 # "dihedral" or "improper"
    carriers: tuple[str, ...] = ()         # the types the fit goes on (default: label alone)
    fixed: dict = field(default_factory=dict)   # type -> [(K, n, delta)] set, not fitted
    fixed_source: str = ""                 # where the fixed terms come from (written into their provenance)


@dataclass
class FitResult:
    label: str
    level: str
    angles: list[float]
    e_qm: list[float]                      # kcal/mol, relative to the lowest point
    e_mm_without: list[float]
    e_mm_fitted: list[float]
    terms: list[tuple[float, int, float]]  # (K kcal/mol, n, delta deg)
    rmse: float                            # kcal/mol, QM vs MM with the fitted terms
    max_error: float
    notes: list[str] = field(default_factory=list)
    kind: str = "dihedral"
    group: dict = field(default_factory=dict)   # carrier type -> its fitted terms (one scan, several types)
    fixed: dict = field(default_factory=dict)   # type -> the terms set before the fit
    role: str = "fitted"                   # "fitted"; "generic" for a type given fixed terms (split_fit); "checked"
    #                                        for an analog term kept after a QM check (``terms`` = the value checked)
    source: str = ""                       # "generic": where its terms come from; "checked": what the check found
    charges: dict = field(default_factory=dict)   # the charge set of the fit (charges.charge_set): model, version
    origin: str = ""                       # where an accepted fit was read from (set when read, not stored in it)

    def barriers(self) -> dict:
        """Largest energy along the scan above its lowest point, QM and fitted MM (kcal/mol)."""
        if not self.e_qm:
            return {}
        return {"qm": float(max(self.e_qm) - min(self.e_qm)), "mm_fitted": float(max(self.e_mm_fitted) - min(self.e_mm_fitted)),
                "mm_without_term": float(max(self.e_mm_without) - min(self.e_mm_without))}


# --------------------------------------------------------------------------- geometry
def dihedral(x: np.ndarray, i: int, j: int, k: int, m: int) -> float:
    b0, b1, b2 = x[i] - x[j], x[k] - x[j], x[m] - x[k]
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1n, v), w), np.dot(v, w))))


def _side(s: System, j: int, k: int) -> list[int]:
    """Atoms reached from ``k`` without crossing the j-k bond."""
    nb = s.neighbors()
    seen, stack = {k}, [k]
    while stack:
        a = stack.pop()
        for b in nb[a]:
            if b not in seen and not (a == k and b == j):
                seen.add(b)
                stack.append(b)
    if j in seen:
        raise TorsionFitError(f"the bond {j}-{k} is in a ring: its dihedral cannot be set by a rigid rotation")
    return sorted(seen)


def set_dihedral(s: System, x: np.ndarray, atoms, target: float) -> np.ndarray:
    i, j, k, m = atoms
    moving = _side(s, j, k)
    ang = np.radians(target - dihedral(x, i, j, k, m))
    axis = (x[k] - x[j]) / np.linalg.norm(x[k] - x[j])
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    R = np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * K @ K
    out = x.copy()
    out[moving] = (x[moving] - x[k]) @ R.T + x[k]
    return out


def set_improper(s: System, x: np.ndarray, atoms, target: float) -> np.ndarray:
    """Tilt an improper's substituent out of plane until the improper angle (atoms i, j, centre, l: the GAFF/cvff
    order, centre third) is ``target``: the substituent's side of its bond to the centre is rotated about an axis
    through the centre parallel to i-j (both of the centre's other neighbours)."""
    i, j, c, l = atoms
    moving = _side(s, c, l)
    axis = (x[j] - x[i]) / np.linalg.norm(x[j] - x[i])
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])

    def rot(th: float) -> np.ndarray:
        R = np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K
        out = x.copy()
        out[moving] = (x[moving] - x[c]) @ R.T + x[c]
        return out

    def err(th: float) -> float:
        return ((dihedral(rot(th), i, j, c, l) - target) + 180.0) % 360.0 - 180.0

    grid = np.radians(np.linspace(-80.0, 80.0, 321))
    th = float(grid[np.argmin([abs(err(g)) for g in grid])])
    for _ in range(30):                                   # secant refinement
        e0, h = err(th), 1e-4
        d = (err(th + h) - e0) / h
        if abs(e0) < 1e-6 or abs(d) < 1e-12:
            break
        th -= e0 / d
    out = rot(th)
    if abs(err(th)) > 0.05:
        raise TorsionFitError(f"could not set the improper {atoms} to {target} deg")
    return out


# --------------------------------------------------------------------------- QM scan
def orca_scan(s: System, spec: ScanSpec, workdir: Path, nprocs: int = 4, level: str = LEVEL,
              timeout: float = 24 * 3600, log=None) -> tuple[list[float], list[float], list[np.ndarray]]:
    """Constrained optimisations along the scan. Returns (angles, energies in hartree, geometries).
    A point already computed (its ``.out`` ends normally) is read back, not repeated."""
    from .resp import _final_energy, _orca_env, _read_xyz
    say = log or (lambda m: None)
    orca = tools.orca().require()
    wd = Path(workdir)
    wd.mkdir(parents=True, exist_ok=True)
    syms = s.symbols()
    net = int(round(float(s.atoms["formal_charge"].sum()))) if "formal_charge" in s.atoms else 0
    x = s.positions.copy()
    i, j, k, m = spec.atoms
    angles, energies, geoms = [], [], []
    for n, a in enumerate(spec.angles):
        base = f"p{n:02d}"
        out = wd / f"{base}.out"
        if not (out.exists() and "ORCA TERMINATED NORMALLY" in out.read_text(errors="replace")):
            x = (set_improper if spec.kind == "improper" else set_dihedral)(s, x, spec.atoms, a)
            lines = [f"! {level} Opt", f"%pal nprocs {max(1, nprocs)} end",
                     "%geom Constraints", f"  {{ D {i} {j} {k} {m} {a:.4f} C }}", "end end",
                     f"* xyz {net} 1"]
            lines += [f"{sy:2s} {p[0]:16.10f} {p[1]:16.10f} {p[2]:16.10f}" for sy, p in zip(syms, x)]
            (wd / f"{base}.inp").write_text("\n".join(lines + ["*", ""]), encoding="utf-8")
            r = tools.run([orca, f"{base}.inp"], cwd=wd, env=_orca_env(orca), timeout=timeout)
            out.write_text(r.stdout, encoding="utf-8")
            if "ORCA TERMINATED NORMALLY" not in r.stdout:
                raise TorsionFitError(f"ORCA did not finish scan point {a} deg; see {out}")
        text = out.read_text(errors="replace")
        x = _read_xyz(wd / f"{base}.xyz")
        got = dihedral(x, i, j, k, m)
        if abs(((got - a) + 180) % 360 - 180) > 1.0:
            raise TorsionFitError(f"scan point {a} deg ended at {got:.2f} deg: the constraint did not hold")
        e = _final_energy(text)
        angles.append(float(a))
        energies.append(e)
        geoms.append(x.copy())
        say(f"{spec.label} scan {n + 1}/{len(spec.angles)}: {a:7.1f} deg  E = {e:.8f} Eh")
    return angles, energies, geoms


# --------------------------------------------------------------------------- MM energies
def mm_energies(s: System, geoms: list[np.ndarray], zero_labels: set[str], workdir: Path,
                kind: str = "dihedral", fixed: dict | None = None) -> np.ndarray:
    """GAFF2 potential energy (kcal/mol) of each geometry, with the dihedral (or improper) types ``zero_labels``
    switched off and the types in ``fixed`` given those terms: one LAMMPS rerun, no periodic box, every pair."""
    from ..benchmark import gas_input
    from ..engine import lammps as engine
    from ..ff.lammps_params import write_params
    from ..io.lammps_data import write_data
    from ..io.lammps_log import parse_log
    from ..model.system import Cell
    wd = Path(workdir)
    wd.mkdir(parents=True, exist_ok=True)
    m = s.copy()
    rows = []
    zero = (1, 0.0, 1, 0.0) if kind == "dihedral" else (0.0, -1, 2)
    for row in m.types[kind]:
        if row.label in zero_labels:
            row = TypeRow(row.label, zero, "fourier" if kind == "dihedral" else row.style, row.mass, row.provenance)
        elif fixed and row.label in fixed:
            terms = fixed[row.label]
            row = TypeRow(row.label, (len(terms), *[x for k, n, d in terms for x in (float(k), int(n), float(d))]),
                          "fourier", row.mass,
                          row.provenance)
        rows.append(row)
    from ..model.system import TypeTable
    m.types[kind] = TypeTable(rows)
    m.atoms["position"] = geoms[0] - geoms[0].mean(axis=0) + 50.0
    m.cell = Cell.orthorhombic(100.0, 100.0, 100.0)
    write_data(m, wd / "data.gas", "full")
    write_params(m, wd / "ff.params")
    head = gas_input(m, 298.15, 1).split("thermo_style", 1)[0]
    n = m.n_atoms
    frames = []
    for t, g in enumerate(geoms):
        g = g - g.mean(axis=0) + 50.0
        lo, hi = g.min(axis=0) - 10, g.max(axis=0) + 10
        frames += [f"ITEM: TIMESTEP\n{t}\nITEM: NUMBER OF ATOMS\n{n}\nITEM: BOX BOUNDS ss ss ss",
                   *(f"{lo[d]:.6f} {hi[d]:.6f}" for d in range(3)), "ITEM: ATOMS id x y z",
                   *(f"{a + 1} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}" for a, p in enumerate(g))]
    (wd / "scan.dump").write_text("\n".join(frames) + "\n", encoding="utf-8", newline="\n")
    # full precision: the default thermo format keeps about 6 digits, 1e-3 kcal/mol on a molecule's energy
    (wd / "in.mm").write_text(head + "thermo_style    custom step pe\nthermo_modify   norm no format float %20.12f\n"
                              "thermo          1\nrerun           scan.dump dump x y z box no\n",
                              encoding="utf-8", newline="\n")
    r = engine.run(wd, "in.mm", accel="cpu", threads=1)
    if r.returncode != 0 or r.errors:
        raise TorsionFitError(f"LAMMPS rerun failed in {wd}: {r.errors[:3]}")
    p = parse_log(wd / "log.lammps")
    blk = [b for b in p.blocks if "PotEng" in b.columns][-1]
    e = blk.column("PotEng")
    if len(e) != len(geoms):
        raise TorsionFitError(f"the rerun gave {len(e)} energies for {len(geoms)} geometries")
    return np.asarray(e, float)


# --------------------------------------------------------------------------- the fit
def instances(s: System, label: str, kind: str = "dihedral") -> list[tuple[int, int, int, int]]:
    d = s.topology[kind + "s"]
    names = [s.types[kind][int(t)].label for t in d["type"]]
    return [tuple(int(a) for a in q) for q, nm in zip(d["atoms"], names) if nm == label]


def ensure_instances(s: System, label: str) -> int:
    """Add the dihedrals of type ``label`` that the topology lacks (GAFF2 omits a generic zero-barrier term), from
    the bond graph, with a zero placeholder until the fit. Returns how many were added."""
    from ..model.system import Provenance
    if instances(s, label):
        return 0
    want = label.split("-")
    gt = [str(x) for x in s.atoms["gaff_type"]]
    nb = s.neighbors()
    quads = set()
    for j in range(s.n_atoms):
        for k in nb[j]:
            for i in nb[j]:
                for m in nb[k]:
                    if len({i, j, k, m}) < 4:
                        continue
                    q = (i, j, k, m)
                    if [gt[a] for a in q] in (want, want[::-1]):
                        quads.add(min(q, q[::-1]))
    if not quads:
        return 0
    prov = Provenance(source="placeholder: GAFF2 matches only a generic zero-barrier term", tier="fitted",
                      note="added for a torsion fit (molforge.core.ff.torsion_fit.ensure_instances)")
    k = s.types["dihedral"].get_or_add(TypeRow(label, (1, 0.0, 1, 0.0), "fourier", provenance=prov))
    d = s.topology["dihedrals"]
    d["atoms"] = np.vstack([d["atoms"], np.array(sorted(quads), d["atoms"].dtype).reshape(-1, 4)])
    d["type"] = np.concatenate([d["type"], np.full(len(quads), k, d["type"].dtype)])
    return len(quads)


def fit_terms(phis: np.ndarray, target: np.ndarray, multiplicities) -> tuple[list[tuple[float, int, float]], np.ndarray]:
    """``phis``: (points, instances) in degrees; ``target``: kcal/mol. Least squares for c + Σ a_n Σ cos(n φ)."""
    cols = [np.ones(len(target))] + [np.cos(np.radians(n * phis)).sum(axis=1) for n in multiplicities]
    A = np.column_stack(cols)
    coef, *_ = np.linalg.lstsq(A, target, rcond=None)
    terms = [(float(abs(a)), int(n), 0.0 if a >= 0 else 180.0) for a, n in zip(coef[1:], multiplicities)]
    return terms, A @ coef


def fit_torsion(s: System, spec: ScanSpec, workdir: Path, nprocs: int = 4, log=None, level: str = LEVEL) -> FitResult:
    wd = Path(workdir)
    if spec.kind == "dihedral":
        for lab in spec.carriers or (spec.label,):
            ensure_instances(s, lab)
    angles, e_qm, geoms = orca_scan(s, spec, wd / "qm", nprocs, level, log=log)
    return fit_scan(s, spec, angles, e_qm, geoms, wd, level)


def fit_scan(s: System, spec: ScanSpec, angles, e_hartree, geoms, workdir: Path, level: str = LEVEL,
             rcond: float = 1e-8) -> FitResult:
    """The fit of a finished scan (energies in hartree, geometries in Å): the same whether the scan ran here
    (``orca_scan``) or in a cluster bundle (``fitbundle``). ``rcond``: singular values below this fraction of the
    largest are treated as zero. Types fitted together whose columns nearly coincide (in a relaxed scan they are
    not exactly the same) need a larger one, or the split comes out as large terms that cancel."""
    wd = Path(workdir)
    carriers = tuple(spec.carriers or (spec.label,))
    if spec.kind == "dihedral":
        for lab in carriers:
            ensure_instances(s, lab)
    e_qm = (np.array(e_hartree, float) - min(e_hartree)) * HARTREE_KCAL
    e0 = mm_energies(s, geoms, set(carriers), wd / "mm", spec.kind, spec.fixed or None)
    e0 = e0 - e0.min()
    if spec.kind == "improper" and tuple(spec.multiplicities) != (2,):
        raise TorsionFitError("an improper (cvff, as GAFF writes them) is fitted with n = 2 only")
    phis = {}
    for lab in carriers:
        inst = instances(s, lab, spec.kind)
        if not inst:
            raise TorsionFitError(f"the molecule has no {spec.kind} of type {lab}")
        phis[lab] = np.array([[dihedral(g, *q) for q in inst] for g in geoms])
    target = e_qm - e0
    cols = [np.ones(len(target))]
    for lab in carriers:
        cols += [np.cos(np.radians(n * phis[lab])).sum(axis=1) for n in spec.multiplicities]
    A = np.column_stack(cols)
    sv = np.linalg.svd(A, compute_uv=False)
    tol = rcond * sv.max()
    coef = np.linalg.lstsq(A, target, rcond=rcond)[0]    # minimum-norm where columns coincide
    rank = int(np.linalg.matrix_rank(A, tol=tol))
    group, k = {}, 1
    for lab in carriers:
        group[lab] = [(float(abs(a)), int(n), 0.0 if a >= 0 else 180.0)
                      for a, n in zip(coef[k:k + len(spec.multiplicities)], spec.multiplicities)]
        k += len(spec.multiplicities)
    fitted = e0 + A @ coef
    fitted = fitted - fitted[np.argmin(e_qm)]
    err = fitted - e_qm
    notes = [f"{len(phis[lab][0])} {spec.kind}s of type {lab}" for lab in carriers]
    notes.append(f"scanned {spec.atoms} ({spec.label})")
    if len(carriers) > 1:
        notes.append(f"{len(carriers)} types fitted together on one scan; {A.shape[1] - rank} of the "
                     f"{A.shape[1]} columns are linearly dependent (their split is the minimum-norm one)"
                     if rank < A.shape[1] else f"{len(carriers)} types fitted together on one scan, columns independent")
    if spec.fixed:
        notes.append("set before the fit: " + "; ".join(f"{lab} {terms}" for lab, terms in spec.fixed.items())
                     + (f" ({spec.fixed_source})" if spec.fixed_source else ""))
    res = FitResult(carriers[0], level, [float(a) for a in angles], e_qm.tolist(), e0.tolist(), fitted.tolist(),
                    group[carriers[0]], float(np.sqrt(np.mean(err ** 2))), float(np.abs(err).max()), notes,
                    spec.kind, group if len(carriers) > 1 else {},
                    {lab: [tuple(x) for x in terms] for lab, terms in (spec.fixed or {}).items()},
                    source=spec.fixed_source)
    (wd / f"fit_{carriers[0]}.json").write_text(json.dumps(asdict(res), indent=1), encoding="utf-8")
    return res


def split_fit(res: FitResult) -> list[FitResult]:
    """One result per type: each carrier with its own terms, each fixed type with its stated terms (role
    "generic"). A single-type fit is returned as it is."""
    if not res.group and not res.fixed:
        return [res]
    from dataclasses import replace
    group = res.group or {res.label: res.terms}
    out = []
    for lab, terms in group.items():
        others = [x for x in group if x != lab]
        out.append(replace(res, label=lab, terms=[tuple(x) for x in terms], group={}, fixed={},
                           notes=[*res.notes] + ([f"fitted together with {', '.join(others)}"] if others else [])))
    for lab, terms in res.fixed.items():
        out.append(replace(res, label=lab, terms=[tuple(x) for x in terms], group={}, fixed={}, role="generic",
                           notes=[*res.notes, f"set, not fitted: {res.source or 'stated terms'}"]))
    return out


def fitted_row(res: FitResult, style: str | None = None) -> TypeRow:
    """The type row a fit gives: LAMMPS ``fourier`` (m, K, n, d ...) for a dihedral, ``cvff`` (K, d, n) for an
    improper, with the fit's provenance."""
    from ..model.system import Provenance
    from .charges import charge_set_label
    cs = f"; fitted with charges {charge_set_label(res.charges)}" if res.charges else ""
    if res.role == "checked":
        raise TorsionFitError(f"{res.label} is a checked term: it keeps the existing row (row_for)")
    if res.role == "generic":
        prov = Provenance(source=(res.source or "a generic GAFF2 term") + (f" (via {res.origin})" if res.origin else ""),
                          note=f"GENERIC term set with a torsion fit on the same bond ({res.level} relaxed scan, "
                               f"{len(res.angles)} points, RMSE {res.rmse:.2f} kcal/mol{cs}); replaces the parmchk2 "
                               "term", tier="generic", charges=dict(res.charges) or None)
    else:
        prov = Provenance(source=f"MolForge torsion fit ({res.origin or 'molforge.core.ff.torsion_fit'})",
                          note=f"FITTED to an ORCA {res.level} relaxed scan ({len(res.angles)} points), RMSE "
                               f"{res.rmse:.2f} kcal/mol, max error {res.max_error:.2f}{cs}; replaces the GAFF2/parmchk2 "
                               "term", tier="fitted", charges=dict(res.charges) or None)
    if res.kind == "improper":
        (k, n, delta), = res.terms
        return TypeRow(res.label, (k, -1 if abs(delta - 180.0) < 1e-6 else 1, int(n)), style or "cvff", provenance=prov)
    params = (len(res.terms), *[v for k, n, d in res.terms for v in (k, n, d)])
    return TypeRow(res.label, params, style or "fourier", provenance=prov)


CHECK_TOL = 1e-6       # a checked term applies only where the row still has the value that was checked


def row_for(res: FitResult, row: TypeRow) -> TypeRow:
    """The row a fit gives in place of ``row``. A checked term keeps ``row``'s parameters (when they are the ones
    checked) and gets the check in its provenance, tier "checked"."""
    if res.role != "checked":
        return fitted_row(res, row.style)
    from dataclasses import replace
    checked = [v for t in res.terms for v in (t if isinstance(t, (list, tuple)) else (t,))]
    if len(checked) != len(row.params) or any(abs(float(a) - float(b)) > CHECK_TOL
                                              for a, b in zip(checked, row.params)):
        return row                                        # a different value from the one checked: left as it is
    pv = row.provenance
    note = f"CHECKED: {res.source}; analog value kept" + (f" | {pv.note}" if pv and pv.note else "")
    return replace(row, provenance=replace(pv, note=note, tier="checked", charges=dict(res.charges) or None)
                   if pv else None)


def fit_from_dict(d: dict) -> FitResult:
    """A fit as written to structures/fits/*.json. Fields that are derived when written (``barriers``) are
    ignored: the result recomputes them."""
    from dataclasses import fields
    known = {f.name for f in fields(FitResult)}
    d = {k: v for k, v in d.items() if k in known}
    d["terms"] = [tuple(x) for x in d["terms"]]
    for key in ("group", "fixed"):
        if key in d:
            d[key] = {lab: [tuple(x) for x in terms] for lab, terms in d[key].items()}
    return FitResult(**d)


def apply_fit(s: System, res: FitResult) -> None:
    """Replace the type's parameters by the fitted terms (adding the dihedrals GAFF2 left out first)."""
    from ..model.system import TypeTable
    kind = res.kind
    if kind == "dihedral":
        ensure_instances(s, res.label)
    rows = []
    hit = False
    for row in s.types[kind]:
        if row.label == res.label:
            hit = True
            row = row_for(res, row)
        rows.append(row)
    if not hit:
        raise TorsionFitError(f"no {kind} type {res.label} to replace")
    s.types[kind] = TypeTable(rows)
    fits = s.meta.setdefault("torsion_fits", {})
    fits[res.label] = asdict(res)


BUILTIN_FITS = Path(__file__).resolve().parent / "fits" / "gaff2"


def accepted_fits(folder: str | Path | None, origin: str = "structures/fits") -> list[FitResult]:
    """The fits accepted into a project (``structures/fits/*.json``, ``fitbundle.accept``); none when there is no
    such folder. A file that does not read as a fit is skipped: it is not a term MolForge accepted."""
    if folder is None or not Path(folder).is_dir():
        return []
    out = []
    for p in sorted(Path(folder).glob("*.json")):
        try:
            f = fit_from_dict(json.loads(p.read_text(encoding="utf-8")))
        except (ValueError, KeyError, TypeError):
            continue
        f.origin = f"{origin}/{p.name}"
        out.append(f)
    return out


def builtin_fits() -> list[FitResult]:
    """The GAFF2 terms MolForge carries (user decision 2026-12-02): the QM fits the user accepted, each with its
    level, RMSE, charge set and model compound (``core/ff/fits/gaff2/README.md``)."""
    return accepted_fits(BUILTIN_FITS, "MolForge built-in fit core/ff/fits/gaff2")


def fits_for(project=None, version: str = "gaff2") -> list[FitResult]:
    """The fits a GAFF2 typing uses: MolForge's built-in fits, with the project's own (``structures/fits/``) in
    place of a built-in one of the same term. Every fit was made against GAFF2, so GAFF (1) gets none."""
    if version != "gaff2":
        return []
    own = accepted_fits(project.path("structures", "fits")) if project is not None else []
    mine = {(f.kind, f.label) for f in own}
    return [f for f in builtin_fits() if (f.kind, f.label) not in mine] + own


def apply_accepted_fits(s: System, typing, fits: list[FitResult]) -> list[str]:
    """Put a project's accepted fits into a molecule just typed with GAFF/GAFF2 (``typing``: its TypingResult), as
    network recipes do (``react/recipes.prepare``). Each fit whose type the molecule has replaces that term; the
    analog issue of that term becomes a note naming the fit. A checked term counts only where the row still has the
    value that was checked. Returns the terms replaced, as "kind label".

    2026-12-02: the Force Field view never read the fits, so DGEBA was refused for the eight epoxide terms that the
    project's fits (Phase 3c, accepted 2026-11-25) cover."""
    from .gaff import Issue
    done: dict[str, str] = {}
    for f in fits:
        if f.kind == "dihedral" and f.role != "checked":
            ensure_instances(s, f.label)
        if not instances(s, f.label, f.kind):
            continue
        apply_fit(s, f)
        row = next((r for r in s.types[f.kind] if r.label == f.label), None)
        if f.role == "checked":
            if row is None or not row.provenance or row.provenance.tier != "checked":
                continue
            what = f"checked against QM ({f.source}); analog value kept"
        else:
            what = (f"{f.role} with a QM scan, {f.level} (RMSE {f.rmse:.2f} kcal/mol)" if f.role == "fitted"
                    else f"{f.role}: {f.source}" if f.source else f.role)
        done[f"{f.kind} {f.label}"] = f"{f.origin or 'accepted fit'}: {what}"
    if not done:
        return []
    names = set(done) | {f"{k.split(' ', 1)[0]} {'-'.join(k.split(' ', 1)[1].split('-')[::-1])}" for k in done}

    def key(msg: str) -> str | None:
        head = msg.split(":", 1)[0]
        return head if head in names else None

    issues = []
    for i in typing.issues:
        k = key(i.message) if i.severity in ("error", "warning") else None
        if k is None:
            issues.append(i)
            continue
        own = k if k in done else f"{k.split(' ', 1)[0]} {'-'.join(k.split(' ', 1)[1].split('-')[::-1])}"
        issues.append(Issue("info", f"{k}: {done[own]}", i.where))
    typing.issues = issues
    typing.analog_terms = [t for t in typing.analog_terms if t not in names]
    typing.refit_terms = [t for t in typing.refit_terms if t not in names]
    return list(done)
