"""Ring terms against a QM Hessian (Phase 3c, user decision 2026-11-25): dihedrals inside a ring cannot be scanned, so
their analog values are kept if the model compound's ring geometry and ring normal modes agree with QM.

Both sides go through the same analysis, each at its own minimum:
* **QM:** the ORCA ``.hess`` file of an optimisation with frequencies (Cartesian Hessian, geometry, masses).
* **MM:** GAFF2 minimised by LAMMPS (no box, every pair), then a Hessian from central differences of the forces
  (``STEP`` Å).

Each Hessian is mass-weighted with translations and rotations projected out, then diagonalised. A **ring mode** is a
normal mode with at least ``RING_FRACTION`` of its mass-weighted amplitude on the ring atoms. Each QM ring mode is
matched to the MM mode it overlaps most, after the MM geometry is aligned to the QM one (Kabsch). The MM side is
computed twice: with the ring dihedrals as they are (the analog values) and with them set to zero, to show what the
terms do.

Tolerances (MolForge's choice, stated in every report):
* ring bonds within ``BOND_TOL`` Å of QM;
* ring angles within ``ANGLE_TOL`` degrees;
* each matched ring mode within ``FREQ_TOL`` of QM's frequency (harmonic against harmonic, unscaled).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..model.system import System, TypeRow, TypeTable

BOHR = 0.529177210903                     # Å (CODATA 2018)
HARTREE_KCAL = 627.509474
STEP = 0.005                              # Å, finite-difference displacement
RING_FRACTION = 0.5
BOND_TOL, ANGLE_TOL, FREQ_TOL = 0.03, 3.0, 0.10
MIN_FMAX = 1e-3                           # kcal/mol/Å: the largest force left at the MM minimum (engine.held)
_KCAL_A2_AMU_TO_CM1 = None                # filled on first use


def _to_cm1(eig: np.ndarray) -> np.ndarray:
    """Eigenvalues of the mass-weighted Hessian (kcal/mol/Å²/amu) to wavenumbers (cm⁻¹); negative → negative."""
    na, kcal, amu, c = 6.02214076e23, 4184.0, 1.66053906660e-27, 2.99792458e10
    k = eig * kcal / na / 1e-20 / amu                       # s^-2
    return np.sign(k) * np.sqrt(np.abs(k)) / (2 * np.pi * c)


def _blocks(lines: list[str], i: int) -> tuple[np.ndarray, int]:
    """An ORCA .hess matrix block (first line "rows cols", then column blocks with a header row)."""
    head = [int(x) for x in lines[i].split()[:2]]           # ORCA writes one size for its square $hessian
    nr, nc = (head[0], head[0]) if len(head) == 1 else head
    m = np.zeros((nr, nc))
    i += 1
    col = 0
    while col < nc:
        cols = [int(x) for x in lines[i].split()]
        i += 1
        for r in range(nr):
            vals = lines[i + r].split()[1:]
            for c, v in zip(cols, vals):
                m[r, c] = float(v)
        i += nr
        col = cols[-1] + 1
    return m, i


def read_hess(path: Path) -> dict:
    """Cartesian Hessian (kcal/mol/Å²), geometry (Å), masses (amu) and symbols from an ORCA ``.hess`` file."""
    lines = Path(path).read_text(errors="replace").splitlines()
    out = {}
    for k, ln in enumerate(lines):
        s = ln.strip()
        if s == "$hessian":
            h, _ = _blocks(lines, k + 1)
            out["hessian"] = h * HARTREE_KCAL / BOHR ** 2
        elif s == "$atoms":
            n = int(lines[k + 1].split()[0])
            rows = [lines[k + 2 + a].split() for a in range(n)]
            out["symbols"] = [r[0] for r in rows]
            out["masses"] = np.array([float(r[1]) for r in rows])
            out["xyz"] = np.array([[float(v) for v in r[2:5]] for r in rows]) * BOHR
    if "hessian" not in out:
        raise ValueError(f"{path} has no $hessian block")
    return out


def modes(hess: np.ndarray, masses: np.ndarray, xyz: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Wavenumbers (cm⁻¹, ascending) and mass-weighted normal modes (columns) of the vibrations only."""
    n = len(masses)
    m3 = np.repeat(masses, 3)
    hw = hess / np.sqrt(np.outer(m3, m3))
    hw = 0.5 * (hw + hw.T)
    # translations and rotations, mass-weighted, orthonormalised and projected out
    com = (masses[:, None] * xyz).sum(0) / masses.sum()
    r = xyz - com
    vecs = []
    for d in range(3):
        v = np.zeros((n, 3))
        v[:, d] = 1.0
        vecs.append((v * np.sqrt(masses)[:, None]).ravel())
    for d in range(3):
        axis = np.zeros(3)
        axis[d] = 1.0
        v = np.cross(axis, r)
        vecs.append((v * np.sqrt(masses)[:, None]).ravel())
    q, _ = np.linalg.qr(np.array(vecs).T)
    keep = [k for k in range(q.shape[1]) if np.linalg.norm(q[:, k]) > 1e-8]
    q = q[:, keep]
    P = np.eye(3 * n) - q @ q.T
    w, v = np.linalg.eigh(P @ hw @ P)
    order = np.argsort(w)
    w, v = w[order], v[:, order]
    vib = np.argsort(np.abs(w))[q.shape[1]:]                  # drop the near-zero external modes
    vib = np.sort(vib)
    return _to_cm1(w[vib]), v[:, vib]


def _kabsch(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Rotation R minimising |(a - ā) R - (b - b̄)|."""
    pa, pb = a - a.mean(0), b - b.mean(0)
    u, _, vt = np.linalg.svd(pa.T @ pb)
    d = np.sign(np.linalg.det(u @ vt))
    return u @ np.diag([1, 1, d]) @ vt


def _ring_fraction(vec: np.ndarray, ring: list[int]) -> float:
    a = vec.reshape(-1, 3)
    return float((a[ring] ** 2).sum() / (a ** 2).sum())


@dataclass
class HessianCheck:
    ring_atoms: list[int]
    geometry: list[dict]                  # {what, qm, mm, diff, ok}
    modes: list[dict]                     # {qm, mm, mm_zero, ring_fraction, overlap, diff, ok}
    labels: list[str]
    passed: bool
    tolerances: dict = field(default_factory=lambda: {"bond_A": BOND_TOL, "angle_deg": ANGLE_TOL, "freq": FREQ_TOL})
    notes: list[str] = field(default_factory=list)


# --------------------------------------------------------------------------- MM side
def _mm_setup(s: System, workdir: Path, zero_labels: set[str]):
    from ..benchmark import gas_input
    from ..ff.lammps_params import write_params
    from ..io.lammps_data import write_data
    from ..model.system import Cell
    wd = Path(workdir)
    wd.mkdir(parents=True, exist_ok=True)
    m = s.copy()
    rows = []
    for row in m.types["dihedral"]:
        if row.label in zero_labels:
            row = TypeRow(row.label, (1, 0.0, 1, 0.0), "fourier", row.mass, row.provenance)
        rows.append(row)
    m.types["dihedral"] = TypeTable(rows)
    m.atoms["position"] = s.positions - s.positions.mean(0) + 50.0
    m.cell = Cell.orthorhombic(100.0, 100.0, 100.0)
    write_data(m, wd / "data.gas", "full")
    write_params(m, wd / "ff.params")
    return m, gas_input(m, 298.15, 1).split("thermo_style", 1)[0]


def mm_minimum(s: System, workdir: Path, zero_labels: set[str] = frozenset()) -> np.ndarray:
    """GAFF2 minimum of ``s`` (Å, in ``s``'s frame)."""
    from ..engine import lammps as engine
    wd = Path(workdir)
    m, head = _mm_setup(s, wd, set(zero_labels))
    (wd / "in.min").write_text(head + "thermo_style    custom step pe\nmin_style       cg\n"
                               "minimize        0.0 1.0e-10 100000 1000000\nmin_style       fire\n"
                               "minimize        0.0 1.0e-10 100000 1000000\n"
                               "write_dump      all custom min.dump id x y z modify sort id format float %.12f\n",
                               encoding="utf-8", newline="\n")
    r = engine.run(wd, "in.min", accel="cpu", threads=1)
    if r.returncode != 0 or r.errors:
        raise RuntimeError(f"LAMMPS minimisation failed in {wd}: {r.errors[:3]}")
    # a Hessian away from the minimum is not a ring check
    from ..engine.held import require_minimum
    require_minimum(wd / "log.lammps", MIN_FMAX, f"the MM minimisation in {wd}")
    lines = (wd / "min.dump").read_text().splitlines()
    i = next(k for k, ln in enumerate(lines) if ln.startswith("ITEM: ATOMS"))
    x = np.array([[float(v) for v in ln.split()[1:4]] for ln in lines[i + 1:i + 1 + s.n_atoms]])
    return x - 50.0 + s.positions.mean(0)


def mm_hessian(s: System, x0: np.ndarray, workdir: Path, zero_labels: set[str] = frozenset()) -> np.ndarray:
    """Central-difference Hessian (kcal/mol/Å²) of GAFF2 at ``x0``, from one LAMMPS rerun of 6N geometries."""
    from ..engine import lammps as engine
    wd = Path(workdir)
    m, head = _mm_setup(s, wd, set(zero_labels))
    n = s.n_atoms
    frames, geoms = [], []
    for a in range(n):
        for d in range(3):
            for sgn in (+1, -1):
                g = x0.copy()
                g[a, d] += sgn * STEP
                geoms.append(g)
    for t, g in enumerate(geoms):
        g = g - x0.mean(0) + 50.0
        frames += [f"ITEM: TIMESTEP\n{t}\nITEM: NUMBER OF ATOMS\n{n}\nITEM: BOX BOUNDS ss ss ss",
                   "0 100\n0 100\n0 100", "ITEM: ATOMS id x y z",
                   *(f"{k + 1} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}" for k, p in enumerate(g))]
    (wd / "disp.dump").write_text("\n".join(frames) + "\n", encoding="utf-8", newline="\n")
    (wd / "in.hess").write_text(head + "thermo_style    custom step pe\nthermo          1\n"
                                "dump            f all custom 1 forces.dump id fx fy fz\n"
                                "dump_modify     f sort id format float %.12f\n"
                                "rerun           disp.dump dump x y z box no\n", encoding="utf-8", newline="\n")
    r = engine.run(wd, "in.hess", accel="cpu", threads=1)
    if r.returncode != 0 or r.errors:
        raise RuntimeError(f"LAMMPS force rerun failed in {wd}: {r.errors[:3]}")
    text = (wd / "forces.dump").read_text().split("ITEM: TIMESTEP")[1:]
    forces = []
    for blk in text:
        ls = blk.splitlines()
        i = next(k for k, ln in enumerate(ls) if ln.startswith("ITEM: ATOMS"))
        forces.append(np.array([[float(v) for v in ln.split()[1:4]] for ln in ls[i + 1:i + 1 + n]]).ravel())
    if len(forces) != len(geoms):
        raise RuntimeError(f"the rerun gave {len(forces)} force frames for {len(geoms)} geometries")
    H = np.zeros((3 * n, 3 * n))
    for k in range(3 * n):
        H[k] = -(forces[2 * k] - forces[2 * k + 1]) / (2 * STEP)
    return 0.5 * (H + H.T)


# --------------------------------------------------------------------------- the check
def _ring_atoms(s: System, labels: list[str]) -> list[int]:
    from .torsion_fit import instances
    atoms = set()
    for lb in labels:
        for q in instances(s, lb) + instances(s, "-".join(reversed(lb.split("-")))):
            atoms |= set(q[1:3])
    # the whole ring that contains those central bonds
    from ..build.rdkit_bridge import rdkit_from_system
    mol = rdkit_from_system(s)
    for ring in mol.GetRingInfo().AtomRings():
        if atoms & set(ring):
            atoms |= set(ring)
    return sorted(atoms)


def _ring_geometry(x: np.ndarray, ring: list[int], s: System) -> dict[str, float]:
    nb = s.neighbors()
    out = {}
    rs = set(ring)
    sym = s.symbols()
    for i in ring:
        for j in nb[i]:
            if j in rs and i < j:
                out[f"bond {sym[i]}{i + 1}-{sym[j]}{j + 1}"] = float(np.linalg.norm(x[i] - x[j]))
    for j in ring:
        ns = [k for k in nb[j] if k in rs]
        for a in range(len(ns)):
            for b in range(a + 1, len(ns)):
                i, k = ns[a], ns[b]
                v1, v2 = x[i] - x[j], x[k] - x[j]
                ang = np.degrees(np.arccos(np.clip(np.dot(v1, v2) / np.linalg.norm(v1) / np.linalg.norm(v2), -1, 1)))
                out[f"angle {sym[i]}{i + 1}-{sym[j]}{j + 1}-{sym[k]}{k + 1}"] = float(ang)
    return out


def check(s: System, hess_file: Path, labels: list[str], workdir: Path) -> HessianCheck:
    """The model compound ``s`` (typed and charged, as fitted) against the QM ``.hess`` of its optimisation."""
    qm = read_hess(hess_file)
    if qm["symbols"] and [x.upper() for x in qm["symbols"]] != [x.upper() for x in s.symbols()]:
        raise ValueError("the QM Hessian's atoms are not the model compound's (order or elements differ)")
    ring = _ring_atoms(s, labels)
    wd = Path(workdir)
    # MM at its own minimum, starting from the QM minimum, with the analog terms and with them zeroed
    sq = s.copy()
    sq.atoms["position"] = qm["xyz"]
    res = {}
    for tag, zero in (("mm", set()), ("mm_zero", set(labels))):
        x = mm_minimum(sq, wd / tag, zero)
        H = mm_hessian(sq, x, wd / tag, zero)
        R = _kabsch(x, qm["xyz"])
        f, v = modes(H, qm["masses"], x)
        # rotate MM mode vectors into the QM frame (mass weighting is per atom, unchanged by rotation)
        v = np.array([(v[:, k].reshape(-1, 3) @ R).ravel() for k in range(v.shape[1])]).T
        res[tag] = (x, f, v)
    fq, vq = modes(qm["hessian"], qm["masses"], qm["xyz"])
    geo = []
    gq = _ring_geometry(qm["xyz"], ring, s)
    gm = _ring_geometry(res["mm"][0], ring, s)
    for key, val in gq.items():
        d = gm[key] - val
        tol = BOND_TOL if key.startswith("bond") else ANGLE_TOL
        geo.append({"what": key, "qm": round(val, 4), "mm": round(gm[key], 4), "diff": round(d, 4),
                    "ok": abs(d) <= tol})
    md = []
    for k in range(vq.shape[1]):
        frac = _ring_fraction(vq[:, k], ring)
        if frac < RING_FRACTION or fq[k] <= 0:
            continue
        row = {"qm": round(float(fq[k]), 1), "ring_fraction": round(frac, 3)}
        for tag in ("mm", "mm_zero"):
            _, f, v = res[tag]
            ov = np.abs(vq[:, k] @ v)
            j = int(np.argmax(ov))
            row[tag] = round(float(f[j]), 1)
            row[f"overlap_{tag}"] = round(float(ov[j]), 3)
        row["diff"] = round((row["mm"] - row["qm"]) / row["qm"], 4)
        # how much the checked terms themselves move this mode (analog values against zero), relative to QM
        row["terms_effect"] = round((row["mm"] - row["mm_zero"]) / row["qm"], 4)
        row["ok"] = abs(row["diff"]) <= FREQ_TOL
        md.append(row)
    passed = all(g["ok"] for g in geo) and all(m["ok"] for m in md) and bool(md)
    off = [m for m in md if not m["ok"]]
    # a mode outside the tolerance that the checked terms hardly move is the ring's bonds and angles, not these terms:
    # fitting the terms to the Hessian would not bring it to QM
    not_terms = [m for m in off if abs(m["terms_effect"]) < 0.25 * abs(m["diff"])]
    notes = [f"ring atoms {[a + 1 for a in ring]}; {len(md)} ring modes (>= {RING_FRACTION:.0%} of the amplitude)",
             "MM is GAFF2 + the model compound's RESP charges at its own minimum; 'mm_zero' sets "
             f"{', '.join(labels)} to zero"]
    if not_terms:
        notes.append("outside the tolerance but hardly moved by the checked terms (terms_effect under a quarter of the "
                     "difference): " + ", ".join(f"QM {m['qm']:.0f} / MM {m['mm']:.0f} cm-1 (terms "
                                                 f"{m['terms_effect']:+.1%})" for m in not_terms)
                     + ". That difference comes from the ring's bond and angle terms; refitting these dihedrals to the "
                       "Hessian would not remove it")
    return HessianCheck(ring, geo, md, list(labels), passed, notes=notes)
