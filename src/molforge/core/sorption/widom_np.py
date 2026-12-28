"""Widom test-particle insertion computed by MolForge itself (ADR-0047, user 2026-12-22).

LAMMPS's ``fix widom`` rebuilds its neighbour list for every insertion: about 34 ms per insertion of a rigid gas
into a 5,200-atom polymer on the cluster, 128 ms on a desktop even without k-space. A few thousand insertions per
frame are then all a run can afford, too few for a dense polymer, where a gas's solubility comes from rare cavities
(pilot 3, 2026-12-22: each gas's S came from one or two of its 21 frames). Here the insertion energies are summed
directly on the stored frames, with the same force field the Widom inputs give LAMMPS:

- **Lennard-Jones** within the pair cutoff, mixed as the inputs say (``mix arithmetic`` or ``geometric``), plus the
  change of the long-range tail correction when ``pair_modify tail yes`` (a constant per frame).
- **Coulomb by Ewald:** real space ``q_a q_j erfc(α r)/r`` within the cutoff and the reciprocal-space cross term
  ``(4π C/V) Σ_k exp(−k²/4α²)/k² · Re[S_host(k)* S_mol(k)]`` over the half-space of k, with the host's structure
  factor computed once per frame. The inserted molecule's interaction with its own periodic images is left out
  (LAMMPS's ``full_energy`` difference includes it; for a neutral molecule in a 37 Å box it is far below kT).
- **Overlap screening:** an insertion whose closest host contact alone costs more than ``SCREEN_KT`` kT is given
  weight 0 without the full sum (exp(−100) is 4e-44); the number screened is reported.

Positions are uniform in the box and orientations uniform on SO(3) (random unit quaternions), about the molecule's
centre of geometry, as ``fix widom`` does. Each frame's mean Boltzmann factor and μ_ex are written in the same
``samples`` table the LAMMPS route writes, so ``polymer_gas.solubility`` reads either.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.special import erfc

QQR2E = 332.06371            # LAMMPS real units: kcal Å / (mol e²)
KB_KCAL = 0.0019872036
SCREEN_KT = 100.0
EWALD_ACCURACY = 1e-5


class WidomNPError(ValueError):
    pass


@dataclass
class ForceField:
    eps: dict[int, float]
    sig: dict[int, float]
    rc: float
    mixing: str
    tail: bool
    coulomb: bool


@dataclass
class Molecule:
    xyz: np.ndarray          # centred on the centre of geometry
    types: np.ndarray
    q: np.ndarray


def read_widom_input(path: Path) -> tuple[ForceField, str]:
    """The force field and the molecule file of one of MolForge's LAMMPS Widom inputs (``in.widom_<gas>[_k]``)."""
    eps, sig, rc, mixing, tail, coul, mol = {}, {}, None, "geometric", False, False, None
    for raw in Path(path).read_text(encoding="utf-8").splitlines():
        line = raw.split("#", 1)[0].split()
        if not line:
            continue
        if line[0] == "pair_style":
            nums = [float(x) for x in line[2:] if re.fullmatch(r"[\d.eE+-]+", x)]
            if not nums:
                raise WidomNPError(f"{path}: no cutoff in '{raw.strip()}'")
            rc = nums[-1] if "dsf" not in line[1] else nums[1]
            coul = "coul" in line[1]
            if "lj/cut" not in line[1]:
                raise WidomNPError(f"{path}: pair style {line[1]} is not supported (lj/cut with or without coul)")
            if len({x for x in nums[(1 if 'dsf' in line[1] else 0):]}) > 1:
                raise WidomNPError(f"{path}: separate LJ and Coulomb cutoffs are not supported")
        elif line[0] == "pair_modify":
            if "mix" in line:
                mixing = line[line.index("mix") + 1]
            if "tail" in line:
                tail = line[line.index("tail") + 1] == "yes"
            if "shift" in line and line[line.index("shift") + 1] == "yes":
                raise WidomNPError(f"{path}: shifted LJ is not supported")
        elif line[0] == "pair_coeff":
            i, j = line[1], line[2]
            if i != j or "*" in (i, j):
                raise WidomNPError(f"{path}: only like-type pair_coeff lines are supported ('{raw.strip()}')")
            eps[int(i)], sig[int(i)] = float(line[3]), float(line[4])
        elif line[0] == "molecule":
            mol = line[2]
    if rc is None or mol is None or not eps:
        raise WidomNPError(f"{path}: not a Widom input (pair_style, pair_coeff and molecule lines needed)")
    if mixing not in ("arithmetic", "geometric"):
        raise WidomNPError(f"{path}: mixing rule {mixing} is not supported")
    return ForceField(eps, sig, rc, mixing, tail, coul), mol


def _section(text: str, name: str) -> list[list[str]]:
    m = re.search(rf"^\s*{name}\s*(#.*)?$", text, re.M)
    if not m:
        return []
    rows = []
    for raw in text[m.end():].splitlines():
        s = raw.split("#", 1)[0].split()
        if not s:
            if rows:
                break
            continue
        if not re.fullmatch(r"[\d.eE+-]+", s[0]):
            break
        rows.append(s)
    return rows


def read_molecule(path: Path) -> Molecule:
    text = Path(path).read_text(encoding="utf-8")
    xyz = np.array([[float(v) for v in r[1:4]] for r in _section(text, "Coords")])
    types = np.array([int(r[1]) for r in _section(text, "Types")])
    q = np.array([float(r[1]) for r in _section(text, "Charges")]) if _section(text, "Charges") else np.zeros(len(xyz))
    if not len(xyz) or len(types) != len(xyz) or len(q) != len(xyz):
        raise WidomNPError(f"{path}: coordinates, types and charges do not match")
    return Molecule(xyz - xyz.mean(axis=0), types, q)


def read_host(data: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Atom ids, types and charges of a LAMMPS data file (atom_style full), sorted by id."""
    rows = _section(Path(data).read_text(encoding="utf-8"), "Atoms")
    if not rows:
        raise WidomNPError(f"{data}: no Atoms section")
    a = np.array([[int(r[0]), int(r[2])] for r in rows])
    q = np.array([float(r[3]) for r in rows])
    o = np.argsort(a[:, 0])
    return a[o, 0], a[o, 1], q[o]


def read_frames(dump: Path):
    """(step, box lengths, positions sorted by id) for each frame of an orthogonal ``id x y z`` dump."""
    lines = Path(dump).read_text(encoding="utf-8").splitlines()
    i = 0
    while i < len(lines):
        if not lines[i].startswith("ITEM: TIMESTEP"):
            i += 1
            continue
        step = int(lines[i + 1])
        n = int(lines[i + 3])
        if not lines[i + 4].startswith("ITEM: BOX BOUNDS") or "xy" in lines[i + 4]:
            raise WidomNPError(f"{dump}: only orthogonal boxes are supported")
        lo_hi = np.array([[float(v) for v in lines[i + 5 + k].split()[:2]] for k in range(3)])
        cols = lines[i + 8].split()[2:]
        body = np.array([[float(v) for v in ln.split()] for ln in lines[i + 9:i + 9 + n]])
        ids = body[:, cols.index("id")].astype(int)
        xyz = body[:, [cols.index("x"), cols.index("y"), cols.index("z")]]
        o = np.argsort(ids)
        L = lo_hi[:, 1] - lo_hi[:, 0]
        yield step, L, np.mod(xyz[o] - lo_hi[:, 0], L)
        i += 9 + n


def _pair_tables(ff: ForceField, host_types: np.ndarray, mol_types: np.ndarray):
    ht = sorted(set(host_types.tolist()))
    mt = sorted(set(mol_types.tolist()))
    for t in ht + mt:
        if t not in ff.eps:
            raise WidomNPError(f"no pair_coeff for type {t}")
    n = max(ht + mt) + 1
    E, S = np.zeros((n, n)), np.zeros((n, n))
    for a in mt:
        for b in ht + mt:
            E[a, b] = math.sqrt(ff.eps[a] * ff.eps[b])
            S[a, b] = (ff.sig[a] + ff.sig[b]) / 2 if ff.mixing == "arithmetic" else math.sqrt(ff.sig[a] * ff.sig[b])
    return E, S


def tail_change(ff: ForceField, host_types: np.ndarray, mol_types: np.ndarray, V: float) -> float:
    """The change of LAMMPS's LJ tail energy, Σ_ij N_i N_j 8πεσ⁶(σ⁶ − 3r_c⁶)/(9 r_c⁹) / V, on adding one molecule."""
    if not ff.tail:
        return 0.0

    def mix(a, b):
        e = math.sqrt(ff.eps[a] * ff.eps[b])
        s = (ff.sig[a] + ff.sig[b]) / 2 if ff.mixing == "arithmetic" else math.sqrt(ff.sig[a] * ff.sig[b])
        return 8 * math.pi * e * s ** 6 * (s ** 6 - 3 * ff.rc ** 6) / (9 * ff.rc ** 9)

    def total(counts):
        ts = list(counts)
        return sum(counts[a] * counts[b] * mix(a, b) for a in ts for b in ts) / V
    h = {int(t): int(c) for t, c in zip(*np.unique(host_types, return_counts=True), strict=True)}
    both = dict(h)
    for t in mol_types.tolist():
        both[t] = both.get(t, 0) + 1
    return total(both) - total(h)


class Ewald:
    """Reciprocal-space pieces of one frame: the k-vectors of the half-space, their weights and the host's S(k)."""

    def __init__(self, L: np.ndarray, xyz: np.ndarray, q: np.ndarray, rc: float, accuracy: float = EWALD_ACCURACY):
        self.alpha = math.sqrt(-math.log(accuracy)) / rc
        kcut = 2 * self.alpha * math.sqrt(-math.log(accuracy))
        nmax = np.ceil(kcut * L / (2 * math.pi)).astype(int)
        g = np.array(np.meshgrid(*[np.arange(-m, m + 1) for m in nmax], indexing="ij")).reshape(3, -1).T
        half = (g[:, 0] > 0) | ((g[:, 0] == 0) & (g[:, 1] > 0)) | ((g[:, 0] == 0) & (g[:, 1] == 0) & (g[:, 2] > 0))
        k = 2 * math.pi * g[half] / L
        k2 = (k ** 2).sum(axis=1)
        keep = k2 <= kcut ** 2
        self.k, k2 = k[keep], k2[keep]
        V = float(np.prod(L))
        # cross term over the full k space = 2 × the half space
        self.w = 2 * (4 * math.pi * QQR2E / V) * np.exp(-k2 / (4 * self.alpha ** 2)) / k2
        self.S_host = np.zeros(len(self.k), complex)
        for c in range(0, len(xyz), 512):
            self.S_host += (q[c:c + 512, None] * np.exp(1j * xyz[c:c + 512] @ self.k.T)).sum(axis=0)

    def cross(self, pos: np.ndarray, q: np.ndarray) -> np.ndarray:
        """Reciprocal energy between the host and each inserted molecule; ``pos`` is (insertions, atoms, 3)."""
        out = np.empty(len(pos))
        for c in range(0, len(pos), 256):
            ph = np.exp(1j * pos[c:c + 256] @ self.k.T)                 # (n, atoms, nk)
            Sm = (q[None, :, None] * ph).sum(axis=1)
            out[c:c + 256] = (self.w * (np.conj(self.S_host) * Sm).real).sum(axis=1)
        return out


def random_rotations(n: int, rng: np.random.Generator) -> np.ndarray:
    qt = rng.normal(size=(n, 4))
    qt /= np.linalg.norm(qt, axis=1)[:, None]
    w, x, y, z = qt.T
    return np.stack([
        np.stack([1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], -1),
        np.stack([2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)], -1),
        np.stack([2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)], -1)], 1)


def insertion_energies(pos: np.ndarray, mol: Molecule, L: np.ndarray, host_xyz: np.ndarray, host_types: np.ndarray,
                       host_q: np.ndarray, ff: ForceField, T: float, tree: cKDTree | None = None,
                       ewald: Ewald | None = None) -> tuple[np.ndarray, np.ndarray]:
    """ΔU (kcal/mol, without the tail term) of a molecule placed at ``pos`` (insertions, atoms, 3; wrapped into the
    box), and a mask of the insertions screened as overlaps (ΔU set to +inf)."""
    tree = tree or cKDTree(host_xyz, boxsize=L)
    E, S = _pair_tables(ff, host_types, mol.types)
    n, na = pos.shape[:2]
    flat = np.mod(pos.reshape(-1, 3), L)
    d1, j1 = tree.query(flat, k=1)
    s = S[np.repeat(mol.types[None, :], n, 0).ravel(), host_types[j1]]
    e = E[np.repeat(mol.types[None, :], n, 0).ravel(), host_types[j1]]
    sr6 = (s / d1) ** 6
    u_close = (4 * e * (sr6 * sr6 - sr6)).reshape(n, na).max(axis=1)
    screened = u_close > SCREEN_KT * KB_KCAL * T
    dU = np.full(n, np.inf)
    live = np.flatnonzero(~screened)
    if not len(live):
        return dU, screened
    alpha = ewald.alpha if (ewald is not None and ff.coulomb) else None
    lj = np.zeros(len(live))
    coul = np.zeros(len(live))
    for a in range(na):
        pts = np.mod(pos[live, a], L)
        nb = tree.query_ball_point(pts, ff.rc)
        cnt = np.fromiter((len(x) for x in nb), int, len(nb))
        if not cnt.sum():
            continue
        jj = np.concatenate([np.asarray(x, int) for x in nb])
        ii = np.repeat(np.arange(len(live)), cnt)
        d = pts[ii] - host_xyz[jj]
        d -= L * np.round(d / L)
        r = np.sqrt((d ** 2).sum(axis=1))
        ht = host_types[jj]
        sr6 = (S[mol.types[a], ht] / r) ** 6
        lj += np.bincount(ii, 4 * E[mol.types[a], ht] * (sr6 * sr6 - sr6), len(live))
        if alpha is not None and mol.q[a] != 0.0:
            coul += np.bincount(ii, QQR2E * mol.q[a] * host_q[jj] * erfc(alpha * r) / r, len(live))
    dU[live] = lj + coul
    if alpha is not None and np.any(mol.q != 0.0):
        dU[live] += ewald.cross(pos[live], mol.q)
    return dU, screened


def frame_widom(mol: Molecule, L: np.ndarray, host_xyz: np.ndarray, host_types: np.ndarray, host_q: np.ndarray,
                ff: ForceField, T: float, insertions: int, rng: np.random.Generator, chunk: int = 20000) -> dict:
    """One frame: the mean Boltzmann factor of ``insertions`` random insertions, μ_ex, and how many were screened."""
    tree = cKDTree(host_xyz, boxsize=L)
    ew = Ewald(L, host_xyz, host_q, ff.rc) if ff.coulomb and np.any(mol.q != 0.0) else None
    beta = 1 / (KB_KCAL * T)
    du_tail = tail_change(ff, host_types, mol.types, float(np.prod(L)))
    total, screened, lowest = 0.0, 0, math.inf
    for c in range(0, insertions, chunk):
        n = min(chunk, insertions - c)
        R = random_rotations(n, rng)
        pos = rng.random((n, 1, 3)) * L + np.einsum("nij,aj->nai", R, mol.xyz)
        dU, sc = insertion_energies(pos, mol, L, host_xyz, host_types, host_q, ff, T, tree, ew)
        dU = dU + du_tail
        total += float(np.exp(-beta * dU[np.isfinite(dU)]).sum())
        screened += int(sc.sum())
        if np.isfinite(dU).any():
            lowest = min(lowest, float(dU[np.isfinite(dU)].min()))
    B = total / insertions
    return {"B": B, "mu_ex": -math.log(B) / beta if B > 0 else math.inf, "screened": screened,
            "lowest_dU": lowest, "tail": du_tail}


def run_folder(folder: Path, gas: str, insertions: int = 100_000, seed: int = 20261222, T: float | None = None,
               progress=None) -> Path:
    """Widom for ``gas`` on every frame of a gas-transport run folder (its ``frames.lammpstrj``, the polymer alone),
    with the force field of the folder's own LAMMPS Widom input. Writes ``samples_np_<gas>.txt`` (step, μ_ex,
    mean Boltzmann factor, volume) and returns its path."""
    import json
    folder = Path(folder)
    inputs = sorted(folder.glob(f"in.widom_{gas}*"))
    if not inputs:
        raise WidomNPError(f"{folder}: no LAMMPS Widom input for {gas} to take the force field from")
    ff, molfile = read_widom_input(inputs[0])
    mol = read_molecule(folder / molfile)
    meta = json.loads((folder / "meta.json").read_text(encoding="utf-8"))
    T = T or float(meta["T"])
    data = folder / "host.data"
    _, ht, hq = read_host(data)
    rng = np.random.default_rng(seed)
    out = folder / f"samples_np_{gas}.txt"
    lines = [f"# step mu_ex(kcal/mol) <exp(-beta dU)> V(A3)   MolForge NumPy Widom, {insertions} insertions per frame, "
             f"seed {seed}, Ewald accuracy {EWALD_ACCURACY:g}, screen {SCREEN_KT:g} kT"]
    for step, L, xyz in read_frames(folder / "frames.lammpstrj"):
        if len(xyz) != len(ht):
            raise WidomNPError(f"{folder}: frame {step} has {len(xyz)} atoms, host.data {len(ht)}")
        r = frame_widom(mol, L, xyz, ht, hq, ff, T, insertions, rng)
        mu = r["mu_ex"] if math.isfinite(r["mu_ex"]) else 0.0
        lines.append(f"{step} {mu:.10g} {r['B']:.10g} {float(np.prod(L)):.4f}")
        if progress:
            progress(gas, step, r)
    out.write_text("\n".join(lines) + "\n", encoding="ascii", newline="\n")
    return out
