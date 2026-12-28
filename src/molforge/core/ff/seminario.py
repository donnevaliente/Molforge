"""Bond and angle force constants from a QM Cartesian Hessian: the Seminario method (ADR-0053).

Seminario, *Int. J. Quantum Chem.* 60, 1271 (1996): the interatomic block of the Hessian, −∂²E/∂x_A∂x_B, is
diagonalised; projecting its eigenvectors on a bond or angle direction gives that coordinate's force constant without
an internal-coordinate redundancy problem. AmberTools' MCPB.py uses it to add atoms GAFF/AMBER lack (metal sites); here
it gives the bonds and angles of MolForge's boron type.

* **Bond A–B:** k = Σᵢ λᵢ |u_AB · vᵢ|, with λᵢ, vᵢ the eigenpairs of −H_AB and u_AB the unit vector from A to B.
* **Angle A–B–C** (the Modified Seminario Method, Allen, Dodd, Mellor, Hughes, Bright, *J. Chem. Theory Comput.* 14,
  5487 (2018), whose correction is on by default): with u_N the normal of the plane, u_PA = u_N × u_AB and u_PC = u_CB × u_N (unit vectors in the
  plane, perpendicular to each bond), 1/k_θ = 1/(R_AB² Σ λᵢ^AB |u_PA·vᵢ^AB|) + 1/(R_CB² Σ λᵢ^CB |u_PC·vᵢ^CB|).
  Each side's sum is divided by 1 + the mean of |u_PA·u_PA'|² over the other angles that share that bond at the
  vertex (the additivity correction, as in the method's reference implementation), and the result is averaged over
  both orderings. For a linear angle the plane is undefined; refused.

AMBER's forms are E = K (r − r₀)² and K_θ (θ − θ₀)², so K = k/2 (k in kcal/mol/Å² or kcal/mol/rad²). r₀ and θ₀ are
the QM minimum's. Each value is averaged over the instances of its type label in the model compound, with the spread
reported. Seminario's angles are known to come out somewhat stiff in some molecules; the ring check (``hessian.check``)
compares the resulting MM normal modes with QM's.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

CITATION = "Seminario, Int. J. Quantum Chem. 60, 1271 (1996)"


@dataclass
class Constant:
    kind: str                          # bond | angle
    label: str                         # type label, canonical order
    K: float                           # AMBER K (half the curvature)
    x0: float                          # r0 (Å) or theta0 (degrees)
    spread_K: float = 0.0              # max - min over the instances
    spread_x0: float = 0.0
    instances: list = field(default_factory=list)


def _block(H: np.ndarray, a: int, b: int) -> np.ndarray:
    return -H[3 * a:3 * a + 3, 3 * b:3 * b + 3]


def _proj(H: np.ndarray, a: int, b: int, u: np.ndarray) -> float:
    lam, vec = np.linalg.eig(_block(H, a, b))
    lam, vec = np.real(lam), np.real(vec)
    return float(sum(lam[i] * abs(np.dot(u, vec[:, i])) for i in range(3)))


def bond_k(H: np.ndarray, x: np.ndarray, a: int, b: int) -> tuple[float, float]:
    """(curvature k in kcal/mol/Å², r in Å) of bond a–b."""
    d = x[b] - x[a]
    r = float(np.linalg.norm(d))
    return 0.5 * (_proj(H, a, b, d / r) + _proj(H, b, a, -d / r)), r


def _upa(x: np.ndarray, a: int, b: int, c: int) -> tuple[np.ndarray, np.ndarray, float, float]:
    """(u_PA, u_PC, R_AB, R_CB) of angle a–b–c."""
    u_ab = x[b] - x[a]
    u_cb = x[b] - x[c]
    r_ab, r_cb = float(np.linalg.norm(u_ab)), float(np.linalg.norm(u_cb))
    u_ab, u_cb = u_ab / r_ab, u_cb / r_cb
    n = np.cross(u_cb, u_ab)
    if np.linalg.norm(n) < 1e-6:
        raise ValueError(f"angle {a + 1}-{b + 1}-{c + 1} is linear: Seminario's plane is undefined")
    n /= np.linalg.norm(n)
    u_pa = np.cross(n, u_ab)
    u_pc = np.cross(u_cb, n)
    return u_pa / np.linalg.norm(u_pa), u_pc / np.linalg.norm(u_pc), r_ab, r_cb


def _scaling(x: np.ndarray, a: int, b: int, c: int, others) -> float:
    """Allen et al. 2018's additivity correction for side a–b of angle a–b–c: 1 + the mean of |u_PA · u_PA'|² over
    the other angles a–b–x at the same vertex (x a neighbour of b other than a and c); 1 when there are none."""
    xs = [o for o in others if o not in (a, c)]
    if not xs:
        return 1.0
    u = _upa(x, a, b, c)[0]
    return 1.0 + sum(abs(float(np.dot(u, _upa(x, a, b, o)[0]))) ** 2 for o in xs) / len(xs)


def angle_k(H: np.ndarray, x: np.ndarray, a: int, b: int, c: int, neighbours=None,
            modified: bool = True) -> tuple[float, float]:
    """(curvature k in kcal/mol/rad², theta in degrees) of angle a–b–c (b the vertex). ``modified``: with the
    additivity correction of the Modified Seminario Method (``neighbours``: b's bonded atoms), averaged over both
    orderings as in its reference implementation; otherwise Seminario's 1996 form."""
    def one(a, c):
        u_pa, u_pc, r_ab, r_cb = _upa(x, a, b, c)
        sa = _scaling(x, a, b, c, neighbours) if modified and neighbours is not None else 1.0
        sc = _scaling(x, c, b, a, neighbours) if modified and neighbours is not None else 1.0
        return 1.0 / (1.0 / (r_ab ** 2 * _proj(H, a, b, u_pa) / sa) + 1.0 / (r_cb ** 2 * _proj(H, c, b, u_pc) / sc))
    u_ab, u_cb = x[b] - x[a], x[b] - x[c]
    theta = float(np.degrees(np.arccos(np.clip(np.dot(u_ab, u_cb) / np.linalg.norm(u_ab) / np.linalg.norm(u_cb),
                                               -1.0, 1.0))))
    return 0.5 * (one(a, c) + one(c, a)), theta


def constants(H: np.ndarray, x: np.ndarray, bonds, angles, labels_b, labels_a, want=None,
              modified: bool = True) -> list[Constant]:
    """Averaged AMBER (K, x0) per type label. ``bonds``/``angles``: atom index tuples with ``labels_b``/``labels_a``
    their canonical type labels; ``want``: a predicate on the label (only those are computed)."""
    groups: dict[tuple[str, str], list[tuple[float, float, tuple]]] = {}
    nb: dict[int, set[int]] = {}
    for i, j in bonds:
        nb.setdefault(int(i), set()).add(int(j))
        nb.setdefault(int(j), set()).add(int(i))
    for kind, rows, labs in (("bond", bonds, labels_b), ("angle", angles, labels_a)):
        for row, lab in zip(rows, labs):
            if want is not None and not want(lab):
                continue
            k, v = (bond_k(H, x, *row) if kind == "bond"
                    else angle_k(H, x, *row, neighbours=nb.get(int(row[1]), set()), modified=modified))
            groups.setdefault((kind, lab), []).append((k / 2.0, v, tuple(int(i) for i in row)))
    out = []
    for (kind, lab), vals in groups.items():
        Ks = np.array([v[0] for v in vals])
        xs = np.array([v[1] for v in vals])
        out.append(Constant(kind, lab, float(Ks.mean()), float(xs.mean()), float(np.ptp(Ks)), float(np.ptp(xs)),
                            [v[2] for v in vals]))
    return sorted(out, key=lambda c: (c.kind, c.label))
