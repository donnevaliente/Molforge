"""Charge equilibration, as published: Rappé & Goddard, J. Phys. Chem. 1991, 95, 3358 (ADR-0043, user decision
2026-12-13: the published method, charges solved once and kept fixed, the paper's 16 elements only).

* Each atom's energy is E_A0 + χ°_A Q_A + ½ J°_AA Q_A² (eq 4), with χ° and J° from the paper's Table I.
* Atoms interact through J_AB(R), the Coulomb integral between two normalised ns Slater orbitals (eq 15) with
  exponents ζ = (2n+1)/(4R) (eq 17′, λ = ½, R from Table I in bohr); it tends to 14.4/R eV·Å at long range (eq 14) and
  stays finite at R = 0. The paper fitted λ = 0.4913 and rounded it to ½ (eq 17′); its Table I ζ column is the 0.4913
  value, but its molecular charges (Tables III and IV) are reproduced only with ½ (checked in tests/test_qeq.py), and
  hydrogen's ζ°_H = 1.0698 is the ½ value too.
* Hydrogen's exponent and hardness depend on its charge: ζ_H(Q) = ζ°_H + Q (eq 20), J_HH(Q) = (1 + Q/ζ°_H) J°_HH
  (eq 21), iterated to self-consistency as the paper describes ("six to ten iterations").
* Equal chemical potentials with the total charge fixed (eqs 7–12), solved as one linear system.
* Charges outside the valence-shell range (eq 5: −7 < Q_Li < +1, −4 < Q_C < +4, −2 < Q_O < +6 "etc.") are fixed at
  the boundary and the rest re-solved (eq 13). The paper states the range for three elements and "etc."; MolForge
  extends it the way the paper explains it, between filling and emptying the valence s/p shell (H: eq 5', ±1).

J_AB is evaluated exactly (numerically, to about 1e-8 eV) in reciprocal space: the Fourier transform of a Slater
density r^(2n−2) e^(−2ζr) is analytic, and J(R) = (2/π) ∫ ρ̃_A(k) ρ̃_B(k) sin(kR)/(kR) dk in atomic units.
"""
from __future__ import annotations

import math
from functools import lru_cache

import numpy as np

HARTREE_EV = 27.211386
BOHR_A = 0.52917721
COULOMB_EV_A = HARTREE_EV * BOHR_A        # 14.40 eV·Å (the paper's 14.4)

# Table I: χ° (eV), J° (eV), R (Å), ζ (au). H's χ° and J° are for Q_H = 0 (eq 22).
TABLE_I = {
    "Li": (3.006, 4.772, 1.557, 0.4174), "C": (5.343, 10.126, 0.759, 0.8563), "N": (6.899, 11.760, 0.715, 0.9089),
    "O": (8.741, 13.364, 0.669, 0.9745), "F": (10.874, 14.948, 0.706, 0.9206), "Na": (2.843, 4.592, 2.085, 0.4364),
    "Si": (4.168, 6.974, 1.176, 0.7737), "P": (5.463, 8.000, 1.102, 0.8257), "S": (6.928, 8.972, 1.047, 0.8690),
    "Cl": (8.564, 9.892, 0.994, 0.9154), "K": (2.421, 3.84, 2.586, 0.4524), "Br": (7.790, 8.850, 1.141, 1.0253),
    "Rb": (2.331, 3.692, 2.770, 0.5162), "I": (6.822, 7.524, 1.333, 1.0726), "Cs": (2.183, 3.422, 2.984, 0.5663),
    "H": (4.5280, 13.8904, 0.371, 1.0698),
}
LAMBDA = 0.5                                          # eq 17′


def zeta0(el: str, lam: float = LAMBDA) -> float:
    """Valence orbital exponent (au) from eq 17: λ(2n+1)/(2R), R in bohr."""
    return lam * (2 * PRINCIPAL_N[el] + 1) / (2.0 * TABLE_I[el][2] / BOHR_A)
ZETA_H0 = 1.0698                                      # eq 20–23
PRINCIPAL_N = {"H": 1, "Li": 2, "C": 2, "N": 2, "O": 2, "F": 2, "Na": 3, "Si": 3, "P": 3, "S": 3, "Cl": 3,
               "K": 4, "Br": 4, "Rb": 5, "I": 5, "Cs": 6}
VALENCE_ELECTRONS = {"H": 1, "Li": 1, "Na": 1, "K": 1, "Rb": 1, "Cs": 1, "C": 4, "Si": 4, "N": 5, "P": 5,
                     "O": 6, "S": 6, "F": 7, "Cl": 7, "Br": 7, "I": 7}
LABEL = "QEq (Rappé–Goddard 1991)"
SUPPORTED = tuple(TABLE_I)


class QEqError(ValueError):
    pass


def charge_range(el: str) -> tuple[float, float]:
    """Eq 5 / 5': between filling (8 electrons; H 2) and emptying the valence shell."""
    v = VALENCE_ELECTRONS[el]
    return (-(2 - v) if el == "H" else -(8 - v), float(v))


# --------------------------------------------------------------------------- Slater Coulomb integrals
_GL_X, _GL_W = np.polynomial.legendre.leggauss(16)


@lru_cache(maxsize=8)
def _k_grid(kmax: float, width: float = 0.25) -> tuple[np.ndarray, np.ndarray]:
    edges = np.arange(0.0, kmax + width, width)
    a, b = edges[:-1, None], edges[1:, None]
    k = (0.5 * (b - a) * _GL_X + 0.5 * (b + a)).ravel()
    w = (0.5 * (b - a) * _GL_W).ravel()
    return k, w


def _density_ft(n: int, zeta: np.ndarray | float, k: np.ndarray) -> np.ndarray:
    """Fourier transform of a normalised ns Slater density |N r^(n−1) e^(−ζr)|² (1 at k = 0), atomic units."""
    a = 2.0 * np.asarray(zeta, float)[..., None]
    m = 2 * n
    # (4π c / k) Im[(2n−1)! / (a − ik)^(2n)], c = a^(2n+1) / (4π (2n)!)  →  a^(2n+1)/(2n k) Im[(a − ik)^(−2n)]
    kk = np.where(k == 0.0, 1e-12, k)
    z = (a - 1j * kk) / a                               # scaled so large powers stay finite
    return np.imag(z ** (-m)) * a / (m * kk)


def coulomb_integral(n_a: int, zeta_a, n_b: int, zeta_b, r_ang) -> np.ndarray:
    """J_AB(R) in eV between two ns Slater densities at R (Å); arrays broadcast (one entry per pair)."""
    za, zb = np.atleast_1d(np.asarray(zeta_a, float)), np.atleast_1d(np.asarray(zeta_b, float))
    r = np.atleast_1d(np.asarray(r_ang, float)) / BOHR_A
    za, zb, r = np.broadcast_arrays(za, zb, r)
    kmax = 40.0 * 2.0 * float(max(za.max(), zb.max()))
    k, w = _k_grid(round(kmax, 1))
    fa, fb = _density_ft(n_a, za, k), _density_ft(n_b, zb, k)
    kr = k * r[..., None]
    sinc = np.where(kr < 1e-8, 1.0, np.sin(kr) / np.where(kr < 1e-8, 1.0, kr))
    j = (2.0 / math.pi) * np.sum(w * fa * fb * sinc, axis=-1)
    return j * HARTREE_EV


def _support_radius(n: int, zeta: float, tol: float = 1e-10) -> float:
    """Radius (Å) outside which a Slater density holds less than ``tol`` of its charge."""
    from scipy.special import gammaincc
    a = 2.0 * zeta
    r = 1.0
    while gammaincc(2 * n + 1, a * r) > tol:
        r *= 1.2
    return r * BOHR_A


# --------------------------------------------------------------------------- the solver
def _j_matrix(els: list[str], x: np.ndarray, zeta: np.ndarray, j_self: np.ndarray) -> np.ndarray:
    n = len(els)
    d = np.linalg.norm(x[:, None, :] - x[None, :, :], axis=-1)
    J = np.where(d > 0, COULOMB_EV_A / np.where(d > 0, d, 1.0), 0.0)
    ns = np.array([PRINCIPAL_N[e] for e in els])
    reach = np.array([_support_radius(int(ns[i]), float(zeta[i])) for i in range(n)])
    iu, ju = np.triu_indices(n, 1)
    near = d[iu, ju] < reach[iu] + reach[ju]
    iu, ju = iu[near], ju[near]
    for na in np.unique(ns):
        for nb in np.unique(ns):
            m = (ns[iu] == na) & (ns[ju] == nb)
            if not m.any():
                continue
            for s in range(0, int(m.sum()), 2000):
                ii, jj = iu[m][s:s + 2000], ju[m][s:s + 2000]
                J[ii, jj] = J[jj, ii] = coulomb_integral(int(na), zeta[ii], int(nb), zeta[jj], d[ii, jj])
    J[np.arange(n), np.arange(n)] = j_self
    return J


def _solve_fixed(chi: np.ndarray, J: np.ndarray, total: float, fixed: dict[int, float]) -> np.ndarray:
    n = len(chi)
    free = [i for i in range(n) if i not in fixed]
    q = np.zeros(n)
    for i, v in fixed.items():
        q[i] = v
    if not free:
        return q
    fi = np.array(free)
    qf = np.array([fixed[i] for i in fixed]) if fixed else np.zeros(0)
    fx = np.array(list(fixed)) if fixed else np.zeros(0, int)
    chi_f = chi[fi] + (J[np.ix_(fi, fx)] @ qf if fixed else 0.0)          # eq 13
    m = len(fi)
    A = np.zeros((m + 1, m + 1))
    A[:m, :m] = J[np.ix_(fi, fi)]
    A[:m, m] = -1.0                                                       # − μ
    A[m, :m] = 1.0
    b = np.concatenate([-chi_f, [total - (qf.sum() if fixed else 0.0)]])
    q[fi] = np.linalg.solve(A, b)[:m]
    return q


def qeq_charges(elements: list[str], positions: np.ndarray, total_charge: float = 0.0, max_iter: int = 500,
                tol: float = 1e-6, lam: float = LAMBDA) -> tuple[np.ndarray, dict]:
    """Published QEq charges for one molecule (or cluster) at ``positions`` (Å). Returns (charges, info)."""
    els = [str(e) for e in elements]
    bad = sorted({e for e in els if e not in TABLE_I})
    if bad:
        raise QEqError(f"QEq (Rappé–Goddard 1991) has parameters for {', '.join(SUPPORTED)} only (the paper's "
                       f"Table I); this molecule has {', '.join(bad)}. Use RESP, which covers H to Kr")
    x = np.asarray(positions, float)
    chi = np.array([TABLE_I[e][0] for e in els])
    j0 = np.array([TABLE_I[e][1] for e in els])
    z0 = np.array([zeta0(e, lam) for e in els])
    is_h = np.array([e == "H" for e in els])
    lo_hi = np.array([charge_range(e) for e in els])
    q = np.zeros(len(els))
    fixed: dict[int, float] = {}
    it = 0
    for it in range(1, max_iter + 1):
        qh = np.clip(q, -0.95, 1.0)                                  # eq 5′; ζ_H stays positive
        zeta = np.where(is_h, z0 + qh, z0)                          # eq 20
        jself = np.where(is_h, j0 * (1.0 + qh / ZETA_H0), j0)        # eq 21
        J = _j_matrix(els, x, zeta, jself)
        while True:
            new = _solve_fixed(chi, J, float(total_charge), fixed)
            out = [i for i in range(len(els)) if i not in fixed
                   and not (lo_hi[i, 0] - 1e-9 <= new[i] <= lo_hi[i, 1] + 1e-9)]
            if not out:
                break
            for i in out:                                           # eq 13: fix at the boundary, re-solve
                fixed[i] = float(lo_hi[i, 0] if new[i] <= lo_hi[i, 0] else lo_hi[i, 1])
        change = float(np.abs(new - q).max())
        if not is_h.any() or change < tol:
            q = new
            break
        q = q + 0.5 * (new - q)                                     # damped: the undamped map can oscillate
    else:
        raise QEqError(f"QEq hydrogen charges did not converge in {max_iter} iterations")
    return q, {"iterations": it, "fixed_at_range_limit": sorted(fixed)}


def compute(s) -> object:
    """A ChargeResult for a System (its current coordinates), as charges.compute returns."""
    from .charges import ChargeResult, equivalence_classes, symmetrize
    net = float(s.atoms.get("formal_charge", np.zeros(1)).sum())
    q, info = qeq_charges(s.symbols(), s.positions, net)
    q = symmetrize(q, equivalence_classes(s), net)
    note = (f"QEq as published (Rappé & Goddard 1991: Table I parameters, ns Slater shielding, charge-dependent H), "
            f"solved once on the current geometry and kept fixed; {info['iterations']} hydrogen iteration(s)")
    if "Si" in s.symbols():
        note += ("; WARNING: the paper's Table I Si parameters do not reproduce its own Table IV SiH4 charges (H +0.13 "
                 "in the paper, −0.05 here), so QEq charges on Si compounds are not validated")
    if info["fixed_at_range_limit"]:
        note += f"; atoms {info['fixed_at_range_limit']} held at their eq 5 range limit"
    return ChargeResult(q, LABEL, note + "; symmetry-equivalent atoms averaged")
