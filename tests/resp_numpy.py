"""Independent NumPy re-implementation of AmberTools ``resp`` (single molecule), for tests only.

Mirrors ``resp.F`` (AmberTools 26, src/etc) as read from its source:
* ``matpot``: A_jk = Σ_i 1/(r_ij r_ik), b_j = Σ_i V_i / r_ij, with r in bohr and V in Hartree/e;
* total-charge Lagrange row; equivalenced atoms (ivary = n > 0) share one unknown; frozen atoms
  (ivary = -99) keep q0 and move to the right-hand side (``matbld``);
* ``rstran``: first pass harmonic (a_ii += qwt, b_i += qwt q0_i); then hyperbolic to zero,
  a_ii += qwt / sqrt(q_i² + 0.01); hydrogens unrestrained when ihfree > 0;
* iterate until sqrt(Σ Δq²)/n < 1e-6 (at least 2 iterations, at most 24).
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

BOHR = 0.529177249


def parse_resp_input(path: Path) -> dict:
    t = path.read_text()
    ctl = t[t.index("&cntrl"):t.index("&end")]
    get = lambda k, d: type(d)(re.search(rf"\b{k}\s*=\s*([-\d.]+)", ctl).group(1)) if re.search(rf"\b{k}\s*=", ctl) else d
    after = t[t.index("&end"):].splitlines()[1:]
    after = [ln for ln in after if ln.strip()]
    # after[0] = weight, after[1] = title, after[2] = "charge natoms", then natoms lines "Z ivary"
    charge, n = (int(x) for x in after[2].split()[:2])
    rows = [after[3 + i] for i in range(n)]
    z = [int(r[0:5]) for r in rows]
    ivary = [int(r[5:10]) for r in rows]
    return {"qwt": get("qwt", 0.0005), "ihfree": get("ihfree", 1), "iqopt": get("iqopt", 1), "charge": charge,
            "z": np.array(z), "ivary": np.array(ivary)}


def fit(atoms_ang: np.ndarray, pts_ang: np.ndarray, v: np.ndarray, inp: dict, q0: np.ndarray | None = None) -> np.ndarray:
    n = len(atoms_ang)
    q0 = np.zeros(n) if q0 is None else np.asarray(q0, float)
    r = np.linalg.norm((pts_ang[:, None, :] - atoms_ang[None, :, :]) / BOHR, axis=2)
    inv = 1.0 / r
    A0 = inv.T @ inv
    b0 = inv.T @ v
    ivary = inp["ivary"]
    # variable index per atom (iqcntr): free atoms get their own, ivary>0 share the referenced atom's
    var = np.full(n, -1)
    nv = 0
    for i in range(n):
        if ivary[i] == 0:
            var[i] = nv
            nv += 1
        elif ivary[i] > 0:
            var[i] = var[ivary[i] - 1]
    lag = nv                                     # total-charge Lagrange variable
    restrained = np.array([not (inp["ihfree"] > 0 and z == 1) for z in inp["z"]])

    def solve(weights: np.ndarray, harmonic: bool) -> np.ndarray:
        A = A0.copy()
        b = b0.copy()
        A[np.diag_indices(n)] += weights
        if harmonic:
            b += weights * q0
        M = np.zeros((nv + 1, nv + 1))
        rhs = np.zeros(nv + 1)
        for i in range(n):
            ci = var[i]
            if ci < 0:
                continue
            rhs[ci] += b[i]
            for j in range(n):
                cj = var[j]
                if cj >= 0:
                    M[ci, cj] += A[i, j]
                else:
                    rhs[ci] -= q0[j] * A[i, j]
            M[ci, lag] += 1.0
            M[lag, ci] += 1.0
        rhs[lag] = inp["charge"] - q0[var < 0].sum()
        x = np.linalg.solve(M, rhs)
        q = q0.copy()
        q[var >= 0] = x[var[var >= 0]]
        return q

    qwt = inp["qwt"]
    q = solve(np.where(restrained, qwt, 0.0), harmonic=True)          # first pass: harmonic
    qold = q.copy()
    for it in range(1, 25):
        w = np.where(restrained, qwt / np.sqrt(q * q + 0.01), 0.0)
        q = solve(w, harmonic=False)
        change = np.sqrt(((q - qold) ** 2).sum()) / n
        qold = q.copy()
        if change < 1e-6 and it > 1:
            break
    return q
