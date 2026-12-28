"""The checks every CG model reports (ADR-0054 §3): chain dimensions and the time-scaling factor.

Bead trajectories are unwrapped frame to frame by minimum image (each step moves a bead far less than half the box),
and each molecule is made whole by walking its bead bonds by minimum image, so neither needs image flags (a cured
network's are inconsistent).
"""
from __future__ import annotations

from collections import defaultdict, deque

import numpy as np

from .mapping import Beads


def molecules(beads: Beads) -> list[np.ndarray]:
    """Bead indices of each molecule, in breadth-first order from its first bead (bond order for a chain)."""
    nbr = defaultdict(list)
    for i, j in beads.bonds:
        nbr[int(i)].append(int(j))
        nbr[int(j)].append(int(i))
    seen = np.zeros(beads.n, bool)
    out = []
    for s in range(beads.n):
        if seen[s]:
            continue
        order, q = [], deque([s])
        seen[s] = True
        while q:
            k = q.popleft()
            order.append(k)
            for j in nbr[k]:
                if not seen[j]:
                    seen[j] = True
                    q.append(j)
        out.append(np.array(order))
    return out


def whole(x: np.ndarray, L: np.ndarray, beads: Beads, mols: list[np.ndarray]) -> np.ndarray:
    """Positions with each molecule made whole along its bonds (minimum image bond by bond)."""
    nbr = defaultdict(list)
    for i, j in beads.bonds:
        nbr[int(i)].append(int(j))
        nbr[int(j)].append(int(i))
    y = np.array(x, float)
    for m in mols:
        done = {int(m[0])}
        for k in m:
            for j in nbr[int(k)]:
                if j not in done:
                    d = y[j] - y[k]
                    y[j] = y[k] + d - L * np.round(d / L)
                    done.add(j)
    return y


def chain_dimensions(x, L, beads: Beads, mols) -> dict:
    """⟨Rg²⟩ and ⟨Ree²⟩ (first to last bead of a linear chain), mass-unweighted, over molecules of > 2 beads."""
    y = whole(x, L, beads, mols)
    rg2, ree2 = [], []
    for m in mols:
        if len(m) < 3:
            continue
        p = y[m]
        rg2.append(((p - p.mean(axis=0)) ** 2).sum(axis=1).mean())
        ree2.append(((p[-1] - p[0]) ** 2).sum())
    return {"rg2": float(np.mean(rg2)) if rg2 else float("nan"), "ree2": float(np.mean(ree2)) if ree2 else float("nan"),
            "molecules": len(rg2)}


class Tracker:
    """Unwraps bead positions frame to frame and accumulates chain dimensions; MSD at the end."""

    def __init__(self, beads: Beads):
        self.beads = beads
        self.mols = molecules(beads)
        self.prev = None
        self.unwrapped: list[np.ndarray] = []
        self.times: list[float] = []
        self.dims: list[dict] = []

    def add(self, x: np.ndarray, L: np.ndarray, t_ps: float, dims: bool = True) -> None:
        x = np.asarray(x, float)
        if self.prev is None:
            u = x.copy()
        else:
            d = x - self.prev[0]
            d -= L * np.round(d / L)
            u = self.prev[1] + d
        self.prev = (x, u)
        self.unwrapped.append(u - u.mean(axis=0))                 # the box's drift removed
        self.times.append(float(t_ps))
        if dims:
            self.dims.append(chain_dimensions(x, L, self.beads, self.mols))

    def msd(self, max_lags: int = 60) -> tuple[np.ndarray, np.ndarray]:
        """MSD of all beads against lag (ps), averaged over time origins, on ~log-spaced lags."""
        u = np.array(self.unwrapped)
        t = np.array(self.times)
        n = len(u)
        if n < 3:
            return np.zeros(0), np.zeros(0)
        lags = np.unique(np.round(np.logspace(0, np.log10(n - 1), max_lags)).astype(int))
        out = []
        for k in lags:
            out.append(((u[k:] - u[:-k]) ** 2).sum(axis=2).mean())
        dt = (t[-1] - t[0]) / (n - 1)
        return lags * dt, np.array(out)

    def summary(self) -> dict:
        rg2 = [d["rg2"] for d in self.dims if np.isfinite(d["rg2"])]
        ree2 = [d["ree2"] for d in self.dims if np.isfinite(d["ree2"])]
        tl, m = self.msd()
        return {"rg2": float(np.mean(rg2)) if rg2 else None, "ree2": float(np.mean(ree2)) if ree2 else None,
                "rg2_se": float(np.std(rg2) / np.sqrt(len(rg2))) if len(rg2) > 1 else None,
                "msd_t_ps": tl.tolist(), "msd_A2": m.tolist()}


def time_scaling(aa: tuple, cg: tuple, levels=(5.0, 10.0, 15.0)) -> dict:
    """How much faster the CG beads move: for each MSD level (Å²) both runs reach, t_AA / t_CG at that level.
    The factor is the median over the levels reached; a level neither run reached is left out."""
    ta, ma = np.asarray(aa[0], float), np.asarray(aa[1], float)
    tc, mc = np.asarray(cg[0], float), np.asarray(cg[1], float)
    rows = []
    for lv in levels:
        if len(ma) and len(mc) and ma.max() >= lv and mc.max() >= lv and ma.min() <= lv and mc.min() <= lv:
            t1 = float(np.interp(lv, ma, ta))
            t2 = float(np.interp(lv, mc, tc))
            if t2 > 0:
                rows.append({"msd_A2": lv, "t_aa_ps": t1, "t_cg_ps": t2, "factor": t1 / t2})
    f = float(np.median([r["factor"] for r in rows])) if rows else None
    return {"factor": f, "levels": rows,
            "aa_max_A2": float(ma.max()) if len(ma) else 0.0, "cg_max_A2": float(mc.max()) if len(mc) else 0.0,
            "note": "the CG clock runs this many times faster than the atomistic one (from the bead MSD); "
                    "label CG times with it" if f else "the runs share no MSD level: run longer"}
