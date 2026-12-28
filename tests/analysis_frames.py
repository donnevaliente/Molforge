"""Test frames for the analysis modifiers: an FCC crystal and a two-type liquid, written as LAMMPS dumps.

The liquid is random (hard-sphere insertion) and then nudged until no pair distance lies within ``MARGIN`` of a
bin edge or a cutoff the tests use: codes that bin in float32 (MDAnalysis) and float64 (ovito, MolForge) then put
every pair in the same bin, so the cross-checks can ask for agreement to 1e-6 rather than "up to a few pairs".
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

MARGIN = 1e-4


def fcc(a: float = 3.615, n: int = 6) -> tuple[np.ndarray, np.ndarray]:
    """Positions and the (orthogonal) box edge of an n x n x n FCC crystal (4 n³ atoms), one type."""
    base = np.array([[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]])
    g = np.array([[i, j, k] for i in range(n) for j in range(n) for k in range(n)], float)
    pos = ((g[:, None, :] + base[None]) * a).reshape(-1, 3)
    return pos, a * n


def _pair_r(pos, L, r_max):
    d = pos[:, None, :] - pos[None, :, :]
    d -= L * np.round(d / L)
    r = np.sqrt((d ** 2).sum(-1))
    i, j = np.triu_indices(len(pos), 1)
    r = r[i, j]
    ok = r <= r_max + 1.0
    return i[ok], j[ok], r[ok]


def liquid(n: int = 900, L: float = 22.0, frac_b: float = 0.3, edges: np.ndarray | None = None, seed: int = 7,
           d_min: float = 1.6):
    """A two-type liquid-like frame: positions, types (1 or 2) and the box edge. No pair distance lies within
    ``MARGIN`` of any value in ``edges``."""
    rng = np.random.default_rng(seed)
    pos = []
    while len(pos) < n:
        p = rng.uniform(0, L, 3)
        if pos:
            d = np.asarray(pos) - p
            d -= L * np.round(d / L)
            if (np.sqrt((d ** 2).sum(1)) < d_min).any():
                continue
        pos.append(p)
    pos = np.asarray(pos)
    types = np.where(rng.random(n) < frac_b, 2, 1)
    if edges is not None and len(edges):
        edges = np.sort(np.asarray(edges, float))
        for _ in range(200):
            i, j, r = _pair_r(pos, L, edges.max())
            k = np.searchsorted(edges, r)
            near = np.zeros(len(r), bool)
            for kk in (k - 1, k):
                ok = (kk >= 0) & (kk < len(edges))
                near[ok] |= np.abs(r[ok] - edges[kk[ok]]) < MARGIN
            if not near.any():
                break
            for a in np.unique(i[near]):
                pos[a] += rng.normal(0, 0.01, 3)
        else:
            raise RuntimeError("could not clear the bin edges")
    return pos % L, types, L


def write_dump(path: Path, frames: list[tuple[int, np.ndarray, np.ndarray, float]], images: list | None = None,
               unwrapped: bool = False) -> Path:
    """``frames``: (timestep, positions, types, box edge) of an orthogonal box from 0 to L."""
    lines = []
    for k, (step, pos, types, L) in enumerate(frames):
        cols = "id type xu yu zu" if unwrapped else "id type x y z" + (" ix iy iz" if images is not None else "")
        lines += ["ITEM: TIMESTEP", str(step), "ITEM: NUMBER OF ATOMS", str(len(pos)), "ITEM: BOX BOUNDS pp pp pp",
                  f"0 {L:.10f}", f"0 {L:.10f}", f"0 {L:.10f}", f"ITEM: ATOMS {cols}"]
        for a, (p, t) in enumerate(zip(pos, types, strict=True)):
            row = f"{a + 1} {t} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}"
            if images is not None and not unwrapped:
                im = images[k][a]
                row += f" {im[0]} {im[1]} {im[2]}"
            lines.append(row)
    path.write_text("\n".join(lines) + "\n")
    return path
