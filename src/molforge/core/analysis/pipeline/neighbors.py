"""Neighbour pairs for RDF, coordination and clusters (ADR-0026 §3: freud is the shipped back end).

freud (BSD-3) finds the candidate pairs with its periodic AABB tree. The distances are then recomputed here in
float64 with the minimum image, and the cutoff applied to them, so results do not depend on freud's float32 arithmetic
and agree with float64 references (ovito, and MDAnalysis on float64 input) pair for pair.

Pairs are produced in chunks of about a million, so a 100k-atom RDF out to 10 Å never holds every pair at once.
"""
from __future__ import annotations

from collections.abc import Iterator

import numpy as np

from .frame import Cell

PAIRS_PER_CHUNK = 1_000_000  # candidate pairs per freud query (~100 MB of temporaries): sets the query chunk size
SKIN = 1e-3                 # Å: freud is asked for a little more than the cutoff; the float64 cutoff decides


class NeighborError(ValueError):
    pass


def _standard(cell: Cell) -> tuple[np.ndarray, np.ndarray]:
    """The cell in freud's convention (upper-triangular column matrix: a along x, b in the xy plane) and the rotation
    that takes positions there (identity for a LAMMPS cell)."""
    m = np.asarray(cell.matrix, float)              # rows a, b, c
    if abs(m[0, 1]) < 1e-12 and abs(m[0, 2]) < 1e-12 and abs(m[1, 2]) < 1e-12:
        return m, np.eye(3)
    q, r = np.linalg.qr(m.T)                        # m.T = q r, r upper triangular
    s = np.diag(np.sign(np.diag(r)))
    q, r = q @ s, s @ r
    return r.T, q                                   # rows of r.T are the rotated cell vectors; x_new = x @ q


class Periodic:
    """A frame's cell and positions ready for neighbour queries: wrapped fractional coordinates in float64, and the
    freud box and points (centred at the origin, as freud wants them)."""

    def __init__(self, cell: Cell | None, positions: np.ndarray, r_max: float):
        import freud
        if cell is None:
            raise NeighborError("this frame has no cell (a periodic box is needed)")
        m, _ = _standard(cell)
        self.matrix = m
        self.inv = np.linalg.inv(m)
        frac = (np.asarray(positions, float) - cell.origin) @ np.linalg.inv(np.asarray(cell.matrix, float))
        self.pbc = np.asarray(cell.pbc, bool)
        frac[:, self.pbc] -= np.floor(frac[:, self.pbc])
        self.frac = frac
        # the largest sphere that fits: half the smallest distance between opposite faces
        vol = abs(np.linalg.det(m))
        heights = [vol / np.linalg.norm(np.cross(m[(k + 1) % 3], m[(k + 2) % 3])) for k in range(3)]
        limit = 0.5 * min(h for h, p in zip(heights, self.pbc, strict=True) if p) if self.pbc.any() else np.inf
        if r_max >= limit:
            raise NeighborError(f"cutoff {r_max:g} Å is not below half the box ({limit:.4g} Å); use a smaller cutoff")
        self.box = freud.box.Box.from_matrix(m.T)
        self.box.periodic = tuple(bool(p) for p in self.pbc)
        self.points = ((self.frac - 0.5) @ m).astype(np.float32)
        self.volume = vol

    def delta(self, i: np.ndarray, j: np.ndarray) -> np.ndarray:
        """Minimum-image vectors from atoms ``i`` to atoms ``j`` (float64)."""
        d = self.frac[j] - self.frac[i]
        d[:, self.pbc] -= np.round(d[:, self.pbc])
        return d @ self.matrix

    def pairs(self, r_max: float, query: np.ndarray | None = None, points: np.ndarray | None = None,
              half: bool = False) -> Iterator[tuple[np.ndarray, np.ndarray, np.ndarray]]:
        """``(i, j, r)`` for atoms ``i`` in ``query`` and ``j`` in ``points`` (indices into the frame; all atoms when
        ``None``) with ``0 < r <= r_max``, in chunks. An atom is never its own neighbour. ``half``: each unordered pair
        once (``i < j``)."""
        import freud
        n = len(self.frac)
        query = np.arange(n) if query is None else np.asarray(query, np.int64)
        points = np.arange(n) if points is None else np.asarray(points, np.int64)
        if not len(query) or not len(points):
            return
        aabb = freud.locality.AABBQuery(self.box, self.points[points])
        expected = len(points) / self.volume * 4.0 / 3.0 * np.pi * (r_max + SKIN) ** 3     # neighbours per atom
        chunk = int(np.clip(PAIRS_PER_CHUNK / max(expected, 1.0), 64, 200_000))
        for a in range(0, len(query), chunk):
            q = query[a:a + chunk]
            nl = aabb.query(self.points[q], {"r_max": r_max + SKIN, "exclude_ii": False}).toNeighborList()
            i = q[np.asarray(nl.query_point_indices, np.int64)]
            j = points[np.asarray(nl.point_indices, np.int64)]
            keep = i != j
            if half:
                keep &= i < j
            i, j = i[keep], j[keep]
            r = np.linalg.norm(self.delta(i, j), axis=1)
            ok = r <= r_max
            yield i[ok], j[ok], r[ok]


def group_labels(frame, by: str) -> np.ndarray:
    """Per-atom group names from column ``by`` (``element``, ``type``, ``type_label``, ``mol``…) as strings."""
    col = frame.particles.get(by)
    if col is None:
        known = ", ".join(k for k, v in frame.particles.items() if np.asarray(v).ndim == 1)
        raise KeyError(f"no per-atom column {by!r} to group by (known: {known})")
    return np.asarray(col).astype(str)


def parse_pair(text: str) -> tuple[str, str]:
    """``"O-H"`` -> ``("O", "H")``; ``"*"`` or ``""`` -> all atoms."""
    t = text.strip()
    if t in ("", "*", "all"):
        return "*", "*"
    if "-" not in t:
        raise ValueError(f"pair {text!r}: write it as A-B (e.g. O-H)")
    a, b = (s.strip() for s in t.split("-", 1))
    return a, b
