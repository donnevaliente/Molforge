"""Tangled structures: a bond threaded through a ring, and bonds stretched far past their length.

Distance-geometry embedding from random coordinates (what RDKit uses for long chains) can thread one ring through
another or a bond through a ring. Minimisation cannot undo it: the threaded pair stays locked, its bonds stretched,
through the whole run. The PS melt of the χ example had one such pair (two phenyl rings three units apart, ring bonds
2.0-2.6 Å, carbons 1.88 Å apart), found when its coarse-grained model was fitted (2026-12-24). The builders now check
every chain and embed it again when this happens.

A bond pierces a ring when it crosses the ring's mean plane inside 0.8 of the ring's radius and shares no atom with
it. A bond is stretched when it is longer than ``STRETCH`` times the sum of its atoms' covalent radii.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

STRETCH = 1.3
INSIDE = 0.8
RING_SIZES = range(3, 9)


@dataclass
class Tangles:
    pierced: list[tuple[tuple[int, ...], tuple[int, int]]]       # (ring atoms, bond) pairs
    stretched: list[tuple[int, int, float]]                       # (i, j, length Å)

    def __bool__(self) -> bool:
        return bool(self.pierced or self.stretched)

    def describe(self, limit: int = 3) -> str:
        parts = []
        if self.pierced:
            ex = "; ".join(f"bond {a + 1}-{b + 1} through the ring of atoms {', '.join(str(i + 1) for i in r)}"
                           for r, (a, b) in self.pierced[:limit])
            parts.append(f"{len(self.pierced)} bond(s) through a ring ({ex})")
        if self.stretched:
            ex = "; ".join(f"{a + 1}-{b + 1} {r:.2f} Å" for a, b, r in self.stretched[:limit])
            parts.append(f"{len(self.stretched)} bond(s) stretched past {STRETCH:g}× their covalent length ({ex})")
        return "; ".join(parts)


class _Image:
    """Minimum image for ``box``: None (no periodicity), the three lengths of an orthogonal box periodic in all three
    directions, or a cell (anything with ``matrix``, rows the cell vectors, and ``pbc``: the model's or an analysis
    frame's), which may be non-orthogonal or periodic in fewer directions."""

    def __init__(self, box):
        self.lengths = self.m = None
        if box is None:
            return
        if hasattr(box, "matrix"):
            m = np.asarray(box.matrix, float)
            pbc = np.array(getattr(box, "pbc", (True, True, True)), bool)
            if pbc.all() and np.allclose(m - np.diag(np.diag(m)), 0.0):
                self.lengths = np.diag(m).copy()
            elif pbc.any():
                self.m, self.inv, self.pbc = m, np.linalg.inv(m), pbc
        else:
            self.lengths = np.asarray(box, float)

    @property
    def cell(self):
        return self.m

    def __call__(self, d: np.ndarray) -> np.ndarray:
        if self.m is not None:
            f = d @ self.inv
            f = f - np.where(self.pbc, np.round(f), 0.0)
            return f @ self.m
        if self.lengths is not None:
            return d - self.lengths * np.round(d / self.lengths)
        return d


def covalent_radii(elements) -> np.ndarray:
    from rdkit import Chem
    pt = Chem.GetPeriodicTable()
    return np.array([pt.GetRcovalent(int(z)) for z in elements])


def find(positions, bonds, elements, rings=None, box=None) -> Tangles:
    """``bonds`` (n, 2) atom indices; ``rings`` lists of atom indices (found from the bonds when None); ``box`` the
    orthogonal box lengths or a Cell for minimum-image distances, or None for a molecule in vacuum."""
    from scipy.spatial import cKDTree

    x = np.asarray(positions, float)
    b = np.asarray(bonds, np.int64).reshape(-1, 2)
    mic = _Image(box)
    if not len(b):
        return Tangles([], [])
    d = mic(x[b[:, 1]] - x[b[:, 0]])
    r = np.linalg.norm(d, axis=1)
    rc = covalent_radii(elements)
    limit = STRETCH * (rc[b[:, 0]] + rc[b[:, 1]])
    stretched = [(int(i), int(j), float(rr)) for (i, j), rr, lim in zip(b, r, limit) if rr > lim]
    if rings is None:
        import networkx as nx
        g = nx.Graph()
        g.add_edges_from(b.tolist())
        rings = [c for c in nx.cycle_basis(g) if len(c) in RING_SIZES]
    pierced = []
    if rings:
        mid = x[b[:, 0]] + d / 2
        L = mic.lengths
        if L is not None:
            mid = mid % L
        tree = cKDTree(mid, boxsize=L) if L is not None else cKDTree(mid) if mic.cell is None else None
        for ring in rings:
            ring = list(ring)
            p = x[ring]
            p = p[0] + mic(p - p[0])
            c = p.mean(0)
            rad = float(np.max(np.linalg.norm(p - c, axis=1)))
            normal = np.linalg.svd(p - c)[2][2]
            inring = set(ring)
            if tree is not None:
                near = tree.query_ball_point(c % L if L is not None else c, rad + 1.0)
            else:                                   # a non-orthogonal or part-periodic cell: every bond, by minimum image
                near = np.flatnonzero(np.linalg.norm(mic(mid - c), axis=1) < rad + 1.0)
            for e in near:
                i, j = int(b[e, 0]), int(b[e, 1])
                if i in inring or j in inring:
                    continue
                a0 = mic(x[i] - c)
                a1 = a0 + d[e]
                s0, s1 = a0 @ normal, a1 @ normal
                if s0 * s1 >= 0:
                    continue
                q = a0 + (s0 / (s0 - s1)) * (a1 - a0)
                if np.linalg.norm(q) < INSIDE * rad:
                    pierced.append((tuple(int(k) for k in ring), (i, j)))
    return Tangles(pierced, stretched)


def find_in_mol(mol, conf_id: int = -1) -> Tangles:
    """The same for an RDKit molecule with a conformer (rings from RDKit's ring perception)."""
    pos = mol.GetConformer(conf_id).GetPositions()
    bonds = [(bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()) for bd in mol.GetBonds()]
    rings = [r for r in mol.GetRingInfo().AtomRings() if len(r) in RING_SIZES]
    return find(pos, bonds, [a.GetAtomicNum() for a in mol.GetAtoms()], rings)


def find_in_system(s) -> Tangles:
    """The same for a System, by minimum image in its cell (its periodic directions only)."""
    return find(s.positions, s.topology["bonds"]["atoms"], s.elements, box=getattr(s, "cell", None))
