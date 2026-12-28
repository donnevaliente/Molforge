"""Network topology of a crosslinked polymer (ADR-0026 §3): the unit graph, percolation and the Scanlan–Case reduction.

**Units.** A unit is one precursor molecule: the atoms that shared a molecule ID in the data file the cure started
from, joined by bonds between themselves. A precursor that a reaction split falls apart into several units, one per
piece. One rule tidies what reactions leave behind: a unit of a single atom with a single bond to another unit (a
hydrogen that moved from an amine N to an epoxide O) joins that unit. Without it, every moved hydrogen would be a
dangling end.

**Image shifts.** Each edge of the unit graph is a bond between two units. It carries the lattice vector (in cell
vectors, integers) by which the second unit's periodic copy is displaced when it is reached through that bond. The
positions inside a unit are made continuous by walking its own bonds with minimum-image bond vectors, so a shift
is exact whatever the size of the molecules. The bond vectors can come from the frame's positions or from a bond
dump's ``dx dy dz``: only bond vectors are needed, never the atoms' images.

**Percolation.** A cluster of units is part of the infinite network when it connects to its own periodic image:
some cycle in it has a non-zero net shift. The rank of the lattice that those cycle shifts span (1, 2 or 3) and the
directions they have components along are reported.

**Elastically effective strands and junctions** (Scanlan 1960; Case 1960), on each percolating cluster, repeated
until nothing changes:
1. a strand from a unit back to itself with no net shift is a *primary loop*: removed, counted once;
2. several strands between the same two units with the same shift are one path: the extra ones are *secondary
   loops*, counted once each;
3. a unit with at most one path left is *dangling*: removed;
4. a unit with exactly two paths is part of a strand: it is contracted, joining its two strands into one.
What remains are the *elastically effective junctions* (at least three independent paths to the network) and the
strands between them. A strand from a junction to its own periodic image is a real path (it ends on a different
copy of the junction), and counts twice towards the functionality, like any self-loop.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field

import numpy as np

AVOGADRO = 6.02214076e23
A3_TO_M3 = 1e-30
AMU_TO_KG = 1.66053906660e-27


# --------------------------------------------------------------------------------------------------------- vectors
def minimum_image(d: np.ndarray, matrix: np.ndarray, pbc=(True, True, True)) -> np.ndarray:
    """Minimum-image vectors (rows) in a cell with rows ``matrix`` (orthogonal or triclinic, exact for vectors
    shorter than half the smallest face height)."""
    inv = np.linalg.inv(matrix)
    f = d @ inv
    for k in range(3):
        if pbc[k]:
            f[:, k] -= np.round(f[:, k])
    return f @ matrix


def bond_vectors(positions: np.ndarray, pairs: np.ndarray, matrix: np.ndarray, pbc=(True, True, True)) -> np.ndarray:
    """The minimum-image vector from ``pairs[:, 0]`` to ``pairs[:, 1]`` for every bond."""
    if not len(pairs):
        return np.zeros((0, 3))
    d = positions[pairs[:, 1]] - positions[pairs[:, 0]]
    return minimum_image(d, matrix, pbc)


# --------------------------------------------------------------------------------------------------------- units
def _components(n: int, i: np.ndarray, j: np.ndarray) -> np.ndarray:
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    g = coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n))
    return connected_components(g, directed=False)[1]


@dataclass
class UnitGraph:
    """Units (rows) and the bonds between them (edges, with their image shifts)."""
    n_units: int
    unit_of_atom: np.ndarray              # (n_atoms,)
    edges: np.ndarray                     # (m, 2) unit indices
    shifts: np.ndarray                    # (m, 3) int: cell vectors from edges[:, 0]'s copy to edges[:, 1]'s
    edge_atoms: np.ndarray                # (m, 2) the bonded atoms
    mass: np.ndarray                      # (n_units,) g/mol (atom counts when there are no masses)
    size: np.ndarray                      # (n_units,) atoms
    self_wraps: np.ndarray = field(default_factory=lambda: np.zeros((0, 4), np.int64))   # unit, shift: a unit
    #                                       that wraps the box through its own bonds (a very long precursor)

    def degree(self) -> np.ndarray:
        """Bonds to other units, per unit."""
        return np.bincount(self.edges.ravel(), minlength=self.n_units) if len(self.edges) else np.zeros(
            self.n_units, np.int64)


def continuous(n_atoms: int, i: np.ndarray, j: np.ndarray, d: np.ndarray, group: np.ndarray,
               start: np.ndarray | None = None) -> np.ndarray:
    """Positions that are continuous along the bonds ``i``–``j`` (vector ``d`` from i to j): each group's root (its
    lowest atom) stays where ``start`` puts it (the origin by default), every other atom sits at its parent plus the
    bond vector, along a breadth-first tree. Vectorised by tree depth."""
    p = np.zeros((n_atoms, 3)) if start is None else np.array(start, float)
    if not n_atoms:
        return p
    src = np.concatenate([i, j])
    dst = np.concatenate([j, i])
    vec = np.concatenate([d, -d]) if len(d) else np.zeros((0, 3))
    o = np.argsort(src, kind="stable")
    src, dst, vec = src[o], dst[o], vec[o]
    indptr = np.searchsorted(src, np.arange(n_atoms + 1))
    seen = np.zeros(n_atoms, bool)
    frontier = np.unique(group, return_index=True)[1]
    seen[frontier] = True
    while len(frontier):
        starts, ends = indptr[frontier], indptr[frontier + 1]
        cnt = ends - starts
        if not cnt.sum():
            break
        idx = np.repeat(ends - np.cumsum(cnt), cnt) + np.arange(cnt.sum())
        idx = idx[~seen[dst[idx]]]
        if not len(idx):
            break
        nd, first = np.unique(dst[idx], return_index=True)
        idx = idx[first]
        p[nd] = p[src[idx]] + vec[idx]
        seen[nd] = True
        frontier = nd
    return p


def unit_graph(n_atoms: int, pairs: np.ndarray, vectors: np.ndarray, matrix: np.ndarray, molecule: np.ndarray,
               mass: np.ndarray | None = None, lone: np.ndarray | None = None,
               positions: np.ndarray | None = None) -> UnitGraph:
    """Build the unit graph from bonds (``pairs``, atom indices), their minimum-image vectors (from atom 0 to atom 1
    of each pair), the cell (rows ``matrix``) and each atom's molecule ID in the starting data file (``molecule``; 0
    or less: the atom is a unit of its own). ``lone`` (mask): atoms that join the unit they are bonded to when they
    are left as a one-atom piece with one bond (hydrogens). ``positions``: the atoms' positions when the frame has
    them; without them a walk over every bond gives each unit's root a consistent periodic image."""
    pairs = np.asarray(pairs, np.int64).reshape(-1, 2)
    vectors = np.asarray(vectors, float).reshape(-1, 3)
    molecule = np.asarray(molecule, np.int64)
    w = np.ones(n_atoms) if mass is None else np.asarray(mass, float)
    i, j = (pairs[:, 0], pairs[:, 1]) if len(pairs) else (np.zeros(0, np.int64), np.zeros(0, np.int64))
    inner = (molecule[i] == molecule[j]) & (molecule[i] > 0)
    unit = _components(n_atoms, i[inner], j[inner])
    # a one-atom piece with one bond to another unit joins it (a hydrogen moved by a reaction)
    size = np.bincount(unit, minlength=unit.max() + 1 if n_atoms else 0)
    cross = ~inner
    if cross.any() and lone is not None and np.asarray(lone).any():
        ci, cj = i[cross], j[cross]
        ui, uj = unit[ci], unit[cj]
        nb = np.bincount(np.concatenate([ui, uj]), minlength=len(size))
        ok = np.zeros(len(size), bool)
        ok[unit[np.flatnonzero(np.asarray(lone, bool))]] = True
        single = (size == 1) & (nb == 1) & ok
        move = np.full(len(size), -1, np.int64)
        a = single[ui] & (ui != uj)
        move[ui[a]] = uj[a]
        b = single[uj] & (ui != uj)
        move[uj[b]] = ui[b]
        both = (move >= 0) & (move[np.clip(move, 0, None)] >= 0)      # two lone atoms bonded to each other: keep
        move[both] = -1
        if (move >= 0).any():
            unit = np.where(move[unit] >= 0, move[unit], unit)
    _, unit = np.unique(unit, return_inverse=True)
    n_units = int(unit.max()) + 1 if n_atoms else 0
    same = unit[i] == unit[j]
    # continuous positions inside each unit: walk its own bonds outwards from a root atom, all units at once
    si, sj, sv = i[same], j[same], vectors[same]
    if positions is None:            # roots at images consistent with every bond: a walk over the whole cluster
        start = continuous(n_atoms, i, j, vectors, _components(n_atoms, i, j))
    else:
        start = np.asarray(positions, float)
    p = continuous(n_atoms, si, sj, sv, unit, start)
    inv = np.linalg.inv(matrix)
    # intra-unit bonds that close a cycle through the box: a unit wrapping onto itself
    wraps = []
    if len(si):
        res = np.round((p[si] + sv - p[sj]) @ inv).astype(np.int64)
        nz = np.flatnonzero(np.abs(res).sum(1) > 0)
        wraps = [(int(unit[si[k]]), *res[k].tolist()) for k in nz]
    xi, xj, xv = i[~same], j[~same], vectors[~same]
    shift = np.round((p[xi] + xv - p[xj]) @ inv).astype(np.int64) if len(xi) else np.zeros((0, 3), np.int64)
    # the copy of unit v reached from u's copy: p_j + n·cell equals p_i + d, so v's copy sits at +n cells
    mass_u = np.bincount(unit, weights=w, minlength=n_units)
    size_u = np.bincount(unit, minlength=n_units)
    return UnitGraph(n_units, unit, np.column_stack([unit[xi], unit[xj]]) if len(xi) else np.zeros((0, 2), np.int64),
                     shift, np.column_stack([xi, xj]) if len(xi) else np.zeros((0, 2), np.int64), mass_u, size_u,
                     np.array(wraps, np.int64).reshape(-1, 4))


# --------------------------------------------------------------------------------------------------------- percolation
@dataclass
class Cluster:
    units: np.ndarray
    mass: float
    rank: int                          # 0: finite; 1, 2, 3: periodic in that many independent directions
    cycles: np.ndarray                 # (k, 3) independent cycle shifts (a lattice basis, reduced)
    axes: tuple[bool, bool, bool]      # some cycle shift has a component along a, b, c

    @property
    def percolates(self) -> bool:
        return self.rank > 0

    def directions(self) -> str:
        names = [n for n, on in zip("xyz", self.axes, strict=True) if on]
        return "".join(names) or "none"


def _basis(vectors: list[np.ndarray]) -> np.ndarray:
    """Independent rows of integer vectors (by rank), small ones first."""
    if not vectors:
        return np.zeros((0, 3), np.int64)
    v = sorted({tuple(int(x) for x in r) for r in vectors}, key=lambda r: (sum(abs(x) for x in r), r))
    out: list[tuple] = []
    for r in v:
        if not any(r):
            continue
        if np.linalg.matrix_rank(np.array(out + [r], float)) > len(out):
            out.append(r)
        if len(out) == 3:
            break
    return np.array(out, np.int64).reshape(-1, 3)


def cluster_labels(g: UnitGraph) -> np.ndarray:
    """The cluster of each unit (connected components of the unit graph)."""
    return _components(g.n_units, g.edges[:, 0], g.edges[:, 1]) if g.n_units else np.zeros(0, np.int64)


def clusters(g: UnitGraph, labels: np.ndarray | None = None, only: np.ndarray | None = None) -> list[Cluster]:
    """Every cluster of units, largest mass first (ties: lowest unit), with its percolation. ``only``: cluster labels
    to describe (the others are left out; the gel point needs only the largest)."""
    n = g.n_units
    lab = cluster_labels(g) if labels is None else labels
    # the offset of each unit's copy along a spanning tree, then the cycle shifts of the edges off the tree
    e = g.edges
    off = continuous(n, e[:, 0], e[:, 1], g.shifts.astype(float), lab)
    c = np.rint(off[e[:, 0]] + g.shifts - off[e[:, 1]]).astype(np.int64) if len(e) else np.zeros((0, 3), np.int64)
    nz = np.flatnonzero(np.abs(c).sum(1) > 0)
    cyc: dict[int, list[np.ndarray]] = defaultdict(list)
    for k in nz.tolist():
        cyc[int(lab[e[k, 0]])].append(c[k])
    for row in g.self_wraps:
        cyc[int(lab[row[0]])].append(row[1:])
    mass = np.bincount(lab, weights=g.mass, minlength=lab.max() + 1 if n else 0)
    order = np.argsort(lab, kind="stable")
    bounds = np.searchsorted(lab[order], np.arange(len(mass) + 1))
    want = range(len(mass)) if only is None else [int(x) for x in np.unique(only)]
    out = []
    for k in want:
        u = order[bounds[k]:bounds[k + 1]]
        if not len(u):
            continue
        b = _basis(cyc.get(k, []))
        axes = tuple(bool(b[:, a].any()) for a in range(3)) if len(b) else (False, False, False)
        out.append(Cluster(u, float(mass[k]), len(b), b, axes))
    out.sort(key=lambda cl: (-cl.mass, int(cl.units.min())))
    return out


def largest(g: UnitGraph) -> tuple[Cluster | None, np.ndarray]:
    """The largest cluster (by mass; ties: lowest unit) with its percolation, and every cluster's mass."""
    if not g.n_units:
        return None, np.zeros(0)
    lab = cluster_labels(g)
    mass = np.bincount(lab, weights=g.mass)
    first = np.full(len(mass), g.n_units, np.int64)
    np.minimum.at(first, lab, np.arange(g.n_units))
    top = int(np.lexsort((first, -mass))[0])
    return clusters(g, lab, np.array([top]))[0], mass


# --------------------------------------------------------------------------------------------------------- reduction
@dataclass
class Reduction:
    """The elastically effective network of the percolating clusters (Scanlan–Case)."""
    junctions: np.ndarray              # unit indices
    functionality: np.ndarray          # paths per junction (aligned with ``junctions``)
    strands: list[tuple[int, int, tuple[int, int, int], list[int]]]   # (junction, junction, shift, interior units)
    primary_loops: list[list[int]]     # units of each primary loop (the junction it starts from first)
    secondary_loops: list[list[int]]   # interior units of each redundant strand (may be empty: a direct bond)
    dangling: np.ndarray               # units removed as dangling
    chains: list[list[int]]            # percolating chains with no junction on them (removed)
    components: int                    # connected pieces of the effective network

    @property
    def n_strands(self) -> int:
        return len(self.strands)

    @property
    def cycle_rank(self) -> int:
        """ξ = strands − junctions + components."""
        return self.n_strands - len(self.junctions) + self.components

    def effective_units(self) -> np.ndarray:
        s = set(self.junctions.tolist())
        for *_, inner in self.strands:
            s.update(inner)
        return np.array(sorted(s), np.int64)


def reduce_network(g: UnitGraph, units: np.ndarray | None = None) -> Reduction:
    """Scanlan–Case reduction of the units ``units`` (default: every percolating cluster)."""
    if units is None:
        units = np.concatenate([c.units for c in clusters(g) if c.percolates] or [np.zeros(0, np.int64)])
    keep = np.zeros(g.n_units, bool)
    keep[units] = True
    # edges: id -> [a, b, shift tuple, interior units]
    edges: dict[int, list] = {}
    inc: dict[int, set[int]] = defaultdict(set)
    nid = 0
    for (a, b), s in zip(g.edges.tolist(), g.shifts.tolist(), strict=True):
        if keep[a] and keep[b]:
            edges[nid] = [a, b, tuple(s), []]
            inc[a].add(nid)
            inc[b].add(nid)
            nid += 1
    for u, *s in g.self_wraps.tolist():
        if keep[u]:
            edges[nid] = [u, u, tuple(s), []]
            inc[u].add(nid)
            nid += 1
    alive = set(int(u) for u in units)
    primary, secondary, chains = [], [], []
    dangling: list[int] = []

    def remove(e):
        a, b, _, _ = edges.pop(e)
        inc[a].discard(e)
        inc[b].discard(e)

    def deg(u):
        return sum(2 if edges[e][0] == edges[e][1] else 1 for e in inc[u])

    def canon(e):
        a, b, s, _ = edges[e]
        if a < b or (a == b and tuple(s) >= tuple(-x for x in s)):
            return a, b, tuple(s)
        return b, a, tuple(-x for x in s)

    queue = set(alive)
    while queue:
        u = queue.pop()
        if u not in alive:
            continue
        # 1. primary loops on u
        for e in list(inc[u]):
            if e in edges and edges[e][0] == edges[e][1] == u and not any(edges[e][2]):
                primary.append([u] + edges[e][3])
                remove(e)
        # 2. parallel strands: one path per (neighbour, shift). Not at a unit with two strands: it is contracted
        # (two strands to the same copy of one neighbour make a ring through it, a primary loop of that neighbour)
        if deg(u) > 2:
            seen: dict[tuple, int] = {}
            for e in sorted(inc[u]):
                k = canon(e)
                if k in seen:
                    secondary.append(list(edges[e][3]))
                    other = edges[e][1] if edges[e][0] == u else edges[e][0]
                    remove(e)
                    queue.add(other)
                else:
                    seen[k] = e
        d = deg(u)
        if d <= 1:                                    # 3. dangling
            for e in list(inc[u]):
                a, b, _, inner = edges[e]
                other = b if a == u else a
                dangling.extend(inner)
                remove(e)
                queue.add(other)
            alive.discard(u)
            dangling.append(u)
        elif d == 2:                                  # 4. a strand unit: contract
            es = list(inc[u])
            if len(es) == 1:                          # a self-loop with a shift and nothing else: a chain
                e = es[0]
                chains.append([u] + edges[e][3])
                remove(e)
                alive.discard(u)
                continue
            e1, e2 = es
            a1, b1, s1, in1 = edges[e1]
            a2, b2, s2, in2 = edges[e2]
            # orient both away from u: e1 as (x, u, sx), e2 as (u, y, sy)
            if b1 == u:
                x, sx, ix = a1, np.array(s1), in1
            else:
                x, sx, ix = b1, -np.array(s1), in1[::-1]
            if a2 == u:
                y, sy, iy = b2, np.array(s2), in2
            else:
                y, sy, iy = a2, -np.array(s2), in2[::-1]
            remove(e1)
            remove(e2)
            alive.discard(u)
            edges[nid] = [x, y, tuple(int(v) for v in sx + sy), list(ix) + [u] + list(iy)]
            inc[x].add(nid)
            inc[y].add(nid)
            nid += 1
            queue.update((x, y))
    junctions = np.array(sorted(alive), np.int64)
    func = np.array([deg(u) for u in junctions], np.int64)
    strands = [(a, b, s, inner) for a, b, s, inner in edges.values()]
    comp = 0
    if len(junctions):
        idx = {u: k for k, u in enumerate(junctions.tolist())}
        ii = [idx[a] for a, b, *_ in strands]
        jj = [idx[b] for a, b, *_ in strands]
        comp = int(len(np.unique(_components(len(junctions), np.array(ii, np.int64), np.array(jj, np.int64)))))
    return Reduction(junctions, func, strands, primary, secondary, np.array(sorted(set(dangling)), np.int64), chains,
                     comp)


# --------------------------------------------------------------------------------------------------------- gelation
def weight_average(masses: np.ndarray, exclude_largest: bool = True) -> float:
    """Σm² / Σm over clusters (mass-weighted mean cluster mass), without the largest cluster when asked."""
    m = np.sort(np.asarray(masses, float))[::-1]
    if exclude_largest:
        m = m[1:]
    return float((m ** 2).sum() / m.sum()) if len(m) and m.sum() > 0 else 0.0


def flory_stockmayer(f_a: float, f_b: float, ratio: float = 1.0) -> dict:
    """Flory–Stockmayer gel point of A_fa + B_fb with ``ratio`` = A groups / B groups (≤ 1: A is limiting).
    Ideal: equal reactivity, no intramolecular loops before the gel point. Returns the critical conversions of the
    A groups and of the B groups (p_A p_B = 1 / ((f_a − 1)(f_b − 1)), p_B = r p_A)."""
    if f_a <= 1 or f_b <= 1 or ratio <= 0:
        raise ValueError("functionalities must exceed 1 and the ratio be positive")
    alpha = 1.0 / ((f_a - 1.0) * (f_b - 1.0))
    p_a = float(np.sqrt(alpha / ratio))
    return {"p_A": p_a, "p_B": float(ratio * p_a), "alpha_c": alpha,
            "assumptions": "equal reactivity of all groups, no loops before the gel point (Flory 1941; "
                           "Stockmayer 1943)"}


def crosslink_density(n_strands: int, volume_A3: float) -> float:
    """Strands per volume in mol/m³."""
    return n_strands / AVOGADRO / (volume_A3 * A3_TO_M3)
