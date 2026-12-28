"""Bead trajectories and the distributions IBI matches (ADR-0054 §1, §3).

Bonded: bond lengths, angles and dihedrals by bead-type tuple, from the bead bond graph. Non-bonded: RDFs by
bead-type pair with the pairs closer than ``exclude`` bonds left out (2 = 1-2 and 1-3 pairs, matching LAMMPS's
``special_bonds lj 0 0 1`` in the CG runs). Boxes are orthogonal (the melts are NPT-iso).
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field

import numpy as np
from scipy.spatial import cKDTree

from .mapping import Beads


@dataclass
class Topo:
    """The bead topology: bonds, angles and dihedrals (bead indices) and their type keys."""
    bonds: np.ndarray
    angles: np.ndarray
    dihedrals: np.ndarray
    bond_keys: list[str]
    angle_keys: list[str]
    dihedral_keys: list[str]
    excluded: set = field(default_factory=set)       # (i, j), i < j, pairs left out of the RDFs


def _key(types, idx) -> str:
    t = [types[i] for i in idx]
    return "-".join(min(t, t[::-1]))


def _canon(idx):
    return tuple(idx) if tuple(idx) <= tuple(idx[::-1]) else tuple(idx[::-1])


def topology(beads: Beads, exclude: int = 2, dihedrals: bool = True) -> Topo:
    nbr = defaultdict(set)
    for i, j in beads.bonds:
        nbr[int(i)].add(int(j))
        nbr[int(j)].add(int(i))
    angles = set()
    for j in nbr:
        nb = sorted(nbr[j])
        for a in range(len(nb)):
            for b in range(a + 1, len(nb)):
                angles.add(_canon((nb[a], j, nb[b])))
    dih = set()
    if dihedrals:
        for j, k in beads.bonds:
            j, k = int(j), int(k)
            for i in nbr[j] - {k}:
                for l_ in nbr[k] - {j}:
                    if i != l_:
                        dih.add(_canon((i, j, k, l_)))
    angles = np.array(sorted(angles), np.int64).reshape(-1, 3)
    dih = np.array(sorted(dih), np.int64).reshape(-1, 4)
    excl = set()
    if exclude >= 1:
        excl |= {(min(int(i), int(j)), max(int(i), int(j))) for i, j in beads.bonds}
    if exclude >= 2:
        excl |= {(min(a[0], a[2]), max(a[0], a[2])) for a in angles.tolist()}
    if exclude >= 3:
        excl |= {(min(d[0], d[3]), max(d[0], d[3])) for d in dih.tolist()}
    t = beads.types
    return Topo(beads.bonds, angles, dih, [_key(t, b) for b in beads.bonds], [_key(t, a) for a in angles],
                [_key(t, d) for d in dih], excl)


# --------------------------------------------------------------------------------------------------- geometry
def _mic(d: np.ndarray, L: np.ndarray) -> np.ndarray:
    return d - L * np.round(d / L)


def bond_lengths(x, pairs, L):
    return np.linalg.norm(_mic(x[pairs[:, 1]] - x[pairs[:, 0]], L), axis=1)


def angle_values(x, tri, L):
    a = _mic(x[tri[:, 0]] - x[tri[:, 1]], L)
    b = _mic(x[tri[:, 2]] - x[tri[:, 1]], L)
    c = np.einsum("ij,ij->i", a, b) / (np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1))
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def dihedral_values(x, q, L):
    b0 = _mic(x[q[:, 1]] - x[q[:, 0]], L)
    b1 = _mic(x[q[:, 2]] - x[q[:, 1]], L)
    b2 = _mic(x[q[:, 3]] - x[q[:, 2]], L)
    n1 = np.cross(b0, b1)
    n2 = np.cross(b1, b2)
    m1 = np.cross(n1, b1 / np.linalg.norm(b1, axis=1)[:, None])
    xx = np.einsum("ij,ij->i", n1, n2)
    yy = np.einsum("ij,ij->i", m1, n2)
    return -np.degrees(np.arctan2(yy, xx))        # IUPAC sign, trans = 180, as LAMMPS


# --------------------------------------------------------------------------------------------------- histograms
@dataclass
class Dist:
    """Accumulated histograms: name -> (bin centres, counts)."""
    bonds: dict = field(default_factory=dict)
    angles: dict = field(default_factory=dict)
    dihedrals: dict = field(default_factory=dict)
    rdf: dict = field(default_factory=dict)
    frames: int = 0
    volume: float = 0.0          # mean box volume, Å³

    def to_json(self) -> dict:
        def pack(d):
            return {k: [v[0].tolist(), v[1].tolist()] for k, v in d.items()}
        return {"bonds": pack(self.bonds), "angles": pack(self.angles), "dihedrals": pack(self.dihedrals),
                "rdf": pack(self.rdf), "frames": self.frames, "volume": self.volume}

    @classmethod
    def from_json(cls, d) -> Dist:
        def unpack(x):
            return {k: (np.asarray(v[0]), np.asarray(v[1])) for k, v in x.items()}
        return cls(unpack(d["bonds"]), unpack(d["angles"]), unpack(d["dihedrals"]), unpack(d["rdf"]),
                   d["frames"], d["volume"])


@dataclass
class Grids:
    bond: tuple = (0.0, 12.0, 0.02)        # Å
    angle: tuple = (0.0, 180.0, 1.0)       # degrees
    dihedral: tuple = (-180.0, 180.0, 2.0)
    rdf: tuple = (0.0, 15.0, 0.05)         # Å, the pair cutoff


def _edges(g):
    lo, hi, w = g
    return np.arange(lo, hi + 0.5 * w, w)


class Accumulator:
    """Adds bead frames up into histograms; ``result()`` gives normalised densities and g(r)."""

    def __init__(self, beads: Beads, topo: Topo, grids: Grids | None = None):
        self.beads, self.topo, self.g = beads, topo, grids or Grids()
        self.types = np.array(beads.types)
        self.names = beads.type_names()
        self.h: dict = {"bonds": {}, "angles": {}, "dihedrals": {}, "rdf": {}}
        self.frames, self.vol = 0, 0.0
        self._excl = None
        if topo.excluded:
            e = np.array(sorted(topo.excluded), np.int64)
            self._excl = e[:, 0] * beads.n + e[:, 1]

    def _add(self, kind, key, values, grid):
        ed = _edges(grid)
        c, _ = np.histogram(values, ed)
        if key in self.h[kind]:
            self.h[kind][key] += c
        else:
            self.h[kind][key] = c.astype(float)

    def add(self, x: np.ndarray, L: np.ndarray) -> None:
        L = np.asarray(L, float)
        t = self.topo
        for kind, idx, keys, fn, grid in (("bonds", t.bonds, t.bond_keys, bond_lengths, self.g.bond),
                                          ("angles", t.angles, t.angle_keys, angle_values, self.g.angle),
                                          ("dihedrals", t.dihedrals, t.dihedral_keys, dihedral_values,
                                           self.g.dihedral)):
            if not len(idx):
                continue
            v = fn(x, idx, L)
            keys = np.array(keys)
            for k in np.unique(keys):
                self._add(kind, str(k), v[keys == k], grid)
        rc = self.g.rdf[1]
        xw = np.mod(x, L)
        tree = cKDTree(xw, boxsize=L)
        pairs = tree.query_pairs(rc, output_type="ndarray")
        if len(pairs):
            if self._excl is not None:
                code = np.minimum(pairs[:, 0], pairs[:, 1]) * self.beads.n + np.maximum(pairs[:, 0], pairs[:, 1])
                pairs = pairs[~np.isin(code, self._excl)]
            d = np.linalg.norm(_mic(xw[pairs[:, 1]] - xw[pairs[:, 0]], L), axis=1)
            ta, tb = self.types[pairs[:, 0]], self.types[pairs[:, 1]]
            for ai, a in enumerate(self.names):
                for b in self.names[ai:]:
                    m = ((ta == a) & (tb == b)) | ((ta == b) & (tb == a))
                    self._add("rdf", f"{a}-{b}", d[m], self.g.rdf)
                    # per-frame normalisation needs the volume: keep a running sum of V weights
        self.frames += 1
        self.vol += float(np.prod(L))

    def result(self) -> Dist:
        out = Dist(frames=self.frames, volume=self.vol / max(self.frames, 1))
        for kind, grid in (("bonds", self.g.bond), ("angles", self.g.angle), ("dihedrals", self.g.dihedral)):
            ed = _edges(grid)
            c = 0.5 * (ed[1:] + ed[:-1])
            for k, h in self.h[kind].items():
                tot = h.sum() * grid[2]
                getattr(out, kind)[k] = (c, h / tot if tot else h)
        ed = _edges(self.g.rdf)
        c = 0.5 * (ed[1:] + ed[:-1])
        shell = 4.0 / 3.0 * np.pi * (ed[1:] ** 3 - ed[:-1] ** 3)
        V = out.volume
        n = {a: int((self.types == a).sum()) for a in self.names}
        for k, h in self.h["rdf"].items():
            a, b = k.split("-")
            npairs = n[a] * n[b] if a != b else n[a] * (n[a] - 1) / 2
            ideal = npairs / V * shell * self.frames
            out.rdf[k] = (c, h / ideal)
        return out


# --------------------------------------------------------------------------------------------------- frames
def bead_frames_from_dump(dump, data, beads: Beads, masses: np.ndarray, centre: str = "mass", every: int = 1,
                          start: int = 0, stop: int | None = None):
    """Yield (timestep, bead positions, box lengths) from an atomistic dump. Beads are made whole by minimum image
    within each bead, so image flags aren't needed (the bonded geometry and RDFs use minimum image too)."""
    from ..analysis.pipeline.sources import DumpSource
    src = DumpSource(str(dump), data=str(data))
    from .mapping import bead_positions
    n = len(src)
    for i in range(start, n if stop is None else min(stop, n), every):
        fr = src.frame(i)
        L = np.diag(fr.cell.matrix).copy()
        yield fr.timestep, bead_positions(beads, fr.positions, masses, centre, box=L), L


def overlap(a: tuple, b: tuple) -> float:
    """The overlap of two normalised distributions on the same grid, 1 − ½∫|p − q| (1 = identical)."""
    x, p = a
    _, q = b
    w = np.gradient(x)
    sp, sq = (p * w).sum(), (q * w).sum()
    if sp <= 0 or sq <= 0:
        return 0.0
    return float(1 - 0.5 * (np.abs(p / sp - q / sq) * w).sum())


def rdf_error(a: tuple, b: tuple, r_from: float = 0.0) -> float:
    """RMS difference of two g(r) over r ≥ r_from where either is above 0.01."""
    r, g1 = a
    _, g2 = b
    m = (r >= r_from) & ((g1 > 0.01) | (g2 > 0.01))
    return float(np.sqrt(np.mean((g1[m] - g2[m]) ** 2))) if m.any() else 0.0
