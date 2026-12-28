"""Networks with known answers for the network modifiers (ADR-0026 §3; docs/phase4.md §3), built atom by atom.

Each builder returns ``(positions, bonds, molecule, L)``: a cubic box of edge L, bonds as atom-index pairs, and the
molecule ID of each atom (the units of the unit graph).
"""
from __future__ import annotations

import numpy as np

A = 10.0     # diamond cell edge, Å


def diamond(a: float = A, cut: bool = False, primary_loop: bool = False, secondary_loop: bool = False,
            pendant: bool = False):
    """A periodic diamond network: 8 junction atoms (f = 4) in the conventional cell and 16 two-atom strand units
    along the bonds. ``cut``: strand 0 is broken in the middle (two dangling ends; its junctions drop to f = 3).
    ``primary_loop``: a three-unit ring from junction 0 back to itself. ``secondary_loop``: a second strand alongside
    strand 1 (same two junctions, same image). ``pendant``: a three-unit chain hanging from junction 0."""
    fcc = np.array([[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0]])
    sites = np.vstack([fcc, fcc + .25]) * a                  # 0-3 sublattice A, 4-7 sublattice B
    pos = [p for p in sites]
    mol = list(range(1, 9))
    bonds = []
    nxt = 9
    dirs = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) * a / 4
    k = 0
    for ia in range(4):
        for d in dirs:
            target = (sites[ia] + d) % a
            ib = 4 + int(np.argmin(np.linalg.norm(((sites[4:] - target + a / 2) % a) - a / 2, axis=1)))
            reps = 2 if (secondary_loop and k == 1) else 1
            for r in range(reps):
                off = np.array([0.3, -0.3, 0.0]) * r
                s1 = (sites[ia] + d / 3 + off) % a
                s2 = (sites[ia] + 2 * d / 3 + off) % a
                n1, n2 = len(pos), len(pos) + 1
                pos += [s1, s2]
                mol += [nxt, nxt]
                nxt += 1
                bonds += [(ia, n1), (n2, ib)]
                if not (cut and k == 0):
                    bonds.append((n1, n2))
            k += 1
    if primary_loop:
        c = sites[0]
        ring = [c + np.array([1.2, 0, 0]), c + np.array([1.8, 1.2, 0]), c + np.array([0.6, 1.5, 0])]
        ids = list(range(len(pos), len(pos) + 3))
        pos += [p % a for p in ring]
        mol += [nxt, nxt + 1, nxt + 2]
        nxt += 3
        bonds += [(0, ids[0]), (ids[0], ids[1]), (ids[1], ids[2]), (ids[2], 0)]
    if pendant:
        c = sites[0]
        ids = list(range(len(pos), len(pos) + 3))
        pos += [(c + np.array([0, 0, 1.4 * (m + 1)])) % a for m in range(3)]
        mol += [nxt, nxt + 1, nxt + 2]
        nxt += 3
        bonds += [(0, ids[0]), (ids[0], ids[1]), (ids[1], ids[2])]
    return np.array(pos), np.array(bonds, np.int64), np.array(mol, np.int64), a


def chain(n: int = 20, L: float = 30.0, wrap: bool = True, one_molecule: bool = False):
    """``n`` atoms in a line along x. ``wrap``: the last bonds to the first through the box (an infinite chain);
    otherwise the chain is a closed ring of radius 4 Å inside the box. ``one_molecule``: all atoms share one
    molecule ID (one unit that wraps onto itself), else each atom is its own unit."""
    if wrap:
        pos = np.column_stack([np.arange(n) * L / n, np.full(n, L / 2), np.full(n, L / 2)])
    else:
        t = 2 * np.pi * np.arange(n) / n
        pos = np.column_stack([L / 2 + 4 * np.cos(t), L / 2 + 4 * np.sin(t), np.full(n, L / 2)])
    bonds = [(k, k + 1) for k in range(n - 1)] + [(n - 1, 0)]
    mol = np.ones(n, np.int64) if one_molecule else np.arange(1, n + 1)
    return pos, np.array(bonds, np.int64), mol, L


def ladder(n: int = 10, rows: int = 3, L: float = 30.0):
    """``rows`` parallel chains along x, each wrapping the box, joined to each other by rungs along y; nothing wraps
    in y or z. Each atom is its own unit."""
    pos, bonds = [], []
    for r in range(rows):
        base = len(pos)
        pos += [[k * L / n, 5.0 + 1.5 * r, L / 2] for k in range(n)]
        bonds += [(base + k, base + (k + 1) % n) for k in range(n)]
        if r:
            bonds += [(base - n + k, base + k) for k in range(0, n, 2)]
    return np.array(pos), np.array(bonds, np.int64), np.arange(1, len(pos) + 1), L
