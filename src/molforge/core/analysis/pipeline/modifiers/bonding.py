"""Bonds perceived from distances, and the molecules they make over time (ADR-0050 step A4).

A run on an ML potential (UMA, MACE) has no bond list: the model knows no topology, and bonds may form and break.
:class:`BondsFromDistances` perceives them in each frame with Open Babel's distance rule (``OBMol::ConnectTheDots``,
src/mol.cpp, read on master 9be528bcdb31, 2026-12-20): atoms i and j are bonded when

    0.4 Å <= d_ij <= r_i + r_j + 0.45 Å

with the covalent radii of Cordero et al. (Dalton Trans. 2008, 2832; ``ase.data.covalent_radii``, the same table
Open Babel's elementtable.h cites). Open Babel then removes the longest bonds of an atom above its maximum valence;
MolForge does not, since in a reactive run a briefly over-coordinated atom is part of what is measured. The frame's
bonds are labelled ``perceived (distance)``, so every bond-dependent result says where its bonds came from.

:class:`Species` counts the molecules (bonded clusters) of each formula over a range of frames: the reaction counting
of a reactive run, on whatever bonds the frames carry (perceived, or a topology).
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass

import numpy as np

from ..frame import Bonds, Frame, Table
from ..neighbors import Periodic
from ..pipeline import Modifier, register
from .trajectory import _Ranged, _time

PERCEIVED = "perceived (distance)"
TOLERANCE = 0.45          # Å, Open Babel's ConnectTheDots
MIN_DISTANCE = 0.4        # Å, the same


def _elements(frame: Frame) -> np.ndarray:
    col = frame.particles.get("element")
    if col is None:
        raise ValueError("bonds from distances need each atom's element: give the source a data file with masses, "
                         "or a dump with an element column")
    return np.asarray(col).astype(str)


def covalent_radii(symbols: np.ndarray) -> np.ndarray:
    """Cordero et al. (2008) covalent radii (Å) of ``symbols``, as ``ase.data`` lists them (carbon: the sp3 value)."""
    from ase.data import atomic_numbers
    from ase.data import covalent_radii as table
    try:
        return np.array([table[atomic_numbers[s]] for s in symbols], float)
    except KeyError as e:
        raise ValueError(f"no covalent radius for element {e.args[0]!r}") from None


def perceive(frame: Frame, tolerance: float = TOLERANCE, min_distance: float = MIN_DISTANCE) -> Bonds:
    """The bonds of ``frame`` by distance: ``min_distance <= d <= r_i + r_j + tolerance`` (minimum image in a
    periodic cell). Pairs ``i < j``, type 0, with their vectors."""
    sym = _elements(frame)
    rad = covalent_radii(sym)
    n = frame.n_atoms
    if n < 2:
        return Bonds(np.zeros((0, 2), np.int64), np.zeros(0, np.int32), PERCEIVED)
    present = np.unique(rad)
    r_max = float(2 * present.max() + tolerance)
    pos = np.asarray(frame.positions, float)
    ii, jj, vv = [], [], []
    if frame.cell is not None and np.asarray(frame.cell.pbc).any():
        per = Periodic(frame.cell, pos, r_max)
        for i, j, r in per.pairs(r_max, half=True):
            ok = (r <= rad[i] + rad[j] + tolerance) & (r >= min_distance)
            ii.append(i[ok])
            jj.append(j[ok])
            vv.append(per.delta(i[ok], j[ok]))
    else:
        from scipy.spatial import cKDTree
        pairs = cKDTree(pos).query_pairs(r_max, output_type="ndarray")
        if len(pairs):
            i, j = pairs[:, 0], pairs[:, 1]
            d = pos[j] - pos[i]
            r = np.linalg.norm(d, axis=1)
            ok = (r <= rad[i] + rad[j] + tolerance) & (r >= min_distance)
            ii, jj, vv = [i[ok]], [j[ok]], [d[ok]]
    if not ii:
        return Bonds(np.zeros((0, 2), np.int64), np.zeros(0, np.int32), PERCEIVED, vectors=np.zeros((0, 3)))
    i, j, v = np.concatenate(ii), np.concatenate(jj), np.concatenate(vv)
    swap = i > j
    i, j = np.where(swap, j, i), np.where(swap, i, j)
    v = np.where(swap[:, None], -v, v)
    order = np.lexsort((j, i))
    pairs = np.stack([i[order], j[order]], axis=1).astype(np.int64)
    note = f"Cordero 2008 covalent radii, d <= r_i + r_j + {tolerance:g} Å, d >= {min_distance:g} Å (Open Babel's rule)"
    return Bonds(pairs, np.zeros(len(pairs), np.int32), PERCEIVED, frame.attributes.get("timestep"), v[order], note)


def compare(found: Bonds, reference: Bonds) -> dict[str, int]:
    """How perceived bonds compare with a topology's: in both, only perceived, only in the topology."""
    a = {tuple(p) for p in np.asarray(found.pairs).tolist()}
    b = {tuple(p) for p in np.asarray(reference.pairs).tolist()}
    return {"matching": len(a & b), "extra": len(a - b), "missing": len(b - a)}


@register
@dataclass
class BondsFromDistances(Modifier):
    """Replaces the frame's bonds with bonds perceived from distances: ``min_distance <= d <= r_i + r_j +
    tolerance`` with Cordero et al. (2008) covalent radii (Open Babel's rule: tolerance 0.45 Å, minimum 0.4 Å). For
    runs without a bond list (ML potentials) or with bonds that change. When the frame had bonds from a topology, the
    attributes ``bonds matching``, ``bonds extra`` and ``bonds missing`` compare the two."""
    cites = ("cordero2008", "openbabel", "freud")
    tolerance: float = TOLERANCE
    min_distance: float = MIN_DISTANCE

    title = "Bonds from Distances"

    def evaluate(self, frame: Frame, ctx) -> Frame:
        found = perceive(frame, float(self.tolerance), float(self.min_distance))
        old = frame.bonds
        if old.source not in ("none", PERCEIVED):
            for k, v in compare(found, old).items():
                frame.attributes[f"bonds {k}"] = v
            frame.attributes["bonds compared with"] = old.source
        frame.bonds = found
        frame.attributes["bonds perceived"] = len(found)
        return frame


def formula(symbols) -> str:
    """Hill order: C first, then H, then the rest alphabetically; without carbon, all alphabetically."""
    c = Counter(symbols)
    keys = (["C", "H"] + sorted(k for k in c if k not in ("C", "H"))) if "C" in c else sorted(c)
    return "".join(f"{k}{c[k] if c[k] > 1 else ''}" for k in keys if k in c)


def molecules(frame: Frame) -> Counter:
    """Molecules (bonded clusters) by formula in ``frame``, from its bonds."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    if frame.bonds.source == "none":
        raise ValueError("this frame has no bonds: put Bonds from Distances before this modifier, or give the "
                         "source a data file")
    sym = _elements(frame)
    n = frame.n_atoms
    p = np.asarray(frame.bonds.pairs, np.int64).reshape(-1, 2)
    g = coo_matrix((np.ones(len(p)), (p[:, 0], p[:, 1])), shape=(n, n))
    _, lab = connected_components(g, directed=False)
    order = np.argsort(lab, kind="stable")
    cuts = np.flatnonzero(np.diff(lab[order])) + 1
    return Counter(formula(sym[grp]) for grp in np.split(order, cuts))


@register
@dataclass
class Species(_Ranged):
    """The molecules of each formula (bonded clusters, Hill order) in frames ``start:stop:every``: a ``species``
    table with the time, the number of molecules and one column per formula, and a ``changes`` table with the
    molecules formed and lost since the previous frame analysed. Uses the frames' bonds: put Bonds from Distances
    first for a run without a bond list. ``top``: formulas kept as columns, most frequent first (the rest summed
    in ``other``; 0 keeps all)."""
    cites = ("scipy",)
    top: int = 20

    title = "Molecules by Formula"

    def compute(self, pipeline, index, progress=None, cancel=None) -> dict[str, Table]:
        times, counts, source, unit = [], [], set(), "ps"
        for _k, fr in self.frames(pipeline, index, progress, cancel):
            t, unit = _time(fr)
            times.append(t)
            counts.append(molecules(fr))
            source.add(fr.bonds.source)
        total = Counter()
        for c in counts:
            total.update(c)
        names = [f for f, _ in total.most_common(self.top or None)]
        cols = {f"time ({unit})": np.array(times), "molecules": np.array([sum(c.values()) for c in counts])}
        for f in names:
            cols[f] = np.array([c.get(f, 0) for c in counts])
        rest = [f for f in total if f not in names]
        if rest:
            cols["other"] = np.array([sum(c.get(f, 0) for f in rest) for c in counts])
        formed = [0] + [sum((b - a).values()) for a, b in zip(counts, counts[1:], strict=False)]
        lost = [0] + [sum((a - b).values()) for a, b in zip(counts, counts[1:], strict=False)]
        meta = {"bonds": ", ".join(sorted(source)), "frames": self.range_text(pipeline),
                "formulas seen": len(total)}
        return {"species": Table("species", cols, {f"time ({unit})": unit}, meta),
                "changes": Table("changes", {f"time ({unit})": np.array(times), "formed": np.array(formed),
                                             "lost": np.array(lost)}, {f"time ({unit})": unit}, meta)}
