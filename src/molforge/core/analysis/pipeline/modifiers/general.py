"""General per-frame modifiers (ADR-0026 §3): select, assign colour, compute property, coordination, clusters."""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .. import expr
from ..frame import Frame, Table
from ..neighbors import Periodic, group_labels
from ..pipeline import Modifier, register

RESERVED = {"position", "id", "type", "image", "selection"}


@register
@dataclass
class Select(Modifier):
    """Select the atoms for which ``expression`` is true (``element == "O" and z > 20``, ``type in [1, 3]``).
    Writes the ``selection`` column; the modifiers below act on the selection where they have an *only selected*
    setting. ``invert``: select the others."""
    expression: str = ""
    invert: bool = False

    title = "Select"

    def evaluate(self, frame: Frame, ctx) -> Frame:
        v = expr.evaluate(self.expression, frame)
        sel = np.broadcast_to(np.asarray(v, bool), (frame.n_atoms,)).copy()
        if self.invert:
            sel = ~sel
        frame.set("selection", sel)
        frame.attributes["n_selected"] = int(sel.sum())
        return frame


def _rgb(text: str) -> np.ndarray:
    t = text.strip().lstrip("#")
    if len(t) == 3:
        t = "".join(c * 2 for c in t)
    if len(t) != 6:
        raise ValueError(f"colour {text!r}: write it as #RRGGBB")
    return np.array([int(t[k:k + 2], 16) for k in (0, 2, 4)], float) / 255.0


@register
@dataclass
class AssignColor(Modifier):
    """Colour the selected atoms (all atoms when nothing is selected). Writes the ``color`` column (RGB, 0–1); atoms
    not coloured by any modifier hold NaN there, which the viewport draws in its default colours. Like OVITO, the
    selection is cleared afterwards unless ``keep_selection``."""
    color: str = "#D55E00"
    keep_selection: bool = False

    title = "Assign colour"

    def evaluate(self, frame: Frame, ctx) -> Frame:
        rgb = _rgb(self.color)
        old = frame.particles.get("color")
        col = np.full((frame.n_atoms, 3), np.nan) if old is None else np.array(old, float)
        sel = frame.selection()
        col[sel] = rgb
        frame.set("color", col)
        if not self.keep_selection and "selection" in frame.particles:
            del frame.particles["selection"]
            frame.attributes.pop("n_selected", None)
        return frame


@register
@dataclass
class ComputeProperty(Modifier):
    """A new per-atom column ``name`` from an expression of the others (``sqrt(x**2 + y**2)``, ``charge * 2``).
    ``only_selected``: the others keep their old value (0 for a new column)."""
    name: str = "value"
    expression: str = "0"
    only_selected: bool = False

    title = "Compute property"

    def evaluate(self, frame: Frame, ctx) -> Frame:
        if not self.name.isidentifier() or self.name in RESERVED or self.name in ("x", "y", "z"):
            raise ValueError(f"property name {self.name!r}: a new name, letters, digits and _ (not "
                             f"{', '.join(sorted(RESERVED | {'x', 'y', 'z'}))})")
        v = np.broadcast_to(np.asarray(expr.evaluate(self.expression, frame), float), (frame.n_atoms,))
        if self.only_selected:
            old = frame.particles.get(self.name)
            out = np.zeros(frame.n_atoms) if old is None else np.array(old, float)
            sel = frame.selection()
            out[sel] = v[sel]
        else:
            out = v.copy()
        frame.set(self.name, out)
        return frame


@register
@dataclass
class Coordination(Modifier):
    """The number of neighbours within ``cutoff`` (Å) of each atom (``r <= cutoff``, minimum image), written to the
    ``coordination`` column. ``neighbors``: count only neighbours whose ``by`` column is one of these (e.g.
    ``["O"]`` with ``by="element"``); empty counts every atom. ``only_selected``: only the selected atoms are
    counted as neighbours."""
    cites = ('freud',)   # the libraries it runs, for core.citations
    cutoff: float = 3.5
    by: str = "element"
    neighbors: list[str] = field(default_factory=list)
    only_selected: bool = False
    column: str = "coordination"

    title = "Coordination"

    def evaluate(self, frame: Frame, ctx) -> Frame:
        per = Periodic(frame.cell, frame.positions, self.cutoff)
        pts = np.ones(frame.n_atoms, bool)
        if self.neighbors:
            pts &= np.isin(group_labels(frame, self.by), [str(x) for x in self.neighbors])
        if self.only_selected:
            pts &= frame.selection()
        counts = np.zeros(frame.n_atoms, np.int64)
        for i, _j, _r in per.pairs(self.cutoff, points=np.flatnonzero(pts)):
            counts += np.bincount(i, minlength=frame.n_atoms)
        frame.set(self.column, counts)
        frame.attributes[f"mean {self.column}"] = float(counts.mean()) if len(counts) else 0.0
        return frame


@register
@dataclass
class Clusters(Modifier):
    """Clusters of atoms connected by bonds (``mode="bonds"``) or lying within ``cutoff`` Å of each other
    (``mode="cutoff"``). Writes the ``cluster`` column: 1 is the largest cluster, 2 the next…; with
    ``only_selected``, unselected atoms get 0 and take no part. Attaches a ``clusters`` table (size and mass of each)
    and the attributes ``n_clusters`` and ``largest_cluster``."""
    cites = ('freud', 'scipy')   # the libraries it runs, for core.citations
    mode: str = "bonds"
    cutoff: float = 1.9
    only_selected: bool = False

    title = "Clusters"

    def evaluate(self, frame: Frame, ctx) -> Frame:
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        n = frame.n_atoms
        member = frame.selection() if self.only_selected else np.ones(n, bool)
        if self.mode == "bonds":
            p = frame.bonds.pairs
            if not len(p) and frame.bonds.source == "none":
                raise ValueError("this frame has no bonds (give the source a data file, or use mode='cutoff')")
            i, j = (p[:, 0], p[:, 1]) if len(p) else (np.zeros(0, np.int64), np.zeros(0, np.int64))
        elif self.mode == "cutoff":
            per = Periodic(frame.cell, frame.positions, self.cutoff)
            ii, jj = [], []
            for a, b, _r in per.pairs(self.cutoff, query=np.flatnonzero(member), points=np.flatnonzero(member),
                                      half=True):
                ii.append(a)
                jj.append(b)
            i = np.concatenate(ii) if ii else np.zeros(0, np.int64)
            j = np.concatenate(jj) if jj else np.zeros(0, np.int64)
        else:
            raise ValueError(f"mode {self.mode!r}: 'bonds' or 'cutoff'")
        ok = member[i] & member[j]
        g = coo_matrix((np.ones(int(ok.sum())), (i[ok], j[ok])), shape=(n, n))
        _, raw = connected_components(g, directed=False)
        raw = np.where(member, raw, -1)
        labels, inverse, sizes = np.unique(raw[member], return_inverse=True, return_counts=True)
        # number clusters by size, largest first; ties by lowest atom index
        first = np.full(len(labels), n, np.int64)
        np.minimum.at(first, inverse, np.flatnonzero(member))
        order = np.lexsort((first, -sizes))
        rank = np.empty(len(labels), np.int64)
        rank[order] = np.arange(1, len(labels) + 1)
        cluster = np.zeros(n, np.int64)
        cluster[member] = rank[inverse]
        frame.set("cluster", cluster)
        size = sizes[order]
        cols = {"cluster": np.arange(1, len(labels) + 1), "n_atoms": size}
        units = {}
        if "mass" in frame.particles:
            cols["mass"] = np.bincount(cluster[member] - 1, weights=np.asarray(frame.particles["mass"])[member],
                                       minlength=len(labels))
            units["mass"] = "g/mol"
        frame.tables["clusters"] = Table("clusters", cols, units, {"mode": self.mode} | (
            {"cutoff": f"{self.cutoff} Å"} if self.mode == "cutoff" else {"bonds from": frame.bonds.source}))
        frame.attributes["n_clusters"] = int(len(labels))
        frame.attributes["largest_cluster"] = int(size[0]) if len(size) else 0
        return frame
