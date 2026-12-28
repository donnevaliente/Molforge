"""Stacking slabs (ADR-0035 §4): two or more slabs along z with chosen gaps, their lateral cells matched by surface
supercells within a strain the user accepts.

**Matching** (``match``): every surface supercell of each slab up to ``max_cells`` cells (the Hermite normal forms
[[a, b], [0, d]], 0 <= b < d, which give each sublattice once), Gauss-reduced; a set is a match when every slab's
supercell has the reference's (the first slab's) shape within ``max_strain``: the largest principal 2D Green-Lagrange
strain that takes that slab's reduced supercell onto the reference's (a metric comparison, so an in-plane rotation is
free). Matches are listed smallest area first, then smallest strain.

**Stacking** (``stack``): the first slab keeps its lateral cell; each other slab is put on its surface supercell and
strained onto the reference supercell (its strain reported), molecules moving rigidly with their centres, atoms of
extended solids with the cell; then each slab is placed above the previous one with its gap (top atom to bottom atom),
and ``vacuum`` above the last. A slab cleaved from a molecular crystal and typed per species (``cleave.assemble_slab``)
keeps its types: its molecules are copied whole. Other slabs come untyped, and the stack is then typed as a whole by a
force field that covers every layer.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..model.system import Cell, System


class LayerError(ValueError):
    pass


def _hnf(max_cells: int):
    for det in range(1, max_cells + 1):
        for a in range(1, det + 1):
            if det % a:
                continue
            d = det // a
            for b in range(d):
                yield np.array([[a, b], [0, d]])


def _reduce(V: np.ndarray) -> np.ndarray:
    u, v = V[0].copy(), V[1].copy()
    for _ in range(50):
        if np.linalg.norm(v) < np.linalg.norm(u):
            u, v = v, u
        mu = round(float(u @ v) / float(u @ u))
        if mu == 0:
            break
        v = v - mu * u
    if u[0] * v[1] - u[1] * v[0] < 0:
        v = -v
    if abs(u @ v) > 1e-9 and u @ v < 0 and np.linalg.norm(u + v) < np.linalg.norm(v) * (1 + 1e-9):
        v = u + v
    return np.array([u, v])


def strain_2d(V: np.ndarray, W: np.ndarray) -> float:
    """Largest principal 2D Green-Lagrange strain taking lattice ``V`` (rows) onto ``W`` (rows), rotation free."""
    Vi = np.linalg.inv(V)
    E = 0.5 * (Vi @ (W @ W.T) @ Vi.T - np.eye(2))
    return float(np.max(np.abs(np.linalg.eigvalsh(0.5 * (E + E.T)))))


@dataclass
class Match:
    matrices: list[list[list[int]]]     # per slab, rows of its supercell in its own surface vectors (reduced form)
    strains: list[float]                # per slab (the first 0)
    area_nm2: float
    cells: list[int]

    def text(self) -> str:
        return (f"{self.area_nm2:.3f} nm²: " + ", ".join(f"slab {k + 1} {m} ({c} cells, strain {100 * s:.2f} %)"
                                                         for k, (m, c, s) in enumerate(zip(self.matrices, self.cells,
                                                                                           self.strains))))


def lateral(s: System) -> np.ndarray:
    m = np.asarray(s.cell.matrix, float)
    if abs(m[2, 0]) > 1e-6 or abs(m[2, 1]) > 1e-6 or abs(m[0, 2]) > 1e-6 or abs(m[1, 2]) > 1e-6:
        raise LayerError(f"{s.name}: a slab's c must be along z and a, b in the xy plane (a cleaved slab is)")
    return m[:2, :2]


def match(slabs: list[System], max_strain: float = 0.02, max_cells: int = 12, keep: int = 5) -> list[Match]:
    """See the module text."""
    if len(slabs) < 2:
        raise LayerError("a stack needs at least two slabs")
    L = [lateral(s) for s in slabs]
    cands = []
    for Q in _hnf(max_cells):
        V = _reduce(Q @ L[0])
        cands.append((Q, V))
    out = []
    for Q0, V0 in cands:
        area0 = abs(np.linalg.det(V0))
        mats, strains, cells = [Q0], [0.0], [round(abs(np.linalg.det(Q0)))]
        ok = True
        for Lk in L[1:]:
            best = None
            ak = abs(np.linalg.det(Lk))
            n = round(area0 / ak)
            if n < 1 or n > max_cells or abs(n * ak - area0) / area0 > 2 * max_strain + 1e-9:
                ok = False
                break
            for Q in _hnf(n):
                if round(abs(np.linalg.det(Q))) != n:
                    continue
                V = _reduce(Q @ Lk)
                for W in (V, np.array([V[1], -V[0]])):      # the two ways to pair the reduced vectors
                    W = _reduce(W)
                    st = strain_2d(W, V0)
                    if best is None or st < best[0]:
                        best = (st, Q)
            if best is None or best[0] > max_strain:
                ok = False
                break
            mats.append(best[1])
            strains.append(best[0])
            cells.append(n)
        if ok:
            out.append(Match([m.tolist() for m in mats], strains, float(area0) / 100.0, cells))
    uniq: dict[tuple, Match] = {}
    for m in out:
        key = (round(m.area_nm2, 4), tuple(round(s, 5) for s in m.strains))
        uniq.setdefault(key, m)
    return sorted(uniq.values(), key=lambda m: (round(m.area_nm2, 3), max(m.strains)))[:keep]


def _onto(s: System, Q: np.ndarray, target: np.ndarray, name: str) -> tuple[System, float]:
    """``s`` on its surface supercell Q, strained onto the lateral cell ``target`` (2x2 rows, a along x)."""
    from .cleave import _apply_2d
    L = lateral(s)
    V = _reduce(np.asarray(Q) @ L)
    st = strain_2d(V, target)
    typed = "type" in s.atoms and len(s.types["atom"]) > 0
    if typed and "mol" not in s.atoms:
        raise LayerError(f"{s.name}: a typed slab is stacked by whole molecules; this one has none")
    # integer combination of s's own vectors giving V (V = R @ L)
    R = np.rint(V @ np.linalg.inv(L)).astype(int)
    if typed:
        big = _whole_molecules(s, R, name)
    else:
        extended = "crystal_species" not in s.atoms
        big = _apply_2d(s, R, extended)
    # strain onto the target: in-plane fractional coordinates of the supercell kept (molecules rigid)
    Vb = np.asarray(big.cell.matrix, float)[:2, :2]
    pos = big.positions.copy()
    groups = np.asarray(big.atoms["mol"]) if "mol" in big.atoms else np.arange(big.n_atoms)
    rigid = "crystal_species" in big.atoms or typed
    a = Vb[0] / np.linalg.norm(Vb[0])
    rot = np.array([a, [-a[1], a[0]]])
    if rigid:
        for g in np.unique(groups):
            idx = np.flatnonzero(groups == g)
            cen = pos[idx, :2].mean(axis=0)
            pos[idx, :2] = (cen @ np.linalg.inv(Vb)) @ target + (pos[idx, :2] - cen) @ rot.T
    else:
        pos[:, :2] = (pos[:, :2] @ np.linalg.inv(Vb)) @ target
    big.atoms["position"] = pos
    m = np.asarray(big.cell.matrix, float).copy()
    m[:2, :2] = target
    big.cell = Cell(m)
    big.name = name
    return big, st


def _whole_molecules(s: System, R: np.ndarray, name: str) -> System:
    """A typed molecular slab on the surface supercell R (rows of R in s's surface vectors): each molecule copied
    whole with its types (``replicate_molecule`` of the slab itself, then the copies outside the supercell dropped)."""
    L = lateral(s)
    V = R @ L
    Vi = np.linalg.inv(V)
    n = int(np.abs(R).sum()) + 1
    mol = np.asarray(s.atoms["mol"])
    shifts = [np.array([*(i * L[0] + j * L[1]), 0.0]) for i in range(-n, n + 1) for j in range(-n, n + 1)]
    big = System(name)
    big.meta = dict(s.meta)
    big.replicate_molecule(s, [s.positions + sh for sh in shifts])
    _, src = np.unique(mol, return_inverse=True)
    newmol = np.repeat(np.arange(len(shifts)), s.n_atoms) * (int(src.max()) + 1) + np.tile(src, len(shifts)) + 1
    big.atoms["mol"] = newmol
    keep = np.zeros(big.n_atoms, bool)
    for g in np.unique(newmol):
        idx = np.flatnonzero(newmol == g)
        f = big.positions[idx, :2].mean(axis=0) @ Vi
        if np.all(f >= -1e-9) and np.all(f < 1 - 1e-9):
            keep[idx] = True
    out = _subset(big, np.flatnonzero(keep))
    m = np.asarray(s.cell.matrix, float).copy()
    a = float(np.linalg.norm(V[0]))
    x = V[0] / a
    m[0] = [a, 0.0, 0.0]
    m[1] = [float(V[1] @ x), float(abs(V[0][0] * V[1][1] - V[0][1] * V[1][0]) / a), 0.0]
    # rotate positions so that V[0] lies along x
    rot = np.array([[x[0], x[1]], [-x[1], x[0]]])
    pos = out.positions.copy()
    pos[:, :2] = pos[:, :2] @ rot.T
    out.atoms["position"] = pos
    out.cell = Cell(m)
    out.name = name
    return out


def _subset(s: System, keep: np.ndarray) -> System:
    """The atoms ``keep`` of ``s`` with every topology term among them, types and all."""
    import copy as _copy
    out = _copy.deepcopy(s)
    keep = np.asarray(sorted(int(k) for k in keep))
    new = -np.ones(s.n_atoms, np.int64)
    new[keep] = np.arange(len(keep))
    for k, v in list(out.atoms.items()):
        out.atoms[k] = np.asarray(v)[keep]
    for kind, t in out.topology.items():
        if not len(t["atoms"]):
            continue
        a = np.asarray(t["atoms"])
        ok = np.all(new[a] >= 0, axis=1)
        for key in list(t.keys()):
            t[key] = np.asarray(t[key])[ok]
        t["atoms"] = new[np.asarray(t["atoms"])]
    return out


@dataclass
class StackResult:
    system: System
    strains: list[float]
    gaps: list[float]
    notes: list[str]


def stack(slabs: list[System], m: Match, gaps: list[float] | float = 3.0, vacuum: float = 30.0,
          name: str | None = None) -> StackResult:
    """The slabs on the match's supercells, the first slab's lateral cell kept, stacked along z (see the module
    text). ``gaps``: Å from each slab's top atom to the next slab's bottom atom (one value for every gap)."""
    if len(slabs) != len(m.matrices):
        raise LayerError(f"{len(slabs)} slabs, {len(m.matrices)} matrices in the match")
    g = [float(gaps)] * (len(slabs) - 1) if np.isscalar(gaps) else [float(x) for x in gaps]
    if len(g) != len(slabs) - 1:
        raise LayerError(f"{len(slabs)} slabs need {len(slabs) - 1} gaps")
    first = slabs[0]
    Q0 = np.asarray(m.matrices[0])
    L0 = lateral(first)
    V0 = _reduce(Q0 @ L0)
    a = float(np.linalg.norm(V0[0]))
    x = V0[0] / a
    target = np.array([[a, 0.0], [float(V0[1] @ x), float(abs(np.linalg.det(V0)) / a)]])
    parts, strains, notes = [], [], []
    for k, (s, Q) in enumerate(zip(slabs, m.matrices)):
        if k == 0 and np.array_equal(np.asarray(Q), np.eye(2, dtype=int)) and np.allclose(L0, target):
            parts.append(s.copy())
            strains.append(0.0)
            continue
        big, st = _onto(s, np.asarray(Q), target, f"{s.name}_layer{k + 1}")
        parts.append(big)
        strains.append(st)
        if st > 1e-6:
            notes.append(f"slab {k + 1} ({s.name}) strained {100 * st:.2f} % onto slab 1's cell")
    out = System(name or "_".join(s.name for s in slabs)[:60])
    typed = [p for p in parts if "type" in p.atoms and len(p.types["atom"])]
    if typed:
        from .packmol import combine_forcefields
        combine_forcefields(out, typed)
        if len(typed) != len(parts):
            notes.append("some layers are untyped: type the stack as a whole with a force field that covers every layer")
    z, mol_off = 0.0, 0
    for k, p in enumerate(parts):
        pos = p.positions.copy()
        pos[:, 2] += z - pos[:, 2].min()
        n0 = out.n_atoms
        out.replicate_molecule(p, [pos])
        pm = np.asarray(p.atoms["mol"]) if "mol" in p.atoms else np.ones(p.n_atoms, np.int64)
        _, pm = np.unique(pm, return_inverse=True)
        out.atoms["mol"][n0:] = pm + 1 + mol_off             # each layer's molecules keep their own ids
        mol_off += int(pm.max()) + 1
        z = float(pos[:, 2].max()) + (g[k] if k < len(g) else 0.0)
    top = float(out.positions[:, 2].max())
    out.cell = Cell(np.array([[target[0, 0], 0, 0], [target[1, 0], target[1, 1], 0], [0, 0, top + vacuum]]))
    out.meta["layers"] = {"slabs": [s.name for s in slabs], "matrices": m.matrices, "strains": strains, "gaps_A": g,
                          "vacuum_A": vacuum, "area_nm2": m.area_nm2}
    out.meta["slab"] = {"route": "layers", "thickness_A": top}
    return StackResult(out, strains, g, notes)

