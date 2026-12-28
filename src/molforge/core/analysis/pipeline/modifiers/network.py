"""Polymer and network modifiers (ADR-0026 §3): crosslink density, loops and dangling ends, the gel point, Rg, free
volume and bond-exchange events. The graph work is in ``pipeline/network.py``; its docstring defines units, image
shifts, percolation and the Scanlan–Case reduction.

Every result says where its bonds came from (``bonds from``: event log, bond dump, carried forward, data file) and
whether the percolation check could be made: it needs each bond's vector, from the frame's positions or from a bond
dump with ``dx dy dz`` (a cure's). A frame whose positions are the data file's (a ``TopologySource``) has no vectors
of its own.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .. import network as nw
from ..frame import Frame, Table
from ..pipeline import Modifier, register
from .trajectory import _Ranged, _time

AMU_PER_A3_TO_G_PER_CM3 = 1.66053906660
GROUP = "Polymer & Network"
ROLES = {0: "not in the infinite network", 1: "dangling", 2: "strand", 3: "junction", 4: "loop",
         5: "infinite chain without junctions"}


# --------------------------------------------------------------------------------------------------------- inputs
@dataclass
class NetworkInputs:
    graph: nw.UnitGraph
    vectors_from: str                  # "positions", "bond dump" or "" (no vectors: percolation unknown)
    bonds_from: str
    note: str = ""
    warning: str = ""


def _molecules(frame: Frame) -> np.ndarray:
    for c in ("mol0", "mol"):
        if c in frame.particles:
            return np.asarray(frame.particles[c], np.int64)
    raise ValueError("this frame has no molecule IDs: give the source the data file the run started from")


def network_inputs(frame: Frame) -> NetworkInputs:
    """The unit graph of a frame, with bond vectors from the bond dump when it has them, else from the positions
    (unless the positions are the data file's, standing in for a frame without its own)."""
    b = frame.bonds
    if b.source == "none":
        raise ValueError("this frame has no bonds (give the source a data file, bond dumps or the event log)")
    if frame.cell is None:
        raise ValueError("this frame has no cell")
    n = frame.n_atoms
    m = np.asarray(frame.cell.matrix, float)
    stale = bool(frame.attributes.get("positions"))
    vec, frm = None, ""
    if b.vectors is not None:
        vec = np.array(b.vectors, float)
        frm = "bond dump"
        missing = ~np.isfinite(vec).all(axis=1)
        if missing.any():
            if stale:
                vec, frm = None, ""
            else:
                vec[missing] = nw.bond_vectors(frame.positions, b.pairs[missing], m, frame.cell.pbc)
                frm = "bond dump and positions"
    elif not stale:
        vec = nw.bond_vectors(frame.positions, b.pairs, m, frame.cell.pbc)
        frm = "positions"
    el = frame.particles.get("element")
    lone = None if el is None else np.asarray(el).astype(str) == "H"
    mass = frame.particles.get("mass")
    g = nw.unit_graph(n, b.pairs, vec if vec is not None else np.zeros((len(b.pairs), 3)), m, _molecules(frame),
                      None if mass is None else np.asarray(mass, float), lone,
                      positions=None if (stale or vec is None) else frame.positions)
    src = b.source + (f" (step {b.source_step})" if b.source_step is not None and b.source_step != frame.timestep
                      else "")
    warn = ""
    top = float(g.size.max() / n) if g.n_units and n else 0.0
    if top > 0.5 and len(b.pairs):
        warn = (f"one unit holds {100 * top:.0f} % of the atoms: the molecule IDs look like those of a cured network, "
                "not its precursors. Give the source the data file the cure started from (units=...)")
    return NetworkInputs(g, frm, src, b.note, warn)


def _percolation_text(cl: nw.Cluster | None, known: bool) -> str:
    if not known:
        return "unknown: no bond vectors (a bond dump with dx dy dz, or a frame with positions, is needed)"
    if cl is None or not cl.percolates:
        return "no cluster percolates"
    return f"percolates ({cl.rank}-periodic, along {cl.directions()})"


@dataclass
class _Analysis:
    inputs: NetworkInputs
    clusters: list
    percolating: list
    reduction: nw.Reduction | None


def analyse(frame: Frame) -> _Analysis:
    inp = network_inputs(frame)
    cl = nw.clusters(inp.graph)
    known = bool(inp.vectors_from)
    perc = [c for c in cl if c.percolates] if known else []
    red = nw.reduce_network(inp.graph, np.concatenate([c.units for c in perc])) if perc else None
    return _Analysis(inp, cl, perc, red)


def _roles(a: _Analysis) -> np.ndarray:
    """Per unit: ROLES codes."""
    g = a.inputs.graph
    role = np.zeros(g.n_units, np.int64)
    if a.reduction is None:
        return role
    r = a.reduction
    for c in a.percolating:
        role[c.units] = 4                   # what is not junction, strand or dangling is in a loop
    role[r.dangling] = 1
    for *_, inner in r.strands:
        role[inner] = 2
    role[r.junctions] = 3
    for ch in r.chains:
        role[ch] = 5
    return role


def _chemical_junctions(g: nw.UnitGraph) -> int:
    """Units bonded to at least three other units (or copies): the junctions before any reduction."""
    if not len(g.edges):
        return 0
    k = np.column_stack([g.edges, g.shifts])
    k = np.vstack([k, np.column_stack([g.edges[:, ::-1], -g.shifts])])
    k = np.unique(k, axis=0)
    d = np.bincount(k[:, 0], minlength=g.n_units)
    return int((d >= 3).sum())


# --------------------------------------------------------------------------------------------------------- per frame
@register
@dataclass
class CrosslinkDensity(Modifier):
    """Elastically effective crosslink density (ADR-0026 §3): ν = effective strands per volume (mol/m³), the
    quantity DMA gives from the rubbery plateau (ν = E′/3RT, affine), and M_c = ρ/ν. Junctions are units with at
    least three independent paths to the infinite network after dangling ends are pruned and loops removed
    (Scanlan–Case); see ``pipeline/network.py``. Beside it: the chemical junctions (units bonded to three or more
    others, before the reduction) and, from the event log, the reactions. Writes the per-atom columns ``unit`` and
    ``network_role`` (0 outside the infinite network, 1 dangling, 2 strand, 3 junction, 4 loop, 5 a chain without
    junctions)."""
    cites = ('scipy',)   # the libraries it runs, for core.citations
    title = "Crosslink density"
    group = GROUP

    def evaluate(self, frame: Frame, ctx) -> Frame:
        a = analyse(frame)
        g, r = a.inputs.graph, a.reduction
        vol = frame.cell.volume
        mass = float(g.mass.sum())
        rho = mass / vol * AMU_PER_A3_TO_G_PER_CM3                       # g/cm³
        n_s = r.n_strands if r else 0
        nu = nw.crosslink_density(n_s, vol)
        mc = (rho * 1000.0) / nu * 1000.0 if nu > 0 else float("nan")   # (kg/m³)/(mol/m³) = kg/mol -> g/mol
        eff = r.effective_units() if r else np.zeros(0, np.int64)
        frac = float(g.mass[eff].sum() / mass) if mass else 0.0
        role = _roles(a)
        frame.set("unit", g.unit_of_atom + 1)
        frame.set("network_role", role[g.unit_of_atom])
        f, cnt = (np.unique(r.functionality, return_counts=True) if r is not None and len(r.junctions)
                  else (np.zeros(0, np.int64), np.zeros(0, np.int64)))
        known = bool(a.inputs.vectors_from)
        top = a.percolating[0] if a.percolating else (a.clusters[0] if a.clusters else None)
        attrs = {"nu_mol_m3": nu, "Mc_g_mol": mc, "effective_junctions": int(len(r.junctions)) if r else 0,
                 "effective_strands": int(n_s), "effective_fraction": frac, "chemical_junctions":
                 _chemical_junctions(g), "units": int(g.n_units), "density_g_cm3": rho,
                 "percolation": _percolation_text(top, known)}
        if "reactions" in frame.attributes:
            attrs["reactions"] = int(frame.attributes["reactions"])
        frame.attributes.update(attrs)
        meta = {"definition": "nu = elastically effective strands / volume (Scanlan-Case: dangling ends pruned, "
                              "primary loops removed, parallel strands to one neighbour copy counted once, units "
                              "with fewer than three paths contracted into strands); Mc = density / nu",
                "units": "precursor molecules of the starting data file (a lone hydrogen moved by a reaction joins "
                         "the unit it is bonded to)",
                "bonds from": a.inputs.bonds_from, "bond vectors from": a.inputs.vectors_from or "none",
                "percolation": attrs["percolation"]}
        if a.inputs.note:
            meta["event log check"] = a.inputs.note
        if a.inputs.warning:
            meta["warning"] = a.inputs.warning
            frame.attributes["network_warning"] = a.inputs.warning
        frame.tables["network"] = Table("network", {k: np.array([v]) for k, v in attrs.items() if k != "percolation"},
                                        {"nu_mol_m3": "mol/m³", "Mc_g_mol": "g/mol", "density_g_cm3": "g/cm³"}, meta)
        frame.tables["functionality"] = Table("functionality", {"f": f, "junctions": cnt}, {}, meta)
        return frame


@register
@dataclass
class LoopsAndDanglingEnds(Modifier):
    """Network defects from the Scanlan–Case reduction (ADR-0026 §3): primary loops (a strand from a unit back to
    its own copy), secondary loops (extra strands to the same copy of one neighbour), dangling units, chains with
    no junction, each counted once, with mass fractions and the cycle rank ξ = strands − junctions + components."""
    cites = ('scipy',)   # the libraries it runs, for core.citations
    title = "Loops and dangling ends"
    group = GROUP

    def evaluate(self, frame: Frame, ctx) -> Frame:
        a = analyse(frame)
        g, r = a.inputs.graph, a.reduction
        mass = float(g.mass.sum()) or 1.0
        if r is None:
            vals = {"primary_loops": 0, "secondary_loops": 0, "dangling_units": 0, "dangling_fraction": 0.0,
                    "loop_fraction": 0.0, "cycle_rank": 0, "infinite_chains": 0}
        else:
            loop_units = sorted({u for lp in r.primary_loops for u in lp[1:]} | {u for lp in r.secondary_loops
                                                                                  for u in lp})
            vals = {"primary_loops": len(r.primary_loops), "secondary_loops": len(r.secondary_loops),
                    "dangling_units": int(len(r.dangling)),
                    "dangling_fraction": float(g.mass[r.dangling].sum() / mass),
                    "loop_fraction": float(g.mass[loop_units].sum() / mass) if loop_units else 0.0,
                    "cycle_rank": int(r.cycle_rank), "infinite_chains": len(r.chains)}
        known = bool(a.inputs.vectors_from)
        top = a.percolating[0] if a.percolating else (a.clusters[0] if a.clusters else None)
        frame.attributes.update(vals)
        frame.attributes["percolation"] = _percolation_text(top, known)
        frame.tables["loops"] = Table("loops", {k: np.array([v]) for k, v in vals.items()}, {}, {
            "definition": "Scanlan-Case reduction of the percolating clusters; fractions are of the total mass",
            "bonds from": a.inputs.bonds_from, "percolation": frame.attributes["percolation"]})
        return frame


# --------------------------------------------------------------------------------------------------------- gel point
@register
@dataclass
class GelPoint(_Ranged):
    """The gel point of a cure (ADR-0026 §3): the peak, against conversion, of the weight-average cluster mass with
    the largest cluster left out (Σm²/Σm), with the conversion at which the largest cluster first percolates beside
    it, and Flory–Stockmayer's ideal prediction when the functionalities are given (``f_a``, ``f_b``, ``ratio`` =
    A groups / B groups; conversion is of the limiting groups). Conversion is the frame's ``conversion`` (from the
    event log, or the cure log's ``v_conversion``); without it, time is the axis. Needs bonds per frame."""
    cites = ('scipy',)   # the libraries it runs, for core.citations
    f_a: float = 0.0
    f_b: float = 0.0
    ratio: float = 1.0

    title = "Gel point"
    group = GROUP

    def compute(self, pipeline, index, progress=None, cancel=None) -> dict[str, Table]:
        rows = {k: [] for k in ("step", "time", "conversion", "mw_reduced", "largest_fraction", "gel_fraction",
                                "percolates")}
        unit_t, srcs = "step", set()
        for _, fr in self.frames(pipeline, index, progress, cancel):
            inp = network_inputs(fr)
            srcs.add(inp.bonds_from.split(" (")[0])
            top, masses = nw.largest(inp.graph)
            total = float(masses.sum()) or 1.0
            t, unit_t = _time(fr)
            rows["step"].append(int(fr.timestep or 0))
            rows["time"].append(t)
            rows["conversion"].append(float(fr.attributes.get("conversion", np.nan)))
            rows["mw_reduced"].append(nw.weight_average(masses))
            rows["largest_fraction"].append(top.mass / total if top else 0.0)
            if inp.vectors_from:
                perc = [c for c in nw.clusters(inp.graph) if c.percolates]
                rows["gel_fraction"].append(sum(c.mass for c in perc) / total)
                rows["percolates"].append(1 if top is not None and top.percolates else 0)
            else:
                rows["gel_fraction"].append(np.nan)
                rows["percolates"].append(-1)
        conv = np.array(rows["conversion"])
        x = conv if np.isfinite(conv).any() else np.array(rows["time"])
        xname = "conversion" if np.isfinite(conv).any() else f"time ({unit_t})"
        mw = np.array(rows["mw_reduced"])
        k = int(np.nanargmax(mw)) if len(mw) else 0
        meta = {"definition": "gel point = the frame where the weight-average cluster mass without the largest "
                              "cluster (sum m^2 / sum m) peaks; percolation = the largest cluster connects to its "
                              "own periodic image",
                "x axis": xname, "bonds from": ", ".join(sorted(srcs)), "frames": self.range_text(pipeline),
                f"gel point ({xname})": float(x[k]) if len(x) else float("nan"),
                "gel point step": rows["step"][k] if rows["step"] else None}
        perc = np.array(rows["percolates"])
        if (perc == 1).any():
            j = int(np.flatnonzero(perc == 1)[0])
            meta[f"percolation ({xname})"] = float(x[j])
            meta["percolation step"] = rows["step"][j]
        elif (perc == -1).all():
            meta["percolation"] = "unknown: no bond vectors in these frames"
        else:
            meta["percolation"] = "the largest cluster never percolates in these frames"
        if self.f_a > 0 and self.f_b > 0:
            fs = nw.flory_stockmayer(self.f_a, self.f_b, self.ratio)
            meta["Flory-Stockmayer p_c (limiting groups)"] = fs["p_A"] if self.ratio <= 1 else fs["p_B"]
            meta["Flory-Stockmayer assumptions"] = fs["assumptions"]
        cols = {"step": np.array(rows["step"]), "time_" + unit_t: np.array(rows["time"]), "conversion": conv,
                "mw_reduced": mw, "largest_fraction": np.array(rows["largest_fraction"]),
                "gel_fraction": np.array(rows["gel_fraction"]), "percolates": perc}
        return {"gelation": Table("gelation", cols, {"mw_reduced": "g/mol", "time_" + unit_t: unit_t}, meta)}


# --------------------------------------------------------------------------------------------------------- Rg
def whole(frame: Frame, atoms_group: np.ndarray) -> np.ndarray:
    """Positions with each group made whole: along the group's own bonds (minimum-image bond vectors) from its first
    atom, where the frame has bonds inside groups (atoms that the group's bonds do not reach keep their positions);
    else with the image flags; else the minimum image to the group's first atom."""
    if frame.attributes.get("positions"):
        raise ValueError("this frame's positions are the data file's: Rg needs a trajectory")
    pos = np.asarray(frame.positions, float)
    m = np.asarray(frame.cell.matrix, float)
    g = np.asarray(atoms_group, np.int64)
    p = frame.bonds.pairs
    inside = (g[p[:, 0]] == g[p[:, 1]]) & (g[p[:, 0]] >= 0) if len(p) else np.zeros(0, bool)
    if inside.any():
        d = nw.bond_vectors(pos, p[inside], m, frame.cell.pbc)
        lone = np.where(g >= 0, g, np.arange(len(g)) + g.max() + 1)
        return nw.continuous(len(pos), p[inside, 0], p[inside, 1], d, lone, pos.copy())
    if "image" in frame.particles and not frame.attributes.get("unwrapped"):
        return frame.unwrapped()
    _, first = np.unique(g, return_index=True)
    root = first[np.searchsorted(np.unique(g), g)]
    return pos[root] + nw.minimum_image(pos - pos[root], m, frame.cell.pbc)


def _rg(pos: np.ndarray, mass: np.ndarray, groups: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Mass-weighted Rg per group: (group labels, Rg, atom count)."""
    lab, inv, cnt = np.unique(groups, return_inverse=True, return_counts=True)
    M = np.bincount(inv, weights=mass)
    cm = np.column_stack([np.bincount(inv, weights=mass * pos[:, k]) for k in range(3)]) / M[:, None]
    d2 = ((pos - cm[inv]) ** 2).sum(1)
    rg = np.sqrt(np.bincount(inv, weights=mass * d2) / M)
    return lab, rg, cnt


@register
@dataclass
class RadiusOfGyration(_Ranged):
    """Mass-weighted radius of gyration (ADR-0026 §3), per molecule (``per="molecule"``, by the ``by`` column; the
    starting data file's molecules by default) or per elastically effective strand (``per="strand"``: the atoms of
    the units inside each strand). Molecules are made whole along their own bonds. Groups with fewer than
    ``min_atoms`` atoms are left out. Gives the mean and spread against time, the distribution over every frame, and
    each molecule's time-averaged Rg."""
    cites = ('scipy',)   # the libraries it runs, for core.citations
    per: str = "molecule"
    by: str = "mol0"
    min_atoms: int = 2
    bins: int = 50

    title = "Radius of gyration"
    group = GROUP

    def compute(self, pipeline, index, progress=None, cancel=None) -> dict[str, Table]:
        if self.per not in ("molecule", "strand"):
            raise ValueError(f"per {self.per!r}: 'molecule' or 'strand'")
        times, means, sds, ns, every, unit_t = [], [], [], [], [], "step"
        per_mol: dict = {}
        for _, fr in self.frames(pipeline, index, progress, cancel):
            mass = np.asarray(fr.particles.get("mass", np.ones(fr.n_atoms)), float)
            if self.per == "molecule":
                col = self.by if self.by in fr.particles else ("mol" if "mol" in fr.particles else None)
                if col is None:
                    raise ValueError(f"no per-atom column {self.by!r}")
                grp = np.asarray(fr.particles[col]).astype(np.int64)
            else:
                a = analyse(fr)
                if a.reduction is None:
                    raise ValueError("no percolating network in this frame: no strands")
                grp = np.full(fr.n_atoms, -1, np.int64)
                ua = a.inputs.graph.unit_of_atom
                for k, (*_, inner) in enumerate(a.reduction.strands):
                    if inner:
                        grp[np.isin(ua, inner)] = k
            pos = whole(fr, grp)
            keep = grp >= 0
            lab, rg, cnt = _rg(pos[keep], mass[keep], grp[keep])
            ok = cnt >= max(1, int(self.min_atoms))
            lab, rg, cnt = lab[ok], rg[ok], cnt[ok]
            t, unit_t = _time(fr)
            times.append(t)
            means.append(float(rg.mean()) if len(rg) else np.nan)
            sds.append(float(rg.std()) if len(rg) else np.nan)
            ns.append(int(len(rg)))
            every.append(rg)
            if self.per == "molecule":
                for g_, r_, c_ in zip(lab.tolist(), rg.tolist(), cnt.tolist(), strict=True):
                    s = per_mol.setdefault(g_, [0.0, 0, c_])
                    s[0] += r_
                    s[1] += 1
        allrg = np.concatenate(every) if every else np.zeros(0)
        hi = float(allrg.max()) if len(allrg) else 1.0
        hist, edges = np.histogram(allrg, bins=int(self.bins), range=(0.0, hi * 1.0001 or 1.0), density=True)
        meta = {"definition": "Rg = sqrt(sum m |r - r_cm|^2 / sum m) per group, positions made whole along the "
                              "group's bonds", "per": self.per, "frames": self.range_text(pipeline)}
        out = {"rg_time": Table("rg_time", {"time_" + unit_t: np.array(times), "rg_mean": np.array(means),
                                            "rg_sd": np.array(sds), "groups": np.array(ns)},
                                {"rg_mean": "Å", "rg_sd": "Å", "time_" + unit_t: unit_t}, meta),
               "rg_distribution": Table("rg_distribution", {"rg": 0.5 * (edges[1:] + edges[:-1]), "density": hist},
                                        {"rg": "Å", "density": "1/Å"}, meta)}
        if per_mol:
            ks = sorted(per_mol)
            out["rg_molecules"] = Table("rg_molecules", {
                self.by: np.array(ks), "atoms": np.array([per_mol[k][2] for k in ks]),
                "rg_mean": np.array([per_mol[k][0] / per_mol[k][1] for k in ks])}, {"rg_mean": "Å"}, meta)
        return out


# --------------------------------------------------------------------------------------------------------- free volume
# Bondi, J. Phys. Chem. 1964, 68, 441 (van der Waals radii, Å); B from Mantina et al., J. Phys. Chem. A 2009, 113,
# 5806 (Bondi gives none).
BONDI = {"H": 1.20, "He": 1.40, "Li": 1.82, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "Ne": 1.54, "Na": 2.27,
         "Mg": 1.73, "Si": 2.10, "P": 1.80, "S": 1.80, "Cl": 1.75, "Ar": 1.88, "K": 2.75, "Ni": 1.63, "Cu": 1.40,
         "Zn": 1.39, "Ga": 1.87, "As": 1.85, "Se": 1.90, "Br": 1.85, "Kr": 2.02, "Pd": 1.63, "Ag": 1.72, "Cd": 1.58,
         "In": 1.93, "Sn": 2.17, "Te": 2.06, "I": 1.98, "Xe": 2.16, "Pt": 1.72, "Au": 1.66, "Hg": 1.55, "Tl": 1.96,
         "Pb": 2.02, "U": 1.86}
MANTINA = {"B": 1.92}
RADII_SETS = {"bondi": {**BONDI, **MANTINA}}


def radii_for(frame: Frame, radii: str = "bondi") -> np.ndarray:
    table = RADII_SETS.get(radii)
    if table is None:
        raise ValueError(f"radii {radii!r}: one of {', '.join(RADII_SETS)}")
    el = frame.particles.get("element")
    if el is None:
        raise ValueError("free volume needs element symbols (give the source the data file)")
    el = np.asarray(el).astype(str)
    missing = sorted(set(el) - set(table))
    if missing:
        raise ValueError(f"no {radii} radius for {', '.join(missing)}: none is assumed")
    return np.array([table[e] for e in el])


def clearance(frame: Frame, radii: np.ndarray, spacing: float, reach: float) -> tuple[np.ndarray, tuple, float]:
    """On a grid of about ``spacing`` Å along each cell vector: the distance from each grid point to the nearest
    atom surface (distance minus the atom's radius), capped at ``reach``. Returns (clearance on the grid, grid
    shape, volume per grid point)."""
    import freud

    from ..neighbors import _standard
    cell = frame.cell
    m, _ = _standard(cell)
    lengths = np.linalg.norm(m, axis=1)
    shape = tuple(int(max(1, np.ceil(L / spacing))) for L in lengths)
    vol = abs(np.linalg.det(m))
    frac_a = (np.asarray(frame.positions, float) - cell.origin) @ np.linalg.inv(np.asarray(cell.matrix, float))
    frac_a -= np.floor(frac_a)
    box = freud.box.Box.from_matrix(m.T)
    pts = ((frac_a - 0.5) @ m).astype(np.float32)
    aabb = freud.locality.AABBQuery(box, pts)
    r_max = float(radii.max()) + reach
    axes = [(np.arange(n) + 0.5) / n for n in shape]
    gi, gj, gk = np.meshgrid(*axes, indexing="ij")
    gfrac = np.column_stack([gi.ravel(), gj.ravel(), gk.ravel()])
    out = np.full(len(gfrac), reach, float)
    expected = len(pts) / vol * 4.0 / 3.0 * np.pi * (r_max + 1e-3) ** 3
    chunk = int(np.clip(1_000_000 / max(expected, 1.0), 256, 500_000))
    for a in range(0, len(gfrac), chunk):
        q = gfrac[a:a + chunk]
        nl = aabb.query(((q - 0.5) @ m).astype(np.float32), {"r_max": r_max + 1e-3, "exclude_ii": False}
                        ).toNeighborList()
        qi = np.asarray(nl.query_point_indices, np.int64)
        pj = np.asarray(nl.point_indices, np.int64)
        d = frac_a[pj] - q[qi]
        d -= np.round(d)
        r = np.linalg.norm(d @ m, axis=1) - radii[pj]
        part = np.full(len(q), reach, float)
        np.minimum.at(part, qi, r)
        out[a:a + chunk] = part
    return out.reshape(shape), shape, vol / len(gfrac)


def cavities(free: np.ndarray, dv: float, pbc=(True, True, True)) -> np.ndarray:
    """Volumes (Å³) of the connected free regions of a boolean grid (face neighbours, joined across periodic
    faces)."""
    from scipy import ndimage
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    lab, n = ndimage.label(free)
    if n == 0:
        return np.zeros(0)
    a, b = [], []
    for ax in range(3):
        if not pbc[ax]:
            continue
        lo = np.take(lab, 0, axis=ax)
        hi = np.take(lab, -1, axis=ax)
        ok = (lo > 0) & (hi > 0)
        a.append(lo[ok])
        b.append(hi[ok])
    a = np.concatenate(a) if a else np.zeros(0, np.int64)
    b = np.concatenate(b) if b else np.zeros(0, np.int64)
    g = coo_matrix((np.ones(len(a)), (a - 1, b - 1)), shape=(n, n))
    _, comp = connected_components(g, directed=False)
    counts = np.bincount(lab[lab > 0] - 1, minlength=n)
    return np.bincount(comp, weights=counts) * dv


@register
@dataclass
class FreeVolume(_Ranged):
    """Fractional free volume by probe insertion on a grid (ADR-0026 §3). A grid point is free for a probe of
    radius r when no atom's centre is within (its radius + r); FFV(r) is the free fraction of the grid, scanned
    from 0 to ``probe_max`` Å. Radii: Bondi's van der Waals radii (``radii="bondi"``; B from Mantina et al.); no
    radius is assumed for an element outside the set. The cavity table is the size distribution of the connected
    free regions for the probe ``probe``. **Convergence:** the first frame is also computed at half the grid
    spacing (every frame with ``check_every_frame``), and a difference above 1 % of FFV is flagged. **Frames:** the
    mean over the chosen frames, with the standard error of the mean (frames taken as independent: choose ``every``
    so that they are). **Groups** (``group_steps``): frames are also averaged per window of that many timesteps
    (window k holds steps k·n+1 … (k+1)·n, the convention of a cooling scan's ``tg_density.dat``), labelled by
    ``group_values`` (the temperatures of a cooling scan); with ``group_second_half`` only the frames in the second
    half of each window count (the first half equilibrates at the new temperature)."""
    cites = ('freud', 'scipy')   # the libraries it runs, for core.citations
    spacing: float = 0.5
    probe: float = 0.0
    probe_max: float = 1.5
    probe_step: float = 0.1
    radii: str = "bondi"
    check_every_frame: bool = False
    group_steps: int = 0
    group_values: list[float] = field(default_factory=list)
    group_name: str = "T"
    group_second_half: bool = True
    cavity_bins: int = 40

    title = "Free volume"
    group = GROUP

    def compute(self, pipeline, index, progress=None, cancel=None) -> dict[str, Table]:
        probes = np.round(np.arange(0.0, self.probe_max + 1e-9, self.probe_step), 6)
        if self.probe not in probes:
            probes = np.sort(np.append(probes, self.probe))
        ffv, checks, cav_all, cav_frames, steps = [], [], [], 0, []
        for k, fr in self.frames(pipeline, index, progress, cancel):
            if fr.attributes.get("positions"):
                raise ValueError("this frame's positions are the data file's: free volume needs a trajectory")
            rad = radii_for(fr, self.radii)
            c, shape, dv = clearance(fr, rad, self.spacing, float(probes.max()) + 0.5)
            row = np.array([(c > p).mean() for p in probes])
            ffv.append(row)
            steps.append(int(fr.timestep or 0))
            if k == 0 or self.check_every_frame:
                c2, _, _ = clearance(fr, rad, self.spacing / 2.0, float(probes.max()) + 0.5)
                row2 = np.array([(c2 > p).mean() for p in probes])
                checks.append((row, row2))
            cav = cavities(c > self.probe, dv, fr.cell.pbc)
            cav_all.append(cav)
            cav_frames += 1
        ffv = np.array(ffv)
        mean = ffv.mean(axis=0)
        se = ffv.std(axis=0, ddof=1) / np.sqrt(len(ffv)) if len(ffv) > 1 else np.full(len(probes), np.nan)
        row, row2 = checks[0]
        diff = np.abs(row2 - row)
        rel = np.where(row2 > 0, diff / np.where(row2 > 0, row2, 1.0), 0.0)
        worst = max(float(np.max(np.where(r2 > 0, np.abs(r2 - r1) / np.where(r2 > 0, r2, 1.0), 0.0)))
                    for r1, r2 in checks)
        meta = {"definition": f"FFV(r) = fraction of grid points farther than (radius + r) from every atom centre; "
                              f"radii {self.radii} (Bondi 1964; B: Mantina 2009); grid spacing {self.spacing} Å",
                "probe": f"{self.probe} Å (cavities)", "frames": self.range_text(pipeline),
                "standard error": "of the mean over frames, taken as independent",
                "convergence": f"at half the grid spacing ({self.spacing / 2} Å) FFV changes by at most "
                               f"{100 * worst:.2f} % (relative)" + (" (every frame)" if self.check_every_frame
                                                                    else " (first frame)"),
                "converged": bool(worst <= 0.01)}
        if worst > 0.01:
            meta["warning"] = "FFV changes by more than 1 % at half the grid spacing: use a finer grid"
        allc = np.concatenate(cav_all) if cav_all else np.zeros(0)
        hi = float(allc.max()) if len(allc) else 1.0
        hist, edges = np.histogram(allc, bins=int(self.cavity_bins), range=(0.0, hi * 1.0001 or 1.0))
        tables = {
            "ffv": Table("ffv", {"probe": probes, "ffv": mean, "ffv_se": se, "ffv_half_spacing": row2,
                                 "relative_change": rel}, {"probe": "Å"}, meta),
            "cavities": Table("cavities", {"volume": 0.5 * (edges[1:] + edges[:-1]),
                                           "per_frame": hist / max(cav_frames, 1)}, {"volume": "Å³"},
                              {**meta, "cavities per frame": len(allc) / max(cav_frames, 1),
                               "mean cavity volume (Å³)": float(allc.mean()) if len(allc) else 0.0})}
        if self.group_steps > 0:
            tables["ffv_groups"] = self._groups(np.array(steps), ffv, probes, meta)
        return tables

    def _groups(self, steps: np.ndarray, ffv: np.ndarray, probes: np.ndarray, meta: dict) -> Table:
        n = int(self.group_steps)
        k = (steps - 1) // n
        pos = (steps - 1) - k * n                                 # 0 … n-1 within the window
        use = k >= 0
        if self.group_second_half:
            use &= pos >= n // 2
        j = int(np.flatnonzero(np.isclose(probes, self.probe))[0])
        ks = np.unique(k[use])
        rows = {"window": [], self.group_name: [], "frames": [], "ffv": [], "ffv_se": []}
        for w in ks.tolist():
            m = use & (k == w)
            x = ffv[m, j]
            rows["window"].append(w)
            rows[self.group_name].append(self.group_values[w] if w < len(self.group_values) else np.nan)
            rows["frames"].append(int(m.sum()))
            rows["ffv"].append(float(x.mean()))
            rows["ffv_se"].append(float(x.std(ddof=1) / np.sqrt(len(x))) if len(x) > 1 else np.nan)
        gm = {**meta, "groups": f"windows of {n} steps" + (", second half of each" if self.group_second_half else ""),
              "probe": f"{self.probe} Å"}
        return Table("ffv_groups", {k_: np.array(v) for k_, v in rows.items()}, {}, gm)


# --------------------------------------------------------------------------------------------------------- exchange
@register
@dataclass
class BondExchange(_Ranged):
    """Bond-exchange events (ADR-0026 §3), from the dynamic bonds of consecutive frames (bond dumps or the event
    log): an exchange is a formed dynamic bond that shares an atom with a bond broken in the same interval. Gives the
    events against time, the fraction of the first frame's dynamic bonds still intact with its KWW fit, and the
    partner changes per bond (swaps back not counted), the same definitions as the exchange protocol's report
    (``protocol/analysis.exchange_topology``). ``bond_types``: the dynamic bond types (1-based; empty: the source's
    ``dynamic_types``)."""
    bond_types: list[int] = field(default_factory=list)

    title = "Bond-exchange events"
    group = GROUP

    def compute(self, pipeline, index, progress=None, cancel=None) -> dict[str, Table]:
        from ....react import exchange as xc
        types = list(self.bond_types) or list(getattr(pipeline.source, "dynamic_types", None) or [])
        if not types:
            raise ValueError("give the dynamic bond types (or a source with dynamic_types)")
        frames, times, unit_t = [], [], "step"
        for _, fr in self.frames(pipeline, index, progress, cancel):
            b = fr.bonds
            ok = np.isin(b.types, types)
            ids = np.asarray(fr.particles["id"], np.int64) if "id" in fr.particles else np.arange(fr.n_atoms) + 1
            p = ids[b.pairs[ok]] if ok.any() else np.zeros((0, 2), np.int64)
            frames.append((int(fr.timestep or 0), {(int(min(a, c)), int(max(a, c))) for a, c in p.tolist()}))
            t, unit_t = _time(fr)
            times.append(t)
        if len(frames) < 2:
            raise ValueError("bond exchange needs at least two frames")
        dt_fs = None
        if unit_t == "ps" and frames[-1][0] != frames[0][0]:
            dt_fs = (times[-1] - times[0]) * 1000.0 / (frames[-1][0] - frames[0][0])
        top = xc.topological_relaxation(frames, dt_fs or 1.0)
        broken, formed, events = [0], [0], [0]
        for (_, a), (_, c) in zip(frames[:-1], frames[1:], strict=True):
            br_ = a - c
            fo = c - a
            atoms = {x for pr in br_ for x in pr}
            broken.append(len(br_))
            formed.append(len(fo))
            events.append(sum(1 for pr in fo if pr[0] in atoms or pr[1] in atoms))
        tps = np.array(top["time_ps"]) if dt_fs else np.array([s - frames[0][0] for s, _ in frames], float)
        span_ns = (tps[-1] - tps[0]) / 1000.0 if dt_fs else None
        n0 = top["n_bonds"]
        meta = {"definition": "exchange = a formed dynamic bond sharing an atom with a bond broken in the same "
                              "interval; intact = first frame's dynamic bonds still present; partner changes as in "
                              "the exchange protocol (swaps back not counted)",
                "dynamic bond types": ", ".join(map(str, types)), "dynamic bonds": n0,
                "snapshot interval": f"{top['snapshot_interval_ps']} ps" if dt_fs else "steps",
                "exchanges": int(sum(events)),
                "partner changes per bond (mean)": top["partner_changes_per_bond_mean"],
                "partner changes per bond per ns": top["partner_changes_per_bond_per_ns"],
                "frames": self.range_text(pipeline), "rate": xc.RATE_LABEL}
        if span_ns:
            meta["exchanges per bond per ns"] = sum(events) / max(n0, 1) / span_ns
        kww = top["kww"]
        for k in ("tau", "tau_se", "beta", "beta_se", "note"):
            if k in kww:
                meta[f"KWW {k}"] = kww[k]
        tcol = "time_ps" if dt_fs else "step"
        return {"exchange": Table("exchange", {tcol: tps, "fraction_intact": np.array(top["fraction_intact"]),
                                               "broken": np.array(broken), "formed": np.array(formed),
                                               "exchanges": np.array(events)}, {tcol: "ps" if dt_fs else "step"},
                                  meta)}
