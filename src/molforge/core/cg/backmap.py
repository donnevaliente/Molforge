"""Backmapping (ADR-0054 §4): a coarse-grained melt rebuilt as atoms, so a big, equilibrated CG melt becomes an
atomistic starting structure.

The route, for linear chains of repeat units of one or more beads (one bead per isoprene unit; PS 2:1, a backbone
and a phenyl bead per styrene unit):

1. **Topology.** The atomistic chain the CG model was fitted on is extended to the CG chain length by repeating one
   of its interior units between its own two end units. Types, charges and bonded terms are the atomistic run's,
   so the backmapped melt uses the same force field with no new parameters. Every interior unit of the source chain
   must have the same atom types and charges (true for chains built from one repeat unit).
2. **Placement.** Fragments come from the atomistic run's frames: each unit's atoms in a local frame set by its
   backbone bead and its two neighbours' (end units: the end bead and the next two). For each CG unit the fragment
   whose geometry is nearest is chosen (at random among the nearest few) and placed on the CG beads. The geometry
   is the two backbone bond lengths and the angle, plus, for units of several beads, the side beads' positions in
   the frame (so a PS fragment's ring lands on its phenyl bead).
3. **Relaxation** (``in.backmap``): the heavy atoms are held by springs at their placed positions while the bonded
   terms alone are minimised, the nonbonded terms are switched on with soft-core potentials (λ 0 → 1), and the
   production force field is minimised; the springs are then released in steps (1, 1/10, 1/100 of their strength)
   during NVT, then free NVT and NPT. Minimising without the springs lets a junction's torsion swing the rest of
   the chain about it (beads moved 6.5 Å in the first test, 2.3 Å when only the last minimisation was free).

Checks (``check``): the chains' size after relaxation against the CG melt (from the beads mapped back from the
atoms), the displacement of the beads, the bonded-term distributions against the atomistic run, and the density.
"""
from __future__ import annotations

import json
import re
import shutil
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .mapping import Beads, bead_positions, map_atoms

AMU_A3_TO_G_CM3 = 1.66053906660


class BackmapError(ValueError):
    pass


# ----------------------------------------------------------------------------------------------------- topology
@dataclass
class ChainTemplate:
    """One atomistic chain cut into units (beads), with each bonded term owned by its lowest unit."""
    unit_atoms: list[np.ndarray]           # rows of the source system, sorted, per unit along the chain
    element: np.ndarray                    # per source row
    type: np.ndarray
    charge: np.ndarray
    image: np.ndarray | None
    terms: dict                            # kind -> list of (owner unit, [(unit offset, rank)], type)
    interior: int                          # the repeated unit
    signature: list                        # per unit: tuple of atom types (for the ordering check)
    per: int = 1                           # beads per unit
    span: int = 1                          # the most units after its owner that a term reaches (PS dihedrals: 2)

    @property
    def n_units(self) -> int:
        return len(self.unit_atoms)


def _chain_order(beads: Beads, chain_beads: list[int], per: int = 1) -> list[int]:
    """The units of one chain in order from one end, a unit being the ``per`` consecutive beads of one mapping match
    (``map_atoms`` appends a match's beads together); unit ``k`` holds beads ``k*per .. k*per + per - 1``. With
    ``per`` 1 these are the beads themselves."""
    units = sorted({int(k) // per for k in chain_beads})
    uset = set(units)
    nb = defaultdict(set)
    for i, j in beads.bonds:
        ui, uj = int(i) // per, int(j) // per
        if ui in uset and ui != uj:
            nb[ui].add(uj)
            nb[uj].add(ui)
    if any(len(nb[k]) > 2 for k in units):
        raise BackmapError("backmapping handles linear chains of repeat units; this chain branches")
    ends = sorted(k for k in units if len(nb[k]) <= 1)
    if len(units) > 1 and len(ends) != 2:
        raise BackmapError("the source chain is not a linear chain of units")
    order = [ends[0]]
    seen = {ends[0]}
    while len(order) < len(units):
        nx = sorted(k for k in nb[order[-1]] if k not in seen)
        if not nx:
            raise BackmapError("the source chain's units are not connected")
        order.append(nx[0])
        seen.add(nx[0])
    return order


def _unit_atoms(beads: Beads, unit: int, per: int) -> np.ndarray:
    return np.sort(np.concatenate([beads.atoms[unit * per + q] for q in range(per)]))


def chain_template(system, beads: Beads, mol_id: int | None = None, per: int = 1) -> ChainTemplate:
    """Cut one chain of ``system`` (the first molecule, or ``mol_id``) into units of ``per`` beads and attach every
    bonded term to the lowest unit it touches."""
    mol = system.atoms["mol"]
    mol_id = int(mol[0]) if mol_id is None else int(mol_id)
    chain_beads = [k for k in range(beads.n) if int(beads.mol[k]) == mol_id]
    if len(chain_beads) % per:
        raise BackmapError(f"the source chain's {len(chain_beads)} beads don't split into units of {per}")
    pattern = [tuple(beads.types[u * per + q] for q in range(per)) for u in sorted({k // per for k in chain_beads})]
    if len(set(pattern)) != 1:
        raise BackmapError("backmapping needs every unit of the chain to have the same beads (one repeat unit)")
    if len(chain_beads) // per < 5:
        raise BackmapError("the source chain needs at least five units (two ends and three interior)")
    order = _chain_order(beads, chain_beads, per)
    unit_atoms = [_unit_atoms(beads, u, per) for u in order]
    unit_of = -np.ones(system.n_atoms, np.int64)
    rank_of = -np.ones(system.n_atoms, np.int64)
    for u, a in enumerate(unit_atoms):
        unit_of[a] = u
        rank_of[a] = np.arange(len(a))
    types = system.atoms["type"]
    charges = system.atoms.get("charge", np.zeros(system.n_atoms))
    sig = [tuple(int(t) for t in types[a]) for a in unit_atoms]
    n = len(unit_atoms)
    ref = n // 2
    for u in range(1, n - 1):
        if sig[u] != sig[ref] or not np.allclose(charges[unit_atoms[u]], charges[unit_atoms[ref]], atol=1e-6):
            raise BackmapError(f"the source chain's interior units differ (unit {u} against unit {ref}: atom "
                               "types or charges); backmapping repeats one interior unit")
    terms: dict = {}
    span = 1
    for kind, t in system.topology.items():
        rows = []
        for atoms, ty in zip(t["atoms"], t["type"]):
            us = unit_of[atoms]
            if (us < 0).any():
                if (us >= 0).any():
                    raise BackmapError(f"a {kind[:-1]} joins the chain to another molecule")
                continue
            own = int(us.min())
            span = max(span, int(us.max()) - own)
            rows.append((own, [(int(us[k]) - own, int(rank_of[atoms[k]])) for k in range(len(atoms))], int(ty)))
        terms[kind] = rows
    # the repeated unit: interior, and its terms reach only interior units (interior + span <= n - 2)
    interior = min(n // 2, n - 2 - span)
    if interior < 1:
        raise BackmapError(f"the source chain's {n} units are too few: its terms reach {span} units ahead, so it "
                           f"needs at least {span + 3}")
    img = system.atoms.get("image")
    return ChainTemplate(unit_atoms, system.atoms["element"], types, charges, img, terms, interior, sig, per, span)


def sources(tpl: ChainTemplate, units: int) -> list[int]:
    """Which source unit each new unit copies: the head, then the interior unit, then the source's last span + 1
    units (so every term that reaches the tail is the source's own)."""
    n, w = tpl.n_units, tpl.span
    if units < w + 3:
        raise BackmapError(f"backmapped chains need at least {w + 3} units")
    return [0] + [tpl.interior] * (units - 2 - w) + list(range(n - 1 - w, n))


@dataclass
class Chain:
    element: np.ndarray
    type: np.ndarray
    charge: np.ndarray
    unit: np.ndarray                     # unit index of each atom
    rank: np.ndarray                     # its rank within the unit
    src: list[int]                       # source unit of each unit
    topology: dict                       # kind -> (atoms (m, w) local rows, types)
    charge_shift: float                  # per interior atom, to keep the chain's charge


def extend(tpl: ChainTemplate, units: int) -> Chain:
    src = sources(tpl, units)
    start = np.cumsum([0] + [len(tpl.unit_atoms[s]) for s in src])
    el, ty, q, un, rk = [], [], [], [], []
    for j, s in enumerate(src):
        a = tpl.unit_atoms[s]
        el.append(tpl.element[a])
        ty.append(tpl.type[a])
        q.append(tpl.charge[a])
        un.append(np.full(len(a), j))
        rk.append(np.arange(len(a)))
    el, ty, q, un, rk = (np.concatenate(v) for v in (el, ty, q, un, rk))
    by_owner: dict = defaultdict(lambda: defaultdict(list))
    for kind, rows in tpl.terms.items():
        for own, members, t in rows:
            by_owner[kind][own].append((members, t))
    topo = {}
    for kind in tpl.terms:
        rows, types = [], []
        for j, s in enumerate(src):
            for members, t in by_owner[kind].get(s, []):
                idx = []
                for d, r in members:
                    if j + d >= units:
                        raise BackmapError("internal: a term runs past the chain's end")
                    if tpl.signature[s + d] != tpl.signature[src[j + d]]:
                        raise BackmapError(f"internal: unit {s + d} and its copy differ")
                    idx.append(int(start[j + d] + r))
                rows.append(idx)
                types.append(t)
        w = len(rows[0]) if rows else {"bonds": 2, "angles": 3}.get(kind, 4)
        topo[kind] = (np.asarray(rows, np.int64).reshape(-1, w), np.asarray(types, np.int32))
    # the source chain's own charge (its RESP total, usually 0): copies of the interior unit keep it if the
    # interior unit is neutral; otherwise the difference is spread over the interior atoms and reported
    target = float(tpl.charge[np.concatenate(tpl.unit_atoms)].sum())
    inner = np.isin(un, [j for j, sj in enumerate(src) if 0 < j and sj == tpl.interior and j < units - 1 - tpl.span])
    shift = (target - float(q.sum())) / max(1, int(inner.sum()))
    q = q.astype(float).copy()
    q[inner] += shift
    return Chain(el, ty, q, un, rk, src, topo, shift)


# ----------------------------------------------------------------------------------------------------- fragments
def _frame(p, q, r):
    """An orthonormal frame (rows e1, e2, e3) from three points: e1 along p→r, e2 towards q in the plane."""
    e1 = r - p
    e1 = e1 / np.linalg.norm(e1, axis=-1, keepdims=True)
    v = q - 0.5 * (p + r)
    v = v - (v * e1).sum(-1, keepdims=True) * e1
    nv = np.linalg.norm(v, axis=-1, keepdims=True)
    # a straight triple: any perpendicular
    alt = np.cross(e1, np.array([0.0, 0.0, 1.0]))
    alt2 = np.cross(e1, np.array([0.0, 1.0, 0.0]))
    alt = np.where(np.linalg.norm(alt, axis=-1, keepdims=True) > 0.1, alt, alt2)
    v = np.where(nv > 1e-6, v / np.maximum(nv, 1e-12), alt / np.linalg.norm(alt, axis=-1, keepdims=True))
    e3 = np.cross(e1, v)
    return np.stack([e1, v, e3], axis=-2)


def _triples(b: np.ndarray):
    """Per unit of one chain (beads (n, 3), unwrapped), the three points of its frame and its origin index."""
    n = len(b)
    p = np.empty((n, 3, 3))
    p[0] = b[[0, 1, 2]]
    p[n - 1] = b[[n - 1, n - 2, n - 3]]
    p[1:n - 1] = np.stack([b[:-2], b[1:-1], b[2:]], axis=1)
    return p


def _features(tri: np.ndarray) -> np.ndarray:
    a = np.linalg.norm(tri[:, 1] - tri[:, 0], axis=1)
    c = np.linalg.norm(tri[:, 2] - tri[:, 1], axis=1)
    u = (tri[:, 0] - tri[:, 1]) / a[:, None]
    v = (tri[:, 2] - tri[:, 1]) / c[:, None]
    return np.stack([a, c, (u * v).sum(1)], axis=1)


def _local(tri: np.ndarray, origin: np.ndarray, atoms: np.ndarray) -> np.ndarray:
    """Atoms (k, m, 3) in the frames of the triples (k, 3, 3), relative to ``origin`` (k, 3)."""
    R = _frame(tri[:, 0], tri[:, 1], tri[:, 2])          # (k, 3, 3), rows = axes
    return np.einsum("kij,kmj->kmi", R, atoms - origin[:, None])


def _origin_of(kind: str) -> int:
    return 1 if kind == "mid" else 0


KINDS = ("head", "mid", "tail")


def _kind_units(n: int) -> list[tuple[str, list[int]]]:
    return [("head", [0]), ("tail", [n - 1]), ("mid", list(range(1, n - 1)))]


def _unit_features(x: np.ndarray, per: int, bb: int) -> tuple[np.ndarray, np.ndarray]:
    """One chain's beads (units × per, 3; unwrapped, unit by unit): each unit's frame triple from the backbone beads,
    and its features (two backbone bond lengths, the angle's cosine, then each side bead's position in the frame
    relative to the unit's own backbone bead)."""
    n = len(x) // per
    xu = x.reshape(n, per, 3)
    tri = _triples(xu[:, bb])
    f = _features(tri)
    side = [q for q in range(per) if q != bb]
    if side:
        loc = np.empty((n, len(side), 3))
        for kind, us in _kind_units(n):
            t = tri[us]
            loc[us] = _local(t, t[:, _origin_of(kind)], xu[us][:, side])
        f = np.concatenate([f, loc.reshape(n, -1)], axis=1)
    return tri, f


@dataclass
class Library:
    feats: dict           # kind ('head', 'mid', 'tail') -> (k, 3)
    coords: dict          # kind -> (k, m, 3) local coordinates
    count: int

    def save(self, path: Path) -> None:
        np.savez_compressed(path, **{f"f_{k}": v for k, v in self.feats.items()},
                            **{f"c_{k}": v for k, v in self.coords.items()})

    @classmethod
    def load(cls, path: Path) -> Library:
        z = np.load(path)
        kinds = [k[2:] for k in z.files if k.startswith("f_")]
        return cls({k: z[f"f_{k}"] for k in kinds}, {k: z[f"c_{k}"] for k in kinds},
                   int(sum(len(z[f"f_{k}"]) for k in kinds)))


def _unwrap_chain(x: np.ndarray, L: np.ndarray) -> np.ndarray:
    """Consecutive points made whole across the box (each step by minimum image)."""
    d = np.diff(x, axis=0)
    d -= L * np.round(d / L)
    return x[0] + np.concatenate([np.zeros((1, 3)), np.cumsum(d, axis=0)])


def library(src, topo_system, beads: Beads, masses: np.ndarray, centre: str, frames: list[int],
            per: int = 1, bb: int = 0, say=print) -> Library:
    """Fragments of every chain in the atomistic frames ``frames`` of ``src`` (a DumpSource); units of ``per`` beads
    with the backbone bead ``bb``."""
    mol = topo_system.atoms["mol"]
    chains = []
    for m in np.unique(mol):
        cb = [k for k in range(beads.n) if int(beads.mol[k]) == int(m)]
        if len(cb) < 5 * per:
            continue
        chains.append(_chain_order(beads, cb, per))
    if not chains:
        raise BackmapError("no chain of five or more units in the atomistic run")
    feats = {k: [] for k in KINDS}
    coords = {k: [] for k in KINDS}
    for i in frames:
        fr = src.frame(i)
        L = np.diag(fr.cell.matrix).copy()
        xb = bead_positions(beads, fr.positions, masses, centre, box=L)
        for order in chains:
            rows = (np.asarray(order)[:, None] * per + np.arange(per)[None, :]).ravel()   # beads unit by unit
            b = _unwrap_chain(xb[rows], L)
            tri, f = _unit_features(b, per, bb)
            org_all = b.reshape(len(order), per, 3)[:, bb]
            for kind, us in _kind_units(len(order)):
                at = np.stack([fr.positions[_unit_atoms(beads, order[u], per)] for u in us])   # (k, m, 3)
                org = org_all[us]
                dd = at - org[:, None]
                dd -= L * np.round(dd / L)
                t = tri[us]
                feats[kind].append(f[us])
                o = t[:, _origin_of(kind)]
                coords[kind].append(_local(t, o, org[:, None] + dd))
    lib = Library({k: np.concatenate(v) for k, v in feats.items()},
                  {k: np.concatenate(v) for k, v in coords.items()},
                  sum(sum(len(a) for a in v) for v in feats.values()))
    say(f"fragment library: {lib.count} units from {len(frames)} frame(s) × {len(chains)} chain(s)")
    return lib


def place(lib: Library, beads_xyz: np.ndarray, rng, nearest: int = 8, per: int = 1, bb: int = 0) -> list[np.ndarray]:
    """Atom coordinates for each unit of one CG chain (beads unwrapped, unit by unit, (units × per, 3)): per unit
    (m_u, 3)."""
    from scipy.spatial import cKDTree
    tri, f = _unit_features(beads_xyz, per, bb)
    n = len(beads_xyz) // per
    out: list = [None] * n
    for kind, us in _kind_units(n):
        lf = lib.feats[kind]
        scale = lf.std(0)
        scale[scale == 0] = 1.0
        tree = cKDTree(lf / scale)
        k = min(nearest, len(lf))
        _, idx = tree.query(f[us] / scale, k=k)
        idx = np.asarray(idx).reshape(len(us), -1)
        pick = idx[np.arange(len(us)), rng.integers(0, idx.shape[1], len(us))]
        t = tri[us]
        R = _frame(t[:, 0], t[:, 1], t[:, 2])
        org = t[:, _origin_of(kind)]
        xyz = np.einsum("kji,kmj->kmi", R, lib.coords[kind][pick]) + org[:, None]
        for a, u in enumerate(us):
            out[u] = xyz[a]
    return out


# ----------------------------------------------------------------------------------------------------- build
SETTINGS_KEYS = ("bond_style", "angle_style", "dihedral_style", "improper_style", "pair_style", "pair_modify",
                 "special_bonds", "kspace_style", "kspace_modify")


def _protocol_settings(job: Path) -> dict:
    inp = job / "in.protocol"
    if not inp.exists():
        raise BackmapError(f"{job}: no in.protocol to take the force-field settings from")
    out = {}
    for ln in inp.read_text(encoding="utf-8", errors="replace").splitlines():
        w = ln.split()
        if w and w[0] in SETTINGS_KEYS:
            out[w[0]] = " ".join(w[1:]).split("#")[0].strip()
        if w and w[0] == "include":
            out.setdefault("params", w[1])
    if "pair_style" not in out or "params" not in out:
        raise BackmapError(f"{job}/in.protocol: no pair_style or no parameter file (include)")
    return out


def build(melt: Path, out: Path, frame: int = -1, lib_frames: int = 50, seed: int = 1, nearest: int = 8,
          say=print) -> dict:
    """Backmap frame ``frame`` of the CG melt in ``melt`` (a ``cg-melt`` folder) into ``out``: ``data.backmap``,
    the parameter file, ``in.backmap`` and ``backmap.json``."""
    from ..io.lammps_data import read_data, write_data
    from ..model.system import Cell, System
    from . import ibi
    from .mapping import Mapping
    from .workflow import _source
    melt, out = Path(melt), Path(out)
    mrec = json.loads((melt / "melt.json").read_text(encoding="utf-8"))
    per = int(mrec.get("beads_per_unit", 1))
    path = mrec.get("backbone") or [0]
    bb = int(path[len(path) // 2])                       # the unit's frame bead: the middle of its backbone path
    model = Path(mrec["model"])
    crec = json.loads((model / "cg.json").read_text(encoding="utf-8"))
    job = Path(crec["job"])
    data = Path(crec["data"])
    dump = Path(crec["dump"][0]) if crec.get("dump") else None
    mapping = Mapping.from_json(crec["mapping"])
    # the atomistic chain and its fragments
    aa = read_data(data)
    beads = map_atoms(mapping, aa.elements, aa.topology["bonds"]["atoms"], aa.atoms["mol"])
    tpl = chain_template(aa, beads, per=per)
    units = int(mrec["units"])
    ch = extend(tpl, units)
    src = _source(job, data, dump)
    nfr = len(src)
    picks = sorted(set(np.linspace(nfr // 2, nfr - 1, min(lib_frames, nfr - nfr // 2)).astype(int).tolist()))
    masses = aa.masses()
    lib = library(src, aa, beads, masses, mapping.centre, picks, per=per, bb=bb, say=say)
    # the CG frame
    frames = list(ibi.read_cg_dump(melt / "cg.dump"))
    if not frames:
        raise BackmapError(f"{melt}: no frames in cg.dump; run the melt first")
    ts, xcg, L = frames[frame]
    nb = int(mrec["beads"]) // int(mrec["chains"])
    if nb != units * per:
        raise BackmapError("internal: beads per chain differ from units × beads per unit")
    rng = np.random.default_rng(seed)
    pos = []
    for c in range(int(mrec["chains"])):
        units_xyz = place(lib, xcg[c * nb:(c + 1) * nb], rng, nearest, per=per, bb=bb)
        pos.append(np.concatenate(units_xyz))
    pos = np.concatenate(pos)
    # the atomistic system
    nchain = int(mrec["chains"])
    na = len(ch.element)
    s = System(f"backmap of {melt.name}")
    s.types = {k: v.copy() for k, v in aa.types.items()}
    s.add_atoms(np.tile(ch.element, nchain), pos, type=np.tile(ch.type, nchain),
                charge=np.tile(ch.charge, nchain), mol=np.repeat(np.arange(1, nchain + 1), na))
    for kind, (rows, types) in ch.topology.items():
        if not len(rows):
            continue
        allr = np.concatenate([rows + c * na for c in range(nchain)])
        if kind == "bonds":
            s.add_bonds(allr)
            s.topology["bonds"]["type"] = np.tile(types, nchain)
        else:
            s.topology[kind] = {"atoms": allr, "type": np.tile(types, nchain)}
    s.cell = Cell.orthorhombic(*L)
    # wrap into the box with image flags, so each chain stays whole
    img = np.floor(pos / L).astype(np.int64)
    s.atoms["position"] = pos - img * L
    s.atoms["image"] = img
    s.meta = dict(aa.meta)
    out.mkdir(parents=True, exist_ok=True)
    write_data(s, out / "data.backmap")
    st = _protocol_settings(job)
    shutil.copy(job / st["params"], out / "ff.params")
    mass = float(s.masses().sum())
    rho = mass / float(np.prod(L)) * AMU_A3_TO_G_CM3
    rec = {"melt": str(melt), "model": str(model), "atomistic_job": str(job), "mapping": mapping.name,
           "cg_timestep": int(ts), "chains": nchain, "units": units, "beads_per_unit": per, "frame_bead": bb,
           "cg_T": mrec.get("T"), "atoms": int(s.n_atoms),
           "atoms_per_chain": int(na), "box_A": [float(v) for v in L], "density_g_cm3": rho,
           "source_units": {"head": 0, "interior": tpl.interior,
                            "tail": list(range(tpl.n_units - 1 - tpl.span, tpl.n_units))},
           "charge_shift_e": ch.charge_shift, "library_units": lib.count, "library_frames": len(picks),
           "seed": seed, "nearest": nearest, "settings": st}
    (out / "backmap.json").write_text(json.dumps(rec, indent=1), encoding="utf-8")
    np.save(out / "cg_beads.npy", xcg)
    say(f"{nchain} chains × {units} units → {s.n_atoms} atoms in a {L[0]:.1f} Å box ({rho:.4f} g/cm³); "
        f"charge shift {ch.charge_shift:+.2e} e per interior atom")
    return rec


# ----------------------------------------------------------------------------------------------------- relax
def write_relax(out: Path, T: float | None = None, P_atm: float = 1.0, soft_ps: float = 10.0, hold_ps: float = 5.0,
                nvt_ps: float = 10.0, npt_ps: float = 100.0, spring: float = 10.0, dump_ps: float = 1.0,
                release_ps: float = 2.0,
                seed: int = 4928) -> Path:
    """``in.backmap``: bonded-only minimisation, soft-core switch-on under springs, release, production NVT/NPT.
    ``T`` defaults to the CG melt's temperature (298 K when it has none)."""
    out = Path(out)
    rec = json.loads((out / "backmap.json").read_text(encoding="utf-8"))
    if T is None:
        T = float(rec.get("cg_T") or 298.0)
    st = rec["settings"]
    params = (out / "ff.params").read_text(encoding="utf-8")
    # the soft stage: every pair_coeff gets λ (the lj/cut/coul/cut/soft form: eps sigma lambda)
    soft = []
    for ln in params.splitlines():
        w = ln.split("#")[0].split()
        if w and w[0] == "pair_coeff":
            if len(w) != 5:
                raise BackmapError(f"pair_coeff with {len(w) - 3} values; backmapping expects eps sigma "
                                   "(lj/cut/coul/long)")
            soft.append(" ".join(w) + " 0.0")
        else:
            soft.append(ln)
    (out / "ff_soft.params").write_text("\n".join(soft) + "\n", encoding="utf-8")
    bonded = [ln for ln in params.splitlines() if not ln.split("#")[0].split()[:1] == ["pair_coeff"]]
    (out / "ff_bonded.params").write_text("\n".join(bonded) + "\n", encoding="utf-8")
    m = re.match(r"\S+\s+([\d.]+)", st["pair_style"])
    rc = float(m.group(1)) if m else 10.0
    styles = "\n".join(f"{k:<15} {st[k]}" for k in ("bond_style", "angle_style", "dihedral_style",
                                                     "improper_style") if k in st)
    dt_soft, dt = 0.5, 1.0
    n_soft = int(round(soft_ps * 1000 / dt_soft))
    n_hold = int(round(hold_ps * 1000 / dt_soft))
    n_nvt = int(round(nvt_ps * 1000 / dt))
    n_rel = int(round(release_ps * 1000 / dt))
    n_npt = int(round(npt_ps * 1000 / dt))
    every = max(1, int(round(dump_ps * 1000 / dt)))
    sb = st.get("special_bonds", "amber")
    kspace = st.get("kspace_style", "pppm 1.0e-4")
    pm = st.get("pair_modify", "mix arithmetic")
    pm_soft = " ".join(w for w in pm.split() if w not in ("tail", "yes", "no")) or "mix arithmetic"
    txt = f"""# MolForge backmapping relaxation (ADR-0054): bonded-only minimisation, soft-core switch-on under springs,
# release, production force field, NVT then NPT
units           real
atom_style      full
{styles}
pair_style      zero {rc:g}
special_bonds   {sb}
read_data       data.backmap
pair_coeff      * *
include         ff_bonded.params
neighbor        2.0 bin
neigh_modify    delay 0 every 1 check yes
thermo_style    custom step temp press pe ebond eangle edihed evdwl ecoul density
thermo          500
thermo_modify   flush yes

# 1. the bonded terms only, heavy atoms held at their placed positions: mends the bonds between placed units
#    (without the springs, relaxing a junction's torsion swings the rest of the chain about it)
variable        isheavy atom mass>2.0
group           heavy variable isheavy
fix             hold heavy spring/self {spring:g}
fix_modify      hold energy yes
min_style       cg
minimize        1.0e-6 1.0e-8 5000 50000

# 2. λ 0 → 1, still held
pair_style      lj/cut/coul/cut/soft 2 0.5 10.0 {rc:g}      # n, α_LJ, α_C (Beutler 1994), cutoff
pair_modify     {pm_soft}
include         ff_soft.params
"""
    txt += f"""velocity        all create {T:g} {seed} mom yes rot yes dist gaussian
variable        lam equal ramp(0.0,1.0)
fix             lam all adapt 1 pair lj/cut/coul/cut/soft lambda * * v_lam
fix             int all nve/limit 0.05
fix             bath all langevin {T:g} {T:g} 50.0 {seed + 1}
timestep        {dt_soft:g}
run             {n_soft}
unfix           lam
run             {n_hold}

# 3. the production force field, still held (minimising without the springs swings chain ends about junctions)
unfix           int
unfix           bath
pair_style      lj/cut/coul/long {rc:g}
pair_modify     {pm}
kspace_style    {kspace}
include         ff.params
minimize        1.0e-6 1.0e-8 5000 50000
reset_timestep  0
velocity        all create {T:g} {seed + 2} mom yes rot yes dist gaussian
timestep        {dt:g}
fix             int all nvt temp {T:g} {T:g} 100.0
run             {n_rel}

# 4. the springs released in steps (each re-anchored where the atoms are), then free NVT and NPT
unfix           hold
fix             hold heavy spring/self {spring / 10:g}
run             {n_rel}
unfix           hold
fix             hold heavy spring/self {spring / 100:g}
run             {n_rel}
unfix           hold
run             {n_nvt}
unfix           int
dump            d all custom {every} backmap.lammpstrj id mol type xu yu zu
dump_modify     d sort id
fix             int all npt temp {T:g} {T:g} 100.0 iso {P_atm:g} {P_atm:g} 1000.0
variable        rho equal density
fix             rho all ave/time 100 10 1000 v_rho file density.dat
run             {n_npt}
write_data      relaxed.data nocoeff
"""
    (out / "in.backmap").write_text(txt, encoding="utf-8")
    rec["relax"] = {"T": T, "P_atm": P_atm, "soft_ps": soft_ps, "hold_ps": hold_ps, "nvt_ps": nvt_ps,
                    "npt_ps": npt_ps, "spring": spring, "dump_ps": dump_ps,
                    "release_ps": release_ps}
    (out / "backmap.json").write_text(json.dumps(rec, indent=1), encoding="utf-8")
    return out / "in.backmap"


def run(out: Path, cores: int = 1, timeout: float = 7 * 24 * 3600) -> None:
    import os

    from .. import tools
    out = Path(out)
    exe = tools.lammps().require()
    cmd = [str(exe), "-in", "in.backmap", "-log", "log.lammps", "-screen", "none"]
    env = dict(os.environ)
    if cores > 1:
        cmd += ["-sf", "omp", "-pk", "omp", str(cores)]
        env["OMP_NUM_THREADS"] = str(cores)
        env.setdefault("OMP_WAIT_POLICY", "PASSIVE")
    r = tools.run(cmd, cwd=out, env=env, timeout=timeout)
    log = (out / "log.lammps").read_text(errors="replace") if (out / "log.lammps").exists() else ""
    if r.returncode != 0 or "ERROR" in log:
        err = [ln for ln in log.splitlines() if "ERROR" in ln] or [r.stderr[-500:]]
        raise BackmapError(f"LAMMPS failed in {out}: {err[0]}")


# ----------------------------------------------------------------------------------------------------- checks
def _read_dump(path: Path):
    """Frames of ``dump custom id mol type xu yu zu``: (positions sorted by id, box lengths)."""
    with open(path) as f:
        while True:
            line = f.readline()
            if not line:
                return
            if line.startswith("ITEM: TIMESTEP"):
                f.readline()
                f.readline()
                n = int(f.readline())
                f.readline()
                L = np.array([np.ptp([float(v) for v in f.readline().split()[:2]]) for _ in range(3)])
                f.readline()
                a = np.loadtxt([f.readline() for _ in range(n)])
                yield a[np.argsort(a[:, 0]), 3:6], L


def _term_values(kind: str, x: np.ndarray, rows: np.ndarray) -> np.ndarray:
    if kind == "bonds":
        return np.linalg.norm(x[rows[:, 1]] - x[rows[:, 0]], axis=1)
    if kind == "angles":
        u = x[rows[:, 0]] - x[rows[:, 1]]
        v = x[rows[:, 2]] - x[rows[:, 1]]
        c = (u * v).sum(1) / np.linalg.norm(u, axis=1) / np.linalg.norm(v, axis=1)
        return np.degrees(np.arccos(np.clip(c, -1, 1)))
    b1 = x[rows[:, 1]] - x[rows[:, 0]]
    b2 = x[rows[:, 2]] - x[rows[:, 1]]
    b3 = x[rows[:, 3]] - x[rows[:, 2]]
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    m1 = np.cross(n1, b2 / np.linalg.norm(b2, axis=1, keepdims=True))
    return np.degrees(np.arctan2((m1 * n2).sum(1), (n1 * n2).sum(1)))


def _unwrap_minimum(x: np.ndarray, rows: np.ndarray, L: np.ndarray) -> np.ndarray:
    """Positions of each term's atoms relative to its first, by minimum image (wrapped frames)."""
    d = x[rows] - x[rows[:, :1]]
    d -= L * np.round(d / L)
    return d


def _distributions(frames, topo: dict, labels: dict) -> dict:
    """Per bonded type: a histogram of its values over ``frames`` (iterables of (x, L))."""
    edges = {"bonds": np.linspace(0.9, 1.8, 181), "angles": np.linspace(90, 140, 201),
             "dihedrals": np.linspace(-180, 180, 73)}
    acc: dict = {}
    for x, L in frames:
        for kind, (rows, types) in topo.items():
            if kind not in edges or not len(rows):
                continue
            rel = _unwrap_minimum(x, rows, L)
            loc = np.arange(rows.shape[1])[None, :].repeat(len(rows), 0)
            vals = _term_values(kind, rel.reshape(-1, 3), (loc + np.arange(len(rows))[:, None] * rows.shape[1]))
            for t in np.unique(types):
                h, _ = np.histogram(vals[types == t], edges[kind])
                key = (kind, labels.get((kind, int(t)), str(int(t))))
                acc[key] = acc.get(key, 0) + h
    return {k: (v / max(1, v.sum())) for k, v in acc.items()}, edges


def check(out: Path, ref_frames: int = 20, start: float = 0.5, say=print) -> dict:
    """The backmapped melt after relaxation against its CG melt and the atomistic run. Writes ``check.json``."""
    from ..io.lammps_data import read_data
    from .mapping import Mapping
    from .workflow import _source
    out = Path(out)
    rec = json.loads((out / "backmap.json").read_text(encoding="utf-8"))
    dump = out / "backmap.lammpstrj"
    if not dump.exists():
        raise BackmapError(f"{out}: no backmap.lammpstrj; run the relaxation first")
    frames = list(_read_dump(dump))
    use = frames[int(len(frames) * start):] or frames[-1:]
    s = read_data(out / "data.backmap")
    nchain, units, na = rec["chains"], rec["units"], rec["atoms_per_chain"]
    per, bb = int(rec.get("beads_per_unit", 1)), int(rec.get("frame_bead", 0))
    nb = units * per                                     # beads per chain, unit by unit
    masses = s.masses()
    mc = float(masses[:na].sum())
    # beads: unit membership is fixed by construction
    mapping = Mapping.from_json(json.loads((Path(rec["model"]) / "cg.json").read_text(encoding="utf-8"))["mapping"])
    b1 = map_atoms(mapping, s.elements[:na], s.topology["bonds"]["atoms"][s.topology["bonds"]["atoms"].max(1) < na],
                   np.ones(na, np.int64))
    order = _chain_order(b1, list(range(b1.n)), per)
    bead_of1 = np.empty(na, np.int64)
    for r, u in enumerate(order):
        for q in range(per):
            bead_of1[b1.atoms[u * per + q]] = r * per + q
    bead_of = (np.arange(nchain)[:, None] * nb + bead_of1[None, :]).ravel()
    w = masses
    tot = np.bincount(bead_of, weights=w)

    def beads_of(x):
        return np.stack([np.bincount(bead_of, weights=w * x[:, k]) / tot for k in range(3)], 1)

    cg_mass = np.bincount(bead_of1, weights=masses[:na])

    def sizes(xb):
        xc = xb.reshape(nchain, nb, 3)
        cm = (xc * cg_mass[None, :, None]).sum(1) / cg_mass.sum()
        rg2 = (((xc - cm[:, None]) ** 2).sum(-1) * cg_mass[None]).sum(1) / cg_mass.sum()
        ree2 = ((xc[:, (units - 1) * per + bb] - xc[:, bb]) ** 2).sum(-1)      # end units' backbone beads
        return rg2, ree2

    xcg = np.load(out / "cg_beads.npy")
    rg2_cg, ree2_cg = sizes(xcg)
    rg2_a, ree2_a, disp = [], [], []
    for x, L in use:
        xb = beads_of(x)
        r, e = sizes(xb)
        rg2_a.append(r)
        ree2_a.append(e)
        d = xb - xcg                                     # drift of each bead from its CG position (with the chain's
        d = d.reshape(nchain, nb, 3)                     # own centre-of-mass motion removed)
        d -= d.mean(1, keepdims=True)
        disp.append(np.sqrt((d ** 2).sum(-1).mean()))
    rg2_a, ree2_a = np.array(rg2_a), np.array(ree2_a)
    res = {"cg": {"ree2_over_M": float(ree2_cg.mean() / mc), "rg_A": float(np.sqrt(rg2_cg.mean())),
                  "ree2_over_rg2": float(ree2_cg.mean() / rg2_cg.mean())},
           "backmapped": {"ree2_over_M": float(ree2_a.mean() / mc), "rg_A": float(np.sqrt(rg2_a.mean())),
                          "ree2_over_rg2": float(ree2_a.mean() / rg2_a.mean()),
                          "rg_ratio_per_chain_sd": float(np.std(np.sqrt(rg2_a.mean(0) / rg2_cg))),
                          "bead_drift_rms_A": float(np.mean(disp))},
           "frames": len(use)}
    # density
    dens = out / "density.dat"
    if dens.exists():
        dv = np.loadtxt(dens, comments="#")
        dv = dv.reshape(-1, 2)[:, 1]
        res["density_g_cm3"] = float(dv[len(dv) // 2:].mean())
    # bonded distributions against the atomistic run
    crec = json.loads((Path(rec["model"]) / "cg.json").read_text(encoding="utf-8"))
    aa = read_data(Path(crec["data"]))
    src = _source(Path(crec["job"]), Path(crec["data"]), Path(crec["dump"][0]) if crec.get("dump") else None)
    n = len(src)
    picks = np.linspace(n // 2, n - 1, min(ref_frames, n - n // 2)).astype(int)
    lab = {}
    for kind, tk in (("bonds", "bond"), ("angles", "angle"), ("dihedrals", "dihedral")):
        for i, r in enumerate(aa.types[tk]):
            lab[(kind, i)] = r.label
    # first chain's terms in each system (the same chemistry; chain 1 of the backmap is long, so it dominates)
    topo_bm = {k: (s.topology[k]["atoms"], s.topology[k]["type"]) for k in ("bonds", "angles", "dihedrals")}
    topo_aa = {k: (aa.topology[k]["atoms"], aa.topology[k]["type"]) for k in ("bonds", "angles", "dihedrals")}
    p_bm, edges = _distributions(((x - L * np.floor(x / L), L) for x, L in use[-min(len(use), 5):]), topo_bm, lab)
    ref = ((src.frame(int(i)).positions, np.diag(src.frame(int(i)).cell.matrix)) for i in picks)
    p_aa, _ = _distributions(ref, topo_aa, lab)
    over = {}
    for key in sorted(set(p_bm) & set(p_aa)):
        over[f"{key[0][:-1]} {key[1]}"] = float(np.minimum(p_bm[key], p_aa[key]).sum())
    res["bonded_overlap"] = over
    res["bonded_overlap_min"] = float(min(over.values())) if over else None
    rho_aa = []
    m_aa = float(aa.masses().sum())
    for i in picks[:5]:
        rho_aa.append(m_aa / abs(np.linalg.det(src.frame(int(i)).cell.matrix)) * AMU_A3_TO_G_CM3)
    res["atomistic_density_g_cm3"] = float(np.mean(rho_aa))
    (out / "check.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    b = res["backmapped"]
    say(f"chain size: ⟨R²⟩/M {res['cg']['ree2_over_M']:.3f} (CG frame) → {b['ree2_over_M']:.3f} Å² mol/g "
        f"(backmapped, {len(use)} frames); Rg {res['cg']['rg_A']:.1f} → {b['rg_A']:.1f} Å; bead drift "
        f"{b['bead_drift_rms_A']:.2f} Å rms")
    if "density_g_cm3" in res:
        say(f"density {res['density_g_cm3']:.4f} g/cm³ (atomistic run {res['atomistic_density_g_cm3']:.4f})")
    if over:
        worst = sorted(over.items(), key=lambda kv: kv[1])[:3]
        say("bonded distributions against the atomistic run, overlap (1 = identical): lowest "
            + ", ".join(f"{k} {v:.2f}" for k, v in worst))
    return res
