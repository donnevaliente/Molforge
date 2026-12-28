"""Crystals of infinite chains: read from a CIF, and cut into a periodic slab along a chosen face (ADR-0032 §2).

* **Reading** (``read_crystal``): the CIF's own sites, expanded by its symmetry operations (or, without them, its
  space group by name, ASE). A file with several data blocks (Nishiyama et al. 2002 give the X-ray and the neutron
  refinements) is read block by block, and the first that gives complete atoms is used, unless ``block`` names one.
  Deuterium sites (a neutron refinement of a deuterated sample) are read as hydrogen: the model is ordinary
  hydrogen at the refined positions, and the reader says so. Partly occupied sites (a
  disordered hydrogen-bond arrangement, for example) are never all kept: ``keep`` names the arrangement (the
  ``_atom_site_disorder_group``, or the label suffix when the file has no groups), and without it the reader stops
  and lists them. Bonds are perceived across the cell by covalent radii (``io.importers``). An atom whose valence is
  incomplete (a hydrogen missing from the file) is refused with its label: hydrogens are not added by guesswork.
* **Chains** (``chains_along_c``): every molecule of the cell must be a chain bonded to its own image along c, and
  along c only; c must be perpendicular to a and b (the chain axis of cellulose Iβ in Nishiyama et al. 2002).
* **The slab** (``chain_slab``): the face (h k 0) contains the chain axis, so the slab is cut between layers of whole
  chains and no covalent bond is cut. The slab's x is the chain axis (``n_c`` periods, the chains bonded across x),
  its y the shortest lattice vector in the face (``n_lateral`` periods), its z the face normal (``layers`` layers of
  chains). The cell is orthorhombic, with ``vacuum`` Å of empty space along z for the interface builder.
"""
from __future__ import annotations

import copy
import hashlib
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..model.system import Cell, System

VALENCE = {1: 1, 6: 4, 7: 3, 8: 2}          # H, C, N, O: the neighbours a complete atom of these chains has


class CrystalError(ValueError):
    pass


@dataclass
class Site:
    label: str
    symbol: str
    frac: tuple[float, float, float]
    occupancy: float
    group: str


def _blocks(path: Path) -> list:
    from ase.io.cif import parse_cif
    with open(path, "rb") as f:
        blocks = [b for b in parse_cif(f) if b.has_structure()]
    if not blocks:
        raise CrystalError(f"{path.name}: no block with atom sites")
    return blocks


def block_names(path: str | Path) -> list[str]:
    """The data blocks of ``path`` that have atom sites, in file order."""
    return [b.name for b in _blocks(Path(path))]


def _sites(path: Path, block: str | None = None):
    blocks = _blocks(path)
    if block is None:
        b = blocks[0]
    else:
        found = [x for x in blocks if x.name == block]
        if not found:
            raise CrystalError(f"{path.name} has no data block {block!r}; its blocks with atoms: "
                               f"{', '.join(x.name for x in blocks)}")
        b = found[0]
    labels = [str(x) for x in b.get("_atom_site_label")]
    sym = b.get("_atom_site_type_symbol")
    symbols = [str(x) for x in sym] if sym is not None else [_symbol_of_label(x) for x in labels]
    symbols = ["H" if x == "D" else x for x in (_clean_symbol(x) for x in symbols)]   # deuterium: hydrogen here
    xyz = [b.get(f"_atom_site_fract_{k}") for k in "xyz"]
    if any(v is None for v in xyz):
        raise CrystalError(f"{path.name}: the atom sites have no fractional coordinates")
    occ = b.get("_atom_site_occupancy")
    grp = b.get("_atom_site_disorder_group")
    sites = [Site(labels[i], symbols[i], (float(xyz[0][i]), float(xyz[1][i]), float(xyz[2][i])),
                  float(occ[i]) if occ is not None and str(occ[i]) not in ("?", ".") else 1.0,
                  str(grp[i]) if grp is not None and str(grp[i]) not in ("?", ".") else "")
             for i in range(len(labels))]
    return b, sites


def _symbol_of_label(label: str) -> str:
    s = "".join(ch for ch in label if ch.isalpha())
    return s[:2] if s[:2].capitalize() in ("Cl", "Br", "Si", "Na") else s[:1]


def _clean_symbol(s: str) -> str:
    s = "".join(ch for ch in s if ch.isalpha())
    return s[:1].upper() + s[1:2].lower() if len(s) > 1 and s[1].islower() else s[:1].upper()


def partial_sites(path: str | Path, block: str | None = None) -> list[Site]:
    """The sites of ``path`` (its first data block, or ``block``) with occupancy below 1."""
    return [s for s in _sites(Path(path), block)[1] if s.occupancy < 0.999]


def _expand(path: Path, blk, sites: list[Site]):
    """The unit cell's atoms: the sites under the block's space group by name (ASE), or, when the file gives no
    usable name (Nishiyama et al. 2002: '?'), under its own symmetry operations."""
    from ase import Atoms
    from ase.spacegroup import crystal
    from ase.spacegroup.spacegroup import parse_sitesym
    try:
        sg = blk.get_spacegroup(True)
    except Exception as e:
        sg, why = None, e
    if sg is not None:
        return crystal([s.symbol for s in sites], basis=[s.frac for s in sites], spacegroup=sg,
                       cellpar=blk.get_cellpar(), onduplicates="error"), str(sg.symbol)
    ops = blk.get("_space_group_symop_operation_xyz")
    if ops is None:
        ops = blk.get("_symmetry_equiv_pos_as_xyz")
    if ops is None:
        raise CrystalError(f"{path.name}: the space group could not be read ({why}), and the file gives no symmetry "
                           "operations")
    ops = [str(o).replace(" ", "") for o in ops]
    try:
        rot, trans = parse_sitesym(ops)
    except Exception as e:
        raise CrystalError(f"{path.name}: the symmetry operations could not be read ({e})") from e
    cell = Atoms(cell=blk.get_cellpar(), pbc=True).cell
    sym, frac, owner = [], [], []
    for k, s in enumerate(sites):
        for r, tr in zip(rot, trans):
            p = (r @ np.asarray(s.frac, float) + tr) % 1.0
            dup = None
            for m, q in enumerate(frac):
                d = p - q
                d -= np.round(d)
                if np.linalg.norm(d @ cell.array) < 0.1:
                    dup = m
                    break
            if dup is None:
                sym.append(s.symbol)
                frac.append(p)
                owner.append(k)
            elif owner[dup] != k:
                raise CrystalError(f"{path.name}: sites {sites[owner[dup]].label} and {s.label} fall on the same "
                                   "position under the symmetry operations")
    atoms = Atoms(sym, scaled_positions=np.array(frac), cell=cell, pbc=True)
    return atoms, "from its symmetry operations: " + "; ".join(ops)


def read_crystal(path: str | Path, keep: str | None = None, name: str | None = None,
                 block: str | None = None) -> System:
    """The crystal's unit cell as a ``System`` with its bonds (across the cell too). ``keep``: the arrangement of the
    partly occupied sites to keep (see the module text). ``block``: the data block to read; by default the first
    that gives complete atoms."""
    path = Path(path)
    names = block_names(path)
    if block is not None or len(names) == 1:
        return _read_block(path, keep, name, block)
    why = []
    for nm in names:
        try:
            s = _read_block(path, keep, name, nm)
        except CrystalError as e:
            why.append(f"data_{nm}: {e}")
            continue
        s.meta["crystal"]["block_note"] = (f"data_{nm}, the first of {len(names)} data blocks with complete atoms"
                                           + (f" ({'; '.join(why)})" if why else ""))
        return s
    raise CrystalError(f"{path.name}: none of its {len(names)} data blocks gives complete atoms. " + " | ".join(why))


def cif_atoms(path: Path, keep: str | None, block: str | None):
    """The unit cell's atoms of one data block (ASE ``Atoms``), the space group text, the block, and what was chosen:
    the arrangement of partly occupied sites (``keep``) and the deuterium sites read as hydrogen. Shared by the
    chain-crystal reader and the general crystal builder (``build/crystal.py``)."""
    blk, sites = _sites(path, block)
    n_d = sum(1 for s in _sites_raw_symbols(blk) if s == "D")
    part = [s for s in sites if s.occupancy < 0.999]
    chosen_note = ""
    if part:
        listing = "; ".join(f"{s.label} (occupancy {s.occupancy:g}{', group ' + s.group if s.group else ''})"
                            for s in part)
        if keep is None:
            raise CrystalError(f"{path.name} has {len(part)} partly occupied sites: {listing}. Choose one arrangement "
                               "(keep = its disorder group, or the label suffix)")
        groups = {s.group for s in part if s.group}
        chosen = ([s for s in part if s.group == keep] if groups else
                  [s for s in part if s.label.upper().endswith(keep.upper())])
        if not chosen:
            raise CrystalError(f"{path.name}: no partly occupied site belongs to arrangement {keep!r}: {listing}")
        sites = [s for s in sites if s.occupancy >= 0.999] + chosen
        chosen_note = f"arrangement {keep}: {', '.join(s.label for s in chosen)} of {len(part)} partly occupied sites"
    try:
        atoms, sg_text = _expand(path, blk, sites)
    except CrystalError:
        raise
    except Exception as e:
        raise CrystalError(f"{path.name}: the symmetry expansion failed ({e})") from e
    info = {**({"arrangement": keep, "arrangement_note": chosen_note} if part else {}),
            **({"deuterium_note": f"{n_d} deuterium sites of the file read as hydrogen"} if n_d else {})}
    return atoms, sg_text, blk, info


def _read_block(path: Path, keep: str | None, name: str | None, block: str | None) -> System:
    from ..io.importers import _unwrap_periodic
    atoms, sg_text, blk, info = cif_atoms(path, keep, block)
    z = atoms.get_atomic_numbers()
    cellm = np.asarray(atoms.cell.array, float)
    pos, bonds = _unwrap_periodic(z, atoms.get_positions(), cellm)
    s = System(name or path.stem)
    s.add_atoms(z, pos, formal_charge=np.zeros(len(z), np.int8))
    s.add_bonds([(i, j) for i, j, _ in bonds])
    s.cell = Cell(cellm)
    bad = []
    nb = s.neighbors()
    for i, zi in enumerate(z):
        want = VALENCE.get(int(zi))
        if want is not None and len(nb[i]) != want:
            bad.append(f"atom {i + 1} ({atoms.get_chemical_symbols()[i]}) has {len(nb[i])} neighbours, not {want}")
    if bad:
        raise CrystalError(f"{path.name}: incomplete or impossible valences ({len(bad)}): {'; '.join(bad[:6])}"
                           f"{' ...' if len(bad) > 6 else ''}. A file without its hydrogens is refused: hydrogens are "
                           "not added by guesswork")
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    s.meta["crystal"] = {"file": path.name, "sha256": sha, "block": blk.name, "space_group": sg_text, "cellpar":
                         [float(x) for x in blk.get_cellpar()], "atoms_in_cell": len(z), **info}
    return s


def _sites_raw_symbols(blk) -> list[str]:
    sym = blk.get("_atom_site_type_symbol")
    labels = [str(x) for x in blk.get("_atom_site_label")]
    return [_clean_symbol(str(x)) for x in sym] if sym is not None else [_clean_symbol(_symbol_of_label(x))
                                                                         for x in labels]


# --------------------------------------------------------------------------- chains
@dataclass
class ChainSet:
    """The chains of a unit cell: each one's atoms, their unwrapped fractional coordinates (whole in a and b, one
    period in c), and each bond's image offset along c (0, or ±1 for the bond that closes the chain)."""
    atoms: list[np.ndarray]
    frac: np.ndarray                     # (n_atoms, 3), unwrapped per chain
    bond_c_offset: np.ndarray            # per bond of the cell's System


def chains_along_c(s: System) -> ChainSet:
    if s.cell is None:
        raise CrystalError("a chain crystal needs its cell")
    m = np.asarray(s.cell.matrix, float)
    c_hat = m[2] / np.linalg.norm(m[2])
    for k, ax in ((0, "a"), (1, "b")):
        cos = abs(float(np.dot(m[k], c_hat))) / np.linalg.norm(m[k])
        if cos > 1e-3:
            raise CrystalError(f"the chain axis c must be perpendicular to a and b; c·{ax} gives cos {cos:.4f}")
    frac = s.cell.to_fractional(s.positions)
    n = s.n_atoms
    b = np.asarray(s.topology["bonds"]["atoms"], np.int64).reshape(-1, 2)
    adj: list[list[tuple[int, int]]] = [[] for _ in range(n)]
    for e, (i, j) in enumerate(b):
        adj[i].append((int(j), e))
        adj[j].append((int(i), e))
    u = np.full((n, 3), np.nan)
    comp = np.full(n, -1)
    atoms = []
    offsets = np.zeros(len(b), int)
    for start in range(n):
        if comp[start] >= 0:
            continue
        k = len(atoms)
        comp[start] = k
        u[start] = frac[start] - np.floor(frac[start])
        stack, members, trans = [start], [start], set()
        while stack:
            a = stack.pop()
            for c, e in adj[a]:
                d = frac[c] - frac[a]
                d -= np.round(d)
                want = u[a] + d
                if comp[c] < 0:
                    comp[c] = k
                    u[c] = want
                    stack.append(c)
                    members.append(c)
                else:
                    t = np.round(want - u[c]).astype(int)
                    if t.any():
                        trans.add(tuple(int(x) * (1 if a < c else -1) for x in t))
        bad = [t for t in trans if t[0] or t[1]]
        if bad:
            raise CrystalError(f"molecule {k + 1} is bonded to its own image along a or b ({bad[0]}): a chain crystal's "
                               "chains run along c only")
        if not trans:
            raise CrystalError(f"molecule {k + 1} ({len(members)} atoms) is not bonded to its image along c: every "
                               "molecule of a chain crystal must be an infinite chain")
        atoms.append(np.array(sorted(members)))
    for e, (i, j) in enumerate(b):
        d = frac[j] - frac[i]
        d -= np.round(d)
        offsets[e] = int(np.round(u[i, 2] + d[2] - u[j, 2]))
    return ChainSet(atoms, u, offsets)


# --------------------------------------------------------------------------- the slab
LAYER_TOL = 0.3                              # Å: chain axes closer than this along the normal are one layer


def _cluster(z: np.ndarray, tol: float) -> list[float]:
    """Each value's layer: the lowest value of its run of sorted values no more than ``tol`` apart."""
    order = np.argsort(z)
    out = np.empty(len(z))
    start = None
    prev = None
    for i in order:
        if prev is None or z[i] - prev > tol:
            start = float(round(z[i], 6))
        out[i] = start
        prev = z[i]
    return [float(x) for x in out]


FACES = {"110": (1, 1), "1-10": (1, -1), "100": (1, 0), "010": (0, 1), "-110": (-1, 1)}


def face_of(face) -> tuple[int, int]:
    if isinstance(face, str):
        if face not in FACES:
            raise CrystalError(f"face {face!r}: one of {', '.join(FACES)} (h k 0, containing the chain axis)")
        return FACES[face]
    h, k = (int(x) for x in face)
    if math.gcd(h, k) != 1:
        raise CrystalError(f"face ({h} {k} 0): h and k must have no common factor")
    return h, k


def chain_slab(s: System, face="110", layers: int = 6, n_c: int = 4, n_lateral: int = 3, vacuum: float = 30.0,
               name: str | None = None) -> System:
    """The slab of ``s`` (a chain crystal's unit cell) described in the module text. Its atoms keep every per-atom
    column of ``s`` except positions; its bonds include those that close each chain across x."""
    h, k = face_of(face)
    cs = chains_along_c(s)
    m = np.asarray(s.cell.matrix, float)
    a, b, c = m
    recip = np.linalg.inv(m).T                                   # rows: a*, b*, c*
    g = h * recip[0] + k * recip[1]
    d_hk = 1.0 / np.linalg.norm(g)
    n_hat = g / np.linalg.norm(g)
    q = math.gcd(h, k)
    uv = (k // q, -h // q)
    a2 = uv[0] * a + uv[1] * b
    x_hat = c / np.linalg.norm(c)
    y_hat = a2 / np.linalg.norm(a2)
    z_hat = np.cross(x_hat, y_hat)
    if np.dot(z_hat, n_hat) < 0:
        y_hat, a2 = -y_hat, -a2
        z_hat = np.cross(x_hat, y_hat)
    lx, ly = n_c * np.linalg.norm(c), n_lateral * np.linalg.norm(a2)
    # every chain copy p_k + u a + v b near the origin, with its layer (z) and lateral (y) coordinate
    centre = [cs.frac[idx].mean(axis=0) for idx in cs.atoms]
    span = layers + n_lateral + 4
    copies = []
    for ci, f in enumerate(centre):
        for u in range(-3 * span, 3 * span + 1):
            for v in range(-3 * span, 3 * span + 1):
                p = (f[0] + u) * a + (f[1] + v) * b
                copies.append((float(p @ z_hat), float(p @ y_hat), ci, u, v))
    zs = np.array([x[0] for x in copies])
    level = _cluster(zs, LAYER_TOL)
    levels = sorted({lv for lv in level if lv >= -LAYER_TOL})
    if len(levels) < layers:
        raise CrystalError("not enough chain layers found: enlarge the search")
    chosen = set(levels[:layers])
    picked = [x for x, lv in zip(copies, level) if lv in chosen and -1e-6 <= x[1] < ly - 1e-6]
    per_layer: dict[float, int] = {}
    for x, lv in zip(copies, level):
        if lv in chosen and -1e-6 <= x[1] < ly - 1e-6:
            per_layer[lv] = per_layer.get(lv, 0) + 1
    rot = np.vstack([x_hat, y_hat, z_hat])                     # crystal Cartesian -> slab frame
    out = System(name or f"{s.name}_({h}{k}0)_slab")
    skip = {"uid", "element", "position", "type", "mol", "image"}
    cols = {kk: vv for kk, vv in s.atoms.items() if kk not in skip}
    bonds_all = np.asarray(s.topology["bonds"]["atoms"], np.int64).reshape(-1, 2)
    orders = np.asarray(s.topology["bonds"]["order"], np.float32)
    chain_of = np.full(s.n_atoms, -1)
    for ci, idx in enumerate(cs.atoms):
        chain_of[idx] = ci
    for _, _, ci, u, v in picked:
        idx = cs.atoms[ci]
        local = {int(i): n for n, i in enumerate(idx)}
        base = out.n_atoms
        per = len(idx)
        for p in range(n_c):
            fr = cs.frac[idx] + np.array([u, v, p], float)
            xyz = (fr @ m) @ rot.T
            out.add_atoms(s.atoms["element"][idx], xyz, **{kk: np.array(vv[idx], copy=True) for kk, vv in cols.items()})
        pairs, ords = [], []
        for e in np.flatnonzero(chain_of[bonds_all[:, 0]] == ci):
            i, j = bonds_all[e]
            off = int(cs.bond_c_offset[e])
            for p in range(n_c):
                pairs.append((base + p * per + local[int(i)], base + ((p + off) % n_c) * per + local[int(j)]))
                ords.append(orders[e])
        out.add_bonds(pairs, np.array(ords, np.float32))
    pos = out.positions.copy()
    pos[:, 0] %= lx
    pos[:, 1] %= ly
    z0 = pos[:, 2].min()
    pos[:, 2] -= z0
    out.atoms["position"] = pos
    thick = float(pos[:, 2].max())
    out.cell = Cell(np.diag([lx, ly, thick + vacuum]).astype(float))
    out.meta = copy.deepcopy(s.meta)
    out.meta["slab"] = {"face": f"({h} {k} 0)", "layers": layers, "chains_per_layer": sorted(set(per_layer.values())),
                        "n_c": n_c, "n_lateral": n_lateral, "d_hk0_A": d_hk, "thickness_A": thick,
                        "area_nm2": lx * ly / 100.0, "lattice_vector_in_face": [int(uv[0]), int(uv[1])],
                        "vacuum_A": vacuum}
    return out
