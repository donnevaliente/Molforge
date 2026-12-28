"""Cleaving a crystal along any (h k l) (ADR-0035 §3): the terminations, then the slab.

**Two routes** (ADR-0035 ⚑ c):

* **Molecular crystals** (``crystal.Crystal.kind == "molecular"``, and ionic crystals of molecular ions): MolForge's
  own code. A cut never cuts a molecule: molecules are kept whole and belong to the side of the cut their centre is
  on. The distinct terminations are the cuts between consecutive layers of molecular centres along the normal. For
  each, what the cut costs: the hydrogen bonds (H on N, O or F to N, O or F within ``HB_CUTOFF``) and the close
  intermolecular contacts (atoms within ``CONTACT_CUTOFF``) that cross it, per nm², and the gap between the atoms on
  either side (negative: the faces interlock). Fewer hydrogen bonds and contacts cut is the usual cleavage plane; the
  list is ordered that way and the first is the default.
* **Extended and ionic solids** (chains, layers, frameworks, salts of single ions): pymatgen's ``SlabGenerator``
  (MIT) finds the distinct terminations (``Slab.shift``); MolForge counts the bonds each cuts (bulk minus slab, per
  face, per nm², with the crystal's own bond rule) and states whether the slab is symmetric, polar and stoichiometric.
  Oxidation states for the polarity are pymatgen's guess, stated in the report.

**Polarity and symmetry** (ADR-0035 ⚑ b): a slab whose two faces are the same termination (a symmetry of the slab
takes z to −z) has no net dipole. Symmetric slabs are the default; a polar termination is listed and can be chosen,
with its dipole along the normal stated (Debye per nm² of surface; for molecular crystals from Gasteiger charges, an
estimate for comparing terminations: the force field's charges set the simulation's). For an extended solid whose
chosen termination is not symmetric, ``symmetric=True`` asks pymatgen to remove atoms from one face until both faces
match, and the report gives the composition that results; a symmetric slab left with a net formal charge
(a polar ionic face such as NaCl (111)) is refused, and the asymmetric one offered with its dipole. A molecular crystal whose
molecular dipoles add up along the normal (a polar point group) has no symmetric slab: every termination is polar, and
it is offered as such. (Urea is not one: its −4 axis along c turns half its molecules over, so (001) is nonpolar.)

**The slab** (``cleave``): its x along the first surface lattice vector, y in the surface, z along the normal; atoms
from z = 0 to the slab's thickness, and ``vacuum`` Å of empty space above, as ``chain_crystal.chain_slab`` makes it,
for the interface builder. ``layers`` counts repeats of the oriented cell along the normal (for the pymatgen route
the thickness is at least ``layers`` interplanar spacings). ``repeats`` multiplies the surface cell. When the
surface lattice is oblique, ``rectangular=True`` looks for a rectangular surface supercell (exact by default; with
``max_strain`` the strain to make it rectangular is accepted and reported).
"""
from __future__ import annotations

import itertools
import math
from dataclasses import dataclass, field

import numpy as np

from ..model.system import Cell, System
from . import crystal as cx

HB_CUTOFF = 2.6              # Å, H···acceptor
CONTACT_CUTOFF = 3.5         # Å, any two atoms of different molecules
LAYER_TOL = 0.05             # Å, molecular centres closer than this along the normal are one layer
E_A_TO_DEBYE = 4.80320
HB_ATOMS = {7, 8, 9}


class CleaveError(ValueError):
    pass


@dataclass
class Termination:
    index: int
    route: str                       # "molecular" | "pymatgen"
    shift: float                     # where the cut is: Å along the normal (molecular), pymatgen's fractional shift
    symmetric: bool
    polar: bool
    dipole_D_nm2: float              # the slab's dipole along the normal per nm² of surface (one surface cell, layers)
    stoichiometric: bool
    bonds_cut_nm2: float = 0.0       # per face
    hbonds_cut_nm2: float = 0.0      # molecular route
    contacts_cut_nm2: float = 0.0    # molecular route
    gap_A: float | None = None       # molecular route
    top: str = ""                    # atoms exposed on each face (within 1 Å of it), per surface cell
    bottom: str = ""
    note: str = ""
    _data: object = field(default=None, repr=False)

    def row(self) -> dict:
        d = {k: v for k, v in self.__dict__.items() if not k.startswith("_")}
        for k in ("shift", "dipole_D_nm2", "bonds_cut_nm2", "hbonds_cut_nm2", "contacts_cut_nm2", "gap_A"):
            if d.get(k) is not None:
                d[k] = round(float(d[k]), 3)
        return d

    def text(self) -> str:
        bits = [f"#{self.index + 1}"]
        if self.route == "molecular":
            bits.append(f"cut at {self.shift:.2f} Å: {self.hbonds_cut_nm2:.2f} H-bonds and {self.contacts_cut_nm2:.1f} "
                        f"contacts cut per nm², gap {self.gap_A:+.2f} Å")
        else:
            bits.append(f"shift {self.shift:.3f}: {self.bonds_cut_nm2:.2f} bonds cut per nm² per face")
        bits.append("symmetric" if self.symmetric else "asymmetric")
        bits.append(f"polar ({self.dipole_D_nm2:+.2f} D/nm²)" if self.polar else "nonpolar")
        if not self.stoichiometric:
            bits.append("non-stoichiometric")
        bits.append(f"top {self.top or '-'}, bottom {self.bottom or '-'}")
        return "; ".join(bits) + (f" ({self.note})" if self.note else "")


def _hkl(hkl) -> tuple[int, int, int]:
    if isinstance(hkl, str):
        t = hkl.replace(",", " ").replace("(", "").replace(")", "").split()
        if len(t) == 1:                      # "001", "1-10"
            s, vals, k = t[0], [], 0
            while k < len(s):
                if s[k] == "-":
                    vals.append(-int(s[k + 1]))
                    k += 2
                else:
                    vals.append(int(s[k]))
                    k += 1
            t = vals
        hkl = tuple(int(x) for x in t)
    hkl = tuple(int(x) for x in hkl)
    if len(hkl) == 4:                        # Miller-Bravais (h k i l): i = -(h + k)
        if hkl[2] != -(hkl[0] + hkl[1]):
            raise CleaveError(f"Miller-Bravais indices {hkl}: i must be -(h + k)")
        hkl = (hkl[0], hkl[1], hkl[3])
    if len(hkl) != 3 or not any(hkl):
        raise CleaveError(f"Miller indices {hkl}: give three integers, not all zero")
    g = math.gcd(math.gcd(abs(hkl[0]), abs(hkl[1])), abs(hkl[2]))
    return tuple(x // g for x in hkl)


def surface_basis(cell: np.ndarray, hkl) -> tuple[np.ndarray, float]:
    """Integer rows (u, v, w): u, v span the (h k l) plane's lattice (reduced), w is a lattice vector to the next
    plane (h·w = 1) with the smallest component in the plane; det = +1. And the interplanar spacing d (Å)."""
    h = np.array(_hkl(hkl))
    M = np.asarray(cell, float)
    recip = np.linalg.inv(M).T
    g = h @ recip
    d = 1.0 / np.linalg.norm(g)
    n_hat = g * d
    N = int(max(abs(h))) + 2
    rng = range(-N, N + 1)
    plane = sorted((np.array(v) for v in itertools.product(rng, rng, rng) if any(v) and int(np.dot(h, v)) == 0),
                   key=lambda v: np.linalg.norm(v @ M))
    area = abs(np.linalg.det(M)) / d
    u = plane[0]
    v = next((x for x in plane[1:] if abs(np.linalg.norm(np.cross(u @ M, x @ M)) - area) < 1e-3 * area), None)
    if v is None:
        raise CleaveError(f"no surface lattice found for {tuple(h)}: try smaller indices")
    for _ in range(20):                      # Gauss reduction in 2D
        if np.linalg.norm(v @ M) < np.linalg.norm(u @ M):
            u, v = v, u
        mu = round(float((u @ M) @ (v @ M)) / float((u @ M) @ (u @ M)))
        if mu == 0:
            break
        v = v - mu * u
    cands = [np.array(x) for x in itertools.product(rng, rng, rng) if int(np.dot(h, x)) == 1]
    w = min(cands, key=lambda x: (np.linalg.norm((x @ M) - ((x @ M) @ n_hat) * n_hat), np.linalg.norm(x @ M)))
    P = np.array([u, v, w])
    if round(float(np.linalg.det(P))) < 0:
        P = np.array([v, u, w])
    if abs(round(float(np.linalg.det(P)))) != 1:
        raise CleaveError(f"the surface cell for {tuple(h)} is not primitive (det {np.linalg.det(P):.0f})")
    return P, float(d)


def _frame(L: np.ndarray) -> np.ndarray:
    """Rows x, y, z of the slab frame: x along u, z along the normal (u × v)."""
    x = L[0] / np.linalg.norm(L[0])
    z = np.cross(L[0], L[1])
    z /= np.linalg.norm(z)
    return np.vstack([x, np.cross(z, x), z])


# --------------------------------------------------------------------------- molecular route
@dataclass
class _Mol:
    z: np.ndarray
    pos: np.ndarray           # Cartesian, whole, original frame
    q: np.ndarray             # Gasteiger charges (estimate)
    hdon: np.ndarray          # bool: H bonded to N/O/F
    acc: np.ndarray           # bool: N/O/F
    species: int = 0          # index into Crystal.species(); atoms in that species' order


def _molecules(cr: cx.Crystal):
    from rdkit.Chem import rdPartialCharges

    from .rdkit_bridge import rdkit_from_system
    sp = cr.species()
    pos = cr.unwrapped()
    out = []
    for k_sp, (m, plist) in enumerate(zip(sp.molecules, sp.placements)):
        rm = rdkit_from_system(m)
        rdPartialCharges.ComputeGasteigerCharges(rm)
        q = np.array([float(a.GetProp("_GasteigerCharge")) for a in rm.GetAtoms()])
        q = np.nan_to_num(q)
        zz = np.asarray(m.atoms["element"], int)
        hdon = np.array([a.GetAtomicNum() == 1 and any(n.GetAtomicNum() in HB_ATOMS for n in a.GetNeighbors())
                         for a in rm.GetAtoms()])
        acc = np.isin(zz, list(HB_ATOMS))
        for idx in plist:
            out.append(_Mol(zz, pos[idx], q, hdon, acc, k_sp))
    return out, sp


def cut_heights(heights, d: float) -> list[float]:
    """The cuts between consecutive layers of molecular centres (heights folded into [0, d)), each in [0, d)."""
    levels: list[float] = []
    for t in np.sort(np.asarray(heights, float)):
        if not levels or t - levels[-1] > LAYER_TOL:
            levels.append(float(t))
    if levels and levels[0] + d - levels[-1] <= LAYER_TOL:
        levels.pop()
    cuts = [0.5 * (levels[k] + (levels[k + 1] if k + 1 < len(levels) else levels[0] + d)) for k in range(len(levels))]
    return [c - d * math.floor(c / d) for c in cuts]


def oriented_body(cr: cx.Crystal, hkl):
    """The crystal's molecules in the slab frame of (h k l), centres folded into [0, d): (body, Ls, d, species)."""
    P, d = surface_basis(cr.cell, hkl)
    L = P @ cr.cell
    R = _frame(L)
    Ls = L @ R.T
    mols, sp = _molecules(cr)
    body = []
    for m in mols:
        p = m.pos @ R.T
        k = math.floor(p.mean(axis=0)[2] / d)
        body.append((p - k * Ls[2], m))
    return body, Ls, d, sp


def _mol_terms(cr: cx.Crystal, hkl, layers: int) -> tuple[list[Termination], dict]:
    P, d = surface_basis(cr.cell, hkl)
    L = P @ cr.cell
    R = _frame(L)
    Ls = L @ R.T                                   # u, v, w in the slab frame (u along x, normal along z)
    area = float(np.linalg.norm(np.cross(Ls[0], Ls[1])))
    mols, sp = _molecules(cr)
    # molecules in the slab frame, centres' heights folded into [0, d)
    body = []
    for m in mols:
        p = m.pos @ R.T
        c = p.mean(axis=0)
        k = math.floor(c[2] / d)
        p = p - k * Ls[2]                          # a lattice translation along w keeps the crystal
        body.append((p, m))
    cuts = cut_heights([p.mean(axis=0)[2] for p, _ in body], d)
    # the infinite crystal near one surface cell: images by u, v (−1..1) and w (−2..2)
    imgs = []
    for (p, m) in body:
        for i, j, k in itertools.product((-1, 0, 1), (-1, 0, 1), (-2, -1, 0, 1, 2)):
            imgs.append((p + i * Ls[0] + j * Ls[1] + k * Ls[2], m, (i, j, k)))
    rows = []
    for c in cuts:
        rows.append(_mol_cut(imgs, c, d, area))
    # the slab's dipole: a neutral molecule's dipole does not depend on where it sits, so every cut gives the same
    mu = sum(float(np.sum(m.q * (p[:, 2]))) - float(np.sum(m.q)) * float(p[:, 2].mean()) for p, m in body)
    net_q = [float(np.sum(m.q)) for _, m in body]
    terms = []
    for k, (c, r) in enumerate(zip(cuts, rows)):
        if any(abs(q) > 0.05 for q in net_q):       # molecular ions: the dipole depends on the cut
            sel = [(p, m) for p, m in _slab_mols(body, Ls, c, d, 1)]
            dip = sum(float(np.sum(m.q * p[:, 2])) for p, m in sel)
        else:
            dip = mu
        dip_nm2 = dip * layers * E_A_TO_DEBYE / (area / 100.0)
        terms.append(Termination(k, "molecular", c, False, abs(dip_nm2) > 0.05, dip_nm2, True,
                                 hbonds_cut_nm2=r["hb"] / (area / 100), contacts_cut_nm2=r["contacts"] / (area / 100),
                                 gap_A=r["gap"], top=r["top"], bottom=r["bottom"]))
    # equivalent cuts (the same costs and faces) listed once
    uniq: list[Termination] = []
    for t in terms:
        key = (round(t.hbonds_cut_nm2, 2), round(t.contacts_cut_nm2, 1), round(t.gap_A, 2), t.top, t.bottom)
        if not any((round(u.hbonds_cut_nm2, 2), round(u.contacts_cut_nm2, 1), round(u.gap_A, 2), u.top, u.bottom)
                   == key for u in uniq):
            uniq.append(t)
    uniq.sort(key=lambda t: (round(t.hbonds_cut_nm2, 3), round(t.contacts_cut_nm2, 2), -t.gap_A))
    for k, t in enumerate(uniq):
        t.index = k
        t.symmetric = _slab_symmetric(build_molecular(cr, hkl, t.shift, layers, (1, 1), 10.0, _cache=(body, Ls, d,
                                                                                                    sp))[0])
        if t.symmetric:
            t.polar = False
    return uniq, {"P": P, "d": d, "area": area, "Ls": Ls, "body": body, "species": sp}


def _mol_cut(imgs, c, d, area):
    from scipy.spatial import cKDTree
    above, below = [], []
    for p, m, ijk in imgs:
        h = p.mean(axis=0)[2]
        if c <= h < c + d:
            above.append((p, m, ijk))
        elif c - d <= h < c:
            below.append((p, m, ijk))
    # count pairs with the "above" atom in the central surface cell (i = j = 0), so each pair is counted once per cell
    A = [(p, m) for p, m, ijk in above if ijk[0] == 0 and ijk[1] == 0]
    B = [(p, m) for p, m, _ in below]
    bp = np.vstack([p for p, _ in B])
    bz = np.concatenate([m.z for _, m in B])
    bh = np.concatenate([m.hdon for _, m in B])
    ba = np.concatenate([m.acc for _, m in B])
    tree = cKDTree(bp)
    hb = contacts = 0
    for p, m in A:
        for a, nb in enumerate(tree.query_ball_point(p, CONTACT_CUTOFF)):
            contacts += len(nb)
            for b in nb:
                dd = np.linalg.norm(p[a] - bp[b])
                if dd <= HB_CUTOFF and ((m.hdon[a] and ba[b]) or (m.acc[a] and bh[b])):
                    hb += 1
    top_b = max(float(p[:, 2].max()) for p, _ in B)
    low_a = min(float(p[:, 2].min()) for p, _ in A)
    del bz
    return {"hb": hb, "contacts": contacts, "gap": low_a - top_b,
            "top": _exposed([(p, m) for p, m, ijk in below if ijk[0] == 0 and ijk[1] == 0], top_b, +1),
            "bottom": _exposed(A, low_a, -1)}


def _exposed(mols, face, sign) -> str:
    from ase.data import chemical_symbols
    cnt: dict[str, int] = {}
    for p, m in mols:
        for zz, h in zip(m.z, p[:, 2]):
            if abs(h - face) <= 1.0:
                s = chemical_symbols[int(zz)]
                cnt[s] = cnt.get(s, 0) + 1
    return " ".join(f"{k}{v if v > 1 else ''}" for k, v in sorted(cnt.items()))


def _slab_mols(body, Ls, c, d, layers, span: float | None = None):
    top = c + (span if span is not None else layers * d)
    for p, m in body:
        h = p.mean(axis=0)[2]
        for k in range(-1, layers + 2):
            hk = h + k * d
            if c <= hk < top:
                yield p + k * Ls[2], m


def build_molecular(cr: cx.Crystal, hkl, cut: float, layers: int, repeats=(1, 1), vacuum: float = 30.0,
                    name: str | None = None, _cache=None, span: float | None = None) -> tuple[System, dict]:
    """The slab of whole molecules between the cut at height ``cut`` (Å, in [0, d)) and ``layers`` periods above
    (or ``span`` Å above, for a slice thinner than a period: ADR-0048's d_hkl / n)."""
    if _cache is None:
        P, d = surface_basis(cr.cell, hkl)
        L = P @ cr.cell
        R = _frame(L)
        Ls = L @ R.T
        mols, sp = _molecules(cr)
        body = []
        for m in mols:
            p = m.pos @ R.T
            k = math.floor(p.mean(axis=0)[2] / d)
            body.append((p - k * Ls[2], m))
    else:
        body, Ls, d, sp = _cache
    na, nb = int(repeats[0]), int(repeats[1])
    A, B = na * Ls[0], nb * Ls[1]
    tri2 = np.array([[A[0], A[1]], [B[0], B[1]]])
    inv2 = np.linalg.inv(tri2)
    s = System(name or f"{cr.name}_({''.join(str(x) for x in _hkl(hkl))})_slab")
    mol_id = 0
    for p, m in _slab_mols(body, Ls, cut, d, max(1, layers), span):
        for i in range(na):
            for j in range(nb):
                q = p + i * Ls[0] + j * Ls[1]
                f = q.mean(axis=0)[:2] @ inv2
                q = q - np.floor(f[0]) * A - np.floor(f[1]) * B
                mol_id += 1
                s.add_atoms(m.z, q, formal_charge=np.zeros(len(m.z), np.int8), mol=np.full(len(m.z), mol_id),
                            crystal_species=np.full(len(m.z), m.species, np.int64))
    if s.n_atoms == 0:
        raise CleaveError("the slab is empty")
    pos = s.positions.copy()
    z0 = pos[:, 2].min()
    pos[:, 2] -= z0
    s.atoms["position"] = pos
    thick = float(pos[:, 2].max())
    s.cell = Cell(np.array([[A[0], 0.0, 0.0], [B[0], B[1], 0.0], [0.0, 0.0, thick + vacuum]]))
    # bonds within each molecule, from the crystal's rule (molecules are whole)
    from scipy.spatial import cKDTree
    r = cx._radii(np.asarray(s.atoms["element"], int))
    tree = cKDTree(pos)
    mol = np.asarray(s.atoms["mol"])
    pairs = [(i, j) for i, j in tree.query_pairs(2 * r.max() + 0.01)
             if mol[i] == mol[j] and np.linalg.norm(pos[i] - pos[j]) <= r[i] + r[j] and r[i] > 0 and r[j] > 0]
    if pairs:
        s.add_bonds(sorted(pairs))
    info = {"thickness_A": thick, "d_hkl_A": d, "layers": layers, "area_nm2": float(abs(np.cross(A, B)[2])) / 100,
            "molecules": mol_id, "repeats": [na, nb]}
    return s, info


def _slab_symmetric(s: System) -> bool:
    """A symmetry of the slab that takes z to −z (spglib on the slab with its vacuum)."""
    import spglib
    cell = (np.asarray(s.cell.matrix, float), (s.positions @ np.linalg.inv(s.cell.matrix)) % 1.0,
            np.asarray(s.atoms["element"], int))
    ds = spglib.get_symmetry(cell, symprec=0.05)
    if ds is None:
        return False
    return any(R[2, 2] == -1 for R in ds["rotations"])


# --------------------------------------------------------------------------- pymatgen route
def _bond_dict(cr: cx.Crystal) -> dict:
    bonds, _, _, _ = cr.graph()
    sym = cr.symbols()
    cart = cr.cell
    out: dict = {}
    for i, j, s in bonds:
        dd = float(np.linalg.norm((cr.frac[j] + np.array(s) - cr.frac[i]) @ cart))
        key = tuple(sorted((sym[i], sym[j])))
        out[key] = max(out.get(key, 0.0), dd + 0.02)
    return out


def _bond_count(z, frac, cell, pbc) -> int:
    from ase import Atoms
    from ase.neighborlist import neighbor_list
    a = Atoms(numbers=z, scaled_positions=frac, cell=cell, pbc=pbc)
    r = cx._radii(np.asarray(z))
    if r.max() == 0:
        return 0
    i, j = neighbor_list("ij", a, list(np.where(r > 0, r, 1e-3)))
    ok = (r[i] > 0) & (r[j] > 0)
    return int(ok.sum()) // 2


def _pmg_generator(cr: cx.Crystal, hkl, layers: int, vacuum: float):
    from pymatgen.core.surface import SlabGenerator
    st = cr.pymatgen()
    try:
        st.add_oxidation_state_by_guess()
        oxi = "pymatgen's guess: " + ", ".join(sorted({f"{sp.symbol}{sp.oxi_state:+g}" for sp in st.species}))
    except Exception as e:
        oxi = f"none (pymatgen could not guess them: {e}); polarity from the geometry only"
    gen = SlabGenerator(st, _hkl(hkl), min_slab_size=layers, min_vacuum_size=max(1, round(vacuum / 2.0)),
                        in_unit_planes=True, center_slab=True, primitive=False, lll_reduce=True, reorient_lattice=True)
    return gen, oxi


def _pmg_terms(cr: cx.Crystal, hkl, layers: int, vacuum: float) -> tuple[list[Termination], dict]:
    gen, oxi = _pmg_generator(cr, hkl, layers, vacuum)
    bonds = _bond_dict(cr)
    slabs = gen.get_slabs(bonds=bonds or None, max_broken_bonds=10 ** 6, symmetrize=False)
    if not slabs:
        raise CleaveError(f"pymatgen found no slab for {_hkl(hkl)}")
    ouc = gen.oriented_unit_cell
    z_ouc = np.array([sp.Z for sp in ouc.species])
    per_atom = 2.0 * _bond_count(z_ouc, ouc.frac_coords, ouc.lattice.matrix, True) / len(ouc)
    terms = []
    for k, sl in enumerate(slabs):
        z = np.array([sp.Z for sp in sl.species])
        nb = _bond_count(z, sl.frac_coords, sl.lattice.matrix, (True, True, False))
        bulk = per_atom * len(sl) / 2.0
        area = float(sl.surface_area)
        cut = max(0.0, (bulk - nb) / 2.0) / (area / 100.0)
        try:
            polar, dip = bool(sl.is_polar()), float(np.dot(sl.dipole, sl.normal))
        except Exception:
            polar, dip = False, 0.0
        comp_ok = sl.composition.reduced_formula == ouc.composition.reduced_formula
        top, bottom = _faces_pmg(sl)
        terms.append(Termination(k, "pymatgen", float(sl.shift), bool(sl.is_symmetric()), polar,
                                 dip * E_A_TO_DEBYE / (area / 100.0), comp_ok, bonds_cut_nm2=cut, top=top,
                                 bottom=bottom, _data=sl))
    terms.sort(key=lambda t: (not t.symmetric, t.polar, round(t.bonds_cut_nm2, 3)))
    for k, t in enumerate(terms):
        t.index = k
    return terms, {"generator": gen, "oxidation_states": oxi}


def _faces_pmg(sl) -> tuple[str, str]:
    cart = sl.cart_coords @ np.asarray(sl.normal)
    syms = [sp.symbol for sp in sl.species]

    def face(sel):
        cnt: dict[str, int] = {}
        for s in sel:
            cnt[s] = cnt.get(s, 0) + 1
        return " ".join(f"{k}{v if v > 1 else ''}" for k, v in sorted(cnt.items()))
    hi, lo = cart.max(), cart.min()
    return (face([s for s, h in zip(syms, cart) if hi - h <= 1.0]), face([s for s, h in zip(syms, cart) if h - lo <= 1.0]))


# --------------------------------------------------------------------------- public
def route_of(cr: cx.Crystal) -> str:
    if cr.kind == "molecular":
        return "molecular"
    if cr.kind == "ionic" and any(len(g) > 1 for g in cr.molecules()):
        return "molecular"
    return "pymatgen"


@dataclass
class Terminations:
    crystal: cx.Crystal
    hkl: tuple[int, int, int]
    route: str
    layers: int
    vacuum: float
    terms: list[Termination]
    info: dict

    def text(self) -> str:
        h = "".join(str(x) for x in self.hkl)
        head = (f"({h}) of {self.crystal.name}: {len(self.terms)} distinct termination(s), "
                f"{'whole molecules (MolForge)' if self.route == 'molecular' else 'pymatgen SlabGenerator'}")
        if self.route == "molecular":
            head += f"; d = {self.info['d']:.3f} Å, surface cell {self.info['area']:.2f} Å²"
        else:
            head += f"; oxidation states: {self.info['oxidation_states']}"
        return "\n".join([head] + ["  " + t.text() for t in self.terms])


def terminations(cr: cx.Crystal, hkl, layers: int = 3, vacuum: float = 30.0) -> Terminations:
    """The distinct terminations of the (h k l) surface, best first (see the module text)."""
    hkl = _hkl(hkl)
    route = route_of(cr)
    if route == "molecular":
        terms, info = _mol_terms(cr, hkl, layers)
    else:
        terms, info = _pmg_terms(cr, hkl, layers, vacuum)
    return Terminations(cr, hkl, route, layers, vacuum, terms, info)


def rectangular_supercell(L2: np.ndarray, max_det: int = 4, max_strain: float = 1e-4):
    """An integer 2x2 matrix whose rows make a rectangular cell from the surface vectors ``L2`` (2x2, rows), the
    strain needed (largest principal, 2D Green-Lagrange), or None."""
    best = None
    rng = range(-max_det, max_det + 1)
    for m in itertools.product(rng, repeat=4):
        Q = np.array(m).reshape(2, 2)
        det = round(float(np.linalg.det(Q)))
        if det <= 0 or det > max_det:
            continue
        V = Q @ L2
        G = V @ V.T
        Gt = np.diag(np.diag(G))
        Vi = np.linalg.inv(V)
        E = 0.5 * (Vi @ Gt @ Vi.T - np.eye(2))
        st = float(np.max(np.abs(np.linalg.eigvalsh(0.5 * (E + E.T)))))
        if st > max_strain:
            continue
        key = (round(st, 6), det, float(np.linalg.norm(V[0]) + np.linalg.norm(V[1])))
        if best is None or key < best[0]:
            best = (key, Q, st)
    return None if best is None else (best[1], best[2])


def cleave(cr: cx.Crystal, hkl, termination: int = 0, layers: int = 3, vacuum: float = 30.0, repeats=(1, 1),
           symmetric: bool = True, rectangular: bool = True, max_strain: float = 1e-4, name: str | None = None,
           terms: Terminations | None = None) -> tuple[System, dict]:
    """The slab: (System, report). ``symmetric``: refuse an asymmetric termination of a molecular crystal unless no
    symmetric one exists (then it is built and labelled polar), and make an extended solid's slab symmetric with
    pymatgen when its termination is not. ``rectangular``: a rectangular surface supercell when the surface lattice
    is oblique and one exists within ``max_strain``."""
    hkl = _hkl(hkl)
    T = terms if terms is not None and terms.hkl == hkl and terms.layers == layers else terminations(cr, hkl, layers,
                                                                                                    vacuum)
    if not 0 <= termination < len(T.terms):
        raise CleaveError(f"termination {termination + 1}: ({''.join(map(str, hkl))}) has {len(T.terms)}")
    t = T.terms[termination]
    notes = []
    if T.route == "molecular":
        if symmetric and not t.symmetric and any(u.symmetric for u in T.terms):
            raise CleaveError(f"termination {termination + 1} is not symmetric; "
                              f"{', '.join(str(u.index + 1) for u in T.terms if u.symmetric)} are (or ask for an "
                              "asymmetric slab)")
        if not t.symmetric:
            notes.append("no termination gives a symmetric slab: its dipole is stated" if not any(
                u.symmetric for u in T.terms) else "asymmetric termination chosen")
        info = T.info
        slab, geo = build_molecular(cr, hkl, t.shift, layers, (1, 1), vacuum, name,
                                    _cache=(info["body"], info["Ls"], info["d"], info["species"]))
    else:
        sl = t._data
        if symmetric and not t.symmetric:
            sym = [s for s in T.info["generator"].get_slabs(bonds=_bond_dict(cr) or None, max_broken_bonds=10 ** 6,
                                                             symmetrize=True)
                   if abs(float(s.shift) - t.shift) < 1e-6]
            if not sym:
                raise CleaveError(f"termination {termination + 1} could not be made symmetric; choose another or ask "
                                  "for an asymmetric slab")
            removed = len(sl) - len(sym[0])
            sl = sym[0]
            try:
                q = float(sum(getattr(sp, "oxi_state", 0) or 0 for sp in sl.species))
            except Exception:
                q = 0.0
            if abs(q) > 1e-6:
                raise CleaveError(f"termination {termination + 1} made symmetric by pymatgen loses {removed} atom(s) "
                                  f"and is left with a net formal charge of {q:+g} e ({sl.composition.formula}). "
                                  "Build the asymmetric slab instead (its dipole is stated), or choose another face")
            notes.append(f"made symmetric by pymatgen: {removed} atom(s) removed from one face; composition "
                         f"{sl.composition.formula}" + ("" if sl.composition.reduced_formula ==
                                                        cr.pymatgen().composition.reduced_formula else
                                                        " (non-stoichiometric)")
)
        slab, geo = _slab_from_pmg(sl, vacuum, name or f"{cr.name}_({''.join(str(x) for x in hkl)})_slab")
    slab, lat = _lateral(slab, repeats, rectangular, max_strain, extended=T.route == "pymatgen")
    notes.extend(lat)
    rep = {"hkl": list(hkl), "route": T.route, "termination": t.row(), "layers": layers, "vacuum_A": vacuum,
           "thickness_A": float(slab.positions[:, 2].max()), "area_nm2": float(abs(np.linalg.det(
               slab.cell.matrix[:2, :2]))) / 100, "atoms": slab.n_atoms, "notes": notes,
           "crystal": cr.report(), **({k: v for k, v in geo.items() if k in ("d_hkl_A",)})}
    if T.route == "pymatgen":
        rep["oxidation_states"] = T.info["oxidation_states"]
    slab.meta["slab"] = rep
    slab.meta["crystal"] = cr.report()
    return slab, rep


def _slab_from_pmg(sl, vacuum: float, name: str) -> tuple[System, dict]:
    sl = sl.get_orthogonal_c_slab()
    M = np.asarray(sl.lattice.matrix, float)
    tri, rot = cx.lower_triangular(M)
    pos = np.asarray(sl.cart_coords, float) @ rot.T
    z = np.array([sp.Z for sp in sl.species], int)
    A, B = tri[0], tri[1]
    inv2 = np.linalg.inv(np.array([[A[0], A[1]], [B[0], B[1]]]))
    f = pos[:, :2] @ inv2
    pos[:, :2] -= np.floor(f[:, :1]) * A[:2] + np.floor(f[:, 1:2]) * B[:2]
    pos[:, 2] -= pos[:, 2].min()
    thick = float(pos[:, 2].max())
    s = System(name)
    s.add_atoms(z, pos, formal_charge=np.zeros(len(z), np.int8))
    s.cell = Cell(np.array([[A[0], 0.0, 0.0], [B[0], B[1], 0.0], [0.0, 0.0, thick + vacuum]]))
    _bonds_in_plane(s)
    return s, {"thickness_A": thick}


def _bonds_in_plane(s: System) -> None:
    from ase import Atoms
    from ase.neighborlist import neighbor_list
    z = np.asarray(s.atoms["element"], int)
    r = cx._radii(z)
    if r.max() == 0:
        return
    a = Atoms(numbers=z, positions=s.positions, cell=s.cell.matrix, pbc=(True, True, False))
    i, j = neighbor_list("ij", a, list(np.where(r > 0, r, 1e-3)))
    pairs = sorted({(int(min(x, y)), int(max(x, y))) for x, y in zip(i, j) if x != y and r[x] > 0 and r[y] > 0})
    if pairs:
        s.add_bonds(pairs)


def _lateral(slab: System, repeats, rectangular: bool, max_strain: float,
             extended: bool = False) -> tuple[System, list[str]]:
    """Repeats in the surface plane, through a rectangular supercell first when the surface lattice is oblique."""
    notes = []
    M = np.asarray(slab.cell.matrix, float)
    L2 = M[:2, :2]
    Q = np.eye(2, dtype=int)
    if rectangular and abs(L2[0] @ L2[1]) > 1e-6 * np.linalg.norm(L2[0]) * np.linalg.norm(L2[1]):
        found = rectangular_supercell(L2, max_strain=max_strain)
        if found is None:
            notes.append(f"the surface lattice is oblique (γ = {_gamma(L2):.2f}°) and no rectangular supercell of up to "
                         f"4 cells is within {100 * max_strain:.2f} % strain: the cell stays oblique (b tilted in xy)")
        else:
            Q, st = found
            notes.append(f"rectangular surface supercell {Q.tolist()} ({round(float(np.linalg.det(Q)))} cells)"
                         + (f", strain {100 * st:.3f} % accepted" if st > 1e-6 else ", exact"))
    Q = np.diag([int(repeats[0]), int(repeats[1])]) @ Q
    if np.array_equal(Q, np.eye(2, dtype=int)):
        return slab, notes
    return _apply_2d(slab, Q, extended), notes


def _gamma(L2) -> float:
    return math.degrees(math.acos(float(L2[0] @ L2[1]) / (np.linalg.norm(L2[0]) * np.linalg.norm(L2[1]))))


def _apply_2d(slab: System, Q: np.ndarray, extended: bool = False) -> System:
    """The slab on the surface supercell whose rows are Q @ (a, b); molecules (bonded groups) are kept whole and
    wrapped by their centre; the new cell made rectangular when Q's cell is within a small strain of it (atoms then
    keep their fractional in-plane coordinates)."""
    M = np.asarray(slab.cell.matrix, float)
    L2 = M[:2, :2]
    V = Q @ L2
    rect = abs(V[0] @ V[1]) <= 1e-3 * np.linalg.norm(V[0]) * np.linalg.norm(V[1]) or \
        abs(V[0] @ V[1]) / (np.linalg.norm(V[0]) * np.linalg.norm(V[1])) < 0.05
    det = round(float(np.linalg.det(Q)))
    # lattice translations covering the supercell
    n = int(np.abs(Q).sum()) + 1
    shifts = [i * L2[0] + j * L2[1] for i in range(-n, n + 1) for j in range(-n, n + 1)]
    Vinv = np.linalg.inv(V)
    groups = slab.molecule_ids() if slab.n_bonds else np.arange(1, slab.n_atoms + 1)
    out = System(slab.name)
    pos = slab.positions
    keep_cols = {k: v for k, v in slab.atoms.items() if k not in ("uid", "element", "position", "type", "mol",
                                                                   "image")}
    bonds = np.asarray(slab.topology["bonds"]["atoms"], int).reshape(-1, 2) if slab.n_bonds else np.zeros((0, 2), int)
    gid_list = np.unique(groups)
    members = {g: np.flatnonzero(groups == g) for g in gid_list}
    gid_seen: list = []
    for g in ([] if extended else gid_list):
        idx = members[g]
        cen = pos[idx, :2].mean(axis=0)
        for sh in shifts:
            f = (cen + sh) @ Vinv
            if np.all(f >= -1e-9) and np.all(f < 1 - 1e-9):
                base = out.n_atoms
                p = pos[idx].copy()
                p[:, :2] += sh
                out.add_atoms(slab.atoms["element"][idx], p, mol=np.full(len(idx), len(gid_seen) + 1),
                              **{k: np.array(v[idx], copy=True) for k, v in keep_cols.items()})
                gid_seen.append(g)
                loc = {int(a): base + k for k, a in enumerate(idx)}
                pr = [(loc[int(i)], loc[int(j)]) for i, j in bonds if int(i) in loc and int(j) in loc]
                if pr:
                    out.add_bonds(pr)
    if out.n_atoms != det * slab.n_atoms:
        # extended groups (bonded across the in-plane cell): replicate atom by atom and re-perceive bonds
        out = System(slab.name)
        for sh in shifts:
            f = (pos[:, :2] + sh) @ Vinv
            sel = np.all(f >= -1e-9, axis=1) & np.all(f < 1 - 1e-9, axis=1)
            if sel.any():
                p = pos[sel].copy()
                p[:, :2] += sh
                out.add_atoms(slab.atoms["element"][sel], p, **{k: np.array(v[sel], copy=True)
                                                                for k, v in keep_cols.items()})
        if out.n_atoms != det * slab.n_atoms:
            raise CleaveError(f"the surface supercell has {out.n_atoms} atoms, not {det} × {slab.n_atoms}")
        newc = _cell2(V, M, rect)
        out.cell = Cell(newc)
        if rect:
            _affine_2d(out, V, newc)
        _bonds_in_plane(out)
    else:
        newc = _cell2(V, M, rect)
        out.cell = Cell(newc)
        if rect:
            _affine_2d(out, V, newc, rigid=out.molecule_ids() if out.n_bonds else None)
    out.meta = dict(slab.meta)
    return out


def _cell2(V, M, rect):
    a = float(np.linalg.norm(V[0]))
    if rect:
        b = float(np.linalg.norm(V[1]))
        return np.array([[a, 0, 0], [0, b, 0], [0, 0, M[2, 2]]], float)
    x = V[0] / a
    bx = float(V[1] @ x)
    by = float(abs(V[0][0] * V[1][1] - V[0][1] * V[1][0]) / a)
    return np.array([[a, 0, 0], [bx, by, 0], [0, 0, M[2, 2]]], float)


def _affine_2d(s: System, V, newc, rigid=None):
    """Map in-plane positions from the supercell V to the rectangular cell (fractional coordinates kept; molecules
    moved rigidly by their centres when ``rigid`` gives their ids)."""
    T2 = newc[:2, :2]
    Vinv = np.linalg.inv(V)
    pos = s.positions.copy()
    a = V[0] / np.linalg.norm(V[0])
    rot2 = np.array([a, [-a[1], a[0]]])
    if rigid is None:
        pos[:, :2] = (pos[:, :2] @ Vinv) @ T2
    else:
        for g in np.unique(rigid):
            idx = np.flatnonzero(rigid == g)
            cen = pos[idx, :2].mean(axis=0)
            pos[idx, :2] = (cen @ Vinv) @ T2 + (pos[idx, :2] - cen) @ rot2.T
    s.atoms["position"] = pos


def assemble_slab(slab: System, sp: cx.Species, typed: list[System], name: str | None = None) -> System:
    """A molecular slab (``cleave`` on the molecular route) with every molecule typed as its species: ``typed[k]`` a
    typed copy of ``sp.molecules[k]`` (``sp`` = the crystal's ``species()``). Molecules keep their slab coordinates."""
    if "crystal_species" not in slab.atoms:
        raise CleaveError(f"{slab.name} is not a molecular slab (no species per atom)")
    if len(typed) != len(sp.molecules):
        raise CleaveError(f"{len(sp.molecules)} species, {len(typed)} typed molecules")
    mol = np.asarray(slab.atoms["mol"])
    spc = np.asarray(slab.atoms["crystal_species"])
    groups: dict[int, list[np.ndarray]] = {}
    for g in np.unique(mol):
        idx = np.flatnonzero(mol == g)
        k = int(spc[idx[0]])
        if len(idx) != typed[k].n_atoms or not np.array_equal(np.asarray(slab.atoms["element"])[idx],
                                                               np.asarray(typed[k].atoms["element"])):
            raise CleaveError(f"molecule {g} of the slab is not species {k + 1} atom by atom")
        groups.setdefault(k, []).append(slab.positions[idx])
    from .packmol import combine_forcefields
    out = System(name or slab.name)
    out.meta = dict(slab.meta)
    combine_forcefields(out, list(typed))      # the styles, charges and force-field record, and the mixing guard
    for k in sorted(groups):
        out.replicate_molecule(typed[k], groups[k])
    out.cell = Cell(np.asarray(slab.cell.matrix, float).copy())
    out.meta["slab"] = dict(slab.meta.get("slab", {}), species=[[typed[k].name, len(groups[k])] for k in sorted(groups)])
    return out
