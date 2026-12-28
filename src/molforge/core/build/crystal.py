"""General crystals (ADR-0035 §1-2): read, classify, supercells, and the molecules of a molecular crystal.

* **Reading** (``read_crystal``): CIF (the chain-crystal reader's site expansion, any space group, the arrangement
  question for partly occupied sites, deuterium read as hydrogen), POSCAR/CONTCAR (VASP) and extended XYZ (a cell in
  the comment line). The space group is named by spglib (BSD-3) at ``SYMPREC``.
* **Bonds across the cell** by covalent radii (RDKit's, x ``BOND_SCALE``, the importer's rule), found with ASE's
  neighbour list so that cells shorter than a bond's reach are handled. Atoms of groups 1 and 2 (Li-Cs, Mg-Ba) are
  never bonded: their solids are ionic.
* **The kind** of crystal, from the bonded groups and how many independent lattice directions each repeats along:
  ``molecular`` (every group finite, at least one with more than one atom), ``ionic`` (single atoms or ions only, or
  molecular ions with them), ``chain`` (a group repeats along one direction), ``layered`` (two), ``framework``
  (three). ADR-0035 ⚑ c: molecular crystals are cut by MolForge's own code between whole molecules; the others by
  pymatgen (``build/cleave.py``).
* **Molecules** (``Crystal.molecules``): every finite group made whole across the cell. ``species`` gives each
  distinct molecule once, with bond orders perceived as an imported file's are (``io.importers``), and the map of every
  molecule onto its species' atom order, so that the species can be typed and charged once each (as a packed liquid's
  are) and put back at the crystal's positions (``assemble``).
* **Supercells** by a 3x3 integer matrix (``supercell``), and **near-orthogonal supercells** (``near_orthogonal``)
  offered with their strain (ADR-0035 ⚑ a): the Green-Lagrange strain that takes the supercell to the orthorhombic
  cell with the same edge lengths. The user accepts it (``orthogonalise``); molecules then move rigidly with their
  centres (their bonds are not strained), atoms of extended solids move with the cell.
"""
from __future__ import annotations

import hashlib
import itertools
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..model.system import Cell, System

BOND_SCALE = 1.3            # x (r_i + r_j), RDKit covalent radii: the importer's rule
IONIC = {3, 11, 19, 37, 55, 12, 20, 38, 56}      # Li Na K Rb Cs, Mg Ca Sr Ba: never bonded
SYMPREC = 1e-3              # Å, spglib's tolerance for naming the space group
AVOGADRO = 6.02214076e23

KINDS = ("molecular", "ionic", "chain", "layered", "framework")


class CrystalError(ValueError):
    pass


@dataclass
class Crystal:
    """A periodic crystal: atoms (fractional coordinates in [0, 1)) in a cell whose rows are a, b, c (Å)."""

    name: str
    z: np.ndarray
    frac: np.ndarray
    cell: np.ndarray
    meta: dict = field(default_factory=dict)
    _graph: tuple | None = field(default=None, repr=False)

    # ---- basic
    @property
    def n_atoms(self) -> int:
        return len(self.z)

    @property
    def volume(self) -> float:
        return float(abs(np.linalg.det(self.cell)))

    def symbols(self) -> list[str]:
        from ase.data import chemical_symbols
        return [chemical_symbols[int(x)] for x in self.z]

    def mass(self) -> float:
        from ase.data import atomic_masses
        return float(sum(atomic_masses[int(x)] for x in self.z))

    def density(self) -> float:
        """g/cm³."""
        return self.mass() / AVOGADRO / (self.volume * 1e-24)

    def formula(self) -> str:
        from ase import Atoms
        return Atoms(numbers=self.z).get_chemical_formula(mode="hill")

    def cellpar(self) -> list[float]:
        from ase.geometry import cell_to_cellpar
        return [float(x) for x in cell_to_cellpar(self.cell)]

    def cartesian(self) -> np.ndarray:
        return self.frac @ self.cell

    def space_group(self) -> str:
        """International symbol and number, from spglib."""
        import spglib
        sg = spglib.get_spacegroup((self.cell, self.frac, self.z), symprec=SYMPREC)
        return sg or "P1 (1)"

    def narrow_note(self, cutoff: float | None = None) -> str | None:
        """For a crystal of bonded molecules narrower than twice the pair cutoff: the supercell an MD run needs
        (``nonbonded.narrow_cell``), else None."""
        from ..ff import nonbonded as nb
        cutoff = nb.CUTOFF if cutoff is None else cutoff
        if not any(len(g) > 1 for g in self.molecules()):
            return None
        from ..model.system import Cell, perpendicular_widths
        w = perpendicular_widths(Cell(np.asarray(self.cell, float)))
        if all(x >= 2.0 * cutoff - 1e-6 for x in w):
            return None
        import math
        reps = [max(1, math.ceil(2.0 * cutoff / x - 1e-9)) for x in w]
        return (f"for MD: the cell is {', '.join(f'{x:.2f}' for x in w)} Å across, narrower than twice the "
                f"{cutoff:g} Å cutoff; use a supercell of at least {reps[0]} × {reps[1]} × {reps[2]} (LAMMPS would "
                "otherwise drop interactions with the periodic images of each atom's bonded neighbours)")

    def ase(self):
        from ase import Atoms
        return Atoms(numbers=self.z, scaled_positions=self.frac, cell=self.cell, pbc=True)

    def pymatgen(self):
        from pymatgen.core import Lattice, Structure
        return Structure(Lattice(self.cell), [int(x) for x in self.z], self.frac)

    # ---- bonds and groups
    def graph(self):
        """(bonds, groups, dims, shift_of): bonds as (i, j, image of j) with i < j or i == j across a boundary;
        the bonded groups (atom indices); each group's periodic dimension (0 = a finite molecule); and each atom's
        cell offset that makes its group whole."""
        if self._graph is None:
            self._graph = _graph(self.z, self.frac, self.cell)
        return self._graph

    @property
    def kind(self) -> str:
        _, groups, dims, _ = self.graph()
        top = max(dims) if dims else 0
        if top:
            return KINDS[1 + top]
        if all(len(g) == 1 for g in groups) or any(len(g) == 1 and int(self.z[g[0]]) in IONIC for g in groups):
            return "ionic"
        return "molecular"

    def molecules(self) -> list[np.ndarray]:
        """The finite groups (whole molecules or ions), as atom index arrays."""
        _, groups, dims, _ = self.graph()
        return [np.asarray(g) for g, d in zip(groups, dims) if d == 0]

    def unwrapped(self) -> np.ndarray:
        """Cartesian positions with every finite group whole (its first atom in the cell)."""
        _, _, _, shift = self.graph()
        return (self.frac + shift) @ self.cell

    def bond_pairs(self) -> list[tuple[int, int]]:
        """Bonds between distinct atoms, as a System keeps them (the minimum image closes a bond across the cell)."""
        bonds, _, _, _ = self.graph()
        return sorted({(min(i, j), max(i, j)) for i, j, _ in bonds if i != j})

    def report(self) -> dict:
        _, groups, dims, _ = self.graph()
        mols = self.molecules()
        return {"name": self.name, "formula": self.formula(), "space_group": self.space_group(),
                "cellpar": [round(x, 4) for x in self.cellpar()], "atoms": self.n_atoms, "kind": self.kind,
                "molecules": len(mols), "extended_groups": sum(1 for d in dims if d),
                "density_g_cm3": round(self.density(), 4), **{k: v for k, v in self.meta.items()
                                                              if k in ("file", "sha256", "block", "space_group_file",
                                                                       "arrangement_note", "deuterium_note",
                                                                       "supercell", "strain")}}

    def report_text(self) -> str:
        r = self.report()
        a, b, c, al, be, ga = r["cellpar"]
        lines = [f"{self.name}: {r['formula']}, {r['atoms']} atoms in the cell, space group {r['space_group']}",
                 f"cell a {a:.4f} b {b:.4f} c {c:.4f} Å, α {al:.2f} β {be:.2f} γ {ga:.2f}°; "
                 f"density {r['density_g_cm3']:.4f} g/cm³",
                 f"kind: {r['kind']}" + (f" ({r['molecules']} {'ions' if r['kind'] == 'ionic' else 'molecules'} "
                                         f"in the cell)" if r["molecules"] else "")
                 + (f", {r['extended_groups']} extended group(s)" if r["extended_groups"] else "")]
        for k in ("arrangement_note", "deuterium_note", "supercell", "strain"):
            if k in r:
                lines.append(f"{k.replace('_note', '').replace('_', ' ')}: {r[k]}")
        return "\n".join(lines)

    # ---- the molecular crystal's species
    def species(self, charge: int = 0) -> Species:
        return species(self, charge)

    # ---- as a System
    def system(self, name: str | None = None) -> System:
        """The cell as an untyped ``System``: whole molecules, bonds, one ``mol`` id per bonded group."""
        s = System(name or self.name)
        _, groups, _, _ = self.graph()
        mol = np.zeros(self.n_atoms, np.int64)
        for k, g in enumerate(groups):
            mol[g] = k + 1
        s.add_atoms(self.z, self.unwrapped(), formal_charge=np.zeros(self.n_atoms, np.int8), mol=mol)
        pairs = self.bond_pairs()
        if pairs:
            s.add_bonds(pairs)
        s.cell = Cell(lower_triangular(self.cell)[0])
        if not np.allclose(s.cell.matrix, self.cell):
            s.atoms["position"] = s.positions @ lower_triangular(self.cell)[1].T
        s.meta["crystal"] = self.report()
        return s


# --------------------------------------------------------------------------- reading
def read_crystal(path: str | Path, keep: str | None = None, block: str | None = None,
                 name: str | None = None) -> Crystal:
    """A crystal from a CIF, a POSCAR/CONTCAR or an extended XYZ file (see the module text)."""
    path = Path(path)
    if not path.exists():
        raise CrystalError(f"{path} does not exist")
    low = path.name.lower()
    meta: dict = {"file": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    if low.endswith(".cif"):
        atoms, info = _read_cif(path, keep, block)
        meta.update(info)
    else:
        atoms = _read_other(path)
    if not atoms.cell.rank == 3:
        raise CrystalError(f"{path.name} has no 3D cell")
    frac = atoms.get_scaled_positions(wrap=True) % 1.0
    cr = Crystal(name or path.stem.replace(" ", "_"), atoms.get_atomic_numbers().astype(int), frac,
                 np.asarray(atoms.cell.array, float), meta)
    _check_overlaps(cr, path.name)
    return cr


def _read_cif(path: Path, keep, block):
    from . import chain_crystal as cc
    try:
        names = cc.block_names(path)
    except cc.CrystalError as e:
        raise CrystalError(str(e)) from e
    tried = [block] if block is not None else names
    why = []
    for nm in tried:
        try:
            atoms, sg_text, blk, info = cc.cif_atoms(path, keep, nm)
        except cc.CrystalError as e:
            if "partly occupied" in str(e) and "Choose one arrangement" in str(e):
                raise CrystalError(str(e)) from e
            why.append(f"data_{nm}: {e}")
            continue
        info = {"block": blk.name, "space_group_file": sg_text, **info}
        if why:
            info["block_note"] = "; ".join(why)
        return atoms, info
    raise CrystalError(f"{path.name}: no data block gives complete atoms. " + " | ".join(why))


def _read_other(path: Path):
    import ase.io
    low = path.name.lower()
    fmt = ("vasp" if low.startswith(("poscar", "contcar")) or low.endswith((".vasp", ".poscar")) else
           "extxyz" if low.endswith((".extxyz", ".xyz")) else None)
    if fmt is None:
        raise CrystalError(f"{path.name}: a crystal is read from a CIF, a POSCAR/CONTCAR (.vasp) or an extended XYZ "
                           "file")
    try:
        atoms = ase.io.read(path, format=fmt, index=-1)
    except Exception as e:
        raise CrystalError(f"{path.name}: could not be read as {fmt} ({e})") from e
    if not all(atoms.pbc) or atoms.cell.rank < 3:
        raise CrystalError(f"{path.name}: no periodic cell (an XYZ file needs Lattice=\"...\" in its comment line)")
    return atoms


def _check_overlaps(cr: Crystal, label: str) -> None:
    from ase.neighborlist import neighbor_list
    i, j, d = neighbor_list("ijd", cr.ase(), 0.5)
    if len(i):
        raise CrystalError(f"{label}: atoms {i[0] + 1} and {j[0] + 1} are {d[0]:.2f} Å apart: overlapping sites "
                           "(partly occupied sites kept together, or a symmetry expansion that doubled a site)")


# --------------------------------------------------------------------------- bonds and groups
def _radii(z: np.ndarray) -> np.ndarray:
    from rdkit import Chem
    pt = Chem.GetPeriodicTable()
    return np.array([0.0 if int(x) in IONIC else BOND_SCALE * pt.GetRcovalent(int(x)) for x in z])


def _graph(z, frac, cell):
    from ase import Atoms
    from ase.neighborlist import neighbor_list
    atoms = Atoms(numbers=z, scaled_positions=frac, cell=cell, pbc=True)
    r = _radii(np.asarray(z))
    n = len(z)
    if r.max() == 0:
        ii = jj = np.zeros(0, int)
        SS = np.zeros((0, 3), int)
    else:
        ii, jj, SS = neighbor_list("ijS", atoms, list(np.where(r > 0, r, 1e-3)))
    keep = [(int(i), int(j), tuple(int(x) for x in s)) for i, j, s in zip(ii, jj, SS)
            if r[i] > 0 and r[j] > 0 and (i < j or (i == j and tuple(s) > (0, 0, 0)))]
    nb: list[list[tuple[int, np.ndarray]]] = [[] for _ in range(n)]
    for i, j, s in keep:
        nb[i].append((j, np.array(s)))
        nb[j].append((i, -np.array(s)))
    shift = np.zeros((n, 3), int)
    comp = np.full(n, -1)
    groups: list[list[int]] = []
    for start in range(n):
        if comp[start] >= 0:
            continue
        comp[start] = len(groups)
        g, stack = [start], [start]
        while stack:
            a = stack.pop()
            for b, s in nb[a]:
                if comp[b] < 0:
                    comp[b] = comp[start]
                    shift[b] = shift[a] + s
                    g.append(b)
                    stack.append(b)
        groups.append(sorted(g))
    cyc: list[list[np.ndarray]] = [[] for _ in groups]
    for i, j, s in keep:
        v = shift[i] + np.array(s) - shift[j]
        if v.any():
            cyc[comp[i]].append(v)
    dims = [int(np.linalg.matrix_rank(np.array(c))) if c else 0 for c in cyc]
    # a finite group: its atoms moved so that its centre lies in the cell
    for g, d in zip(groups, dims):
        if d == 0:
            cen = (frac[g] + shift[g]).mean(axis=0)
            shift[g] -= np.floor(cen).astype(int)
    return keep, groups, dims, shift


# --------------------------------------------------------------------------- species
@dataclass
class Species:
    """The distinct molecules of a molecular crystal. ``molecules[k]``: an untyped System with bond orders (the first
    copy found, at its crystal coordinates); ``placements[k]``: one (atom indices of the crystal, in the species' atom
    order) per copy in the cell. ``import_result``: the importer's report on the perception."""

    molecules: list[System]
    placements: list[list[np.ndarray]]
    problems: list[str]
    notes: list[str]

    def counts(self) -> list[tuple[str, int]]:
        return [(m.name, len(p)) for m, p in zip(self.molecules, self.placements)]


def _graph_mol(z, pairs):
    from rdkit import Chem
    rw = Chem.RWMol()
    for x in z:
        a = Chem.Atom(int(x))
        a.SetNoImplicit(True)
        rw.AddAtom(a)
    for i, j in pairs:
        rw.AddBond(int(i), int(j), Chem.BondType.SINGLE)
    m = rw.GetMol()
    m.UpdatePropertyCache(strict=False)
    return m


def species(cr: Crystal, charge: int = 0) -> Species:
    """See ``Species``. ``charge``: the total charge of one copy of every distinct molecule together (0 for a crystal of
    neutral molecules or of a 1:1 salt); bond orders are perceived as for a file without them."""
    from rdkit import Chem

    from ..io import importers as im
    mols = cr.molecules()
    if not mols:
        raise CrystalError(f"{cr.name} has no finite molecules (a {cr.kind} crystal)")
    pos = cr.unwrapped()
    pairs = cr.bond_pairs()
    local_pairs = []
    for g in mols:
        idx = {int(a): k for k, a in enumerate(g)}
        local_pairs.append([(idx[i], idx[j]) for i, j in pairs if i in idx and j in idx])
    keys, reps, placements = [], [], []
    graphs = [_graph_mol(cr.z[g], lp) for g, lp in zip(mols, local_pairs)]
    for k, (g, gm) in enumerate(zip(mols, graphs)):
        key = Chem.MolToSmiles(gm, canonical=True)
        if key in keys:
            r = keys.index(key)
            match = gm.GetSubstructMatch(graphs[reps[r]])
            if len(match) != len(g):
                raise CrystalError(f"{cr.name}: molecule {k + 1} has the formula of species {r + 1} but could not be "
                                   "matched onto it atom by atom")
            placements[r].append(g[list(match)])
        else:
            keys.append(key)
            reps.append(k)
            placements.append([g])
    # bond orders: the distinct molecules together, as one file of their bonded fragments (charge split as an import)
    z_all, p_all, b_all, off = [], [], [], 0
    for r in reps:
        g = mols[r]
        z_all.extend(int(x) for x in cr.z[g])
        p_all.append(pos[g])
        b_all.extend((i + off, j + off, 1.0) for i, j in local_pairs[r])
        off += len(g)
    raw = im._Raw(np.array(z_all), np.vstack(p_all), b_all, False)
    notes: list[str] = []
    res = im._finish(Path(cr.meta.get("file") or f"{cr.name}.cif"), "crystal", "MolForge crystal", [raw], charge,
                     cr.name, notes, 0)
    out = []
    for k, m in enumerate(res.molecules):
        m.name = f"{cr.name}_{k + 1}" if len(res.molecules) > 1 else cr.name
        m.meta["crystal_species"] = {"crystal": cr.name, "copies_in_cell": len(placements[k])}
        out.append(m)
    if len(out) != len(reps):
        raise CrystalError(f"{cr.name}: {len(reps)} distinct molecules but {len(out)} were perceived")
    return Species(out, placements, list(res.problems), notes)


def assemble(cr: Crystal, sp: Species, typed: list[System], name: str | None = None) -> System:
    """The crystal (or supercell) as a typed System: every copy of species k gets ``typed[k]``'s types and charges at
    its crystal coordinates. ``sp`` must be ``species(cr)`` (the same cell), ``typed[k]`` a typed copy of
    ``sp.molecules[k]`` (same atom order)."""
    if len(typed) != len(sp.molecules):
        raise CrystalError(f"{len(sp.molecules)} species, {len(typed)} typed molecules")
    from .packmol import combine_forcefields
    pos = cr.unwrapped()
    tri, rot = lower_triangular(cr.cell)
    out = System(name or cr.name)
    combine_forcefields(out, list(typed))      # the styles, charges and force-field record, and the mixing guard
    for k, (t, m) in enumerate(zip(typed, sp.molecules)):
        if t.n_atoms != m.n_atoms or not np.array_equal(np.asarray(t.atoms["element"]), np.asarray(m.atoms["element"])):
            raise CrystalError(f"typed molecule {k + 1} ({t.name}) is not species {k + 1} ({m.name}) atom by atom")
        out.replicate_molecule(t, [pos[idx] @ rot.T for idx in sp.placements[k]])
    out.cell = Cell(tri)
    out.meta["crystal"] = cr.report()
    out.meta["crystal"]["species"] = [[t.name, len(p)] for t, p in zip(typed, sp.placements)]
    return out


# --------------------------------------------------------------------------- cells
def lower_triangular(cell: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The same lattice with a along x and b in the xy plane (LAMMPS's restricted triclinic form), and the rotation
    (apply as ``x @ rot.T``) from the original Cartesian frame."""
    a, b, c = np.asarray(cell, float)
    x = a / np.linalg.norm(a)
    zz = np.cross(a, b)
    zz /= np.linalg.norm(zz)
    y = np.cross(zz, x)
    rot = np.vstack([x, y, zz])
    tri = np.asarray(cell, float) @ rot.T
    if tri[2, 2] < 0:                           # a left-handed cell: c below the ab plane
        raise CrystalError("the cell is left-handed (a, b, c): reorder its vectors")
    tri[np.abs(tri) < 1e-10] = 0.0
    return tri, rot


def supercell(cr: Crystal, matrix, name: str | None = None) -> Crystal:
    """The supercell whose rows are ``matrix`` @ (a, b, c); integer repeats (na, nb, nc) are the diagonal."""
    P = np.asarray(matrix, int)
    if P.shape == (3,):
        P = np.diag(P)
    det = round(float(np.linalg.det(P)))
    if det <= 0:
        raise CrystalError(f"the supercell matrix {P.tolist()} has determinant {det}: it must be positive")
    from ase.build import make_supercell
    big = make_supercell(cr.ase(), P, wrap=True)
    frac = big.get_scaled_positions(wrap=True) % 1.0
    nm = name or (f"{cr.name}_{'x'.join(str(int(x)) for x in np.diag(P))}" if np.count_nonzero(P - np.diag(np.diag(P)))
                  == 0 else f"{cr.name}_sc{det}")
    meta = {k: v for k, v in cr.meta.items() if k not in ("supercell", "strain")}
    meta["supercell"] = (f"{'×'.join(str(int(x)) for x in np.diag(P))}" if np.count_nonzero(P - np.diag(np.diag(P)))
                         == 0 else f"matrix {P.tolist()}") + f" ({det} cells)"
    return Crystal(nm, big.get_atomic_numbers().astype(int), frac, np.asarray(big.cell.array, float), meta)


@dataclass
class OrthoCandidate:
    matrix: list[list[int]]
    cells: int                   # determinant: how many original cells
    lengths: tuple[float, float, float]
    angles: tuple[float, float, float]
    strain: float                # largest principal Green-Lagrange strain (absolute), to reach the orthorhombic cell
    volume_change: float         # fractional

    def text(self) -> str:
        a, b, c = self.lengths
        return (f"{self.matrix}: {self.cells} cells, {a:.3f} × {b:.3f} × {c:.3f} Å, angles "
                f"{self.angles[0]:.2f}/{self.angles[1]:.2f}/{self.angles[2]:.2f}°, strain {100 * self.strain:.2f} %, "
                f"volume {100 * self.volume_change:+.2f} %")


def ortho_strain(cell: np.ndarray) -> tuple[float, float]:
    """The largest principal Green-Lagrange strain and the fractional volume change that take ``cell`` to the
    orthorhombic cell with the same edge lengths (zeroing its metric's off-diagonal terms)."""
    M = np.asarray(cell, float)
    G = M @ M.T
    Gt = np.diag(np.diag(G))
    Minv = np.linalg.inv(M)
    FtF = Minv @ Gt @ Minv.T
    E = 0.5 * (FtF - np.eye(3))
    return float(np.max(np.abs(np.linalg.eigvalsh(0.5 * (E + E.T))))), float(math.sqrt(np.linalg.det(Gt) /
                                                                                        np.linalg.det(G)) - 1.0)


def near_orthogonal(cr: Crystal, max_cells: int = 8, max_strain: float = 0.02, n: int = 2,
                    keep: int = 5) -> list[OrthoCandidate]:
    """Integer supercells (entries in −n..n, at most ``max_cells`` cells) whose orthorhombic approximation needs at
    most ``max_strain``, best first (strain, then size). The exact orthogonal ones have strain 0."""
    M = np.asarray(cr.cell, float)
    rng = range(-n, n + 1)
    vecs = [np.array(v) for v in itertools.product(rng, rng, rng) if any(v)]
    out: dict[tuple, OrthoCandidate] = {}
    # candidate rows: short lattice vectors; the matrix from three of them, nearly perpendicular
    vecs.sort(key=lambda v: np.linalg.norm(v @ M))
    vecs = vecs[:60]
    for r1, r2, r3 in itertools.combinations(range(len(vecs)), 3):
        P = np.array([vecs[r1], vecs[r2], vecs[r3]])
        det = round(float(np.linalg.det(P)))
        if det == 0:
            continue
        if det < 0:
            P[2] = -P[2]
            det = -det
        if det > max_cells:
            continue
        L = P @ M
        lens = np.linalg.norm(L, axis=1)
        cos = [abs(L[1] @ L[2]) / (lens[1] * lens[2]), abs(L[0] @ L[2]) / (lens[0] * lens[2]),
               abs(L[0] @ L[1]) / (lens[0] * lens[1])]
        if max(cos) > 0.2:
            continue
        P = _canonical_rows(P, M)
        if P is None:
            continue
        L = P @ M
        st, dv = ortho_strain(L)
        if st > max_strain:
            continue
        from ase.geometry import cell_to_cellpar
        cp = cell_to_cellpar(L)
        key = (det, round(st, 6), tuple(np.round(cp[:3], 3)))
        if key not in out:
            out[key] = OrthoCandidate(P.tolist(), det, tuple(float(x) for x in cp[:3]),
                                      tuple(float(x) for x in cp[3:]), st, dv)
    return sorted(out.values(), key=lambda c: (round(c.strain, 5), c.cells, sum(c.lengths)))[:keep]


def _canonical_rows(P: np.ndarray, M: np.ndarray) -> np.ndarray | None:
    """Rows of ``P`` reordered and signed so that the new a, b, c point along the old ones as closely as they can
    (the identity stays the identity); None when no right-handed choice exists."""
    L = P @ M
    u = L / np.linalg.norm(L, axis=1)[:, None]
    m = M / np.linalg.norm(M, axis=1)[:, None]
    best = None
    for perm in itertools.permutations(range(3)):
        score = sum(abs(u[perm[k]] @ m[k]) for k in range(3))
        if best is None or score > best[0] + 1e-9:
            best = (score, perm)
    Q = P[list(best[1])].copy()
    for k in range(3):
        if (Q[k] @ M) @ m[k] < 0:
            Q[k] = -Q[k]
    if round(float(np.linalg.det(Q))) <= 0:
        return None
    return Q


def orthogonalise(cr: Crystal, cand: OrthoCandidate, name: str | None = None) -> Crystal:
    """The supercell of ``cand`` made orthorhombic (edge lengths kept). Molecules move rigidly with their centres'
    fractional coordinates; atoms of extended groups keep their fractional coordinates (the strain is reported)."""
    sc = supercell(cr, cand.matrix, name)
    L = np.asarray(sc.cell, float)
    lens = np.linalg.norm(L, axis=1)
    T = np.diag(lens)
    _, groups, dims, shift = sc.graph()
    pos_old = (sc.frac + shift) @ L
    tri, rot = lower_triangular(L)
    new = np.empty_like(pos_old)
    for g, d in zip(groups, dims):
        if d == 0:
            cen_f = (sc.frac[g] + shift[g]).mean(axis=0)
            body = (pos_old[g] - cen_f @ L) @ rot.T      # the molecule in the lower-triangular frame, unstrained
            new[g] = cen_f @ T + body
        else:
            new[g] = (sc.frac[g] + shift[g]) @ T
    frac = (new @ np.linalg.inv(T)) % 1.0
    meta = dict(sc.meta)
    meta["strain"] = (f"orthorhombic approximation: largest principal strain {100 * cand.strain:.2f} %, volume "
                      f"{100 * cand.volume_change:+.2f} %, accepted by the user"
                      + ("; molecules moved rigidly with their centres" if any(d == 0 for d in dims) else ""))
    return Crystal(sc.name + "_ortho", sc.z.copy(), frac, T, meta)


def conventional(cr: Crystal) -> Crystal:
    """The conventional standard cell (spglib, through pymatgen)."""
    return _from_pmg(cr, "conventional")


def primitive(cr: Crystal) -> Crystal:
    """The primitive standard cell (spglib, through pymatgen)."""
    return _from_pmg(cr, "primitive")


def _from_pmg(cr: Crystal, which: str) -> Crystal:
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
    sga = SpacegroupAnalyzer(cr.pymatgen(), symprec=SYMPREC)
    st = sga.get_conventional_standard_structure() if which == "conventional" else \
        sga.get_primitive_standard_structure()
    meta = {k: v for k, v in cr.meta.items() if k not in ("supercell", "strain")}
    meta["cell_choice"] = f"{which} standard cell ({sga.get_space_group_symbol()}, {sga.get_space_group_number()})"
    return from_pymatgen(st, f"{cr.name}_{which[:4]}", meta)


def from_pymatgen(st, name: str, meta: dict | None = None) -> Crystal:
    z = np.array([sp.Z for sp in st.species], int)
    return Crystal(name, z, np.asarray(st.frac_coords, float) % 1.0, np.asarray(st.lattice.matrix, float),
                   dict(meta or {}))
