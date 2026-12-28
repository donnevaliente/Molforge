"""A region of an MD structure cut out for QM, with hydrogen link atoms (Phase 5.3).

Given a structure (a cured network, a frame of a trajectory: elements, positions, bonds, a periodic cell) and the
atoms at its centre (a reacted site, say), ``cut_region`` returns a closed molecule MolForge can hand to ORCA:

1. **Selection.** Every heavy atom within ``radius`` Å of a centre atom (minimum image across the cell), with its
   hydrogens.
2. **Where it may be cut.** Only between two sp3 carbons (four neighbours each) outside a ring of up to 8 atoms: a
   C–C single bond, the usual place for a link atom (Senn and Thiel, Angew. Chem. Int. Ed. 48, 1198 (2009)). Any
   other bond leaving the selection (a C–N, C–O or S–S bond, a ring, a double or aromatic bond) pulls the outside
   atom in, until every cut is allowed.
3. **Link atoms.** Each cut C–C bond ends in a hydrogen on the inside carbon, along the old bond, at 1.09 Å (a
   typical sp3 C–H bond length; Allen et al., J. Chem. Soc. Perkin Trans. 2, S1 (1987)).
4. **Whole and unwrapped.** Bonded atoms are joined across the periodic boundaries, so the region is one piece in
   Cartesian space.
5. **Charge and bond orders.** A LAMMPS data file has no bond orders, so the region's total charge is chosen as the
   integer that gives a closed-shell structure with every valence satisfied (RDKit's bond-order perception), trying
   the nearest integer to the region's MD partial-charge sum first. A region where more than one charge works, or
   none does, is reported. The MD partial charges travel with the atoms (link hydrogens carry 0).
"""
from __future__ import annotations

from collections import deque
from dataclasses import dataclass, field

import numpy as np

from ..model.system import System

LINK_BOND = {6: 1.09}           # Å: X–H length of the link hydrogen on element X (only C is cut)
RING_MAX = 8                    # a bond in a ring of up to this many atoms is not cut


class RegionError(ValueError):
    pass


@dataclass
class Region:
    system: System                      # the capped region, charge set, positions unwrapped
    atoms: list[int]                    # indices in the source structure, in the region's order
    centre: list[int]
    links: list[tuple[int, int]]        # (inside atom, outside atom) per link hydrogen, source indices
    charge: int
    md_charge: float                    # sum of the MD partial charges of ``atoms``
    other_charges: list[int] = field(default_factory=list)   # other totals that also gave a valid structure
    notes: list[str] = field(default_factory=list)

    @property
    def multiplicity(self) -> int:
        n_el = int(self.system.atoms["element"].sum()) - self.charge
        return 1 if n_el % 2 == 0 else 2

    def summary(self) -> str:
        s = self.system
        return (f"{s.n_atoms} atoms ({len(self.atoms)} from the structure, {len(self.links)} link hydrogens); "
                f"charge {self.charge:+d} (MD partial charges sum to {self.md_charge:+.3f}), multiplicity "
                f"{self.multiplicity}" + ("; also valid with " + ", ".join(f"{q:+d}" for q in self.other_charges)
                                          if self.other_charges else ""))


def _min_image(d: np.ndarray, cell) -> np.ndarray:
    if cell is None:
        return d
    m = np.asarray(cell.matrix, float)
    f = d @ np.linalg.inv(m)
    pbc = np.array(getattr(cell, "pbc", (True, True, True)), bool)
    f[..., pbc] -= np.round(f[..., pbc])
    return f @ m


def _in_small_ring(nb: list[list[int]], i: int, j: int, limit: int = RING_MAX) -> bool:
    """Whether bond i–j lies in a ring of at most ``limit`` atoms (a path from i to j not using the bond)."""
    seen = {i: 0}
    q = deque([i])
    while q:
        a = q.popleft()
        if seen[a] >= limit - 1:
            continue
        for b in nb[a]:
            if a == i and b == j:
                continue
            if b == j:
                return True
            if b not in seen:
                seen[b] = seen[a] + 1
                q.append(b)
    return False


def _cuttable(z: np.ndarray, nb: list[list[int]], i: int, j: int) -> bool:
    return (z[i] == 6 and z[j] == 6 and len(nb[i]) == 4 and len(nb[j]) == 4
            and not _in_small_ring(nb, i, j))


def cut_region(s: System, centre: list[int], radius: float = 5.0, positions: np.ndarray | None = None,
               cell=None, max_atoms: int = 250, name: str = "region") -> Region:
    """The capped QM region around ``centre`` (atom indices of ``s``). ``positions`` and ``cell``: a frame's, when
    they differ from ``s``'s (same atom order)."""
    if not centre:
        raise RegionError("choose at least one atom at the centre of the region")
    z = np.asarray(s.atoms["element"], int)
    x = np.asarray(s.positions if positions is None else positions, float)
    cell = s.cell if cell is None else cell
    nb = s.neighbors()
    heavy = z > 1
    centre = [int(c) for c in centre]
    d = np.full(len(z), np.inf)
    for c in centre:
        d = np.minimum(d, np.linalg.norm(_min_image(x - x[c], cell), axis=1))
    sel = set(np.flatnonzero(heavy & (d <= radius)).tolist()) | set(centre)

    def with_h(atoms):
        return atoms | {h for a in atoms for h in nb[a] if z[h] == 1}

    sel = with_h(sel)
    while True:                                   # grow until every bond leaving the selection may be cut
        grow = {j for i in sel for j in nb[i] if j not in sel and not _cuttable(z, nb, i, j)}
        if not grow:
            break
        sel = with_h(sel | grow)
        if len(sel) > max_atoms:
            raise RegionError(f"the region grew past {max_atoms} atoms before every boundary was a C–C single bond "
                              "between sp3 carbons; choose a smaller radius or other centre atoms")
    atoms = sorted(sel)
    index = {a: k for k, a in enumerate(atoms)}
    # unwrap: walk the bonds inside the region from the centre; other fragments by the minimum image to the centre
    pos = {centre[0]: x[centre[0]]}
    for start in [centre[0], *atoms]:
        if start not in pos:
            pos[start] = x[centre[0]] + _min_image(x[start] - x[centre[0]], cell)
        q = deque([start])
        while q:
            a = q.popleft()
            for b in nb[a]:
                if b in sel and b not in pos:
                    pos[b] = pos[a] + _min_image(x[b] - x[a], cell)
                    q.append(b)
    links = [(i, j) for i in atoms for j in nb[i] if j not in sel]
    qmd = np.asarray(s.atoms["charge"], float) if "charge" in s.atoms else np.zeros(len(z))
    out = System(name)
    xyz = np.array([pos[a] for a in atoms])
    hz, hx = [], []
    for i, j in links:
        u = _min_image(x[j] - x[i], cell)
        hx.append(pos[i] + LINK_BOND[int(z[i])] * u / np.linalg.norm(u))
        hz.append(1)
    out.add_atoms(np.concatenate([z[atoms], np.array(hz, int)]).astype(int),
                  np.vstack([xyz, np.array(hx).reshape(-1, 3)]),
                  charge=np.concatenate([qmd[atoms], np.zeros(len(hz))]))
    pairs = [(index[i], index[j]) for i in atoms for j in nb[i] if j in sel and index[i] < index[j]]
    pairs += [(index[i], len(atoms) + k) for k, (i, _j) in enumerate(links)]
    out.add_bonds(pairs)
    md = float(qmd[atoms].sum())
    charge, others, orders, problems = _charge_and_orders(out, md)
    out.topology["bonds"]["order"] = orders
    out.meta.update({"region": {"centre": centre, "radius": radius, "source_atoms": atoms, "links": links,
                                "charge": charge, "md_charge": md}})
    reg = Region(out, atoms, centre, links, charge, md, others)
    if others:
        reg.notes.append(f"the bond orders also close with total charge {', '.join(f'{q:+d}' for q in others)}: "
                         "check the charge before running QM")
    reg.notes += problems
    return reg


def _charge_and_orders(s: System, md_charge: float) -> tuple[int, list[int], np.ndarray, list[str]]:
    """The total charge that closes the region's valences (nearest to the MD sum first), the other totals that also
    do, and the perceived bond orders."""
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds

    from ..build.rdkit_bridge import MAX_ORDER_STEPS
    rw = Chem.RWMol()
    for zz in s.atoms["element"]:
        a = Chem.Atom(int(zz))
        a.SetNoImplicit(True)
        rw.AddAtom(a)
    for i, j in s.topology["bonds"]["atoms"]:
        rw.AddBond(int(i), int(j), Chem.BondType.SINGLE)
    base = rw.GetMol()
    conf = Chem.Conformer(base.GetNumAtoms())
    for k, p in enumerate(s.positions):
        conf.SetAtomPosition(k, p.tolist())
    base.AddConformer(conf)
    q0 = int(round(md_charge))
    order = [q0 + dq for dq in (0, -1, 1, -2, 2)]
    electrons = int(np.sum(s.atoms["element"]))
    good: list[tuple[int, Chem.Mol]] = []
    for q in order:
        if (electrons - q) % 2:             # an odd number of electrons is never closed-shell
            continue
        m = Chem.Mol(base)
        try:
            rdDetermineBonds.DetermineBondOrders(m, charge=q, maxIterations=MAX_ORDER_STEPS)
            Chem.SanitizeMol(m)
        except Exception:
            continue
        if any(a.GetNumRadicalElectrons() for a in m.GetAtoms()):
            continue
        good.append((q, m))
    if not good:
        raise RegionError("no total charge between "
                          f"{order[3]:+d} and {order[4]:+d} gives the region closed-shell valences: the cut or the "
                          "structure has a problem (an atom with a missing or extra bond)")
    q, m = good[0]
    want = {"SINGLE": 1.0, "DOUBLE": 2.0, "TRIPLE": 3.0, "AROMATIC": 1.5}
    orders = np.array([want[str(m.GetBondBetweenAtoms(int(i), int(j)).GetBondType())]
                       for i, j in s.topology["bonds"]["atoms"]], np.float32)
    s.atoms["formal_charge"] = np.array([a.GetFormalCharge() for a in m.GetAtoms()], np.int64)
    s.meta["smiles"] = Chem.MolToSmiles(Chem.RemoveHs(m))
    problems = []
    if abs(md_charge - q) > 0.5:
        problems.append(f"the MD partial charges sum to {md_charge:+.3f}, far from the total charge {q:+d}")
    # an alternative is worth a look only if it needs no more charged atoms than the chosen structure (a -2 that
    # makes two anions out of a neutral region is not a real ambiguity)
    n_ch = sum(a.GetFormalCharge() != 0 for a in m.GetAtoms())
    alts = [g for g, gm in good[1:] if sum(a.GetFormalCharge() != 0 for a in gm.GetAtoms()) <= n_ch]
    return q, alts, orders, problems


def reacted_atoms(before: System, after: System) -> list[tuple[int, int]]:
    """The bonds ``after`` has and ``before`` (the structure the cure started from, same atom order) had not: the
    reacted sites of a cure."""
    b0 = {frozenset((int(i), int(j))) for i, j in before.topology["bonds"]["atoms"]}
    return sorted(tuple(sorted((int(i), int(j)))) for i, j in after.topology["bonds"]["atoms"]
                  if frozenset((int(i), int(j))) not in b0)


def system_from_frame(frame, name: str = "frame") -> System:
    """An analysis frame (``Frame``: elements, positions, the cell, the bonds of that time) as a ``System`` for
    ``cut_region``: a region cut from an MD frame keeps the frame's own bonds (a cure's new ones included)."""
    from ..model.elements import Z_OF
    p = frame.particles
    if "element" not in p:
        raise RegionError("the frame has no element column: open the job with its data file, or a dump with elements")
    z = np.array([Z_OF[str(e).strip().capitalize()] if not str(e).isdigit() else int(e) for e in p["element"]], int)
    s = System(name)
    s.add_atoms(z, np.asarray(frame.positions, float),
                **({"charge": np.asarray(p["charge"], float)} if "charge" in p else {}))
    if "id" in p:
        s.atoms["id"] = np.asarray(p["id"], np.int64)
    if len(frame.bonds):
        s.add_bonds(np.asarray(frame.bonds.pairs, int))
    s.cell = frame.cell
    return s
