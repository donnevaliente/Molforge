"""Atom-to-bead mappings (ADR-0054 §2).

A mapping is a list of **rules**: a heavy-atom SMARTS and, for each bead it makes, the pattern atoms (0-based
indices into the SMARTS) that belong to it. Patterns match on the bonded graph of the atomistic system with every
bond single and every atom aliphatic, so write atoms as ``[#6H2]`` (element and attached-H count; the H count is
the atom's hydrogen neighbours in the data file), and bonds as ``~``. Hydrogens go with their heavy atom. Rules
apply in order; an atom already in a bead isn't taken again. Atoms no rule covers (chain-end caps, mostly) join
the bead they're bonded to, so every atom lands in exactly one bead.

The bead's position is the mass-weighted centre (``centre = "mass"``) or the geometric centre of its atoms, taken
from unwrapped coordinates so a bead split over the box edge is whole.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field

import numpy as np


class MappingError(ValueError):
    pass


@dataclass
class Rule:
    smarts: str
    beads: dict[str, list[int]] | list    # bead type -> pattern atom indices, or [(type, indices), …] when one
                                          # rule makes two beads of the same type

    def bead_list(self) -> list[tuple[str, list[int]]]:
        if isinstance(self.beads, dict):
            return [(k, list(v)) for k, v in self.beads.items()]
        return [(str(t), list(ix)) for t, ix in self.beads]


@dataclass
class Mapping:
    name: str
    rules: list[Rule]
    centre: str = "mass"
    source: str = ""                     # where the mapping comes from (a paper, or "this work")

    def to_json(self) -> dict:
        return {"name": self.name, "centre": self.centre, "source": self.source,
                "rules": [{"smarts": r.smarts, "beads": r.beads} for r in self.rules]}

    @classmethod
    def from_json(cls, d: dict) -> Mapping:
        return cls(d["name"], [Rule(r["smarts"], r["beads"] if isinstance(r["beads"], list) else
                                    {k: list(v) for k, v in r["beads"].items()}) for r in d["rules"]],
                   d.get("centre", "mass"), d.get("source", ""))


# --------------------------------------------------------------------------------------------------- built in
BUILT_IN: dict[str, Mapping] = {
    # one bead per isoprene unit, -CH2-C(CH3)=CH-CH2- (H2 or H3 at the backbone ends: chain-end units)
    "polyisoprene-1": Mapping("polyisoprene-1", [
        Rule("[#6;H2,H3]~[#6H0](~[#6H3])~[#6H1]~[#6;H2,H3]", {"I": [0, 1, 2, 3, 4]})],
        source="one bead per isoprene unit (this work)"),
    # two beads per styrene unit: backbone CH2-CH and phenyl
    "polystyrene-2": Mapping("polystyrene-2", [
        Rule("[#6;H2,H3]~[#6;H1,H2](~[#6H0]1~[#6H1]~[#6H1]~[#6H1]~[#6H1]~[#6H1]1)",
             {"A": [0, 1], "B": [2, 3, 4, 5, 6, 7]})],
        source="2:1 backbone/phenyl mapping, after Harmandaris et al. 2006, Macromolecules 39, 6708"),
    # EGDGE–HMDA network: each glycidyl ether half of EGDGE one bead (E reacted, X epoxide unopened), each half of
    # HMDA's N–(CH2)6–N one bead (N with its three CH2)
    "egdge-hmda": Mapping("egdge-hmda", [
        Rule("[#7]~[#6H2]~[#6H2]~[#6H2]~[#6H2]~[#6H2]~[#6H2]~[#7]", [("H", [0, 1, 2, 3]), ("H", [4, 5, 6, 7])]),
        Rule("[#7]~[#6H2]~[#6H1](~[#8H1])~[#6H2]~[#8H0]~[#6H2]", {"E": [1, 2, 3, 4, 5, 6]}),
        Rule("[#6H2]1~[#8]~[#6H1]1~[#6H2]~[#8H0]~[#6H2]", {"X": [0, 1, 2, 3, 4, 5]})],
        source="two beads per EGDGE and per HMDA (this work)"),
    # one bead per styrene unit
    "polystyrene-1": Mapping("polystyrene-1", [
        Rule("[#6;H2,H3]~[#6;H1,H2](~[#6H0]1~[#6H1]~[#6H1]~[#6H1]~[#6H1]~[#6H1]1)", {"S": [0, 1, 2, 3, 4, 5, 6, 7]})],
        source="one bead per styrene unit (this work)"),
}


# --------------------------------------------------------------------------------------------------- graph
def _heavy_mol(element: np.ndarray, bonds: np.ndarray):
    """An RDKit molecule of the heavy atoms (all single bonds, aliphatic) with each atom's H neighbours as its
    explicit H count. Returns the molecule and the heavy rows."""
    from rdkit import Chem
    n = len(element)
    heavy = np.flatnonzero(element != 1)
    idx = -np.ones(n, np.int64)
    idx[heavy] = np.arange(len(heavy))
    hcount = np.zeros(n, np.int64)
    for i, j in bonds:
        if element[i] == 1 and element[j] != 1:
            hcount[j] += 1
        elif element[j] == 1 and element[i] != 1:
            hcount[i] += 1
    m = Chem.RWMol()
    for r in heavy:
        a = Chem.Atom(int(element[r]))
        a.SetNumExplicitHs(int(hcount[r]))
        a.SetNoImplicit(True)
        m.AddAtom(a)
    for i, j in bonds:
        if idx[i] >= 0 and idx[j] >= 0:
            m.AddBond(int(idx[i]), int(idx[j]), Chem.BondType.SINGLE)
    mol = m.GetMol()
    mol.UpdatePropertyCache(strict=False)
    return mol, heavy


@dataclass
class Beads:
    """The result of mapping: ``bead_of[atom row]``, each bead's type and atom rows, and the bead bonds."""
    bead_of: np.ndarray
    types: list[str]
    atoms: list[np.ndarray]
    bonds: np.ndarray                       # (m, 2) bead indices, i < j
    mol: np.ndarray                         # molecule of each bead
    leftovers: int = 0                      # heavy atoms no rule covered, joined to a bonded bead
    counts: dict = field(default_factory=dict)

    @property
    def n(self) -> int:
        return len(self.types)

    def type_names(self) -> list[str]:
        return sorted(set(self.types))


def map_atoms(mapping: Mapping, element: np.ndarray, bonds: np.ndarray, mol: np.ndarray | None = None) -> Beads:
    """Assign every atom (rows of ``element``) to a bead. ``bonds``: (m, 2) atom rows."""
    from rdkit import Chem
    element = np.asarray(element, np.int64)
    bonds = np.asarray(bonds, np.int64).reshape(-1, 2)
    n = len(element)
    hm, heavy = _heavy_mol(element, bonds)
    bead_of = -np.ones(n, np.int64)
    types: list[str] = []
    for rule in mapping.rules:
        patt = Chem.MolFromSmarts(rule.smarts)
        if patt is None:
            raise MappingError(f"bad SMARTS {rule.smarts!r}")
        for match in hm.GetSubstructMatches(patt, uniquify=True, maxMatches=10_000_000):
            rows = [(b, [int(heavy[match[k]]) for k in ks]) for b, ks in rule.bead_list()]
            if any(bead_of[r] >= 0 for _, rs in rows for r in rs):
                continue
            for b, rs in rows:
                bead_of[rs] = len(types)
                types.append(b)
    if not types:
        raise MappingError(f"mapping {mapping.name!r} matched nothing")
    # hydrogens go with their heavy atom
    nbr = defaultdict(list)
    for i, j in bonds:
        nbr[i].append(j)
        nbr[j].append(i)
    for h in np.flatnonzero((element == 1) & (bead_of < 0)):
        for k in nbr[h]:
            if bead_of[k] >= 0:
                bead_of[h] = bead_of[k]
                break
    # leftovers join a bonded bead, repeated until settled (a cap of several atoms)
    left = int(((bead_of < 0) & (element != 1)).sum())
    for _ in range(50):
        todo = np.flatnonzero(bead_of < 0)
        if not len(todo):
            break
        for a in todo:
            for k in nbr[a]:
                if bead_of[k] >= 0:
                    bead_of[a] = bead_of[k]
                    break
    if (bead_of < 0).any():
        raise MappingError(f"{int((bead_of < 0).sum())} atoms are not bonded to any bead (whole molecules the "
                           "mapping doesn't cover)")
    atoms = [np.flatnonzero(bead_of == b) for b in range(len(types))]
    bb = bead_of[bonds]
    bb = bb[bb[:, 0] != bb[:, 1]]
    bb = np.unique(np.sort(bb, axis=1), axis=0) if len(bb) else np.zeros((0, 2), np.int64)
    bmol = np.array([mol[a[0]] for a in atoms]) if mol is not None else np.zeros(len(types), np.int64)
    counts = {t: types.count(t) for t in sorted(set(types))}
    return Beads(bead_of, types, atoms, bb, bmol, left, counts)


def bead_positions(beads: Beads, positions: np.ndarray, masses: np.ndarray, centre: str = "mass",
                   box: np.ndarray | None = None) -> np.ndarray:
    """Bead centres. With ``box`` (orthogonal lengths) each atom is taken at its nearest image to the bead's first
    atom, so wrapped coordinates work and a network whose image flags are inconsistent (a cured network spans the
    box) still gives whole beads; the centres come out near the first atom's image. Without it, ``positions`` must
    be unwrapped."""
    pos = np.asarray(positions, float)
    if box is not None:
        L = np.asarray(box, float)
        first = np.array([a[0] for a in beads.atoms])
        ref = pos[first[beads.bead_of]]
        d = pos - ref
        d -= L * np.round(d / L)
        pos = ref + d
    w = np.asarray(masses, float) if centre == "mass" else np.ones(len(pos))
    tot = np.bincount(beads.bead_of, weights=w, minlength=beads.n)
    out = np.empty((beads.n, 3))
    for k in range(3):
        out[:, k] = np.bincount(beads.bead_of, weights=w * pos[:, k], minlength=beads.n) / tot
    return out


def bead_masses(beads: Beads, masses: np.ndarray) -> np.ndarray:
    return np.bincount(beads.bead_of, weights=np.asarray(masses, float), minlength=beads.n)
