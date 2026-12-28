"""Reactions defined by picking atoms (Phase 3a.1): the user clicks the reacting atoms of two
monomers in the 3D view, and MolForge writes the reaction definition (``ReactionDef``) from them.

What is picked (atom indices of each monomer):

* ``a`` on monomer A and ``b`` on monomer B: they form the new bond (the two initiators);
* optionally a bond of either atom to break (``break_partner``: the atom bonded to ``b``, or ``a``,
  whose bond breaks, for example the epoxide oxygen);
* optionally a hydrogen of ``a`` that moves (``h``) and the atom it moves to (``h_to``, on B).

From these the reactant SMARTS describe each picked atom by element, number of connections,
number of hydrogens and membership of a small ring, which is what tells, for example, a primary
from a secondary amine, or an epoxide CH2 from any other CH2. The product side lists the same
atoms with the bonds after the reaction. Atoms on the path between ``b`` and its broken partner
(the other ring atom of an epoxide) are included, so the product is one connected template.

When the moving hydrogen leaves ``a`` with another hydrogen, ``react_again`` gives a second
definition for the next reaction at the same atom (the way a primary amine reacts twice), which
differs only in the hydrogen count of ``a``. Picking the N of butylamine, the CH2 of glycidyl
methyl ether, its ring oxygen and an amine hydrogen gives the two epoxy-amine reactions of
``reaction.py`` (tested).

The definitions describe which bonds change. Types and charges still come from typing and
charging the real adducts, as for every recipe.
"""
from __future__ import annotations

from rdkit import Chem

from ..build.rdkit_bridge import rdkit_from_system
from ..model.system import System
from .reaction import OH_BOND, ReactionDef

_PT = Chem.GetPeriodicTable()

PICKED_CITE = "user-defined in MolForge: reacting atoms picked in the 3D view"


class PickError(ValueError):
    pass


def _primitive(m: Chem.Mol, i: int, mapnum: int, h_delta: int = 0, x_delta: int = 0, detail: bool = True) -> str:
    a = m.GetAtomWithIdx(i)
    z = a.GetAtomicNum()
    if z == 1 or not detail:
        ring = [n for n in (3, 4) if a.IsInRingSize(n)]
        return f"[#{z}{';r' + str(ring[0]) if ring and z != 1 else ''}:{mapnum}]"
    h = sum(1 for n in a.GetNeighbors() if n.GetAtomicNum() == 1) + a.GetTotalNumHs() + h_delta
    x = a.GetDegree() + a.GetTotalNumHs() + x_delta
    parts = [f"#{z}", f"X{x}", f"H{h}"]
    if a.GetIsAromatic():
        parts.append("a")
    ring = [n for n in (3, 4, 5, 6) if a.IsInRingSize(n)]
    if ring and ring[0] <= 4:
        parts.append(f"r{ring[0]}")
    if a.GetFormalCharge():
        parts.append(f"{a.GetFormalCharge():+d}")
    return "[" + ";".join(parts) + f":{mapnum}]"


def _fragment_smarts(m: Chem.Mol, atoms: list[int], symbols: dict[int, str]) -> str:
    syms = [symbols.get(k, "*") for k in range(m.GetNumAtoms())]
    bonds = [b.GetIdx() for b in m.GetBonds() if b.GetBeginAtomIdx() in atoms and b.GetEndAtomIdx() in atoms]
    return Chem.MolFragmentToSmiles(m, atomsToUse=atoms, bondsToUse=bonds or None, atomSymbols=syms,
                                    allBondsExplicit=True, canonical=False, isomericSmiles=False)


def _path(m: Chem.Mol, i: int, j: int, without: tuple[int, int] | None) -> list[int]:
    """Shortest path between atoms i and j, not using the bond ``without``."""
    rw = Chem.RWMol(m)
    if without is not None and rw.GetBondBetweenAtoms(*without) is not None:
        rw.RemoveBond(*without)
    p = Chem.GetShortestPath(rw.GetMol(), i, j)
    return list(p)


def reaction_from_picks(mol_a: System, mol_b: System, a: int, b: int, break_partner: int | None = None,
                        break_on: str = "b", h: int | None = None, h_to: int | None = None, name: str = "picked",
                        cutoff: float = 3.5, react_again: bool = True) -> list[ReactionDef]:
    """One or two ``ReactionDef``s (the second when ``react_again`` applies) from picked atoms.

    ``break_on``: "b" if ``break_partner`` is bonded to ``b`` (an atom of monomer B), "a" if to ``a``.
    ``h`` is a hydrogen bonded to ``a``; ``h_to`` the atom of monomer B it moves to."""
    ma, mb = rdkit_from_system(mol_a), rdkit_from_system(mol_b)
    if not 0 <= a < ma.GetNumAtoms() or not 0 <= b < mb.GetNumAtoms():
        raise PickError("pick an atom of each molecule")
    if ma.GetAtomWithIdx(a).GetAtomicNum() == 1 or mb.GetAtomWithIdx(b).GetAtomicNum() == 1:
        raise PickError("the reacting atoms must be heavy atoms; pick the hydrogen that moves separately")
    if h is not None:
        if ma.GetBondBetweenAtoms(a, h) is None or ma.GetAtomWithIdx(h).GetAtomicNum() != 1:
            raise PickError("the moving hydrogen must be a hydrogen bonded to the reacting atom of the first molecule")
        if h_to is None:
            raise PickError("pick the atom the hydrogen moves to")
    if break_partner is not None:
        host, at = (mb, b) if break_on == "b" else (ma, a)
        if host.GetBondBetweenAtoms(at, break_partner) is None:
            raise PickError("the bond to break must be a bond of a reacting atom")
    # map numbers: 1 = a, 2 = b, then the broken partner, the hydrogen's new partner, path atoms; the hydrogen last
    maps_a, maps_b = {a: 1}, {b: 2}
    counter = iter(range(3, 1000))
    if break_partner is not None:
        (maps_b if break_on == "b" else maps_a)[break_partner] = next(counter)
    if h is not None and h_to not in maps_b:
        maps_b[h_to] = next(counter)
    # keep the product one piece: the path in B from b to every other mapped B atom, avoiding the broken bond
    without = (b, break_partner) if break_partner is not None and break_on == "b" else None
    for t in [x for x in list(maps_b) if x != b]:
        for p in _path(mb, b, t, without):
            if p not in maps_b:
                maps_b[p] = next(counter)
    if h is not None:
        maps_a[h] = next(counter)
    picked = {a, b, break_partner, h, h_to} - {None}

    def symbols(m, maps, deltas=None, side="a"):
        deltas = deltas or {}
        return {i: _primitive(m, i, n, *deltas.get(i, (0, 0)), detail=(i in picked if side == "b" or i != b else True))
                for i, n in maps.items()}

    def build(h_delta: int, x_delta: int, label: str) -> ReactionDef:
        sa = _fragment_smarts(ma, sorted(maps_a), symbols(ma, maps_a, {a: (h_delta, x_delta)}, "a"))
        sb = _fragment_smarts(mb, sorted(maps_b), symbols(mb, maps_b, None, "b"))
        # the product: both molecules joined, with the bond changes applied
        combo = Chem.RWMol(Chem.CombineMols(ma, mb))
        off = ma.GetNumAtoms()
        gmap = {i: n for i, n in maps_a.items()} | {off + i: n for i, n in maps_b.items()}
        combo.AddBond(a, off + b, Chem.BondType.SINGLE)
        if break_partner is not None:
            x0 = off + break_partner if break_on == "b" else break_partner
            y0 = off + b if break_on == "b" else a
            combo.RemoveBond(y0, x0)
        if h is not None:
            combo.RemoveBond(a, h)
            combo.AddBond(h, off + h_to, Chem.BondType.SINGLE)
        prod = combo.GetMol()
        atoms = sorted(gmap)
        psym = {i: f"[#{prod.GetAtomWithIdx(i).GetAtomicNum()}:{gmap[i]}]" for i in atoms}
        sp = _fragment_smarts(prod, atoms, psym)
        if "." in sp:
            raise PickError("the picked atoms do not give one connected product template; pick the bond to break on "
                            "the reacting atom of the second molecule")
        moves = ((maps_a[h], maps_b[h_to], _h_bond(mb, h_to)),) if h is not None else ()
        return ReactionDef(label, f"{sa}.{sb}>>{sp}", (1, 2), float(cutoff), PICKED_CITE, moves,
                           f"{name}: picked atoms")

    first = build(0, 0, f"{name}-1")
    out = [first]
    if react_again and h is not None:
        hs = sum(1 for n in ma.GetAtomWithIdx(a).GetNeighbors() if n.GetAtomicNum() == 1)
        if hs >= 2:
            out.append(build(-1, 0, f"{name}-2"))      # one hydrogen fewer; one bond more and one H less: same X
    _check(out, ma, mb)
    return out


def _h_bond(m: Chem.Mol, acceptor: int) -> float:
    """Bond length for the moved hydrogen. For O-H the GAFF2 ho-oh equilibrium (as the epoxy-amine
    definition uses), otherwise the sum of covalent radii (a placement aid before minimisation)."""
    z = m.GetAtomWithIdx(acceptor).GetAtomicNum()
    return OH_BOND if z == 8 else float(_PT.GetRcovalent(z) + _PT.GetRcovalent(1))


def _check(defs: list[ReactionDef], ma: Chem.Mol, mb: Chem.Mol) -> None:
    from rdkit.Chem import AllChem
    first = defs[0]
    rxn = AllChem.ReactionFromSmarts(first.smarts)
    if not rxn.RunReactants((Chem.Mol(ma), Chem.Mol(mb))):
        raise PickError(f"the definition written from the picks does not match the monomers: {first.smarts}")
