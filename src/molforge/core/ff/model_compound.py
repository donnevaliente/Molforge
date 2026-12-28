"""The smallest molecule that GAFF2 types like the place where a term acts (Phase 3c, user decision 2026-11-25; the
3c-lite rule "the smallest molecule that GAFF2 types the same way", docs/phase3b.md §5).

From a typed molecule and one instance of a term (a dihedral's four atoms, or an improper's), the fragment is every
atom within ``radius`` bonds of the term's central atoms. Each bond to an atom left out is capped with a hydrogen
along the bond, and a cut aromatic ring is made single-bonded, so that RDKit and antechamber see an ordinary closed
molecule. The fragment is typed by antechamber (GAFF2). It is accepted when:
* every atom of the instance keeps its type;
* every term label asked for appears in the fragment;
* it has no net charge.

The radius grows from 1 until it is accepted; the parent molecule itself is the last resort. For DGEBA's glycidyl
group and the epoxide's ring-C–CH2 terms the result is glycidyl methyl ether: the aryl carbon on the ether O becomes
a methyl.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from ..model.system import System

XH = {6: 1.09, 7: 1.01, 8: 0.96, 16: 1.34, 15: 1.42, 5: 1.19, 14: 1.48}   # capping X-H lengths (Å), typical values


class ModelCompoundError(RuntimeError):
    pass


@dataclass
class ModelCompound:
    system: System                       # typed by GAFF2 (gaff_type column), with the parent's coordinates
    mapping: dict[int, int]              # parent atom -> fragment atom
    radius: int                          # bonds from the central atoms (0: the parent molecule itself)
    smiles: str
    instance: tuple[int, ...]            # the term's atoms in the fragment
    labels: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)


def _distances(s: System, core: set[int]) -> np.ndarray:
    nb = s.neighbors()
    d = np.full(s.n_atoms, 10 ** 6)
    frontier = list(core)
    for a in core:
        d[a] = 0
    while frontier:
        nxt = []
        for a in frontier:
            for b in nb[a]:
                if d[b] > d[a] + 1:
                    d[b] = d[a] + 1
                    nxt.append(b)
        frontier = nxt
    return d


def fragment(s: System, core: set[int], radius: int) -> tuple[System, dict[int, int]]:
    """The atoms within ``radius`` bonds of ``core``, capped with hydrogens. Hydrogens on kept heavy atoms come
    along at any radius (a kept atom keeps its own H)."""
    from rdkit import Chem

    from ..build.rdkit_bridge import rdkit_from_system, system_from_rdkit
    d = _distances(s, core)
    z = s.atoms["element"]
    nb = s.neighbors()
    keep = {a for a in range(s.n_atoms) if d[a] <= radius}
    keep |= {h for a in list(keep) for h in nb[a] if z[h] == 1}
    keep = sorted(keep)
    parent = rdkit_from_system(s)
    Chem.Kekulize(parent, clearAromaticFlags=True)
    rw = Chem.RWMol()
    mapping = {}
    for a in keep:
        at = parent.GetAtomWithIdx(a)
        new = Chem.Atom(at.GetAtomicNum())
        new.SetFormalCharge(at.GetFormalCharge())
        new.SetNoImplicit(True)
        mapping[a] = rw.AddAtom(new)
    pos = {mapping[a]: s.positions[a] for a in keep}
    kept = set(keep)
    cut_ring = set()
    for b in parent.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in kept and j in kept:
            rw.AddBond(mapping[i], mapping[j], b.GetBondType())
        elif (i in kept) != (j in kept):
            inside, outside = (i, j) if i in kept else (j, i)
            h = rw.AddAtom(Chem.Atom(1))
            vec = s.positions[outside] - s.positions[inside]
            pos[h] = s.positions[inside] + vec / np.linalg.norm(vec) * XH.get(int(z[inside]), 1.09)
            rw.AddBond(mapping[inside], h, Chem.BondType.SINGLE)
            if b.IsInRing():
                cut_ring.add(mapping[inside])
    # a kekulé double bond that touches an atom whose ring was cut would leave a stray alkene: it becomes single,
    # and the valence it frees is filled with hydrogens below
    for b in rw.GetBonds():
        if b.GetBondType() == Chem.BondType.DOUBLE and (b.GetBeginAtomIdx() in cut_ring or b.GetEndAtomIdx() in cut_ring):
            b.SetBondType(Chem.BondType.SINGLE)
    mol = rw.GetMol()
    for a in mol.GetAtoms():
        a.SetNoImplicit(False)
    Chem.SanitizeMol(mol)
    conf = Chem.Conformer(mol.GetNumAtoms())
    for k in range(mol.GetNumAtoms()):
        p = pos.get(k, np.zeros(3))
        conf.SetAtomPosition(k, [float(p[0]), float(p[1]), float(p[2])])
    mol.RemoveAllConformers()
    mol.AddConformer(conf, assignId=True)
    mol = Chem.AddHs(mol, addCoords=True)
    for a in mol.GetAtoms():
        a.SetNoImplicit(True)
    Chem.SanitizeMol(mol)
    return system_from_rdkit(mol, "model"), mapping


def _labels(s: System, kind: str) -> set[str]:
    out = set()
    for row in s.types[kind]:
        out.add(row.label)
        if kind == "dihedral":
            out.add("-".join(reversed(row.label.split("-"))))
    return out


def model_compound(s: System, instance: tuple[int, ...], labels: list[str], kind: str = "dihedral",
                   max_radius: int = 4, workdir=None) -> ModelCompound:
    """The smallest fragment of ``s`` (typed: ``gaff_type``) around ``instance`` that GAFF2 types the same way."""
    from .gaff import assign_gaff
    if "gaff_type" not in s.atoms:
        raise ModelCompoundError("the molecule is not typed with GAFF2")
    gt = [str(t) for t in s.atoms["gaff_type"]]
    core = set(instance[1:3]) if kind == "dihedral" else set(instance)
    notes = []
    for radius in range(1, max_radius + 1):
        frag, mapping = fragment(s, core, radius)
        net = int(frag.atoms["formal_charge"].sum()) if "formal_charge" in frag.atoms else 0
        if net:
            notes.append(f"radius {radius}: net charge {net}")
            continue
        try:
            assign_gaff(frag, allow_analogs=True, workdir=None if workdir is None else f"{workdir}/r{radius}")
        except Exception as e:                            # antechamber can fail on an odd fragment: grow it
            notes.append(f"radius {radius}: GAFF2 typing failed ({type(e).__name__}: {str(e)[:120]})")
            continue
        ft = [str(t) for t in frag.atoms["gaff_type"]]
        same = all(ft[mapping[a]] == gt[a] for a in instance)
        have = _labels(frag, kind)
        missing = [lb for lb in labels if lb not in have]
        if same and not missing:
            inst = tuple(mapping[a] for a in instance)
            return ModelCompound(frag, mapping, radius, frag.meta.get("smiles", ""), inst, list(labels),
                                 notes + [f"radius {radius}: {frag.n_atoms} atoms, typed the same"])
        notes.append(f"radius {radius}: " + ("types change: " + ", ".join(
            f"{gt[a]}->{ft[mapping[a]]}" for a in instance if ft[mapping[a]] != gt[a]) if not same else
            f"missing {', '.join(missing)}"))
    raise ModelCompoundError(f"no fragment up to {max_radius} bonds keeps the types of {labels}: " + "; ".join(notes))
