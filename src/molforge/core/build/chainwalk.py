"""Chain conformations by a self-avoiding walk over the backbone torsions.

A whole long chain embedded at once by distance geometry (RDKit ETKDG) comes out as a compact globule: a
40-unit polyisoprene chain had Ree²/Rg² ≈ 1.75 instead of ≈ 6, and an MD run of a few ns at room temperature does
not unfold it. Here the chain keeps the embedding's bond lengths, angles, rings and side groups, and its backbone
torsions are set again one after the other from the head to the tail:

* every rotatable backbone bond (single, not in a ring) is classed by the chemical surroundings of its two atoms
  (Morgan environments of radius 2, without stereo);
* for each class, a fragment around one such bond (the atoms within ``FRAG_RADIUS`` bonds, cut bonds capped with
  hydrogen) gets a relaxed MMFF94 torsion scan (UFF when MMFF has no parameters; staggered angles when neither
  has): the energy E(φ) every 10°, each point minimised with the torsion held;
* the walk draws each torsion from p(φ) ∝ exp(−E(φ)/kT) and keeps it only if the atoms it places sit clear of
  every atom already placed (more than three bonds apart); a torsion that can't be placed sends the walk two
  bonds back.

This is an independent-rotor model with excluded volume: the coupling of neighbouring torsions (the pentane
effect) comes in only through the excluded volume. The chain sizes it gives are checked against measured
unperturbed dimensions (tests and docs/manual §3.7).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
from scipy.spatial import cKDTree

from .rdkit_bridge import minimise

KB = 0.0019872043                  # kcal/mol/K
FRAG_RADIUS = 4                    # bonds around a scanned bond kept in its fragment
SCAN_STEP = 10                     # degrees
TRIES = 48                         # draws of one torsion before the walk steps back
BACK = 2                           # bonds the walk steps back after a torsion that can't be placed
MAX_STEPS_PER_BOND = 200           # total draws allowed, per rotatable bond, before giving up
CLEAR = {(True, True): 2.3, (True, False): 1.8, (False, False): 1.5}   # (either heavy, both heavy) -> closest, Å


class WalkError(RuntimeError):
    pass


@dataclass
class TorsionTable:
    angles: np.ndarray             # degrees
    energy: np.ndarray             # kcal/mol, minimum 0
    method: str                    # "MMFF94", "UFF" or "staggered"

    def probabilities(self, T: float) -> np.ndarray:
        w = np.exp(-self.energy / (KB * T))
        return w / w.sum()


@dataclass
class WalkResult:
    mol: Chem.Mol
    tables: dict = field(default_factory=dict)       # class key -> TorsionTable
    bond_class: dict = field(default_factory=dict)   # (a, b) -> class key
    steps: int = 0
    backtracks: int = 0


# ------------------------------------------------------------------------------------------------ the backbone
def backbone(mol: Chem.Mol, start: int, end: int) -> list[int]:
    return list(Chem.GetShortestPath(mol, int(start), int(end)))


def rotatable(mol: Chem.Mol, path: list[int]) -> list[int]:
    """Indices p of the path whose bond path[p]–path[p+1] is turned by the walk."""
    out = []
    for p in range(len(path) - 1):
        b = mol.GetBondBetweenAtoms(path[p], path[p + 1])
        if b.GetBondType() != Chem.BondType.SINGLE or b.IsInRing():
            continue
        if p == 0 or p + 1 == len(path) - 1:
            continue                                     # nothing beyond the bond's end to turn
        out.append(p)
    return out


def owners(mol: Chem.Mol, path: list[int]) -> np.ndarray:
    """For every atom, the index along the path of the backbone atom it hangs from."""
    own = np.full(mol.GetNumAtoms(), -1, int)
    on = {a: p for p, a in enumerate(path)}
    for a, p in on.items():
        own[a] = p
    frontier = list(path)
    while frontier:
        nxt = []
        for a in frontier:
            for nb in mol.GetAtomWithIdx(a).GetNeighbors():
                j = nb.GetIdx()
                if own[j] < 0:
                    own[j] = own[a]
                    nxt.append(j)
        frontier = nxt
    if (own < 0).any():
        raise WalkError("the chain is not one connected molecule")
    return own


def near_bonds(mol: Chem.Mol, depth: int = 3) -> list[set]:
    """For every atom, the atoms at most ``depth`` bonds away (left out of the clash check)."""
    nb = [[n.GetIdx() for n in a.GetNeighbors()] for a in mol.GetAtoms()]
    out = []
    for i in range(len(nb)):
        seen = {i}
        front = [i]
        for _ in range(depth):
            front = [j for k in front for j in nb[k] if j not in seen]
            seen.update(front)
        out.append(seen)
    return out


# ------------------------------------------------------------------------------------------------ torsion tables
def bond_classes(mol: Chem.Mol, bonds: list[tuple[int, int]]) -> dict:
    """(a, b) -> a key naming the chemistry around the bond (radius-2 Morgan environments of both atoms)."""
    gen = AllChem.GetMorganGenerator(radius=2)
    ao = AllChem.AdditionalOutput()
    ao.AllocateAtomToBits()
    gen.GetFingerprint(mol, additionalOutput=ao)
    atb = ao.GetAtomToBits()
    out = {}
    for a, b in bonds:
        ka, kb = tuple(sorted(atb[a])), tuple(sorted(atb[b]))
        out[(a, b)] = tuple(sorted((ka, kb)))
    return out


def fragment(mol: Chem.Mol, a: int, b: int, radius: int = FRAG_RADIUS) -> tuple[Chem.Mol, list[int]]:
    """The atoms within ``radius`` bonds of the bond a–b as a molecule of its own (cut bonds capped with H), and
    the fragment's indices of a dihedral i–a–b–l around it."""
    dm = Chem.GetDistanceMatrix(mol) if mol.GetNumAtoms() <= 400 else None
    if dm is not None:
        keep = [i for i in range(mol.GetNumAtoms()) if min(dm[a, i], dm[b, i]) <= radius]
    else:
        seen = {a, b}
        front = [a, b]
        for _ in range(radius):
            front = [n.GetIdx() for k in front for n in mol.GetAtomWithIdx(k).GetNeighbors() if n.GetIdx() not in seen]
            seen.update(front)
        keep = sorted(seen)
    ks = set(keep)
    rw = Chem.RWMol()
    new = {}
    for i in keep:
        at = mol.GetAtomWithIdx(i)
        na = Chem.Atom(at.GetAtomicNum())
        na.SetFormalCharge(at.GetFormalCharge())
        na.SetIsAromatic(at.GetIsAromatic())
        na.SetNoImplicit(True)
        new[i] = rw.AddAtom(na)
    for bd in mol.GetBonds():
        i, j = bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()
        if i in ks and j in ks:
            rw.AddBond(new[i], new[j], bd.GetBondType())
        elif (i in ks) != (j in ks):                     # a cut bond: cap the kept end with hydrogen
            k = new[i] if i in ks else new[j]
            if bd.GetBondType() == Chem.BondType.SINGLE:
                h = rw.AddAtom(Chem.Atom(1))
                rw.AddBond(k, h, Chem.BondType.SINGLE)
            else:
                rw.GetAtomWithIdx(k).SetNoImplicit(False)
    frag = rw.GetMol()
    for at in frag.GetAtoms():                          # aromatic flags of a ring cut open don't sanitize
        if not at.IsInRing():
            at.SetIsAromatic(False)
    for bd in frag.GetBonds():
        if bd.GetIsAromatic() and not bd.IsInRing():
            bd.SetIsAromatic(False)
            bd.SetBondType(Chem.BondType.SINGLE)
    Chem.SanitizeMol(frag)
    frag = Chem.AddHs(frag)
    ia = next(n.GetIdx() for n in mol.GetAtomWithIdx(a).GetNeighbors() if n.GetIdx() != b and n.GetAtomicNum() > 1) \
        if any(n.GetAtomicNum() > 1 and n.GetIdx() != b for n in mol.GetAtomWithIdx(a).GetNeighbors()) \
        else next(n.GetIdx() for n in mol.GetAtomWithIdx(a).GetNeighbors() if n.GetIdx() != b)
    il = next(n.GetIdx() for n in mol.GetAtomWithIdx(b).GetNeighbors() if n.GetIdx() != a and n.GetAtomicNum() > 1) \
        if any(n.GetAtomicNum() > 1 and n.GetIdx() != a for n in mol.GetAtomWithIdx(b).GetNeighbors()) \
        else next(n.GetIdx() for n in mol.GetAtomWithIdx(b).GetNeighbors() if n.GetIdx() != a)
    return frag, [new[ia], new[a], new[b], new[il]]


def scan(frag: Chem.Mol, dih: list[int], seed: int = 7) -> TorsionTable:
    """Relaxed torsion scan of the fragment: E(φ) every SCAN_STEP degrees, the torsion held, the rest minimised."""
    angles = np.arange(-180, 180, SCAN_STEP, dtype=float)
    p = AllChem.ETKDGv3()
    p.randomSeed = seed
    if AllChem.EmbedMolecule(frag, p) != 0:
        p.useRandomCoords = True
        if AllChem.EmbedMolecule(frag, p) != 0:
            return staggered()
    if AllChem.MMFFHasAllMoleculeParams(frag):
        props = AllChem.MMFFGetMoleculeProperties(frag)

        def ff():
            return AllChem.MMFFGetMoleculeForceField(frag, props)
        method = "MMFF94"
    elif AllChem.UFFHasAllMoleculeParams(frag):
        def ff():
            return AllChem.UFFGetMoleculeForceField(frag)
        method = "UFF"
    else:
        return staggered()
    conf = frag.GetConformer()

    def relax(ang: float | None, its: int = 2000) -> float:
        f = ff()
        if ang is not None:
            if method == "MMFF94":
                f.MMFFAddTorsionConstraint(*dih, False, ang, ang, 1e4)
            else:
                f.UFFAddTorsionConstraint(*dih, False, ang, ang, 1e4)
        minimise(f, its)
        return ff().CalcEnergy(list(np.asarray(conf.GetPositions()).ravel()))     # without the restraint

    relax(None)
    start = np.asarray(conf.GetPositions(), float)
    phi0 = rdMolTransforms.GetDihedralDeg(conf, *dih)
    k0 = int(np.argmin(np.abs((angles - phi0 + 180) % 360 - 180)))
    E = np.full(len(angles), np.inf)
    # a sequential scan each way round the circle from the relaxed start, each point starting from the last
    # one's geometry (a scan from one fixed start jumps between minima of the fragment's other torsions);
    # the lower energy of the two passes is kept
    for step in (1, -1):
        x = start
        for n in range(len(angles)):
            k = (k0 + step * n) % len(angles)
            for i in range(frag.GetNumAtoms()):
                conf.SetAtomPosition(i, x[i].tolist())
            rdMolTransforms.SetDihedralDeg(conf, *dih, float(angles[k]))
            e = relax(float(angles[k]))
            x = np.asarray(conf.GetPositions(), float)
            E[k] = min(E[k], e)
    E = np.asarray(E)
    return TorsionTable(angles, E - E.min(), method)


def staggered() -> TorsionTable:
    angles = np.arange(-180, 180, SCAN_STEP, dtype=float)
    E = np.full(len(angles), 10.0)
    for a in (-60.0, 60.0, 180.0, -180.0):
        E[np.isclose(angles, a)] = 0.0
    return TorsionTable(angles, E, "staggered")


# ------------------------------------------------------------------------------------------------ the walk
def walk(mol: Chem.Mol, start: int, end: int, T: float = 300.0, seed: int = 1, say=None,
         tables: dict | None = None) -> WalkResult:
    """Set the backbone torsions of ``mol``'s conformer (it needs one: any embedding) by the self-avoiding walk
    from backbone atom ``start`` to ``end``. Returns the molecule (a copy) and the tables used."""
    mol = Chem.Mol(mol)
    if mol.GetNumConformers() == 0:
        raise WalkError("the chain needs a first embedding (bond lengths, angles and rings come from it)")
    conf = mol.GetConformer()
    path = backbone(mol, start, end)
    rot = rotatable(mol, path)
    own = owners(mol, path)
    near = near_bonds(mol, 3)
    heavy = np.array([a.GetAtomicNum() > 1 for a in mol.GetAtoms()])
    bonds = [(path[p], path[p + 1]) for p in rot]
    cls = bond_classes(mol, bonds)
    tables = dict(tables or {})
    for (a, b), k in cls.items():
        if k not in tables:
            frag, dih = fragment(mol, a, b)
            tables[k] = scan(frag, dih)
            if say:
                t = tables[k]
                mins = t.angles[(t.energy < np.roll(t.energy, 1)) & (t.energy <= np.roll(t.energy, -1))]
                say(f"  torsion class {len(tables)}: {t.method} scan, minima at "
                    + ", ".join(f"{m:.0f}°" for m in mins))
    rng = np.random.default_rng(seed)
    # the dihedral i–a–b–l each rotatable bond is set by (i, l: backbone neighbours)
    dihs = [(path[p - 1], path[p], path[p + 1], path[p + 2]) for p in rot]
    # atoms final once rotatable bond j is set: owners in (rot[j], rot[j+1]]; before any: owners ≤ rot[0]
    groups = []
    for j, p in enumerate(rot):
        hi = rot[j + 1] if j + 1 < len(rot) else len(path)
        groups.append(np.where((own > p) & (own <= hi))[0])
    on_path = set(path)
    side = []                      # per group: the side-group torsions turned with it (a phenyl, an ester)
    for g in groups:
        gs = set(int(a) for a in g)
        ds = []
        for u in gs & on_path:                             # bonds leaving the backbone itself
            for bd in mol.GetAtomWithIdx(u).GetBonds():
                v = bd.GetOtherAtomIdx(u)
                if v in on_path or bd.IsInRing() or bd.GetBondType() != Chem.BondType.SINGLE:
                    continue
                xs = [n.GetIdx() for n in mol.GetAtomWithIdx(v).GetNeighbors() if n.GetIdx() != u]
                ws = [n.GetIdx() for n in mol.GetAtomWithIdx(u).GetNeighbors() if n.GetIdx() != v]
                if xs and ws and any(mol.GetAtomWithIdx(x).GetAtomicNum() > 1 for x in xs):
                    ds.append((ws[0], u, v, xs[0]))
        side.append(ds)
    first = np.where(own <= rot[0])[0] if rot else np.arange(mol.GetNumAtoms())
    pos = np.asarray(conf.GetPositions(), float)
    placed = np.zeros(mol.GetNumAtoms(), bool)
    placed[first] = True
    res = WalkResult(mol, tables, cls)
    j = furthest = fails = 0
    budget = MAX_STEPS_PER_BOND * max(len(rot), 1)
    while j < len(rot):
        k = cls[bonds[j]]
        prob = tables[k].probabilities(T)
        ok = False
        tree = cKDTree(pos[placed])
        idx_placed = np.where(placed)[0]
        for _ in range(TRIES):
            res.steps += 1
            ang = float(rng.choice(tables[k].angles, p=prob) + rng.uniform(-SCAN_STEP / 2, SCAN_STEP / 2))
            for i in range(mol.GetNumAtoms()):
                conf.SetAtomPosition(i, pos[i].tolist())
            rdMolTransforms.SetDihedralDeg(conf, *dihs[j], ang)
            if side[j] and _ > 0:                          # the first draw keeps the side groups as they are
                for d in side[j]:
                    rdMolTransforms.SetDihedralDeg(conf, *d, float(rng.uniform(-180, 180)))
            trial = np.asarray(conf.GetPositions(), float)
            if _clear(trial, groups[j], tree, idx_placed, near, heavy):
                pos = trial
                placed[groups[j]] = True
                ok = True
                break
        if ok:
            j += 1
            continue
        res.backtracks += 1
        if res.steps > budget:
            raise WalkError(f"the walk could not place the chain ({res.steps} draws, {res.backtracks} steps back, "
                            f"stuck at backbone bond {furthest + 1} of {len(rot)}); "
                            "it may be too crowded or too stiff for this model")
        if j > furthest:
            furthest, fails = j, 0
        fails += 1
        back = max(0, j - BACK * (1 + fails // 4))         # stuck at the same place: step back further
        for jj in range(back, j + 1):
            if jj < len(groups):
                placed[groups[jj]] = False
        j = back
    for i in range(mol.GetNumAtoms()):
        conf.SetAtomPosition(i, pos[i].tolist())
    res.mol = mol
    return res


def _limit(heavy: np.ndarray, a: int, b: int) -> float:
    return CLEAR[(bool(heavy[a] or heavy[b]), bool(heavy[a] and heavy[b]))]


def _clear(x: np.ndarray, new: np.ndarray, tree: cKDTree, idx_placed: np.ndarray, near: list[set],
           heavy: np.ndarray) -> bool:
    if len(new) == 0:
        return True
    hits = tree.query_ball_point(x[new], r=max(CLEAR.values()))
    for a, hs in zip(new, hits):
        for h in hs:
            b = idx_placed[h]
            if b in near[a]:
                continue
            if np.linalg.norm(x[a] - x[b]) < _limit(heavy, a, b):
                return False
    # the new atoms among themselves (a side group swung into its own backbone)
    sub = cKDTree(x[new])
    for p, q in sub.query_pairs(max(CLEAR.values())):
        a, b = new[p], new[q]
        if b in near[a]:
            continue
        if np.linalg.norm(x[a] - x[b]) < _limit(heavy, a, b):
            return False
    return True


def size(mol: Chem.Mol, start: int, end: int) -> tuple[float, float]:
    """(Ree between the two backbone ends, Rg of the heavy atoms), Å."""
    x = np.asarray(mol.GetConformer().GetPositions(), float)
    h = np.array([a.GetAtomicNum() > 1 for a in mol.GetAtoms()])
    xh = x[h]
    return float(np.linalg.norm(x[end] - x[start])), float(np.sqrt(((xh - xh.mean(0)) ** 2).sum(1).mean()))
