"""Copolymer chains: linear sequences of several monomers, and graft copolymers (ADR-0041; user 2026-12-11).

**Monomers** are repeat units as in ``polymer`` (a SMILES with ``[*:1]`` head and ``[*:2]`` tail). A **grafting
monomer** also has ``[*:3]``, where a side chain joins. The backbone's sequence, and each side chain's, come from
``sequence.draw``: every chain and every side chain draws its own, with its own seed.

**Building.** Every unit is added in its template's atom order (the dummies left out), as ``polymer`` does, so atom
``i`` of a unit of monomer M is atom ``i`` of every other unit of M. That is what lets types and charges computed on
short oligomers be copied (``parametrize_copolymer``).

* **A linear chain** is embedded in one go (RDKit distance geometry, then MMFF94 when it has parameters), as
  ``polymer.build_chain``.
* **A graft copolymer** is built in pieces, because a whole branched chain often fails to embed. The backbone is
  embedded with a hydrogen at each graft point, and each side chain is embedded with a hydrogen head cap. Each side
  chain is then moved so that its head atom sits on the backbone's graft bond, 1.5 Å from the graft atom, with its
  own head bond pointing back along it. It is turned about that bond to the angle, in 10° steps, where its heavy
  atoms clash least with those already placed. The two hydrogens are removed and the bond is made. A short MMFF94
  (or UFF) relaxation of the whole molecule follows. A side chain whose best angle still leaves heavy atoms closer
  than 1.2 Å is reported.
* **Graft points are never the first or last backbone unit:** those carry a homopolymer's end block (charges). A
  drawn sequence that puts the grafting monomer there is redrawn at that position from the other monomers.
* **Tacticity** applies to each unit with a backbone stereocentre, found on that monomer's own homopolymer
  (a grafting monomer's with ``[*:3]`` read as a hydrogen). How one monomer's stereocentres relate to another's is
  not controlled, and is said so.
"""
from __future__ import annotations

import json
import math
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from ..model.system import System
from . import polymer as pm
from . import sequence as sq
from .rdkit_bridge import minimise, system_from_rdkit

GRAFT_BOND = 1.5                         # Å: where a side chain's head atom is put on the graft bond
CLASH = 3.0                              # Å: heavy-atom pairs closer than this count in the placement score
TOO_CLOSE = 1.2                          # Å: a placement leaving heavy atoms this close is reported
SEGMENT_UNITS = 10                       # a linear piece longer than this is embedded in segments of this many units
SEGMENT_TRIES = 5                        # embeddings tried for a segment that can only be placed too close
SEGMENT_CLEAR = 2.0                      # Å: a segment placed with all heavy atoms at least this far apart is kept
JOIN_RELAX_ITERS = 300                   # the final MMFF steps over a chain joined from relaxed segments


class CopolymerError(ValueError):
    pass


@dataclass
class Template:
    """A repeat unit with explicit hydrogens: its dummies and the atoms they bond to."""
    mol: Chem.Mol
    hd: int
    ha: int
    td: int
    ta: int
    gd: int | None = None                # the graft dummy [*:3], and the atom it bonds to
    ga: int | None = None

    @property
    def dummies(self) -> set[int]:
        return {self.hd, self.td} | ({self.gd} if self.gd is not None else set())

    def kept(self) -> list[int]:
        """The unit's atoms in the chain, in template order."""
        return [i for i in range(self.mol.GetNumAtoms()) if i not in self.dummies]


def template(smiles: str) -> Template:
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise CopolymerError(f"RDKit could not parse the repeat unit {smiles!r}")
    m = Chem.AddHs(m)
    dum = [a for a in m.GetAtoms() if a.GetAtomicNum() == 0]
    d = {a.GetAtomMapNum(): a.GetIdx() for a in dum}
    if sorted(d) not in ([1, 2], [1, 2, 3]) or len(dum) != len(d):
        raise CopolymerError(f"{smiles!r}: a repeat unit needs [*:1] (head) and [*:2] (tail), and [*:3] only for a "
                             "grafting monomer")
    out = {}
    for k, i in d.items():
        nb = m.GetAtomWithIdx(i).GetNeighbors()
        if len(nb) != 1:
            raise CopolymerError(f"{smiles!r}: attachment point [*:{k}] must have exactly one bond")
        out[k] = (i, nb[0].GetIdx())
    g = out.get(3, (None, None))
    return Template(m, out[1][0], out[1][1], out[2][0], out[2][1], g[0], g[1])


@dataclass
class GraftSpec:
    monomer: str                         # the grafting monomer (its SMILES has [*:3])
    side: sq.SequenceSpec                # each side chain's sequence statistics
    every: int = 0                       # regular grafting: every m-th backbone unit (0 = as the backbone draws it)
    offset: int = 1                      # the first regular graft point (0-based backbone unit; never the ends)
    tail_cap: str = "[*][H]"             # closes each side chain's free end

    def to_dict(self) -> dict:
        return {"monomer": self.monomer, "side": self.side.to_dict(), "every": self.every, "offset": self.offset,
                "tail_cap": self.tail_cap}

    @classmethod
    def from_dict(cls, d: dict) -> GraftSpec:
        return cls(d["monomer"], sq.SequenceSpec.from_dict(d["side"]), int(d.get("every", 0)),
                   int(d.get("offset", 1)), d.get("tail_cap", "[*][H]"))


@dataclass
class CopolymerSpec:
    monomers: dict[str, str]             # name -> repeat-unit SMILES
    backbone: sq.SequenceSpec
    chains: int = 1
    head_cap: str = "[*][H]"
    tail_cap: str = "[*][H]"
    tacticity: str = "none"
    seed: int = 61453
    name: str = "copolymer"
    graft: GraftSpec | None = None

    def check(self) -> None:
        names = set(self.monomers)
        if set(self.backbone.monomers) - names:
            raise CopolymerError(f"the backbone uses monomers not defined: {sorted(set(self.backbone.monomers) - names)}")
        self.backbone.check()
        bb = self.backbone
        if bb.architecture == "explicit" and len(bb.sequences) > 1 and self.chains != len(bb.sequences):
            raise CopolymerError(f"{len(bb.sequences)} explicit sequences for {self.chains} chains: give one sequence "
                                 f"per chain (chains = {len(bb.sequences)}), or one sequence for every chain")
        if self.tacticity not in pm.TACTICITY:
            raise CopolymerError(f"tacticity must be one of {pm.TACTICITY}")
        tm = {k: template(v) for k, v in self.monomers.items()}
        grafting = {k for k, t in tm.items() if t.gd is not None}
        g = self.graft
        if g is None:
            if grafting & set(self.backbone.monomers):
                raise CopolymerError(f"{sorted(grafting)}: a monomer with [*:3] needs a graft definition")
            return
        if g.monomer not in grafting:
            raise CopolymerError(f"the grafting monomer {g.monomer!r} needs an attachment point [*:3]")
        if len(grafting) > 1:
            raise CopolymerError("one grafting monomer per copolymer")
        if g.every == 0 and g.monomer not in self.backbone.monomers:
            raise CopolymerError(f"the grafting monomer {g.monomer!r} must be in the backbone, or grafting regular "
                                 "(every)")
        if set(g.side.monomers) - names or set(g.side.monomers) & grafting:
            raise CopolymerError("side chains use linear monomers that are defined")
        g.side.check()
        if g.every < 0 or (g.every and not 0 < g.offset < self.backbone.length() - 1):
            raise CopolymerError("regular grafting needs every >= 1 and an offset that is not the first or last unit")

    def to_dict(self) -> dict:
        return {"monomers": dict(self.monomers), "backbone": self.backbone.to_dict(), "chains": self.chains,
                "head_cap": self.head_cap, "tail_cap": self.tail_cap, "tacticity": self.tacticity, "seed": self.seed,
                "name": self.name, "graft": self.graft.to_dict() if self.graft else None}

    @classmethod
    def from_dict(cls, d: dict) -> CopolymerSpec:
        return cls(dict(d["monomers"]), sq.SequenceSpec.from_dict(d["backbone"]), int(d.get("chains", 1)),
                   d.get("head_cap", "[*][H]"), d.get("tail_cap", "[*][H]"), d.get("tacticity", "none"),
                   int(d.get("seed", 61453)), d.get("name", "copolymer"),
                   GraftSpec.from_dict(d["graft"]) if d.get("graft") else None)


@dataclass
class Unit:
    monomer: str
    atoms: list[int]                     # atom indices in the chain, in template order
    chain: int = 0                       # 0 = the backbone, k = the k-th side chain
    position: int = 0                    # index along its own chain


@dataclass
class CopolymerChain:
    system: System
    sequence: list[str]                  # the backbone
    sides: list[list[str]]               # each side chain's sequence
    sites: list[int]                     # backbone positions carrying a side chain, in side-chain order
    units: list[Unit]
    head: list[int]                      # the backbone's head cap atoms
    tail: list[int]                      # the backbone's tail cap atoms
    side_tails: list[list[int]]          # each side chain's tail cap atoms
    notes: list[str] = field(default_factory=list)

    def backbone(self) -> list[Unit]:
        return [u for u in self.units if u.chain == 0]

    def side(self, k: int) -> list[Unit]:
        return [u for u in self.units if u.chain == k + 1]

    def blocks(self) -> list[list[int]]:
        """Charge blocks, each neutral: the backbone's head cap + first unit, each interior unit, the last unit +
        tail cap; each side unit, its last one with the side chain's tail cap."""
        bb = self.backbone()
        out = [self.head + bb[0].atoms, *[u.atoms for u in bb[1:-1]], bb[-1].atoms + self.tail] if len(bb) > 1 \
            else [self.head + bb[0].atoms + self.tail]
        for k in range(len(self.sides)):
            su = self.side(k)
            out += [u.atoms for u in su[:-1]] + [su[-1].atoms + self.side_tails[k]]
        return out


# ------------------------------------------------------------------------------------------------- the graph
class _Builder:
    """An RWMol assembled from pieces; every atom carries a key saying where it came from."""

    def __init__(self) -> None:
        self.rw = Chem.RWMol()
        self.keys: list[tuple] = []
        self.drop: set[int] = set()

    def add(self, m: Chem.Mol, key) -> int:
        off = self.rw.GetNumAtoms()
        for a in m.GetAtoms():
            na = Chem.Atom(a.GetAtomicNum())
            na.SetFormalCharge(a.GetFormalCharge())
            na.SetNoImplicit(True)
            na.SetIsAromatic(a.GetIsAromatic())
            self.rw.AddAtom(na)
            self.keys.append((*key, a.GetIdx()))
        for b in m.GetBonds():
            self.rw.AddBond(off + b.GetBeginAtomIdx(), off + b.GetEndAtomIdx(), b.GetBondType())
        return off

    def finish(self) -> tuple[Chem.Mol, list[tuple], dict[int, int]]:
        keep = [i for i in range(self.rw.GetNumAtoms()) if i not in self.drop]
        new = {old: k for k, old in enumerate(keep)}
        for i in sorted(self.drop, reverse=True):
            self.rw.RemoveAtom(i)
        mol = self.rw.GetMol()
        Chem.SanitizeMol(mol)
        return mol, [self.keys[i] for i in keep], new


def _cap_mol(smiles: str):
    return pm._cap(smiles)


def _linear(b: _Builder, seq: list[str], tm: dict[str, Template], head_cap: str | None, tail_cap: str, cid: int,
            graft_h: bool, start: int = 0, head_key: tuple | None = None, tail_key: tuple | None = None) -> dict:
    """Add one linear chain. ``head_cap`` None leaves its first unit's head open (a side chain, bonded later).
    ``graft_h``: a [*:3] becomes a hydrogen (a piece to embed) instead of being dropped (the whole molecule).
    ``start``: the first unit's position in the whole chain (a segment); ``head_key``/``tail_key``: the caps' keys
    when they are not the chain's own (a segment's temporary hydrogens)."""
    rec: dict = {"units": [], "sites": [], "head": [], "open": None}
    prev = None
    if head_cap is not None:
        cm, cd, ca = _cap_mol(head_cap)
        o = b.add(cm, head_key or ("hc", cid))
        b.drop.add(o + cd)
        prev = o + ca
        rec["head"] = [o + i for i in range(cm.GetNumAtoms()) if i != cd]
    for k, name in enumerate(seq, start):
        t = tm[name]
        o = b.add(t.mol, ("u", cid, k))
        b.drop |= {o + t.hd, o + t.td}
        if prev is None:
            rec["open"] = o + t.ha
        else:
            b.rw.AddBond(prev, o + t.ha, Chem.BondType.SINGLE)
        prev = o + t.ta
        if t.gd is not None:
            if graft_h:
                b.rw.GetAtomWithIdx(o + t.gd).SetAtomicNum(1)
                b.rw.GetAtomWithIdx(o + t.gd).SetAtomMapNum(0)
                b.keys[o + t.gd] = ("gH", cid, k)
            else:
                b.drop.add(o + t.gd)
            rec["sites"].append((k, o + t.ga, o + t.gd))
        rec["units"].append((name, k, [o + i for i in t.kept()]))
    cm, cd, ca = _cap_mol(tail_cap)
    o = b.add(cm, tail_key or ("tc", cid))
    b.drop.add(o + cd)
    b.rw.AddBond(prev, o + ca, Chem.BondType.SINGLE)
    rec["tail"] = [o + i for i in range(cm.GetNumAtoms()) if i != cd]
    return rec


def _whole(spec: CopolymerSpec, seq: list[str], sides: list[list[str]], tm: dict[str, Template]):
    """The whole chain as one molecule (no coordinates), with its units."""
    b = _Builder()
    bb = _linear(b, seq, tm, spec.head_cap, spec.tail_cap, 0, False)
    side_recs = []
    for k, (pos, ga, _) in enumerate(bb["sites"]):
        r = _linear(b, sides[k], tm, None, spec.graft.tail_cap, k + 1, False)
        b.rw.AddBond(ga, r["open"], Chem.BondType.SINGLE)
        side_recs.append(r)
    mol, keys, new = b.finish()
    units = [Unit(n, [new[i] for i in at], 0, k) for n, k, at in bb["units"]]
    for c, r in enumerate(side_recs):
        units += [Unit(n, [new[i] for i in at], c + 1, k) for n, k, at in r["units"]]
    return (mol, keys, units, [new[i] for i in bb["head"]], [new[i] for i in bb["tail"]],
            [[new[i] for i in r["tail"]] for r in side_recs], [p for p, _, _ in bb["sites"]])


# ------------------------------------------------------------------------------------------------- geometry
def _stereo_of(smiles: str) -> list[int]:
    """Positions (in template order, dummies left out) of a monomer's backbone stereocentres, found on the middle
    of its own four-unit homopolymer (a [*:3] read as a hydrogen)."""
    tm = {"X": template(smiles)}
    b = _Builder()
    r = _linear(b, ["X"] * 4, tm, "[*][H]", "[*][H]", 0, True)
    mol, _, new = b.finish()
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True, flagPossibleStereoCenters=True)
    centres = {i for i, _ in Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)}
    mid = [new[i] for i in r["units"][2][2]]
    return [k for k, a in enumerate(mid) if a in centres]


def _apply_tacticity(mol: Chem.Mol, units: list[tuple[str, list[int]]], stereo: dict[str, list[int]],
                     tacticity: str, seed: int) -> None:
    if tacticity == "none":
        return
    cw, ccw = Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW
    rng = np.random.default_rng(seed)
    k = 0
    for name, atoms in units:
        if not stereo.get(name):
            continue
        tag = cw if tacticity == "isotactic" else (cw if k % 2 == 0 else ccw) if tacticity == "syndiotactic" \
            else (cw if rng.random() < 0.5 else ccw)
        for p in stereo[name]:
            if p < len(atoms):
                mol.GetAtomWithIdx(atoms[p]).SetChiralTag(tag)
        k += 1


def _embed(mol: Chem.Mol, seed: int, what: str) -> None:
    params = AllChem.ETKDGv3()
    params.randomSeed = int(seed)
    if mol.GetNumAtoms() > 150:
        params.useRandomCoords = True
    if AllChem.EmbedMolecule(mol, params) != 0:
        params.useRandomCoords = True
        params.maxIterations = 2000
        if AllChem.EmbedMolecule(mol, params) != 0:
            raise CopolymerError(f"3D embedding failed for {what} ({mol.GetNumAtoms()} atoms); build it shorter")


RELAX_CUTOFF_ATOMS = 200                 # above this, MMFF counts non-bonded pairs within RELAX_CUTOFF only
RELAX_CUTOFF = 9.0                       # Å


def _relax(mol: Chem.Mol, iters: int) -> str:
    if AllChem.MMFFHasAllMoleculeParams(mol):
        if mol.GetNumAtoms() > RELAX_CUTOFF_ATOMS:
            # every pair made the final pass over a 560-atom chain take about 5 minutes; this pass only removes the
            # strain left at segment and side-chain joins, and the packed box is minimised and run with LAMMPS after
            ff = AllChem.MMFFGetMoleculeForceField(mol, AllChem.MMFFGetMoleculeProperties(mol),
                                                   nonBondedThresh=RELAX_CUTOFF)
            minimise(ff, iters)
        else:
            AllChem.MMFFOptimizeMolecule(mol, maxIters=iters)
        return "MMFF94"
    if AllChem.UFFHasAllMoleculeParams(mol):
        AllChem.UFFOptimizeMolecule(mol, maxIters=iters)
        return "UFF"
    return "none"


def _stretched_bonds(mol: Chem.Mol) -> int:
    """Bonds longer than ``tangles.STRETCH`` times the sum of their atoms' covalent radii."""
    from . import tangles
    pt = Chem.GetPeriodicTable()
    pos = mol.GetConformer().GetPositions()
    n = 0
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        r = pt.GetRcovalent(mol.GetAtomWithIdx(i).GetAtomicNum()) + pt.GetRcovalent(mol.GetAtomWithIdx(j).GetAtomicNum())
        n += float(np.linalg.norm(pos[i] - pos[j])) > tangles.STRETCH * r
    return n


def _relax_joined(mol: Chem.Mol, iters: int, notes: list[str]) -> None:
    """The MMFF pass over a chain joined from segments or side chains, undone when it stretches bonds. The joins
    can leave atoms nearly on top of each other (hydrogens 0.18 Å apart on a 153-unit PMMA chain, 2026-12-25), and
    RDKit's minimiser has no step limit: it flung single atoms 20-46 Å from all their neighbours, and the cure job
    stopped at its first minimisation ("Bond atom missing"). The unrelaxed chain is then kept; the packed box's
    minimisation (LAMMPS caps each step) or the melt push-off removes the overlaps."""
    conf = mol.GetConformer()
    before = conf.GetPositions()
    n0 = _stretched_bonds(mol)
    _relax(mol, iters)
    n1 = _stretched_bonds(mol)
    if n1 > n0:
        for i, p in enumerate(before):
            conf.SetAtomPosition(i, p.tolist())
        notes.append(f"the MMFF pass over the joins stretched {n1 - n0} bond(s) (atoms nearly on top of each other at "
                     "a join) and was undone; the box's minimisation relaxes the joins")


def _rotation(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """The rotation taking unit vector a onto unit vector b."""
    v = np.cross(a, b)
    c = float(np.dot(a, b))
    if np.linalg.norm(v) < 1e-9:
        if c > 0:
            return np.eye(3)
        p = np.array([1.0, 0, 0]) if abs(a[0]) < 0.9 else np.array([0, 1.0, 0])
        u = np.cross(a, p)
        u /= np.linalg.norm(u)
        return 2 * np.outer(u, u) - np.eye(3)
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx @ vx * (1.0 / (1.0 + c))


def _about(axis: np.ndarray, theta: float) -> np.ndarray:
    x, y, z = axis
    c, s = math.cos(theta), math.sin(theta)
    return np.array([[c + x * x * (1 - c), x * y * (1 - c) - z * s, x * z * (1 - c) + y * s],
                     [y * x * (1 - c) + z * s, c + y * y * (1 - c), y * z * (1 - c) - x * s],
                     [z * x * (1 - c) - y * s, z * y * (1 - c) + x * s, c + z * z * (1 - c)]])


def _place(local: np.ndarray, heavy: np.ndarray, u: np.ndarray, anchor: np.ndarray, placed: np.ndarray | None):
    """Turn a piece (coordinates relative to its joining atom, already aligned on the bond axis ``u``) about ``u`` in
    10° steps and put it at ``anchor`` in the orientation with the fewest heavy atoms within CLASH of the heavy atoms
    already placed. Returns the coordinates and the closest heavy-atom distance left (None when nothing is placed)."""
    from scipy.spatial import cKDTree
    if placed is None or not len(placed):
        return local + anchor, None
    tree = cKDTree(placed)
    best = best_x = best_min = None
    for step in range(36):
        x = local @ _about(u, step * math.pi / 18).T + anchor
        d, _ = tree.query(x[heavy], k=1, distance_upper_bound=CLASH)
        close = d[np.isfinite(d)]
        score = float(np.sum((CLASH - close) ** 2))
        if best is None or score < best:
            best, best_x, best_min = score, x, (float(close.min()) if close.size else CLASH)
    return best_x, best_min


def _embed_linear(src: Chem.Mol, src_keys: list[tuple], seq: list[str], tm: dict[str, Template], head_cap: str,
                  tail_cap: str, cid: int, graft_h: bool, seed: int, what: str, iters: int,
                  notes: list[str]) -> dict[tuple, np.ndarray]:
    """Coordinates, by atom key, of a linear piece whose molecule ``src`` (built by ``_linear`` with the same
    arguments, chiral tags set) is given. Up to SEGMENT_UNITS units it is embedded whole, as before. A longer one is
    embedded in segments of SEGMENT_UNITS units, each closed by temporary hydrogens and carrying ``src``'s chiral tags
    (a unit's bonds are in the same order whether its neighbour is the next unit or a hydrogen, so a tag means the
    same arrangement), and each segment is joined to the last on the bond those hydrogens stood for, turned to the
    orientation with the fewest heavy-atom contacts (as a side chain is). Distance-geometry embedding of a whole
    500-atom chain took 3 to 17 minutes; the segments take seconds."""
    if len(seq) <= SEGMENT_UNITS:
        _embed(src, seed, what)
        if iters:
            _relax(src, iters)
        pos = src.GetConformer().GetPositions()
        return {k: pos[i] for i, k in enumerate(src_keys)}
    src_idx = {k: i for i, k in enumerate(src_keys)}
    cuts = list(range(0, len(seq), SEGMENT_UNITS))
    if len(seq) - cuts[-1] < 3 and len(cuts) > 1:            # no segment shorter than three units at the tail
        cuts.pop()
    out: dict[tuple, np.ndarray] = {}
    placed_heavy: list[np.ndarray] = []
    prev_tail = None                                         # (tail atom position, its temporary hydrogen's position)
    for j, a in enumerate(cuts):
        b_ = cuts[j + 1] if j + 1 < len(cuts) else len(seq)
        last = j == len(cuts) - 1
        pb = _Builder()
        hk, tk = ("jh", cid, j), ("jt", cid, j)
        r = _linear(pb, seq[a:b_], tm, head_cap if j == 0 else "[*][H]", tail_cap if last else "[*][H]", cid,
                    graft_h, start=a, head_key=None if j == 0 else hk, tail_key=None if last else tk)
        smol, skeys, snew = pb.finish()
        for i, k in enumerate(skeys):
            if k in src_idx:
                smol.GetAtomWithIdx(i).SetChiralTag(src.GetAtomWithIdx(src_idx[k]).GetChiralTag())
        heavy = np.array([smol.GetAtomWithIdx(i).GetAtomicNum() > 1 for i in range(smol.GetNumAtoms())])
        best_x = best_c = None
        for attempt in range(SEGMENT_TRIES):
            # a segment that can only be placed through the chain already built is embedded again with another seed
            # (a deep overlap can leave a bond through a ring after relaxation); the best placement is kept
            _embed(smol, seed + 7907 * (j + 1) + 104723 * attempt, f"{what}, segment {j + 1} (units {a + 1}-{b_})")
            if iters:
                _relax(smol, min(iters, 500))
            spos = smol.GetConformer().GetPositions()
            if prev_tail is None:
                best_x, best_c = spos, None
                break
            t_atom, t_h = prev_tail
            u = t_h - t_atom
            u /= np.linalg.norm(u)
            ha = snew[r["units"][0][2][tm[seq[a]].kept().index(tm[seq[a]].ha)]]
            hh = next(i for i, k in enumerate(skeys) if k[:3] == hk)
            v = spos[hh] - spos[ha]
            v /= np.linalg.norm(v)
            local = (spos - spos[ha]) @ _rotation(v, -u).T
            x, closest = _place(local, heavy, u, t_atom + GRAFT_BOND * u, np.vstack(placed_heavy))
            if best_x is None or (closest is not None and closest > best_c):
                best_x, best_c = x, closest
            if closest is None or closest >= SEGMENT_CLEAR:
                break
        x = best_x
        if best_c is not None and best_c < TOO_CLOSE:
            notes.append(f"{what}: segment {j + 1} leaves heavy atoms {best_c:.2f} Å apart before relaxation "
                         f"(best of {SEGMENT_TRIES} embeddings)")
        keep = [i for i, k in enumerate(skeys) if k[:3] not in (hk, tk)]
        for i in keep:
            out[skeys[i]] = x[i]
        placed_heavy.append(x[[i for i in keep if heavy[i]]])
        if not last:
            ta = snew[r["units"][-1][2][tm[seq[b_ - 1]].kept().index(tm[seq[b_ - 1]].ta)]]
            th = next(i for i, k in enumerate(skeys) if k[:3] == tk)
            prev_tail = (x[ta], x[th])
    return out


EMBED_TRIES = 5                          # whole-chain embeddings before a tangled chain is refused


def build_chain(spec: CopolymerSpec, seq: list[str], sides: list[list[str]], seed: int, name: str,
                optimise: bool = True) -> CopolymerChain:
    """One chain with 3D coordinates, from its backbone sequence and side-chain sequences. A chain that comes out
    tangled (a ring threaded by a bond, or a bond stretched far past its length: ``tangles``), which no minimisation
    undoes, is built again with another seed; the first seed is the one given, so an untangled chain is as before."""
    from . import tangles
    found = None
    for attempt in range(EMBED_TRIES):
        use = int(seed) + 1000003 * attempt             # the embedding seed; the tacticity keeps ``seed``
        ch = _build_chain_once(spec, seq, sides, seed, name, optimise, embed_seed=use)
        found = tangles.find_in_system(ch.system)
        if not found:
            if attempt:
                ch.notes.append(f"embedded again {attempt} time(s): the first embedding(s) came out tangled")
            ch.system.meta["copolymer"]["embedding_seed"] = use
            return ch
    raise CopolymerError(f"every one of {EMBED_TRIES} embeddings of {name} ({len(seq)} units) came out tangled "
                         f"({found.describe()}); change the seed or build shorter chains")


def _build_chain_once(spec: CopolymerSpec, seq: list[str], sides: list[list[str]], seed: int, name: str,
                      optimise: bool = True, embed_seed: int | None = None) -> CopolymerChain:
    from scipy.spatial import cKDTree
    es = int(seed if embed_seed is None else embed_seed)

    tm = {k: template(v) for k, v in spec.monomers.items()}
    stereo = {k: _stereo_of(v) for k, v in spec.monomers.items()} if spec.tacticity != "none" else {}
    mol, keys, units, head, tail, side_tails, sites = _whole(spec, seq, sides, tm)
    notes: list[str] = []
    if not sides:
        _apply_tacticity(mol, [(u.monomer, u.atoms) for u in units], stereo, spec.tacticity, seed)
        if len(seq) <= SEGMENT_UNITS:
            _embed(mol, es, f"a chain of {len(seq)} units")
        else:
            xyz = _embed_linear(mol, keys, seq, tm, spec.head_cap, spec.tail_cap, 0, False, es,
                                f"a chain of {len(seq)} units", 500 if optimise else 0, notes)
            conf = Chem.Conformer(mol.GetNumAtoms())
            for i, k in enumerate(keys):
                conf.SetAtomPosition(i, xyz[k].tolist())
            mol.AddConformer(conf, assignId=True)
        if optimise:
            _relax_joined(mol, 2000 if len(seq) <= SEGMENT_UNITS else JOIN_RELAX_ITERS, notes)
    else:
        idx = {k: i for i, k in enumerate(keys)}
        coords = np.zeros((mol.GetNumAtoms(), 3))
        heavy = np.array([a.GetAtomicNum() > 1 for a in mol.GetAtoms()])
        # the backbone, a hydrogen at each graft point
        pb = _Builder()
        rb = _linear(pb, seq, tm, spec.head_cap, spec.tail_cap, 0, True)
        bmol, bkeys, bnew = pb.finish()
        _apply_tacticity(bmol, [(n, [bnew[i] for i in at]) for n, _, at in rb["units"]], stereo, spec.tacticity, seed)
        bxyz = _embed_linear(bmol, bkeys, seq, tm, spec.head_cap, spec.tail_cap, 0, True, es,
                             f"a backbone of {len(seq)} units", 1000 if optimise else 0, notes)
        graft_h = {}
        for k, p in bxyz.items():
            if k[0] == "gH":
                graft_h[k[2]] = p
            elif k in idx:
                coords[idx[k]] = p
        placed = [idx[k] for k in bkeys if k in idx]
        for c, pos in enumerate(sites):
            ps = _Builder()
            rs = _linear(ps, sides[c], tm, "[*][H]", spec.graft.tail_cap, c + 1, True)
            smol, skeys, snew = ps.finish()
            _embed(smol, es + 7919 * (c + 1), f"side chain {c + 1} ({len(sides[c])} units)")
            if optimise:
                _relax(smol, 500)
            spos = smol.GetConformer().GetPositions()
            hatom = snew[rs["units"][0][2][tm[sides[c][0]].kept().index(tm[sides[c][0]].ha)]]
            hcap = snew[rs["head"][0]]                           # the head cap's hydrogen
            g_atom = idx[("u", 0, pos, tm[seq[pos]].ga)]
            u = graft_h[pos] - coords[g_atom]
            u /= np.linalg.norm(u)
            v = spos[hcap] - spos[hatom]
            v /= np.linalg.norm(v)
            R = _rotation(v, -u)
            local = (spos - spos[hatom]) @ R.T
            anchor = coords[g_atom] + GRAFT_BOND * u
            mine = [i for i, k in enumerate(skeys) if k in idx]
            tree = cKDTree(coords[[p for p in placed if heavy[p]]]) if placed else None
            hv = np.array([smol.GetAtomWithIdx(i).GetAtomicNum() > 1 for i in mine])
            best, best_x, best_min = None, None, None
            for step in range(36):
                x = local[mine] @ _about(u, step * math.pi / 18).T + anchor
                if tree is None:
                    best, best_x = 0.0, x
                    break
                d, _ = tree.query(x[hv], k=1, distance_upper_bound=CLASH)
                close = d[np.isfinite(d)]
                score = float(np.sum((CLASH - close) ** 2))
                if best is None or score < best:
                    best, best_x, best_min = score, x, (float(close.min()) if close.size else CLASH)
            for j, i in enumerate(mine):
                coords[idx[skeys[i]]] = best_x[j]
            placed += [idx[skeys[i]] for i in mine]
            if best_min is not None and best_min < TOO_CLOSE:
                notes.append(f"side chain {c + 1} at backbone unit {pos + 1}: its best orientation leaves heavy atoms "
                             f"{best_min:.2f} Å apart before relaxation")
        conf = Chem.Conformer(mol.GetNumAtoms())
        for i, p in enumerate(coords):
            conf.SetAtomPosition(i, p.tolist())
        mol.AddConformer(conf, assignId=True)
        if optimise:
            _relax_joined(mol, 500, notes)
    s = system_from_rdkit(mol, name)
    s.meta["copolymer"] = {"spec": spec.to_dict(), "sequence": list(seq), "sides": [list(x) for x in sides],
                           "seed": int(seed), "tacticity_note": ("each monomer's backbone stereocentres follow the "
                                                                "tacticity; how different monomers' relate is not "
                                                                "controlled") if spec.tacticity != "none" else ""}
    return CopolymerChain(s, list(seq), [list(x) for x in sides], sites, units, head, tail, side_tails, notes)


# ------------------------------------------------------------------------------------------------- sequences
def draw_chains(spec: CopolymerSpec) -> list[dict]:
    """Each chain's backbone sequence, its graft points and side-chain sequences, with the seeds drawn."""
    spec.check()
    seqs, info = sq.draw(spec.backbone, spec.chains, spec.seed)
    out = []
    g = spec.graft
    for c, (seq, inf) in enumerate(zip(seqs, info)):
        seq = list(seq)
        rec: dict = {"chain": c + 1, "sequence": seq, "backbone": inf, "sides": [], "side_seeds": []}
        if g is not None:
            rng = np.random.default_rng(inf["seed"] + 17)
            if g.every:
                for k in range(len(seq)):
                    if k >= g.offset and (k - g.offset) % g.every == 0 and 0 < k < len(seq) - 1:
                        seq[k] = g.monomer
            others = [m for m in spec.backbone.monomers if m != g.monomer]
            if not others and (seq[0] == g.monomer or seq[-1] == g.monomer):
                raise CopolymerError("a brush with only the grafting monomer needs another monomer for the chain ends")
            for k in (0, len(seq) - 1):
                if seq[k] == g.monomer:
                    comp = spec.backbone.composition
                    p = np.array([float(comp.get(m, 1.0)) for m in others])
                    seq[k] = others[int(rng.choice(len(others), p=p / p.sum()))]
            n_sites = sum(1 for m in seq if m == g.monomer)
            if n_sites:
                sides, sinfo = sq.draw(g.side, n_sites, inf["seed"] + 104729)
                rec["sides"] = sides
                rec["side_seeds"] = [x["seed"] for x in sinfo]
        out.append(rec)
    return out


def build(spec: CopolymerSpec, optimise: bool = True, log=None) -> list[CopolymerChain]:
    """Every chain of the spec, each with its own sequence."""
    say = log or (lambda m: None)
    out = []
    for rec in draw_chains(spec):
        ch = build_chain(spec, rec["sequence"], rec["sides"], rec["backbone"]["seed"],
                         f"{spec.name}_{rec['chain']:03d}", optimise)
        ch.system.meta["copolymer"]["draw"] = {k: v for k, v in rec.items() if k not in ("sequence", "sides")}
        say(f"chain {rec['chain']}: {len(rec['sequence'])} backbone units, {len(rec['sides'])} side chains, "
            f"{ch.system.n_atoms} atoms" + (f"; {'; '.join(ch.notes)}" if ch.notes else ""))
        out.append(ch)
    return out


def chain_of(s: System) -> CopolymerChain | None:
    """The ``CopolymerChain`` of a System built here, rebuilt from its metadata (the graph only); None if the
    System is not such a chain or its atoms were edited since."""
    m = s.meta.get("copolymer")
    if not m:
        return None
    spec = CopolymerSpec.from_dict(m["spec"])
    tm = {k: template(v) for k, v in spec.monomers.items()}
    mol, _, units, head, tail, side_tails, sites = _whole(spec, m["sequence"], m["sides"], tm)
    if mol.GetNumAtoms() != s.n_atoms or [a.GetAtomicNum() for a in mol.GetAtoms()] != [int(z) for z in s.atoms["element"]]:
        return None
    return CopolymerChain(s, list(m["sequence"]), [list(x) for x in m["sides"]], sites, units, head, tail, side_tails)


def statistics(spec: CopolymerSpec, chains: list[CopolymerChain]) -> dict:
    """The backbone's sequence statistics (``sequence.stats``) and, for a graft copolymer, the grafting density,
    the spacing between graft points, and the side chains' statistics."""
    bb = spec.backbone
    names = list(dict.fromkeys([*bb.monomers, *(m for c in chains for m in c.sequence)]))
    if names != bb.monomers or (spec.graft and spec.graft.every):
        # the graft points override the drawn statistics (regular grafting, or the ends redrawn): no prediction
        bb = sq.SequenceSpec("explicit", names, sequences=[c.sequence for c in chains])
    out = {"backbone": sq.stats([c.sequence for c in chains], bb)}
    if spec.graft:
        n = sum(len(c.sequence) for c in chains)
        sites = sum(len(c.sites) for c in chains)
        gaps = [b - a for c in chains for a, b in zip(c.sites, c.sites[1:])]
        out["graft"] = {"sites": sites, "density": sites / n if n else 0.0,
                        "mean_spacing": float(np.mean(gaps)) if gaps else None,
                        "spacing_sd": float(np.std(gaps)) if gaps else None}
        sides = [s for c in chains for s in c.sides]
        if sides:
            out["sides"] = sq.stats(sides, spec.graft.side)
    return out


def write_sequences(path: Path, spec: CopolymerSpec, chains: list[CopolymerChain]) -> Path:
    """``system/sequence.json``: the spec, and each chain's sequences and seeds, and the statistics."""
    data = {"spec": spec.to_dict(),
            "chains": [{"name": c.system.name, "sequence": "-".join(c.sequence), "sites": c.sites,
                        "sides": ["-".join(s) for s in c.sides],
                        "draw": c.system.meta.get("copolymer", {}).get("draw", {})} for c in chains],
            "statistics": statistics(spec, chains)}
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=1, default=float), encoding="utf-8")
    return path


# ------------------------------------------------------------------------------------------------- force field
def _side_of(t: Template) -> dict[int, str]:
    """For each kept atom of a template (by position), "head" or "tail": the attachment it is nearer by bonds."""
    d = Chem.GetDistanceMatrix(t.mol)
    return {k: ("head" if d[i, t.hd] <= d[i, t.td] else "tail") for k, i in enumerate(t.kept())}


def _types(s: System, atoms: list[int]) -> list[str]:
    return [str(x) for x in s.atoms["gaff_type"][atoms]]


def _charges(s: System, atoms: list[int]) -> list[float]:
    return [float(x) for x in s.atoms["charge"][atoms]]


def _homopolymer(name: str, smiles: str, head_cap: str, tail_cap: str, method: str, wd: Path | None, opts: dict):
    """A monomer's three-unit homopolymer, typed and charged as ``polymer.parametrize_chain`` does: the types and
    charges of its first block (head cap + unit), middle unit and last block (unit + tail cap)."""
    from .. import workflow as wf
    olig = pm.build_chain(pm.PolymerSpec(smiles, pm.OLIGOMER_UNITS, head_cap, tail_cap, name=f"{name}-3mer"))
    resp_like = method in ("resp", "resp_multi")
    wf.parametrize(olig.system, method, charge_groups=pm.unit_groups(olig) if resp_like else None,
                   workdir=(wd / f"homo_{name}") if wd else None, **opts)
    b = olig.blocks()
    s = olig.system
    return {"types": [_types(s, x) for x in b], "q": [_charges(s, x) for x in b],
            "method": s.meta.get("charges", {}).get("method", method), "atoms": s.n_atoms,
            "requested": method, "smiles": smiles, "head_cap": head_cap, "tail_cap": tail_cap}


def homopolymers_from(path: str | Path) -> dict:
    """The homopolymers saved by an earlier copolymer build: a project folder or its ``system/copolymer_ff.json``.
    Each entry holds its monomer's SMILES, caps, charge method, and the types and charges of the head block, middle
    unit and tail block, so ``parametrize_copolymer(reuse=...)`` can take them instead of refitting."""
    p = Path(path)
    if p.is_dir():
        p = p / "system" / "copolymer_ff.json"
    if not p.is_file():
        raise CopolymerError(f"{p} not found: give a copolymer project folder or its system/copolymer_ff.json")
    homo = json.loads(p.read_text(encoding="utf-8")).get("homopolymers", {})
    full = {m: h for m, h in homo.items() if {"types", "q", "smiles", "requested"} <= set(h)}
    if not full:
        raise CopolymerError(f"{p} holds no reusable homopolymers (it was written before they were saved in full)")
    return full


def _reusable(h: dict | None, smiles: str, head_cap: str, tail_cap: str, method: str) -> bool:
    return bool(h) and (h.get("smiles"), h.get("head_cap"), h.get("tail_cap"), h.get("requested")) == (
        smiles, head_cap, tail_cap, method)


def _typed(spec: CopolymerSpec, seq: list[str], sides: list[list[str]], name: str, wd: Path | None,
           allow_analogs: bool) -> CopolymerChain:
    """A small chain typed by antechamber (no charges)."""
    from ..ff.gaff import assign_gaff
    ch = build_chain(spec, seq, sides, 4049, name)
    assign_gaff(ch.system, allow_analogs=True, workdir=(wd / name) if wd else None)
    return ch


def parametrize_copolymer(spec: CopolymerSpec, chains: list[CopolymerChain], charge_method: str = "resp",
                          workdir: str | Path | None = None, log=None, allow_analogs: bool = False, confirm=None,
                          qm_results: dict | None = None, reuse: dict | None = None) -> dict:
    """GAFF2 types, parameters and charges for every chain (ADR-0041 §2), in place.

    * **Charges:** each linear monomer's from its three-unit homopolymer (``polymer`` scheme: middle unit and end
      blocks constrained to zero in RESP), so any sequence is neutral; a chain end takes its monomer's end block. The
      grafting monomer's from a **branched oligomer**: X‑G‑X with a three-unit side chain and its cap, X the commonest
      other backbone monomer, every unit and end block constrained to zero.
    * **Types:** the same, then the **junction types**: antechamber types each cross-trimer A‑B‑A and B‑A‑B (no QM),
      and an atom of a unit whose type differs from its homopolymer's takes the cross-trimer's type when the
      neighbour on its side (head or tail, whichever it is nearer by bonds) is that other monomer. The branched
      oligomer gives the junction types at a graft point the same way.
    * Each block is then shifted to an exact zero (a rounding-size shift for RESP).

    ``qm_results``: {monomer name (or "graft"): a QM bundle's folder for that oligomer}. ``reuse``: homopolymers from
    an earlier build (``homopolymers_from``), taken when the monomer's SMILES, caps and charge method are the same;
    any other is refused, never silently refitted. Returns the report:
    the methods, the junction changes, each chain's largest shift, and ``typing_results`` (one TypingResult per
    chain, for its issues)."""
    from .. import workflow as wf
    from ..ff.gaff import parametrize_typed

    say = log or (lambda m: None)
    wd = Path(workdir) if workdir else None
    qm_results = qm_results or {}
    tm = {k: template(v) for k, v in spec.monomers.items()}
    g = spec.graft
    opts = {"allow_analogs": allow_analogs, "log": log, "confirm": confirm}
    used_bb = sorted({m for c in chains for m in c.sequence})
    used_side = sorted({m for c in chains for s in c.sides for m in s})
    linear = [m for m in sorted(set(used_bb) | set(used_side)) if tm[m].gd is None]
    homo, side_homo = {}, {}
    reuse = reuse or {}
    for m in linear:
        meth = "resp" if m in qm_results else charge_method
        if m in reuse:
            if not _reusable(reuse[m], spec.monomers[m], spec.head_cap, spec.tail_cap, meth):
                h = reuse[m]
                raise CopolymerError(
                    f"the saved homopolymer of {m} was made from {h.get('smiles')} with caps {h.get('head_cap')} / "
                    f"{h.get('tail_cap')} and {h.get('requested')} charges; this build has {spec.monomers[m]}, "
                    f"{spec.head_cap} / {spec.tail_cap} and {meth}. Leave it out to fit it again.")
            say(f"homopolymer of {m}: types and charges reused from the earlier build ({reuse[m]['method']})")
            homo[m] = reuse[m]
            continue
        say(f"homopolymer of {m}: types and charges from its {pm.OLIGOMER_UNITS}-mer")
        homo[m] = _homopolymer(m, spec.monomers[m], spec.head_cap, spec.tail_cap,
                               "resp" if m in qm_results else charge_method, wd,
                               {**opts, "qm_results": qm_results.get(m)})
    if g is not None:
        for m in used_side:
            if g.tail_cap != spec.tail_cap:
                say(f"homopolymer of {m} with the side chains' tail cap {g.tail_cap}")
                side_homo[m] = _homopolymer(f"{m}_side", spec.monomers[m], "[*][H]", g.tail_cap, charge_method, wd, opts)
            else:
                side_homo[m] = homo[m]
    junction: dict[tuple[str, str, str], dict[int, str]] = {}
    changes = []

    def note(mon: str, side: str, nb: str, pos: int, was: str, now: str, src: str):
        junction.setdefault((mon, side, nb), {})[pos] = now
        changes.append({"monomer": mon, "side": side, "neighbour": nb, "atom": pos + 1, "homopolymer": was,
                        "junction": now, "from": src})

    pairs = sorted({(a, b) for c in chains for a, b in zip(c.sequence, c.sequence[1:]) if a != b}
                   | {(a, b) for c in chains for s in c.sides for a, b in zip(s, s[1:]) if a != b})
    lin_pairs = sorted({tuple(sorted(p)) for p in pairs if tm[p[0]].gd is None and tm[p[1]].gd is None})
    for a, b in lin_pairs:
        for outer, mid in ((a, b), (b, a)):
            say(f"junction types: {outer}-{mid}-{outer}")
            tri = _typed(spec, [outer, mid, outer], [], f"tri_{outer}{mid}{outer}", wd, allow_analogs)
            got = _types(tri.system, tri.backbone()[1].atoms)
            sides = _side_of(tm[mid])
            for k, (was, now) in enumerate(zip(homo[mid]["types"][1], got)):
                if was != now:
                    note(mid, sides[k], outer, k, was, now, f"{outer}-{mid}-{outer}")
    graft_q = graft_t = None
    if g is not None and any(c.sides for c in chains):
        others = [m for m in used_bb if m != g.monomer]
        counts = {m: sum(c.sequence.count(m) for c in chains) for m in others}
        x = max(counts, key=counts.get)
        s_counts = {m: sum(s.count(m) for c in chains for s in c.sides) for m in used_side}
        smon = max(s_counts, key=s_counts.get)
        bspec = CopolymerSpec(spec.monomers, sq.SequenceSpec("explicit", [x, g.monomer], sequences=[[x, g.monomer, x]]),
                              1, spec.head_cap, spec.tail_cap, "none", 4051, f"{g.monomer}-branched",
                              GraftSpec(g.monomer, sq.SequenceSpec("explicit", [smon], sequences=[[smon] * 3]),
                                        tail_cap=g.tail_cap))
        say(f"graft point: types and charges from the branched oligomer {x}-{g.monomer}({smon}3)-{x}")
        br = build_chain(bspec, [x, g.monomer, x], [[smon] * 3], 4051, f"{g.monomer}-branched")
        resp_like = charge_method in ("resp", "resp_multi") or "graft" in qm_results
        wf.parametrize(br.system, "resp" if "graft" in qm_results else charge_method,
                       charge_groups=[(b_, 0.0) for b_ in br.blocks()] if resp_like else None,
                       workdir=(wd / "branched") if wd else None, **{**opts, "qm_results": qm_results.get("graft")})
        gu = br.backbone()[1]
        graft_t, graft_q = _types(br.system, gu.atoms), _charges(br.system, gu.atoms)
        bb = br.backbone()
        for unit, side in ((bb[0], "tail"), (bb[2], "head")):
            sides = _side_of(tm[x])
            for k, (was, now) in enumerate(zip(homo[x]["types"][1], _types(br.system, unit.atoms))):
                if was != now and sides[k] == side:
                    note(x, side, g.monomer, k, was, now, "branched oligomer")
        s0 = br.side(0)[0]
        sides = _side_of(tm[smon])
        for k, (was, now) in enumerate(zip(homo[smon]["types"][1], _types(br.system, s0.atoms))):
            if was != now and sides[k] == "head":
                note(smon, "head", g.monomer, k, was, now, "branched oligomer")
    report = {"homopolymers": {m: dict(h) for m, h in homo.items()},
              "junction_changes": changes, "chains": []}
    if graft_q is not None:
        report["graft"] = {"oligomer": f"{x}-{g.monomer}({smon}3)-{x}", "unit_charge_sum": float(sum(graft_q))}
    typings = []
    report["typing_results"] = typings                       # TypingResult per chain (not JSON: pop before writing)
    for ch in chains:
        s = ch.system
        types = np.empty(s.n_atoms, dtype=object)
        q = np.zeros(s.n_atoms)
        bb = ch.backbone()
        last_b = len(bb) - 1

        def put(u: Unit, nb_head: str | None, nb_tail: str | None, t_list, q_list):
            sides_u = _side_of(tm[u.monomer])
            for k, a in enumerate(u.atoms):
                nb = nb_head if sides_u[k] == "head" else nb_tail
                types[a] = junction.get((u.monomer, sides_u[k], nb), {}).get(k, t_list[k]) if nb else t_list[k]
                q[a] = q_list[k]

        for k, u in enumerate(bb):
            nb_h = ch.sequence[k - 1] if k > 0 else None
            nb_t = ch.sequence[k + 1] if k < last_b else None
            if u.monomer == (g.monomer if g else None):
                put(u, None, None, graft_t, graft_q)
                continue
            h = homo[u.monomer]
            if k == 0:
                n_cap = len(ch.head)
                types[ch.head] = h["types"][0][:n_cap]
                q[ch.head] = h["q"][0][:n_cap]
                put(u, None, nb_t, h["types"][0][n_cap:], h["q"][0][n_cap:])
            elif k == last_b:
                n_u = len(u.atoms)
                put(u, nb_h, None, h["types"][2][:n_u], h["q"][2][:n_u])
                types[ch.tail] = h["types"][2][n_u:]
                q[ch.tail] = h["q"][2][n_u:]
            else:
                put(u, nb_h, nb_t, h["types"][1], h["q"][1])
        for c in range(len(ch.sides)):
            su = ch.side(c)
            for k, u in enumerate(su):
                nb_h = ch.sides[c][k - 1] if k > 0 else g.monomer
                nb_t = ch.sides[c][k + 1] if k < len(su) - 1 else None
                h = side_homo.get(u.monomer, homo[u.monomer])
                if k == len(su) - 1:
                    n_u = len(u.atoms)
                    put(u, nb_h, None, h["types"][2][:n_u], h["q"][2][:n_u])
                    types[ch.side_tails[c]] = h["types"][2][n_u:]
                    q[ch.side_tails[c]] = h["q"][2][n_u:]
                else:
                    put(u, nb_h, nb_t, h["types"][1], h["q"][1])
        if any(t is None for t in types):
            raise CopolymerError(f"{s.name}: some atoms got no type (a bug)")
        shifts = []
        for b_ in ch.blocks():
            d = q[b_].sum() / len(b_)
            q[b_] -= d
            shifts.append(abs(float(d)))
        typings.append(parametrize_typed(s, [str(t) for t in types], allow_analogs=allow_analogs,
                                         workdir=(wd / s.name) if wd else None))
        s.set_column("charge", q)
        method = next(iter(homo.values()))["method"] if homo else charge_method
        s.meta["charges"] = {"method": f"copolymer/unit: {method}",
                             "note": (f"each monomer's unit charges from its {pm.OLIGOMER_UNITS}-mer homopolymer"
                                      + ("; the grafting unit's from a branched oligomer" if graft_q is not None else "")
                                      + f"; {len(changes)} junction type changes; largest per-atom shift "
                                        f"{max(shifts):.5f} e")}
        report["chains"].append({"name": s.name, "atoms": s.n_atoms, "charge": float(q.sum()),
                                 "largest_shift": max(shifts)})
        say(f"{s.name}: typed and charged, net charge {q.sum():+.2e} e")
    return report


def junction_pairs(spec: CopolymerSpec, sequences) -> list[tuple[str, str]]:
    """The monomer pairs that meet along the backbones (each pair once, sorted), linear monomers only: the pairs
    the junction check covers."""
    return sorted({tuple(sorted((a, b))) for seq in sequences for a, b in zip(seq, seq[1:])
                   if a != b and template(spec.monomers[a]).gd is None and template(spec.monomers[b]).gd is None})


def cross_trimer(spec: CopolymerSpec, outer: str, mid: str) -> CopolymerChain:
    """The junction check's cross-trimer outer‑mid‑outer, built as the check builds it (same seed, same name)."""
    return build_chain(spec, [outer, mid, outer], [], 4049, f"check_{outer}{mid}{outer}")


def saved(project_root: str | Path) -> tuple[CopolymerSpec, list[list[str]], dict]:
    """A copolymer project's spec and backbone sequences (system/sequence.json) and its force-field report
    (system/copolymer_ff.json)."""
    root = Path(project_root)
    sp, ff = root / "system" / "sequence.json", root / "system" / "copolymer_ff.json"
    if not sp.is_file() or not ff.is_file():
        raise CopolymerError(f"{root} is not a finished copolymer project (no system/sequence.json and "
                             "system/copolymer_ff.json)")
    seq = json.loads(sp.read_text(encoding="utf-8"))
    return (CopolymerSpec.from_dict(seq["spec"]), [c["sequence"].split("-") for c in seq["chains"]],
            json.loads(ff.read_text(encoding="utf-8")))


def resp_check(spec: CopolymerSpec, a: str, b: str, workdir: str | Path | None = None, log=None,
               homo: dict | None = None, qm_results: dict | None = None, **opts) -> list[dict]:
    """The opt-in junction check (ADR-0041 §2): RESP on A‑B‑A and B‑A‑B with each block constrained to zero; each
    middle unit's charges against its homopolymer's, atom by atom, and the unit's dipole with either set on the
    cross-trimer's geometry (debye, about the unit's centre of charge-free geometry). ``qm_results``: {"A-B-A": a
    copied-back QM bundle's folder} for cross-trimers whose HF steps ran on a cluster; the others run here."""
    from .. import workflow as wf
    wd = Path(workdir) if workdir else None
    homo = homo or {}
    qm_results = qm_results or {}
    out = []
    for outer, mid in ((a, b), (b, a)):
        if mid not in homo:
            homo[mid] = _homopolymer(mid, spec.monomers[mid], spec.head_cap, spec.tail_cap, "resp", wd, opts)
        tri = cross_trimer(spec, outer, mid)
        wf.parametrize(tri.system, "resp", charge_groups=[(x, 0.0) for x in tri.blocks()],
                       workdir=(wd / f"check_{outer}{mid}{outer}") if wd else None, log=log,
                       qm_results=qm_results.get(f"{outer}-{mid}-{outer}"), **opts)
        u = tri.backbone()[1]
        q_tri = np.array(_charges(tri.system, u.atoms))
        q_homo = np.array(homo[mid]["q"][1])
        pos = tri.system.positions[u.atoms]
        c = pos.mean(axis=0)
        e_A_debye = 4.80320
        mu = [float(np.linalg.norm(((pos - c) * qq[:, None]).sum(axis=0)) * e_A_debye) for qq in (q_homo, q_tri)]
        dq = np.abs(q_tri - q_homo)
        out.append({"trimer": f"{outer}-{mid}-{outer}", "unit": mid, "max_dq": float(dq.max()),
                    "atom": int(dq.argmax()) + 1, "mean_dq": float(dq.mean()), "dipole_homo_D": mu[0],
                    "dipole_junction_D": mu[1]})
    return out


# ------------------------------------------------------------------------------------------------- from options
def fractions(text: str) -> dict[str, float]:
    """'S=0.3,B=0.7' -> {'S': 0.3, 'B': 0.7}."""
    out = {}
    for part in (p for p in text.split(",") if p.strip()):
        k, _, v = part.partition("=")
        try:
            out[k.strip()] = float(v)
        except ValueError:
            raise CopolymerError(f"write a composition as NAME=FRACTION,NAME=FRACTION (got {part!r})") from None
    return out


def spec_from_options(monomers: dict[str, str], *, units: int = 20, chains: int = 10, random: str = "",
                      terminal: str = "", feed: str = "", ratios_source: str = "", conversion: float = 0.0,
                      pattern: str = "", blocks: str = "", gradient: str = "", sequences: str = "", graft: str = "",
                      side: str = "", side_random: str = "", side_units: int = 10, graft_every: int = 0,
                      graft_offset: int = 1, side_cap: str = "[*][H]", name: str = "copolymer",
                      head_cap: str = "[*][H]", tail_cap: str = "[*][H]", tacticity: str = "none",
                      seed: int = 61453) -> CopolymerSpec:
    """A ``CopolymerSpec`` from the text options of ``molforge copolymer`` and the Copolymer dialog: one
    architecture of random ('S=0.25,B=0.75'), terminal ('S,B=0.52;B,S=0.46' with feed, source, conversion),
    pattern ('A,B'), blocks ('A:50,B:50'), gradient ('S=0.9,B=0.1;S=0.1,B=0.9') or sequences (one per line, names
    separated by '-'); random over the linear backbone monomers when none is given."""
    chosen = [x for x, v in (("random", random), ("terminal", terminal), ("pattern", pattern), ("block", blocks),
                             ("gradient", gradient), ("explicit", sequences)) if v and str(v).strip()]
    if len(chosen) > 1:
        raise CopolymerError(f"choose one architecture, not {', '.join(chosen)}")
    arch = chosen[0] if chosen else "random"
    side_names = {side.partition(":")[0].strip()} if side else set(fractions(side_random))
    try:
        if arch == "random":
            comp = fractions(random) if random else {k: 1.0 for k in monomers if k != graft and k not in side_names}
            bb = sq.SequenceSpec("random", list(comp), units, comp)
        elif arch == "terminal":
            rat = {}
            for part in (p for p in terminal.split(";") if p.strip()):
                k, _, v = part.partition("=")
                rat[",".join(x.strip() for x in k.split(","))] = float(v)
            comp = fractions(feed)
            bb = sq.SequenceSpec("terminal", list(comp), units, comp, rat, ratios_source, conversion)
        elif arch == "pattern":
            pat = [x.strip() for x in pattern.split(",") if x.strip()]
            bb = sq.SequenceSpec("pattern", list(dict.fromkeys(pat)), units, pattern=pat)
        elif arch == "block":
            bl = [(x.partition(":")[0].strip(), int(x.partition(":")[2])) for x in blocks.split(",") if x.strip()]
            bb = sq.SequenceSpec("block", list(dict.fromkeys(m for m, _ in bl)), blocks=bl)
        elif arch == "gradient":
            h, _, t = gradient.partition(";")
            gh, gt = fractions(h), fractions(t)
            bb = sq.SequenceSpec("gradient", list(dict.fromkeys([*gh, *gt])), units, gradient=(gh, gt))
        else:
            seqs = [[x.strip() for x in line.split("-") if x.strip()] for line in sequences.splitlines() if line.strip()]
            bb = sq.SequenceSpec("explicit", list(dict.fromkeys(m for s_ in seqs for m in s_)), sequences=seqs)
    except ValueError as e:
        raise CopolymerError(str(e)) from None
    gspec = None
    if graft:
        if side:
            sm, _, sn = side.partition(":")
            sspec = sq.SequenceSpec("pattern", [sm.strip()], int(sn or side_units), pattern=[sm.strip()])
        else:
            sc = fractions(side_random)
            sspec = sq.SequenceSpec("random", list(sc), side_units, sc)
        gspec = GraftSpec(graft, sspec, graft_every, graft_offset, side_cap)
    spec = CopolymerSpec(dict(monomers), bb, chains, head_cap, tail_cap, tacticity, seed, name, gspec)
    spec.check()
    return spec


SPAN_ROOM = 1.25      # the box is at least this many times the longest chain's span (+4 Å)
PACK_RETRY = 0.6      # Packmol could not place the chains: the next try is at this fraction of the density
PACK_TRIES = 3


MELT_DENSITY = 0.8    # g/cm³: long chains placed whole (meltpack) at this density, below nearly every polymer melt
PACKINGS = ("auto", "melt", "packmol")


def pack(chains: list[CopolymerChain], density: float, log=None, workdir: Path | None = None, seed: int = 1234,
         packing: str = "auto", melt_density: float = MELT_DENSITY, T: float = 300.0):
    """Every chain once in one box. Packmol moves the chains as rigid coils, so the box must be wider than the
    longest of them with room to spare (SPAN_ROOM). When it is not at ``density``:

    * ``packing="auto"`` (with LAMMPS installed) or ``"melt"``: the chains are placed whole at ``melt_density`` and
      pushed apart with soft pairs (``meltpack``, Auhl et al. 2003), so they keep their walked sizes. The dilute box
      Packmol needed let each chain collapse on itself before NPT compressed it (polyisoprene ⟨R²⟩/M 0.18-0.22
      against 0.679 measured, 2026-12-25).
    * ``"packmol"`` (or ``"auto"`` without LAMMPS, with a warning): the box is packed less dense, and again whenever
      Packmol cannot place them all (down to PACK_RETRY of the density, PACK_TRIES times), and marked
      ``dilute_melt``, so the protocol still treats it as bulk (NPT compresses it). On 2026-12-12 ten 30-unit chains
      spanning up to 44 Å did not fit a 48.7 Å box after 35 min.

    Returns (the pack result, the density used)."""
    from .. import tools
    from .. import workflow as wf
    from .packmol import PackError
    if packing not in PACKINGS:
        raise CopolymerError(f"packing {packing!r}: one of {', '.join(PACKINGS)}")
    say = log or (lambda m: None)
    span = max(float(np.ptp(c.system.positions, axis=0).max()) for c in chains) + 4.0
    mass = sum(c.system.total_mass_amu() for c in chains) * 1.66053906660        # amu -> g/cm³ × Å³
    fits = mass / (SPAN_ROOM * span) ** 3
    dilute = fits < density
    if packing == "melt" or (packing == "auto" and dilute and len(chains) > 1):
        if tools.lammps().ok:
            from . import meltpack
            wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="molforge-melt-"))
            try:
                r = meltpack.pack([c.system for c in chains], melt_density, wd / "melt", T=T, seed=seed,
                                  name="_".join(c.system.name for c in chains[:1]) + f"_x{len(chains)}", log=log)
            except meltpack.MeltPackError as e:
                raise CopolymerError(str(e)) from None
            return r, r.density_g_cm3
        if packing == "melt":
            raise CopolymerError("--packing melt pushes the chains apart with LAMMPS, which was not found: install "
                                 "it (Window › Tools Setup) or use --packing packmol")
        say("WARNING: LAMMPS not found, so the long chains are packed dilute with Packmol; chains can collapse on "
            "themselves before NPT compresses the box (install LAMMPS for the melt placement)")
    if dilute:
        say(f"the longest chain spans {span - 4:.1f} Å, too much of the box at {density:g} g/cm³: packing at "
            f"{fits:.3f} g/cm³ instead (NPT compresses it)")
        density = fits
    for k in range(PACK_TRIES):
        try:
            r = wf.pack_mixture([(c.system, 1) for c in chains], density, log=log, workdir=workdir, seed=seed) \
                if len(chains) > 1 else wf.pack_box(chains[0].system, 1, density, log=log, workdir=workdir,
                                                    seed=seed)
            break
        except PackError as e:
            if k == PACK_TRIES - 1:
                raise CopolymerError(f"Packmol could not place the chains, down to {density:.3f} g/cm³: "
                                     f"{str(e).splitlines()[0]}") from None
            say(f"Packmol could not place the chains at {density:.3f} g/cm³; trying {density * PACK_RETRY:.3f} "
                "g/cm³ (NPT compresses it)")
            density *= PACK_RETRY
            dilute = True
    if dilute:
        r.system.meta["dilute_melt"] = True
    return r, density
