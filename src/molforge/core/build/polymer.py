"""Linear polymer chains from a repeat unit.

A repeat unit is a SMILES with two attachment points: ``[*:1]`` (head) and ``[*:2]`` (tail), for
example ``[*:1]CC[*:2]`` (polyethylene), ``[*:1]CC([*:2])c1ccccc1`` (polystyrene, head = CH2),
``[*:1]OCC[*:2]`` (poly(ethylene oxide)). Units are joined head to tail. Each chain end is closed
by a cap: a SMILES with one ``[*]``, by default ``[*][H]``.

Every unit is built with the same atom order, so atom ``k`` of one unit is atom ``k`` of every
other. That is what lets types and charges computed for a short oligomer be copied onto a chain
of any length (``parametrize_chain``):

* **Types.** antechamber types the oligomer (three units by default) like any molecule. The first
  unit with its cap, the middle unit, and the last unit with its cap give the types of the
  chain's first, interior and last units. ``check_oligomer`` verifies that a longer oligomer gets
  the same types, which is the assumption being made.
* **Charges** (a force-field design choice, see docs/phase3a.md). Default ``"unit"``: RESP on the
  oligomer with the charges of the middle unit constrained to sum to zero, and those of the first
  unit plus its cap likewise (so the last unit plus its cap is neutral too). An interior unit of
  the chain then carries exactly the fitted middle-unit charges, and a chain of any length is
  neutral with no correction. The constraint is the ``GROUP`` / ``ATOM`` input of AmberTools
  ``respgen`` (read in respgen.c, AmberTools 26), which writes it as a charge-group constraint of
  the two-stage RESP fit. Other methods (for example Gasteiger, for previews) are
  computed on the oligomer without constraints and each block is shifted uniformly to zero.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from ..model.system import System
from .rdkit_bridge import system_from_rdkit

TACTICITY = ("none", "isotactic", "syndiotactic", "atactic")


class PolymerError(ValueError):
    pass


@dataclass
class PolymerSpec:
    repeat: str                       # SMILES with [*:1] (head) and [*:2] (tail)
    n: int                            # number of repeat units
    head_cap: str = "[*][H]"          # closes the head of the first unit
    tail_cap: str = "[*][H]"          # closes the tail of the last unit
    tacticity: str = "none"           # for a stereocentre in the backbone of each unit
    seed: int = 61453
    name: str = "polymer"
    conformation: str = "auto"        # "walk" (chainwalk), "etkdg" (one embedding), "auto": walk above WALK_ATOMS
    walk_T: float = 300.0             # K, the temperature of the walk's torsion statistics


@dataclass
class Chain:
    system: System
    spec: PolymerSpec
    head: list[int]                   # atom indices of the head cap
    units: list[list[int]]            # atom indices of each unit, same order in every unit
    tail: list[int]
    stereo: list[int] = field(default_factory=list)      # 0-based position in the unit of each backbone stereocentre

    def blocks(self) -> list[list[int]]:
        """[head cap + first unit, interior units..., last unit + tail cap] as atom index lists."""
        if len(self.units) == 1:
            return [self.head + self.units[0] + self.tail]
        return [self.head + self.units[0], *self.units[1:-1], self.units[-1] + self.tail]


EMBED_TRIES = 5                 # embeddings of a chain before a tangled result is refused
WALK_ATOMS = 200                # "auto": chains above this many atoms get their torsions from the walk (a whole long
                                # chain embedded at once folds into a globule: NR 40-mer Ree²/Rg² 1.75 instead of ~6)
MAX_CHAIN_ATOMS = 200_000       # one chain: 200,000 atoms are about 0.9 million g/mol of polyethylene
CONFORMATIONS = ("auto", "walk", "etkdg")


def use_walk(conformation: str, n_atoms: int) -> bool:
    if conformation not in CONFORMATIONS:
        raise PolymerError(f"conformation must be one of {CONFORMATIONS}")
    return conformation == "walk" or (conformation == "auto" and n_atoms > WALK_ATOMS)


def chain_ends(mol: Chem.Mol, head: list[int], tail: list[int]) -> tuple[int, int]:
    """The first and last backbone atoms: the atoms the head and tail caps are bonded to."""
    def end(cap):
        return next(n.GetIdx() for a in cap for n in mol.GetAtomWithIdx(a).GetNeighbors() if n.GetIdx() not in cap)
    return end(head), end(tail)


def _unit(smiles: str) -> tuple[Chem.Mol, int, int, int, int]:
    """Repeat unit with explicit hydrogens: (mol, head dummy, head atom, tail dummy, tail atom)."""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise PolymerError(f"RDKit could not parse the repeat unit {smiles!r}")
    m = Chem.AddHs(m)
    d = {a.GetAtomMapNum(): a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() == 0}
    if sorted(d) != [1, 2] or sum(a.GetAtomicNum() == 0 for a in m.GetAtoms()) != 2:
        raise PolymerError("the repeat unit needs exactly two attachment points, written [*:1] (head) and [*:2] (tail)")
    out = []
    for k in (1, 2):
        nb = m.GetAtomWithIdx(d[k]).GetNeighbors()
        if len(nb) != 1:
            raise PolymerError(f"attachment point [*:{k}] must have exactly one bond")
        out += [d[k], nb[0].GetIdx()]
    if out[1] == out[3] and m.GetNumHeavyAtoms() < 1:
        raise PolymerError("empty repeat unit")
    return m, *out


def _cap(smiles: str) -> tuple[Chem.Mol, int, int]:
    m = Chem.MolFromSmiles(smiles, sanitize=False)
    if m is None:
        raise PolymerError(f"RDKit could not parse the end cap {smiles!r}")
    explicit_h = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() == 1]
    Chem.SanitizeMol(m)
    m = Chem.AddHs(m) if not explicit_h or m.GetNumAtoms() > 2 else m
    d = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() == 0]
    if len(d) != 1 or len(m.GetAtomWithIdx(d[0]).GetNeighbors()) != 1:
        raise PolymerError(f"the end cap {smiles!r} needs exactly one attachment point [*] with one bond")
    return m, d[0], m.GetAtomWithIdx(d[0]).GetNeighbors()[0].GetIdx()


def _graph(spec: PolymerSpec, n: int) -> tuple[Chem.Mol, list[int], list[list[int]], list[int]]:
    """The chain as one RDKit molecule (no coordinates), with the atom lists of its parts."""
    if n < 1:
        raise PolymerError("a chain needs at least one repeat unit")
    unit, hd, ha, td, ta = _unit(spec.repeat)
    if n * (unit.GetNumAtoms() - 2) > MAX_CHAIN_ATOMS:
        raise PolymerError(f"a chain of {n:,} units has {n * (unit.GetNumAtoms() - 2):,} atoms, more than the "
                           f"{MAX_CHAIN_ATOMS:,} MolForge builds; use fewer units")
    hcap, hcd, hca = _cap(spec.head_cap)
    tcap, tcd, tca = _cap(spec.tail_cap)
    rw = Chem.RWMol()
    drop: list[int] = []

    def add(m: Chem.Mol) -> int:
        off = rw.GetNumAtoms()
        for a in m.GetAtoms():
            na = Chem.Atom(a.GetAtomicNum())
            na.SetFormalCharge(a.GetFormalCharge())
            na.SetNoImplicit(True)
            na.SetIsAromatic(a.GetIsAromatic())
            rw.AddAtom(na)
        for b in m.GetBonds():
            rw.AddBond(off + b.GetBeginAtomIdx(), off + b.GetEndAtomIdx(), b.GetBondType())
        return off

    o = add(hcap)
    drop.append(o + hcd)
    prev = o + hca                              # the atom the next head bonds to
    head = [o + i for i in range(hcap.GetNumAtoms()) if i != hcd]
    units = []
    for _ in range(n):
        o = add(unit)
        drop += [o + hd, o + td]
        rw.AddBond(prev, o + ha, Chem.BondType.SINGLE)
        prev = o + ta
        units.append([o + i for i in range(unit.GetNumAtoms()) if i not in (hd, td)])
    o = add(tcap)
    drop.append(o + tcd)
    rw.AddBond(prev, o + tca, Chem.BondType.SINGLE)
    tail = [o + i for i in range(tcap.GetNumAtoms()) if i != tcd]
    keep = [i for i in range(rw.GetNumAtoms()) if i not in set(drop)]
    new = {old: k for k, old in enumerate(keep)}
    for i in sorted(drop, reverse=True):
        rw.RemoveAtom(i)
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    return mol, [new[i] for i in head], [[new[i] for i in u] for u in units], [new[i] for i in tail]


def _backbone_stereo(mol: Chem.Mol, units: list[list[int]]) -> list[int]:
    """Positions (within a unit) of stereocentres that lie on the chain backbone. Found on an interior
    unit of a chain long enough for its two chain directions to differ."""
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True, flagPossibleStereoCenters=True)
    centres = {i for i, _ in Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)}
    mid = units[len(units) // 2]
    return [k for k, a in enumerate(mid) if a in centres]


def build_chain(spec: PolymerSpec, n: int | None = None, optimise: bool = True) -> Chain:
    """Build the chain with 3D coordinates (RDKit distance geometry, then MMFF94 if it has parameters)."""
    if spec.tacticity not in TACTICITY:
        raise PolymerError(f"tacticity must be one of {TACTICITY}")
    n = spec.n if n is None else n
    mol, head, units, tail = _graph(spec, n)
    probe, _, pu, _ = _graph(spec, max(n, 4))
    stereo = _backbone_stereo(probe, pu)
    if spec.tacticity != "none":
        if not stereo:
            raise PolymerError("this repeat unit has no stereocentre in the backbone; tacticity does not apply")
        rng = np.random.default_rng(spec.seed)
        cw, ccw = Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW
        for k, u in enumerate(units):
            # the neighbour order of an atom is the same in every unit (same construction), so the same tag
            # is the same hand along the chain
            if spec.tacticity == "isotactic":
                tag = cw
            elif spec.tacticity == "syndiotactic":
                tag = cw if k % 2 == 0 else ccw
            else:
                tag = cw if rng.random() < 0.5 else ccw
            for pos in stereo:
                mol.GetAtomWithIdx(u[pos]).SetChiralTag(tag)
    from . import chainwalk, tangles
    walk = use_walk(spec.conformation, mol.GetNumAtoms())
    found = None
    walk_info = None
    tables = None
    for attempt in range(EMBED_TRIES):
        # a random-coordinate embedding can thread a ring through another (or a bond through a ring), which no
        # minimisation undoes: such a chain is embedded again with another seed
        seed = int(spec.seed) + 104729 * attempt
        params = AllChem.ETKDGv3()
        params.randomSeed = seed
        if mol.GetNumAtoms() > 150:
            params.useRandomCoords = True               # the default start often fails for long chains
        if AllChem.EmbedMolecule(mol, params) != 0:
            params.useRandomCoords = True
            params.maxIterations = 2000
            if AllChem.EmbedMolecule(mol, params) != 0:
                raise PolymerError(f"3D embedding failed for a chain of {n} units ({mol.GetNumAtoms()} atoms); "
                                   "build a shorter chain")
        if walk:
            s0, e0 = chain_ends(mol, head, tail)
            try:
                w = chainwalk.walk(mol, s0, e0, T=spec.walk_T, seed=seed, tables=tables)
            except chainwalk.WalkError as e:
                found = None
                walk_info = str(e)
                continue
            tables = w.tables
            mol.GetConformer().SetPositions(w.mol.GetConformer().GetPositions())
            walk_info = {"T": spec.walk_T, "torsion_classes": len(w.tables),
                         "scan": sorted({t.method for t in w.tables.values()}), "draws": w.steps,
                         "steps_back": w.backtracks}
        # a walked chain is not minimised in vacuum: MMFF folded 40-unit polyisoprene walks (⟨R²⟩/M 0.53 -> 0.41,
        # 20 walks; with only pairs < 3 Å, 0.48 -> 0.43 and 5-12 Å RMS moves, 2026-12-25). The walk keeps atoms
        # apart (chainwalk.CLEAR); the box's push-off and minimisation with the force field do the rest
        if optimise and not walk and AllChem.MMFFHasAllMoleculeParams(mol):
            AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
        found = tangles.find_in_mol(mol)
        if not found:
            break
    if walk and not isinstance(walk_info, dict):
        raise PolymerError(f"the chain walk failed {EMBED_TRIES} times for a chain of {n} units ({walk_info}); "
                           "build a shorter chain or use conformation 'etkdg'")
    if found:
        raise PolymerError(f"every one of {EMBED_TRIES} embeddings of the chain of {n} units came out tangled "
                           f"({found.describe()}); change the seed or build a shorter chain")
    s = system_from_rdkit(mol, spec.name if n == spec.n else f"{spec.name}-{n}mer")
    s.meta["polymer"] = {"repeat": spec.repeat, "n": n, "head_cap": spec.head_cap, "tail_cap": spec.tail_cap,
                         "tacticity": spec.tacticity, "seed": spec.seed, "embedding_seed": seed,
                         "smiles": Chem.MolToSmiles(Chem.RemoveHs(mol)),
                         "conformation": "walk" if walk else "etkdg"}
    if walk:
        s0, e0 = chain_ends(mol, head, tail)
        ree, rg = chainwalk.size(mol, s0, e0)
        s.meta["polymer"]["walk"] = {**walk_info, "Ree_A": round(ree, 2), "Rg_A": round(rg, 2)}
    return Chain(s, spec, head, units, tail, stereo)


def conformers(chain: Chain, count: int, seed: int | None = None, optimise: bool = True, say=None) -> list[System]:
    """``count`` copies of the (typed) chain, each with its own conformation from the chain walk: the first is the
    chain itself, the rest walk again from it with other seeds (same atoms, types and charges). A box packed from
    these has independent chain shapes instead of rotated copies of one. Only for a chain built by the walk."""
    meta = chain.system.meta.get("polymer") or {}
    if meta.get("conformation") != "walk" or count <= 1:
        return [chain.system] * max(count, 0)
    from . import chainwalk, tangles
    mol, head, _, tail = _graph(chain.spec, len(chain.units))
    if mol.GetNumAtoms() != chain.system.n_atoms:
        raise PolymerError("the chain doesn't match its spec: build it again")
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.SetPositions(np.asarray(chain.system.positions, float))
    mol.AddConformer(conf, assignId=True)
    s0, e0 = chain_ends(mol, head, tail)
    base = int(chain.spec.seed if seed is None else seed)
    out, tables, sizes = [chain.system], None, []
    k = 0
    while len(out) < count:
        k += 1
        if k > 5 * count:
            raise PolymerError(f"only {len(out)} of {count} chain conformations could be walked")
        try:
            w = chainwalk.walk(mol, s0, e0, T=chain.spec.walk_T, seed=base + 7919 * k, tables=tables)
        except chainwalk.WalkError:
            continue
        tables = w.tables
        m = w.mol                         # not minimised in vacuum (see build_chain)
        if tangles.find_in_mol(m):
            continue
        c = chain.system.copy()
        c.atoms["position"] = np.asarray(m.GetConformer().GetPositions(), float)
        sizes.append(chainwalk.size(m, s0, e0))
        out.append(c)
        if say:
            say(f"  chain {len(out)}: Ree {sizes[-1][0]:.1f} Å, Rg {sizes[-1][1]:.1f} Å")
    return out


def tacticity_of(chain: Chain) -> list[str]:
    """Relation of each unit's backbone stereocentre to the previous unit's: "m" (meso, same hand) or
    "r" (racemo), measured from the 3D coordinates: the sign of the signed volume spanned by the
    centre's previous backbone atom, next backbone atom and side group."""
    s, units = chain.system, chain.units
    if not chain.stereo:
        return []
    nbrs = s.neighbors()
    pos = s.positions
    owner = {a: k for k, u in enumerate(units) for a in u}
    owner.update({a: -1 for a in chain.head})
    owner.update({a: len(units) for a in chain.tail})
    place = {a: (k, i) for k, u in enumerate(units) for i, a in enumerate(u)}
    signs = []
    p = chain.stereo[0]
    # backbone of a unit: atoms on the shortest path between its two chain connections
    for k, u in enumerate(units):
        c = u[p]
        back = sorted((x for x in nbrs[c] if _on_backbone(x, c, nbrs, owner, k)),
                      key=lambda x: (owner[x], place.get(x, (0, 0))[1]))      # a cap atom can be a hydrogen
        side = [x for x in nbrs[c] if x not in back and s.atoms["element"][x] != 1]
        if len(back) != 2 or not side:
            return []
        a, b, d = pos[back[0]] - pos[c], pos[back[1]] - pos[c], pos[side[0]] - pos[c]
        signs.append(float(np.sign(np.dot(np.cross(a, b), d))))
    return ["m" if x == y else "r" for x, y in zip(signs, signs[1:])]


def _on_backbone(x: int, c: int, nbrs, owner: dict, k: int) -> bool:
    """True if leaving ``c`` through ``x`` reaches another unit or a cap without coming back through ``c``."""
    seen, frontier = {c, x}, [x]
    while frontier:
        a = frontier.pop()
        if owner.get(a, k) != k:
            return True
        for b in nbrs[a]:
            if b not in seen:
                seen.add(b)
                frontier.append(b)
    return False


def chain_of(s: System) -> Chain | None:
    """The ``Chain`` (which atoms belong to which unit) of a System built by ``build_chain``, from its
    metadata; None if the System is not such a chain or its atoms were edited since."""
    m = s.meta.get("polymer")
    if not m:
        return None
    spec = PolymerSpec(m["repeat"], int(m["n"]), m.get("head_cap", "[*][H]"), m.get("tail_cap", "[*][H]"),
                       m.get("tacticity", "none"), int(m.get("seed", 61453)), s.name)
    mol, head, units, tail = _graph(spec, spec.n)
    if mol.GetNumAtoms() != s.n_atoms or [a.GetAtomicNum() for a in mol.GetAtoms()] != [int(z) for z in s.atoms["element"]]:
        return None
    probe, _, pu, _ = _graph(spec, max(spec.n, 4))
    return Chain(s, spec, head, units, tail, _backbone_stereo(probe, pu))


# --------------------------------------------------------------------------- force field from an oligomer
OLIGOMER_UNITS = 3
# The oligomer's own seed: its geometry starts the conformer search its charges come from, so a box built with
# another --seed (a replica melt) gets the same charges, and its RESP is taken from the cache (2026-12-17).
OLIGOMER_SEED = 61453


def _copy_blocks(src: Chain, dst: Chain, column: str) -> np.ndarray:
    sb, db = src.blocks(), dst.blocks()
    vals = src.system.atoms[column]
    out = np.empty(dst.system.n_atoms, dtype=vals.dtype)
    out[db[0]] = vals[sb[0]]
    out[db[-1]] = vals[sb[-1]]
    for u in db[1:-1]:
        out[u] = vals[sb[1]]
    return out


def qm_molecule(s: System) -> System:
    """The molecule whose QM a charge calculation runs on: for a chain built here, its oligomer (that is
    what ``parametrize_chain`` charges; the chain itself is never sent to QM); otherwise ``s``."""
    chain = chain_of(s)
    if chain is None or chain.spec.n < OLIGOMER_UNITS:
        return s
    olig = build_chain(chain.spec, OLIGOMER_UNITS).system
    olig.name = f"{s.name}-{OLIGOMER_UNITS}mer"
    return olig


def unit_groups(olig: Chain) -> list[tuple[list[int], float]]:
    """RESP charge-group constraints for an oligomer: first unit + cap and middle unit each sum to zero."""
    b = olig.blocks()
    return [(b[0], 0.0), (b[1], 0.0)]


def check_oligomer(spec: PolymerSpec, workdir: str | Path | None = None, units: int = OLIGOMER_UNITS) -> list[str]:
    """Problems with typing a chain from a ``units``-mer: the GAFF types of a longer oligomer
    (``units + 2``), block by block, must equal those copied from the short one. Empty list = fine."""
    from ..ff.gaff import assign_gaff
    wd = Path(workdir) if workdir else None
    short, long_ = build_chain(spec, units), build_chain(spec, units + 2)
    assign_gaff(short.system, allow_analogs=True, workdir=(wd / "short") if wd else None)
    assign_gaff(long_.system, allow_analogs=True, workdir=(wd / "long") if wd else None)
    copied = _copy_blocks(short, long_, "gaff_type")
    real = long_.system.atoms["gaff_type"]
    bad = np.flatnonzero(copied.astype(str) != real.astype(str))
    return [f"atom {i + 1} of the {units + 2}-mer: {real[i]} from antechamber, {copied[i]} copied from the {units}-mer"
            for i in bad]


def parametrize_chain(spec: PolymerSpec, charge_method: str = "resp", charge_scheme: str = "unit",
                      workdir: str | Path | None = None, log=None, allow_analogs: bool = False,
                      confirm=None, oligomer_units: int = OLIGOMER_UNITS,
                      chain: Chain | None = None, qm_results=None,
                      forcefield: str = "gaff2") -> tuple[Chain, object, Chain]:
    """Build the chain and give it GAFF2 types, parameters and charges from an oligomer.

    ``forcefield`` "uff" or "dreiding" (ADR-0043: PDMS and other Si or B backbones): the oligomer is typed and charged
    with that generic force field;
    the chain is typed by UFF directly (its types depend only on each atom's element, hybridisation and bonds, so
    they need no copying), refused if they differ from the oligomer's, and takes the oligomer's charges as below.

    Returns (chain, typing result of the chain, the oligomer). ``charge_scheme``: "unit" (see the
    module text) or "shift" (unconstrained charges on the oligomer, each block shifted uniformly to
    zero; the only choice for non-RESP methods). ``chain``: an already built chain of this spec (for
    example one whose geometry was optimised); it is typed in place instead of building a new one.
    ``qm_results``: a QM job bundle's folder for the oligomer (``qm_molecule``), copied back from a cluster."""
    from .. import workflow as wf
    from ..ff import charges as ch
    from ..ff.gaff import parametrize_typed

    if charge_scheme not in ("unit", "shift"):
        raise PolymerError("charge_scheme must be 'unit' or 'shift'")
    say = log or (lambda m: None)
    wd = Path(workdir) if workdir else None
    if spec.n < oligomer_units:
        raise PolymerError(f"a chain of fewer than {oligomer_units} units is a small molecule: parametrise it directly")
    olig = build_chain(replace(spec, seed=OLIGOMER_SEED), oligomer_units)
    resp_like = charge_method in ("resp", "resp_multi")
    scheme = charge_scheme if resp_like else "shift"
    groups = unit_groups(olig) if scheme == "unit" else None
    wf.parametrize(olig.system, "resp" if qm_results else charge_method, allow_analogs=allow_analogs, log=log,
                   workdir=(wd / "oligomer") if wd else None, confirm=confirm, charge_groups=groups,
                   qm_results=qm_results, version=forcefield)
    chain = chain if chain is not None else build_chain(spec)
    gtypes = _copy_blocks(olig, chain, "gaff_type")
    q = _copy_blocks(olig, chain, "charge").astype(float)
    sums = [float(olig.system.atoms["charge"][b].sum()) for b in olig.blocks()]
    shifts = []
    for b in chain.blocks():                                  # exact zero per block (a rounding-size shift for "unit")
        d = q[b].sum() / len(b)
        q[b] -= d
        shifts.append(float(d))
    if forcefield in ("uff", "dreiding"):
        from ..ff import plugins
        res = plugins.get(forcefield).type(chain.system)
        got = np.asarray(chain.system.atoms["gaff_type"]).astype(str)
        bad = [i for i, (a, b) in enumerate(zip(got, gtypes.astype(str))) if a != b]
        if res.ok and bad:
            raise PolymerError(f"{forcefield.upper()} types the chain differently from the {oligomer_units}-mer at {len(bad)} atoms "
                               f"(first: atom {bad[0] + 1}, {gtypes[bad[0]]} in the oligomer, {got[bad[0]]} in the "
                               "chain): the oligomer's charges would not fit them")
    else:
        res = parametrize_typed(chain.system, list(gtypes.astype(str)), allow_analogs=allow_analogs,
                                workdir=(wd / "chain") if wd else None)
    chain.system.set_column("charge", q)
    note = (f"{olig.system.meta.get('charges', {}).get('method', charge_method)} on the {oligomer_units}-mer; "
            + ("unit charges constrained to zero in the fit" if scheme == "unit" else
               "unconstrained fit, each block shifted uniformly to zero")
            + f"; block sums on the oligomer {', '.join(f'{x:+.4f}' for x in sums)} e; largest per-atom shift "
              f"{max(abs(x) for x in shifts):.5f} e")
    chain.system.meta["charges"] = {"method": f"polymer/{scheme}: {ch.METHODS.get(charge_method, charge_method)}",
                                    "note": note}
    say(f"chain of {spec.n} units, {chain.system.n_atoms} atoms: types and charges from the {oligomer_units}-mer; {note}")
    return chain, res, olig
