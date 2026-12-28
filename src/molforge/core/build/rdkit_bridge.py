"""Conversions between ``System`` and RDKit molecules, and SMILES → 3D building (RDKit is BSD-3)."""
from __future__ import annotations

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from ..model.system import System


def system_from_rdkit(mol: Chem.Mol, name: str = "molecule", conf_id: int = -1) -> System:
    if mol.GetNumConformers() == 0:
        raise ValueError("molecule has no 3D conformer")
    conf = mol.GetConformer(conf_id)
    s = System(name)
    z = [a.GetAtomicNum() for a in mol.GetAtoms()]
    pos = np.array(conf.GetPositions(), float)
    names = []
    counts: dict[str, int] = {}
    for a in mol.GetAtoms():
        sym = a.GetSymbol()
        counts[sym] = counts.get(sym, 0) + 1
        names.append(f"{sym}{counts[sym]}")
    s.add_atoms(z, pos, formal_charge=np.array([a.GetFormalCharge() for a in mol.GetAtoms()], np.int16),
                name=np.array(names, dtype=object))
    pairs, orders = [], []
    for b in mol.GetBonds():
        pairs.append((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
        orders.append(b.GetBondTypeAsDouble())
    s.add_bonds(pairs, orders)
    s.meta["smiles"] = Chem.MolToSmiles(Chem.RemoveHs(mol))
    return s


def rdkit_from_system(s: System) -> Chem.Mol:
    rw = Chem.RWMol()
    fc = s.atoms.get("formal_charge", np.zeros(s.n_atoms, int))
    for z, q in zip(s.atoms["element"], fc):
        a = Chem.Atom(int(z))
        a.SetFormalCharge(int(q))
        a.SetNoImplicit(True)
        rw.AddAtom(a)
    bt = {1.0: Chem.BondType.SINGLE, 2.0: Chem.BondType.DOUBLE, 3.0: Chem.BondType.TRIPLE, 1.5: Chem.BondType.AROMATIC}
    b = s.topology["bonds"]
    for (i, j), o in zip(b["atoms"], b["order"]):
        rw.AddBond(int(i), int(j), bt.get(float(o), Chem.BondType.SINGLE))
    mol = rw.GetMol()
    conf = Chem.Conformer(s.n_atoms)
    for i, p in enumerate(s.positions):
        conf.SetAtomPosition(i, p.tolist())
    mol.AddConformer(conf, assignId=True)
    Chem.SanitizeMol(mol)
    return mol


# RDKit's bond-order search tries every combination of valences; without a limit it never ended on a structure that has
# no answer (a region of an anhydrite crystal froze the window, 2026-12-26). Polymers and networks need a few hundred.
MAX_ORDER_STEPS = 20_000


def minimise(field, iters: int) -> int:
    """``field.Minimize(maxIts=iters)``, the same coordinates to the last bit, but the other threads keep running:
    ``Minimize`` holds Python's lock until it ends, so a chain built in the background still froze the window for up to
    two minutes (2026-12-27)."""
    from rdkit.Chem import rdForceFieldHelpers
    return rdForceFieldHelpers.OptimizeMolecule(field, maxIters=int(iters))


def n_atoms_of(smiles: str) -> int:
    """Atoms a SMILES gives, hydrogens included; 0 if RDKit cannot read it."""
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.error")
    try:
        mol = Chem.MolFromSmiles(smiles)
    finally:
        RDLogger.EnableLog("rdApp.error")
    return 0 if mol is None else mol.GetNumAtoms() + sum(a.GetTotalNumHs() for a in mol.GetAtoms())


def from_smiles(smiles: str, name: str | None = None, seed: int = 0xF0F0) -> System:
    """SMILES → explicit-H 3D System (RDKit ETKDGv3 embedding; no force-field relaxation yet)."""
    if not smiles or not smiles.strip():
        raise ValueError("the SMILES is empty: give a molecule, for example CCO for ethanol")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit could not parse SMILES {smiles!r}")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    try:
        if AllChem.EmbedMolecule(mol, params) != 0:
            params.useRandomCoords = True
            if AllChem.EmbedMolecule(mol, params) != 0:
                raise RuntimeError(f"3D embedding failed for {smiles[:80]!r}")
    except MemoryError as e:                # its own message is empty
        raise ValueError(f"{mol.GetNumAtoms()} atoms are too many to build from one SMILES; for a polymer use the "
                         "polymer builder with its repeat unit") from e
    s = system_from_rdkit(mol, name or smiles)
    s.meta["smiles_input"] = smiles
    return s


def embed_drawing(mol: Chem.Mol, seed: int = 0xF0F0) -> Chem.Mol:
    """A 2D drawing as an RDKit molecule → explicit-H 3D molecule. The stereochemistry drawn (wedges,
    double-bond geometry) is kept: the 3D embedding (ETKDGv3) honours it and the result is checked;
    MMFF94 relaxes the result when it has parameters. Used by the sketcher and by 2D molfile imports."""
    if mol.GetNumAtoms() == 0:
        raise ValueError("the drawing is empty")
    mol = Chem.Mol(mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    smiles = Chem.MolToSmiles(Chem.RemoveHs(mol))
    mol = Chem.AddHs(mol, addCoords=False)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, params) != 0:
            raise RuntimeError("3D embedding failed for the drawing")
    if AllChem.MMFFHasAllMoleculeParams(mol):
        AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    m3 = Chem.Mol(mol)
    Chem.AssignStereochemistryFrom3D(m3)
    got = Chem.MolToSmiles(Chem.RemoveHs(m3))
    if got != smiles:
        raise RuntimeError(f"the 3D structure lost the drawn stereochemistry ({smiles} became {got})")
    mol.SetProp("smiles_input", smiles)
    return mol


def from_molblock(molblock: str, name: str = "sketch", seed: int = 0xF0F0) -> System:
    """A 2D drawing (MDL molfile, for example from the Ketcher sketcher) → explicit-H 3D System
    (``embed_drawing``)."""
    mol = Chem.MolFromMolBlock(molblock, removeHs=False)
    if mol is None:
        raise ValueError("RDKit could not read the drawing (check valences)")
    if mol.GetNumAtoms() == 0:
        raise ValueError("the drawing is empty")
    mol = embed_drawing(mol, seed)
    s = system_from_rdkit(mol, name)
    m3 = Chem.Mol(mol)
    Chem.AssignStereochemistryFrom3D(m3)
    s.meta["smiles"] = Chem.MolToSmiles(Chem.RemoveHs(m3))
    s.meta["smiles_input"] = mol.GetProp("smiles_input")
    return s


def stereo_smiles(s: System) -> str:
    """Canonical SMILES of ``s`` with the stereochemistry of its 3D coordinates."""
    m = rdkit_from_system(s)
    Chem.AssignStereochemistryFrom3D(m)
    return Chem.MolToSmiles(Chem.RemoveHs(m))


AROMATIC_DIRECT = 300     # aromatic bonds: a graphene sheet or nanotube, not a molecule antechamber types


def to_molblock(s: System) -> str:
    """A molblock with Kekulé bonds (RDKit). A large periodic aromatic sheet (a 9 × 16-cell graphite slab, a cured
    network against one) defeats RDKit's kekulizer, and RDKit's ring perception on thousands of fused rings takes
    minutes (163 s on a 6 × 10-cell, 4-sheet slab that it can kekulize): a structure with more than
    ``AROMATIC_DIRECT`` aromatic bonds, or one RDKit cannot kekulize, is written here as V3000 with its aromatic bonds
    as aromatic (bond type 4). Kekulé bonds matter only to antechamber, which sees small molecules."""
    if int((s.topology["bonds"]["order"] == 1.5).sum()) > AROMATIC_DIRECT:
        return _v3000(s)
    try:
        return Chem.MolToMolBlock(rdkit_from_system(s), kekulize=True)
    except Chem.KekulizeException:
        return _v3000(s)


def _v3000(s: System) -> str:
    """A plain V3000 molblock of ``s``: elements, positions, formal charges, bonds (1.5 → 4, aromatic)."""
    code = {1.0: 1, 2.0: 2, 3.0: 3, 1.5: 4}
    fc = s.atoms.get("formal_charge", np.zeros(s.n_atoms, int))
    b = s.topology["bonds"]
    out = [s.name, "  MolForge" + " " * 10 + "3D", "", "  0  0  0     0  0            999 V3000", "M  V30 BEGIN CTAB",
           f"M  V30 COUNTS {s.n_atoms} {len(b['atoms'])} 0 0 0", "M  V30 BEGIN ATOM"]
    for i, (sym, (x, y, z), q) in enumerate(zip(s.symbols(), s.positions, fc)):
        out.append(f"M  V30 {i + 1} {sym} {x:.6f} {y:.6f} {z:.6f} 0" + (f" CHG={int(q)}" if int(q) else ""))
    out += ["M  V30 END ATOM", "M  V30 BEGIN BOND"]
    for k, ((i, j), o) in enumerate(zip(b["atoms"], b["order"])):
        out.append(f"M  V30 {k + 1} {code.get(float(o), 1)} {int(i) + 1} {int(j) + 1}")
    out += ["M  V30 END BOND", "M  V30 END CTAB", "M  END", ""]
    return "\n".join(out)


def gasteiger_charges(s: System) -> np.ndarray:
    """Gasteiger–Marsili charges (RDKit). PREVIEW ONLY (design-system badge); not for production."""
    mol = rdkit_from_system(s)
    AllChem.ComputeGasteigerCharges(mol)
    return np.array([a.GetDoubleProp("_GasteigerCharge") for a in mol.GetAtoms()])
