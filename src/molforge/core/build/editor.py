"""The draw tool's model (Phase 3a.1): Avogadro-style editing of a System, Qt-free.

The GUI turns clicks into calls on ``Editor`` (``DrawController`` does the mapping and is tested
without a display). Every call is one step on the undo stack (``model/commands.py``) and refers to
atoms and bonds by their stable ``uid``, so a selection or a pick survives edits elsewhere.

Geometry rules for placing atoms are drawing aids, not force-field parameters: a new atom goes at
the sum of the two covalent radii (RDKit's periodic table) from the atom it is bonded to, in the
direction of the drag or away from the existing bonds. "Clean up" relaxes the drawing with MMFF94
(RDKit), or UFF when MMFF94 has no parameters for the molecule.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from ..model.commands import CommandStack
from ..model.system import System

_PT = Chem.GetPeriodicTable()
ORDERS = (1.0, 2.0, 3.0)

# Fragments: SMILES with one attachment point [*]. Attached to an atom, [*] takes the place of one of
# its hydrogens; placed on empty space, [*] becomes a hydrogen.
FRAGMENTS: dict[str, dict[str, str]] = {
    "Rings": {"Benzene (phenyl)": "[*]c1ccccc1", "Cyclohexane": "[*]C1CCCCC1", "Cyclopentane": "[*]C1CCCC1",
              "Cyclopropane": "[*]C1CC1", "Pyridine (4-yl)": "[*]c1ccncc1", "Naphthalene": "[*]c1ccc2ccccc2c1",
              "Oxirane (epoxide)": "[*]C1CO1", "Thiophene": "[*]c1cccs1", "Furan": "[*]c1ccco1"},
    "Groups": {"Methyl": "[*]C", "Ethyl": "[*]CC", "Hydroxyl": "[*]O", "Amine": "[*]N", "Carbonyl (aldehyde)": "[*]C=O",
               "Carboxylic acid": "[*]C(=O)O", "Ester (methyl)": "[*]C(=O)OC", "Amide": "[*]C(=O)N", "Nitrile": "[*]C#N",
               "Nitro": "[*][N+](=O)[O-]", "Trifluoromethyl": "[*]C(F)(F)F", "Glycidyl ether": "[*]OCC1CO1",
               "Vinyl": "[*]C=C", "Thiol": "[*]S", "Methoxy": "[*]OC"},
    "Monomers": {"DGEBA (epoxy)": "[*]C(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1",
                 "IPDA (amine hardener)": "[*]C1(C)CC(N)CC(C)(CN)C1",
                 "EGDGE (epoxy)": "[*]C1OC1COCCOCC1CO1", "HMDA (amine)": "[*]NCCCCCCN",
                 "4-Aminophenyl disulfide": "[*]c1cc(SSc2ccc(N)cc2)ccc1N", "Styrene": "[*]C=Cc1ccccc1",
                 "Methyl methacrylate": "[*]C(=C)C(=O)OC"},
}


def fragment_smiles(name_or_smiles: str) -> str:
    for group in FRAGMENTS.values():
        if name_or_smiles in group:
            return group[name_or_smiles]
    return name_or_smiles


class EditError(ValueError):
    pass


def bond_length(z1: int, z2: int) -> float:
    return float(_PT.GetRcovalent(int(z1)) + _PT.GetRcovalent(int(z2)))


def _unit(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    return v / n if n > 1e-9 else np.array([1.0, 0.0, 0.0])


def _perpendicular(v: np.ndarray) -> np.ndarray:
    a = np.array([0.0, 0.0, 1.0]) if abs(v[2]) < 0.9 else np.array([0.0, 1.0, 0.0])
    return _unit(np.cross(v, a))


def _free_direction(s: System, i: int, nbrs: list[int]) -> np.ndarray:
    """A direction from atom ``i`` that points away from its bonds (roughly tetrahedral / trigonal)."""
    p = s.positions
    if not nbrs:
        return np.array([1.0, 0.0, 0.0])
    us = [_unit(p[j] - p[i]) for j in nbrs]
    if len(us) == 1:
        u = us[0]
        # 109.5 degrees from the one bond, in a plane fixed by a perpendicular
        return _unit(-u * np.cos(np.radians(70.5)) + _perpendicular(u) * np.sin(np.radians(70.5)))
    d = -np.sum(us, axis=0)
    if np.linalg.norm(d) < 1e-3:                    # opposite bonds: go perpendicular
        return _perpendicular(us[0])
    return _unit(d)


def _rot_between(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Rotation matrix taking unit vector a onto unit vector b."""
    a, b = _unit(a), _unit(b)
    v = np.cross(a, b)
    c = float(np.dot(a, b))
    if np.linalg.norm(v) < 1e-9:
        if c > 0:
            return np.eye(3)
        axis = _perpendicular(a)
        return 2 * np.outer(axis, axis) - np.eye(3)
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx @ vx * (1 / (1 + c))


class Editor:
    """Editing operations on ``undo.system``. Each public method is one undo step."""

    def __init__(self, undo: CommandStack):
        self.undo = undo

    @property
    def s(self) -> System:
        return self.undo.system

    # ---- lookups
    def idx(self, uid: int) -> int:
        return self.s.index_of_uid(int(uid))

    def uid(self, idx: int) -> int:
        return int(self.s.atoms["uid"][int(idx)])

    def bond_index(self, bond_uid: int) -> int:
        hit = np.flatnonzero(self.s.topology["bonds"]["uid"] == int(bond_uid))
        if not len(hit):
            raise EditError(f"no bond with uid {bond_uid}")
        return int(hit[0])

    def bond_between(self, a_uid: int, b_uid: int) -> int | None:
        i, j = self.idx(a_uid), self.idx(b_uid)
        b = self.s.topology["bonds"]
        for k, (x, y) in enumerate(b["atoms"]):
            if {int(x), int(y)} == {i, j}:
                return int(b["uid"][k])
        return None

    def bond_atoms(self, bond_uid: int) -> tuple[int, int]:
        k = self.bond_index(bond_uid)
        i, j = self.s.topology["bonds"]["atoms"][k]
        return self.uid(i), self.uid(j)

    def _nbrs(self, i: int) -> list[int]:
        return self.s.neighbors()[i]

    def _changed(self) -> None:
        """A drawing edit invalidates the force field: angles and dihedrals, types and charges."""
        s = self.s
        for kind, width in (("angles", 3), ("dihedrals", 4), ("impropers", 4)):
            s.topology[kind] = {"atoms": np.zeros((0, width), np.int64), "type": np.zeros(0, np.int32)}
        for col in ("gaff_type", "type", "charge"):
            s.atoms.pop(col, None)
        s.meta.pop("charges", None)
        s.meta.pop("smiles", None)

    # ---- atoms and bonds
    def add_atom(self, z: int, position) -> int:
        with self.undo.edit(f"Add {Chem.GetPeriodicTable().GetElementSymbol(int(z))}"):
            rows = self.s.add_atoms([int(z)], np.asarray(position, float).reshape(1, 3), **self._defaults(1))
            uid = self.uid(rows[0])
            self._changed()
        return uid

    def _defaults(self, n: int) -> dict:
        cols = {}
        s = self.s
        if "formal_charge" in s.atoms:
            cols["formal_charge"] = np.zeros(n, s.atoms["formal_charge"].dtype)
        if "name" in s.atoms:
            cols["name"] = np.array([""] * n, dtype=object)
        return cols

    def add_bonded_atom(self, parent_uid: int, z: int, toward=None, order: float = 1.0) -> int:
        """A new atom bonded to ``parent_uid``: at bonding distance, toward ``toward`` (a point, for
        example where a drag ended) or away from the parent's other bonds."""
        s = self.s
        i = self.idx(parent_uid)
        p = s.positions[i]
        d = _unit(np.asarray(toward, float) - p) if toward is not None else _free_direction(s, i, self._nbrs(i))
        pos = p + bond_length(s.atoms["element"][i], z) * d
        with self.undo.edit(f"Draw {Chem.GetPeriodicTable().GetElementSymbol(int(z))}"):
            uid = self.uid(s.add_atoms([int(z)], pos.reshape(1, 3), **self._defaults(1))[0])
            s.add_bonds([(i, s.n_atoms - 1)], [float(order)])
            self._changed()
        return uid

    def bond(self, a_uid: int, b_uid: int, order: float = 1.0) -> int:
        """Bond two atoms; if they are bonded already, the order goes up by one (3 goes back to 1)."""
        if a_uid == b_uid:
            raise EditError("an atom cannot bond to itself")
        existing = self.bond_between(a_uid, b_uid)
        if existing is not None:
            self.cycle_bond(existing)
            return existing
        with self.undo.edit("Add Bond"):
            self.s.add_bonds([(self.idx(a_uid), self.idx(b_uid))], [float(order)])
            self._changed()
        return int(self.s.topology["bonds"]["uid"][-1])

    def cycle_bond(self, bond_uid: int) -> float:
        k = self.bond_index(bond_uid)
        o = float(self.s.topology["bonds"]["order"][k])
        new = ORDERS[(ORDERS.index(o) + 1) % 3] if o in ORDERS else 1.0
        return self.set_bond_order(bond_uid, new)

    def set_bond_order(self, bond_uid: int, order: float) -> float:
        k = self.bond_index(bond_uid)
        with self.undo.edit("Change Bond Order"):
            self.s.topology["bonds"]["order"][k] = float(order)
            self._changed()
        return float(order)

    def set_element(self, uid: int, z: int) -> None:
        i = self.idx(uid)
        with self.undo.edit(f"Change to {Chem.GetPeriodicTable().GetElementSymbol(int(z))}"):
            self.s.atoms["element"][i] = int(z)
            self._changed()

    def set_formal_charge(self, uid: int, q: int) -> None:
        i = self.idx(uid)
        with self.undo.edit("Change Formal Charge"):
            if "formal_charge" not in self.s.atoms:
                self.s.atoms["formal_charge"] = np.zeros(self.s.n_atoms, np.int16)
            self.s.atoms["formal_charge"][i] = int(q)
            self._changed()

    def delete_atoms(self, uids) -> None:
        idx = [self.idx(u) for u in uids]
        if not idx:
            return
        with self.undo.edit(f"Delete {len(idx)} Atom{'s' if len(idx) > 1 else ''}"):
            self.s.delete_atoms(idx)
            self._changed()

    def delete_bond(self, bond_uid: int) -> None:
        k = self.bond_index(bond_uid)
        with self.undo.edit("Delete Bond"):
            b = self.s.topology["bonds"]
            keep = np.ones(len(b["atoms"]), bool)
            keep[k] = False
            for col in b:
                b[col] = b[col][keep]
            self._changed()

    # ---- hydrogens
    def adjust_hydrogens(self, uids=None, label: str = "Adjust Hydrogens") -> tuple[int, int]:
        """Give each heavy atom (of ``uids``, default all) the hydrogens its bonds and formal charge leave
        room for (RDKit's default valences), adding or removing them. Returns (added, removed)."""
        s = self.s
        el = s.atoms["element"]
        heavy = [i for i in range(s.n_atoms) if el[i] != 1]
        scope = set(heavy) if uids is None else {self.idx(u) for u in uids if el[self.idx(u)] != 1}
        if not scope:
            return 0, 0
        nb = s.neighbors()
        fc = s.atoms.get("formal_charge", np.zeros(s.n_atoms, int))
        # heavy-atom graph with implicit hydrogens allowed: RDKit says how many each atom wants
        pos = {a: k for k, a in enumerate(heavy)}
        rw = Chem.RWMol()
        for a in heavy:
            at = Chem.Atom(int(el[a]))
            at.SetFormalCharge(int(fc[a]))
            rw.AddAtom(at)
        bt = {1.0: Chem.BondType.SINGLE, 2.0: Chem.BondType.DOUBLE, 3.0: Chem.BondType.TRIPLE,
              1.5: Chem.BondType.AROMATIC}
        for (i, j), o in zip(s.topology["bonds"]["atoms"], s.topology["bonds"]["order"]):
            if int(i) in pos and int(j) in pos:
                rw.AddBond(pos[int(i)], pos[int(j)], bt.get(float(o), Chem.BondType.SINGLE))
        m = rw.GetMol()
        try:
            m.UpdatePropertyCache(strict=False)
            Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
        except Exception:
            m.UpdatePropertyCache(strict=False)
        want = {a: m.GetAtomWithIdx(pos[a]).GetNumImplicitHs() for a in heavy}
        have = {a: [j for j in nb[a] if el[j] == 1] for a in heavy}
        remove = []
        add: dict[int, int] = {}
        for a in scope:
            extra = len(have[a]) - want[a]
            if extra > 0:
                remove += have[a][-extra:]
            elif extra < 0:
                add[a] = -extra
        if not remove and not add:
            return 0, 0
        with self.undo.edit(label):
            new_pos, parents = [], []
            p = s.positions
            for a, n in add.items():
                dirs = self._h_directions(a, n, [j for j in nb[a] if j not in remove])
                for d in dirs:
                    new_pos.append(p[a] + bond_length(el[a], 1) * d)
                    parents.append(a)
            if new_pos:
                n0 = s.n_atoms
                s.add_atoms([1] * len(new_pos), np.array(new_pos), **self._defaults(len(new_pos)))
                s.add_bonds([(a, n0 + k) for k, a in enumerate(parents)], [1.0] * len(parents))
            if remove:
                s.delete_atoms(remove)
            self._changed()
        return sum(add.values()), len(remove)

    def _h_directions(self, a: int, n: int, nbrs: list[int]) -> list[np.ndarray]:
        """``n`` directions for new hydrogens on atom ``a``: RDKit places them (AddHs with coordinates) on a
        copy of the atom's neighbourhood, so the angles follow the hybridisation."""
        s = self.s
        p = s.positions
        rw = Chem.RWMol()
        c = Chem.Atom(int(s.atoms["element"][a]))
        c.SetNoImplicit(True)
        c.SetNumExplicitHs(n)
        rw.AddAtom(c)
        for j in nbrs:
            x = Chem.Atom(int(s.atoms["element"][j]))
            x.SetNoImplicit(True)
            rw.AddAtom(x)
            rw.AddBond(0, rw.GetNumAtoms() - 1, Chem.BondType.SINGLE)
        m = rw.GetMol()
        m.UpdatePropertyCache(strict=False)
        conf = Chem.Conformer(m.GetNumAtoms())
        conf.SetAtomPosition(0, p[a].tolist())
        for k, j in enumerate(nbrs, 1):
            conf.SetAtomPosition(k, p[j].tolist())
        conf.Set3D(True)
        m.AddConformer(conf, assignId=True)
        try:
            mh = Chem.AddHs(m, addCoords=True)
            out = [_unit(np.array(mh.GetConformer().GetAtomPosition(k)) - p[a])
                   for k in range(m.GetNumAtoms(), mh.GetNumAtoms())]
            if len(out) == n and all(np.isfinite(o).all() for o in out):
                return out
        except Exception:
            pass
        d = _free_direction(s, a, nbrs)                 # fallback: all along the free direction, spread a little
        return [_unit(d + 0.3 * k * _perpendicular(d)) for k in range(n)]

    # ---- fragments
    def insert_fragment(self, name_or_smiles: str, at_uid: int | None = None, position=None) -> list[int]:
        """Insert a fragment. With ``at_uid``: bonded to that atom in place of one of its hydrogens (the
        atom must have one). Otherwise as a separate molecule centred at ``position`` (default: beside
        what is there)."""
        smi = fragment_smiles(name_or_smiles)
        m = Chem.MolFromSmiles(smi)
        if m is None:
            raise EditError(f"RDKit could not parse the fragment {smi!r}")
        dummies = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() == 0]
        if len(dummies) > 1:
            raise EditError("a fragment has at most one attachment point [*]")
        if at_uid is None and dummies:
            m = Chem.RWMol(m)
            m.GetAtomWithIdx(dummies[0]).SetAtomicNum(1)
            m = m.GetMol()
            Chem.SanitizeMol(m)
            dummies = []
        from rdkit import RDLogger
        mh = Chem.AddHs(m)
        params = AllChem.ETKDGv3()
        params.randomSeed = 0xF0F0
        RDLogger.DisableLog("rdApp.warning")           # the attachment point [*] has no force-field type: expected
        try:
            if AllChem.EmbedMolecule(mh, params) != 0:
                params.useRandomCoords = True
                if AllChem.EmbedMolecule(mh, params) != 0:
                    raise EditError(f"3D embedding failed for {smi!r}")
            if AllChem.MMFFHasAllMoleculeParams(mh):
                AllChem.MMFFOptimizeMolecule(mh, maxIters=500)
        finally:
            RDLogger.EnableLog("rdApp.warning")
        xyz = np.array(mh.GetConformer().GetPositions(), float)
        s = self.s
        el = s.atoms["element"]
        if at_uid is not None:
            i = self.idx(at_uid)
            hs = [j for j in self._nbrs(i) if el[j] == 1]
            if not dummies:
                raise EditError("this fragment has no attachment point; place it on empty space")
            if not hs:
                raise EditError("the atom has no hydrogen to replace")
            h = hs[0]
            d_idx = dummies[0]
            attach = mh.GetAtomWithIdx(d_idx).GetNeighbors()[0].GetIdx()
            # rotate so the fragment's attachment bond points along the atom -> hydrogen direction
            target = _unit(s.positions[h] - s.positions[i])
            R = _rot_between(xyz[attach] - xyz[d_idx], target)
            z_attach = mh.GetAtomWithIdx(attach).GetAtomicNum()
            anchor = s.positions[i] + bond_length(el[i], z_attach) * target
            xyz = (xyz - xyz[attach]) @ R.T + anchor
        else:
            centre = (np.asarray(position, float) if position is not None else
                      (np.array([s.positions[:, 0].max() + 4.0 + np.ptp(xyz[:, 0]) / 2, 0, 0]) if s.n_atoms else
                       np.zeros(3)))
            xyz = xyz - xyz.mean(axis=0) + centre
        keep = [k for k in range(mh.GetNumAtoms()) if k not in dummies]
        local = {k: n for n, k in enumerate(keep)}
        with self.undo.edit(f"Insert {name_or_smiles}"):
            n0 = s.n_atoms
            zs = [mh.GetAtomWithIdx(k).GetAtomicNum() for k in keep]
            uids = [self.uid(r) for r in s.add_atoms(zs, xyz[keep], **self._defaults(len(keep)))]
            fcs = [mh.GetAtomWithIdx(k).GetFormalCharge() for k in keep]
            if any(fcs):
                if "formal_charge" not in s.atoms:
                    s.atoms["formal_charge"] = np.zeros(s.n_atoms, np.int16)
                s.atoms["formal_charge"][n0:] = fcs
            pairs, orders = [], []
            for b in mh.GetBonds():
                a1, a2 = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                if a1 in local and a2 in local:
                    pairs.append((n0 + local[a1], n0 + local[a2]))
                    orders.append(b.GetBondTypeAsDouble())
            if at_uid is not None:
                pairs.append((self.idx(at_uid), n0 + local[attach]))
                orders.append(1.0)
            s.add_bonds(pairs, orders)
            if at_uid is not None:
                s.delete_atoms([h])
            self._changed()
        return [int(u) for u in uids]

    # ---- geometry
    def clean_up(self, ff: str = "mmff", steps: int = 500, uids=None) -> dict:
        """Relax the drawing with MMFF94 (or UFF, or when MMFF94 lacks parameters), all atoms or only
        ``uids`` (the others held fixed)."""
        from .rdkit_bridge import rdkit_from_system
        s = self.s
        if not s.n_atoms:
            return {}
        try:
            m = rdkit_from_system(s)
        except Exception as e:
            raise EditError(f"the drawing is not a valid molecule yet ({e}); check valences and bond orders") from e
        used = ff.lower()
        if used == "mmff" and not AllChem.MMFFHasAllMoleculeParams(m):
            used = "uff"
        if used == "mmff":
            props = AllChem.MMFFGetMoleculeProperties(m)
            field = AllChem.MMFFGetMoleculeForceField(m, props)
        else:
            if not AllChem.UFFHasAllMoleculeParams(m):
                raise EditError("neither MMFF94 nor UFF has parameters for this molecule")
            field = AllChem.UFFGetMoleculeForceField(m)
        if uids is not None:
            move = {self.idx(u) for u in uids}
            for k in range(s.n_atoms):
                if k not in move:
                    field.AddFixedPoint(k)
        field.Initialize()
        e0 = field.CalcEnergy()
        more = field.Minimize(maxIts=int(steps))
        pos = np.array(field.Positions(), float).reshape(-1, 3)
        with self.undo.edit(f"Clean Up ({'MMFF94' if used == 'mmff' else 'UFF'})"):
            s.atoms["position"] = pos
        return {"force_field": "MMFF94" if used == "mmff" else "UFF", "energy_start": e0,
                "energy": field.CalcEnergy(), "converged": more == 0, "unit": "kcal/mol"}


# --------------------------------------------------------------------------- clicks -> edits
@dataclass
class Hit:
    """What is under the pointer: kind "atom" (uid), "bond" (bond uid) or "empty" (a world point)."""
    kind: str
    uid: int | None = None
    point: np.ndarray | None = None


class DrawController:
    """Maps pointer events to ``Editor`` calls, the way Avogadro's draw tool does:

    * click on empty space: a new atom of the current element;
    * drag from an atom to empty space: a new atom bonded to it; onto another atom: a bond;
    * click on an atom: change it to the current element;
    * click on a bond: cycle its order (1, 2, 3);
    * right click (``delete``) on an atom or a bond: delete it.

    With ``auto_h``, hydrogens are adjusted on the atoms an edit touched, and those hydrogens are part
    of the same undo step."""

    def __init__(self, editor: Editor, element: int = 6, order: float = 1.0, auto_h: bool = True):
        self.ed, self.element, self.order, self.auto_h = editor, int(element), float(order), auto_h
        self._press: Hit | None = None

    def press(self, hit: Hit) -> None:
        self._press = hit

    def release(self, hit: Hit) -> str:
        """Finish a click or a drag. Returns what was done (for the status line)."""
        start, self._press = self._press, None
        if start is None:
            return ""
        ed = self.ed
        touched: list[int] = []
        if start.kind == "atom" and hit.kind == "atom" and hit.uid == start.uid:
            if int(ed.s.atoms["element"][ed.idx(start.uid)]) != self.element:
                ed.set_element(start.uid, self.element)
                touched = [start.uid]
                what = "element changed"
            else:
                return ""
        elif start.kind == "atom" and hit.kind == "atom":
            ed.bond(start.uid, hit.uid, self.order)
            touched = [start.uid, hit.uid]
            what = "bond"
        elif start.kind == "atom":
            new = ed.add_bonded_atom(start.uid, self.element, toward=hit.point, order=self.order)
            touched = [start.uid, new]
            what = "atom drawn"
        elif start.kind == "bond" and hit.kind == "bond" and hit.uid == start.uid:
            ed.cycle_bond(start.uid)
            touched = list(ed.bond_atoms(start.uid))
            what = "bond order changed"
        elif start.kind == "empty":
            a = ed.add_atom(self.element, start.point)
            touched = [a]
            what = "atom placed"
            if hit.kind == "empty" and hit.point is not None and np.linalg.norm(hit.point - start.point) > 0.5:
                b = ed.add_bonded_atom(a, self.element, toward=hit.point, order=self.order)
                touched.append(b)
            elif hit.kind == "atom":
                ed.bond(a, hit.uid, self.order)
                touched.append(hit.uid)
        else:
            return ""
        if self.auto_h:
            self._merge_h(touched)
        return what

    def _merge_h(self, uids: list[int]) -> None:
        """Adjust hydrogens and fold that into the edit just made (one undo step)."""
        alive = [u for u in uids if np.any(self.ed.s.atoms["uid"] == u)]
        added, removed = self.ed.adjust_hydrogens(alive)
        if added or removed:
            self.ed.undo.fold_last()

    def delete(self, hit: Hit) -> str:
        ed = self.ed
        if hit.kind == "atom":
            nb = [ed.uid(j) for j in ed._nbrs(ed.idx(hit.uid)) if ed.s.atoms["element"][j] != 1]
            hs = [ed.uid(j) for j in ed._nbrs(ed.idx(hit.uid)) if ed.s.atoms["element"][j] == 1]
            ed.delete_atoms([hit.uid, *hs])
            if self.auto_h and nb:
                self._merge_h(nb)
            return "atom deleted"
        if hit.kind == "bond":
            a, b = ed.bond_atoms(hit.uid)
            ed.delete_bond(hit.uid)
            if self.auto_h:
                self._merge_h([a, b])
            return "bond deleted"
        return ""

