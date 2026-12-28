"""The draw tool's model (Phase 3a.1): clicks -> edits, hydrogens, fragments, clean up, undo, stable ids."""
import numpy as np
import pytest
from rdkit import Chem

from molforge.core.build.editor import FRAGMENTS, DrawController, EditError, Editor, Hit
from molforge.core.build.rdkit_bridge import rdkit_from_system
from molforge.core.model.commands import CommandStack
from molforge.core.model.system import System


def _new():
    s = System("drawn")
    undo = CommandStack(s)
    ed = Editor(undo)
    return ed, DrawController(ed), undo


def smiles(ed) -> str:
    return Chem.MolToSmiles(Chem.RemoveHs(rdkit_from_system(ed.s)))


def heavy(ed, z, k=0):
    return ed.uid([i for i in range(ed.s.n_atoms) if ed.s.atoms["element"][i] == z][k])


def draw_ethanol():
    ed, dc, undo = _new()
    dc.press(Hit("empty", point=np.zeros(3)))
    dc.release(Hit("empty", point=np.zeros(3)))                  # a click on empty space: CH4
    c1 = heavy(ed, 6)
    dc.press(Hit("atom", c1))
    dc.release(Hit("empty", point=np.array([1.5, 0.3, 0.0])))   # drag from C1: ethane
    c2 = heavy(ed, 6, 1)
    dc.element = 8
    dc.press(Hit("atom", c2))
    dc.release(Hit("empty", point=np.array([2.4, 1.2, 0.0])))   # drag from C2 with O selected: ethanol
    return ed, dc, undo


def test_draw_ethanol_with_three_strokes():
    ed, dc, undo = draw_ethanol()
    assert smiles(ed) == "CCO" and ed.s.n_atoms == 9
    assert [c.label for c in undo._undo] == ["Add C", "Draw C", "Draw O"]       # hydrogens folded into each step
    b = ed.s.topology["bonds"]
    d = np.linalg.norm(ed.s.positions[b["atoms"][:, 0]] - ed.s.positions[b["atoms"][:, 1]], axis=1)
    assert d.min() > 0.9 and d.max() < 1.7                       # placed at bonding distance
    r = ed.clean_up()
    assert r["force_field"] == "MMFF94" and r["energy"] <= r["energy_start"] and smiles(ed) == "CCO"
    undo.undo()                                                  # the clean up
    undo.undo()                                                  # the O and its hydrogen
    assert smiles(ed) == "CC" and ed.s.n_atoms == 8


def test_clicks_change_bonds_and_elements():
    ed, dc, undo = draw_ethanol()
    c1, c2 = heavy(ed, 6), heavy(ed, 6, 1)
    b = ed.bond_between(c1, c2)
    dc.element = 6
    dc.press(Hit("bond", b))
    dc.release(Hit("bond", b))                                   # click on a bond: double
    assert smiles(ed) == "C=CO" and ed.s.n_atoms == 7            # hydrogens follow
    dc.press(Hit("bond", b))
    dc.release(Hit("bond", b))                                   # triple is impossible next to OH... RDKit says CH#C-OH
    assert smiles(ed) == "C#CO"
    dc.press(Hit("bond", b))
    dc.release(Hit("bond", b))                                   # back to single
    assert smiles(ed) == "CCO"
    o = heavy(ed, 8)
    dc.element = 7
    dc.press(Hit("atom", o))
    dc.release(Hit("atom", o))                                   # click on an atom: change its element
    assert smiles(ed) == "CCN" and ed.s.n_atoms == 10
    # drag from one atom onto another bonds them (a ring)
    ed2, dc2, _ = _new()
    dc2.press(Hit("empty", point=np.zeros(3)))
    dc2.release(Hit("empty", point=np.array([1.5, 0, 0])))        # drag on empty space: two atoms, bonded
    a, bb = heavy(ed2, 6), heavy(ed2, 6, 1)
    dc2.press(Hit("atom", bb))
    dc2.release(Hit("empty", point=np.array([0.75, 1.3, 0])))
    c = heavy(ed2, 6, 2)
    dc2.press(Hit("atom", c))
    dc2.release(Hit("atom", a))
    assert smiles(ed2) == "C1CC1"


def test_delete_and_hydrogens():
    ed, dc, undo = draw_ethanol()
    o = heavy(ed, 8)
    dc.delete(Hit("atom", o))
    assert smiles(ed) == "CC" and ed.s.n_atoms == 8              # the O, its H, and C2 gets its H back
    c1, c2 = heavy(ed, 6), heavy(ed, 6, 1)
    dc.delete(Hit("bond", ed.bond_between(c1, c2)))
    assert smiles(ed) == "C.C" and ed.s.n_atoms == 10
    ed.set_formal_charge(c1, 1)
    ed.set_element(c1, 7)
    ed.adjust_hydrogens()
    assert smiles(ed) == "C.[NH4+]"


def test_stable_ids_survive_edits():
    ed, dc, undo = draw_ethanol()
    c1, c2, o = heavy(ed, 6), heavy(ed, 6, 1), heavy(ed, 8)
    ed.insert_fragment("Methyl", at_uid=c1)
    ed.delete_atoms([o])
    assert ed.s.atoms["element"][ed.idx(c1)] == 6 and ed.s.atoms["element"][ed.idx(c2)] == 6
    with pytest.raises(KeyError):
        ed.idx(o)
    assert len(set(ed.s.atoms["uid"])) == ed.s.n_atoms and max(ed.s.atoms["uid"]) >= o   # never reused


def test_fragments_attach_in_place_of_a_hydrogen():
    ed, dc, undo = draw_ethanol()
    c1 = heavy(ed, 6)
    n0 = ed.s.n_atoms
    ed.insert_fragment("Benzene (phenyl)", at_uid=c1)
    assert smiles(ed) == "OCCc1ccccc1" and ed.s.n_atoms == n0 - 1 + 11
    ed.insert_fragment("DGEBA (epoxy)", position=[30.0, 0, 0])   # a monomer placed on its own
    assert smiles(ed).count(".") == 1 and "C2CO2" in smiles(ed).replace("C1CO1", "C2CO2")
    nb = ed.s.neighbors()
    no_h = next(i for i in range(ed.s.n_atoms) if ed.s.atoms["element"][i] == 6
                and not any(ed.s.atoms["element"][j] == 1 for j in nb[i]))     # phenyl's ipso carbon
    with pytest.raises(EditError):
        ed.insert_fragment("Methyl", at_uid=ed.uid(no_h))          # nothing to replace
    # every library fragment can be attached to methane and placed on empty space
    for group in FRAGMENTS.values():
        for name in group:
            e2, d2, _ = _new()
            e2.add_atom(6, [0, 0, 0])
            e2.adjust_hydrogens()
            e2.insert_fragment(name, at_uid=e2.uid(0))
            Chem.SanitizeMol(rdkit_from_system(e2.s))
            e2.insert_fragment(name, position=[20.0, 0, 0])
            Chem.SanitizeMol(rdkit_from_system(e2.s))


def test_clean_up_falls_back_to_uff():
    ed, dc, undo = _new()
    dc.element = 5                                               # boron: no MMFF94 parameters
    dc.press(Hit("empty", point=np.zeros(3)))
    dc.release(Hit("empty", point=np.zeros(3)))
    assert smiles(ed) == "B"
    assert ed.clean_up()["force_field"] == "UFF"
