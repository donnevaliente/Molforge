import numpy as np
import pytest

from molforge.core.model import Cell, CommandStack, System


def test_ethanol_topology(ethanol):
    ethanol.perceive_topology()
    t = ethanol.topology
    assert ethanol.n_atoms == 9 and len(t["bonds"]["atoms"]) == 8
    assert len(t["angles"]["atoms"]) == 13 and len(t["dihedrals"]["atoms"]) == 12
    assert (ethanol.molecule_ids() == 1).all()


def test_uids_are_stable_and_never_reused():
    s = System()
    s.add_atoms(["C", "C", "O"], np.zeros((3, 3)))
    uid_o = s.atoms["uid"][2]
    s.add_bonds([(0, 1), (1, 2)])
    s.delete_atoms([0])
    assert s.n_atoms == 2 and s.index_of_uid(uid_o) == 1
    assert s.topology["bonds"]["atoms"].tolist() == [[0, 1]]
    s.add_atoms(["H"], np.zeros((1, 3)))
    assert s.atoms["uid"][-1] == 4  # uid 1 (deleted) is not reused


def test_columns_extend_with_blanks():
    s = System()
    s.add_atoms(["C"], [[0, 0, 0]], charge=[0.5])
    s.add_atoms(["O"], [[1, 0, 0]])
    assert s.atoms["charge"].tolist() == [0.5, 0.0]


def test_minimum_image_triclinic():
    c = Cell.from_lammps(0, 10, 0, 10, 0, 10, xy=2.0)
    d = c.minimum_image(np.array([[9.0, 0, 0]]))
    assert np.allclose(d, [[-1.0, 0, 0]])


def test_undo_redo_and_merge(ethanol):
    st = CommandStack(ethanol)
    p0 = ethanol.positions.copy()
    for k in range(5):  # one interactive drag = one undo step
        with st.edit("Move atom", merge_key="drag-1"):
            ethanol.atoms["position"][0] += 0.1
    st.end_merge()
    with st.edit("Delete atom"):
        ethanol.delete_atoms([8])
    assert ethanol.n_atoms == 8
    assert st.undo() == "Delete atom" and ethanol.n_atoms == 9
    assert st.undo() == "Move atom" and np.allclose(ethanol.positions, p0)
    assert st.redo() == "Move atom" and np.allclose(ethanol.positions[0], p0[0] + 0.5)


def test_failed_edit_rolls_back(ethanol):
    st = CommandStack(ethanol)
    with pytest.raises(RuntimeError):
        with st.edit("bad"):
            ethanol.delete_atoms([0])
            raise RuntimeError
    assert ethanol.n_atoms == 9 and not st.can_undo()
