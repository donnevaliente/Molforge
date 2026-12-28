"""The narrow-box warning (2026-12-17): a bonded periodic box narrower than twice the cutoff loses interactions."""

from pathlib import Path

import numpy as np

from molforge.core.build import crystal as cx
from molforge.core.ff import nonbonded as nb
from molforge.core.model.system import Cell, System

FIX = Path(__file__).parent / "fixtures" / "crystals"


def _dimer(cell):
    s = System("hh")
    s.add_atoms(np.array([1, 1]), np.array([[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]]))
    s.add_bonds([(0, 1)])
    s.cell = Cell(np.diag(cell))
    return s


def test_narrow_bonded_box_warns_with_the_supercell():
    w = nb.narrow_cell(_dimer([5.0, 30.0, 8.0]), 10.0)
    assert w and "a 5.00 Å" in w and "c 8.00 Å" in w and "4 × 1 × 3" in w
    assert any("narrower than twice" in x for x in nb.choose(_dimer([5.0, 30.0, 8.0])).warnings)


def test_wide_or_unbonded_box_does_not_warn():
    assert nb.narrow_cell(_dimer([20.0, 20.0, 20.0]), 10.0) is None
    s = System("ar")
    s.add_atoms(np.array([18]), np.zeros((1, 3)))
    s.cell = Cell(np.eye(3) * 5.0)
    assert nb.narrow_cell(s, 10.0) is None


def test_crystal_note_names_the_supercell():
    urea = cx.read_crystal(FIX / "urea_cod9017316.cif")
    assert "4 × 4 × 5" in urea.narrow_note()                    # 20 Å over 5.584, 5.584, 4.689 Å
    assert cx.supercell(urea, [4, 4, 5]).narrow_note() is None
    assert cx.read_crystal(FIX / "nacl.cif").narrow_note() is None   # no bonded molecules
