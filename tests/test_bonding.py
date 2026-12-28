"""ADR-0050 step A4: bonds perceived from distances (Open Babel's rule, Cordero 2008 radii) and molecules by formula
over time. The gate on real runs (perceived bonds equal a GAFF2 topology in every frame) is recorded in ADR-0050."""
from __future__ import annotations

import numpy as np
import pytest

from molforge.core.analysis.pipeline import BondsFromDistances, Cell, Frame, Pipeline, Species, XYZSource
from molforge.core.analysis.pipeline.frame import Bonds
from molforge.core.analysis.pipeline.modifiers.bonding import PERCEIVED, formula, molecules, perceive

WATER = np.array([[0.0, 0.0, 0.0], [0.9572, 0.0, 0.0], [-0.2400, 0.9266, 0.0]])


def _frame(pos, el, box=None, bonds=None):
    cell = Cell(np.diag([box] * 3), np.zeros(3)) if box else None
    return Frame({"position": np.array(pos, float), "element": np.array(el, dtype=object)}, bonds, cell)


def test_water_bonds_are_o_h_only_and_the_rule_is_open_babel_s():
    b = perceive(_frame(WATER, ["O", "H", "H"]))
    assert b.pairs.tolist() == [[0, 1], [0, 2]] and b.source == PERCEIVED and "0.45" in b.note
    # H–H 1.51 Å is above 0.31 + 0.31 + 0.45 = 1.07 Å; an O–H stretched to 1.40 Å still counts (0.66 + 0.31 + 0.45)
    far = WATER.copy()
    far[1, 0] = 1.40
    assert perceive(_frame(far, ["O", "H", "H"])).pairs.tolist() == [[0, 1], [0, 2]]
    far[1, 0] = 1.45
    assert perceive(_frame(far, ["O", "H", "H"])).pairs.tolist() == [[0, 2]]
    close = np.array([[0.0, 0, 0], [0.35, 0, 0]])                        # below 0.4 Å: not a bond
    assert len(perceive(_frame(close, ["H", "H"]))) == 0


def test_a_bond_across_the_periodic_boundary_is_found_with_its_vector():
    pos = np.array([[0.2, 5.0, 5.0], [9.3, 5.0, 5.0]])                    # 0.9 Å apart through x = 0
    b = perceive(_frame(pos, ["O", "H"], box=10.0))
    assert b.pairs.tolist() == [[0, 1]] and np.allclose(b.vectors[0], [-0.9, 0, 0])
    assert len(perceive(_frame(pos, ["O", "H"]))) == 0                     # without a cell they are 9.1 Å apart


def test_the_modifier_compares_with_the_topology_it_replaces():
    topo = Bonds(np.array([[0, 1], [1, 2]]), np.array([1, 1], np.int32), "data file")
    fr = BondsFromDistances().evaluate(_frame(WATER, ["O", "H", "H"], box=20.0, bonds=topo), None)
    assert fr.bonds.source == PERCEIVED and fr.attributes["bonds perceived"] == 2
    assert (fr.attributes["bonds matching"], fr.attributes["bonds extra"], fr.attributes["bonds missing"]) == (1, 1, 1)
    with pytest.raises(ValueError, match="element"):
        BondsFromDistances().evaluate(Frame({"position": WATER}), None)


def test_formulas_are_in_hill_order():
    assert formula(["H", "C", "O", "H", "H", "H"]) == "CH4O"
    assert formula(["O", "H", "H"]) == "H2O" and formula(["Cl", "Na"]) == "ClNa"


def test_species_counts_molecules_and_the_changes_between_frames(tmp_path):
    from ase import Atoms
    from ase.io import write
    w2 = np.vstack([WATER, WATER + [5.0, 0, 0]])
    a = Atoms("OH2OH2", positions=w2 + 2.0, cell=[12, 12, 12], pbc=True)
    moved = w2.copy()
    moved[2] = moved[0] + [-0.30, -0.93, 0.0]                              # H3O+ near the first O...
    moved[5] = moved[0] + [0.0, 0.0, 0.97]                                 # ...takes an H from the second water
    b = Atoms("OH2OH2", positions=moved + 2.0, cell=[12, 12, 12], pbc=True)
    write(tmp_path / "t.extxyz", [a, b])
    assert molecules(BondsFromDistances().evaluate(XYZSource(tmp_path / "t.extxyz").frame(1), None)) == \
        {"H3O": 1, "HO": 1}
    p = Pipeline(XYZSource(tmp_path / "t.extxyz"), [BondsFromDistances(), Species()])
    t = p.results(1)
    sp = t["species"]
    assert sp.columns["H2O"].tolist() == [2, 0] and sp.columns["molecules"].tolist() == [2, 2]
    ch = t["changes"]
    assert ch.columns["formed"].tolist() == [0, 2] and ch.columns["lost"].tolist() == [0, 2]
    assert sp.meta["bonds"] == PERCEIVED
    with pytest.raises(Exception, match="no bonds"):
        Pipeline(XYZSource(tmp_path / "t.extxyz"), [Species()]).results(0)
