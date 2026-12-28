"""The code-independent parts of the periodic DFT hand-off (ADR-0045)."""
from __future__ import annotations

import math

import numpy as np
import pytest

from molforge.core.dft import common as dc
from molforge.core.model.system import Cell, System


def _silicon() -> System:
    from ase.build import bulk
    at = bulk("Si", "diamond", a=5.431, cubic=True)
    s = System("si")
    s.add_atoms(at.get_chemical_symbols(), at.positions)
    s.cell = Cell(np.asarray(at.cell, float))
    return s


def test_to_atoms_keeps_symbols_positions_cell_and_periodicity():
    s = _silicon()
    at = dc.to_atoms(s)
    assert at.get_chemical_symbols() == ["Si"] * 8
    assert np.allclose(at.positions, s.positions) and np.allclose(at.cell, s.cell.matrix) and all(at.pbc)


def test_kpoint_mesh_from_the_spacing_with_two_pi():
    # cubic Si, a = 5.431 Å: |b| = 2π/a = 1.157 Å⁻¹ -> ceil(1.157/0.25) = 5
    assert dc.kpoint_mesh(np.eye(3) * 5.431) == (5, 5, 5)
    assert dc.kpoint_mesh(np.eye(3) * 5.431, spacing=0.5) == (3, 3, 3)
    # graphite AB: a = 2.464 (hexagonal), c = 6.71 Å
    a, c = 2.464, 6.71
    hexa = np.array([[a, 0, 0], [-a / 2, a * math.sqrt(3) / 2, 0], [0, 0, c]])
    n = dc.kpoint_mesh(hexa)
    assert n[0] == n[1] and n[0] == math.ceil(4 * math.pi / (math.sqrt(3) * a) / 0.25) and n[2] == 4


def test_vacuum_and_long_edges_get_one_kpoint():
    slab = np.diag([12.0, 12.0, 40.0])
    assert dc.kpoint_mesh(slab, pbc=(True, True, False)) == (3, 3, 1)
    assert dc.kpoint_mesh(np.diag([25.0, 25.0, 25.0])) == (1, 1, 1)
    with pytest.raises(ValueError):
        dc.kpoint_mesh(np.eye(3) * 5, spacing=0)


def test_lattice_parameters_and_comparison():
    a, c = 2.464, 6.71
    hexa = np.array([[a, 0, 0], [-a / 2, a * math.sqrt(3) / 2, 0], [0, 0, c]])
    p = dc.lattice_parameters(hexa)
    assert p["a"] == pytest.approx(a) and p["b"] == pytest.approx(a) and p["c"] == pytest.approx(c)
    assert p["gamma"] == pytest.approx(120.0) and p["alpha"] == pytest.approx(90.0)
    assert p["volume"] == pytest.approx(a * a * math.sqrt(3) / 2 * c)
    d = dc.compare_lattices(hexa * 1.01, hexa)
    assert d["a"]["diff_pct"] == pytest.approx(1.0) and d["volume"]["diff_pct"] == pytest.approx(3.0301)
    assert d["gamma"]["diff_deg"] == pytest.approx(0.0, abs=1e-9)


def test_binding_energy_is_negative_when_bound():
    b = dc.Binding(complex_eV=-1000.5, slab_eV=-900.0, molecule_eV=-100.0)
    assert b.energy_eV == pytest.approx(-0.5) and b.energy_kcal == pytest.approx(-11.530274)


def test_training_frames_carry_ref_energy_and_forces(tmp_path):
    from ase.calculators.singlepoint import SinglePointCalculator
    from ase.io import read
    at = dc.to_atoms(_silicon())
    f = np.arange(24, dtype=float).reshape(8, 3) / 100
    at.calc = SinglePointCalculator(at, energy=-43.2, forces=f)
    assert dc.write_training_frames([at, at], tmp_path / "t.extxyz") == 2
    back = read(str(tmp_path / "t.extxyz"), index=":")
    assert len(back) == 2 and back[1].info["REF_energy"] == pytest.approx(-43.2)
    assert np.allclose(back[0].arrays["REF_forces"], f)
