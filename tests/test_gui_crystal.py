"""Build › Crystal… and Build › Cleave Surface… (ADR-0035 §5): the dialogs' choices, a molecular crystal typed per
species and placed, a framework read untyped, and a cleaved slab of each route."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("PySide6")
pytestmark = pytest.mark.gui

FIX = Path(__file__).parent / "fixtures" / "crystals"


@pytest.fixture
def window(qtbot):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    return w


def _idle(window, qtbot, timeout=300000):
    qtbot.waitUntil(lambda: not window.tasks.running, timeout=timeout)


def test_crystal_dialog_reports_and_offers_orthogonal_cells(qtbot):
    from molforge.gui.views.crystal import CrystalDialog
    d = CrystalDialog(None, str(FIX / "graphite.cif"))
    qtbot.addWidget(d)
    assert "P6_3/mmc (194)" in d.report.text() and "layered" in d.report.text() and d.ok.isEnabled()
    assert not d.arrangement.isEnabled()
    d.ortho.setChecked(True)
    assert d.cands.count() >= 1 and "strain 0.00 %" in d.cands.item(0).text()
    d.reps[2].setValue(2)
    cr = d.crystal()
    assert np.allclose(cr.cell, np.diag(np.diag(cr.cell))) and cr.n_atoms == 16
    assert d.values()["repeats"] == [1, 1, 2] and d.values()["orthogonal"]


def test_cleave_dialog_lists_terminations(qtbot):
    from molforge.core.build import crystal as cx
    from molforge.gui.views.crystal import CleaveDialog
    d = CleaveDialog(cx.read_crystal(FIX / "nacl.cif"))
    qtbot.addWidget(d)
    for sp, n in zip(d.hkl, (1, 1, 1)):
        sp.setValue(n)
    assert not d.ok.isEnabled()
    d.find_terminations()
    assert d.table.rowCount() == 1 and "polar" in d.table.item(0, 3).text() and d.ok.isEnabled()
    assert "No termination of these indices is symmetric" not in d.preview.text()    # pymatgen can try; it is refused
    d.hkl[0].setValue(0)                                                             # indices changed: stale
    assert d.table.rowCount() == 0 and not d.ok.isEnabled()


@pytest.mark.amber
def test_molecular_crystal_typed_per_species_and_cleaved(window, qtbot):
    window.views[1].charge.setCurrentIndex(window.views[1].charge.findData("gasteiger"))
    window.views[1].allow.setChecked(True)
    B = window.views[0]
    B.open_crystal(str(FIX / "urea_cod9017316.cif"), values={"repeats": (2, 2, 2)})
    _idle(window, qtbot)
    s = window.state.molecule
    assert s.n_atoms == 128 and s.cell is not None and "gaff_type" in s.atoms
    assert s.meta["crystal"]["species"] == [["urea_cod9017316_2x2x2", 16]]
    assert B.use_as_box() is not None and window.state.box.n_atoms == 128
    B.cleave_surface(values={"hkl": (0, 0, 1), "layers": 2, "vacuum": 25.0, "repeats": (1, 1), "termination": 0})
    _idle(window, qtbot)
    slab = window.state.molecule
    assert slab.meta["slab"]["route"] == "molecular" and "gaff_type" in slab.atoms
    assert slab.cell.matrix[2, 2] == pytest.approx(slab.positions[:, 2].max() + 25.0)


def test_framework_comes_in_untyped(window, qtbot):
    B = window.views[0]
    B.open_crystal(str(FIX / "quartz_alpha.cif"), values={"repeats": (2, 2, 2)})
    s = window.state.molecule
    assert s.n_atoms == 72 and "gaff_type" not in s.atoms and "force field that covers it" in B.opt_status.text()
    B.cleave_surface(values={"hkl": (0, 0, 1), "layers": 2, "termination": 0})
    assert window.state.molecule.meta["slab"]["route"] == "pymatgen"


def test_stack_layers_dialog_matches_and_stacks(window, qtbot):
    from molforge.core.build import cleave as cv
    from molforge.core.build import crystal as cx
    from molforge.gui.views.crystal import StackDialog
    g, _ = cv.cleave(cx.read_crystal(FIX / "graphite.cif"), (0, 0, 1), layers=2)
    n, _ = cv.cleave(cx.read_crystal(FIX / "nacl.cif"), (1, 0, 0), layers=2)
    d = StackDialog([g, n])
    qtbot.addWidget(d)
    assert d.list.count() == 2 and not d.ok.isEnabled()
    d.strain.setValue(3.0)
    d.cells.setValue(16)
    assert d.find_matches() and d.ok.isEnabled() and "nm²" in d.table.item(0).text()
    d.list.setCurrentRow(1)
    d._move(-1)                                                   # order changed: matches are stale
    assert d.table.count() == 0 and not d.ok.isEnabled() and d.slabs()[0] is n
    B = window.views[0]
    B.stack_layers(slabs=[g, n], values={"gap": 3.4, "max_strain": 0.03, "max_cells": 16, "match": 0})
    s = window.state.molecule
    assert s.meta["slab"]["route"] == "layers" and len(s.meta["layers"]["slabs"]) == 2
    assert s.cell.matrix[2, 2] == pytest.approx(s.positions[:, 2].max() + 30.0, abs=0.01)
