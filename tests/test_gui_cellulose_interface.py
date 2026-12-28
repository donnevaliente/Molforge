"""Build Interface… with cellulose Iβ as the surface (ADR-0032; user 2026-12-03): the dialog's choice, the prepared
files it lists, the refusal of a file without a passing lattice check, and a box built against a cellulose stand-in
(the four-residue ring of test_cellulose.py, standing in for a slab cut from the user's crystal)."""
from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("PySide6")
pytestmark = pytest.mark.gui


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


def test_the_dialog_offers_cellulose_with_or_without_an_open_slab(qtbot, tmp_path):
    from molforge.gui.views.interface import InterfaceDialog
    f = tmp_path / "cellulose_Ib.json"
    d = InterfaceDialog(None, "", prepared=[f])
    qtbot.addWidget(d)
    assert not d.use_open.isEnabled() and d.use_cellulose.isChecked() and not d.cel_face.isHidden()
    assert "typed with GAFF2" in d.intro.text() and not d.cleave.isEnabled()
    d.cel_face.setCurrentIndex(2)
    d.cel_layers.setValue(8)
    v = d.values()
    assert v["surface"] == "cellulose" and v["cellulose"] == {"model": str(f), "face": "100", "reps": [4, 3, 8],
                                                       "charge_set": "default"}
    assert v["allow_cleave"] is False
    from molforge.core.model.system import Cell, System
    slab = System("slab")
    slab.add_atoms(["Si"], [[0.0, 0.0, 0.0]])
    slab.cell = Cell.orthorhombic(10, 10, 30)
    d2 = InterfaceDialog(slab, "AMBER-IFF (silica)")
    qtbot.addWidget(d2)
    assert d2.use_open.isChecked() and d2.cel_face.isHidden() and "AMBER-IFF" in d2.intro.text()
    assert d2.values()["surface"] == "open" and "cellulose" not in d2.values()


def test_the_charges_list_offers_the_files_own_and_its_labelled_sets(qtbot, tmp_path):
    import json

    from molforge.gui.views.interface import InterfaceDialog
    f = tmp_path / "cellulose_Ib.json"
    f.write_text(json.dumps({"charge_sets": {"periodic_pbe": {"label": "PBE crystal", "residue": {}}}}),
                 encoding="utf-8")
    d = InterfaceDialog(None, "", prepared=[f])
    qtbot.addWidget(d)
    assert [d.cel_charges.itemData(i) for i in range(d.cel_charges.count())] == ["default", "periodic_pbe"]
    assert d.values()["cellulose"]["charge_set"] == "default"
    d.cel_charges.setCurrentIndex(1)
    assert d.values()["cellulose"]["charge_set"] == "periodic_pbe"
    assert "PBE crystal" in d.cel_charges.currentText()


def test_prepared_files_are_listed_from_the_project(tmp_path):
    from molforge.core.project import Project
    from molforge.gui.views.interface import prepared_cellulose
    proj = Project.create(tmp_path / "p", "p")
    assert prepared_cellulose(proj) == [] and prepared_cellulose(None) == []
    d = proj.path("system", "surfaces")
    d.mkdir(parents=True, exist_ok=True)
    (d / "b.json").write_text("{}", encoding="utf-8")
    (d / "a.json").write_text("{}", encoding="utf-8")
    assert [p.name for p in prepared_cellulose(proj)] == ["a.json", "b.json"]


@pytest.mark.amber
@pytest.mark.packmol
@pytest.mark.orca                               # the water's RESP charges
def test_build_interface_refuses_an_unchecked_cellulose_and_builds_against_a_checked_one(window, qtbot, tmp_path,
                                                                                         monkeypatch):
    import importlib.util
    from pathlib import Path
    spec = importlib.util.spec_from_file_location("_cellulose_tests", Path(__file__).with_name("test_cellulose.py"))
    helpers = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helpers)
    chain_order, oligomer = helpers.chain_order, helpers.oligomer

    from molforge.core.build import cellulose as cel
    from molforge.core.ff import plugins
    o = oligomer(4)
    res = cel.name_residues(o)
    order = chain_order(res)
    table, _ = cel.parametrize_oligomer(o, [res.of(k) for k in order], "gasteiger", workdir=tmp_path / "olig")
    cif = tmp_path / "x.cif"
    cif.write_text("data_x\n", encoding="utf-8")
    prepared = cel.save_prepared(tmp_path / "cel.json", cif, "A", table)
    build = window.views[0]
    values = {"smiles": "O", "name": "water", "count": 40, "density": 1.0, "thickness": None, "gap": 2.5,
              "allow_cleave": False, "surface": "cellulose",
              "cellulose": {"model": str(prepared), "face": "110", "reps": [4, 3, 6]}}
    build.build_interface(values)
    _idle(window, qtbot)
    assert "no passing lattice check" in build.pack_status.text() and window.state.box is None

    def stand_in(self, model, reps=(4, 3, 6), face=None, check=True, charge_set=None):
        """The ring of four residues, typed from the table, labelled as the plugin labels a slab."""
        from molforge.core.model.system import Cell
        s = o.copy()
        uid = s.atoms["uid"]
        link = (uid[res.atoms[order[-1]]["C1"]], uid[res.atoms[order[0]]["O4"]])
        s.delete_atoms(sorted(i for a in res.atoms for nm, i in a.items() if nm in cel.CAPS))
        s.add_bonds([(s.index_of_uid(link[0]), s.index_of_uid(link[1]))])
        s.atoms["position"] = s.positions - s.positions.min(axis=0) + [1.0, 1.0, 1.0]
        s.cell = Cell.orthorhombic(30.0, 30.0, 40.0)
        r = cel.parametrize_crystal(s, table, workdir=tmp_path / "ring")
        cel.surface_labels(s)
        s.name = f"cellulose_Ib_{face}"
        s.meta["forcefield"] = {**s.meta["forcefield"], "plugin": "gaff2_cellulose", "name": self.name}
        s.meta["cellulose"] = {"face": face, "reps": list(reps), "lattice_check": {"passed": True},
                               "label": f"cellulose Iβ ({face}), dry crystal, infinite chains"}
        r.system = s
        return r
    monkeypatch.setattr(type(plugins.get("gaff2_cellulose")), "load_model", stand_in)
    build.build_interface(values)
    _idle(window, qtbot)
    box = window.state.box
    assert box is not None, build.pack_status.text()
    assert box.n_atoms == 84 + 40 * 3 and "against cellulose Iβ (110)" in build.pack_status.text()
    assert box.meta["cellulose"]["face"] == "110" and "cellulose Iβ" in box.meta["interface"]["slab_source"]
    gt = np.asarray(box.atoms["gaff_type"]).astype(str)
    assert all(x.endswith("_cel") for x in gt[:84]) and not any(x.endswith("_cel") for x in gt[84:])
