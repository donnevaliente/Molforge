"""The force-field plugins in the GUI (ADR-0022): the Force Field page offers every plugin with its own charges and
opt-ins, installs data after showing its terms, types through the plugin; Build opens typed .car/.mdf files and
INTERFACE FF models, builds interfaces and uses a periodic structure as its box; the Potential Manager imports
potentials; a potential types a crystal or a packed box, runs the standard protocol, and runs locally through ASE."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("PySide6")
pytestmark = pytest.mark.gui


@pytest.fixture
def window(qtbot, tmp_path, monkeypatch):
    monkeypatch.setenv("MOLFORGE_POTENTIAL_DIR", str(tmp_path / "potentials"))
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    return w


def _idle(window, qtbot, timeout=300000):
    qtbot.waitUntil(lambda: not window.tasks.running, timeout=timeout)


def _crystal(el, a, n):
    from molforge.core.model.system import Cell, System
    basis = np.array([[0, 0, 0], [.5, .5, 0], [.5, 0, .5], [0, .5, .5]])
    pos = np.array([(b + [i, j, k]) * a for i in range(n) for j in range(n) for k in range(n) for b in basis])
    s = System(f"{el}_fcc")
    s.add_atoms([el] * len(pos), pos)
    s.cell = Cell.orthorhombic(n * a, n * a, n * a)
    return s


def _menu_texts(window) -> set[str]:
    return {a.text() for a in window.actions_registry}


def test_every_plugin_is_offered_with_its_own_charges_and_opt_ins(window):
    ff = window.views[1]
    ids = [ff.version.itemData(i) for i in range(ff.version.count())]
    assert ids == ["gaff2", "gaff", "oplsaa", "oplsaa_lpg", "pcff", "pcff_iff", "compass_published", "potential"]
    ff.select("pcff")
    assert [ff.charge.itemData(i) for i in range(ff.charge.count())] == ["increments"]
    assert ff.allow.text() == "Set missing cross terms to zero (labelled)" and not ff.allow_eq.isVisibleTo(ff)
    assert not ff.qm_row.isVisibleTo(ff) and ff.allow.isVisibleTo(ff)
    ff.select("oplsaa")
    assert [ff.charge.itemData(i) for i in range(ff.charge.count())] == ["opls"] and ff.non_native.isVisibleTo(ff)
    ff.non_native.setChecked(True)
    assert "resp" in [ff.charge.itemData(i) for i in range(ff.charge.count())] and ff.qm_row.isVisibleTo(ff)
    ff.select("potential")
    assert ff._potential_row.isVisibleTo(ff) and not ff.allow.isVisibleTo(ff)
    ff.select("gaff2")
    assert ff.allow_eq.isVisibleTo(ff) and ff.charge.currentData() == "resp" and not ff._potential_row.isVisibleTo(ff)
    texts = _menu_texts(window)
    for t in ("Import Typed Structure (.car/.mdf)…", "INTERFACE FF Model…", "Build Interface…", "Use Structure as Box",
              "Potential Manager…", "Install Force Field Data…", "Run with ML Potential Here (ASE)…"):
        assert t in texts, t


@pytest.mark.pcff
def test_pcff_types_a_molecule_through_its_plugin(window, qtbot):
    from molforge.core.build.rdkit_bridge import from_smiles
    ff = window.views[1]
    window.state.set_molecule(from_smiles("CCO", "ethanol"))
    ff.select("pcff")
    ff.primary()
    _idle(window, qtbot)
    res = window.state.typing
    assert res is not None and res.ok and window.state.molecule.meta["forcefield"]["plugin"] == "pcff"
    assert "pcff.frc" in ff.issue_count.text() and "bond increments" in window.state.molecule.meta["charges"]["method"]
    ff.refresh()
    assert ff.plugin_id() == "pcff"


@pytest.mark.iff
@pytest.mark.packmol
def test_iff_models_typed_imports_interfaces_and_a_structure_as_box(window, qtbot, tmp_path):
    from molforge.core.ff import plugins
    build, ff = window.views[0], window.views[1]
    res = build.open_iff_model("SILICA/silica_Q3_4_7OH_0pct_ion")
    s = window.state.molecule
    assert res.ok and s.n_atoms == 2184 and window.state.typing is res and s.meta["typed_from"] == "car"
    ff.refresh()
    assert ff.plugin_id() == "pcff_iff" and "zero by INTERFACE FF" in ff.issue_count.text()
    build.build_interface({"smiles": "O", "name": "water", "count": 200, "density": 1.0, "thickness": None,
                           "gap": 2.5, "allow_cleave": False})
    _idle(window, qtbot)
    box = window.state.box
    assert box is not None and box.n_atoms == 2184 + 600 and box.meta["interface"]["gap_A"] == 2.5
    assert "Interface: 200 × water" in build.pack_status.text()
    car = plugins.get("pcff_iff").folder() / "MODEL_DATABASE" / "SILICA" / "a_quartz_unit_cell.car"
    r = build.import_typed(str(car), "pcff_iff")
    assert r.ok and window.state.molecule.n_atoms == 9 and window.state.molecule.cell is not None
    assert build.use_as_box() is not None and window.state.box.n_atoms == 9
    q = build.open_iff_model("SILICA/a_quartz_unit_cell", reps=(2, 2, 1))
    assert q.ok and window.state.molecule.n_atoms == 36 and window.state.molecule.name.endswith("_2x2x1")


@pytest.mark.packmol
@pytest.mark.pcff                            # switching the box to PCFF needs its data (bootstrap_tools.py pcff)
def test_the_pack_dialog_uses_the_mixing_guard(window):
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.gui.views.pack_dialog import PackBoxDialog
    a, b = from_smiles("CCO", "ethanol"), from_smiles("CO", "methanol")
    a.meta["forcefield"] = {"plugin": "pcff", "name": "PCFF"}
    a.meta["charges"] = {"method": "PCFF bond increments"}
    from molforge.core.model.system import TypeRow, TypeTable
    a.types["atom"] = TypeTable([TypeRow("c2", (0.0, 0.0), "lj", 12.0)])
    d = PackBoxDialog(window.state, [(a, 10), (b, 10)], {"ff_version": "gaff2"}, [], window)
    assert d.problems() and "no documented combination" in d.problems()[0]
    d._set_combo(d.ff_version, "pcff")
    assert not d.problems() and [d.charge.itemData(i) for i in range(d.charge.count())] == ["increments"]


@pytest.mark.lammps
def test_a_potential_types_a_crystal_runs_the_protocol_and_locally(window, qtbot, tmp_path):
    from molforge.core import tools
    build, ff, prot = window.views[0], window.views[1], window.views[2]
    assert window.open_path(tmp_path / "proj", create=True)
    from molforge.gui.views.potentials import PotentialManagerDialog
    dlg = PotentialManagerDialog(window.tasks, window)
    example = Path(tools.lammps().require()).parent.parent / "Potentials" / "Cu_mishin1.eam.alloy"
    if not example.exists():                 # the Windows installer's examples; conda-forge's LAMMPS has none
        pytest.skip("this LAMMPS installation has no Potentials folder of examples")
    pot = dlg.import_files([str(example)])
    assert pot is not None and dlg.table.rowCount() == 1 and "Cu_mishin1" in dlg.status.text()
    ff._fill_potentials(pot.sha256)
    ff.select("potential")
    window.state.set_molecule(_crystal("Cu", 3.615, 3))
    ff.primary()
    _idle(window, qtbot)
    assert window.state.typing.ok and window.state.molecule.meta["forcefield"]["potential"] == pot.sha256
    ff.refresh()
    assert "Cu_mishin1 for every element" in ff.issue_count.text()
    assert build.use_as_box() is not None
    prot.create_protocol()
    files = window.state.files
    assert files.params.name == "Cu_fcc.potential.in" and (files.params.parent / "Cu_mishin1.eam.alloy").is_file()
    text = files.protocol.read_text(encoding="utf-8")
    assert "units           metal" in text and "$(v_s2_timestep*0.001)" in text
    from molforge.core.workflow import job_inputs
    assert "Cu_mishin1.eam.alloy" in job_inputs(files)
    if tools.mace().ok:                                   # EAM through ASE on the CPU
        ff.run_potential_here({"task": "single", "device": "cpu", "dtype": None, "params": {}})
        _idle(window, qtbot)
        assert "single: E = " in ff.issue_count.text() and "eV/atom" in ff.issue_count.text()
        assert list((tmp_path / "proj" / "runs").glob("ase-*-single/run.json"))


@pytest.mark.lammps
def test_the_manager_asks_what_a_format_does_not_record(window, tmp_path, monkeypatch):
    """n2p2's units, an ML-IAP model's type and a table section's element pair are asked for, once each."""
    from PySide6.QtWidgets import QInputDialog

    from molforge.core import tools
    from molforge.gui.views.potentials import PotentialManagerDialog
    root = Path(tools.lammps().require()).parent.parent
    P, E = root / "Potentials", root / "Examples"
    if not (P / "Nb.uf3").is_file():
        pytest.skip("this LAMMPS install has no Potentials/Examples folders")
    asked = []

    def item(parent, title, text, items, current=0, editable=False):
        asked.append(title)
        return ("Bohr and Hartree" if title == "HDNNP Units" else "linear"), True

    def text(parent, title, label):
        asked.append(title)
        return "Ar-Ar=LJ", True
    monkeypatch.setattr(QInputDialog, "getItem", staticmethod(item))
    monkeypatch.setattr(QInputDialog, "getText", staticmethod(text))
    dlg = PotentialManagerDialog(window.tasks, window)
    hd = dlg.import_files([str(p) for p in sorted((E / "PACKAGES" / "hdnnp" / "hdnnp-data").iterdir())])
    assert hd is not None and hd.extra["cflength"] == pytest.approx(1.8897261328) and asked == ["HDNNP Units"]
    m = dlg.import_files([str(P / "Ta06A.mliap.model"), str(P / "Ta06A.mliap.descriptor")])
    assert m is not None and m.extra["model"] == "linear" and asked[-1] == "ML-IAP Model"
    odd = tmp_path / "odd.table"
    odd.write_text("LJ\nN 2 R 1.0 2.0\n\n1 1.0 0.5 1.0\n2 2.0 0.0 0.0\n", encoding="utf-8")
    t = dlg.import_files([str(odd)])
    assert t is not None and t.extra["pairs"] == {"Ar-Ar": "LJ"} and asked[-1] == "Table Sections"
    assert dlg.import_files([str(P / "Nb.uf3")]).kind == "uf3" and len(asked) == 3 and dlg.table.rowCount() == 4
