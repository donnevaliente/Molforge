"""The Copolymer dialog and its task on the Build page (ADR-0041)."""
import json

import pytest

pytest.importorskip("PySide6")
pytestmark = pytest.mark.gui

S = "[*:1]CC([*:2])c1ccccc1"
B = "[*:1]CC([*:2])C(=O)OCCCC"


@pytest.fixture
def window(qtbot):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    return w


def test_dialog_reads_each_architecture(qtbot):
    from molforge.gui.views.network import CopolymerDialog
    d = CopolymerDialog()
    qtbot.addWidget(d)
    d.monomers.setPlainText(f"S={S}\nB={B}")
    d.arch.setCurrentIndex(d.arch.findData("block"))
    d.fields["blocks"].setText("S:4,B:6")
    d.fields["random"].setText("S=0.9,B=0.1")             # another page's field: ignored
    d._accept()
    assert d.result() == d.DialogCode.Accepted
    assert d.spec.backbone.architecture == "block" and d.spec.backbone.blocks == [("S", 4), ("B", 6)]
    d2 = CopolymerDialog()
    qtbot.addWidget(d2)
    d2.monomers.setPlainText(f"S={S}\nB={B}")
    d2.arch.setCurrentIndex(d2.arch.findData("terminal"))
    d2.fields["terminal"].setText("S,B=0.52;B,S=0.46")
    d2.fields["feed"].setText("S=0.5,B=0.5")
    d2._accept()                                          # no source for the ratios: refused, shown in the dialog
    assert d2.result() != d2.DialogCode.Accepted and "source" in d2.msg.text()


def test_library_adds_named_monomers(qtbot):
    from molforge.gui.views.network import CopolymerDialog
    d = CopolymerDialog()
    qtbot.addWidget(d)
    d.library.setCurrentIndex(d.library.findText("Polystyrene"))
    d.library.setCurrentIndex(d.library.findText("Poly(n-butyl acrylate)"))
    assert d.monomer_dict() == {"A": S, "B": B}
    assert d.library.currentIndex() == 0


def test_copolymer_task_fills_molecule_and_box(window, qtbot, tmp_path):
    from molforge.core import tools
    from molforge.core.build import copolymer as cp
    if not tools.amberhome().ok:
        pytest.skip("AmberTools not available")
    assert window.open_path(tmp_path / "cp", create=True)
    spec = cp.spec_from_options({"S": S, "B": B}, random="S=0.5,B=0.5", units=5, chains=3, name="copolymer")
    build = window.views[0]
    build.start_copolymer({"spec": spec, "charges": "gasteiger", "check": False, "density": 0.5})
    qtbot.waitUntil(lambda: build.copolymer_status.property("status") == "error", timeout=300000)
    assert "Allow analog parameters" in build.copolymer_status.text()     # the acrylate ester needs an analog
    assert window.state.box is None
    build.start_copolymer({"spec": spec, "charges": "gasteiger", "check": False, "density": 0.5,
                           "allow_analogs": True})
    qtbot.waitUntil(lambda: window.state.box is not None
                    or build.copolymer_status.property("status") == "error", timeout=300000)
    assert build.copolymer_status.property("status") == "ok", build.copolymer_status.text()
    assert window.state.box_info["count"] == 3 and window.state.typing is not None
    d = json.loads((tmp_path / "cp" / "system" / "sequence.json").read_text())
    assert len(d["chains"]) == 3
    prot = window.views[2]
    prot.create_btn.click()                                   # Create Density Protocol, from the copolymer box
    qtbot.waitUntil(lambda: window.state.files is not None, timeout=120000)
    assert window.state.files.data.exists() and window.state.files.params.exists()


@pytest.mark.amber
def test_jobs_page_uses_a_finished_jobs_final_configuration(window, qtbot, tmp_path):
    import numpy as np
    from typer.testing import CliRunner

    from molforge.cli import app
    from molforge.core import session
    from molforge.core.io.lammps_data import write_data
    from molforge.core.model.system import Cell
    from molforge.core.project import Project
    r = CliRunner().invoke(app, ["copolymer", str(tmp_path / "p"), "--monomer", f"S={S}", "--monomer", f"B={B}",
                                 "--blocks", "S:2,B:2", "--chains", "2", "--charges", "gasteiger", "--allow-analogs",
                                 "--name", "sb"])
    assert r.exit_code == 0, r.output
    proj = Project.open(tmp_path / "p")
    st = session.load(proj)
    job = proj.stage_job("sb", {"data.sb": st.files.data, "sb.params": st.files.params,
                                "in.protocol": st.files.protocol})
    box = st.box
    box.cell = Cell(np.asarray(box.cell.matrix, float) * 0.8, np.asarray(box.cell.origin, float))
    box.atoms["position"] = box.positions * 0.8
    write_data(box, job.dir / "final.data", "full")
    job.update("completed")
    assert window.open_path(tmp_path / "p")
    jobs = window.views[3]
    jobs.refresh_table()
    row = next(i for i in range(jobs.table.rowCount()) if jobs.table.item(i, 0).text() == job.id)
    jobs.table.selectRow(row)
    assert jobs.adopt_btn.isEnabled()
    jobs.adopt_btn.click()
    assert "final configuration" in jobs.run_status.text()
    assert window.state.box.meta["adopted_from"]["job"] == job.id
    assert np.allclose(np.asarray(window.state.box.cell.matrix), np.asarray(box.cell.matrix), atol=1e-4)
