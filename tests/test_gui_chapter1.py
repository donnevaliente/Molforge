"""Chapter 1 through the window (Phase 5.6, from the coverage report): build from SMILES, Optimize Geometry, Add
Hydrogens, assign the force field, Pack Box, Create Density Protocol, Run Locally on the Jobs page, and the result.
Until 2026-11-28 the command line and the Sandbox gate ran this path, but no test pressed these buttons."""
import re

import pytest

pytest.importorskip("PySide6")
pytestmark = [pytest.mark.gui, pytest.mark.amber, pytest.mark.packmol, pytest.mark.lammps]   # ~10 s: 20 molecules


@pytest.fixture
def window(qtbot):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    w.show()
    yield w
    w.terminals.close_all()


def _idle(window, qtbot, timeout):
    qtbot.waitUntil(lambda: not window.tasks.running, timeout=timeout)


def test_the_chapter_1_path_through_the_window(window, qtbot, tmp_path):
    from molforge.gui.views.pack_dialog import is_typed
    assert window.open_path(tmp_path / "ethanol_density", create=True)
    st = window.state
    build, ff, prot, jobs = window.views[0], window.views[1], window.views[2], window.views[3]

    # 1.3 the molecule
    window.set_module(0)
    build.smiles.setText("CCO")
    build.name.setText("ethanol")
    build.build()
    assert st.molecule is not None and st.molecule.n_atoms == 9 and "Built 9 atoms" in build.opt_status.text()
    build.add_hydrogens()
    assert "already match" in build.opt_status.text() and st.molecule.n_atoms == 9
    before = st.molecule.positions.copy()
    build.optimize()
    _idle(window, qtbot, 120000)
    assert "E =" in build.opt_status.text(), build.opt_status.text()
    assert (st.molecule.positions != before).any()
    window.undo()                                             # one undo step for the whole optimisation
    assert (st.molecule.positions == before).all()
    window.redo()

    # 1.4 force field and charges (Gasteiger keeps the test short; RESP is Chapter 1's choice)
    window.set_module(1)
    k = ff.charge.findData("gasteiger")
    assert k >= 0
    ff.charge.setCurrentIndex(k)
    ff.primary()
    _idle(window, qtbot, 180000)
    assert st.typing is not None and st.typing.ok and is_typed(st.molecule)

    # 1.5 the box, through the Pack Box dialog as it opens (20 molecules instead of 200)
    window.set_module(0)
    build._species = [(st.molecule.copy(), 20)]
    d = build.pack_box(accept=True)
    assert not d.problems()
    _idle(window, qtbot, 180000)
    assert st.box is not None and st.box.n_atoms == 180, build.pack_status.text()
    assert "Packed:" in build.pack_status.text()

    # 1.6 the protocol, shortened on disk to a few hundred steps
    window.set_module(2)
    prot.create_protocol()
    assert st.files is not None and st.files.protocol.exists()
    # 7.5 the dispersion list rewrites the settings block at once, and follows a pair_modify typed by hand
    assert "mix arithmetic tail yes" in st.files.protocol.read_text(encoding="utf-8")
    prot.dispersion.setCurrentIndex(prot.dispersion.findData("pppm/disp"))
    t = st.files.protocol.read_text(encoding="utf-8")
    assert "lj/long/coul/long" in t and "pppm/disp" in t and "tail yes" not in t
    prot.dispersion.setCurrentIndex(prot.dispersion.findData("auto"))
    assert "mix arithmetic tail yes" in st.files.protocol.read_text(encoding="utf-8")
    prot.editor.setPlainText(prot.editor.toPlainText().replace("mix arithmetic tail yes", "mix arithmetic"))
    prot._parse_script()
    assert prot.dispersion.currentData() == "cut"
    prot.dispersion.setCurrentIndex(prot.dispersion.findData("auto"))
    assert "mix arithmetic tail yes" in st.files.protocol.read_text(encoding="utf-8")
    text = st.files.protocol.read_text(encoding="utf-8")
    steps = re.compile(r"^(variable\s+s\d+_steps\s+equal\s+)\d+", re.M)     # each stage's length is a variable
    assert len(steps.findall(text)) == 2
    st.files.protocol.write_text(steps.sub(r"\g<1>300", text), encoding="utf-8", newline="\n")

    # 1.7 Run Locally on the Jobs page, on the CPU
    window.set_module(3)
    assert window.primary_btn.text() == "Run Locally" and window.primary_btn.isEnabled()
    jobs.accel["cpu"].setChecked(True)
    jobs.threads.setValue(2)
    jobs.replicas.setValue(1)
    finished = []
    jobs.job_finished.connect(finished.append)
    window.run_primary()
    assert jobs.task is not None and jobs.cancel_btn.isEnabled()
    _idle(window, qtbot, 300000)
    assert jobs.task is None and not jobs.cancel_btn.isEnabled()
    assert jobs.run_status.text().startswith("Done"), jobs.run_status.text()
    assert finished and st.job is not None and (st.job.dir / "log.lammps").exists()
    assert jobs.log.toPlainText().strip()                         # LAMMPS's output streamed into the page
    assert next(j for j in st.project.jobs() if j["id"] == st.job.id)["status"] == "completed"
