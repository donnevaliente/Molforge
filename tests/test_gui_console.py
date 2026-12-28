"""Window › Python Console (Phase 5.2, docs/phase5.md): IPython in the window's process. The gate: the console builds
a molecule, packs a box, runs a modifier and reads its result, and Undo reverts the console's edit."""
import pytest

pytest.importorskip("PySide6")
pytestmark = pytest.mark.gui

from tests.test_gui_analyze import _job, _wait_frame  # noqa: E402


@pytest.fixture
def window(qtbot, tmp_path):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    w.open_path(tmp_path / "proj", create=True)
    return w


def _run(c, code: str):
    c.execute(code)
    assert c.last_error is None, c.last_error
    return c.namespace()


def test_the_console_shares_the_window_and_undo_reverts_its_edit(window, qtbot, tmp_path):
    pytest.importorskip("ipykernel")
    c = window.python_console()
    qtbot.addWidget(c)
    assert c.ipython and c.isVisible() and window.python_console() is c          # one console per window
    ns = _run(c, "m = mf.build('CCO', 'ethanol')")
    assert window.state.molecule is ns["m"] and ns["molecule"] is window.state.molecule   # the names follow
    assert ns["project"] is window.state.project and ns["api"].API_LABEL == "v1 (provisional)"
    x0 = window.state.molecule.positions.copy()
    _run(c, "with mf.edit('shift and rename'):\n"
            "    molecule.atoms['position'] = molecule.positions + 1.0\n"
            "    molecule.name = 'etoh'")
    assert window.state.molecule.name == "etoh" and window.state.undo.undo_text() == "shift and rename"
    assert abs(window.state.molecule.positions - x0 - 1.0).max() < 1e-12
    window.undo()                                                                 # Edit › Undo
    assert window.state.molecule.name == "ethanol" and abs(window.state.molecule.positions - x0).max() < 1e-12
    c.execute("molecule.no_such_method()")
    assert c.last_error.startswith("AttributeError")                              # reported, not fatal
    # long work: a background task with Cancel, waited for while the window keeps responding
    ns = _run(c, "import time\n"
                 "def slow(cancelled):\n"
                 "    while not cancelled():\n"
                 "        time.sleep(0.01)\n"
                 "    return 'stopped'\n"
                 "t = mf.run(slow)\n"
                 "t.cancel()\n"
                 "r = mf.wait(t, 10)")
    assert ns["r"] == "stopped" and any(name.startswith("Console: slow") for name, _ in window.tasks.history)
    p = c.save()
    text = p.read_text()
    assert p.parent == window.state.project.path("scripts") and "mf.build('CCO', 'ethanol')" in text
    assert "t = mf.run(slow)" in text


@pytest.mark.packmol
def test_the_console_packs_a_box_and_reads_a_modifier_result(window, qtbot, tmp_path):
    pytest.importorskip("ipykernel")
    c = window.python_console()
    qtbot.addWidget(c)
    ns = _run(c, "from molforge.core.ff.water import tip3p\n"
                 "t = mf.pack([(tip3p('water'), 30)], density=0.8)\n"
                 "b = mf.wait(t, 120)")
    assert window.state.box is not None and window.state.box.n_atoms == 90 and ns["box"] is window.state.box
    job = _job(tmp_path / "job", frames=6, n=80)
    _run(c, f"pl = mf.open_job(r'{job}')")
    _wait_frame(qtbot, window.views[4])
    ns = _run(c, "j = mf.add_modifier('RDF', cutoff=6.0, bins=60)\n"
                 "tables = mf.wait(mf.compute(j), 120)\n"
                 "res = mf.results(j)\n"
                 "sel = mf.add_modifier('Select', expression='type == 1')\n"
                 "n_sel = mf.frame(0).attributes['n_selected']")
    assert ns["pipeline"] is window.views[4].pipeline
    rdf = next(iter(ns["res"].values()))
    assert len(rdf.columns["r"]) == 60 and ns["n_sel"] > 0


def test_the_plain_console_is_the_fallback(window, qtbot, monkeypatch):
    monkeypatch.setenv("MOLFORGE_CONSOLE", "plain")
    from molforge.gui.console import ConsoleWindow
    c = ConsoleWindow(window)
    qtbot.addWidget(c)
    assert not c.ipython
    _run(c, "m = mf.build('CO', 'methanol')")
    assert window.state.molecule.name == "methanol" and c.namespace()["molecule"] is window.state.molecule
    _run(c, "with mf.edit('rename'):\n    molecule.name = 'meoh'\n")
    assert window.state.molecule.name == "meoh"
    window.undo()
    assert window.state.molecule.name == "methanol"
    c.execute("print(mf)")
    assert "MolForge session" in c.view.out.toPlainText()
    assert c.inputs()[0] == "m = mf.build('CO', 'methanol')"
