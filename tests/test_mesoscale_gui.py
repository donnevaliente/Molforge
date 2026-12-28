"""The Mesoscale window (ADR-0054 §7): forms made from the cg-* commands, the command it shows, a run."""
from __future__ import annotations

import pytest

from molforge.gui.views import mesoscale as ms


def test_every_step_is_a_command_with_a_form():
    for name, _title, _about in ms.STEPS:
        fs = ms.fields(name)
        assert fs, name
        assert any(f.argument for f in fs), name


def test_argv_leaves_defaults_out_and_needs_the_required():
    fs = {f.name: f for f in ms.fields("cg-backmap")}
    assert fs["melt_dir"].argument and fs["out"].argument
    assert fs["cores"].kind == "int" and fs["npt_ps"].kind == "float" and fs["no_run"].kind == "bool"
    v = {"melt_dir": "nr_melt", "out": "nr_aa", "cores": "6", "npt_ps": "100", "no_run": True}
    assert ms.argv("cg-backmap", v) == ["cg-backmap", "nr_melt", "nr_aa", "--cores", "6", "--no-run"]
    with pytest.raises(ValueError, match="out is needed"):
        ms.argv("cg-backmap", {"melt_dir": "nr_melt"})
    # a required option (cg-dpd's χ and V_ref)
    with pytest.raises(ValueError, match="--chi"):
        ms.argv("cg-dpd", {"out": "blend"})
    a = ms.argv("cg-dpd", {"out": "blend", "chi": "0.01", "v_ref": "96.7", "beads": "400"})
    assert a == ["cg-dpd", "blend", "--chi", "0.01", "--v-ref", "96.7", "--beads", "400"]
    assert ms.shown(["cg-ppa", "my melt"]) == "molforge cg-ppa 'my melt'"


@pytest.mark.gui
def test_window_shows_the_command_and_runs_a_step(tmp_path, qtbot):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.theme import ThemeManager
    d = ms.MesoscaleDialog(ThemeManager(QApplication.instance()), None, str(tmp_path))
    qtbot.addWidget(d)
    row = [s[0] for s in ms.STEPS].index("cg-ppa")
    d.steps.setCurrentRow(row)
    assert "not ready" in d.cmd.text() and not d.run_btn.isEnabled()
    d.editors["cg-ppa"]["out"].setText("no_such_melt")
    assert d.cmd.text() == "molforge cg-ppa no_such_melt"
    assert d.run_btn.isEnabled()
    # the first step's form keeps its values when another step is shown
    d.steps.setCurrentRow(0)
    d.editors["cg-target"]["job"].setText("aa_run")
    d.steps.setCurrentRow(row)
    d.steps.setCurrentRow(0)
    assert d.editors["cg-target"]["job"].text() == "aa_run"
    d.steps.setCurrentRow(row)
    d.run()
    qtbot.waitUntil(lambda: d.proc is None, timeout=120_000)
    assert d.status.property("status") == "error"
    assert "molforge cg-ppa no_such_melt" in d.log.toPlainText()
    assert "error" in d.log.toPlainText().lower()


@pytest.mark.gui
def test_a_step_that_cannot_start_or_is_cancelled_ends(tmp_path, qtbot, monkeypatch):
    import sys

    from PySide6.QtWidgets import QApplication

    from molforge.core import tools
    from molforge.gui.theme import ThemeManager
    d = ms.MesoscaleDialog(ThemeManager(QApplication.instance()), None, str(tmp_path))
    qtbot.addWidget(d)
    d.steps.setCurrentRow([s[0] for s in ms.STEPS].index("cg-ppa"))
    d.editors["cg-ppa"]["out"].setText("x")
    monkeypatch.setattr(tools, "module_cmd", lambda m: [str(tmp_path / "missing.exe")])
    d.run()
    qtbot.waitUntil(lambda: d.proc is None, timeout=20_000)
    assert d.status.property("status") == "error" and d.run_btn.isEnabled()
    say = "print('a warning: poor fit', flush=True); print('x.py:3: UserWarning: noise', flush=True); import time; time.sleep(60)"
    monkeypatch.setattr(tools, "module_cmd", lambda m: [sys.executable, "-c", say])
    d.run()
    qtbot.waitUntil(lambda: "poor fit" in d.log.toPlainText(), timeout=20_000)
    assert "noise" not in d.log.toPlainText()
    d.set_folder("elsewhere")
    assert d.cwd.text() == str(tmp_path)                   # not under a running step
    d.cancel()
    qtbot.waitUntil(lambda: d.proc is None, timeout=20_000)
    assert "cancelled" in d.status.text()


@pytest.mark.gui
def test_the_window_follows_the_project_and_stops_with_molforge(tmp_path, qtbot, monkeypatch):
    import sys

    from PySide6.QtWidgets import QApplication

    from molforge.core import tools
    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    w.ask_on_close = False
    w.open_path(tmp_path / "a", create=True)
    d = w.mesoscale()
    assert d.cwd.text() == str(tmp_path / "a")
    w.open_path(tmp_path / "b", create=True)
    assert w.mesoscale() is d and d.cwd.text() == str(tmp_path / "b")
    d.cwd.setText(str(tmp_path))                           # the user's own choice stays
    assert w.mesoscale().cwd.text() == str(tmp_path)
    d.steps.setCurrentRow([s[0] for s in ms.STEPS].index("cg-ppa"))
    d.editors["cg-ppa"]["out"].setText("x")
    monkeypatch.setattr(tools, "module_cmd", lambda m: [sys.executable, "-c", "import time; time.sleep(60)"])
    d.run()
    qtbot.waitUntil(lambda: d.proc.processId() > 0, timeout=20_000)
    w.close()
    qtbot.waitUntil(lambda: d.proc is None, timeout=20_000)
