"""The window's real start-up (Phase 5.6, from the coverage report): ``molforge-gui [project]`` / ``MolForge.exe``
runs ``gui.app.main``, which the self-test does not. The loading screen, the log and error dialog set-up, a project
named on the command line, and the worker entry point ``--molforge-module``."""
import faulthandler
import logging
import sys

import pytest

pytest.importorskip("PySide6")
pytestmark = pytest.mark.gui


@pytest.fixture
def started(monkeypatch, qtbot):
    """Run ``main`` with the event loop stubbed out; yields (exit code, window); undoes the diagnostics set-up."""
    from PySide6.QtWidgets import QApplication

    from molforge.core import diagnostics
    monkeypatch.setattr(faulthandler, "enable", lambda *a, **k: None)      # keep pytest's own faulthandler
    monkeypatch.setattr(faulthandler, "disable", lambda *a, **k: None)
    monkeypatch.setattr(QApplication, "exec", lambda *a, **k: 0)
    out = {}

    def run(argv):
        from molforge.gui import app
        from molforge.gui.mainwindow import MainWindow
        rc = app.main(argv)
        wins = [w for w in QApplication.topLevelWidgets() if isinstance(w, MainWindow) and w.isVisible()]
        out["window"] = wins[-1] if wins else None
        if out["window"] is not None:
            qtbot.addWidget(out["window"])
        return rc, out["window"]

    yield run
    if out.get("window") is not None:
        out["window"].terminals.close_all()
    diagnostics.shutdown()


def test_main_opens_the_window_on_a_project_with_logging_and_the_error_dialog(started, tmp_path, qtbot):
    from molforge.core import diagnostics
    from molforge.gui.report import ErrorRelay
    proj = tmp_path / "from_the_command_line"
    rc, w = started(["molforge-gui", str(proj)])
    assert rc == 0 and w is not None
    assert w.state.project is not None and w.state.project.root == proj and (proj / "molforge.toml").exists()
    assert isinstance(w.error_relay, ErrorRelay) and diagnostics._state["on_error"] is w.error_relay
    assert sys.excepthook is diagnostics._excepthook
    for h in logging.getLogger("molforge").handlers:
        h.flush()
    log = (diagnostics.log_dir() / diagnostics.LOG_NAME).read_text(encoding="utf-8")
    assert "---- MolForge" in log and "(gui" in log
    # an uncaught error from here on reaches the window's dialog (through the event loop), not only the log
    diagnostics._excepthook(ValueError, ValueError("a button failed"), None)
    qtbot.waitUntil(lambda: w.error_relay.last is not None, timeout=5000)
    assert w.error_relay.last[0] == "ValueError: a button failed" and w.error_relay.dialog.isVisible()
    w.error_relay.dialog.accept()


def test_main_without_a_project_opens_an_empty_window(started):
    rc, w = started(["molforge-gui"])
    from PySide6.QtWidgets import QApplication

    from molforge.gui.splash import Splash
    assert rc == 0 and w is not None and w.state.project is None
    assert QApplication.applicationName() == "MolForge"           # what the title bar shows for an empty title
    assert not [s for s in QApplication.topLevelWidgets() if isinstance(s, Splash) and s.isVisible()]


def test_a_start_up_that_fails_is_logged_and_shown(started, monkeypatch):
    from PySide6.QtWidgets import QMessageBox

    from molforge.core import diagnostics
    from molforge.gui import mainwindow

    def broken(*a):
        raise RuntimeError("no window today")

    shown = []
    monkeypatch.setattr(mainwindow, "MainWindow", broken)
    monkeypatch.setattr(QMessageBox, "critical", lambda *a: shown.append(a[2]))
    from molforge.gui import app
    assert app.main(["molforge-gui"]) == 1
    assert "no window today" in shown[0]
    for h in logging.getLogger("molforge").handlers:
        h.flush()
    assert "no window today" in (diagnostics.log_dir() / diagnostics.LOG_NAME).read_text(encoding="utf-8")


def test_a_project_folder_that_cannot_be_created_leaves_the_window_open(started, monkeypatch, tmp_path):
    from PySide6.QtWidgets import QMessageBox
    shown = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *a: shown.append(a[1]))
    (tmp_path / "a_file").write_text("")
    rc, w = started(["molforge-gui", str(tmp_path / "a_file" / "project")])    # no folder can be made under a file
    assert rc == 0 and w is not None and w.state.project is None
    assert shown == ["Project Not Created"]


def test_a_splash_that_cannot_be_made_is_shown_too(started, monkeypatch):
    from PySide6.QtWidgets import QMessageBox

    from molforge.gui import app, splash

    def broken(*a):
        raise RuntimeError("no splash today")

    shown = []
    monkeypatch.setattr(splash, "Splash", broken)
    monkeypatch.setattr(QMessageBox, "critical", lambda *a: shown.append(a[2]))
    assert app.main(["molforge-gui"]) == 1 and "no splash today" in shown[0]


def test_the_worker_entry_point_runs_a_module(monkeypatch, capsys):
    """The installed MolForge has no ``python -m``: workers start as ``MolForge.exe --molforge-module <m> ...``."""
    from molforge.gui import app
    monkeypatch.setattr(sys, "argv", list(sys.argv))           # runpy rewrites sys.argv for the module
    with pytest.raises(SystemExit) as e:
        app.main(["MolForge.exe", "--molforge-module", "json.tool", "--help"])
    assert e.value.code == 0
    assert "usage" in capsys.readouterr().out.lower()
