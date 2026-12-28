"""Embedded terminal (xterm.js in Qt WebEngine) and the per-job remote file list, against the mock cluster.

The sign-in is done once beforehand with a scripted prompter. The terminal and the file list must
reuse that connection: the mock counts keyboard-interactive logins, and the count must stay at 1.
That stands in for "no second Duo prompt". Real Duo behaviour is on the real-cluster gate checklist
(docs/phase2_1.md)."""
from __future__ import annotations

import hashlib
import re
from pathlib import Path

import pytest

pytest.importorskip("PySide6.QtWebEngineWidgets", exc_type=ImportError)  # also when a system library is missing
pytestmark = [pytest.mark.gui, pytest.mark.remote]

from molforge.core.remote.connection import LoopThread, close_all, session_for  # noqa: E402
from molforge.core.remote.profile import ClusterProfile  # noqa: E402

from .mock_cluster import MockCluster, ScriptedPrompter  # noqa: E402

ASSETS = Path(__file__).resolve().parents[1] / "src" / "molforge" / "gui" / "assets" / "xterm"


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
    close_all()


@pytest.fixture
def signed_in(tmp_path):
    """Mock cluster with Duo-style keyboard-interactive auth, already signed in once."""
    c = MockCluster(tmp_path / "cluster")
    LoopThread.get().run(c.start())
    prof = ClusterProfile(alias="mock", host="127.0.0.1", port=c.port, user=c.user, auth="password")
    prof.save()
    s = session_for(prof, ScriptedPrompter())
    assert s.run("true").ok and c.kbdint_logins == 1
    yield c, prof
    close_all()
    LoopThread.get().run(c.stop())


def _screen(qtbot, t, needle: str, timeout=20000) -> str:
    box = {"text": ""}

    def poll():
        t.screen_text(lambda s: box.__setitem__("text", s or ""))
        return needle in box["text"]
    qtbot.waitUntil(poll, timeout=timeout)
    return box["text"]


def test_vendored_xterm_is_pinned_and_offline():
    doc = (ASSETS / "VENDORED.md").read_text(encoding="utf-8")
    for name in ("xterm.js", "xterm.css", "addon-fit.js"):
        h = hashlib.sha256((ASSETS / name).read_bytes()).hexdigest()
        assert re.search(rf"`{re.escape(name)}`.*`{h}`", doc), name
    html = (ASSETS / "terminal.html").read_text(encoding="utf-8")
    assert not re.search(r"(src|href)=\"https?:", html)            # nothing from the network
    assert "Permission is hereby granted" in (ASSETS / "LICENSE.xterm").read_text()


def test_terminal_runs_on_the_existing_connection(window, signed_in, qtbot):
    c, prof = signed_in
    job = f"{c.home}/molforge/proj/J7"
    c.local(job).mkdir(parents=True)
    t = window.open_terminal(prof, cwd=job)
    assert not window.bottom.isHidden() and window.bottom.currentWidget() is window.terminals
    qtbot.waitUntil(lambda: t.shell is not None and t.shell.alive, timeout=30000)
    t.send("pwd\r")
    _screen(qtbot, t, job)
    t.send("echo ethanol é ü\r")
    _screen(qtbot, t, "ethanol é ü")                                 # UTF-8 decoded by xterm.js
    assert c.kbdint_logins == 1 and c.shells == 1                    # no second sign-in
    assert c.pty[0] == "xterm-256color" and c.pty[1][0] == t.cols
    window.terminals.close_tab(0)
    qtbot.waitUntil(lambda: not t.shell.alive, timeout=10000)
    assert window.terminals.stack.currentWidget() is window.terminals.empty_page


def test_remote_file_list_browse_download_log_editor(window, signed_in, qtbot, tmp_path, monkeypatch):
    from PySide6.QtGui import QDesktopServices

    from molforge.core.project import Project
    c, prof = signed_in
    proj = Project.create(tmp_path / "proj", "files")
    window.state.set_project(proj)
    job = f"{c.home}/molforge/proj/J8"
    d = c.local(job)
    (d / "restart").mkdir(parents=True)
    (d / "restart" / "r.1000").write_text("restart\n")
    (d / "log.lammps").write_text("LAMMPS (29 Aug 2024)\nStep Temp\n0 298.15\nTotal wall time: 0:00:01\n")
    (d / "in.protocol").write_text("units real\n")
    panel = window.views[3].files
    panel.set_job({"id": "J8", "profile": "mock", "remote_dir": job, "status": "running"})
    qtbot.waitUntil(lambda: panel.tree.topLevelItemCount() == 3, timeout=20000)
    names = [panel.tree.topLevelItem(i).text(0) for i in range(3)]
    assert names == ["restart/", "in.protocol", "log.lammps"] and not panel.up_btn.isEnabled()
    panel._activated(panel.tree.topLevelItem(0), 0)                       # into restart/
    qtbot.waitUntil(lambda: panel.tree.topLevelItemCount() == 1 and panel.up_btn.isEnabled(), timeout=20000)
    panel.go_up()
    qtbot.waitUntil(lambda: panel.tree.topLevelItemCount() == 3 and not panel.up_btn.isEnabled(), timeout=20000)
    panel.tree.topLevelItem(2).setSelected(True)                          # log.lammps
    panel.download_selected()
    qtbot.waitUntil(lambda: proj.path("results", "J8", "log.lammps").exists(), timeout=20000)
    panel.open_log()
    viewer = panel._viewers[-1]
    qtbot.waitUntil(lambda: "Total wall time" in viewer.text.toPlainText(), timeout=20000)
    opened = []
    monkeypatch.setattr(QDesktopServices, "openUrl", lambda url: opened.append(url.toLocalFile()) or True)
    panel.open_in_editor()
    qtbot.waitUntil(lambda: bool(opened), timeout=20000)
    local = Path(opened[0])
    assert local.is_relative_to(proj.path(".molforge", "cache", "remote", "J8")) and "edits" in panel.status.text().lower()
    assert c.kbdint_logins == 1                                            # still the one sign-in
    viewer.close()


def test_pty_never_gets_a_bogus_size_and_maximize(window, signed_in, qtbot):
    """A short bottom panel made xterm.js fit 1 row, and the cluster's ps printed "screen size is bogus"."""
    from molforge.gui.terminal import MIN_COLS, MIN_ROWS, pty_size
    assert pty_size(205, 1) is None and pty_size(10, 30) is None and pty_size(80, 24) == (80, 24)
    c, prof = signed_in
    window.vsplit.setSizes([800, 40])                       # a nearly collapsed panel
    t = window.open_terminal(prof)
    qtbot.waitUntil(lambda: t.shell is not None and t.shell.alive, timeout=30000)
    cols, rows = c.pty[1]
    assert cols >= MIN_COLS and rows >= MIN_ROWS            # the size the cluster saw at open
    window.toggle_terminal_max()
    assert window.stack.isHidden() and window.max_term_act.text() == "Restore Terminal"
    qtbot.waitUntil(lambda: t.rows >= 20, timeout=10000)    # refit to the whole window height
    qtbot.waitUntil(lambda: bool(c.resizes) and c.resizes[-1][1] == t.rows, timeout=10000)
    assert all(w >= MIN_COLS and h >= MIN_ROWS for w, h in c.resizes)
    window.vsplit.setSizes([900, 0])                         # try to collapse: the PTY keeps its last good size
    qtbot.wait(500)
    from molforge.gui.mainwindow import BOTTOM_MIN_HEIGHT
    assert window.vsplit.sizes()[1] >= BOTTOM_MIN_HEIGHT     # the panel is never 0 px (Chromium on macOS, 2026-11-28)
    assert all(h >= MIN_ROWS for _w, h in c.resizes)
    window.set_module(2)                                     # picking a module restores the layout
    assert not window.stack.isHidden() and window.max_term_act.text() == "Maximize Terminal"
