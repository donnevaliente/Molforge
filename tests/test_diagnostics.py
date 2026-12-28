"""Logs, crash records and problem reports (Phase 5.6): the installed window has no console, so what goes wrong must
land in a file, and a report must never carry the user's cluster, SSH or allocation details."""
import faulthandler
import getpass
import logging
import os
import subprocess
import sys
import threading
import zipfile
from pathlib import Path

import pytest
from typer.testing import CliRunner

from molforge.core import diagnostics


@pytest.fixture
def diag(monkeypatch):
    """setup() for one test; the hooks, handler and faulthandler state are put back afterwards."""
    monkeypatch.setattr(faulthandler, "enable", lambda *a, **k: None)     # keep pytest's own faulthandler
    monkeypatch.setattr(faulthandler, "disable", lambda *a, **k: None)
    yield diagnostics
    diagnostics.shutdown()


def test_an_uncaught_error_in_a_thread_is_logged_and_handed_on(diag):
    seen = []
    d = diag.setup("test", on_error=lambda summary, details: seen.append((summary, details)))
    hook = threading.excepthook

    def boom():
        raise ValueError("the box has no atoms")

    t = threading.Thread(target=boom, name="packer")
    t.start()
    t.join()
    for h in logging.getLogger("molforge").handlers:
        h.flush()
    text = (d / diagnostics.LOG_NAME).read_text(encoding="utf-8")
    assert "---- MolForge" in text and "uncaught exception in thread packer" in text
    assert "ValueError: the box has no atoms" in text and 'raise ValueError("the box has no atoms")' in text
    assert seen and seen[0][0] == "ValueError: the box has no atoms" and "Traceback" in seen[0][1]
    diag.shutdown()
    assert threading.excepthook is not hook                 # put back
    assert not logging.getLogger("molforge").handlers or all(
        not isinstance(h, logging.handlers.RotatingFileHandler) for h in logging.getLogger("molforge").handlers)


def test_a_failing_error_dialog_does_not_hide_the_error(diag):
    def bad_dialog(summary, details):
        raise RuntimeError("no window")

    d = diag.setup("test", on_error=bad_dialog)
    diagnostics._excepthook(KeyError, KeyError("stage"), None)
    for h in logging.getLogger("molforge").handlers:
        h.flush()
    text = (d / diagnostics.LOG_NAME).read_text(encoding="utf-8")
    assert "KeyError: 'stage'" in text and "the error dialog failed" in text


@pytest.mark.skipif(sys.platform == "darwin", reason="a deliberate segfault may raise the macOS crash reporter")
def test_a_native_crash_lands_in_the_crash_file(tmp_path):
    env = {**os.environ, "MOLFORGE_HOME": str(tmp_path / "home")}
    code = ("from molforge.core import diagnostics; diagnostics.setup('cli'); "
            "import ctypes; ctypes.string_at(0)")
    r = subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True, timeout=120)
    assert r.returncode != 0
    crash = (tmp_path / "home" / "logs" / diagnostics.CRASH_NAME).read_text(encoding="utf-8")
    assert "---- " in crash and "MolForge" in crash
    assert "fatal" in crash.lower() and "string_at" in crash          # faulthandler's record, with the Python frame


def test_the_report_leaves_out_clusters_ssh_and_allocations_and_scrubs_the_home_folder(diag, tmp_path):
    home = Path(os.environ["MOLFORGE_HOME"])
    (home / "clusters").mkdir(parents=True)
    (home / "clusters" / "mycluster.toml").write_text('host = "login.secret-cluster.example"\n')
    (home / "ssh_config").write_text("Host secret-cluster\n")
    (home / "known_hosts").write_text("secret-cluster ssh-ed25519 AAAA\n")
    (home / "allocations.json").write_text('{"hpc_secret_alloc": 1000}\n')
    diag.setup("test")
    logging.getLogger("molforge").info("opened %s", Path.home() / "Documents" / "proj")
    user = getpass.getuser()
    logging.getLogger("molforge").info("user %s ran a job", user)
    for h in logging.getLogger("molforge").handlers:
        h.flush()
    out = diagnostics.report(tmp_path / "r", note=f"packing hangs at 90 % in {Path.home()}",
                             extra={"error.txt": "ValueError: x"})
    assert out.suffix == ".zip"
    with zipfile.ZipFile(out) as z:
        names = z.namelist()
        blob = "\n".join(z.read(n).decode("utf-8") for n in names)
    assert {"molforge-report/note.txt", "molforge-report/about.txt", "molforge-report/tools.txt",
            "molforge-report/plugins.txt", "molforge-report/logs/molforge.log",
            "molforge-report/error.txt"} <= set(names)
    assert not any(k in n for n in names for k in ("clusters", "ssh", "known_hosts", "allocations"))
    assert "secret" not in blob
    assert str(Path.home()) not in blob and "~" in blob and "packing hangs at 90 %" in blob
    if len(user) > 2:
        assert "<user> ran a job" in blob


def test_scrub_handles_both_slash_styles():
    home = str(Path.home())
    text = f"{home}\\x and {home.replace(chr(92), '/')}/y"
    out = diagnostics.scrub(text)
    assert home not in out and home.replace("\\", "/") not in out and out.count("~") == 2


def test_a_long_log_is_cut_to_its_end(tmp_path):
    p = tmp_path / "big.log"
    p.write_text("a" * 5000 + "THE END", encoding="utf-8")
    t = diagnostics._tail(p, limit=100)
    assert t.endswith("THE END") and "left out" in t and len(t) < 200


def test_molforge_report_writes_and_shows(tmp_path):
    from molforge.cli import app
    r = CliRunner().invoke(app, ["report", str(tmp_path / "rep.zip"), "--note", "density run failed"])
    assert r.exit_code == 0, r.output
    assert (tmp_path / "rep.zip").exists() and "report written" in r.output
    with zipfile.ZipFile(tmp_path / "rep.zip") as z:
        assert z.read("molforge-report/note.txt").decode().startswith("density run failed")
    r = CliRunner().invoke(app, ["report", "--show"])
    assert r.exit_code == 0 and "===== about.txt" in r.output and "MolForge" in r.output


# --------------------------------------------------------------------------- the window
@pytest.mark.gui
def test_the_report_dialog_previews_and_saves(qtbot, tmp_path):
    pytest.importorskip("PySide6")
    from molforge.gui.report import ReportDialog
    d = ReportDialog(error=("ValueError: no atoms", "Traceback …"))
    qtbot.addWidget(d)
    names = [d.files.item(k).text() for k in range(d.files.count())]
    assert names[:4] == ["note.txt", "about.txt", "tools.txt", "plugins.txt"] and "error.txt" in names
    d.note.setPlainText("the Pack dialog closed by itself")
    d.files.setCurrentRow(names.index("about.txt"))
    assert "MolForge" in d.preview.toPlainText()
    d.files.setCurrentRow(0)
    assert d.preview.toPlainText().startswith("the Pack dialog closed by itself")
    out = d.save(str(tmp_path / "x.zip"))
    with zipfile.ZipFile(out) as z:
        assert z.read("molforge-report/error.txt").decode().startswith("ValueError: no atoms")


@pytest.mark.gui
def test_an_error_shows_one_dialog_and_counts_the_rest(qtbot):
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QWidget

    from molforge.gui.report import ErrorRelay
    w = QWidget()
    qtbot.addWidget(w)
    relay = ErrorRelay(w)
    relay("ValueError: first", "Traceback 1")
    qtbot.waitUntil(lambda: relay.dialog is not None and relay.dialog.isVisible())
    first = relay.dialog
    relay("KeyError: second", "Traceback 2")
    relay("KeyError: third", "Traceback 3")
    qtbot.waitUntil(lambda: relay.pending == 2)
    assert relay.dialog is first and "2 more errors" in first.more.text()
    assert relay.last == ("KeyError: third", "Traceback 3")
    first._toggle()
    assert first.text.isVisible() and "Traceback 1" in first.text.toPlainText()
    rep = first.report()
    qtbot.addWidget(rep)
    assert not first.isVisible() and rep.error == ("ValueError: first", "Traceback 1")
    rep.reject()


@pytest.mark.gui
def test_help_menu_has_report_a_problem_and_the_status_bar_names_the_real_lammps(qtbot, tmp_path):
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication

    from molforge.core.tools import Tool
    from molforge.gui.mainwindow import MainWindow, _lammps_label
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    titles = [a.text() for m in w.menuBar().actions() if m.text() == "&Help" for a in m.menu().actions()]
    assert "Report a Problem…" in titles
    d = w.report_problem()
    qtbot.addWidget(d)
    assert d.isVisible() and "error.txt" not in d.entries
    d.reject()
    exe = tmp_path / "LAMMPS 64-bit 22Jul2025" / "bin" / "lmp.exe"
    exe.parent.mkdir(parents=True)
    exe.write_text("")
    assert _lammps_label(Tool("lammps", exe)) == "LAMMPS 64-bit 22Jul2025"
    other = tmp_path / "opt" / "bin" / "lmp_mpi"
    other.parent.mkdir(parents=True)
    other.write_text("")
    assert _lammps_label(Tool("lammps", other)) == "LAMMPS (lmp_mpi)"
    assert _lammps_label(Tool("lammps", None)) == "LAMMPS not found"
    from molforge.core.engine import lammps as eng
    eng._VERSIONS[str(other)] = "22 Jul 2025 - Update 1"
    try:
        assert _lammps_label(Tool("lammps", other)) == "LAMMPS 22 Jul 2025 - Update 1"
    finally:
        eng._VERSIONS.pop(str(other), None)


def test_a_package_without_metadata_is_not_reported_missing(monkeypatch):
    """The installed MolForge lacks VTK's dist-info: the report must not say VTK is not installed."""
    from importlib import metadata
    real = metadata.version

    def no_vtk(name):
        if name == "vtk":
            raise metadata.PackageNotFoundError(name)
        return real(name)

    monkeypatch.setattr(metadata, "version", no_vtk)
    import importlib.util
    text = diagnostics._about()
    if importlib.util.find_spec("vtkmodules") is not None:
        assert "vtk: not installed" not in text and ("vtk: present" in text or "vtk 9" in text)
