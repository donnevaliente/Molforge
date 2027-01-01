"""The window side of packaging (Phase 5.5): the loading screen, the self-test, Tools Setup, About."""
import sys

import pytest

pytest.importorskip("PySide6")
pytestmark = pytest.mark.gui


def test_the_loading_screen_paints_the_design(qtbot):
    from molforge.gui.splash import Splash, title_family
    s = Splash("0.5.0")
    qtbot.addWidget(s)
    s.show()
    s.message("Loading force fields…", 33)
    img = s.grab().toImage()
    assert s.text == "Loading force fields…" and s.percent == 33 and title_family()
    bg = img.pixelColor(5, 5)
    assert (bg.red(), bg.green(), bg.blue()) == (0x0F, 0x23, 0x26)                 # the design's background
    assert abs(s.width() / s.height() - 16 / 10) < 0.01 and s.s >= 0.8
    s.finish()


def test_the_self_test(tmp_path):
    from molforge.gui.app import selftest
    report = tmp_path / "selftest.txt"
    assert selftest(str(report)) == 0
    text = report.read_text()
    assert "the window opened" in text and "frozen: False" in text and "Packmol" in text


def test_tools_setup_lists_what_is_missing(qtbot, tmp_path, monkeypatch):
    monkeypatch.setenv("MOLFORGE_TOOLS", str(tmp_path / "empty"))
    from molforge.gui.tasks import TaskCenter
    from molforge.gui.views.toolsetup import ToolsSetupDialog
    d = ToolsSetupDialog(TaskCenter())
    qtbot.addWidget(d)
    names = [d.table.item(k, 0).text() for k in range(d.table.rowCount())]
    assert "AmberTools programs" in names and "Open Babel 3.1" in names
    assert "Open Babel 3.1" in d.msg.text() and d.all_btn.isEnabled()
    # LAMMPS: its own installer on Windows; Tools Setup installs conda-forge's build on Linux and macOS (pixi)
    assert d.buttons["lammps"].text() == ("Open Website" if sys.platform == "win32" else "Install")
    assert "ambertools" in d.buttons
    bad = tmp_path / "not_a_pack.zip"
    import zipfile
    with zipfile.ZipFile(bad, "w") as z:
        z.writestr("x", "y")
    assert d.install_pack(bad) is None and "not the pinned" in d.msg.text()


def test_about_shows_the_version_and_the_mark(qtbot):
    from PySide6.QtWidgets import QApplication, QLabel

    from molforge import __version__
    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    d = w.about(modal=False)
    qtbot.addWidget(d)
    texts = [lab.text() for lab in d.findChildren(QLabel)]
    assert f"MolForge {__version__}" in texts and "Build, simulate and watch molecules in one place" in texts
    assert any(not lab.pixmap().isNull() for lab in d.findChildren(QLabel) if lab.pixmap() is not None)
