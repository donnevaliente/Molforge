"""Qt's clicked(bool) and triggered(bool) call a slot with False as its first optional argument. A handler such as
``submit_selected_bundle(confirm=True)`` connected directly was then called with ``confirm=False``: Submit Bundle sent
the bundle to the cluster without asking (found 2026-12-26, before the beta). These tests press the real buttons and
menu items, and scan the window's code for direct connections of that kind."""
import ast
from pathlib import Path

import pytest

pytest.importorskip("PySide6")
pytestmark = pytest.mark.gui
GUI = Path(__file__).parents[1] / "src/molforge/gui"
BOOL_ARG = {"_", "checked", "_checked", "on", "idx"}      # the button's state, or a list view's index, is meant


def _direct_slots(tree):
    """(line, class, method) of every ``x.clicked/triggered.connect(self.method)``, and every lambda connected to one
    whose first argument has a default (``lambda n=name: ...`` gets False for ``n``)."""
    for cls in (n for n in ast.walk(tree) if isinstance(n, ast.ClassDef)):
        for n in ast.walk(cls):
            if not (isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr == "connect"
                    and isinstance(n.func.value, ast.Attribute) and n.func.value.attr in ("clicked", "triggered")
                    and n.args):
                continue
            slot = n.args[0]
            if isinstance(slot, ast.Attribute) and isinstance(slot.value, ast.Name) and slot.value.id == "self":
                yield n.lineno, cls, slot.attr
            elif isinstance(slot, ast.Lambda) and slot.args.defaults and slot.args.args[0].arg not in BOOL_ARG:
                yield n.lineno, cls, slot


def test_no_button_or_command_passes_its_checked_state_to_another_argument():
    wrong = []
    for p in sorted(GUI.rglob("*.py")):
        for line, cls, slot in _direct_slots(ast.parse(p.read_text(encoding="utf-8"))):
            if isinstance(slot, ast.Lambda):
                wrong.append(f"{p.name}:{line} {ast.unparse(slot)}")
                continue
            for f in cls.body:
                if isinstance(f, ast.FunctionDef) and f.name == slot and len(f.args.args) > 1 \
                        and f.args.args[1].arg not in BOOL_ARG:
                    wrong.append(f"{p.name}:{line} {cls.name}.{slot}({ast.unparse(f.args)})")
    assert not wrong, "connect these through a lambda that drops the checked state:\n" + "\n".join(wrong)


@pytest.fixture
def window(qtbot):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    return w


def _act(window, text):
    return next(a for a in window.actions_registry if a.text() == text)


def test_property_module_modifier_and_preset_commands_name_their_own_item(window, monkeypatch):
    from molforge.core.analysis.pipeline import MODIFIERS, PRESETS
    from molforge.core.properties import PROPERTIES
    got = []
    view = window.views[4]
    monkeypatch.setattr(view, "apply_property_module", lambda p: got.append(p))
    monkeypatch.setattr(view, "apply_preset", lambda p: got.append(p))
    monkeypatch.setattr(view, "add_modifier", lambda p: got.append(p))
    for pid, cls in PROPERTIES.items():
        _act(window, cls.name).trigger()
        assert got.pop() == pid
    name = next(iter(PRESETS))
    _act(window, name).trigger()
    assert got.pop() == name
    name, cls = next(iter(MODIFIERS.items()))
    _act(window, cls.title).trigger()
    assert got.pop() == name


def test_export_to_qm_from_the_menu_opens_its_dialog(window, monkeypatch, ethanol):
    from molforge.gui.views.qm import ExportQMDialog
    shown = []
    monkeypatch.setattr(ExportQMDialog, "exec", lambda self: shown.append(self) or 0)
    window.state.set_molecule(ethanol)
    _act(window, "Export to QM…").trigger()
    assert len(shown) == 1


def test_submit_bundle_button_asks_before_it_submits(window, monkeypatch, tmp_path):
    from PySide6.QtWidgets import QMessageBox

    from molforge.gui.views import jobs
    asked, started = [], []
    jv = window.views[3]
    row = {"id": "j1", "profile": "c1", "name": "x", "status": "exported"}
    monkeypatch.setattr(jv, "_selected_row", lambda: row)
    monkeypatch.setattr(jobs.rbundle, "is_bundle", lambda r: True)
    monkeypatch.setattr(jobs, "bundle_charge", lambda p: ("alloc", "10 SU"))
    monkeypatch.setattr(QMessageBox, "question",
                        lambda *a, **k: asked.append(a[2]) or QMessageBox.StandardButton.Cancel)
    monkeypatch.setattr(jv.tasks, "start", lambda *a, **k: started.append(a))
    from molforge.core.project import Project
    window.state.set_project(Project.create(tmp_path / "p"))
    jv.submit_bundle_btn.setEnabled(True)
    jv.submit_bundle_btn.click()
    assert len(asked) == 1 and "10 SU" in asked[0] and not started


# ---- closing and opening -----------------------------------------------------------------------------------------
def test_closing_with_work_running_asks_then_stops_it(window, monkeypatch):
    import time

    from PySide6.QtWidgets import QMessageBox
    window.ask_on_close = True
    window.show()

    def work(report, cancelled):
        while not cancelled():
            time.sleep(0.02)
    window.tasks.start(work, "a long run")
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: QMessageBox.StandardButton.Cancel)
    window.close()
    assert window.isVisible() and window.tasks.running
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: QMessageBox.StandardButton.Yes)
    window.close()
    assert not window.isVisible() and not window.tasks.running


def test_a_project_that_cannot_be_opened_leaves_the_open_one(window, monkeypatch, tmp_path, ethanol):
    """The project was switched before its state was read: a failure left the old molecule in the new project, where
    the next autosave wrote it."""
    from PySide6.QtWidgets import QMessageBox

    from molforge.core.project import Project
    said = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: said.append(a[2]))
    window.open_path(tmp_path / "good", create=True)
    window.state.set_molecule(ethanol)
    bad = Project.create(tmp_path / "bad", git=False)
    for x in (bad.root / ".molforge").glob("jobs.sqlite-*"):      # SQLite would recover from its log
        x.unlink()
    (bad.root / ".molforge" / "jobs.sqlite").write_bytes(b"not a database, " * 200)
    assert window.open_path(bad.root) is False
    assert window.state.project.name == "good" and window.state.molecule is ethanol and "bad" in said[0]


def test_a_damaged_molecule_is_named_and_the_project_opens(window, monkeypatch, tmp_path, ethanol):
    from PySide6.QtWidgets import QMessageBox

    from molforge.core import session
    from molforge.core.project import Project
    said = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: said.append(a[2]))
    p = Project.create(tmp_path / "p", git=False)
    session.save(p, ethanol)
    f = p.path("structures", "ethanol.cjson")
    f.write_bytes(f.read_bytes()[:100])
    assert window.open_path(p.root) is True
    assert window.state.project.name == "p" and window.state.molecule is None and "ethanol.cjson" in said[0]


def test_waiting_for_long_work_keeps_the_window_alive_and_passes_errors(qtbot):
    import time

    from PySide6.QtCore import QTimer

    from molforge.gui.widgets.common import run_waiting
    ticks = []
    timer = QTimer()
    timer.timeout.connect(lambda: ticks.append(1))
    timer.start(20)
    assert run_waiting(None, "Reading…", lambda: time.sleep(0.6) or 7, after_s=0.05) == 7
    assert len(ticks) > 5

    def bad():
        raise ValueError("no")
    with pytest.raises(ValueError, match="no"):
        run_waiting(None, "Reading…", bad)


def test_install_on_the_force_field_page_opens_tools_setup(qtbot, monkeypatch):
    """In the installed app it named a script that is not there; what is installed is then offered at once."""
    from PySide6.QtWidgets import QApplication

    from molforge.core import tools
    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    monkeypatch.setattr(tools, "foyer", lambda: tools.Tool("foyer", None))
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    ff = w.views[1]
    ff._choices = {x.id: x for x in __import__("molforge.core.ff.choices", fromlist=["choices"]).choices()}
    c = ff._choices["oplsaa"]
    assert not c.installed and "bootstrap" not in c.install
    monkeypatch.setattr(ff, "choice", lambda: ff._choices["oplsaa"])
    ff.install_forcefield()
    assert w.tools_dialog.isVisible()
    monkeypatch.setattr(tools, "foyer", lambda: tools.Tool("foyer", __import__("pathlib").Path(__file__)))
    w.tools_dialog.close()
    qtbot.waitUntil(lambda: ff._choices["oplsaa"].installed, timeout=3000)


def test_tests_never_reach_the_users_window_settings(qtbot):
    import os

    from molforge.gui.settings import window_settings
    p = Path(window_settings().fileName())
    assert p.parent == Path(os.environ["MOLFORGE_HOME"])
    root = Path(__file__).parents[1] / "src" / "molforge"
    direct = [f.name for f in root.rglob("*.py") if "QSettings(" in f.read_text(encoding="utf-8") and f.name != "settings.py"]
    assert not direct, f"use gui.settings.window_settings(): {direct}"
