"""Plugins in the window (ADR-0027): the prompt for new plugins, Window › Plugins, and enabled plugins appearing in
the Protocol page, the Add Modifier menus and the cluster form."""
import pytest

pytest.importorskip("PySide6")
pytestmark = pytest.mark.gui

from tests.test_plugin_api import _install, registry  # noqa: E402,F401  (the fixture)


@pytest.fixture
def window(qtbot, registry):  # noqa: F811
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    plugins, site, _ = registry
    _install(site)
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    return w, plugins


def _titles(menu):
    return [a.text() for a in menu.actions()]


def test_new_plugins_are_asked_about_with_nothing_ticked(window, qtbot):
    w, plugins = window
    qtbot.waitUntil(lambda: getattr(w, "new_plugins_dialog", None) is not None, timeout=5000)
    d = w.new_plugins_dialog
    assert d.isVisible() and len(d.boxes) == 5 and not any(b.isChecked() for b in d.boxes)
    texts = [b.text() for b in d.boxes]
    assert any(t.startswith("nve_limit  (entry point of molforge-example-plugin 0.1.0") for t in texts)
    P = w.views[2]
    assert not P.plugin_stage_btn.isVisible() and not P.plugin_stages()
    for s, b in zip(d.sources, d.boxes, strict=True):
        b.setChecked(s.name in ("nve_limit", "center_of_mass"))
    d.enable_btn.click()
    st = {s.name: s.status for s in plugins.sources()}
    assert st["nve_limit"] == st["center_of_mass"] == "enabled" and st["lsf"] == "disabled"
    assert not plugins.pending()                                          # decided: not asked again
    assert _titles(P.plugin_stage_menu) == ["NVE/limit (capped displacement)"] and not P.plugin_stage_btn.isHidden()
    from molforge.core.protocol.script import Protocol
    w.state.protocol = Protocol()
    P.plugin_stage_menu.actions()[0].trigger()
    assert [st.kind for st in w.state.protocol.stages()] == ["nve_limit"]
    A = w.views[4]
    A._fill_add_menu(A.add_menu)
    groups = {a.text(): a.menu() for a in A.add_menu.actions()}
    assert "Example plugin" in groups and _titles(groups["Example plugin"]) == ["Centre of mass"]


def test_window_plugins_enables_after_confirmation(window, qtbot):
    w, plugins = window
    from molforge.core.remote.scheduler import choices
    from molforge.gui.remote_ui import AddClusterDialog
    from molforge.gui.views.plugins import PluginsDialog
    asked = []
    d = PluginsDialog(w, confirm=lambda parent, s: asked.append(s.name) or s.name == "lsf")
    qtbot.addWidget(d)
    names = [d.table.item(k, 1).text() for k in range(d.table.rowCount())]
    assert "lsf 0.1.0" in names and d.table.item(names.index("lsf 0.1.0"), 3).text() == "New: not enabled"
    row = names.index("lsf 0.1.0")
    d._boxes[row].setChecked(True)
    assert asked == ["lsf"] and plugins.find("lsf").status == "enabled"
    assert d.table.item(row, 2).text() == "Job scheduler: LSF (example plugin)"
    row2 = names.index("nve_limit 0.1.0")
    d._boxes[row2].setChecked(True)                                      # declined at the confirmation
    assert plugins.find("nve_limit").status == "new" and not d._boxes[row2].isChecked()
    assert ("LSF (example plugin)", "lsf") in choices()
    form = AddClusterDialog(w, w.tasks)
    qtbot.addWidget(form)
    assert "LSF (example plugin)" in [form.sched.itemText(k) for k in range(form.sched.count())]
