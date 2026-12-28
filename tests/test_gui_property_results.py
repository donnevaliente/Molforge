"""The Property panel of the Analyze page (ADR-0028 §6, user answer d): opening a property job shows its module, the
version shown and why with the spread across versions, the checks and values, the analysis settings with Re-analyse
Group (a new version; the import-time result kept), the run's curves, the export, and Analyze › Property Modules on a
folder outside any group."""
from __future__ import annotations

import json

import pytest

pytest.importorskip("PySide6")
pytestmark = pytest.mark.gui


@pytest.fixture
def window(qtbot):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    return w


def _tg_group(tmp_path):
    from molforge.core.project import Project
    from molforge.core.protocol import analysis as an
    from tests.test_property_modules import _tg_folder
    proj = Project.create(tmp_path / "p", git=False)
    gid = proj.create_group("tg", "tg_scan", [1, 2])
    dirs = []
    for k in (1, 2):
        jb = proj.stage_job(f"scan {k}", {}, group_id=gid, replica=k)
        rec = {"id": "tg_scan", "job": "scan", "settings": _tg_folder(jb.dir, seed=k)}
        jb.update("completed", "", provenance={"protocol": rec},
                  summary={"protocol_result": an.analyse_job(jb.dir, rec)})
        dirs.append(jb.dir)
    an.group_summary(proj, gid)
    return proj, gid, dirs


def test_a_property_job_opens_its_module_and_a_reanalysis_is_a_new_version(window, qtbot, tmp_path):
    proj, gid, dirs = _tg_group(tmp_path)
    window.state.set_project(proj)
    v = window.views[4]
    window.set_module(4)
    v.load(dirs[0])
    p = v.property
    assert p.card.isVisibleTo(v) and p.module.id == "tg_scan" and p.gid == gid
    assert v.results_tabs.currentWidget() is p.plot_widget
    assert p.version.count() == 1 and p.version.itemText(0) == "import-time result (default)"
    text = p.report.text()
    assert text.startswith("Shown: import-time result; why: the default") and "Versions: 1" in text
    assert "Tg (bilinear):" in text and "cooling_rate_K_per_ns 10000" in text
    assert len(p.plot.listDataItems()) == 3                                   # the points and the two fit lines
    p.form.fields["low_shifts"].setValue(2)
    p.reanalyse()
    qtbot.waitUntil(lambda: p.version.count() == 2, timeout=20000)
    assert p.version.currentData() == 1 and "re-analysis 1" in p.version.currentText()
    text = p.report.text()
    assert "Shown: re-analysis 1" in text and "low_shifts 2" in text and "Versions: 2" in text
    assert "The same in every version: Tg (bilinear)" in text and "import-time result is always kept" in text
    s = json.loads(proj.group(gid)["summary"]) if isinstance(proj.group(gid)["summary"], str) else \
        proj.group(gid)["summary"]
    assert s["analysis_default"]                                              # the import-time result is kept
    out = p.export(str(tmp_path / "out"))
    assert out["json"].exists() and out["csv"].read_text(encoding="utf-8").startswith("# Glass transition")
    exported = json.loads(out["json"].read_text(encoding="utf-8"))
    assert exported["version"] == 1 and len(exported["versions"]) == 2 and exported["why"].startswith("chosen")


def test_property_modules_menu_applies_a_module_to_any_folder(window, qtbot, tmp_path):
    from PySide6.QtWidgets import QMenu

    from molforge.core import properties as props
    from tests.test_property_modules import _tg_folder
    menu = next(m for m in window.menuBar().findChildren(QMenu) if m.title() == "Property Modules")
    assert [a.text() for a in menu.actions()] == [c.name for c in props.PROPERTIES.values()]
    from molforge.core.protocol.properties import TgScan
    from tests.test_protocol_export import _argon
    folder = tmp_path / "scan"
    run = _tg_folder(folder)                                                  # its in.protocol says how it ran
    st, _files = _argon(tmp_path)
    (job,) = TgScan().jobs(st, **{k: run[k] for k in ("T_high", "T_low", "step", "ps_per_step")})
    job.protocol.stages()[-1].params["avg_ps"] = run["avg_ps"]
    (folder / "in.protocol").write_text(job.script(), encoding="utf-8")
    v = window.views[4]
    window.set_module(4)
    v.job_dir = folder                                                        # an open folder outside any project
    v.apply_property_module("tg_scan")
    qtbot.waitUntil(lambda: v.property.run_result is not None, timeout=20000)
    assert "this folder alone, no group" in v.property.title.text()
    assert v.property.reanalyse_btn.isEnabled() and v.property.reanalyse_btn.text() == "Re-analyse"
    assert v.property.plot.listDataItems()
    v.apply_property_module("weld")                                           # lacks its files: says which
    qtbot.waitUntil(lambda: "needs" in v.property.report.text(), timeout=20000)
    assert "eq.data" in v.property.report.text()


def test_a_property_job_whose_log_has_density_opens_in_analyze(window, tmp_path):
    """2026-12-05: a property group's stored summary is its module's (``jobs_completed``), not a density group's;
    opening one of its jobs whose log has a Density column raised KeyError 'n_completed' in the density line."""
    proj, gid, dirs = _tg_group(tmp_path)
    (dirs[0] / "log.lammps").write_text(
        "LAMMPS (29 Aug 2024)\n"
        "   Step          Temp          Density\n"
        + "".join(f"{100 * k:10d}   300.0   {0.90 + 0.001 * (k % 3):.4f}\n" for k in range(40))
        + "Loop time of 1.0 on 1 procs for 3900 steps with 10 atoms\n", encoding="utf-8")
    window.state.set_project(proj)
    v = window.views[4]
    window.set_module(4)
    v.load(dirs[0])
    assert v.property.module.id == "tg_scan"
    assert not any(line.startswith("replica group:") for line in v._density_text)   # the Property card shows it


def test_a_module_without_curves_shows_no_empty_axes_and_keeps_the_plot_tab(window, tmp_path):
    """2026-12-05 (Chapter 13 pictures): a cohesive-energy job has no run curves; the Property tab showed empty 0-1
    axes and was brought forward over the Plot tab."""
    proj, gid, dirs = _tg_group(tmp_path)
    window.state.set_project(proj)
    v = window.views[4]
    window.set_module(4)
    v.load(dirs[0])
    assert v.property.has_curves and v.property.plot.isVisibleTo(v.property.plot_widget)
    from molforge.core import properties as props
    real = props.module("tg_scan").series
    try:
        type(props.module("tg_scan")).series = lambda self, res: {}
        v.results_tabs.setCurrentIndex(0)
        v.load(dirs[1])
        assert not v.property.has_curves and not v.property.plot.isVisibleTo(v.property.plot_widget)
        assert "no curves to show" in v.property.plot_note.text()
        assert v.results_tabs.currentIndex() == 0                  # the Plot tab stays in front
    finally:
        type(props.module("tg_scan")).series = real


def test_a_zero_default_float_setting_is_not_shown_with_ten_decimals():
    from molforge.gui.widgets.common import SchemaForm
    f = SchemaForm({"drop_fraction": (0.0, "", "fraction dropped"), "tol": (1e-5, "", "a tolerance")},
                   {"drop_fraction": 0.0, "tol": 1e-5})
    assert f.fields["drop_fraction"].decimals() == 3 and f.fields["tol"].decimals() == 10


def test_a_sorption_folder_opens_its_isotherm_in_the_property_tab(window, qtbot, tmp_path):
    """ADR-0039 §7: a returned sorption bundle is no protocol job; opening it shows the Sorption module by itself, the
    isotherm with SE bars and the reference as open squares; Re-analyse with show = q_st draws the isosteric heat."""
    from tests.test_property_sorption import _reference, sorption_bundle
    b = sorption_bundle(tmp_path / "sorption-x", loadings=(2.0, 10.0, 14.0), pressures=(0.3, 3.0, 30.0))
    _reference(b / "reference_paper.csv")
    v = window.views[4]
    window.set_module(4)
    v.load(b)
    p = v.property
    qtbot.waitUntil(lambda: p.run_result is not None, timeout=20000)
    assert p.module.id == "sorption" and p.card.isVisibleTo(v)
    assert v.results_tabs.currentWidget() is p.plot_widget
    text = p.report.text()
    assert "CH4 — TraPPE-zeo, 308 K: 3 pressure(s), 6 run(s)" in text and "% vs reference" in text
    assert p.plot.getPlotItem().ctrl.logXCheck.isChecked()                     # 0.3–30 bar: two decades
    assert len(p.plot.listDataItems()) == 2                                    # MolForge's points, the reference
    assert [p.form.fields["show"].itemText(i) for i in range(2)] == ["isotherm", "q_st"]
    p.form.fields["show"].setCurrentText("q_st")
    p.reanalyse()
    qtbot.waitUntil(lambda: p.run_result is not None and p.run_result.get("show") == "q_st", timeout=20000)
    assert p.plot.getPlotItem().getAxis("left").labelText.startswith("isosteric heat")


def test_a_gas_transport_bundle_opens_its_msd_and_parity_plots(window, qtbot, tmp_path):
    """ADR-0047: a returned gas-transport bundle opens the Gas transport module by itself, the MSD log-log; with
    show = parity, MolForge against the reference with SE bars on log axes."""
    from tests.test_polymer_gas import _bundle
    b = tmp_path / "gas-x"
    _bundle(b)
    (b / "reference_nr.csv").write_text("# label: test rubber\ngas,S,D_cm2_s,P_barrer\nch4,2.0,2e-5,\n",
                                        encoding="utf-8")
    v = window.views[4]
    window.set_module(4)
    v.load(b)
    p = v.property
    qtbot.waitUntil(lambda: p.run_result is not None, timeout=60000)
    assert p.module.id == "gas_transport" and "vs test rubber" in p.report.text()
    ctrl = p.plot.getPlotItem().ctrl
    assert ctrl.logXCheck.isChecked() and ctrl.logYCheck.isChecked()
    p.form.fields["show"].setCurrentText("parity")
    p.form.fields["quantity"].setCurrentText("S")
    p.reanalyse()
    qtbot.waitUntil(lambda: p.run_result is not None and p.run_result.get("show") == "parity", timeout=60000)
    assert p.plot.getPlotItem().getAxis("bottom").labelText.startswith("measured S")
