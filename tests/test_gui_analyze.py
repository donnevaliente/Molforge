"""Stage 4.4: the Analyze view (pipeline panel, settings and results, viewport and time slider, presets).

The gates of docs/phase4.md: the event loop stays responsive while an MSD runs, Cancel stops it, an edit recomputes
only from that modifier down, and a project made before Phase 4 opens.
"""
import time
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("PySide6")
pytestmark = pytest.mark.gui

FIX = Path(__file__).parent / "fixtures"


@pytest.fixture
def window(qtbot):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    return w


def _job(folder: Path, frames: int = 40, n: int = 300, seed: int = 1) -> Path:
    """A job folder with a dump of a random-walk liquid (unwrapped coordinates) and a log."""
    from tests.analysis_frames import liquid, write_dump
    folder.mkdir(parents=True, exist_ok=True)
    pos, types, L = liquid(n=n, L=16.0, seed=seed, d_min=1.2)
    rng = np.random.default_rng(seed)
    fr = []
    for k in range(frames):
        fr.append((k * 100, pos.copy(), types, L))
        pos = pos + rng.normal(0, 0.1, pos.shape)
    write_dump(folder / "dump.s1.lammpstrj", fr, unwrapped=True)
    (folder / "log.lammps").write_text((FIX / "remote" / "log_ethanol_npt_trimmed.lammps").read_text())
    return folder


def _view(window, folder):
    v = window.views[4]
    window.set_module(4)
    v.load(folder)
    return v


def _wait_frame(qtbot, v):
    qtbot.waitUntil(lambda: v.frame_done, timeout=20000)


def test_a_job_opens_as_a_pipeline(window, qtbot, tmp_path):
    v = _view(window, _job(tmp_path / "job"))
    _wait_frame(qtbot, v)
    pl = v.pipeline
    assert type(pl.source).__name__ == "DumpSource" and len(pl) == 40
    assert [type(m).__name__ for m in pl.modifiers] == ["ThermoSeries"]
    assert v.cards[0].status.text().startswith("Done")                 # the density is computed at once
    assert "final" in v.dens.text() and "g/cm³" in v.dens.text()
    assert v.y_pick.currentText() == "Density" and v.table.rowCount() > 0
    assert v.stack.currentWidget() is v.viewports and "frame 1/40" in v.frame_lab.text()
    v.slider.setValue(5)
    _wait_frame(qtbot, v)
    assert "frame 6/40" in v.frame_lab.text()


def test_add_modifier_menu_is_grouped(window):
    v = window.views[4]
    groups = [a.text() for a in v.add_menu.actions()]
    assert groups == ["General", "Polymer && Network"]     # && shows one &; a single & would underline the N
    poly = [a.text() for a in v.add_menu.actions()[1].menu().actions()]
    for t in ("Crosslink density", "Gel point", "Free volume", "Bond-exchange events", "Loops and dangling ends",
              "Radius of gyration"):
        assert t in poly
    assert "Radial distribution function" in [a.text() for a in v.add_menu.actions()[0].menu().actions()]
    texts = {a.text() for a in window.actions_registry}         # the same commands in the menu bar
    assert {"Crosslink density", "Free volume against T", "Compute Selected Modifier", "Export Results"} <= texts


def test_event_loop_stays_responsive_while_an_msd_runs(window, qtbot, tmp_path):
    from PySide6.QtCore import QTimer
    v = _view(window, _job(tmp_path / "job", frames=400, n=900))
    _wait_frame(qtbot, v)
    v.add_modifier("MSD")
    j = v.selected
    v.replace_modifier(j, type(v.pipeline.modifiers[j])(origin_every=1, max_lag=300))
    ticks = []
    t = QTimer()
    t.setInterval(20)
    t.timeout.connect(lambda: ticks.append(time.perf_counter()))
    t.start()
    t0 = time.perf_counter()
    v.compute(j)
    assert j in v.running and v.cards[j].status.text().startswith("Computing")
    qtbot.waitUntil(lambda: j not in v.running, timeout=120000)
    t.stop()
    took = time.perf_counter() - t0
    assert v.pipeline.cached_results(j) is not None and v.cards[j].status.text().startswith("Done")
    assert took > 0.3, "the MSD finished too fast to test responsiveness"
    print(f"\nMSD {took:.2f} s, {len(ticks)} ticks of 20 ms, longest gap {np.diff([t0] + ticks).max() * 1000:.0f} ms")
    gaps = np.diff([t0] + ticks)
    assert len(ticks) >= took / 0.02 * 0.5                 # the timer kept firing at least half as often as asked
    assert gaps.max() < 0.5                                 # and was never blocked for long
    assert v.table_pick.currentText() == "msd" and v.table.rowCount() > 0


def test_cancel_stops_a_computation(window, qtbot, tmp_path):
    v = _view(window, _job(tmp_path / "job", frames=400, n=900))
    _wait_frame(qtbot, v)
    v.add_modifier("MSD")
    j = v.selected
    v.replace_modifier(j, type(v.pipeline.modifiers[j])(origin_every=1, max_lag=399))
    v.compute(j)
    assert v.cancel_btn.isEnabled()
    v.cancel(j)
    qtbot.waitUntil(lambda: j not in v.running, timeout=60000)
    assert v.pipeline.cached_results(j) is None
    assert v.cards[j].status.text() == "Cancelled" and "Cancelled" in v.dens.text()
    title = v.pipeline.modifiers[j].title           # its own entry: a frame load may finish after it (CI 2026-12-03)
    assert [o for n, o in window.tasks.history if n == title][-1] == "cancelled"
    assert v.compute_btn.isEnabled()                             # it can be computed again


def test_an_edit_recomputes_only_from_that_modifier_down(window, qtbot, tmp_path):
    from molforge.core.analysis.pipeline import ComputeProperty, Coordination, Select
    v = _view(window, _job(tmp_path / "job"))
    _wait_frame(qtbot, v)
    pl = v.pipeline
    pl.modifiers[:0] = [Select(expression="type == 1"), ComputeProperty(name="r", expression="sqrt(x**2 + y**2)"),
                        Coordination(cutoff=3.0, by="type")]
    v._edited(0)
    _wait_frame(qtbot, v)
    base = pl.evaluations
    assert pl.frame(0).particles["coordination"].sum() > 0
    v.select(2)                                             # Coordination: change its cutoff in the form
    kind, w = v.form.fields["cutoff"]
    w.setValue(3.5)
    _wait_frame(qtbot, v)
    assert pl.evaluations == base + 1                       # only Coordination ran again
    assert v.cards[0].status.text().startswith("Cached") and v.cards[2].status.text().startswith("Done")
    v.select(0)                                             # the first modifier: everything below it again
    kind, w = v.form.fields["expression"]
    w.setText("type == 2")
    w.editingFinished.emit()
    _wait_frame(qtbot, v)
    assert pl.evaluations == base + 4
    # the selection's results: the per-frame attribute it added
    v.select(2)
    assert "mean coordination" in v.dens.text()
    # an invalid value is refused inline and changes nothing
    v.select(0)
    v.add_modifier("Clusters")
    kind, w = v.form.fields["cutoff"]
    assert kind == "float"


def test_a_modifier_error_shows_on_its_card(window, qtbot, tmp_path):
    from molforge.core.analysis.pipeline import Clusters
    v = _view(window, _job(tmp_path / "job"))
    _wait_frame(qtbot, v)
    v.pipeline.modifiers.insert(0, Clusters(mode="bonds"))      # a dump without bonds
    v._edited(0)
    _wait_frame(qtbot, v)
    assert v.cards[0].status.text() == "Error" and "no bonds" in v.cards[0].toolTip()
    assert "no bonds" in v.pipeline_note.text()
    assert v.frame_done and "frame 1/40" in v.frame_lab.text()  # the frame still shows (before the error)


def test_turning_a_modifier_off_passes_its_input_through(window, qtbot, tmp_path):
    from molforge.core.analysis.pipeline import ComputeProperty
    v = _view(window, _job(tmp_path / "job"))
    _wait_frame(qtbot, v)
    v.pipeline.modifiers.insert(0, ComputeProperty(name="r", expression="x"))
    v._edited(0)
    _wait_frame(qtbot, v)
    assert "r" in v._frame.particles
    v.cards[0].switch.setChecked(False)
    _wait_frame(qtbot, v)
    assert "r" not in v._frame.particles and v.cards[0].status.text() == "Off"


def test_a_project_made_before_phase_4_opens(window, qtbot, tmp_path, has_git):
    """A project with fetched results and no analysis/ folder: the job opens, nothing is saved yet, and saving a
    pipeline writes analysis/analysis_<name>.py that opens again."""
    from molforge.core.project import Project
    proj = Project.create(tmp_path / "old", "old")
    assert not (proj.root / "analysis").exists() or not any((proj.root / "analysis").iterdir())
    res = _job(proj.root / "results" / "20261120-101010-abcdef")
    window.state.set_project(proj)
    v = _view(window, res)
    _wait_frame(qtbot, v)
    v._fill_saved_menu()
    assert [a.text() for a in v.saved_menu.actions()] == ["No saved pipelines"]
    assert v.pipeline.source.dump[0].startswith("results/")              # stored relative to the project
    v.add_modifier("RDF")
    p = v.save_pipeline("density_rdf")
    assert p == proj.root / "analysis" / "analysis_density_rdf.py" and p.exists()
    v.reset()
    v.open_saved("density_rdf")
    assert [type(m).__name__ for m in v.pipeline.modifiers] == ["ThermoSeries", "RDF"]
    assert len(v.pipeline) == 40


def test_export_writes_csv_with_provenance(window, qtbot, tmp_path, has_git):
    from molforge.core.analysis.pipeline import export
    from molforge.core.project import Project
    proj = Project.create(tmp_path / "p", "p")
    window.state.set_project(proj)
    v = _view(window, _job(proj.root / "results" / "job1"))
    _wait_frame(qtbot, v)
    v.add_modifier("Coordination")
    _wait_frame(qtbot, v)
    out = v.export()
    names = sorted(p.name for p in out)
    assert any(n.endswith("ThermoSeries_thermo.csv") for n in names) and any(n.endswith(".png") for n in names)
    csv = next(p for p in out if p.name.endswith("ThermoSeries_thermo.csv"))
    comments, cols = export.read_csv(csv)
    assert "Density" in cols and any("pipeline" in c for c in comments)
    assert csv.parent == proj.root / "analysis" / "exports" / "job1"
    assert "Wrote" in v.export_status.text()


def test_density_and_thermo_preset_and_the_free_volume_preset(window, qtbot, tmp_path):
    v = _view(window, _job(tmp_path / "job"))
    _wait_frame(qtbot, v)
    v.apply_preset("Density and thermo")
    assert type(v.pipeline.source).__name__ == "LogSource"
    assert v.pipeline.modifiers[0].columns == ["Density", "Temp", "Press"]
    assert "final" in v.dens.text()
    v.apply_preset("Free volume against T")                     # not a Tg run
    assert "not a Tg run" in v.export_status.text()


def _tg_job(folder: Path, snapshots: bool) -> Path:
    """A cooling scan of three temperatures (2 ps each at 1 fs), with its tg_density.dat, and atom snapshots every
    0.5 ps when asked: three carbon atoms in a 10 Å box, one more sphere at each lower temperature."""
    from molforge.core.protocol.property_stages import CoolScan
    from tests.analysis_frames import write_dump
    folder.mkdir(parents=True)
    st = CoolScan(id="s2", params={"T_high": 500.0, "T_low": 300.0, "step": 100.0, "ps_per_step": 2.0,
                                   "avg_ps": 0.5, "dump_ps": 0.5 if snapshots else 0.0})
    lines = ["read_data       data.x", '#== stage 2: cool_scan "Cooling scan"'] + st.body({"units": "real"}) + \
        ["#== end stage 2"]
    (folder / "in.protocol").write_text("\n".join(lines) + "\n")
    rows = [(s, 500.0 - 100.0 * ((s - 1) // 2000), 1.0 + 0.01 * ((s - 1) // 2000)) for s in range(500, 6001, 500)]
    np.savetxt(folder / "tg_density.dat", rows, header="TimeStep c_thermo_temp v_s2_rho")
    if snapshots:
        frames = []
        for s in range(0, 6001, 500):
            k = max(0, (s - 1) // 2000)
            pos = np.array([[2.0, 2.0, 2.0], [7.0, 7.0, 7.0], [2.0, 7.0, 2.0]])[: k + 1]
            frames.append((s, pos, np.ones(len(pos), int), 10.0))
        write_dump(folder / "tg.lammpstrj", frames)
    return folder


def test_free_volume_against_T(tmp_path):
    from molforge.core.analysis.pipeline import PresetError, preset
    with pytest.raises(PresetError, match="dump_ps"):
        preset("Free volume against T", _tg_job(tmp_path / "none", False))
    job = _tg_job(tmp_path / "tg", True)
    assert "dump            s2_traj all custom ${s2_dump_ps_n} tg.lammpstrj" in (job / "in.protocol").read_text()
    pl = preset("Free volume against T", job)
    # the dump has no element column and no data file: give the frames carbon
    from molforge.core.analysis.pipeline import Pipeline
    from tests.test_analysis_network import Frames
    frs = []
    for i in range(len(pl)):
        f = pl.source.frame(i)
        f.set("element", np.array(["C"] * f.n_atoms, dtype=object))
        frs.append(f)
    pl2 = Pipeline(Frames(frs), pl.modifiers[:1])
    g = pl2.results(0)["ffv_groups"].columns
    assert g["T"].tolist() == [500.0, 400.0, 300.0] and g["frames"].tolist() == [2, 2, 2]
    one = 1 - 4 / 3 * np.pi * 1.7 ** 3 / 1000
    assert g["ffv"] == pytest.approx([one, 2 * one - 1, 3 * one - 2], rel=3e-3)   # 1, 2, 3 spheres
    d = Pipeline(pl.source, pl.modifiers[1:]).results(0)["density_T"].columns
    assert d["T"].tolist() == [500.0, 400.0, 300.0]
    assert d["density"] == pytest.approx([1.0, 1.01, 1.02])


def test_cool_scan_without_snapshots_writes_the_same_script():
    """The new snapshot setting (off by default) leaves existing Tg scripts unchanged and parses back."""
    from molforge.core.protocol.property_stages import CoolScan
    a = CoolScan(id="s2")
    assert not any("dump_ps" in ln or "tg.lammpstrj" in ln for ln in a.body({}))
    b = CoolScan(id="s2", params={"dump_ps": 20.0})
    body = b.body({})
    back = CoolScan.from_block(2, "s2", "Cooling scan", body, {})
    assert back is not None and back.params["dump_ps"] == 20.0
