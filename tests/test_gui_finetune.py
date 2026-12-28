"""MACE fine-tuning in the window (Phase 5.4): Fine-Tune MACE Model, Import Fine-Tuned Model, Sample and Label Box
Regions."""
import gzip
from pathlib import Path

import pytest

pytest.importorskip("PySide6")
pytestmark = pytest.mark.gui

from tests.test_finetune import _Pot, _result  # noqa: E402

FIX = Path(__file__).parent / "fixtures"


@pytest.fixture
def window(qtbot, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QApplication

    from molforge.core import potentials
    from molforge.core.potentials import library
    from molforge.core.remote.profile import ClusterProfile
    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    monkeypatch.setenv("MOLFORGE_HOME", str(tmp_path / "home"))
    model = tmp_path / "foundation.model"
    model.write_bytes(b"stand-in")
    pot = _Pot(model)
    monkeypatch.setattr(library, "get", lambda sha, missing_ok=False: pot)
    monkeypatch.setattr(library, "list_all", lambda: [pot])
    monkeypatch.setattr(potentials, "list_all", lambda: [pot])
    ClusterProfile(alias="mycluster", host="login.hpc.example.edu", user="you", scheduler="slurm",
                   workdir="/work/you/molforge", su_per_gpu_hour=64.0,
                   partitions=[{"name": "gpu"}], gpu_partitions=["gpu"]).save()
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    w.open_path(tmp_path / "proj", create=True)
    return w


def test_fine_tune_dialog_checks_the_data_and_writes_the_bundle(window, qtbot):
    proj = window.state.project
    for k in range(10):
        _result(f"s{k:03d}/job.out", seed=k).save(proj.path("qm", "labels", f"s{k:03d}.json"))
    _result("other/job.out", "B3LYP D3BJ def2-TZVP EnGrad", seed=50).save(proj.path("qm", "other.json"))
    d = window.finetune_model(accept=False)
    qtbot.addWidget(d)
    assert d.data.count() == 11 and not d.go.isEnabled()
    assert "different levels of theory" in d.data_msg.text()
    from PySide6.QtCore import Qt
    for k in range(d.data.count()):                           # untick the B3LYP result
        it = d.data.item(k)
        if "B3LYP" in it.text():
            it.setCheckState(Qt.CheckState.Unchecked)
    assert "30 frames" in d.data_msg.text() and "allocation" in d.msg.text() and not d.go.isEnabled()

    def configure(dd):
        for k in range(dd.data.count()):
            if "B3LYP" in dd.data.item(k).text():
                dd.data.item(k).setCheckState(Qt.CheckState.Unchecked)
        dd.account.setText("hpc_alloc_B")
        dd.seeds.setText("1, 2")
        dd.name.setText("gui")
    d2 = window.finetune_model(accept=True, configure=configure)
    qtbot.addWidget(d2)
    qtbot.waitUntil(lambda: getattr(window, "last_finetune_bundle", None) is not None, timeout=20000)
    b = window.last_finetune_bundle
    assert (b["folder"] / "seed_2" / "job.slurm").exists() and "hpc_alloc_B" in (b["folder"] / "README.txt").read_text()
    assert proj.path("finetune", "gui", "data", "train.xyz").exists()


def test_the_import_window_shows_logged_and_recomputed_errors(window, qtbot):
    from molforge.gui.views.finetune import FineTuneImportDialog
    out = {"id": "ft-x", "problems": ["seed 2 did not finish: no exit code 0"],
           "seeds": [{"seed": 1, "logged": {"Default_Default_Default": {"rmse_e_mev_atom": 39.0, "rmse_f_mev_a": 55.5,
                                                                        "rel_f_pct": 6.63}},
                      "here": {"rmse_e_mev_atom": 38.996, "rmse_f_mev_a": 55.524, "rel_f_pct": 6.631, "frames": 3}},
                     {"seed": 2, "problem": "seed 2 did not finish: no exit code 0"}]}
    d = FineTuneImportDialog(out, window)
    qtbot.addWidget(d)
    row = [d.table.item(0, c).text() for c in range(6)]
    assert row == ["1", "39.0", "39.00", "55.5", "55.52", "yes"]
    assert d.table.item(1, 5).text().startswith("seed 2 did not finish")


def test_sample_and_label_box_regions(window, qtbot, tmp_path):
    from molforge.core.io.lammps_data import read_data
    q = tmp_path / "out.data"
    q.write_bytes(gzip.open(FIX / "eventlog_cure" / "out.data.gz").read())
    window.state.box = read_data(q)
    d = window.label_box_regions(n=4, radius=3.0, accept=False)
    qtbot.addWidget(d)
    assert d.several == 4 and d.kind.currentData() == "engrad" and not d.kind.isEnabled()
    assert not d.population.isChecked() and "4 regions" in d.windowTitle() + d.findChildren(type(d.msg))[0].text()
