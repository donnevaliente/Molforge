"""QM hand-off in the window (Phase 5.3): Import QM Result, Export to QM (here, and as a bundle), regions of the box
and of an Analyze frame."""
import gzip
import shutil
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("PySide6")
pytestmark = pytest.mark.gui

FIX = Path(__file__).parent / "fixtures"


@pytest.fixture
def window(qtbot, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    monkeypatch.setenv("MOLFORGE_HOME", str(tmp_path / "home"))
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    w.open_path(tmp_path / "proj", create=True)
    return w


def test_import_qm_result_shows_it_and_writes_a_training_set(window, qtbot, tmp_path):
    d = window.import_qm_result(str(FIX / "qm" / "g16_dvb_gopt.out.gz"))
    qtbot.addWidget(d)
    from PySide6.QtWidgets import QPlainTextEdit
    assert "5 geometries" in d.findChild(QPlainTextEdit).toPlainText()
    assert d.result.n_atoms == 20 and len(d.result.steps) == 5 and d.train_btn.isEnabled()
    d.save_training(str(tmp_path / "t.extxyz"))
    assert "5 frames written" in d.msg.text()
    assert window.state.project.path("qm", "g16_dvb_gopt.json").exists()
    d.open_btn.click()
    assert window.state.molecule is not None and window.state.molecule.n_atoms == 20


def _data(path: Path, tmp: Path):
    from molforge.core.io.lammps_data import read_data
    q = tmp / path.stem
    q.write_bytes(gzip.open(path).read())
    return read_data(q)


def test_a_box_region_goes_to_a_cluster_bundle(window, qtbot, tmp_path):
    from molforge.core.io.lammps_data import read_data
    from molforge.core.qm.region import reacted_atoms
    from molforge.core.remote.profile import ClusterProfile
    ClusterProfile(alias="mycluster", host="login.hpc.example.edu", user="you", scheduler="slurm",
                   workdir="/work/you/molforge", qm_setup=["module load orca/6.0.1"],
                   partitions=[{"name": "workq", "default": True}]).save()
    after = _data(FIX / "eventlog_cure" / "out.data.gz", tmp_path)
    site = reacted_atoms(read_data(FIX / "eventlog_cure" / "data.in"), after)[0]
    window.state.box = after

    def configure(d):
        d.kind.setCurrentIndex(d.kind.findData("opt"))
        d.level.setCurrentIndex(d.level.findData("r2scan"))
        d.cluster.setChecked(True)
        d.ntasks.setValue(8)
        d.wall.setValue(60)
        assert not d.go.isEnabled() and "allocation" in d.msg.text()          # no account: refused
        d.account.setText("hpc_alloc_B")
    d = window.export_box_region_to_qm(accept=True, centre=list(site), radius=4.0, configure=configure)
    assert d.go.text() == "Write Bundle" and d.charge.value() == 0
    qtbot.waitUntil(lambda: getattr(window, "last_qm_bundle", None) is not None, timeout=20000)
    b = window.last_qm_bundle
    readme = (b["folder"] / "README.txt").read_text()
    assert "hpc_alloc_B" in readme and "at most 8.0 SU" in readme and "r2SCAN-3c TightSCF Opt" in readme
    assert "region of the box around atoms" in readme
    inp = (b["folder"] / "job.inp").read_text()
    assert "* xyz 0 1" in inp and "%pal nprocs 8 end" in inp


@pytest.mark.orca
def test_export_the_molecule_to_qm_here(window, qtbot):
    from molforge.core.build.rdkit_bridge import from_smiles
    window.state.set_molecule(from_smiles("O", "water"))

    def configure(d):
        d.kind.setCurrentIndex(d.kind.findData("engrad"))
        d.cores.setValue(2)
    window.export_molecule_to_qm(accept=True, configure=configure)
    qtbot.waitUntil(lambda: getattr(window, "qm_result_dialog", None) is not None, timeout=120000)
    r = window.qm_result_dialog.result
    assert r.normal and r.energy == pytest.approx(-76.0, abs=0.1) and r.gradient is not None
    assert list(window.state.project.path("qm").glob("water-engrad-*.json"))


def test_a_region_of_an_analysis_frame(window, qtbot, tmp_path):
    job = tmp_path / "job"
    job.mkdir()
    shutil.copy(FIX / "eventlog_cure" / "data.in", job / "data.in")
    (job / "dump.nc1.lammpstrj").write_bytes(gzip.open(FIX / "netcdf" / "dump.nc1.lammpstrj.gz").read())
    A = window.views[4]
    A.load(job)
    qtbot.waitUntil(lambda: A.frame_done, timeout=20000)
    fr = A.pipeline.frame(A.frame_index)
    if "element" not in fr.particles:
        pytest.skip("this job's frames carry no elements")
    d = window.export_frame_region_to_qm(accept=False, radius=3.0)
    assert d is not None
    d.centre.setText("1")
    d.update_preview()
    assert d.region is not None and d.region.charge == 0, d.preview.text()
    assert np.allclose(d.region.system.positions[0], fr.positions[0])
