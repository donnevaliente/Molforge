"""ADR-0050 step A5: a run's frames for a fine-tune, picked by a rule, as extended XYZ with charge and spin."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from molforge.core.analysis.pipeline import DumpSource, Pipeline
from molforge.core.analysis.pipeline.frames_out import FramePick, export_frames, run_labels


def _job(folder: Path, frames: int = 30, chain: dict | None = None) -> Path:
    """A job folder with a dump of 4 water molecules that carries element names (as MolForge's stages write it)."""
    folder.mkdir(parents=True, exist_ok=True)
    w = np.array([[0.0, 0.0, 0.0], [0.9572, 0.0, 0.0], [-0.24, 0.9266, 0.0]])
    pos = np.vstack([w + [2.0 + 4 * k, 3.0, 3.0] for k in range(4)])
    lines = []
    for f in range(frames):
        lines += ["ITEM: TIMESTEP", str(f * 500), "ITEM: NUMBER OF ATOMS", str(len(pos)), "ITEM: BOX BOUNDS pp pp pp",
                  "0 16", "0 16", "0 16", "ITEM: ATOMS id type element x y z"]
        for a, p in enumerate(pos + 0.01 * f):
            el = "O" if a % 3 == 0 else "H"
            lines.append(f"{a + 1} {1 if el == 'O' else 2} {el} {p[0]:.5f} {p[1]:.5f} {p[2]:.5f}")
    (folder / "dump.s2.lammpstrj").write_text("\n".join(lines) + "\n", encoding="utf-8")
    if chain is not None:
        (folder / "fc_chain.json").write_text(json.dumps(chain), encoding="utf-8")
    return folder


CHAIN = {"options": {"task": "omol", "charge": -1, "spin": 2}, "potential": "uma-s-1p2p1",
         "checkpoint_sha256": "e" * 64}


def test_the_rules_pick_frames_reproducibly():
    assert FramePick("every", every=10).indices(35) == [0, 10, 20, 30]
    assert FramePick("count", count=5).indices(101) == [0, 25, 50, 75, 100]
    assert FramePick("count", count=3, start=50).indices(101) == [50, 75, 100]
    assert FramePick("count", count=500).indices(20) == list(range(20))
    r = FramePick("random", count=7, seed=3)
    assert r.indices(200) == r.indices(200) and len(set(r.indices(200))) == 7
    assert r.indices(200) != FramePick("random", count=7, seed=4).indices(200)
    with pytest.raises(ValueError, match="no frames"):
        FramePick(start=40).indices(30)
    with pytest.raises(ValueError, match="one of"):
        FramePick("all").indices(30)


def test_frames_carry_charge_spin_and_where_they_came_from(tmp_path):
    from ase.io import read
    job = _job(tmp_path / "job1", chain=CHAIN)
    assert run_labels(job)["charge"] == -1 and run_labels(tmp_path) == {}
    pl = Pipeline(DumpSource(job / "dump.s2.lammpstrj"), [])
    rec = export_frames(pl, tmp_path / "out" / "f.extxyz", FramePick("every", every=10))
    got = read(tmp_path / "out" / "f.extxyz", index=":")
    assert len(got) == 3 and got[0].get_chemical_formula() == "H8O4" and got[0].pbc.all()
    i = got[1].info
    assert (i["charge"], i["spin"], i["molforge_task"], i["molforge_potential"]) == (-1, 2, "omol", "uma-s-1p2p1")
    assert (i["molforge_frame"], i["molforge_step"], i["molforge_run"]) == (10, 5000, "job1")
    assert np.allclose(got[1].positions[0], [2.1, 3.1, 3.1])
    assert rec["origin"] == {"charge": "run (fc_chain.json)", "spin": "run (fc_chain.json)",
                             "task": "run (fc_chain.json)"}
    saved = json.loads((tmp_path / "out" / "f.extxyz.json").read_text())
    assert saved["rule"]["mode"] == "every" and [f["frame"] for f in saved["frames"]] == [0, 10, 20]
    assert "energy" not in i and "forces" not in got[0].arrays          # for labelling, not training


def test_without_a_fairchem_chain_charge_and_spin_are_given_or_labelled_defaults(tmp_path):
    from ase.io import read
    job = _job(tmp_path / "gaff")
    pl = Pipeline(DumpSource(job / "dump.s2.lammpstrj"), [])
    rec = export_frames(pl, tmp_path / "a.extxyz", FramePick("count", count=2))
    assert (rec["charge"], rec["spin"]) == (0, 1) and rec["origin"]["charge"].startswith("default")
    rec = export_frames(pl, tmp_path / "b.extxyz", FramePick("count", count=2), charge=1, spin=2)
    assert rec["origin"] == {"charge": "given", "spin": "given"}
    assert read(tmp_path / "b.extxyz", index=0).info["charge"] == 1


def test_the_cli_writes_frames_into_the_job_s_results(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    job = _job(tmp_path / "job2", chain=CHAIN)
    r = CliRunner().invoke(app, ["frames", str(job), "--rule", "random", "--count", "4", "--seed", "1",
                                 "--frames", "5:"])
    assert r.exit_code == 0, r.output
    assert "4 of 30 frames (random" in r.output and "charge -1 (run (fc_chain.json))" in r.output
    rec = json.loads((job / "results" / "frames" / "job2_frames.extxyz.json").read_text())
    assert all(f["frame"] >= 5 for f in rec["frames"]) and rec["potential"] == "uma-s-1p2p1"


def test_analyze_exports_frames_from_its_dialog(qtbot, tmp_path):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    from molforge.gui.views.analyze import ExportFramesDialog
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    v = w.views[4]
    w.set_module(4)
    job = _job(tmp_path / "job3", chain=CHAIN)
    v.load(job)
    qtbot.waitUntil(lambda: v.frame_done, timeout=20000)
    assert v.frames_btn.isEnabled()
    dlg = ExportFramesDialog(v, len(v.pipeline), {"charge": -1, "spin": 2, "from": "fc_chain.json"})
    dlg.rule.setCurrentText("count")
    dlg.count.setValue(3)
    assert not dlg.every.isEnabled() and dlg.count.isEnabled()
    rule, charge, spin = dlg.values()
    assert (charge, spin) == (None, None)                    # the run's own: recorded as the run's
    v.export_frames(dialog=dlg)
    qtbot.waitUntil(lambda: "Wrote" in v.export_status.text(), timeout=20000)
    assert "Wrote 3 frames" in v.export_status.text() and "charge -1, spin 2" in v.export_status.text()
