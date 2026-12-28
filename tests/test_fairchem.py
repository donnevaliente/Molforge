"""ADR-0050 step A2: fairchem checkpoints (UMA) in the Potential Manager, run locally through fairchem-core's ASE
calculator in the fairchem environment. The checkpoint is a tiny random-weights model made by
scripts/make_tiny_fairchem_checkpoint.py (UMA's weights are gated): it checks reading, the task, charge and spin
plumbing and that MolForge's run gives what fairchem gives, not any physics."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from molforge.core import tools

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def lib(tmp_path, monkeypatch):
    monkeypatch.setenv("MOLFORGE_POTENTIAL_DIR", str(tmp_path / "potentials"))
    from molforge.core import potentials
    return potentials


@pytest.fixture(scope="module")
def tiny_checkpoint(tmp_path_factory) -> Path:
    if not tools.fairchem().ok:
        pytest.skip("the fairchem environment is not installed (bootstrap_tools.py fairchem)")
    out = tmp_path_factory.mktemp("fairchem") / "tiny_uma.pt"
    r = tools.run([tools.fairchem().require(), "-I", ROOT / "scripts" / "make_tiny_fairchem_checkpoint.py", out],
                  timeout=600)
    assert r.returncode == 0 and out.is_file(), r.stderr[-2000:]
    return out


def _water():
    from molforge.core.build.rdkit_bridge import from_smiles
    return from_smiles("O", "water")


def test_a_pt_file_is_a_fairchem_checkpoint_and_has_no_pair_style(tmp_path):
    from molforge.core.potentials import KINDS, PotentialError, guess_kind
    from molforge.core.potentials.library import Potential
    f = tmp_path / "uma-s-1p1.pt"
    f.write_bytes(b"")
    assert guess_kind([f]).name == "fairchem"
    with pytest.raises(PotentialError, match="one .pt file"):
        KINDS["fairchem"].classify([f, f])
    pot = Potential("0" * 64, "fairchem", "uma", {"file": f.name}, ["H", "O"], "metal", 6.0)
    lines = KINDS["fairchem"].pair_lines(pot, ["H", "O"], lambda r: f.name)     # comments only: lmp_fc adds the forces
    from molforge.core.potentials.kinds import LMP_FC_MARK
    assert lines[0] == LMP_FC_MARK and all(ln.startswith("#") for ln in lines)


def test_task_charge_and_spin_are_checked_and_untrained_stress_is_refused():
    from molforge.core.potentials import PotentialError
    from molforge.core.potentials.ase_run import fairchem_options
    from molforge.core.potentials.library import Potential
    pot = Potential("0" * 64, "fairchem", "uma", {"file": "u.pt"}, ["H", "O"], "metal", 6.0,
                    extra={"datasets": ["omat", "omol"], "trained": {"omol": ["energy", "forces"],
                                                                      "omat": ["energy", "forces", "stress"]}})
    assert fairchem_options(pot, None, "single", {}) == {"task": "omol", "charge": 0, "spin": 1}
    assert fairchem_options(pot, {"task": "omol", "charge": -1, "spin": 2}, "md", {"ensemble": "nvt"})["charge"] == -1
    assert fairchem_options(pot, {"task": "omat"}, "md", {"ensemble": "npt"})["task"] == "omat"
    with pytest.raises(PotentialError, match="no trained stress"):
        fairchem_options(pot, {"task": "omol"}, "md", {"ensemble": "npt"})
    with pytest.raises(PotentialError, match="no trained stress"):
        fairchem_options(pot, None, "relax", {"cell": True})
    with pytest.raises(PotentialError, match="at least 1"):
        fairchem_options(pot, {"spin": 0}, "single", {})
    with pytest.raises(PotentialError, match="integers"):
        fairchem_options(pot, {"charge": 0.5}, "single", {})
    with pytest.raises(PotentialError, match="no task 'oc20'"):
        fairchem_options(pot, {"task": "oc20"}, "single", {})
    two = Potential("0" * 64, "fairchem", "x", {"file": "x.pt"}, ["H"], extra={"datasets": ["oc20", "omat"]})
    with pytest.raises(PotentialError, match="choose its task"):
        fairchem_options(two, None, "single", {})


@pytest.mark.fairchem
def test_a_checkpoint_is_read_with_its_trained_and_served_tasks(lib, tiny_checkpoint):
    from molforge.core import trust
    with pytest.raises(trust.Untrusted):                # a pickle runs code when loaded: never read unasked (ADR-0056)
        lib.add(tiny_checkpoint, licence="test model, no licence")
    pot = lib.add(tiny_checkpoint, licence="test model, no licence", trust=True)
    assert trust.is_trusted(trust.sha256_file(tiny_checkpoint))
    assert pot.kind == "fairchem" and pot.cutoff == 6.0 and pot.units == "metal"
    assert len(pot.elements) == 99 and pot.elements[0] == "H" and pot.elements[-1] == "Es"
    x = pot.extra
    assert x["model_id"] == "molforge-tiny-test" and x["datasets"] == ["omat", "omol"] and not x["direct_forces"]
    assert sorted(x["trained"]["omol"]) == ["energy", "forces"] and "stress" in x["trained"]["omat"]
    assert "stress" in x["served"]["omol"]          # added by fairchem (auto_add_default_untrained_tasks)
    assert any("omol: energy, forces trained, stress untrained" in n for n in pot.notes)


@pytest.mark.fairchem
def test_molforge_s_single_point_is_fairchem_s(lib, tiny_checkpoint, tmp_path):
    """The run MolForge writes and reads back gives the energy and forces fairchem's own calculator gives for the
    same structure, task, charge and spin (the local half of the A2 gate, on the tiny model)."""
    from molforge.core.potentials.ase_run import run
    pot = lib.add(tiny_checkpoint, trust=True)
    w = _water()
    r = run(w, pot, "single", device="cpu", model={"task": "omol", "charge": 0, "spin": 1}, workdir=tmp_path / "mf")
    rec = json.loads((tmp_path / "mf" / "run.json").read_text(encoding="utf-8"))
    assert rec["fairchem"] == {"task": "omol", "charge": 0, "spin": 1, "inference_settings": "single_point"}
    assert rec["engine"] == "ASE (local, fairchem environment)" and rec["dtype"] == "float32"
    assert rec["result"]["versions"]["fairchem-core"] == "2.27.0"
    direct = tmp_path / "direct.py"
    direct.write_text(
        "import json, sys\nfrom ase.io import read\n"
        "from fairchem.core.calculate.ase_calculator import FAIRChemCalculator\n"
        "from fairchem.core.units.mlip_unit import load_predict_unit\n"
        "a = read(sys.argv[2]); a.info.update(charge=0, spin=1)\n"
        "a.calc = FAIRChemCalculator(load_predict_unit(sys.argv[1], inference_settings='single_point', "
        "device='cpu'), task_name='omol')\n"
        "print(json.dumps({'e': float(a.get_potential_energy()), 'f': a.get_forces().tolist()}))\n",
        encoding="utf-8")
    d = tools.run([tools.fairchem().require(), "-I", direct, pot.path("file"), tmp_path / "mf" / "input.extxyz"],
                  timeout=600)
    ref = json.loads(d.stdout.strip().splitlines()[-1])
    assert r.energy_eV == pytest.approx(ref["e"], abs=1e-6)
    got = json.loads((tmp_path / "mf" / "result.json").read_text(encoding="utf-8"))["forces_eV_A"]
    assert np.asarray(got).ravel() == pytest.approx(np.asarray(ref["f"]).ravel(), abs=1e-6)


@pytest.mark.fairchem
def test_short_nvt_runs_and_the_charge_reaches_the_model(lib, tiny_checkpoint, tmp_path):
    from molforge.core.potentials import PotentialError
    from molforge.core.potentials.ase_run import run
    pot = lib.add(tiny_checkpoint, trust=True)
    w = _water()
    md = run(w, pot, "md", device="cpu", params={"ensemble": "nvt", "T": 300, "steps": 4, "every": 2},
             model={"charge": 0, "spin": 1}, workdir=tmp_path / "md")
    assert [row["step"] for row in md.rows] == [0, 2, 4] and md.final is not None
    cation = run(w, pot, "single", device="cpu", model={"charge": 1, "spin": 2}, workdir=tmp_path / "cation")
    assert json.loads((tmp_path / "cation" / "job.json").read_text())["fairchem"] == {"task": "omol", "charge": 1,
                                                                                       "spin": 2}
    assert cation.record["fairchem"]["charge"] == 1
    with pytest.raises(PotentialError, match="no trained stress"):
        run(w, pot, "md", device="cpu", params={"ensemble": "npt"}, workdir=tmp_path / "npt")


@pytest.mark.gui
@pytest.mark.fairchem
def test_the_manager_imports_a_checkpoint_and_runs_it_with_a_charge(qtbot, tmp_path, monkeypatch, tiny_checkpoint):
    """The Potential Manager asks a checkpoint's licence (the file does not state it); Run Here offers the model's
    tasks, the total charge and the spin multiplicity, and passes them to the run."""
    monkeypatch.setenv("MOLFORGE_POTENTIAL_DIR", str(tmp_path / "potentials"))
    from PySide6.QtWidgets import QApplication, QInputDialog

    from molforge.core.ff import plugins
    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    from molforge.gui.views.potentials import AseRunDialog, PotentialManagerDialog, run_here
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    asked = []

    def text(parent, title, lab, text=""):
        asked.append((title, text))
        return text, True
    monkeypatch.setattr(QInputDialog, "getText", staticmethod(text))
    from molforge.core import trust
    from molforge.gui.widgets import trust_dialog

    def yes(parent, err):
        asked.append(("trust", err.kind))
        trust.add(err.kind, err.sha, err.path, "approved by the user")
        return True
    monkeypatch.setattr(trust_dialog, "ask_trust", yes)
    dlg = PotentialManagerDialog(w.tasks, w)
    pot = dlg.import_files([str(tiny_checkpoint)])
    assert pot is not None and pot.kind == "fairchem" and pot.licence == PotentialManagerDialog.FAIRCHEM_LICENCE
    assert asked == [("Checkpoint Licence", PotentialManagerDialog.FAIRCHEM_LICENCE), ("trust", "model")]
    water = _water()
    plugins.get("potential").assign(water, pot)
    d = AseRunDialog(water, pot, w)
    assert [d.fc_task.itemData(i) for i in range(d.fc_task.count())] == ["omat", "omol"]
    assert d.fc_task.currentData() == "omol" and d.spin.value() == 1 and d.charge.isEnabled()
    d.fc_task.setCurrentIndex(0)
    assert not d.charge.isEnabled()                     # charge and spin are the omol task's only
    d.fc_task.setCurrentIndex(1)
    d.charge.setValue(-1)
    d.spin.setValue(2)
    d.device.setCurrentIndex(1)                         # CPU
    v = d.values()
    assert v["model"] == {"task": "omol", "charge": -1, "spin": 2} and v["device"] == "cpu"
    w.state.set_molecule(water)
    msgs = []
    run_here(w, w.state, w.tasks, dlg.status, msgs.append, v)
    qtbot.waitUntil(lambda: not w.tasks.running, timeout=600000)
    assert msgs and msgs[-1].startswith("single: E = ")


DATA_W = """water box

6 atoms
2 atom types

0 6 xlo xhi
0 6 ylo yhi
0 6 zlo zhi

Atom Type Labels

1 O
2 H

Masses

1 15.999  # O
2 1.008  # H

Atoms  # atomic

1 1 1.0 1.0 1.0
2 2 1.96 1.0 1.0
3 2 0.76 1.93 1.0
4 1 4.0 4.0 4.0
5 2 4.96 4.0 4.0
6 2 3.76 4.93 4.0
"""


@pytest.mark.slow
def test_a_protocol_runs_as_lmp_fc_stages_with_this_pc_s_lammps(tiny_checkpoint, tmp_path):
    """ADR-0050 step A3, locally: a minimisation and two NVT stages on the tiny model, written by fc_chain and run by
    the job's driver with fairchem-lammps' lmp_fc (a separate program) on this PC's LAMMPS. The first MD stage starts
    at the minimisation's final energy (ASE and lmp_fc agree), the state passes by restart, and log.lammps joins the
    stages. Several minutes (each step loads torch and the model)."""
    import json
    import os
    import shutil
    import subprocess
    from types import SimpleNamespace

    from molforge.core.potentials import fc_chain
    from molforge.core.protocol.script import Protocol, Settings
    from molforge.core.protocol.stages import RawBlock
    env_dir = tools.fairchem().require().parent
    lmp_fc = env_dir / "Scripts" / "lmp_fc.exe" if os.name == "nt" else env_dir / "lmp_fc"
    lpy = tools.lammps_python_dir()
    if not lmp_fc.exists() or lpy is None:
        pytest.skip("needs fairchem-lammps in the fairchem environment and this LAMMPS's Python module")
    (tmp_path / "data.w").write_text(DATA_W)
    inc = tmp_path / "w.potential.in"
    inc.write_text("# Potential: tiny (fairchem (UMA)), sha256 " + "0" * 64 + "\n# Types: 1=O 2=H; written by MolForge\n")
    shutil.copy(tiny_checkpoint, tmp_path / "tiny.pt")
    ctx = {"units": "metal", "atom_style": "atomic", "type_elements": "O H"}
    p = Protocol(name="t", settings=Settings(styles=["units           metal", "atom_style      atomic",
                                                     "boundary        p p p"], data_file="data.w",
                                             params_file="w.potential.in", T_init=300.0), ctx=ctx)
    p.add("minimize", "min", maxiter=3)
    p.add("nvt", "warm", steps=4, thermo_every=2, dump_every=2, timestep=0.5)
    p.add("nvt", "prod", steps=4, thermo_every=2, dump_every=0, timestep=0.5)
    p.blocks.append(RawBlock("# final\nwrite_data      final.data nocoeff"))
    from molforge.core.potentials.library import sha256_file
    pot = SimpleNamespace(name="tiny", sha256=sha256_file(tmp_path / "tiny.pt"),   # the driver checks it
                          extra={"trained": {"omol": ["energy", "forces"]}})
    device = "cuda" if _cuda() else "cpu"
    opts = fc_chain.FcOptions("omol", 0, 1, "fp32", device, "general")   # Windows has no Triton for fairchem's GPU kernels
    fc_chain.write(tmp_path, p.to_script(), ctx, tmp_path / "data.w", inc, tmp_path / "tiny.pt", pot, opts)
    lbin = tools.lammps().path.parent
    env = {**os.environ, "PATH": f"{lbin}{os.pathsep}{os.environ.get('PATH', '')}", "PYTHONPATH": str(lpy),
           "MOLFORGE_LMP_FC": str(lmp_fc)}
    for k in ("PYTHONHOME", "VIRTUAL_ENV", "PYTHONEXECUTABLE"):
        env.pop(k, None)
    r = subprocess.run([str(tools.fairchem().require()), "fc_run.py", "fc_chain.json"], cwd=tmp_path, env=env,
                       capture_output=True, text=True, timeout=3600)
    res = json.loads((tmp_path / "fc_chain_result.json").read_text())
    assert r.returncode == 0, (r.stdout[-2000:], res)
    assert [s["status"] for s in res["steps"]] == ["completed"] * 3
    from molforge.core.potentials import fc_run
    head, rows = fc_run.thermo_rows(tmp_path / "log.s2.lammps")
    pe = head.index("PotEng")
    assert rows[0][pe] == pytest.approx(res["steps"][0]["energy_eV"], abs=1e-5)     # ASE's minimum = lmp_fc's start
    h3, r3 = fc_run.thermo_rows(tmp_path / "log.s3.lammps")
    assert r3[0][0] == rows[-1][0] and r3[0][h3.index("PotEng")] == pytest.approx(rows[-1][pe], abs=1e-6)
    assert (tmp_path / "final.data").exists() and (tmp_path / "dump.s2.lammpstrj").exists()
    assert (tmp_path / "log.lammps").read_text().count("Loop time") == 2


def _cuda() -> bool:
    r = tools.run([tools.fairchem().require(), "-I", "-c", "import torch; print(torch.cuda.is_available())"],
                  timeout=600)
    return "True" in (r.stdout or "")
