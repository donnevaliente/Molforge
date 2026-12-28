"""The problem reports of 2026-11-30 from a test project (butadiene on MACE-OFF24 after water):

- Validate raised PermissionError: the old validation folder of a project in OneDrive could not be removed;
- a late frame of the molecule's live optimisation reached a viewport showing the packed box (IndexError);
- a sketched butadiene took the name "water" left in the name field, and was written as data.water;
- a MACE box was run with this PC's LAMMPS, which has no MACE route: each replica failed at validation;
- a protocol could not be removed to make a new one, and clearing the script saved default settings over it."""
import os
import shutil
from types import SimpleNamespace

import numpy as np
import pytest

from molforge.core import fsutil
from molforge.core import workflow as wf
from molforge.core.remote.profile import LammpsInstall


# ------------------------------------------------------------------------------------------- folders held by a lock
def test_fresh_dir_makes_and_empties(tmp_path):
    d = fsutil.fresh_dir(tmp_path / "validate")
    (d / "old.txt").write_text("x")
    assert fsutil.fresh_dir(d) == d and not any(d.iterdir())


@pytest.mark.skipif(os.name != "nt", reason="an open file blocks its deletion only on Windows")
def test_fresh_dir_uses_a_sibling_when_a_file_is_held(tmp_path):
    d = fsutil.fresh_dir(tmp_path / "validate")
    with open(d / "log.lammps", "w") as fh:          # held open, as by a LAMMPS still writing or a sync client
        fh.write("x")
        e = fsutil.fresh_dir(d)
        assert e == tmp_path / "validate-2" and e.is_dir() and not any(e.iterdir())
    assert fsutil.fresh_dir(d) == d                  # released: the folder is reused


def test_fresh_dir_reuses_a_folder_that_only_refuses_its_own_removal(tmp_path, monkeypatch):
    d = fsutil.fresh_dir(tmp_path / "validate")
    (d / "data.water").write_text("x")
    real = shutil.rmtree

    def held(path, onexc=None):                      # OneDrive: the files go, the folder itself is held
        for f in os.listdir(path):
            os.remove(os.path.join(path, f))
        raise PermissionError(5, "Access is denied", str(path))
    monkeypatch.setattr(fsutil.shutil, "rmtree", held)
    assert fsutil.fresh_dir(d) == d and not any(d.iterdir())
    monkeypatch.setattr(fsutil.shutil, "rmtree", real)


# ------------------------------------------------------------------------------------------- MACE on this PC's LAMMPS
MACE_INCLUDE = ("# Potential: MACE-OFF24 (medium) (MACE)\npair_style      mliap unified MACE-OFF24_medium.model-"
                "mliap_lammps.pt 0\npair_coeff      * * C H\n")


def _files(tmp_path, include: str):
    (tmp_path / "data.bd").write_text("x")
    (tmp_path / "bd.potential.in").write_text(include)
    (tmp_path / "in.bd").write_text("x")
    return wf.ProjectFiles(tmp_path / "data.bd", tmp_path / "bd.potential.in", tmp_path / "in.bd", tmp_path / "bd.mol")


def _build(packages):
    return LammpsInstall(packages=list(packages), styles={"pair": ["lj/cut", "mliap"]})


def test_mace_is_refused_before_staging_on_a_lammps_without_a_mace_route(tmp_path, monkeypatch):
    from molforge.core.ff.plugins import mlip
    from molforge.core.project import Project
    monkeypatch.setattr(mlip, "local_build", lambda: _build(["ML-IAP", "KOKKOS", "MOLECULE"]))   # this PC: no PYTHON
    files = _files(tmp_path, MACE_INCLUDE)
    with pytest.raises(wf.NoLocalRoute) as e:
        wf.check_local_route(files)
    assert "PYTHON package" in str(e.value) and "Run with ML Potential Here (ASE)" in str(e.value)
    proj = Project.create(tmp_path / "proj", git=False)
    with pytest.raises(wf.NoLocalRoute):
        wf.run_local(proj, files)
    assert proj.jobs() == []                          # nothing staged, nothing "failed"


def test_mace_passes_on_a_build_with_a_route_and_other_includes_are_not_checked(tmp_path, monkeypatch):
    from molforge.core.ff.plugins import mlip
    monkeypatch.setattr(mlip, "local_build", lambda: _build(["ML-IAP", "PYTHON", "KOKKOS"]))
    wf.check_local_route(_files(tmp_path, MACE_INCLUDE))
    monkeypatch.setattr(mlip, "local_build", lambda: pytest.fail("a class I force field needs no MACE probe"))
    wf.check_local_route(_files(tmp_path, "pair_style      lj/cut/coul/long 12.0\n"))


# ------------------------------------------------------------------------------------------- the window
gui = pytest.mark.gui


@pytest.fixture
def window(qtbot):
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    yield w
    w.terminals.close_all()


def _molblock(smiles):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.MolFromSmiles(smiles)
    AllChem.Compute2DCoords(m)
    return Chem.MolToMolBlock(m)


@gui
def test_a_sketch_does_not_take_the_previous_molecules_name(window):
    build = window.views[0]
    build._use("O", "water")                                  # the Water preset
    assert window.state.molecule.name == "water"
    s = build.sketch(accept_with=_molblock("C=CC=C"))
    assert s.name == "C4H6" and build.name.text() == "C4H6"
    build.name.setText("butadiene")
    build._name_edited("butadiene")                           # typed by the user
    assert build.sketch(accept_with=_molblock("C=CC=C")).name == "butadiene"
    s = build.sketch(accept_with=_molblock("C=CC=C"))         # the same molecule again keeps its name
    assert s.name == "butadiene"
    build.smiles.setText("CCO")                               # a different SMILES typed, the name field untouched
    build.build()
    assert window.state.molecule.name == "C2H6O"


@gui
def test_a_molecule_frame_is_not_drawn_into_a_box_view(window):
    vp = window.views[0].viewport
    calls = []
    vp.scene = SimpleNamespace(n=1000, update=lambda p: calls.append(len(p)))
    vp.refresh = lambda: None
    vp.update_positions(np.zeros((10, 3)))                    # the molecule's optimisation frame
    assert calls == []
    vp.update_positions(np.zeros((1000, 3)))
    assert calls == [1000]


@gui
def test_delete_protocol_and_a_cleared_script(window, tmp_path):
    from molforge.core import session
    from molforge.core.protocol.script import Protocol, Settings
    assert window.open_path(tmp_path / "p", create=True)
    st, prot = window.state, window.views[2]
    proj = st.project
    data, params, pf = proj.path("system", "data.bd"), proj.path("forcefield", "bd.params"), proj.path("protocol", "in.bd")
    data.write_text("x")
    params.write_text("x")
    p = Protocol(settings=Settings(styles=["units           real"], data_file="data.bd", params_file="bd.params"))
    p.add("minimize")
    p.add("nvt")
    pf.write_text(p.to_script(), encoding="utf-8")
    session.set_protocol(proj, pf)
    st.protocol, st.files = p, wf.ProjectFiles(data, params, pf, pf)
    prot._load_protocol(p)
    prot._update_delete()

    prot.editor.setPlainText("")                              # cleared: the stages go, the system's settings stay
    prot._parse_script()
    assert st.protocol.stages() == [] and st.protocol.settings.data_file == "data.bd"
    assert "read_data       data.bd" in pf.read_text(encoding="utf-8")
    prot.editor.setPlainText("run 100\n")                     # no settings block: not saved over the file
    prot._parse_script()
    assert "read_data       data.bd" in pf.read_text(encoding="utf-8") and "Not saved" in prot.sync.text()

    assert prot.delete_btn.isEnabled()
    assert not prot.delete_protocol(confirm=False) and pf.exists()
    assert prot.delete_protocol(confirm=True)
    assert not pf.exists() and st.protocol is None and st.files is None
    assert "protocol" not in session._read_json(proj.path(*session.SESSION))
    assert data.exists() and params.exists() and not prot.delete_btn.isEnabled()
