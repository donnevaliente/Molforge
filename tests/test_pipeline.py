"""Integration tests for the external-tool steps (each marked by the tool it needs)."""
import numpy as np
import pytest

from molforge.core.build.optimize import optimize


def test_uff_optimisation_lowers_energy_in_isolated_worker(ethanol):
    import sys
    frames = []
    r = optimize(ethanol, "uff", steps=300, every=25, on_frame=lambda st, e, p: frames.append(e))
    assert r.converged and r.energy < frames[0]
    assert "openbabel" not in sys.modules  # ADR-0016: never imported into this process


def test_bad_force_field_reports_error(ethanol):
    from molforge.core.build.optimize import OptimizeError
    with pytest.raises(OptimizeError):
        optimize(ethanol, "no_such_ff", steps=10)


@pytest.mark.packmol
def test_packmol_box_is_pbc_clean(ethanol, tmp_path):
    from scipy.spatial import cKDTree

    from molforge.core.build.packmol import PackSpec, pack
    r = pack([PackSpec(ethanol, 40)], density_g_cm3=0.6, workdir=tmp_path)
    s = r.system
    assert s.n_atoms == 360 and r.density_g_cm3 == pytest.approx(0.6, rel=1e-6)
    L = r.box_length
    pairs = cKDTree(np.mod(s.positions, L), boxsize=L).query_pairs(1.95, output_type="ndarray")
    mol = s.atoms["mol"]
    assert not len(pairs) or (mol[pairs[:, 0]] == mol[pairs[:, 1]]).all()


@pytest.mark.orca
def test_chelpg_symmetrised_and_neutral(ethanol, tmp_path):
    from molforge.core.ff.charges import chelpg_orca
    q = chelpg_orca(ethanol, workdir=tmp_path).charges
    assert abs(q.sum()) < 1e-10
    assert np.allclose(q[3:6], q[3]) and np.allclose(q[6:8], q[6])  # equivalent H atoms equal
    assert q[2] < -0.5 and q[8] > 0.3  # hydroxyl O negative, H positive


@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
def test_cancel_job_stops_run_and_is_recorded(tmp_path, has_git):
    """Cancel must terminate LAMMPS promptly and mark the job 'cancelled' in the job DB."""
    import time

    from molforge.core import workflow as wf
    from molforge.core.project import Project
    proj = Project.create(tmp_path / "p")
    mol = wf.build_molecule("CCO", "ethanol", steps=200)
    assert wf.parametrize(mol, "gasteiger", workdir=tmp_path / "ff").ok
    box = wf.pack_box(mol, 20, 0.6, workdir=tmp_path / "pk")
    prot = wf.default_protocol(box.system, "data.ethanol", "ethanol.params", nvt_steps=10_000_000, npt_steps=1000,
                               thermo_every=50)
    files = wf.write_project_files(proj, mol, box.system, prot)
    seen = {"rows": 0}

    def on_thermo(blk, row):
        seen["rows"] += 1

    t0 = time.time()
    job, r, v = wf.run_local(proj, files, accel="cpu", threads=1, on_thermo=on_thermo,
                             cancel=lambda: seen["rows"] >= 5)
    assert r.cancelled and time.time() - t0 < 120
    assert proj.jobs()[0]["status"] == "cancelled"


@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
@pytest.mark.slow
def test_vertical_slice_smoke(tmp_path, has_git):
    """SMILES → GAFF2 → Packmol → protocol → -skiprun → short local run → dump + density."""
    from molforge.core import workflow as wf
    from molforge.core.io.lammps_dump import DumpReader
    from molforge.core.project import Project
    from molforge.core.protocol.script import Protocol

    proj = Project.create(tmp_path / "p")
    mol = wf.build_molecule("CCO", "ethanol")
    assert wf.parametrize(mol, "gasteiger", workdir=tmp_path / "ff").ok
    box = wf.pack_box(mol, 30, 0.7, workdir=tmp_path / "pk")
    prot = wf.default_protocol(box.system, "data.ethanol", "ethanol.params", nvt_steps=200, npt_steps=400,
                               dump_every=100, thermo_every=50)
    files = wf.write_project_files(proj, mol, box.system, prot)
    text = files.protocol.read_text(encoding="utf-8")
    assert text.isascii()  # generated LAMMPS inputs are ASCII-only
    assert Protocol.from_script(text, prot.ctx).to_script() == text
    job, r, v = wf.run_local(proj, files, accel="cpu", threads=2)
    assert v.ok and r.returncode == 0, (v.errors, r.errors if r else None)
    steps, rho = r.parser.series("Density")
    assert len(rho) and 0.3 < rho[-1] < 1.2
    frames = DumpReader(job.dir / "dump.s3.lammpstrj")
    assert len(frames) == 5 and frames.frame(0).n_atoms == 270
    assert proj.jobs()[0]["status"] == "completed"


def test_the_packing_record_names_the_packmol_that_ran():
    """CI's conda-forge Packmol moved to 100.x on 2026-12-02 (its boxes failed the close-contact check): a box records
    the version Packmol printed, and says when it is not the one MolForge ships."""
    from molforge.core.build.packmol import tool_label
    assert tool_label("  PACKMOL - Packing optimization\n        Version 21.2.3 \n") == "Packmol 21.2.3 (local build)"
    assert tool_label("Version 100.3.0") == "Packmol 100.3.0 (not the version MolForge ships, 21.2.3)"
    assert tool_label("") == "Packmol (version not reported)"
