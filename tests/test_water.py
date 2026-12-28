"""TIP3P water (core/ff/water.py): the model's parameters, packing with a GAFF2 molecule, SHAKE in the
parameter file, and a short LAMMPS run that keeps every water rigid."""
import numpy as np
import pytest

from molforge.core.ff import water
from molforge.core.ff.lammps_params import write_params


def test_tip3p_molecule():
    w = water.tip3p()
    assert w.symbols() == ["O", "H", "H"] and abs(w.net_charge()) < 1e-12
    assert list(w.atoms["charge"]) == [-0.834, 0.417, 0.417]
    d = np.linalg.norm(w.positions[1:] - w.positions[0], axis=1)
    hh = np.linalg.norm(w.positions[2] - w.positions[1])
    assert np.allclose(d, 0.9572) and abs(np.degrees(2 * np.arcsin(hh / 2 / d[0])) - 104.52) < 1e-9
    at = {r.label: r for r in w.types["atom"]}
    assert at["OW"].params == (0.1521, 3.1507) and at["HW"].params[0] == 0.0 and at["OW"].mass == 15.9994
    assert [r.label for r in w.types["bond"]] == ["OW-HW"] and [r.label for r in w.types["angle"]] == ["HW-OW-HW"]
    assert len(w.topology["angles"]["atoms"]) == 1 and not len(w.topology["dihedrals"]["atoms"])
    assert "Jorgensen" in at["OW"].provenance.citation and w.meta["rigid"][0]["bonds"] == ["OW-HW"]


def test_rigid_water_writes_shake(tmp_path):
    w = water.tip3p()
    p = write_params(w, tmp_path / "w.params").read_text()
    assert "fix molforge_rigid_tip3p all shake 0.0001 20 0 b 1 a 1" in p
    assert "pair_coeff 1 1 0.1521 3.1507" in p and "Howto_tip3p" in p


@pytest.mark.amber
@pytest.mark.packmol
@pytest.mark.lammps
def test_tip3p_with_ethanol_stays_rigid(tmp_path):
    from molforge.core import workflow as wf
    from molforge.core.build.packmol import PackSpec, pack
    from molforge.core.io.lammps_dump import DumpReader
    from molforge.core.project import Project
    proj = Project.create(tmp_path / "p", "tip3p")
    eth = wf.build_molecule("CCO", "ethanol", steps=200)
    wf.parametrize(eth, "gasteiger", workdir=proj.path(".molforge", "cache", "ff"))
    box = pack([PackSpec(water.tip3p(), 60), PackSpec(eth, 10)], density_g_cm3=0.9, name="mix",
               workdir=proj.path(".molforge", "cache", "packmol")).system
    assert box.meta["forcefield"]["name"] == "GAFF2" and box.meta["water_model"] == "TIP3P"   # water joins GAFF2
    labels = [r.label for r in box.types["atom"]]
    assert labels[:2] == ["OW", "HW"] and "oh" in labels and "ho" in labels      # never merged with the alcohol
    prot = wf.default_protocol(box, "data.ethanol", "ethanol.params", nvt_steps=1000, npt_steps=1000,
                               dump_every=500)
    files = wf.write_project_files(proj, eth, box, prot)
    assert "fix molforge_rigid_tip3p all shake" in files.params.read_text()
    job, r, v = wf.run_local(proj, files, accel="cpu", threads=2)
    assert v.ok and r is not None and r.returncode == 0 and not r.errors
    log = (job.dir / "log.lammps").read_text(errors="replace")
    assert "Finding SHAKE clusters" in log
    fr = DumpReader(sorted(job.dir.glob("dump.*.lammpstrj"))[-1])
    fr = fr.frame(len(fr) - 1)
    order = np.argsort(fr.data["id"].astype(int))
    x, ty = fr.positions(unwrap=True)[order], fr.data["type"].astype(int)[order]
    o = np.flatnonzero(ty == 1)
    assert len(o) == 60
    d = np.linalg.norm(np.concatenate([x[o + 1] - x[o], x[o + 2] - x[o]]), axis=1)
    hh = np.linalg.norm(x[o + 2] - x[o + 1], axis=1)
    assert np.abs(d - 0.9572).max() < 1e-3                                       # SHAKE tolerance 1e-4
    assert np.abs(np.degrees(2 * np.arcsin(hh / 2 / d[:len(o)])) - 104.52).max() < 0.1


@pytest.mark.amber
@pytest.mark.packmol
def test_cli_species_tip3p(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    r = CliRunner().invoke(app, ["slice", str(tmp_path / "p"), "--species", "tip3p:40", "--species", "CCO:5",
                                 "--charges", "gasteiger", "--density", "0.9", "--no-run"])
    assert r.exit_code == 0, r.output
    params = next((tmp_path / "p" / "forcefield").glob("*.params")).read_text()
    assert "fix molforge_rigid_tip3p all shake" in params and "# OW |" in params
    assert not (tmp_path / "p" / "structures" / "water.mol").exists()      # files named after the GAFF2 species
