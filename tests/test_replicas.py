"""Property statistics and replica groups (decision 2026-11-16: property protocols default to 3 replicas)."""
from __future__ import annotations

import json

import numpy as np
import pytest

from molforge.core import workflow as wf
from molforge.core.analysis import stats


def _ar1(n, phi, seed):
    rng = np.random.default_rng(seed)
    x = np.zeros(n)
    for i in range(1, n):
        x[i] = phi * x[i - 1] + rng.normal()
    return x


def test_block_se_exceeds_naive_se_for_correlated_data():
    x = _ar1(4000, 0.95, 1)
    se, scan = stats.block_se(x)
    naive = x.std(ddof=1) / np.sqrt(len(x))
    assert se > 3 * naive                                    # correlation inflates the error ~ sqrt((1+phi)/(1-phi))
    assert all(v["n_blocks"] >= 2 for v in scan.values())
    w = stats.block_se(np.random.default_rng(2).normal(size=4000))[0]
    # white noise: conservative (max over noisy few-block estimates), but within 2x of the naive SE
    assert 1 / np.sqrt(4000) <= w <= 2 / np.sqrt(4000)


def test_replica_stat_drops_equilibration_and_combine():
    t = np.linspace(0, 200, 401)
    x = np.where(t < 50, 0.70 + 0.0018 * t, 0.79) + np.random.default_rng(3).normal(0, 0.002, t.size)
    r = stats.replica_stat(x, t)
    assert r.window[0] == pytest.approx(50.0, abs=0.6) and r.mean == pytest.approx(0.79, abs=0.001)
    g = stats.combine([stats.ReplicaStat(0.790, 0.001, 300, (50, 200)), stats.ReplicaStat(0.792, 0.001, 300, (50, 200)),
                       stats.ReplicaStat(0.788, 0.001, 300, (50, 200))])
    assert g.n == 3 and g.mean == pytest.approx(0.790) and g.se == pytest.approx(0.002 / np.sqrt(3) * 1.0, rel=1e-6)
    assert "3 replicas" in g.text("g/cm³")
    one = stats.combine([stats.ReplicaStat(0.79, 0.001, 300, (50, 200))])
    assert one.se_between is None and "honest error" in one.text()
    c = stats.compare(one, g)
    assert set(c) == {"delta", "sigma_delta", "z", "beyond_2sigma"}


def test_seeds_and_protocol_property():
    seeds = stats.replica_seeds(4928459, 3)
    assert seeds[0] == 4928459 and len(set(seeds)) == 3 and all(1 <= s < 2 ** 31 - 1 for s in seeds)
    text = ("units real\nvelocity        all create ${T_init} 4928459 mom yes rot yes dist gaussian\n"
            "fix 2 all npt temp 298 298 100 iso 1 1 1000\nrun 1000\n")
    assert wf.protocol_seed(text) == 4928459 and wf.property_of(text) == "density" and wf.default_replicas(text) == 3
    t2 = wf.with_seed(text, 17)
    assert wf.protocol_seed(t2) == 17 and t2.replace(" 17 ", " 4928459 ") == text
    nvt = text.replace("npt temp 298 298 100 iso 1 1 1000", "nvt temp 298 298 100")
    assert wf.property_of(nvt) is None and wf.default_replicas(nvt) == 1
    assert wf.property_of("# molforge-property: Tg\n" + nvt) == "tg" and wf.default_replicas("# molforge-property: tg\n") == 3
    with pytest.raises(ValueError):
        wf.with_seed("units real\nrun 10\n", 3)


@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
def test_run_replicas_groups_jobs_with_distinct_seeds(tmp_path, has_git):
    from molforge.core.project import Project
    proj = Project.create(tmp_path / "p")
    mol = wf.build_molecule("CCO", "ethanol", steps=200)
    assert wf.parametrize(mol, "gasteiger", workdir=tmp_path / "ff").ok
    box = wf.pack_box(mol, 20, 0.6, workdir=tmp_path / "pk")
    prot = wf.default_protocol(box.system, "data.ethanol", "ethanol.params", nvt_steps=100, npt_steps=400,
                               thermo_every=20)
    files = wf.write_project_files(proj, mol, box.system, prot)
    assert wf.default_replicas(files.protocol.read_text()) == 3
    summ = wf.run_replicas(proj, files, n=2, accel="cpu", threads=1, allow_preview_charges=True)   # machinery test
    g = proj.group(summ["group_id"])
    assert g["n"] == 2 and len(g["jobs"]) == 2 and [j["replica"] for j in g["jobs"]] == [1, 2]
    seeds = [j["seed"] for j in g["jobs"]]
    assert seeds == g["seeds"] and seeds[0] != seeds[1]
    staged = [(proj.job_dir(j) / "in.protocol").read_text() for j in g["jobs"]]
    assert [wf.protocol_seed(s) for s in staged] == seeds                  # each replica's hashed input has its seed
    assert len({j["input_hash"] for j in g["jobs"]}) == 2
    assert summ["n_completed"] == 2 and summ["se"] > 0 and "2 replicas" in summ["text"]
    assert json.loads(g["jobs"][0]["summary"])["density_stat"]["window"][0] > 0     # equilibration dropped
    assert files.protocol.read_text() == prot.to_script()                          # the project's protocol untouched


@pytest.mark.gui
def test_gui_defaults_to_three_replicas_and_analyze_shows_the_group(qtbot, tmp_path):
    from pathlib import Path

    from PySide6.QtWidgets import QApplication

    from molforge.core.io.lammps_log import parse_log
    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager

    from .test_gui_remote import _project_with_files
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    proj, files, prot = _project_with_files(tmp_path)
    w.state.set_project(proj)
    w.state.files, w.state.protocol = files, prot
    w.state.files_changed.emit()
    jv = w.views[3]
    assert jv.replicas.value() == 3 and "density" in jv.replicas_note.text()
    log = Path(__file__).parent / "fixtures" / "remote" / "log_ethanol_npt_trimmed.lammps"
    tp, vp = stats.production_series(parse_log(log), "Density")
    gid = proj.create_group("x", "density", [11, 12])
    dirs = []
    for k in (1, 2):
        job = proj.stage_job("x", {"in.protocol": files.protocol}, group_id=gid, replica=k, seed=10 + k)
        (job.dir / "log.lammps").write_text(log.read_text())
        st = stats.replica_stat(vp + 0.001 * k, tp).to_dict()
        job.update("completed", summary={"density_stat": st})
        dirs.append(job.dir)
    summ = wf.group_summary(proj, gid)
    assert summ["n_completed"] == 2 and "2 replicas" in summ["text"]
    w.views[4].load(dirs[-1])
    txt = w.views[4].dens.text()
    assert "replica group" in txt and "2 replicas" in txt and "block SE" in txt


@pytest.mark.packmol
@pytest.mark.amber
def test_property_protocols_refuse_preview_charges(tmp_path, has_git):
    """Gasteiger charges are a preview: a replica group (a property result) is refused locally, as a cluster
    submission and as a job bundle, with the hard warning; the parameter file records the method."""
    from molforge.core.project import Project
    from molforge.core.remote import bundle
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources
    proj = Project.create(tmp_path / "p")
    mol = wf.build_molecule("CCO", "ethanol", steps=200)
    assert wf.parametrize(mol, "gasteiger", workdir=tmp_path / "ff").ok
    box = wf.pack_box(mol, 20, 0.6, workdir=tmp_path / "pk")
    prot = wf.default_protocol(box.system, "data.ethanol", "ethanol.params", nvt_steps=100, npt_steps=400)
    files = wf.write_project_files(proj, mol, box.system, prot)
    params = files.params.read_text()
    assert "# Charges: Gasteiger (RDKit) PREVIEW" in params and "# HARD WARNING" in params
    assert wf.params_charge_method(params).startswith("Gasteiger")
    with pytest.raises(wf.PreviewChargesError, match="HARD WARNING"):
        wf.run_replicas(proj, files, n=3, accel="cpu", threads=1)
    prof = ClusterProfile(alias="c", host="login.example.edu", user="u", workdir="/work/u/molforge")
    with pytest.raises(wf.PreviewChargesError):
        bundle.export_files(proj, files, prof, Resources(account="hpc_alloc_A", partition="single"), "x", replicas=3)
    assert not proj.jobs()                                                   # nothing was staged
    assert wf.check_property_charges(files, proj, allow_preview_charges=True).startswith("Gasteiger")
