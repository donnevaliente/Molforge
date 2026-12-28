"""The command line, command by command (Phase 5.6, from the coverage report: 45 of 56 commands never ran as
commands). The work behind each command has its own tests; these run the commands themselves (arguments, messages,
exit codes), on the fixtures and the in-process mock cluster. Nothing connects anywhere else."""
from __future__ import annotations

import gzip
import shutil
from pathlib import Path

import pytest
from typer.testing import CliRunner

from molforge.cli import app

FIX = Path(__file__).parent / "fixtures"
LOG = FIX / "remote" / "log_ethanol_npt_trimmed.lammps"
run = CliRunner()


def _ok(args, **kw):
    r = run.invoke(app, [str(a) for a in args], **kw)
    assert r.exit_code == 0, f"{args}: exit {r.exit_code}\n{r.output}\n{r.exception!r}"
    return r.output


def _main(args) -> tuple[int, str]:
    """Run ``molforge.cli.main`` as the installed ``molforge-cli`` does (its error handling included); returns the
    exit code and stderr."""
    import contextlib
    import faulthandler
    import io
    import sys

    from molforge import cli
    from molforge.core import diagnostics
    err, argv, fh = io.StringIO(), sys.argv, (faulthandler.enable, faulthandler.disable)
    faulthandler.enable = faulthandler.disable = lambda *a, **k: None     # keep pytest's own faulthandler
    sys.argv = ["molforge", *map(str, args)]
    try:
        with contextlib.redirect_stderr(err):
            try:
                cli.main()
                code = 0
            except SystemExit as e:
                code = e.code if isinstance(e.code, int) else (0 if e.code is None else 1)
    finally:
        sys.argv = argv
        faulthandler.enable, faulthandler.disable = fh
        diagnostics.shutdown()
    return code, err.getvalue()


def _project_with_files(tmp_path):
    """A project with a protocol and its (placeholder) data and parameters: enough to stage and export jobs."""
    from molforge.core.project import Project
    from molforge.core.protocol.script import Protocol, Settings
    proj = Project.create(tmp_path / "proj", "cli")
    proj.path("system", "data.x").write_text("LAMMPS data (test)\n", encoding="utf-8")
    proj.path("forcefield", "x.params").write_text("pair_coeff * * 0.1 3.4\n", encoding="utf-8")
    p = Protocol(settings=Settings(styles=["units           real", "atom_style      full",
                                           "pair_style      lj/cut/coul/long 10.0",
                                           "pair_modify     mix arithmetic tail yes", "kspace_style    pppm 1.0e-4"],
                                   data_file="data.x", params_file="x.params"))
    p.add("npt", "NPT", steps=1000)
    proj.path("protocol", "in.x").write_text(p.to_script(), encoding="utf-8", newline="\n")
    return proj


def _ethanol_project(tmp_path, count=10, steps=200):
    """A real, small project (GAFF2 + Gasteiger, Packmol) whose protocol LAMMPS can run in seconds."""
    from molforge.core import workflow as wf
    from molforge.core.project import Project
    proj = Project.create(tmp_path / "eth", "cli-ethanol")
    mol = wf.build_molecule("CCO", "ethanol", steps=200)
    res = wf.parametrize(mol, "gasteiger", workdir=proj.path(".molforge", "cache", "ff"))
    box = wf.pack_box(mol, count, 0.5, workdir=proj.path(".molforge", "cache", "packmol"))
    prot = wf.default_protocol(box.system, "data.ethanol", "ethanol.params", nvt_steps=steps, npt_steps=steps)
    wf.write_project_files(proj, mol, box.system, prot, typing=res, box_info={"count": count, "density": 0.5})
    return proj


# --------------------------------------------------------------------------- set-up and status
def test_new_jobs_tools_status_and_cluster_list(tmp_path):
    out = _ok(["new", tmp_path / "p"])
    assert "created project" in out and (tmp_path / "p" / "molforge.toml").exists()
    assert _ok(["jobs", tmp_path / "p"]).strip() == "" or "no jobs" in _ok(["jobs", tmp_path / "p"]).lower()
    out = _ok(["tools", "status"])
    assert "Packmol" in out and "LAMMPS" in out
    assert _ok(["cluster", "list"]).strip() == ""                  # no profiles in a fresh home


@pytest.mark.lammps
def test_doctor_reports_the_tools_and_the_lammps_build():
    out = _ok(["doctor"])
    assert "packmol" in out.lower() and "LAMMPS" in out and "exceptions=" in out


# --------------------------------------------------------------------------- structures
@pytest.mark.amber
def test_import_reports_and_with_a_project_makes_it_the_molecule(tmp_path):
    from molforge.core import workflow as wf
    from molforge.core.io.importers import write_structure
    f = tmp_path / "ethanol.xyz"
    write_structure(wf.build_molecule("CCO", "ethanol", steps=50), f)
    out = _ok(["import", f])
    assert "C2H6O" in out.replace(" ", "") or "9 atoms" in out
    _ok(["new", tmp_path / "p"])
    out = _ok(["import", f, "--directory", tmp_path / "p", "--name", "eth", "--charge", "0"])
    assert (tmp_path / "p" / "structures" / "eth.cjson").exists(), out
    r = run.invoke(app, ["import", str(tmp_path / "missing.xyz")])
    assert r.exit_code != 0 and "Traceback" not in r.output


@pytest.mark.amber
def test_audit_lists_the_analog_terms_of_a_molecule():
    out = _ok(["audit", "--smiles", "CCO"])
    assert out.splitlines()[0].split()[:3] == ["kind", "type", "penalty"]


# --------------------------------------------------------------------------- local runs
@pytest.mark.amber
@pytest.mark.packmol
@pytest.mark.lammps
def test_run_then_jobs_clone_and_import_results(tmp_path):
    proj = _ethanol_project(tmp_path)
    out = _ok(["run", proj.root, "--accel", "cpu", "--threads", "1", "--replicas", "1"])
    jobs = proj.jobs()
    assert len(jobs) == 1 and jobs[0]["status"] == "completed", out
    jid = jobs[0]["id"]
    assert jid in _ok(["jobs", proj.root])
    out = _ok(["clone", proj.root, jid, "--name", "again"])
    assert proj.path("protocol", "in.again").exists(), out
    r = run.invoke(app, ["clone", str(proj.root), "20990101-000000-nojob"])
    assert "nojob" in r.output and "Traceback" not in r.output


def test_import_results_of_a_job_folder_copied_back(tmp_path):
    """A bundle exported, run "on the cluster" (the trimmed ethanol log) and copied back by hand."""
    from molforge.core.remote.profile import ClusterProfile
    proj = _project_with_files(tmp_path)
    ClusterProfile(alias="hpc", host="login.hpc.example.edu", user="you", scheduler="slurm",
                   workdir="/work/you/molforge").save()
    out = _ok(["bundle", proj.root, "--cluster", "hpc", "--walltime", "10", "--account", "hpc_alloc_A"])
    jid = proj.jobs()[-1]["id"]
    bdir = proj.root / "bundles" / jid
    assert (bdir / "submit.sh").exists() and (bdir / "README.txt").exists(), out
    assert "hpc_alloc_A" in (bdir / "job.slurm").read_text()
    r = run.invoke(app, ["import-results", str(proj.root), jid])        # nothing copied back yet
    assert r.exit_code != 0 and "Traceback" not in r.output
    back = tmp_path / "copied_back"
    shutil.copytree(bdir, back)
    shutil.copy(LOG, back / "log.lammps")
    (back / ".molforge_exit").write_text("0\n")
    out = _ok(["import-results", proj.root, jid, "--from", back])
    assert next(j for j in proj.jobs() if j["id"] == jid)["status"] == "completed", out


# --------------------------------------------------------------------------- the cluster (mock)
@pytest.mark.remote
def test_cluster_add_signs_in_installs_a_key_detects_and_saves(tmp_path, monkeypatch):
    from molforge import cli
    from molforge.core.remote.connection import LoopThread, close_all
    from molforge.core.remote.profile import ClusterProfile

    from .mock_cluster import MockCluster, ScriptedPrompter
    c = MockCluster(tmp_path / "cluster")
    LoopThread.get().run(c.start())
    monkeypatch.setattr(cli, "_TerminalPrompter", lambda: ScriptedPrompter(passphrase="pp"))
    try:
        out = _ok(["cluster", "add", "cl", "--host", "127.0.0.1", "--user", c.user, "--port", c.port], input="\n")
        p = ClusterProfile.load("cl")
        assert p.auth == "key" and Path(p.key_path).exists() and p.partitions and "saved" in out
        assert "cl" in _ok(["cluster", "list"])
        # a passphrase for the new key (typed at the prompt)
        out = _ok(["cluster", "add", "cl2", "--host", "127.0.0.1", "--user", c.user, "--port", c.port], input="pp\n")
        assert ClusterProfile.load("cl2").auth == "key", out
    finally:
        close_all()
        LoopThread.get().run(c.stop())


@pytest.mark.remote
def test_submit_refresh_and_fetch_through_the_mock_cluster(tmp_path, mock_cluster):
    c, prof = mock_cluster
    proj = _project_with_files(tmp_path)
    out = _ok(["submit", proj.root, "--cluster", "mock", "--walltime", "10", "--account", "hpc_alloc_A"])
    job = proj.jobs()[-1]
    assert job["status"] in ("submitted", "pending", "running", "queued") and job["profile"] == "mock", out
    for _ in range(10):                                              # the fake SLURM moves on as it is polled
        _ok(["jobs", proj.root, "--refresh"])
        job = next(j for j in proj.jobs() if j["id"] == job["id"])
        if job["status"] == "completed":
            break
    assert job["status"] == "completed"
    out = _ok(["fetch", proj.root, job["id"]])
    assert (proj.root / "results" / job["id"] / "log.lammps").exists(), out


@pytest.mark.remote
def test_fetch_copies_a_finished_bundle_and_imports_it(tmp_path, mock_cluster):
    c, prof = mock_cluster
    proj = _project_with_files(tmp_path)
    _ok(["bundle", proj.root, "--cluster", "mock", "--walltime", "10", "--account", "hpc_alloc_A"])
    row = proj.jobs()[-1]
    jid, rdir = row["id"], c.local(row["remote_dir"])                # where the README says to upload it
    shutil.copytree(proj.root / "bundles" / jid, rdir)
    shutil.copy(LOG, rdir / "log.lammps")
    (rdir / ".molforge_exit").write_text("0\n")
    out = _ok(["fetch", proj.root])                                  # every finished bundle of the project
    assert next(j for j in proj.jobs() if j["id"] == jid)["status"] == "completed", out


def test_fetch_takes_several_job_ids_and_names_the_ones_it_could_not(tmp_path):
    proj = _project_with_files(tmp_path)
    r = run.invoke(app, ["fetch", str(proj.root), "nojob-1", "nojob-2"])
    assert r.exit_code == 2
    assert "nojob-1: no such cluster job" in r.output and "nojob-2: no such cluster job" in r.output
    assert "not fetched: nojob-1, nojob-2" in r.output


# --------------------------------------------------------------------------- QM
def _qm_profile():
    from molforge.core.remote.profile import ClusterProfile
    p = ClusterProfile(alias="hpc", host="login.hpc.example.edu", user="you", scheduler="slurm",
                       workdir="/work/you/molforge", qm_setup=["module load orca/6.0.1"])
    p.save()
    return p


@pytest.mark.amber
def test_qm_export_as_a_bundle_and_qm_import_of_an_orca_output(tmp_path):
    from molforge.core import workflow as wf
    from molforge.core.io.cjson import write_cjson
    _ok(["new", tmp_path / "p"])
    write_cjson(wf.build_molecule("CCO", "ethanol", steps=50), tmp_path / "p" / "structures" / "ethanol.cjson")
    f = tmp_path / "ethanol.xyz"
    from molforge.core.io.importers import write_structure
    write_structure(wf.build_molecule("CCO", "ethanol", steps=50), f)
    _qm_profile()
    # a bundle names its allocation: through main(), as a terminal runs it, a message and exit code 2, no traceback
    code, err = _main(["qm", "export", str(tmp_path / "p"), "--structure", str(f), "--cluster", "hpc"])
    assert code == 2 and err.startswith("Error:") and "allocation" in err and "Traceback" not in err
    out = _ok(["qm", "export", tmp_path / "p", "--structure", f, "--kind", "engrad", "--level", "hf",
               "--cluster", "hpc", "--account", "hpc_alloc_B", "--walltime", "30"])
    bundles = [b for b in (tmp_path / "p" / "bundles").iterdir() if (b / "plan.json").exists()]
    assert bundles and "SU" in out and "hpc_alloc_B" in (bundles[0] / "README.txt").read_text()
    out = _ok(["qm", "import", tmp_path / "p", FIX / "import" / "ethanol_orca6.out"])
    assert "ethanol" in out.lower() or "energy" in out.lower()


# --------------------------------------------------------------------------- fine-tuning
def test_finetune_labels_import_build_and_export(tmp_path, monkeypatch):
    from molforge.core.potentials import library
    from molforge.core.qm.result import QMResult

    from .test_finetune import _Pot, _result
    data = tmp_path / "out.data"
    data.write_bytes(gzip.open(FIX / "eventlog_cure" / "out.data.gz").read())
    _ok(["new", tmp_path / "p"])
    _qm_profile()
    out = _ok(["finetune", "labels", tmp_path / "p", "--data", data, "--n", "3", "--radius", "3", "--level", "hf",
               "--cluster", "hpc", "--account", "hpc_alloc_B", "--ntasks", "8", "--walltime", "60"])
    bid = next(b.name for b in (tmp_path / "p" / "bundles").iterdir() if (b / "plan.json").exists())
    assert "3 regions" in out
    dest = tmp_path / "p" / "results" / bid
    shutil.copytree(tmp_path / "p" / "bundles" / bid, dest)
    (dest / "s000" / "job.out").write_text((FIX / "import" / "ethanol_orca6.out").read_text())
    out = _ok(["finetune", "labels-import", tmp_path / "p", bid])
    assert out.startswith("1 labelled structures")
    # a training set from saved results, then the fine-tune bundle from a foundation in the Potential Manager
    saved = tmp_path / "results_json"
    saved.mkdir()
    for k in range(10):
        _result(f"s{k:03d}/job.out", seed=k).save(saved / f"s{k:03d}.json")
    assert QMResult.load(saved / "s000.json").n_atoms == 3
    out = _ok(["finetune", "build", tmp_path / "ts", saved])
    assert (tmp_path / "ts" / "train.xyz").exists() and "train" in out
    model = tmp_path / "foundation.model"
    model.write_bytes(b"not a real model")
    pot = _Pot(model)
    monkeypatch.setattr(library, "get", lambda sha, missing_ok=False: pot)
    import molforge.core.potentials as potentials
    monkeypatch.setattr(potentials, "list_all", lambda: [pot])
    from molforge.core.remote.profile import ClusterProfile
    p = ClusterProfile.load("hpc")
    p.su_per_gpu_hour = 64.0
    p.save()
    out = _ok(["finetune", "export", tmp_path / "p", tmp_path / "ts", "--foundation", pot.name, "--seeds", "1,2",
               "--cluster", "hpc", "--account", "hpc_alloc_B", "--walltime", "60"])
    ft = [b for b in (tmp_path / "p" / "bundles").iterdir() if b.name.startswith("ft-")]
    assert ft and (ft[0] / "seed_2" / "job.slurm").exists() and "SU" in out


@pytest.mark.packmol
def test_run_reads_a_stage_with_a_trajectory_as_a_stage(tmp_path):
    """The NPT stage writes a trajectory whose dump line names the box's elements; read without the box it was a raw
    block, and `molforge run` reported '2 recognised stages … 10.0 ps of MD' for a 210 ps protocol (2026-11-29)."""
    from molforge import cli
    from molforge.core.protocol.script import Protocol
    proj = _ethanol_project(tmp_path)
    text = proj.path("protocol", "in.ethanol").read_text(encoding="utf-8")
    assert "dump " in text
    assert [s.kind for s in Protocol.from_script(text, cli._protocol_ctx(proj)).stages()] == ["minimize", "nvt", "npt"]


@pytest.mark.packmol
@pytest.mark.lammps
def test_a_run_that_fails_exits_with_code_5(tmp_path):
    """A run LAMMPS stops with an error used to exit 0, so a script could not tell (found by manual chapter 13's
    anneal example, 2026-11-29)."""
    proj = _ethanol_project(tmp_path)
    pf = proj.path("protocol", "in.ethanol")
    pf.write_text(pf.read_text(encoding="utf-8").replace("write_data", "fix broken all no_such_style\nwrite_data"),
                  encoding="utf-8", newline="\n")
    r = run.invoke(app, ["run", str(proj.root), "--accel", "cpu", "--threads", "1", "--replicas", "1"])
    assert r.exit_code == 5 and "the run failed" in r.output, r.output
