"""The rest of the command line, command by command (Phase 5.6, after tests/test_cli_commands.py): the cluster's
detection and LAMMPS environments, analysis, Tools Setup, the QM bundles (RESP, Fit Term, Si/B barriers, MACE
validation, fine-tuning import) and the cure commands. Each runs the command itself on fixtures, the in-process mock
cluster or this PC's programs; nothing connects anywhere else."""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import zipfile
from pathlib import Path

import pytest

from molforge.cli import app

from .test_cli_commands import FIX, LOG, _main, _ok, run

BASH = shutil.which("bash")
REMOTE = FIX / "remote"


# --------------------------------------------------------------------------- the cluster: detection (mock)
@pytest.mark.remote
def test_cluster_detect_and_record(mock_cluster):
    from molforge.core.remote.profile import ClusterProfile, molforge_home
    c, prof = mock_cluster
    out = _ok(["cluster", "detect", "mock", "--record"])
    assert "saved" in out and "recorded" in out and ClusterProfile.load("mock").partitions
    out = _ok(["cluster", "record", "mock"])
    probes = sorted((molforge_home() / "probes").glob("mock-*.json"))
    assert probes and json.loads(probes[-1].read_text())[0]["command"] and "review before sharing" in out


# --------------------------------------------------------------------------- the cluster: LAMMPS environments
def test_the_lammps_environment_commands(tmp_path):
    """No connection: probe and survey scripts written, their outputs read, a build kit written."""
    from molforge.core.remote.profile import ClusterProfile

    from .test_cluster_envs import _profile
    _profile().save()
    out = _ok(["cluster", "env-list", "mock"])
    assert out.startswith("* ")                                  # the module build is the default
    out = _ok(["cluster", "env-probe", "mock", "mace-libtorch", "--kind", "conda", "--prefix",
               "/work/alice/molforge/envs/mace-libtorch", "--setup", "module load cuda/12.1.1",
               "--account", "hpc_alloc_A", "--out", tmp_path / "probe"])
    assert "probe script:" in out and "charged to hpc_alloc_A" in out
    assert list((tmp_path / "probe").glob("*.sh")) and list((tmp_path / "probe").glob("*.slurm"))
    out = _ok(["cluster", "env-import", "mock", REMOTE / "probe_conda_synthetic.txt", "--default",
               "--fixture", tmp_path / "anon.txt"])
    assert "ML-MACE" not in out or "packages" in out
    assert "MACE routes libtorch" in out and (tmp_path / "anon.txt").exists()
    assert ClusterProfile.load("mock").env().name == "mace-libtorch"
    r = run.invoke(app, ["cluster", "env-import", "mock", str(tmp_path / "anon.txt").replace("anon", "nothing")])
    assert r.exit_code != 0
    bad = tmp_path / "bad.txt"
    bad.write_text("not a probe\n")
    r = run.invoke(app, ["cluster", "env-import", "mock", str(bad)])
    assert r.exit_code == 2 and r.output.strip()
    first = ClusterProfile.load("mock").envs()[0].name
    out = _ok(["cluster", "env-default", "mock", first])
    assert f"default LAMMPS environment of mock: {first}" in out
    out = _ok(["cluster", "env-survey", "mock", "mine", "/work/alice/lammps-build"])
    assert "survey script:" in out
    r = run.invoke(app, ["cluster", "env-survey", "mock", "mine", "C:/Program Files/Git/work/x"])
    assert r.exit_code == 2 and "MSYS_NO_PATHCONV" in r.output
    out = _ok(["cluster", "env-from-survey", "mock", REMOTE / "survey_conda_synthetic.txt", "--account", "hpc_alloc_A"])
    assert "probe:" in out and "charged to hpc_alloc_A" in out
    out = _ok(["cluster", "env-build", "mock", "m-mace-mliap", "--route", "mace-mliap", "--compiler-module",
               "gcc/12.2.0", "--account", "hpc_alloc_A"])
    assert out.startswith("kit:") and "SU (hpc_alloc_A)" in out
    r = run.invoke(app, ["cluster", "env-build", "mock", "x", "--route", "no-such-route", "--account", "a"])
    assert r.exit_code == 2 and r.output.strip()


# --------------------------------------------------------------------------- analysis
def test_analyse_a_saved_pipeline_and_analyze_a_job_folder(tmp_path):
    from molforge.core.analysis.pipeline import Pipeline, script
    from molforge.core.analysis.pipeline.modifiers import ThermoSeries
    from molforge.core.analysis.pipeline.sources import LogSource
    proj = tmp_path / "proj"
    (proj / "jobs" / "a").mkdir(parents=True)
    shutil.copy(LOG, proj / "jobs" / "a" / "log.lammps")
    script.save(Pipeline(LogSource("jobs/a/log.lammps", root=proj), [ThermoSeries()]), proj, "density")
    out = _ok(["analyse", proj, "density"])
    assert (proj / "results" / "analysis" / "density" / "01_ThermoSeries_thermo.csv").exists() and ".csv" in out
    out = _ok(["analyze", proj / "jobs" / "a", "--reference", "0.789"])
    assert "density: final" in out and (proj / "jobs" / "a" / "density.png").exists()
    (tmp_path / "nolog").mkdir()
    (tmp_path / "nolog" / "log.lammps").write_text("LAMMPS (29 Aug 2024)\n")
    r = run.invoke(app, ["analyze", str(tmp_path / "nolog")])
    assert r.exit_code == 1 and "no Density column" in r.output


def test_the_conservation_report_command(tmp_path):
    from molforge.core.project import Job, Project
    from molforge.core.protocol import analysis as an
    from molforge.core.protocol.properties import ExchangeRate

    from .test_exchange_rate import _rate_folder
    proj = Project.create(tmp_path / "p", "x")
    assert _ok(["conservation", proj.root]).startswith("No analysed")
    d = proj.path("results", "a")
    _rate_folder(d, 600.0, conserved=True)
    f = tmp_path / "in_a"
    f.write_text("x")
    job = proj.stage_job("exchange_rate_T600", {"in.protocol": f})
    res = an.analyse_job(d, {"id": "exchange_rate", "settings": ExchangeRate().values(), "job": "T600"})
    Job(proj, job.id, job.dir, job.input_hash).update("completed", "", results_dir="results/a",
                                                      summary={"protocol_result": res})
    out = _ok(["conservation", proj.root])
    assert out.startswith("disulfide_metathesis: conserved in every checked run (1 of 1 checked") and proj.path("analysis", "network_conservation.json").exists()


# --------------------------------------------------------------------------- Tools Setup
def _zip(path: Path, files: dict[str, str]) -> str:
    with zipfile.ZipFile(path, "w") as z:
        for k, v in files.items():
            z.writestr(k, v)
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_tools_install_from_a_pinned_download_and_its_refusals(tmp_path, monkeypatch):
    from molforge.core import tools, toolsetup
    monkeypatch.setenv("MOLFORGE_TOOLS", str(tmp_path / "tools"))
    z = tmp_path / "ketcher.zip"
    lic = tmp_path / "LICENSE"
    lic.write_text("Apache License 2.0\n")
    pinned = _zip(z, {"index.html": "<html>Ketcher</html>"})
    monkeypatch.setitem(toolsetup.KETCHER, "url", z.as_uri())
    monkeypatch.setitem(toolsetup.KETCHER, "sha256", pinned)
    monkeypatch.setitem(toolsetup.KETCHER, "licence_url", lic.as_uri())
    out = _ok(["tools", "install", "ketcher"])
    assert "ketcher: ok" in out and tools.ketcher().ok
    assert (tmp_path / "tools" / "ketcher" / toolsetup.KETCHER["version"] / "LICENSE").exists()
    monkeypatch.setitem(toolsetup.KETCHER, "sha256", "0" * 64)          # a changed download is refused
    code, err = _main(["tools", "install", "ketcher"])
    assert code == 2 and "pinned" in err and "Traceback" not in err
    if os.name == "nt":                     # Windows: LAMMPS has its own installer (Linux, macOS: Tools Setup, pixi)
        code, err = _main(["tools", "install", "lammps"])
        assert code == 2 and "own installer" in err
    monkeypatch.setitem(toolsetup.PACKS["ambertools"], "url", None)
    code, err = _main(["tools", "install", "ambertools"])
    if os.name == "nt":
        assert code == 2 and "Install from File" in err


def test_tools_install_pack_accepts_only_the_pinned_pack(tmp_path, monkeypatch):
    from molforge.core import toolsetup
    monkeypatch.setenv("MOLFORGE_TOOLS", str(tmp_path / "tools"))
    pack = tmp_path / "molforge-ambertools-26.0-win64.zip"
    sha = _zip(pack, {"bin/antechamber.exe": "a test pack", "BUILD.txt": "test"})
    code, err = _main(["tools", "install-pack", pack])                  # not the pinned one
    assert code == 2 and "not the pinned ambertools pack" in err and not (tmp_path / "tools" / "amber").exists()
    monkeypatch.setitem(toolsetup.PACKS["ambertools"], "sha256", sha)
    out = _ok(["tools", "install-pack", pack])
    assert "installed into" in out and (tmp_path / "tools" / "amber" / "bin" / "antechamber.exe").exists()


# --------------------------------------------------------------------------- MACE validation
def test_mace_validate_refuses_an_unknown_potential(tmp_path):
    from .test_cluster_envs import _profile
    _profile().save()
    r = run.invoke(app, ["mace-validate", str(tmp_path / "p"), "--cluster", "mock", "--env", "mace-libtorch",
                         "--potential", "0123abcd", "--account", "hpc_alloc_A"])
    assert r.exit_code == 2 and "0 MACE potentials match" in r.output


@pytest.mark.mace
@pytest.mark.packmol
def test_mace_validate_writes_one_bundle_per_environment(tmp_path, monkeypatch):
    from molforge.core import potentials, tools
    from molforge.core.remote.profile import LammpsEnv, LammpsInstall

    from .test_cluster_envs import _profile, _synthetic_env
    monkeypatch.setenv("MOLFORGE_POTENTIAL_DIR", str(tmp_path / "potentials"))
    f = tools.tools_dir() / "_downloads" / "mace" / "mace-mp-0b3-medium.model"
    if not f.is_file():
        pytest.skip("MACE-MP-0b3 not downloaded")
    pot = potentials.from_file("mace-mp-0b3-medium", f)
    p = _profile()
    p.set_env(_synthetic_env())
    p.set_env(LammpsEnv("mace-mliap", "conda", LammpsInstall(exe="lmp", launcher="mpirun", packages=[
        "ML-IAP", "PYTHON", "KOKKOS", "ML-SNAP"], styles={"pair": ["mliap", "mliap/kk"], "atom": ["atomic", "atomic/kk"]}),
        conda_prefix="/work/alice/molforge/envs/mace-mliap", conda_exe="/c/bin/conda"))
    p.save()
    out = _ok(["mace-validate", tmp_path / "p", "--cluster", "mock", "--env", "mace-libtorch", "--env", "mace-mliap",
               "--potential", pot.sha256[:12], "--account", "hpc_alloc_A", "--device", "cpu"])
    assert len([d for d in (tmp_path / "p" / "bundles").iterdir() if d.is_dir()]) == 2, out   # each also as .zip
    assert out.count("about 10.7 SU") == 2


# --------------------------------------------------------------------------- fine-tuning: import
def test_finetune_import_names_the_seeds_that_did_not_finish(tmp_path, monkeypatch):
    from molforge.core.potentials import finetune as ft
    from molforge.core.potentials import library
    from molforge.core.project import Project
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources

    from .test_finetune import _Pot, _result
    model = tmp_path / "foundation.model"
    model.write_bytes(b"not a real model")
    monkeypatch.setattr(library, "get", lambda sha, missing_ok=False: _Pot(model))
    ts = ft.build_training_set([_result(f"s{k:03d}/job.out", seed=k) for k in range(10)], tmp_path / "ts")
    proj = Project.create(tmp_path / "p", git=False)
    prof = ClusterProfile(alias="hpc", host="login.hpc.example.edu", user="you", scheduler="slurm",
                          workdir="/work/you/molforge", su_per_gpu_hour=64.0)
    b = ft.export_bundle(proj, ts, ft.FineTuneSpec(foundation="f" * 64, name="rxn", seeds=[1, 2]), prof,
                         Resources(partition="gpu", gpus=1, walltime_min=60, account="hpc_alloc_B"))
    dest = proj.path("results", b["id"])
    shutil.copytree(b["folder"], dest)
    (dest / "seed_1" / ".molforge_exit").write_text("1\n")
    (dest / "seed_1" / "train_error.txt").write_text("CUDA out of memory\n")
    out = _ok(["finetune", "import", proj.root, b["id"], "--device", "cpu"])
    assert "seed 1: seed 1 did not finish: CUDA out of memory" in out and "seed 2: seed 2 did not finish" in out


# --------------------------------------------------------------------------- Si/B stage 0 barriers
def test_barriers_export_import_and_followup(tmp_path):
    from molforge.core.react import barriers as B
    from molforge.core.remote.profile import ClusterProfile

    from .test_barriers import _prep, _stage0_project
    ClusterProfile(alias="hpc", host="h.example.edu", user="u", workdir="/work/u/molforge", scheduler="slurm",
                   qm_setup=["module load orca"]).save()
    p = tmp_path / "si_b"
    _ok(["new", p])
    for pw in B.PATHWAYS:                                         # the xtb path searches, as cached by an earlier run
        f = p / ".molforge" / "cache" / "barriers" / pw.id / "prepared.json"
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(json.dumps(_prep(pw.id).to_dict()), encoding="utf-8")
    r = run.invoke(app, ["barriers-export", str(p), "--cluster", "hpc", "--account", ""])
    assert r.exit_code != 0                                       # a bundle names its allocation
    out = _ok(["barriers-export", p, "--cluster", "hpc", "--account", "hpc_alloc_B", "--chemistry", "1"])
    assert "1a: 1 TS candidate(s)" in out and "SU on hpc_alloc_B" in out
    proj, bid, d = _stage0_project(tmp_path / "stage0")
    out = _ok(["barriers-import", proj.root, bid])
    assert "problem:" in out and "barriers-followup" in out
    out = _ok(["barriers-followup", proj.root, bid, "--cluster", "hpc", "--account", "hpc_alloc_B"])
    assert "1b: end0_F" in out and "SU on hpc_alloc_B" in out


# --------------------------------------------------------------------------- QM bundles run here (bash + ORCA)
def _orca_on_path(tmp_path) -> dict:
    """A PATH on which the job scripts find this PC's ORCA (and an mpirun that the script only checks for)."""
    from molforge.core import tools
    orca = Path(tools.orca().path)
    shim = tmp_path / "bin"
    shim.mkdir(exist_ok=True)
    (shim / "orca").write_text(f'#!/bin/bash\nexec "{orca.as_posix()}" "$@"\n', newline="\n")
    (shim / "mpirun").write_text("#!/bin/bash\nexit 0\n", newline="\n")
    for f in shim.iterdir():
        os.chmod(f, 0o755)
    return {**os.environ, "PATH": f"{shim.as_posix()}{os.pathsep}{orca.parent}{os.pathsep}{os.environ['PATH']}"}


def _bundle(root: Path, prefix: str) -> str:
    """The id of the one bundle of that kind in the project (its folder name)."""
    (d,) = [d for d in (Path(root) / "bundles").iterdir() if d.is_dir() and d.name.startswith(prefix)]
    return d.name


def _run_bundle(folder: Path, work: Path, env: dict, timeout: int) -> Path:
    shutil.copytree(folder, work)
    r = subprocess.run([BASH, "job.slurm"], cwd=work, env=env, capture_output=True, text=True, timeout=timeout)
    exit_ = (work / ".molforge_exit").read_text().strip() if (work / ".molforge_exit").exists() else "none"
    assert exit_ == "0", (r.stdout[-2000:], r.stderr[-2000:])
    return work


@pytest.mark.slow
@pytest.mark.orca
@pytest.mark.xtb
@pytest.mark.amber
@pytest.mark.skipif(BASH is None, reason="needs bash")
def test_qm_bundle_then_import_qm_gives_resp_charges(tmp_path):
    from molforge.core import session
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.project import Project
    from molforge.core.remote.profile import ClusterProfile
    ClusterProfile(alias="hpc", host="h.example.edu", user="u", workdir="/work/u/molforge", scheduler="slurm").save()
    proj = Project.create(tmp_path / "p", "qm")
    r = run.invoke(app, ["qm-bundle", str(proj.root), "--cluster", "hpc"])
    assert r.exit_code == 2 and "--account" in r.output                   # every bundle names its allocation
    r = run.invoke(app, ["qm-bundle", str(proj.root), "--cluster", "hpc", "--account", "hpc_alloc_B"])
    assert r.exit_code == 2 and "no molecule" in r.output
    session.save(proj, from_smiles("CCO", "ethanol"), None, None, None)
    out = _ok(["qm-bundle", proj.root, "--cluster", "hpc", "--orca-setup", "# ORCA is put on PATH by the test",
               "--cores", "1", "--walltime", "60", "--account", "hpc_alloc_B"])
    bid = _bundle(proj.root, "qm-")
    assert bid in out
    work = _run_bundle(proj.root / "bundles" / bid, tmp_path / "remote" / bid, _orca_on_path(tmp_path), 3000)
    shutil.copytree(work, proj.path("results", bid))
    out = _ok(["import-qm", proj.root, bid])
    st = session.load(proj)
    assert "charges saved for ethanol" in out and st.typing is not None and st.typing.ok
    assert abs(float(st.molecule.atoms["charge"].sum())) < 1e-6 and st.molecule.atoms["charge"].any()


@pytest.mark.slow
@pytest.mark.orca
@pytest.mark.xtb
@pytest.mark.amber
@pytest.mark.lammps
@pytest.mark.skipif(BASH is None, reason="needs bash")
def test_fit_export_import_and_accept_at_hf3c(tmp_path):
    """The Fit Term bundle of glycidyl methyl ether's c3-cx torsion, run here at HF-3c on one core (as in phase3c.md,
    "Pipeline test, here"), read back, fitted and accepted with its ring check."""
    from molforge.core.remote.profile import ClusterProfile
    ClusterProfile(alias="hpc", host="h.example.edu", user="u", workdir="/work/u/molforge", scheduler="slurm",
                   qm_setup=["# ORCA is put on PATH by the test"]).save()
    p = tmp_path / "fit"
    r = run.invoke(app, ["fit-export", str(p), "--plan", "no such plan", "--smiles", "COCC1CO1", "--cluster", "hpc",
                         "--account", "hpc_alloc_B"])
    assert r.exit_code == 2 and "dihedral c3-cx" in r.output
    out = _ok(["fit-export", p, "--plan", "dihedral c3-cx", "--smiles", "COCC1CO1", "--cluster", "hpc",
               "--account", "hpc_alloc_B", "--cores", "1", "--hours", "1", "--level", "HF-3c"])
    bid = _bundle(p, "fit-")
    assert bid in out
    work = _run_bundle(p / "bundles" / bid, tmp_path / "remote" / bid, _orca_on_path(tmp_path), 3600)
    r = run.invoke(app, ["fit-import", str(p), bid])                 # nothing copied back yet
    assert r.exit_code != 0
    out = _ok(["fit-import", p, bid, "--source", work])
    assert "fit-accept" in out and (p / "results" / bid / "fit_report.json").exists()
    out = _ok(["fit-accept", p, bid, "--ring", "keep"])
    assert out.count("accepted:") >= 1 and list((p / "structures" / "fits").glob("*"))


# --------------------------------------------------------------------------- cures
def test_import_results_and_import_cure_store_a_replica_networks_cure(tmp_path, monkeypatch):
    """2026-12-07: the epoxy's replica networks 2 and 3 came back from the cluster, and import-results read them as
    ordinary jobs (a density of 1.0000, no network stored); import-cure would have made replica 2's network the
    project's. Both now import a cure bundle as the Jobs page does (networks.import_cure)."""
    from molforge.core.project import Project
    from molforge.core.protocol import networks
    from molforge.core.remote import bundle as rb
    p = tmp_path / "proj"
    Project.create(p, git=False)
    keep = p / "system" / "cure_jobs" / "J2"
    keep.mkdir(parents=True)
    (keep / "recipe.json").write_text("{}")
    calls, written = [], []
    monkeypatch.setattr(networks, "import_cure", lambda proj, job, source, log=None: calls.append(job) or
                        {"status": "completed", "replica_network": 2, "checks": [], "info": {}})
    monkeypatch.setattr(networks, "entry", lambda proj, k: {"source": "cure bundle J2, conversion 90%"})
    monkeypatch.setattr(rb, "import_results", lambda *a, **k: pytest.fail("a cure read as an ordinary job"))
    import molforge.cli as cli
    monkeypatch.setattr(cli, "_write_network", lambda *a: written.append(a))
    out = _ok(["import-results", p, "J2"])
    assert calls == ["J2"] and "stored as the network of replica 2: cure bundle J2, conversion 90%" in out
    out = _ok(["import-cure", p, "J2"])
    assert calls == ["J2", "J2"] and "replica 2" in out and not written       # the project's network untouched
    # a cure that did not complete stores nothing and says so
    monkeypatch.setattr(networks, "entry", lambda proj, k: None)
    monkeypatch.setattr(networks, "import_cure", lambda *a, **k: {"status": "failed", "replica_network": 2})
    r = run.invoke(app, ["import-results", str(p), "J2"])
    assert r.exit_code == 1 and "not stored" in r.output


@pytest.mark.slow
@pytest.mark.amber
@pytest.mark.packmol
@pytest.mark.lammps
@pytest.mark.bond_react
def test_crosslink_as_a_bundle_import_cure_and_here(tmp_path):
    from molforge.core.engine import lammps as engine
    from molforge.core.project import Project

    from .test_bundle import _profile
    _profile().save()
    cure = ["--amine", "NCCCCCCN", "--epoxy", "C1OC1COCCOCC1CO1", "--amine-model", "CCCCN", "--epoxy-model",
            "COCC1CO1", "--n-amine", "10", "--n-epoxy", "20", "--charges", "gasteiger", "--target", "0.15",
            "--max-ps", "1.5"]
    p = tmp_path / "bundle"
    out = _ok(["crosslink", p, *cure, "--cluster", "mock", "--walltime", "30", "--account", "hpc_alloc_A"])
    assert "Cure bundle:" in out and "import-cure" in out
    job = Project.open(p).jobs()[-1]["id"]
    back = tmp_path / "copied_back"
    shutil.copytree(p / "bundles" / job, back)
    rr = engine.run(back, "in.protocol", accel="cpu", threads=2)
    assert rr.returncode == 0 and not rr.errors, rr.errors
    (back / ".molforge_exit").write_text("0\n")
    out = _ok(["import-cure", p, job, "--from", back, "--npt-ps", "1"])
    assert "conversion" in out and (p / "system" / "data.network").exists()
    r = run.invoke(app, ["crosslink", str(tmp_path / "x"), *cure, "--cluster", "mock"])
    assert r.exit_code == 2 and "--account" in r.output and not (tmp_path / "x").exists()   # before any work
    r = run.invoke(app, ["crosslink", str(tmp_path / "x"), *cure, "--engine", "loop", "--cluster", "mock",
                         "--account", "hpc_alloc_A"])
    assert r.exit_code == 2 and "bond/react" in r.output
    here = tmp_path / "here"
    out = _ok(["crosslink", here, *cure, "--accel", "cpu", "--threads", "2", "--npt-ps", "1"])
    assert "cured with bond/react" in out and (here / "system" / "data.network").exists()
    assert "Run it with: molforge run" in out
