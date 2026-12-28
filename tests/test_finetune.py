"""MACE fine-tuning (Phase 5.4, docs/phase5.md): training sets from QM results, the fine-tune and labelling bundles,
the import of a fine-tuned model with its test errors recomputed here."""
import gzip
import json
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from molforge.core.potentials import finetune as ft
from molforge.core.qm.result import QMResult, Step

FIX = Path(__file__).parent / "fixtures"


def _result(path: str, method: str = "HF 6-31G* TightSCF EnGrad", n_steps: int = 3, charge: int = 0, seed: int = 0,
            program: str = "ORCA") -> QMResult:
    rng = np.random.default_rng(seed)
    base = np.array([[0.0, 0.0, 0.117], [0.0, 0.757, -0.469], [0.0, -0.757, -0.469]])
    steps = [Step(base + rng.normal(0, 0.02, base.shape), -76.0 - 0.001 * k, rng.normal(0, 0.01, base.shape))
             for k in range(n_steps)]
    return QMResult(program, path, ["O", "H", "H"], steps, method=method, charge=charge, multiplicity=1, normal=True)


def test_levels_compare_across_job_kinds():
    a = _result("a/job.out", "HF 6-31G* TightSCF Opt Freq CHELPG Hirshfeld")
    b = _result("b/job.out", "HF 6-31G* TightSCF EnGrad")
    c = _result("c/job.out", "B3LYP D3BJ def2-TZVP TightSCF EnGrad")
    assert ft.level_of(a) == ft.level_of(b) != ft.level_of(c)


def test_the_training_set_refuses_what_would_make_a_wrong_model(tmp_path):
    good = [_result(f"s{k:03d}/job.out", seed=k) for k in range(8)]
    with pytest.raises(ft.FineTuneError, match="different levels of theory"):
        ft.build_training_set(good + [_result("x/job.out", "B3LYP D3BJ def2-TZVP EnGrad")], tmp_path / "a")
    with pytest.raises(ft.FineTuneError, match="charged or open-shell"):
        ft.build_training_set(good + [_result("q/job.out", charge=-1)], tmp_path / "b")
    with pytest.raises(ft.FineTuneError, match="too few"):
        ft.build_training_set([_result("one/job.out", n_steps=2)], tmp_path / "c")


def test_the_training_set_splits_by_source_and_drops_duplicates(tmp_path):
    res = [_result(f"s{k:03d}/job.out", seed=k) for k in range(10)]
    dup = _result("dup/job.out", seed=3)                       # the same geometries as s003
    nf = _result("nf/job.out", seed=99)
    nf.steps[1].gradient = None                                # a frame without forces
    ts = ft.build_training_set(res + [dup, nf], tmp_path / "t", valid=0.1, test=0.1)
    assert ts.skipped == {"without forces": 1, "duplicate geometries": 3}
    assert sum(ts.counts.values()) == 30 + 2 and ts.counts["test"] >= 3 and ts.counts["valid"] >= 3
    seen = [set(v) for v in ts.sources.values()]
    assert not (seen[0] & seen[1]) and not (seen[0] & seen[2]) and not (seen[1] & seen[2])  # a source in one split
    lines = (tmp_path / "t" / "train.xyz").read_text().splitlines()
    assert lines[0] == "3" and "REF_energy=" in lines[1] and "REF_forces:R:3" in lines[1]
    e = float(lines[1].split("REF_energy=")[1].split()[0])
    assert e == pytest.approx(-76.0 * 27.211386245988, abs=0.2)
    m = json.loads((tmp_path / "t" / "manifest.json").read_text())
    assert m["level"] == "6-31G* HF" and m["sha256"] == ts.sha256


def test_spec_flags_match_mace_run_train():
    s = ft.FineTuneSpec(foundation="x", name="rxn", seeds=[4])
    a = s.args(4)
    assert "--save_cpu" in a and "--multiheads_finetuning=False" in a and "--E0s=estimated" in a
    assert "--energy_key=REF_energy" in a and "--forces_key=REF_forces" in a and "--name=rxn_seed4" in a
    with pytest.raises(ft.FineTuneError, match="replay set"):
        ft.FineTuneSpec(foundation="x", multihead=True).args(1)
    with pytest.raises(ft.FineTuneError, match="average"):
        ft.FineTuneSpec(foundation="x", multihead=True, pt_train_file="/x", e0s="average").args(1)


class _Pot:
    def __init__(self, path: Path):
        self.sha256, self.kind, self.name, self.licence, self.restricted = "f" * 64, "mace", "Foundation", "ASL", True
        self._p = path
        self.files = {"model": path.name}

    def path(self, role):
        return self._p

    def label(self):
        return f"{self.name} (MACE)"


def test_the_fine_tune_bundle(tmp_path, monkeypatch):
    from molforge.core.potentials import library
    from molforge.core.project import Project
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources
    monkeypatch.setenv("MOLFORGE_HOME", str(tmp_path / "home"))
    model = tmp_path / "foundation.model"
    model.write_bytes(b"not a real model")
    monkeypatch.setattr(library, "get", lambda sha, missing_ok=False: _Pot(model))
    ts = ft.build_training_set([_result(f"s{k:03d}/job.out", seed=k) for k in range(10)], tmp_path / "ts")
    proj = Project.create(tmp_path / "p", git=False)
    prof = ClusterProfile(alias="mycluster", host="login.hpc.example.edu", user="you", scheduler="slurm",
                          workdir="/work/you/molforge")
    spec = ft.FineTuneSpec(foundation="f" * 64, name="rxn", seeds=[1, 2])
    res = Resources(partition="gpu", gpus=1, walltime_min=600, account="hpc_alloc_B")
    with pytest.raises(ft.FineTuneError, match="SU rate per GPU hour"):
        ft.export_bundle(proj, ts, spec, prof, res)
    prof.su_per_gpu_hour = 64.0
    with pytest.raises(ft.FineTuneError, match="allocation"):
        ft.export_bundle(proj, ts, spec, prof, Resources(partition="gpu", gpus=1, walltime_min=600))
    b = ft.export_bundle(proj, ts, spec, prof, res)
    f = b["folder"]
    assert (f / "foundation.model").read_bytes() == b"not a real model"
    assert sorted(p.name for p in (f / "data").iterdir()) == ["manifest.json", "test.xyz", "train.xyz", "valid.xyz"]
    job = (f / "seed_2" / "job.slurm").read_text()
    assert "#SBATCH --gres=gpu:1" in job and "--seed=2" in job and "--foundation_model=../foundation.model" in job
    assert "mace_run_train" in job and ".molforge_exit" in job
    sub = (f / "submit.sh").read_text()
    assert "for d in seed_*" in sub and "sbatch --parsable" in sub
    readme = (f / "README.txt").read_text()
    assert "hpc_alloc_B" in readme and "at most 1280 SU" in readme and "ASL, use restricted" in readme
    plan = json.loads((f / "plan.json").read_text())
    assert plan["foundation"]["restricted"] and plan["projected_su"] == pytest.approx(1280.0)


# mace-torch 0.3.17's own output, from the 5.4 gate run
LOG_TABLE = """2026-11-28 00:22:08.789 INFO: Error-table on TEST:
+-------------------------+---------------------+------------------+-------------------+
|       config_type       | RMSE E / meV / atom | RMSE F / meV / A | relative F RMSE % |
+-------------------------+---------------------+------------------+-------------------+
| Default_Default_Default |           39.0      |         55.5     |          6.63     |
+-------------------------+---------------------+------------------+-------------------+
2026-11-28 00:22:11.844 INFO: Done
"""


def test_the_logged_test_table_is_read():
    t = ft.logged_test_errors("earlier\n" + LOG_TABLE)
    assert t == {"Default_Default_Default": {"rmse_e_mev_atom": 39.0, "rmse_f_mev_a": 55.5, "rel_f_pct": 6.63}}
    assert ft.agree(t, {"rmse_e_mev_atom": 38.996, "rmse_f_mev_a": 55.524})       # the gate run's values here
    assert not ft.agree(t, {"rmse_e_mev_atom": 39.2, "rmse_f_mev_a": 55.5})


def test_labelling_bundle_and_import(tmp_path, monkeypatch):
    from molforge.core.io.lammps_data import read_data
    from molforge.core.project import Project
    from molforge.core.qm import labelling
    from molforge.core.qm.orca import QMJob
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources
    monkeypatch.setenv("MOLFORGE_HOME", str(tmp_path / "home"))
    q = tmp_path / "out.data"
    q.write_bytes(gzip.open(FIX / "eventlog_cure" / "out.data.gz").read())
    net = read_data(q)
    regs = labelling.sample_regions([net], 4, radius=3.0)
    assert len(regs) == 4 and all(r.meta["region"]["charge"] == 0 for r in regs)
    again = labelling.sample_regions([net], 4, radius=3.0)
    assert [r.meta["region"]["centre"] for r in regs] == [r.meta["region"]["centre"] for r in again]   # seeded
    prof = ClusterProfile(alias="mycluster", host="login.hpc.example.edu", user="you", scheduler="slurm",
                          workdir="/work/you/molforge", qm_setup=["module load orca/6.0.1"])
    proj = Project.create(tmp_path / "p", git=False)
    b = labelling.export_bundle(proj, regs, QMJob(kind="engrad", level="wb97x", population=False), prof,
                                Resources(ntasks=8, walltime_min=120, account="hpc_alloc_B"), name="net")
    f = b["folder"]
    assert sorted(p.name for p in f.glob("s*")) == ["s000", "s001", "s002", "s003", "submit.sh"]
    script = (f / "job.slurm").read_text()
    assert 'for d in s[0-9][0-9][0-9]; do' in script and "failed: see failed.txt" in script
    assert "! wB97X-D3 def2-TZVP TightSCF EnGrad\n" in (f / "s002" / "job.inp").read_text()
    assert "at most 16.0 SU" in (f / "README.txt").read_text()
    # results copied back: one finished, one failed
    dest = proj.path("results", b["id"])
    shutil.copytree(f, dest)
    orca6 = (FIX / "import" / "ethanol_orca6.out").read_text()
    (dest / "s000" / "job.out").write_text(orca6)
    (dest / "s001" / "job.out").write_text("ORCA crashed\n")
    got = labelling.import_bundle(proj, b["id"])
    assert len(got) == 1 and proj.path("qm", b["id"], "s000.json").exists()


@pytest.mark.slow
@pytest.mark.orca
@pytest.mark.mace
def test_a_small_fine_tune_runs_and_reproduces_its_logged_test_errors(tmp_path, monkeypatch):
    """The gate (docs/phase5.md 5.4): regions of a cured network labelled with GFN2-xTB here, a training set, the
    fine-tune bundle's seed job run with bash on this PC's GPU (6 epochs from MACE-OFF24 medium), the import: the
    model's logged test errors are reproduced here."""
    torch_ok = subprocess.run([str(_mace_python()), "-I", "-c", "import torch; print(torch.cuda.is_available())"],
                              capture_output=True, text=True, env=_clean_env()).stdout.strip()
    if torch_ok != "True" or shutil.which("bash") is None:
        pytest.skip("needs CUDA in the MACE environment and bash")
    from molforge.core import tools
    from molforge.core.io.lammps_data import read_data
    from molforge.core.potentials import list_all
    from molforge.core.project import Project
    from molforge.core.qm import labelling
    from molforge.core.qm.orca import QMJob
    from molforge.core.remote import scheduler as sch
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources
    lib = os.environ.get("MOLFORGE_TEST_POTENTIAL_DIR")    # a copy of a Potential Manager library holding the
    if not lib:                                             # foundation; never the user's own home (core.home)
        pytest.skip("set MOLFORGE_TEST_POTENTIAL_DIR to a potentials library with MACE-OFF24 medium")
    monkeypatch.setenv("MOLFORGE_POTENTIAL_DIR", lib)
    fnd = next((p for p in list_all() if p.kind == "mace" and p.name.startswith("MACE-OFF24")), None)
    if fnd is None:
        pytest.skip("MACE-OFF24 medium is not in this PC's Potential Manager")
    q = tmp_path / "out.data"
    q.write_bytes(gzip.open(FIX / "eventlog_cure" / "out.data.gz").read())
    regs = labelling.sample_regions([read_data(q)], 30, radius=3.0, max_atoms=60)
    res = labelling.run_here(regs, QMJob(kind="engrad", level="xtb", nprocs=4), tmp_path / "labels")
    ts = ft.build_training_set(res, tmp_path / "ts")
    prof = ClusterProfile(alias="mycluster", host="login.hpc.example.edu", user="you", scheduler="slurm",
                          workdir="/work/you/molforge", su_per_gpu_hour=64.0)
    proj = Project.create(tmp_path / "p", git=False)
    env_dir = Path(tools.mace().require()).parent
    posix = subprocess.run(["bash", "-c", f'cygpath -u "{env_dir}" 2>/dev/null || echo "{env_dir.as_posix()}"'],
                           capture_output=True, text=True).stdout.strip()
    monkeypatch.setattr(sch, "setup_lines", lambda env, install=None: [f'export PATH="{posix}:{posix}/Scripts:$PATH"'])
    b = ft.export_bundle(proj, ts, ft.FineTuneSpec(foundation=fnd.sha256, name="gate", seeds=[7], max_epochs=6,
                                                   batch_size=4), prof,
                         Resources(partition="gpu", gpus=1, walltime_min=60, account="hpc_alloc_B"))
    run = proj.path("results", b["id"])
    shutil.copytree(b["folder"], run)
    subprocess.run(["bash", "job.slurm"], cwd=run / "seed_7", capture_output=True, text=True, timeout=3600,
                   env=_clean_env())
    assert (run / "seed_7" / ".molforge_exit").read_text().strip() == "0", (run / "seed_7" / "train.out").read_text()[-2000:]
    monkeypatch.setenv("MOLFORGE_POTENTIAL_DIR", str(tmp_path / "library"))   # the fine-tune: a scratch library
    prof.save()
    out = ft.import_bundle(proj, b["id"])
    s = out["seeds"][0]
    assert not out["problems"], out["problems"]
    assert s["logged"] and s["here"]["frames"] == ts.counts["test"]
    assert ft.agree(s["logged"], s["here"]), (s["logged"], s["here"])


def _mace_python():
    from molforge.core import tools
    return tools.mace().require()


def _clean_env():
    from molforge.core import tools
    return tools.foreign_python_env()
