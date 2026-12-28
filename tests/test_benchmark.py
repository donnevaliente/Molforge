"""The charge benchmark job array (molforge/core/benchmark.py): reference data, inputs, the array job
script, and the analysis, end to end with the real local LAMMPS and stand-ins for SLURM."""
import json
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from molforge.core import benchmark as bm

from .test_bundle import BASH, FIX, RES, _profile, needs_bash


def test_every_reference_has_a_source():
    assert len(bm.EXPERIMENT) == 7
    for key, liq in bm.EXPERIMENT.items():
        assert liq.density and liq.dhvap, key
        for r in [*liq.density, *liq.dhvap]:
            assert r.source and r.read_at and r.value > 0, (key, r)
            assert abs(r.T - liq.T) < 5.5, (key, r.T)              # measured at (or next to) the simulated T
        assert 0.6 < liq.rho_ref() < 1.2
    assert bm.EXPERIMENT["dimethyl_disulfide"].T == 303.15           # its only measured density is at 303.15 K
    assert "supplier" in bm.EXPERIMENT["benzophenone_imine"].density[0].source.lower() + \
        bm.EXPERIMENT["benzophenone_imine"].density[0].read_at.lower()
    assert abs(bm.R_KCAL - 1.987204e-3) < 1e-9


def test_the_liquid_input_detects_the_end_of_equilibration():
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.model.system import Cell
    s = from_smiles("CO", "methanol")
    s.cell = Cell.orthorhombic(20, 20, 20)
    s.meta["styles"] = {"units": "real", "atom_style": "full", "pair_style": "lj/cut/coul/long 10.0"}
    text = bm.liquid_input(s, 298.15, 7)
    blk = int(bm.BLOCK_PS * 1000)
    assert f"fix             blocks all ave/time 10 {blk // 10} {blk} v_rho" in text
    assert f"run             {int(bm.EQUIL_MIN_NS * 1e6)}" in text                       # the minimum 1 ns
    assert f"variable        k loop {int((bm.EQUIL_MAX_NS - bm.EQUIL_MIN_NS) * 1000 / bm.BLOCK_PS)}" in text
    assert 'jump SELF equilibrated' in text and "MOLFORGE_EQUIL_NOT_CONVERGED" in text
    assert text.index("label           equilibrated") < text.index(f"run             {int(bm.PROD_NS * 1e6)}")
    gas = bm.gas_input(s, 298.15, 9)
    assert "boundary        s s s" in gas and "kspace" not in gas and "fix             lang all langevin" in gas
    assert "lj/cut/coul/cut" in gas and f"run             {int(bm.GAS_NS * 1e6)}" in gas


@needs_bash
@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
@pytest.mark.slow
@pytest.mark.lammps_gpu                         # the job's liquid runs with -sf gpu
def test_the_job_array_runs_and_is_analysed(tmp_path, monkeypatch):
    """Two liquids, one replica each, every length shrunk: export the bundle, run its job script for both array
    tasks under bash (SLURM and module are stand-ins; LAMMPS is the real local build, on this GPU), analyse."""
    from molforge.core import tools
    from molforge.core import workflow as wf
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.project import Project
    for k, v in (("EQUIL_MIN_NS", 0.002), ("BLOCK_PS", 1), ("EQUIL_MAX_NS", 0.005), ("EQUIL_TOL", 0.5),
                 ("PROD_NS", 0.004), ("GAS_EQUIL_PS", 1), ("GAS_NS", 0.004), ("THERMO_EVERY", 50)):
        monkeypatch.setattr(bm, k, v)
    proj = Project.create(tmp_path / "proj", "bench")
    mols = {}
    for key in ("methanol", "dimethyl_disulfide"):
        s = from_smiles(bm.EXPERIMENT[key].smiles, key)
        wf.parametrize(s, "gasteiger", workdir=tmp_path / "ff" / key)
        mols[key] = s
    b = bm.export_bundle(proj, mols, _profile(), RES, replicas=1, n_molecules=20, liquids=list(mols))
    job = (b.folder / "job.slurm").read_text()
    assert "#SBATCH --array=1-2" in job and "#SBATCH --output=slurm-%A_%a.out" in job
    assert "in.gas" not in job and "-sf gpu -pk gpu 1 > screen.liquid" in job      # the gas phase runs here
    assert not list(b.folder.glob("t*.in.gas"))
    readme = (b.folder / "README.txt").read_text()
    assert "job array" in readme and "t02" in readme and "analyse" in readme
    for ln in readme.splitlines():                                    # every ssh line has the key and the host
        if ln.strip().startswith("ssh "):
            key = '"C:/Users/alice/.ssh/id_ed25519"' if os.name == "nt" else "C:/Users/alice/.ssh/id_ed25519"
            assert "alice@login.example.edu" in ln and f"-i {key}" in ln, ln       # quoted for cmd only on Windows
            assert "$" not in ln, ln                                     # nothing a local shell would expand
    assert "bash status.sh" in readme and (b.folder / "status.sh").exists()
    row = next(j for j in proj.jobs() if j["id"] == b.job.id)
    prov = json.loads(row["provenance"])
    assert prov["bundle"] and "mixed" in prov["lammps_gpu_precision_expected"] and prov["lammps"]["exe"] == "lmp_mpi"
    assert prov["benchmark"]["gas_phase"].startswith("on the user")
    assert prov["benchmark"]["polarisation_correction"] == "none"
    # the same array on CPU cores (the benchmark's choice): no GPU flags, the CPU build, said in the README
    from molforge.core.remote.scheduler import Resources
    cpu = Resources(partition="single", nodes=1, ntasks=8, cpus_per_task=1, gpus=0, walltime_min=960, account="acct")
    bc = bm.export_bundle(proj, mols, _profile(), cpu, replicas=1, n_molecules=20, liquids=list(mols), validate=False)
    jc = (bc.folder / "job.slurm").read_text()
    assert "--ntasks=8" in jc and "--partition=single" in jc and "gres" not in jc and "-sf gpu" not in jc
    assert "the liquid box on 8 CPU cores" in (bc.folder / "README.txt").read_text()
    pc = json.loads(next(j for j in proj.jobs() if j["id"] == bc.job.id)["provenance"])
    assert pc["lammps_gpu_precision_expected"].startswith("none: CPU build") and pc["liquid_runs_on"].startswith("CPU")
    # the stand-ins: SLURM's srun runs the command; lmp_mpi is this computer's LAMMPS
    bin_ = tmp_path / "bin"
    bin_.mkdir()
    lmp = Path(tools.lammps().require()).as_posix()
    for name, body in (("srun", 'while [ $# -gt 0 ]; do case "$1" in --overlap|--exact) shift;; -n|-c) shift 2;; '
                                '*) break;; esac; done\nexec "$@"\n'),
                       ("sbatch", 'echo "sbatch: 12.34 SUs estimated for this job."\necho "Submitted batch job 77"\n'),
                       ("lmp_mpi", 'for a in "$@"; do if [ "$a" = "-h" ]; then cat "' + (FIX / "lmp_h_29Aug2024u4_linux_intelmpi.txt").as_posix()
                        + '"; exit 0; fi; done\nexec "' + lmp + '" "$@"\n'),
                       ("nvidia-smi", 'echo "|   0  Local GPU      On  | 00000000:3B:00.0 Off |"\n')):
        (bin_ / name).write_text("#!/bin/bash\n" + body, encoding="utf-8", newline="\n")
        os.chmod(bin_ / name, 0o755)
    (bin_ / "env.sh").write_text('module() { :; }\nexport -f module\n', encoding="utf-8", newline="\n")
    env = {**os.environ, "PATH": f"{bin_}{os.pathsep}{os.environ['PATH']}", "BASH_ENV": (bin_ / "env.sh").as_posix()}
    remote = tmp_path / "work" / b.job.id
    shutil.copytree(b.folder, remote)
    for task in (1, 2):
        r = subprocess.run([BASH, "job.slurm"], cwd=remote, env={**env, "SLURM_ARRAY_TASK_ID": str(task)},
                           capture_output=True, text=True, timeout=900)
        (remote / f"slurm-4242_{task}.out").write_text(r.stdout + r.stderr)
        assert r.returncode == 0, (task, r.stdout[-2000:], r.stderr[-2000:],
                                   (remote / f"t{task:02d}" / "screen.liquid").read_text()[-3000:]
                                   if (remote / f"t{task:02d}" / "screen.liquid").exists() else "")
        d = remote / f"t{task:02d}"
        assert (d / ".molforge_status").read_text().strip() == "completed"
    from molforge.core.remote import bundle as rb
    imp = rb.import_results(proj, b.job.id, source=remote)            # the Jobs page's Import Results
    assert imp["status"] == "completed" and imp["info"]["tasks"] == {1: "0", 2: "0"}
    (remote / "t02" / ".molforge_exit").unlink()                       # a task still running
    assert rb.read_status(remote)[0] == "running"
    (remote / "t02" / ".molforge_exit").write_text("1\n")
    st, info = rb.read_status(remote)
    assert st == "failed" and info["failed_tasks"] == [2]
    (remote / "t02" / ".molforge_exit").write_text("0\n")
    st = subprocess.run([BASH, "status.sh"], cwd=remote, capture_output=True, text=True)
    assert "t01  exit=0  completed" in st.stdout and "t02  exit=0  completed" in st.stdout, st.stdout
    gas = bm.run_gas_local(mols, tmp_path / "gas", replicas=1)           # on this computer's CPU
    assert set(gas) == {("methanol", 1), ("dimethyl_disulfide", 1)} and all(g["sampled_ps"] > 3 for g in gas.values())
    again = bm.run_gas_local(mols, tmp_path / "gas", replicas=1)         # a finished run is not repeated
    assert again[("methanol", 1)]["e_gas"] == gas[("methanol", 1)]["e_gas"]
    assert bm.summarise(remote)["tasks"][0]["problems"] == ["the gas-phase run did not finish"]
    rep = bm.summarise(remote, tmp_path / "gas")
    assert set(rep["liquids"]) == {"methanol", "dimethyl_disulfide"}
    for t in rep["tasks"]:
        assert not t["problems"], t["problems"]
        assert t["equilibration_converged"] and t["equilibrated_at_ps"] is not None
        assert t["equilibrated_at_ps"] <= 100_000                          # ps (the log value is fs)
        assert t["gas"]["sampled_ps"] > 3.0 and np.isfinite(t["dhvap_kj"]["mean"])
        assert t["provenance"]["accelerated_styles"]                       # read from screen.liquid
        assert t["provenance"]["gpu_precision"] in ("mixed", "double", "single")
    m = rep["liquids"]["dimethyl_disulfide"]
    assert m["T"] == 303.15 and m["polarisation_correction"].startswith("none") and "density" in m and "dhvap" in m
    # the speed tests for the budget options, from the finished tasks
    monkeypatch.setattr(bm, "SPEED_LIQUIDS", ("methanol", "dimethyl_disulfide"))
    monkeypatch.setattr(bm, "SPEED_PS", 2)
    sb = bm.export_speed_bundle(proj, remote, _profile(), "acct")
    for f in ("job_gpu.slurm", "job_cpu.slurm", "job_probe.slurm", "methanol.in.speed", "dimethyl_disulfide.final.data"):
        assert (sb.folder / f).exists(), f
    gpu = (sb.folder / "job_gpu.slurm").read_text()
    assert "--gres=gpu:1" in gpu and "--cpus-per-task=4" in gpu and "-sf hybrid gpu omp -pk gpu 1 -pk omp 4" in gpu
    assert gpu.count("&\n") == 6 and "srun --overlap -n 4 -c 1" in gpu           # 3 copies per liquid; 4 ranks
    assert "--gres=gpu:4" in (sb.folder / "job_probe.slurm").read_text()
    assert "srun -n 64 -c 1" in (sb.folder / "job_cpu.slurm").read_text()
    sr = tmp_path / "work" / sb.job.id
    shutil.copytree(sb.folder, sr)
    r = subprocess.run([BASH, "submit.sh"], cwd=sr, env=env, capture_output=True, text=True, timeout=60)
    assert r.returncode == 0 and (sr / ".molforge_jobid").read_text().count("12.34 SUs estimated") == 3
    for job in ("job_gpu.slurm", "job_cpu.slurm", "job_probe.slurm"):
        r = subprocess.run([BASH, job], cwd=sr, env=env, capture_output=True, text=True, timeout=900)
        assert r.returncode == 0, (job, r.stdout[-1500:], r.stderr[-1500:])
    sp = bm.speed_report(sr)
    assert sp["su_estimates"] == {"job_gpu.slurm": 12.34, "job_cpu.slurm": 12.34, "job_probe.slurm": 12.34}
    for liq in ("methanol", "dimethyl_disulfide"):
        cases = sp["cases"][liq]
        assert set(cases) == {"g1c1", "g1t4", "g4r1", "share3", "cpu64"}, cases
        assert all(c["complete"] and c["aggregate_ns_day"] > 0 for c in cases.values()), cases
        assert cases["share3"]["processes"] == 3
    # round 2: more threads per GPU; CPU runs on fewer cores, each its own job
    s2 = bm.export_speed_bundle(proj, remote, _profile(), "acct", round_=2)
    names = ["job_gpu.slurm", "job_cpu8.slurm", "job_cpu16.slurm", "job_cpu32.slurm"]
    assert "for j in " + " ".join(names) + "; do" in (s2.folder / "submit.sh").read_text()
    g2 = (s2.folder / "job_gpu.slurm").read_text()
    assert "--cpus-per-task=16" in g2 and "-pk omp 16" in g2 and "-pk omp 8" in g2 and "&\n" not in g2
    assert "srun -n 16 -c 1" in (s2.folder / "job_cpu16.slurm").read_text()
    assert "probe" not in (s2.folder / "README.txt").read_text()
    sr2 = tmp_path / "work" / s2.job.id
    shutil.copytree(s2.folder, sr2)
    r = subprocess.run([BASH, "submit.sh"], cwd=sr2, env=env, capture_output=True, text=True, timeout=60)
    assert r.returncode == 0 and (sr2 / ".molforge_jobid").read_text().count("12.34 SUs estimated") == 4
    for job in names:
        r = subprocess.run([BASH, job], cwd=sr2, env=env, capture_output=True, text=True, timeout=900)
        assert r.returncode == 0, (job, r.stdout[-1500:], r.stderr[-1500:])
    sp2 = bm.speed_report(sr2)
    assert set(sp2["su_estimates"]) == set(names)
    for liq in ("methanol", "dimethyl_disulfide"):
        assert set(sp2["cases"][liq]) == {"g1t8", "g1t16", "cpu8", "cpu16", "cpu32"}, sp2["cases"][liq]
        assert all(c["complete"] for c in sp2["cases"][liq].values())
