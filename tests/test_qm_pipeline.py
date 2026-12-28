"""RESP's QM cost pipeline (decision 2026-11-16): HF single points on all xtb conformers in the
window, full optimisation of the best 2–4, a cost estimate first, and the QM job bundle."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.ff import qmbundle, qmcost, resp
from molforge.core.project import Project
from molforge.core.remote.profile import ClusterProfile
from molforge.core.remote.scheduler import Resources

BASH = shutil.which("bash")


# --------------------------------------------------------------------------- pure logic
def test_pick_for_opt_takes_the_best_two_and_up_to_four_within_the_window():
    assert resp.pick_for_opt([0.0]) == [0]
    assert resp.pick_for_opt([0.4, 0.0]) == [1, 0]                      # the best two always, best first
    assert resp.pick_for_opt([0.0, 2.5, 5.0]) == [0, 1]                 # the second is taken even if far
    assert resp.pick_for_opt([0.9, 0.0, 0.5, 3.0, 0.95]) == [1, 2, 0, 4]   # 3rd and 4th only within 1 kcal/mol
    assert resp.pick_for_opt([0.0, 0.1, 0.2, 0.3, 0.4, 0.5]) == [0, 1, 2, 3]   # never more than four
    assert resp.pick_for_opt([0.0, 0.0, 0.0]) == [0, 1, 2]              # ties keep the xtb order
    assert resp.pick_for_opt([0.0, 0.5, 0.6], max_opt=1) == [0]


def test_basis_function_count_matches_orca():
    eth = from_smiles("CCO", "ethanol")
    assert qmcost.n_basis_631gs(eth.elements) == 54                     # ORCA prints 54 for ethanol
    ipda = from_smiles("CC1(C)CC(N)CC(C)(CN)C1", "ipda")
    assert ipda.n_atoms == 34 and qmcost.n_basis_631gs(ipda.elements) == 212   # and 212 for isophorone diamine
    with pytest.raises(ValueError):
        qmcost.n_basis_631gs([35])


def test_estimate_reproduces_the_measured_runs_and_widens_when_extrapolating():
    eth, ipda = from_smiles("CCO", "e"), from_smiles("CC1(C)CC(N)CC(C)(CN)C1", "i")
    e = qmcost.estimate(eth.elements, 0, 2, nprocs=4, history=[])
    assert 15 < e.seconds < 60 and not e.large and not e.extrapolated   # measured: 2 optimisations, 20-40 s
    i = qmcost.estimate(ipda.elements, 0, 4, nprocs=4, history=[])
    assert 600 < i.seconds < 1300                                       # measured: 4 optimisations, 15 min
    dgeba = from_smiles("CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1", "dgeba")
    d = qmcost.estimate(dgeba.elements, 8, 4, nprocs=4, history=[])
    assert dgeba.n_atoms == 49 and d.large and d.extrapolated and d.n_basis == 398
    assert d.low < d.seconds < d.high and d.high / d.seconds > 2.5      # an honest range beyond the measured sizes
    text = d.text()
    assert "Estimated" in text and "range" in text and "extrapolated" in text and "job bundle" in text
    assert "8 single points + 4 optimisations" in text
    more_cores = qmcost.estimate(dgeba.elements, 8, 4, nprocs=16, history=[])
    assert more_cores.seconds < d.seconds


def test_estimate_learns_from_this_computers_own_timings():
    eth = from_smiles("CCO", "e")
    assert qmcost.load_history() == []
    for _ in range(3):
        qmcost.record(54, 4, 100.0, 5)                                  # this computer: 20 s per cycle, 8x slower
    own = qmcost.load_history()
    assert own == [(54, 4, 20.0)] * 3
    slow = qmcost.estimate(eth.elements, 0, 2, nprocs=4)
    fast = qmcost.estimate(eth.elements, 0, 2, nprocs=4, history=[])
    assert slow.seconds > 2 * fast.seconds and slow.own_timings == 3 and "on this computer" in slow.text()


class _FakeSearch:
    """Stands in for conformers.SearchResult: distinct, achiral 'conformers' with given xtb energies."""

    def __init__(self, s, rel_kcal):
        from molforge.core.ff import conformers as cf
        rng = np.random.default_rng(1)
        self.conformers = [cf.Conformer(s.positions + rng.normal(0, 0.4, s.positions.shape), e / cf.HARTREE_KCAL,
                                        f"xtb{i + 1}") for i, e in enumerate(rel_kcal)]
        self.notes, self.method = [], "fake"

    def relative_kcal(self):
        from molforge.core.ff import conformers as cf
        e0 = self.conformers[0].energy
        return [(c.energy - e0) * cf.HARTREE_KCAL for c in self.conformers]


def test_candidates_are_the_conformers_in_the_window_and_the_plan_counts_the_work():
    s = from_smiles("CCCO", "propanol")
    search = _FakeSearch(s, [0.0, 0.4, 1.1, 2.9, 3.4, 6.0])
    cands, notes = resp.hf_candidates(s, search, 3.0)
    assert [c.label for c in cands] == ["xtb1", "xtb2", "xtb3", "xtb4"] and not notes
    assert [c.label for c in resp.hf_candidates(s, search, 0.0)[0]] == ["xtb1"]      # strict: only xtb's best
    few, n2 = resp.hf_candidates(s, search, 3.0, max_sp=2)
    assert len(few) == 2 and "xtb3, xtb4" in n2[0]
    _, _, cost = resp.plan(s, search, 3.0, max_hf=4)
    assert (cost.n_single_points, cost.n_optimisations) == (4, 4)
    _, _, cost2 = resp.plan(s, _FakeSearch(s, [0.0, 0.4]), 3.0)
    assert (cost2.n_single_points, cost2.n_optimisations) == (0, 2)     # two candidates: both optimised, no SP stage


# --------------------------------------------------------------------------- with the real programs
@pytest.mark.orca
@pytest.mark.xtb
@pytest.mark.amber
def test_declining_the_estimate_runs_no_hf(tmp_path):
    s = from_smiles("CCO", "ethanol")
    seen = []
    with pytest.raises(resp.ChargeCancelled):
        resp.resp_orca(s, workdir=tmp_path, confirm=lambda est: seen.append(est) or False)
    assert len(seen) == 1 and seen[0].n_optimisations == 2 and seen[0].n_single_points == 0
    assert not list(tmp_path.glob("hf_*"))                              # the xtb search ran; no ORCA folder exists


@pytest.mark.orca
@pytest.mark.xtb
@pytest.mark.amber
@pytest.mark.slow
def test_single_points_rank_and_the_best_are_optimised_propanol(tmp_path):
    """1-propanol has more than two conformers in the window, so the single-point stage runs."""
    s = from_smiles("CCCO", "propanol")
    log = []
    r = resp.resp_orca(s, workdir=tmp_path, log=log.append)
    rows = [row for row in r.conformer_table if row["hf_sp_dE_kcal"] is not None]
    assert len(rows) > 2 and min(row["hf_sp_dE_kcal"] for row in rows) == 0
    optimised = [row for row in rows if row["hf"]]
    assert 2 <= len(optimised) <= 4
    cut = sorted(row["hf_sp_dE_kcal"] for row in rows)[1]
    assert all(row["hf"] or row["hf_sp_dE_kcal"] > min(cut, resp.OPT_WINDOW) for row in rows) or len(optimised) == 4
    fitted = [row for row in r.conformer_table if row["fitted"]]
    assert len(fitted) == 1 and fitted[0]["hf_dE_kcal"] == 0            # the lowest optimised HF minimum
    assert any("Estimated HF/6-31G* time" in m for m in log) and any("single point on" in m for m in log)
    assert abs(r.charges.sum()) < 1e-4 and "single points on all" in r.selection
    assert qmcost.load_history()                                        # timings recorded for the next estimate


def _profile(**kw) -> ClusterProfile:
    return ClusterProfile(alias="mock", host="login.example.edu", user="alice", auth="key", scheduler="slurm",
                          workdir="/work/alice/molforge", **kw)


@pytest.mark.xtb
def test_qm_bundle_needs_to_be_told_where_orca_is(tmp_path):
    proj = Project.create(tmp_path / "p", "qm")
    with pytest.raises(ValueError, match="how to find ORCA"):
        qmbundle.export_qm(proj, from_smiles("CCO", "ethanol"), _profile(), Resources(account="hpc_alloc_A", ntasks=4))


@pytest.mark.orca
@pytest.mark.xtb
@pytest.mark.amber
@pytest.mark.slow
@pytest.mark.skipif(BASH is None, reason="needs bash to run the bundle's job script")
def test_qm_bundle_run_and_import_gives_the_local_charges(tmp_path):
    """Export the QM bundle, run its job script under bash with the local ORCA standing in for the
    cluster's, copy it back, finish RESP here: same conformer, same charges as the all-local run."""
    from molforge.core import tools
    s = from_smiles("CCCO", "propanol")
    proj = Project.create(tmp_path / "p", "qm")
    orca = Path(tools.orca().path)
    b = qmbundle.export_qm(proj, s, _profile(qm_setup=["# ORCA is put on PATH by the test"]),
                           Resources(account="hpc_alloc_A", partition="single", ntasks=4, walltime_min=60))
    names = {p.name for p in b.folder.iterdir()}
    plan = json.loads((b.folder / "plan.json").read_text())
    assert {"job.slurm", "submit.sh", "README.txt", "plan.json"} <= names and len(plan["candidates"]) > 2
    assert all(f"cand_{c}.xyz" in names for c in plan["candidates"])
    assert b"\r" not in (b.folder / "job.slurm").read_bytes() and "import-qm" in (b.folder / "README.txt").read_text()
    remote = tmp_path / "work" / b.id
    shutil.copytree(b.folder, remote)
    shim = tmp_path / "bin"
    shim.mkdir()
    (shim / "orca").write_text(f'#!/bin/bash\nexec "{orca.as_posix()}" "$@"\n', newline="\n")
    os.chmod(shim / "orca", 0o755)
    (shim / "mpirun").write_text("#!/bin/bash\nexit 0\n", newline="\n")    # the job checks OpenMPI is on PATH
    os.chmod(shim / "mpirun", 0o755)
    env = {**os.environ, "PATH": f"{shim.as_posix()}{os.pathsep}{orca.parent}{os.pathsep}{os.environ['PATH']}"}
    assert subprocess.run([BASH, "-n", "job.slurm"], cwd=remote, env=env).returncode == 0
    run = subprocess.run([BASH, "job.slurm"], cwd=remote, env=env, capture_output=True, text=True, timeout=3000)
    assert (remote / ".molforge_exit").read_text().strip() == "0", run.stderr + (remote / "qm_error.txt").read_text() \
        if (remote / "qm_error.txt").exists() else run.stderr
    chosen = (remote / "chosen.txt").read_text().split()
    assert 2 <= len(chosen) <= 4
    dest = proj.path("results", b.id)
    shutil.copytree(remote, dest)
    via_bundle = resp.resp_orca(s, workdir=tmp_path / "a", qm_results=dest)
    local = resp.resp_orca(s, workdir=tmp_path / "b")
    assert sorted(chosen) == sorted(row["xtb"] for row in local.conformer_table if row["hf"] or
                                    any("merged" in n and row["xtb"] in n for n in local.notes) or
                                    any("dropped" in n and row["xtb"] in n for n in local.notes))
    assert np.abs(via_bundle.charges - local.charges).max() < 2e-4
    assert any("QM job bundle" in n for n in via_bundle.notes)
    with pytest.raises(resp.ChargeError, match="different molecule"):
        resp.resp_orca(from_smiles("CCCC", "butane"), workdir=tmp_path / "c", qm_results=dest)


def test_cluster_offer_and_qm_cores(monkeypatch):
    """The QM job bundle is offered for a large molecule or a long estimate here (user request 2026-11-20); local QM
    uses the chosen cores, else MOLFORGE_QM_CORES, else the physical cores."""
    from molforge.core.ff import qmcost
    small = qmcost.estimate([6] * 10 + [1] * 22, 7, 4, nprocs=4)
    assert not small.large
    assert small.offer_bundle == (small.seconds > qmcost.BUNDLE_SECONDS)
    long_small = qmcost.CostEstimate(**{**small.to_dict(), "seconds": 2 * 3600.0}, notes=[])
    assert long_small.offer_bundle and "cluster" in long_small.text()
    qmcost.set_default_nprocs(None)
    monkeypatch.setenv("MOLFORGE_QM_CORES", "6")
    assert qmcost.default_nprocs() == 6
    qmcost.set_default_nprocs(3)
    assert qmcost.default_nprocs() == 3
    qmcost.set_default_nprocs(None)
    monkeypatch.delenv("MOLFORGE_QM_CORES")
    assert qmcost.default_nprocs() == qmcost.physical_cores() >= 1


def test_a_bare_orca_folder_becomes_path_exports():
    """User report 2026-11-20: the set-up line was ORCA's folder; bash tried to run it and orca stayed off PATH."""
    out = qmbundle.setup_lines(["/work/u/Programs/orca_6.0.1_openmpi_4.1.6", "module load openmpi/4.1.3/gcc-11.2.0",
                                "/work/u/orca/orca", "export PATH=/x:$PATH"])
    assert 'export PATH="/work/u/Programs/orca_6.0.1_openmpi_4.1.6:$PATH"' in out
    assert 'export LD_LIBRARY_PATH="/work/u/Programs/orca_6.0.1_openmpi_4.1.6:${LD_LIBRARY_PATH:-}"' in out
    assert 'export PATH="/work/u/orca:$PATH"' in out
    assert "module load openmpi/4.1.3/gcc-11.2.0" in out and "export PATH=/x:$PATH" in out


@pytest.mark.xtb
@pytest.mark.skipif(BASH is None, reason="needs bash to run the bundle's job script")
def test_qm_job_says_why_it_stops(tmp_path):
    """Without orca, or without mpirun for a parallel run, the job stops at once and says why, in qm_error.txt and
    in the scheduler's output."""
    proj = Project.create(tmp_path / "p", "qm")
    where = (tmp_path / "nowhere").as_posix()
    if len(where) > 1 and where[1] == ":":                                  # C:/... -> /c/... (Git Bash), as on a cluster
        where = "/" + where[0].lower() + where[2:]
    b = qmbundle.export_qm(proj, from_smiles("CCO", "ethanol"), _profile(qm_setup=[where]),
                           Resources(account="hpc_alloc_A", ntasks=4, walltime_min=10))
    script = (b.folder / "job.slurm").read_text()
    assert 'export PATH="' in script and "nowhere:$PATH" in script
    env = {k: v for k, v in os.environ.items()}
    env["PATH"] = os.pathsep.join(d for d in env["PATH"].split(os.pathsep) if "ORCA" not in d.upper())
    r = subprocess.run([BASH, "job.slurm"], cwd=b.folder, env=env, capture_output=True, text=True, timeout=60)
    assert (b.folder / ".molforge_exit").read_text().strip() == "127"
    assert "export PATH=/path/to/orca_folder" in (b.folder / "qm_error.txt").read_text() and "orca is not" in r.stdout
    fake = tmp_path / "nowhere"
    fake.mkdir()
    (fake / "orca").write_text("#!/bin/bash\nexit 0\n", newline="\n")
    os.chmod(fake / "orca", 0o755)
    env["PATH"] = os.pathsep.join(d for d in env["PATH"].split(os.pathsep) if "mpi" not in d.lower())
    r = subprocess.run([BASH, "job.slurm"], cwd=b.folder, env=env, capture_output=True, text=True, timeout=60)
    if "mpirun" not in (b.folder / "qm_error.txt").read_text():
        pytest.skip("an mpirun is on this computer's PATH")
    assert "OpenMPI" in r.stdout


@pytest.mark.xtb
def test_a_qm_bundle_names_its_account_and_projected_sus(tmp_path):
    """Every bundle names its account and shows its SUs (user rule 2026-11-22; QM bundles since 2026-12-03), and the
    projection goes into the SU ledger. A caller can give the README's finishing step (cellulose: its own)."""
    from molforge.core.remote import allocations
    proj = Project.create(tmp_path / "p", "qm")
    b = qmbundle.export_qm(proj, from_smiles("CCO", "ethanol"), _profile(qm_setup=["module load orca"]),
                           Resources(ntasks=8, walltime_min=30, account="alloc_x"),
                           finish="molforge cellulose-prepare P C --qm-results R/{bid}", plan_extra={"cellulose": 1})
    readme = (b.folder / "README.txt").read_text()
    su, line = qmbundle.su_projection(b.estimate, 8)
    assert su == pytest.approx(b.estimate.seconds / 3600 * 8) and "8 cores" in line
    assert "Charged to: allocation alloc_x" in readme and f"Projected:  {line}" in readme
    assert "ALLOCATION" not in readme and f"--qm-results R/{b.id}" in readme and "import-qm" not in readme
    assert "#SBATCH --account=alloc_x" in (b.folder / "job.slurm").read_text()
    plan = json.loads((b.folder / "plan.json").read_text())
    assert plan["account"] == "alloc_x" and plan["su_projected"] == pytest.approx(su, abs=0.01) and plan["cellulose"]
    assert any(c.get("job") == b.id for c in allocations.load()["charges"])
    from molforge.core.remote.scheduler import MissingAccount
    with pytest.raises(MissingAccount):                # refused before the conformer search (user 2026-12-06)
        qmbundle.export_qm(proj, from_smiles("CCO", "ethanol"), _profile(qm_setup=["module load orca"]),
                           Resources(ntasks=8, walltime_min=30))
