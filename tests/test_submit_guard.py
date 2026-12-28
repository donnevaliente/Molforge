"""Never the same runs twice on the cluster (user, 2026-12-22): the lock every submit.sh takes, multi-job scripts that
finish a part-way submission instead of refusing it, and the same-runs check across bundles. The scripts are run
with the real bash and a fake sbatch; the submit paths against the in-process mock cluster, never a real one."""
from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest

from molforge.core.remote import guard
from molforge.core.remote import multibundle as mb
from molforge.core.remote.connection import LoopThread, RemoteSession

from .mock_cluster import MockCluster, ScriptedPrompter

BASH = shutil.which("bash")


# ---- the fingerprint
def _bundle(root: Path, bid: str, text="run 1\n") -> Path:
    d = root / bid
    (d / "runs" / "a").mkdir(parents=True)
    (d / "runs" / "a" / "in.lammps").write_text(text + f"# bundle {bid}\n")
    (d / "job_01.slurm").write_text(f"#SBATCH -J {bid}\n")
    (d / "README.txt").write_text(f"bundle {bid}\n")
    (d / "submit.sh").write_text("#!/bin/bash\n")
    (d / ".molforge_jobids").write_text("job_01.slurm 1\n")
    return d


def test_the_fingerprint_is_the_runs_not_the_scripts_or_the_bundle_id(tmp_path):
    _bundle(tmp_path, "b-1"), _bundle(tmp_path, "b-2")
    (tmp_path / "b-2" / "job_01.slurm").write_text("#SBATCH -J other\n#SBATCH -A elsewhere\n")
    assert guard.fingerprint(tmp_path / "b-1", "b-1") == guard.fingerprint(tmp_path / "b-2", "b-2")
    _bundle(tmp_path, "b-3", text="run 2\n")
    assert guard.fingerprint(tmp_path / "b-3", "b-3") != guard.fingerprint(tmp_path / "b-1", "b-1")


def test_the_same_runs_are_refused_unless_sent_again(tmp_path):
    _bundle(tmp_path, "b-1"), _bundle(tmp_path, "b-2")
    guard.record(tmp_path, "b-1", guard.check(tmp_path, "b-1"), ids=["111"])
    with pytest.raises(guard.DuplicateRunsError, match=r"b-1 \(submitted .*job 111\)") as e:
        guard.check(tmp_path, "b-2")
    assert "--again" in str(e.value)
    fp = guard.check(tmp_path, "b-2", again=True)
    guard.record(tmp_path, "b-2", fp, ids=["222"], again=True)
    with pytest.raises(guard.DuplicateRunsError, match="b-2"):        # b-1 sent again would repeat b-2's runs
        guard.check(tmp_path, "b-1")
    (tmp_path / guard.REGISTRY).write_text("{ damaged")
    assert guard.check(tmp_path, "b-2") == fp                         # a damaged record never blocks


# ---- the scripts themselves, with bash and a fake sbatch
def _fake_sbatch(tmp_path: Path, fail_on: str | None = None) -> dict:
    b = tmp_path / "bin"
    b.mkdir(exist_ok=True)
    n = tmp_path / "count"
    n.write_text("100")
    fail = f'case "$*" in *{fail_on}*) echo "sbatch: error: QOSMaxSubmitJobPerUserLimit" >&2; exit 1;; esac\n' \
        if fail_on else ""
    (b / "sbatch").write_text("#!/bin/bash\n" + fail + f'i=$(( $(cat "{n.as_posix()}") + 1 )); '
                              f'echo $i > "{n.as_posix()}"; echo $i\n', newline="\n")
    (b / "sbatch").chmod(0o755)
    env = dict(os.environ)
    env["PATH"] = str(b) + os.pathsep + env["PATH"]
    return env


def _run(folder: Path, env) -> subprocess.CompletedProcess:
    return subprocess.run([BASH, "submit.sh"], cwd=folder, env=env, capture_output=True, text=True, timeout=60)


needs_bash = pytest.mark.skipif(BASH is None, reason="no bash here")


@needs_bash
def test_a_multi_job_script_finishes_a_part_way_submission_and_never_repeats_a_job(tmp_path):
    from molforge.core.sorption.bundle import SUBMIT_SH
    d = tmp_path / "b"
    d.mkdir()
    for j in ("job_01.slurm", "job_02.slurm", "job_03.slurm"):
        (d / j).write_text("#!/bin/bash\n")
    (d / "submit.sh").write_text(SUBMIT_SH, newline="\n")
    r = _run(d, _fake_sbatch(tmp_path, fail_on="job_02"))           # the queue limit stops it after job 1
    assert r.returncode == 1 and (d / ".molforge_jobids").read_text() == "job_01.slurm 101\n"
    assert not (d / guard.LOCK).exists()                              # the lock goes when the script ends
    r = _run(d, _fake_sbatch(tmp_path))
    assert r.returncode == 0 and "job_01.slurm: already submitted as job 101; skipped" in r.stdout
    assert (d / ".molforge_jobids").read_text().split("\n")[:3] == ["job_01.slurm 101", "job_02.slurm 101",
                                                                    "job_03.slurm 102"]
    r = _run(d, _fake_sbatch(tmp_path))                               # all listed: nothing sent
    assert r.returncode == 0 and r.stdout.count("skipped") == 3 and "already submitted" in r.stdout
    assert len((d / ".molforge_jobids").read_text().splitlines()) == 3


@needs_bash
@pytest.mark.parametrize("which", ["single", "multi", "barriers", "speed"])
def test_every_submit_script_stops_while_another_submission_holds_the_lock(tmp_path, which):
    d = tmp_path / "b"
    d.mkdir()
    if which == "single":
        from molforge.core.remote.bundle import SUBMIT_SH
        text = SUBMIT_SH.format(submit_exe="sbatch", queue_cmd="squeue",
                                submit_lines="sbatch --parsable job.slurm > .molforge_jobid")
        (d / "job.slurm").write_text("#!/bin/bash\n")
    elif which == "multi":
        from molforge.core.sorption.bundle import SUBMIT_SH as text
        (d / "job_01.slurm").write_text("#!/bin/bash\n")
    elif which == "barriers":
        from molforge.core.react.barriers import SUBMIT_SH as text
        (d / "p1").mkdir()
        (d / "p1" / "job.slurm").write_text("#!/bin/bash\n")
    else:
        from molforge.core.benchmark import SPEED_SUBMIT_SH
        text = SPEED_SUBMIT_SH.replace("LOCKLINES\n", guard.LOCK_SH).replace("JOBS", "a")
    assert guard.LOCK_SH in text
    (d / "submit.sh").write_text(text, newline="\n")
    (d / guard.LOCK).mkdir()                                          # another submission is running
    env = _fake_sbatch(tmp_path)
    r = _run(d, env)
    assert r.returncode == 1 and "Another submission of this bundle is running" in r.stdout
    assert (tmp_path / "count").read_text().strip() == "100"          # sbatch never ran
    assert (d / guard.LOCK).is_dir()                                  # and the other's lock is left alone


@needs_bash
def test_a_barrier_pathway_already_submitted_is_skipped(tmp_path):
    from molforge.core.react.barriers import SUBMIT_SH
    d = tmp_path / "b"
    for p in ("p1", "p2"):
        (d / p).mkdir(parents=True)
        (d / p / "job.slurm").write_text("#!/bin/bash\n")
    (d / "submit.sh").write_text(SUBMIT_SH, newline="\n")
    env = _fake_sbatch(tmp_path)
    assert _run(d, env).returncode == 0
    assert (d / "p1" / ".molforge_jobid").read_text().strip() == "101"
    r = _run(d, env)
    assert r.stdout.count("skipped") == 2 and (tmp_path / "count").read_text().strip() == "102"


# ---- the submit paths
@pytest.fixture
def cluster(tmp_path):
    c = MockCluster(tmp_path / "cluster")
    LoopThread.get().run(c.start())
    yield c
    LoopThread.get().run(c.stop())


@pytest.mark.remote
def test_a_re_exported_multi_job_bundle_is_refused_then_sent_when_asked(cluster, tmp_path):
    from .test_multibundle import _exported
    root, prof, b = _exported(cluster, tmp_path, n=4)
    import time

    from molforge.core.sorption import bundle as sb
    time.sleep(1.1)                                                   # bundle ids are stamped to the second
    runs = sorted((tmp_path / "prep").iterdir())
    b2 = sb.export(root, runs, prof, "hpc_alloc_A", 1.0, "methane_298K", importer="solvation-analyse",
                   kind="solvation")
    assert b2["id"] != b["id"]
    s = RemoteSession(prof, ScriptedPrompter())
    try:
        mb.submit(root, s, b["id"])
        n = len(cluster.jobs)
        with pytest.raises(guard.DuplicateRunsError, match=b["id"]):
            mb.submit(root, s, b2["id"])
        assert len(cluster.jobs) == n and not cluster.local(mb.plan(root, b2["id"])["remote_dir"]).exists()
        r = mb.submit(root, s, b2["id"], again=True)
        assert not r["already"] and len(cluster.jobs) == 2 * n
    finally:
        s.close()


@pytest.mark.remote
def test_a_part_way_multi_job_submission_is_finished_not_refused(cluster, tmp_path):
    from .test_multibundle import _exported
    root, prof, b = _exported(cluster, tmp_path)                     # 2 jobs
    bid = b["id"]
    s = RemoteSession(prof, ScriptedPrompter())
    try:
        mb.submit(root, s, bid)
        rdir = cluster.local(mb.plan(root, bid)["remote_dir"])
        first = (rdir / ".molforge_jobids").read_text().splitlines()[0]
        (rdir / ".molforge_jobids").write_text(first + "\n")         # as if job 2 had not gone
        n = len(cluster.jobs)
        r = mb.submit(root, s, bid)
        assert not r["already"] and len(r["ids"]) == 2 and len(cluster.jobs) == n + 1
        assert r["ids"][first.split()[0]] == first.split()[1]
        assert mb.submit(root, s, bid)["already"] and len(cluster.jobs) == n + 1
    finally:
        s.close()


@pytest.mark.remote
def test_a_single_job_bundle_with_the_same_runs_is_refused_unless_again(cluster, tmp_path):
    from molforge.core.remote import bundle

    from .test_bundle_fetch import RES, _mock_profile, _project
    prof = _mock_profile(cluster)
    proj, pf = _project(tmp_path)
    (b1,) = bundle.export_files(proj, pf, prof, RES, "x")
    (b2,) = bundle.export_files(proj, pf, prof, RES, "x")
    s = RemoteSession(prof, ScriptedPrompter())
    try:
        bundle.submit_bundle(proj, s, b1.job.id)
        (item,) = bundle.submit_bundles(proj, s, [b2.job.id])
        assert "DuplicateRunsError" in item["error"] and b1.job.id in item["error"] and len(cluster.jobs) == 1
        assert not bundle.submit_bundle(proj, s, b2.job.id, again=True)["already"] and len(cluster.jobs) == 2
    finally:
        s.close()


def test_a_duplicate_names_how_the_earlier_job_ended(tmp_path):
    from molforge.core.remote import guard
    res = tmp_path / "r"
    assert guard.outcome(res) is None                                   # nothing fetched
    res.mkdir()
    (res / ".molforge_status").write_text("running\n", encoding="utf-8")
    assert guard.outcome(res) == "still running when last fetched"
    (res / "slurm-1.out").write_text("slurmstepd: error: *** JOB 1 ON n1 CANCELLED AT 2026-12-26T19:15:23 ***\n",
                                     encoding="utf-8")
    assert guard.outcome(res) == "cancelled before it ran"
    (res / "slurm-1.out").write_text("*** JOB 1 ON n1 CANCELLED AT 2026 DUE TO TIME LIMIT ***\n", encoding="utf-8")
    assert guard.outcome(res) == "stopped at the time limit"
    (res / "slurm-1.out").write_text("done\n", encoding="utf-8")
    (res / ".molforge_status").write_text("completed\n", encoding="utf-8")
    assert guard.outcome(res) == "completed"
    e = guard.DuplicateRunsError("B", [{"bundle": "A", "ids": ["1"], "outcome": "cancelled before it ran"}])
    assert "did not complete" in str(e) and "cancelled before it ran" in str(e)
    e = guard.DuplicateRunsError("B", [{"bundle": "A", "ids": ["1"], "outcome": "completed"}])
    assert "did not complete" not in str(e)
