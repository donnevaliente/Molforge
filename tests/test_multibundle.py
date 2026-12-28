"""Multi-job bundles (sorption, solvation, water): submit, check and fetch over the person's own sign-in, against the
in-process mock cluster (tests/mock_cluster.py), never a real one."""
from __future__ import annotations

import json
import shutil

import pytest

from molforge.core.remote import multibundle as mb
from molforge.core.remote.connection import LoopThread, RemoteSession
from molforge.core.sorption import bundle as sb

from .mock_cluster import MockCluster, ScriptedPrompter
from .test_bundle_fetch import _mock_profile

pytestmark = pytest.mark.remote


@pytest.fixture
def cluster(tmp_path):
    c = MockCluster(tmp_path / "cluster")
    LoopThread.get().run(c.start())
    yield c
    LoopThread.get().run(c.stop())


def _exported(c, tmp_path, n=20, importer="solvation-analyse", kind="solvation"):
    prof = _mock_profile(c)
    root = tmp_path / "work"
    runs = []
    for i in range(n):
        d = tmp_path / "prep" / f"w{i:02d}_r1"
        d.mkdir(parents=True)
        (d / "in.fep").write_text("# window\n")
        (d / "meta.json").write_text("{}")
        runs.append(d)
    b = sb.export(root, runs, prof, "hpc_alloc_A", 1.0, "methane_298K", importer=importer, kind=kind)
    return root, prof, b


def test_submit_records_every_job_number_and_check_follows_them(cluster, tmp_path):
    root, prof, b = _exported(cluster, tmp_path)
    bid = b["id"]
    assert mb.find(root) == [bid] and mb.importer(root, bid) == "solvation-analyse"
    plan = json.loads((root / "bundles" / bid / "plan.json").read_text())
    assert plan["importer"] == "solvation-analyse" and plan["kind"] == "solvation"
    assert "molforge submit-bundle" in (root / "bundles" / bid / "README.txt").read_text()
    s = RemoteSession(prof, ScriptedPrompter())
    try:
        assert mb.check(root, s, bid)["outcome"] == "not uploaded"
        r = mb.submit(root, s, bid)
        assert not r["already"] and len(r["ids"]) == len(b["jobs"]) == 2         # 16 + 8 cores for 20 runs
        rdir = cluster.local(plan["remote_dir"])
        assert (rdir / "runs" / "w03_r1" / "in.fep").exists()                     # the runs went up with it
        again = mb.submit(root, s, bid)
        assert again["already"] and again["ids"] == r["ids"] and len(cluster.jobs) == 2
        seen = mb.check(root, s, bid)
        assert seen["outcome"] in ("pending", "running") and not seen["finished"]
        for d in (rdir / "runs").iterdir():
            (d / ".exit").write_text("0\n")
        done = mb.check(root, s, bid)
        assert done["finished"] and done["outcome"] == "ready to fetch" and done["ended"] == 20
        got = mb.fetch(root, s, bid)
        assert (root / "results" / bid / "runs" / "w03_r1" / ".exit").exists() and got["copied"]
        assert mb.fetch(root, s, bid)["copied"] == []                             # nothing changed: nothing copied
        mb.mark_imported(root, bid)
        assert mb.unfetched(root) == [] and mb.check(root, s, bid)["outcome"] == "fetched"
        with pytest.raises(mb.MultiBundleError, match="already fetched"):
            mb.submit(root, s, bid)
    finally:
        s.close()


def test_a_bundle_submitted_by_an_older_script_is_followed_by_its_slurm_files(cluster, tmp_path):
    """Bundles submitted before submit.sh recorded job numbers: the slurm-<id>.out files give the numbers, the
    runs' .exit files give the progress."""
    root, prof, b = _exported(cluster, tmp_path, n=4)
    bid = b["id"]
    plan = mb.plan(root, bid)
    rdir = cluster.local(plan["remote_dir"])
    shutil.copytree(root / "bundles" / bid, rdir)                                 # the README's scp line
    s = RemoteSession(prof, ScriptedPrompter())
    try:
        assert mb.check(root, s, bid)["outcome"] == "uploaded, not submitted"
        (rdir / "slurm-4242.out").write_text("")
        (rdir / "runs" / "w00_r1" / ".exit").write_text("0\n")
        it = mb.check(root, s, bid)
        assert it["ids"] == {"slurm-4242.out": "4242"} and it["ended"] == 1 and not it["finished"]
        for d in (rdir / "runs").iterdir():
            (d / ".exit").write_text("0\n")
        assert mb.check(root, s, bid)["finished"]
        assert mb.submit(root, s, bid)["already"] and cluster.jobs == {}          # never a second submission
    finally:
        s.close()


def test_a_readme_names_the_importer_of_a_bundle_exported_before_plan_json_did(tmp_path):
    b = tmp_path / "bundles" / "sorption-20261212-101010"
    b.mkdir(parents=True)
    (b / "plan.json").write_text(json.dumps({"id": b.name, "jobs": [{"job": "job_1.slurm", "runs": ["a"]}],
                                             "remote_dir": "/x/" + b.name, "cluster": "mock"}))
    (b / "README.txt").write_text('5. In MolForge: molforge water-uptake-import "C:\\w" sorption-20261212-101010\n')
    assert mb.importer(tmp_path, b.name) == "water-uptake-import"
    assert not mb.is_multi(tmp_path, "nothing-here")


def test_the_commands_submit_follow_and_fetch_a_bundle_in_a_folder_that_is_not_a_project(cluster, tmp_path,
                                                                                         monkeypatch):
    from typer.testing import CliRunner

    import molforge.cli as cli
    root, prof, b = _exported(cluster, tmp_path, n=4, importer="water-mu-import", kind="sorption")
    bid = b["id"]
    s = RemoteSession(prof, ScriptedPrompter())
    monkeypatch.setattr(cli, "_cluster_session", lambda alias: s)
    try:
        run = CliRunner().invoke
        r = run(cli.app, ["submit-bundle", str(root), bid])
        assert r.exit_code == 0, r.output
        assert len(mb.state(root, bid)["ids"]) == 1
        r = run(cli.app, ["jobs", str(root), "--bundles"])
        assert r.exit_code == 0 and bid in r.output, r.output
        r = run(cli.app, ["fetch", str(root)])
        assert r.exit_code == 0 and not (root / "results" / bid).exists(), r.output     # still running: waits
        for j in cluster.jobs.values():                               # the next poll finds them running
            j.state, j.polls = "PENDING", 1
        r = run(cli.app, ["fetch", str(root), bid])                   # named while running: a snapshot, no import
        assert r.exit_code == 0 and "not imported" in r.output and "water-mu-import" not in r.output, r.output
        assert (root / "results" / bid / "runs").is_dir() and mb.unfetched(root) == [bid]
        for d in (cluster.local(mb.plan(root, bid)["remote_dir"]) / "runs").iterdir():
            (d / ".exit").write_text("0\n")
        r = run(cli.app, ["fetch", str(root)])
        # the runs are copied back; the importer (water-mu-import) then stops on these stand-in runs, so the
        # bundle stays unfetched and the message says how to finish
        assert (root / "results" / bid / "runs").is_dir(), r.output
        assert "water-mu-import" in r.output and mb.unfetched(root) == [bid]
    finally:
        s.close()


def test_fetching_a_bundle_never_submitted_says_so_without_a_traceback(cluster, tmp_path, monkeypatch):
    """2026-12-20: fetch on a gas bundle that was never submitted ended in a MultiBundleError traceback."""
    from typer.testing import CliRunner

    import molforge.cli as cli
    root, prof, b = _exported(cluster, tmp_path, n=2, importer="water-mu-import", kind="sorption")
    s = RemoteSession(prof, ScriptedPrompter())
    monkeypatch.setattr(cli, "_cluster_session", lambda alias: s)
    try:
        r = CliRunner().invoke(cli.app, ["fetch", str(root), b["id"]])
        assert r.exit_code == 1 and "submit the bundle first" in r.output, r.output
        assert not isinstance(r.exception, mb.MultiBundleError)
    finally:
        s.close()


def test_a_job_number_after_sbatch_s_su_lines_is_read(tmp_path):
    """2026-12-21 (gas pilot gas-20261221-113544): on the user's cluster sbatch --parsable prints its SU check on
    stdout before the number. The old submit.sh wrote it all into .molforge_jobids and MolForge read 0 of 1 jobs
    though the job was queued. The file it left is read; the new submit.sh writes only the numbers."""
    import subprocess
    from types import SimpleNamespace
    old = ("job_1.slurm sbatch: 100.00 SUs available in hpc_alloc_A\nsbatch: 16.00 SUs estimated for this job.\n"
           "sbatch: lua: Submitted job 123456\n123456\n")
    assert mb._ids(SimpleNamespace(read_text=lambda p: old, listdir=lambda d: []), "/x") == {"job_1.slurm": "123456"}
    bash = shutil.which("bash")
    if bash is None:
        pytest.skip("needs bash")
    (tmp_path / "bin").mkdir()
    fake = tmp_path / "bin" / "sbatch"
    fake.write_text('#!/bin/bash\necho "sbatch: 16.00 SUs estimated for this job."\necho "sbatch: lua: Submitted job 41"\n'
                    'echo 41\n', newline="\n")
    fake.chmod(0o755)
    b = tmp_path / "b"
    b.mkdir()
    (b / "job_1.slurm").write_text("")
    (b / "submit.sh").write_text(sb.SUBMIT_SH, newline="\n")
    env = {**__import__("os").environ, "PATH": f"{(tmp_path / 'bin').as_posix()}:{__import__('os').environ['PATH']}"}
    r = subprocess.run([bash, "submit.sh"], cwd=b, env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    assert (b / ".molforge_jobids").read_text() == "job_1.slurm 41\n" and "SUs estimated" in r.stdout
