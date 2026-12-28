"""Fetch Results for job bundles: when the person asks, MolForge signs in with their profile, copies the job folder
into results/<job id>/ and imports it. Against the in-process mock cluster (tests/mock_cluster.py), never a real one."""
from __future__ import annotations

import json
import os
import shutil
from pathlib import Path

import pytest

from molforge.core.remote import bundle
from molforge.core.remote.connection import LoopThread, RemoteSession

from .mock_cluster import FIXTURES, MockCluster, ScriptedPrompter
from .test_bundle import RES, _profile, _project

pytestmark = pytest.mark.remote


@pytest.fixture
def cluster(tmp_path):
    c = MockCluster(tmp_path / "cluster")
    LoopThread.get().run(c.start())
    yield c
    LoopThread.get().run(c.stop())


def _mock_profile(c: MockCluster):
    p = _profile()
    p.alias, p.host, p.port, p.user, p.auth, p.key_path = "mock", "127.0.0.1", c.port, c.user, "password", ""
    p.workdir = "/scratch/alice/molforge"
    return p


def _uploaded(c: MockCluster, tmp_path):
    """A bundle the person exported, uploaded and submitted: its folder on the cluster, mid-run."""
    prof = _mock_profile(c)
    proj, pf = _project(tmp_path)
    (b,) = bundle.export_files(proj, pf, prof, RES, "x")
    rdir = c.local(b.remote_dir)
    shutil.copytree(b.folder, rdir)
    shutil.copy(FIXTURES / "log_ethanol_npt_trimmed.lammps", rdir / "log.lammps")
    (rdir / ".molforge_jobid").write_text("4242\n")
    (rdir / "ckpt_off20_1000000.data").write_text("x" * 5000)           # checkpoints stay on the cluster
    (rdir / "t01").mkdir()
    (rdir / "t01" / "stress_off20.dat").write_text("# Time-averaged data\n# TimeStep a b c\n1000 1 0 0\n")
    return proj, prof, b, rdir


def test_finished_bundle_is_copied_and_imported_and_running_ones_wait(cluster, tmp_path):
    proj, prof, b, rdir = _uploaded(cluster, tmp_path)
    s = RemoteSession(prof, ScriptedPrompter())
    try:
        first = bundle.fetch_finished(proj, lambda alias: s)
        assert [(i["job"], i["outcome"]) for i in first] == [(b.job.id, "running")]
        assert not proj.path("results", b.job.id).exists()               # nothing copied while it runs
        (rdir / ".molforge_exit").write_text("0\n")
        (item,) = bundle.fetch_finished(proj, lambda alias: s)
        assert item["outcome"] == "completed"
        d = item["result"]["downloaded"]
        dest = proj.path("results", b.job.id)
        assert {"log.lammps", ".molforge_exit", ".molforge_jobid", "t01/stress_off20.dat", "in.protocol"} <= set(d.copied)
        assert d.left_on_cluster == ["ckpt_off20_1000000.data"] and not (dest / "ckpt_off20_1000000.data").exists()
        assert (dest / "t01" / "stress_off20.dat").exists()
        row = next(j for j in proj.jobs() if j["id"] == b.job.id)
        assert row["status"] == "completed" and row["scheduler_id"] == "4242"
        assert json.loads(row["summary"])["final_density"] > 0.7
        assert bundle.unfinished_bundles(proj) == [] and bundle.fetch_finished(proj, lambda alias: s) == []
    finally:
        s.close()


def test_a_second_fetch_copies_only_what_changed(cluster, tmp_path):
    proj, prof, b, rdir = _uploaded(cluster, tmp_path)
    s = RemoteSession(prof, ScriptedPrompter())
    try:
        r1 = bundle.fetch_bundle(proj, s, b.job.id)
        assert r1["status"] in ("running", "completed") and len(r1["downloaded"].copied) > 5
        assert bundle.download(proj, s, b.job.id).copied == []
        with open(rdir / "log.lammps", "a", encoding="utf-8") as f:
            f.write("\n")
        st = (rdir / "log.lammps").stat()
        os.utime(rdir / "log.lammps", (st.st_atime, st.st_mtime + 60))
        assert bundle.download(proj, s, b.job.id).copied == ["log.lammps"]
        got = []
        d = bundle.download(proj, s, b.job.id, checkpoints=True, progress=lambda done, tot, n: got.append((done, tot, n)))
        assert d.copied == ["ckpt_off20_1000000.data"] and got[-1] == (5000, 5000, "ckpt_off20_1000000.data")
    finally:
        s.close()


def test_a_bundle_that_was_never_uploaded_is_reported(cluster, tmp_path):
    prof = _mock_profile(cluster)
    proj, pf = _project(tmp_path)
    (b,) = bundle.export_files(proj, pf, prof, RES, "x")
    s = RemoteSession(prof, ScriptedPrompter())
    try:
        with pytest.raises(bundle.NoResults, match="does not exist"):
            bundle.fetch_bundle(proj, s, b.job.id)
        (item,) = bundle.fetch_finished(proj, lambda alias: s)
        assert item["outcome"] == "not on cluster"
        assert next(j for j in proj.jobs() if j["id"] == b.job.id)["status"] == "exported"
    finally:
        s.close()


# ---- Submit (Property panel, molforge submit-bundle) and Check Bundle Jobs (user 2026-12-13)
def _exported(c: MockCluster, tmp_path):
    prof = _mock_profile(c)
    proj, pf = _project(tmp_path)
    (b,) = bundle.export_files(proj, pf, prof, RES, "x")
    return proj, prof, b


def _row(proj, jid):
    return next(j for j in proj.jobs() if j["id"] == jid)


def test_submit_runs_the_bundles_own_submit_sh_and_check_follows_it(cluster, tmp_path):
    proj, prof, b = _exported(cluster, tmp_path)
    s = RemoteSession(prof, ScriptedPrompter())
    try:
        (item,) = bundle.check_bundles(proj, lambda alias: s)
        assert item["outcome"] == "not uploaded" and _row(proj, b.job.id)["status"] == "exported"
        r = bundle.submit_bundle(proj, s, b.job.id)
        rdir = cluster.local(b.remote_dir)
        assert not r["already"] and (rdir / ".molforge_jobid").read_text().strip() == r["scheduler_id"]
        assert {"job.slurm", "submit.sh", "README.txt", "in.protocol"} <= {f.name for f in rdir.iterdir()}
        row = _row(proj, b.job.id)
        assert row["status"] == "submitted" and row["scheduler_id"] == r["scheduler_id"] and bundle.is_bundle(row)
        again = bundle.submit_bundle(proj, s, b.job.id)                   # never a second job
        assert again["already"] and again["scheduler_id"] == r["scheduler_id"] and len(cluster.jobs) == 1
        seen = [bundle.check_bundles(proj, lambda alias: s)[0]["outcome"] for _ in range(3)]
        assert seen == ["pending", "running", "completed: ready to fetch"]
        assert _row(proj, b.job.id)["status"] == "running"                # Fetch Finished still takes it
        (got,) = bundle.fetch_finished(proj, lambda alias: s)
        assert got["outcome"] == "completed" and _row(proj, b.job.id)["status"] == "completed"
    finally:
        s.close()


def test_a_bundle_submitted_by_hand_is_found_by_its_job_number(cluster, tmp_path):
    proj, prof, b = _exported(cluster, tmp_path)
    rdir = cluster.local(b.remote_dir)
    shutil.copytree(b.folder, rdir)                                       # the README's scp line
    s = RemoteSession(prof, ScriptedPrompter())
    try:
        (item,) = bundle.check_bundles(proj, lambda alias: s)
        assert item["outcome"] == "uploaded, not submitted"
        out, _err, code = cluster.execute(f"cd {b.remote_dir} && bash -l submit.sh")   # the README's ssh line
        assert code == 0 and "Submitted job" in out
        (item,) = bundle.check_bundles(proj, lambda alias: s)
        jid = (rdir / ".molforge_jobid").read_text().strip()
        assert item["outcome"] == "pending" and item["scheduler_id"] == jid
        row = _row(proj, b.job.id)
        assert row["scheduler_id"] == jid and row["status"] == "pending"
        assert bundle.submit_bundle(proj, s, b.job.id)["already"]         # Submit on it records, never resubmits
        assert len(cluster.jobs) == 1
    finally:
        s.close()


def test_submit_bundles_stops_at_the_first_failure(cluster, tmp_path):
    proj, prof, b = _exported(cluster, tmp_path)
    s = RemoteSession(prof, ScriptedPrompter())
    try:
        items = bundle.submit_bundles(proj, s, ["no-such-job", b.job.id])
        assert len(items) == 1 and "not a cluster bundle" in items[0]["error"]
        assert _row(proj, b.job.id)["status"] == "exported" and cluster.jobs == {}
    finally:
        s.close()


# ---- ADR-0056: fetch limits, inputs compared with what was sent, no secrets in a bundle
def test_a_fetch_over_the_limit_copies_nothing_and_a_higher_limit_copies_it(cluster, tmp_path, monkeypatch):
    proj, prof, b, rdir = _uploaded(cluster, tmp_path)
    (rdir / ".molforge_exit").write_text("0\n")
    s = RemoteSession(prof, ScriptedPrompter())
    try:
        with pytest.raises(bundle.FetchRefused, match="above the 0 GB limit"):
            bundle.download(proj, s, b.job.id, max_gb=1e-6)
        assert not any(proj.path("results", b.job.id).iterdir())                  # nothing copied
        monkeypatch.setenv("MOLFORGE_FETCH_MAX_GB", "1e-6")
        with pytest.raises(bundle.FetchRefused):
            bundle.download(proj, s, b.job.id)
        assert bundle.download(proj, s, b.job.id, max_gb=1.0).copied
    finally:
        s.close()


def test_an_input_changed_on_the_cluster_is_flagged_on_import(cluster, tmp_path, monkeypatch):
    proj, prof, b, rdir = _uploaded(cluster, tmp_path)
    assert (b.folder / bundle.MANIFEST).is_file()
    (rdir / ".molforge_exit").write_text("0\n")
    with open(rdir / "in.protocol", "a", encoding="utf-8") as f:
        f.write("# edited on the cluster\n")
    s = RemoteSession(prof, ScriptedPrompter())
    try:
        r = bundle.fetch_bundle(proj, s, b.job.id)
    finally:
        s.close()
    assert any("in.protocol" in c[1] for c in r["checks"] if c[0] == "warning")
    assert r["status"] == "completed"                                             # flagged, not refused
    # citations.bib is rewritten here by the import itself (with LAMMPS's own list): never flagged (2026-12-27)
    from molforge.core import citations

    def lammps_listed(project, folder, title=None):
        with open(Path(folder) / "citations.bib", "a", encoding="utf-8") as f:
            f.write("% used for: listed by LAMMPS in this job's log.lammps\n")
    monkeypatch.setattr(citations, "write_job", lammps_listed)
    s = RemoteSession(prof, ScriptedPrompter())
    try:
        r2 = bundle.fetch_bundle(proj, s, b.job.id)
    finally:
        s.close()
    assert not any("citations.bib" in c[1] for c in r2["checks"] if c[0] == "warning")


def test_a_name_that_leaves_the_results_folder_is_refused():
    assert bundle._safe_rel("t01/log.lammps") and bundle._safe_rel(".molforge_exit")
    assert not bundle._safe_rel("../x") and not bundle._safe_rel("t01/../../x") and not bundle._safe_rel("C:x")


def test_a_bundle_holding_a_key_is_not_finished(tmp_path):
    (tmp_path / "in.protocol").write_text("run 0\n")
    bundle.check_no_secrets(tmp_path)
    (tmp_path / "notes.txt").write_text("-----BEGIN OPENSSH " + "PRIVATE KEY-----\nabc\n")
    with pytest.raises(bundle.SecretInBundle, match="notes.txt"):
        bundle.check_no_secrets(tmp_path)
    (tmp_path / "notes.txt").unlink()
    (tmp_path / "id_ed25519").write_text("x")
    with pytest.raises(bundle.SecretInBundle, match="id_ed25519"):
        bundle.check_no_secrets(tmp_path)


def test_a_cluster_folder_is_removed_only_when_finished_and_all_copied(cluster, tmp_path):
    proj, prof, b, rdir = _uploaded(cluster, tmp_path)
    s = RemoteSession(prof, ScriptedPrompter())
    try:
        with pytest.raises(bundle.CleanRefused, match="is exported|is running|has not"):
            bundle.plan_remote_clean(proj, s, b.job.id, prof)                  # not fetched, not finished
        (rdir / ".molforge_exit").write_text("0\n")
        bundle.fetch_bundle(proj, s, b.job.id)
        (rdir / "late.txt").write_text("written after the fetch\n")
        with pytest.raises(bundle.CleanRefused, match="not copied here yet"):
            bundle.plan_remote_clean(proj, s, b.job.id, prof)
        (rdir / "late.txt").unlink()
        other = prof.__class__(**{**prof.__dict__, "workdir": "/scratch/alice"})   # not the job's own job area
        with pytest.raises(bundle.CleanRefused, match="removes only a job's own folder"):
            bundle.plan_remote_clean(proj, s, b.job.id, other)
        plan = bundle.clean_remote(proj, s, b.job.id, prof)
        assert plan["checkpoints"] == ["ckpt_off20_1000000.data"] and not rdir.exists()
        assert proj.path("results", b.job.id, "log.lammps").exists()                # the copy here is untouched
    finally:
        s.close()
