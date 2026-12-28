"""Phase 2 GUI: cluster target in Jobs, submit → poll → fetch against the mock cluster, reopen check,
hideable inspector, Activity progress. Key auth only, so no dialog ever blocks the test."""
from __future__ import annotations

import pytest

pytest.importorskip("PySide6")
pytestmark = [pytest.mark.gui, pytest.mark.remote]

from molforge.core.remote import detect, keys  # noqa: E402
from molforge.core.remote.connection import LoopThread, RemoteSession, close_all  # noqa: E402
from molforge.core.remote.profile import ClusterProfile  # noqa: E402

from .mock_cluster import MockCluster, ScriptedPrompter  # noqa: E402


@pytest.fixture
def window(qtbot):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    yield w
    close_all()


@pytest.fixture
def cluster_profile(tmp_path):
    """A detected, saved profile for the mock cluster using an installed key (no prompts needed)."""
    c = MockCluster(tmp_path / "cluster")
    LoopThread.get().run(c.start())
    prof = ClusterProfile(alias="mock", host="127.0.0.1", port=c.port, user=c.user, auth="password")
    s = RemoteSession(prof, ScriptedPrompter())
    path, pub = keys.generate("mock")
    keys.install(s, pub)
    detect.detect(s, prof)
    s.close()
    prof.auth, prof.key_path = "key", str(path)
    prof.save()
    yield c, prof
    close_all()
    LoopThread.get().run(c.stop())


def _project_with_files(tmp_path):
    from molforge.core.project import Project
    from molforge.core.protocol.script import Protocol, Settings
    from molforge.core.workflow import ProjectFiles
    proj = Project.create(tmp_path / "proj", "gui-remote")
    data = proj.path("system", "data.x")
    data.write_text("LAMMPS data (test)\n", encoding="utf-8")
    params = proj.path("forcefield", "x.params")
    params.write_text("pair_coeff * * 0.1 3.4\n", encoding="utf-8")
    p = Protocol(settings=Settings(styles=["units           real", "atom_style      full",
                                           "pair_style      lj/cut/coul/long 10.0",
                                           "pair_modify     mix arithmetic tail yes", "kspace_style    pppm 1.0e-4"],
                                   data_file="data.x", params_file="x.params"))
    p.add("npt", "NPT", steps=1000)
    pf = proj.path("protocol", "in.x")
    pf.write_text(p.to_script(), encoding="utf-8", newline="\n")
    return proj, ProjectFiles(data, params, pf, pf), p


def test_jobs_view_offers_saved_clusters_and_submits(window, cluster_profile, tmp_path, qtbot):
    c, prof = cluster_profile
    proj, files, prot = _project_with_files(tmp_path)
    window.state.set_project(proj)
    window.state.files, window.state.protocol = files, prot
    jv = window.views[3]
    jv.reload_targets()
    i = jv.target.findData("mock")
    assert i > 0 and jv.target.itemData(jv.target.count() - 1) == "__add__"
    jv.target.setCurrentIndex(i)
    jv._target_activated(i)
    window.set_module(3)
    assert window.primary_btn.text() == "Submit to mock" and window.primary_btn.isEnabled()
    assert jv.partition.itemData(1) == "gpu" and "GPU" in jv.partition.itemText(1)
    jv.partition.setCurrentIndex(1)
    assert jv.gpus.value() == 1
    window.run_primary()                                    # no account: refused, nothing staged (user 2026-12-06)
    assert proj.jobs() == [] and "Account" in jv.run_status.text()
    jv.account.setText("hpc_alloc_A")
    window.run_primary()
    qtbot.waitUntil(lambda: any(j["status"] == "submitted" for j in proj.jobs()), timeout=20000)
    qtbot.waitUntil(lambda: jv.task is None, timeout=20000)
    job = proj.jobs()[0]
    assert job["profile"] == "mock" and "#SBATCH --partition=gpu" in (proj.job_dir(job) / "job.slurm").read_text()
    assert "(last known; not yet checked)" in jv.table.item(0, 1).text()
    for _ in range(4):                                      # pending → running → completed (+ fetch)
        qtbot.waitUntil(lambda: not jv._polling, timeout=20000)
        jv.check_cluster_jobs(only_connected=False)
        qtbot.waitUntil(lambda: not jv._polling, timeout=20000)
    row = proj.jobs()[0]
    assert row["status"] == "completed" and row["results_dir"] == f"results/{row['id']}"
    assert window.state.job_dir == proj.path("results", row["id"])
    assert len(jv._series[row["id"]][0]) > 20               # live thermo was streamed into the plots
    assert jv.table.item(0, 1).text() == "completed"


def test_fetch_copies_bundle_jobs_from_the_cluster_and_imports_them(window, cluster_profile, tmp_path, qtbot):
    """Two exported bundles the person ran: Fetch Results copies and imports the selected one, Fetch Finished
    Jobs the other once its run has ended. Selecting a bundle job never signs in."""
    import shutil
    from pathlib import Path

    from molforge.core import workflow as wf
    from molforge.core.remote import bundle as rb
    from molforge.core.remote.connection import _SESSIONS
    from molforge.core.remote.scheduler import Resources
    c, prof = cluster_profile
    proj, files, prot = _project_with_files(tmp_path)
    pf = wf.ProjectFiles(files.data, files.params, files.protocol, proj.path("structures"))
    a, b = (rb.export_files(proj, pf, prof, Resources(account="hpc_alloc_A", walltime_min=10), name)[0] for name in ("a", "b"))
    log = Path(__file__).parent / "fixtures" / "remote" / "log_ethanol_npt_trimmed.lammps"
    for bd, done in ((a, True), (b, False)):
        rdir = c.local(bd.remote_dir)
        shutil.copytree(bd.folder, rdir)
        shutil.copy(log, rdir / "log.lammps")
        if done:
            (rdir / ".molforge_exit").write_text("0\n")
    window.state.set_project(proj)
    jv = window.views[3]
    jv.refresh_table()
    assert jv.fetch_all_btn.isEnabled()
    ids = [jv.table.item(r, 0).text() for r in range(jv.table.rowCount())]
    jv.table.selectRow(ids.index(a.job.id))
    assert not any(s.connected for s in _SESSIONS.values())                # a selection does not sign in
    jv.fetch_selected()
    qtbot.waitUntil(lambda: next(j for j in proj.jobs() if j["id"] == a.job.id)["status"] == "completed",
                    timeout=20000)
    qtbot.waitUntil(lambda: "Fetched job" in jv.run_status.text(), timeout=20000)
    assert window.state.job_dir == proj.path("results", a.job.id)
    assert (proj.path("results", a.job.id) / "log.lammps").exists()
    jv.fetch_finished()                                                    # b is still running: reported, not copied
    qtbot.waitUntil(lambda: "still running" in jv.run_status.text(), timeout=20000)
    assert not proj.path("results", b.job.id).exists()
    (c.local(b.remote_dir) / ".molforge_exit").write_text("0\n")
    jv.fetch_finished()
    qtbot.waitUntil(lambda: next(j for j in proj.jobs() if j["id"] == b.job.id)["status"] == "completed",
                    timeout=20000)
    qtbot.waitUntil(lambda: not jv.fetch_all_btn.isEnabled(), timeout=20000)
    assert f"Fetched 1 finished job ({b.job.id})" in jv.run_status.text()


def test_submit_bundle_sends_an_exported_bundle_from_the_jobs_page(window, cluster_profile, tmp_path, qtbot):
    """Submit Bundle (2026-12-17): the selected exported bundle is uploaded and its submit.sh run, as README.txt
    says; the button is off for a job that is not an exported bundle, and once the bundle is submitted."""
    from molforge.core import workflow as wf
    from molforge.core.remote import bundle as rb
    from molforge.core.remote.scheduler import Resources
    from molforge.gui.views.jobs import bundle_charge
    c, prof = cluster_profile
    proj, files, prot = _project_with_files(tmp_path)
    pf = wf.ProjectFiles(files.data, files.params, files.protocol, proj.path("structures"))
    (b,) = rb.export_files(proj, pf, prof, Resources(account="hpc_alloc_A", walltime_min=10), "a")
    assert bundle_charge(b.folder)[0] == "hpc_alloc_A"
    window.state.set_project(proj)
    jv = window.views[3]
    jv.refresh_table()
    jv.table.selectRow(0)
    assert jv.submit_bundle_btn.isEnabled()
    jv.submit_selected_bundle(confirm=False)
    qtbot.waitUntil(lambda: proj.jobs()[0]["status"] == "submitted", timeout=20000)
    qtbot.waitUntil(lambda: "submitted as job" in jv.run_status.text(), timeout=20000)
    assert (c.local(b.remote_dir) / ".molforge_jobid").exists() and len(c.jobs) == 1
    jv.table.selectRow(0)
    assert not jv.submit_bundle_btn.isEnabled()


def test_submit_bundle_asks_before_sending_the_same_runs_again(window, cluster_profile, tmp_path, qtbot,
                                                               monkeypatch):
    """A second export of the same runs (user, 2026-12-22): Submit Bundle refuses it and asks; Cancel sends
    nothing, Yes sends it."""
    from PySide6.QtWidgets import QMessageBox

    from molforge.core import workflow as wf
    from molforge.core.remote import bundle as rb
    from molforge.core.remote.scheduler import Resources
    c, prof = cluster_profile
    proj, files, _ = _project_with_files(tmp_path)
    pf = wf.ProjectFiles(files.data, files.params, files.protocol, proj.path("structures"))
    res = Resources(account="hpc_alloc_A", walltime_min=10)
    (b1,) = rb.export_files(proj, pf, prof, res, "a")
    (b2,) = rb.export_files(proj, pf, prof, res, "a")
    s = RemoteSession(prof, ScriptedPrompter())
    rb.submit_bundle(proj, s, b1.job.id)
    s.close()
    window.state.set_project(proj)
    jv = window.views[3]
    asked = []
    for answer in (QMessageBox.StandardButton.Cancel, QMessageBox.StandardButton.Yes):
        monkeypatch.setattr(QMessageBox, "question", lambda *a, answer=answer, **k: asked.append(a[2]) or answer)
        jv.refresh_table()
        row = next(i for i, j in enumerate(proj.jobs()) if j["id"] == b2.job.id)
        jv.table.selectRow(row)
        n = len(asked)
        jv.submit_selected_bundle(confirm=False)
        qtbot.waitUntil(lambda n=n: len(asked) > n, timeout=20000)
        if answer == QMessageBox.StandardButton.Cancel:
            assert b1.job.id in asked[-1] and "Submit it again anyway?" in asked[-1] and len(c.jobs) == 1
    qtbot.waitUntil(lambda: len(c.jobs) == 2, timeout=20000)
    qtbot.waitUntil(lambda: next(j for j in proj.jobs() if j["id"] == b2.job.id)["status"] == "submitted",
                    timeout=20000)


def test_reopen_checks_cluster_jobs_with_the_scheduler(window, cluster_profile, tmp_path, qtbot):
    from molforge.core.remote import jobs as rj
    from molforge.core.remote.scheduler import Resources
    c, prof = cluster_profile
    proj, files, _ = _project_with_files(tmp_path)
    s = RemoteSession(prof, ScriptedPrompter())
    job = rj.submit(proj, {"data.x": files.data, "x.params": files.params, "in.protocol": files.protocol}, prof, s,
                    Resources(account="hpc_alloc_A"), "x")
    s.close()
    assert window.open_path(proj.root)
    qtbot.waitUntil(lambda: proj.jobs()[0]["status"] != "submitted", timeout=20000)
    qtbot.waitUntil(lambda: not window.views[3]._polling, timeout=20000)
    st = proj.jobs()[0]["status"]
    assert st in ("pending", "running") and st != "interrupted"
    assert any("checking them now" in ln for ln in window.applog.toPlainText().splitlines())
    assert job.id in window.views[3]._checked


def test_inspector_can_be_hidden_everywhere(window):
    window.toggle_inspector()
    assert all(not v.inspector.isVisible() for v in window.views if hasattr(v, "inspector"))
    assert window.hide_insp.text() == "Show Inspector"
    window.toggle_inspector()
    assert window.hide_insp.text() == "Hide Inspector"


def test_activity_shows_progress_and_offers_cancel(window, qtbot):
    import threading
    gate = threading.Event()

    def work(report, cancelled):
        report("halfway there")
        gate.wait(5)
        return cancelled()

    out = []
    window.tasks.start(work, "Long task", None, out.append)
    qtbot.waitUntil(lambda: any("halfway there" in a.text() for a in window.activity_menu.actions()), timeout=5000)
    cancel = next(a for a in window.activity_menu.actions() if a.text().strip() == "Cancel Long task")
    cancel.trigger()
    gate.set()
    qtbot.waitUntil(lambda: bool(out), timeout=5000)
    assert out == [True]


def test_gui_prompts_run_on_the_main_thread_for_reopen_and_submit(qtbot, tmp_path, monkeypatch):
    """Password + MFA profile, unknown host key: the reopen check and Submit must show their dialogs
    on the UI thread (a prompter built on a worker thread would deadlock)."""
    import threading

    from PySide6.QtWidgets import QApplication

    from molforge.core.remote import jobs as rj
    from molforge.core.remote.profile import known_hosts_file
    from molforge.core.remote.scheduler import Resources
    from molforge.gui import remote_ui

    calls = []

    def fake_on_ask(self, req):
        calls.append((req["kind"], threading.current_thread() is threading.main_thread()))
        req["result"] = True if req["kind"] == "host" else (
            ["secret", "123456"] if req["kind"] == "kbdint" else "secret")

    monkeypatch.setattr(remote_ui.GuiPrompter, "_on_ask", fake_on_ask)   # before any prompter exists
    c = MockCluster(tmp_path / "cluster")
    LoopThread.get().run(c.start())
    try:
        prof = ClusterProfile(alias="mfa", host="127.0.0.1", port=c.port, user=c.user, auth="password")
        s = RemoteSession(prof, ScriptedPrompter())
        detect.detect(s, prof)
        prof.save()
        proj, files, prot = _project_with_files(tmp_path)
        rj.submit(proj, {"data.x": files.data, "x.params": files.params, "in.protocol": files.protocol}, prof, s,
                  Resources(account="hpc_alloc_A"), "x")
        s.close()
        known_hosts_file().unlink()                         # the GUI must ask about the host key again
        from molforge.gui.mainwindow import MainWindow
        from molforge.gui.theme import ThemeManager
        w = MainWindow(ThemeManager(QApplication.instance()))
        qtbot.addWidget(w)
        jv = w.views[3]
        assert w.open_path(proj.root)                       # reopen → scheduler check → sign-in dialogs
        qtbot.waitUntil(lambda: proj.jobs()[0]["status"] != "submitted", timeout=30000)
        qtbot.waitUntil(lambda: not jv._polling, timeout=30000)
        assert ("host", True) in calls and ("kbdint", True) in calls
        n = len(calls)
        close_all()                                         # next action must sign in again
        known_hosts_file().unlink()
        w.state.files, w.state.protocol = files, prot
        jv.reload_targets(select="mfa")
        w.set_module(3)
        assert jv.replicas.value() == 3                     # an NPT (density) protocol: 3 replicas by default
        jv.account.setText("hpc_alloc_A")
        w.run_primary()                                     # Submit to mfa
        qtbot.waitUntil(lambda: len(proj.jobs()) == 4 and jv.task is None, timeout=30000)
        reps = [j for j in proj.jobs() if j.get("group_id")]
        assert len(reps) == 3 and len({j["group_id"] for j in reps}) == 1 and len({j["seed"] for j in reps}) == 3
        assert all(j["status"] == "submitted" for j in reps)
        new = calls[n:]
        assert ("host", True) in new and ("kbdint", True) in new
        assert all(main for _k, main in calls)
    finally:
        close_all()
        LoopThread.get().run(c.stop())


def test_bundle_export_import_and_clone_never_connect(window, tmp_path, qtbot, monkeypatch):
    """Export Job Bundle → (the user runs it) → Import Results → Clone as New Job, with a profile whose
    host is a real name: offline mode would raise if any of it tried to connect."""
    import shutil
    from pathlib import Path

    from PySide6.QtGui import QDesktopServices

    from molforge.core.remote import detect as det
    from molforge.core.remote.connection import _SESSIONS
    fix = Path(__file__).parent / "fixtures" / "remote"
    li = det.parse_lammps_help((fix / "lmp_h_29Aug2024u4_linux_intelmpi.txt").read_text(encoding="utf-8"))
    li.exe, li.launcher = "lmp_mpi", "srun"
    ClusterProfile(alias="real", host="login.example.edu", user="alice", auth="key", scheduler="slurm",
                   workdir="/work/alice/molforge", lammps=li,
                   partitions=[{"name": "single", "default": True, "timelimit_min": 60, "nodes": 1, "cpus": 8,
                                "memory_mb": 1000, "gpus_per_node": 0}]).save()
    opened = []
    monkeypatch.setattr(QDesktopServices, "openUrl", lambda url: opened.append(url) or True)
    proj, files, prot = _project_with_files(tmp_path)
    window.state.set_project(proj)
    window.state.files, window.state.protocol = files, prot
    jv = window.views[3]
    jv.reload_targets()
    i = jv.target.findData("real")
    jv.target.setCurrentIndex(i)
    jv._target_activated(i)
    jv.replicas.setValue(1)
    jv.export_bundle()                                      # no account: refused, no bundle written
    assert proj.jobs() == [] and "Account" in jv.run_status.text()
    jv.account.setText("hpc_alloc_A")
    jv.export_bundle()
    qtbot.waitUntil(lambda: any(j["status"] == "exported" for j in proj.jobs()), timeout=20000)
    qtbot.waitUntil(lambda: bool(opened), timeout=20000)
    row = proj.jobs()[0]
    folder = proj.path("bundles", row["id"])
    assert (folder / "README.txt").exists() and (folder / "submit.sh").exists() and "bundles" in jv.run_status.text()
    jv.table.selectRow(0)
    assert jv.import_btn.isEnabled() and jv.files.clone_btn.isEnabled()
    assert "from its bundle" in jv.files.status.text() and jv.files.tree.topLevelItemCount() == 0
    # the user ran it and copied the folder back
    dest = proj.path("results", row["id"])
    shutil.copytree(folder, dest)
    shutil.copy(fix / "log_ethanol_npt_trimmed.lammps", dest / "log.lammps")
    (dest / ".molforge_exit").write_text("0\n")
    jv.import_selected()
    qtbot.waitUntil(lambda: proj.jobs()[0]["status"] == "completed", timeout=20000)
    qtbot.waitUntil(lambda: window.state.job_dir == dest, timeout=20000)
    assert "Imported job" in jv.run_status.text()
    jv.table.clearSelection()
    jv.table.selectRow(0)
    # a finished job, selected with nothing running: its plots and the end of its log (2026-12-06)
    assert len(jv.t_curve.getData()[0]) > 10 and len(jv.d_curve.getData()[0]) > 10
    assert jv.log.toPlainText().startswith(f"# {row['id']}: the last") and "Loop time" in jv.log.toPlainText()
    jv.files.clone_btn.click()
    assert window.state.files.protocol.name == "in.x-copy" and window.stack.currentIndex() == 2
    assert "read_data" in window.views[2].editor.toPlainText()
    assert not any(p.alias == "real" for p in (s.profile for s in _SESSIONS.values()))   # nothing ever connected


@pytest.mark.slow
def test_cure_bundle_from_the_network_sheet_and_import_on_the_jobs_page(window, tmp_path, qtbot, monkeypatch):
    """Build › New Network… with 'Cluster …, as a job bundle' → the user runs it → Jobs › Import Results
    makes the cured network the current system. Offline mode would raise on any connection."""
    import shutil
    from pathlib import Path

    from molforge.core import tools
    if not (tools.amberhome().ok and tools.lammps().ok and tools.packmol().ok):
        pytest.skip("needs AmberTools, Packmol and LAMMPS")
    from molforge.core.engine import lammps as engine
    from molforge.core.project import Project
    from molforge.core.remote import detect as det
    from molforge.gui.views.network import NetworkDialog
    fix = Path(__file__).parent / "fixtures" / "remote"
    li = det.parse_lammps_help((fix / "lmp_h_29Aug2024u4_linux_intelmpi.txt").read_text(encoding="utf-8"))
    li.exe, li.launcher = "lmp_mpi", "srun"
    ClusterProfile(alias="real", host="login.example.edu", user="alice", auth="key", scheduler="slurm",
                   workdir="/work/alice/molforge", lammps=li).save()
    proj = Project.create(tmp_path / "p")
    window.state.set_project(proj)
    d = NetworkDialog(window)
    d.where.setCurrentIndex(d.where.findData("real"))
    assert not d.engine.isEnabled() and d.engine.currentData() == "bond/react"
    d.charges.setCurrentIndex(d.charges.findData("gasteiger"))
    d.n_epoxy.setValue(20)
    d.n_amine.setValue(10)
    d.target.setValue(0.15)
    d.max_ps.setValue(2)
    assert d._form.isRowVisible(d.account)
    d._accept()
    assert d.result() == 0 and "Account" in d.msg.text()          # every bundle names its allocation
    d.account.setText("hpc_alloc_A")
    d._accept()
    build = window.views[0]
    build.start_network(d.values())
    qtbot.waitUntil(lambda: build.network_status.property("status") in ("ok", "error"), timeout=600000)
    assert build.network_status.property("status") == "ok", build.network_status.text()
    row = proj.jobs()[0]
    assert row["status"] == "exported" and "bundle" in build.network_status.text()
    assert "#SBATCH --account=hpc_alloc_A" in proj.path("bundles", row["id"], "job.slurm").read_text(encoding="utf-8")
    back = proj.path("results", row["id"])                            # the user ran it and copied it back
    shutil.copytree(proj.path("bundles", row["id"]), back)
    run = engine.run(back, "in.protocol", accel="cpu", threads=2)
    assert run.returncode == 0 and not run.errors, run.errors
    (back / ".molforge_exit").write_text("0\n")
    jv = window.views[3]
    jv.refresh_table()
    jv.table.selectRow(0)
    jv.import_selected()
    qtbot.waitUntil(lambda: window.state.box is not None, timeout=600000)
    st = window.state
    assert st.molecule is st.box and st.typing.ok and st.molecule.meta["crosslink"]["job"] == row["id"]
    assert "oh" in set(st.molecule.atoms["gaff_type"]) and proj.jobs()[0]["status"] == "completed"


def test_the_lmp_fc_dialog_leaves_activation_checkpointing_automatic_unless_asked(qtbot, monkeypatch):
    """ADR-0050 A6 (2026-12-22): Automatic by default (on above 3,072 atoms when the job is written), Off and On kept."""
    from types import SimpleNamespace

    from molforge.core.potentials import fc_chain
    from molforge.gui.views.jobs import FairchemOptionsDialog
    pot = SimpleNamespace(name="tiny", extra={"datasets": ["omol"], "trained": {"omol": ["energy", "forces"]}})
    got = []
    monkeypatch.setattr(fc_chain, "options_for", lambda *a, **k: got.append(k["activation_checkpointing"]))
    d = FairchemOptionsDialog(None, pot)
    qtbot.addWidget(d)
    assert d.save_memory.currentText().startswith("Automatic")
    for i in range(3):
        d.save_memory.setCurrentIndex(i)
        d.options()
    assert got == [None, False, True]
