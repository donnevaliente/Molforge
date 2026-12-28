"""Add Cluster (Phase 5.6, from the coverage report: 41 % of gui/remote_ui.py ran). The dialog's three pages
against the in-process mock cluster: the checks on the connection page, Connect and Detect (a new key installed and
checked on its own, then read-only detection), the review and Save. Nothing here connects anywhere else."""
from __future__ import annotations

import pytest

pytest.importorskip("PySide6")
pytestmark = [pytest.mark.gui, pytest.mark.remote]

from molforge.core.remote import secrets  # noqa: E402
from molforge.core.remote.connection import LoopThread, close_all  # noqa: E402
from molforge.core.remote.profile import ClusterProfile, molforge_home  # noqa: E402

from .mock_cluster import MockCluster, ScriptedPrompter  # noqa: E402


@pytest.fixture
def cluster(tmp_path):
    c = MockCluster(tmp_path / "cluster")
    LoopThread.get().run(c.start())
    yield c
    close_all()
    LoopThread.get().run(c.stop())


@pytest.fixture
def dialog(qtbot):
    from molforge.gui.remote_ui import AddClusterDialog
    from molforge.gui.tasks import TaskCenter
    tasks = TaskCenter()
    d = AddClusterDialog(None, tasks)
    qtbot.addWidget(d)
    d.tasks_ref = tasks
    return d


def _connection_page(d, c, alias="mock"):
    d.alias.setText(alias)
    d.host.setText(f"{c.user}@127.0.0.1:{c.port}")         # pasted as user@host:port
    d.user.setText("")


def test_the_connection_page_checks_before_signing_in(dialog, cluster):
    d = dialog
    assert d.next_btn.text() == "Continue" and not d.back_btn.isEnabled()
    d.alias.setText("my cluster")                             # a space: not a file name
    d.host.setText("127.0.0.1")
    d._next()
    assert d.stack.currentIndex() == 0 and "Name:" in d.status.text()
    d.alias.setText("mock")
    d.host.setText("")
    d._next()
    assert d.stack.currentIndex() == 0 and d.status.text()
    ClusterProfile(alias="taken", host="127.0.0.1", user="alice").save()
    _connection_page(d, cluster, alias="taken")
    d._next()
    assert d.stack.currentIndex() == 0 and "already exists" in d.status.text()
    _connection_page(d, cluster)
    d._next()
    assert d.stack.currentIndex() == 1 and d.next_btn.text() == "Connect and Detect"
    assert d.host.text() == "127.0.0.1" and d.user.text() == cluster.user and d.port.value() == cluster.port
    d._go(0)
    assert d.back_btn.isEnabled() is False


def test_connect_and_detect_installs_a_key_detects_and_saves(dialog, cluster, qtbot):
    d = dialog
    _connection_page(d, cluster)
    d._next()
    assert d.auth_gen.isChecked()                             # a new MolForge key is the default
    d.prompter = ScriptedPrompter()                           # answers the sign-in like the user would
    saved = []
    d.finished_profile.connect(saved.append)
    d._next()                                                 # Connect and Detect, in the background
    assert not d.next_btn.isEnabled()
    qtbot.waitUntil(lambda: d.stack.currentIndex() == 2 or "rror" in d.status.text(), timeout=60000)
    assert d.stack.currentIndex() == 2, d.status.text()
    assert d.next_btn.text() == "Save Cluster" and d.next_btn.isEnabled()
    p = d.profile
    assert p.auth == "key" and p.key_path and "public key installed" in d.r_notes.toPlainText()
    assert "key-only sign-in works" in d.r_notes.toPlainText()
    assert d.r_sched.text().startswith("SLURM") and d.r_parts.rowCount() == len(p.partitions) > 0
    assert d.r_workdir.text() == p.workdir and p.workdir.startswith("/")
    # Save refuses an empty work folder, then saves the edited review values
    d.r_workdir.setText("")
    d._next()
    assert "work folder" in d.status.text() and not saved
    d.r_workdir.setText("/work/alice/molforge")
    d.r_lmp_exe.setText("lmp_mpi")
    d.r_launcher.setCurrentText("srun")
    d._next()
    assert saved and saved[0].alias == "mock"
    back = ClusterProfile.load("mock")
    assert back.workdir == "/work/alice/molforge" and back.lammps.exe == "lmp_mpi" and back.auth == "key"
    assert (molforge_home() / "clusters" / "mock.toml").exists()


def test_password_sign_in_is_remembered_only_when_asked(dialog, cluster, qtbot):
    d = dialog
    _connection_page(d, cluster, alias="pwonly")
    d._next()
    d.auth_pw.setChecked(True)
    d.remember_pw.setChecked(True)
    d.prompter = ScriptedPrompter(password="secret")
    d._next()
    qtbot.waitUntil(lambda: d.stack.currentIndex() == 2 or "rror" in d.status.text(), timeout=60000)
    assert d.stack.currentIndex() == 2, d.status.text()
    assert d.profile.auth == "password" and not d.profile.key_path
    assert secrets.get("pwonly", "password") == "secret"      # ticked: kept in the keyring
    assert "secret" not in d.r_notes.toPlainText()


def test_a_failed_sign_in_says_why_and_stays_on_the_page(dialog, cluster, qtbot):
    d = dialog
    _connection_page(d, cluster, alias="wrongpw")
    d._next()
    d.auth_pw.setChecked(True)
    d.prompter = ScriptedPrompter(password="not-the-password")
    d._next()
    qtbot.waitUntil(lambda: d.next_btn.isEnabled(), timeout=60000)
    assert d.stack.currentIndex() == 1 and d.status.text()
    assert secrets.get("wrongpw", "password") is None
