"""Embedded terminal + per-job remote file list, against the mock cluster (decision 2026-11-16)."""
from __future__ import annotations

import threading
import time

import pytest

from molforge.core.remote.connection import DownloadCancelled, LoopThread, RemoteSession
from molforge.core.remote.profile import ClusterProfile

from .mock_cluster import MockCluster, ScriptedPrompter

pytestmark = pytest.mark.remote


@pytest.fixture
def cluster(tmp_path):
    c = MockCluster(tmp_path / "cluster")
    LoopThread.get().run(c.start())
    yield c
    LoopThread.get().run(c.stop())


def _session(c, prompter):
    p = ClusterProfile(alias="mock", host="127.0.0.1", port=c.port, user=c.user, auth="password", scheduler=c.scheduler)
    return RemoteSession(p, prompter)


class Screen:
    """Collects the raw bytes a terminal would receive."""

    def __init__(self):
        self.buf = b""
        self.exited = threading.Event()
        self.cv = threading.Condition()

    def data(self, b: bytes):
        with self.cv:
            self.buf += b
            self.cv.notify_all()

    def exit(self, status):
        self.exited.set()

    def wait_for(self, needle: bytes, timeout: float = 10.0) -> None:
        end = time.time() + timeout
        with self.cv:
            while needle not in self.buf:
                left = end - time.time()
                assert left > 0, f"timed out waiting for {needle!r}; screen: {self.buf[-400:]!r}"
                self.cv.wait(left)


def test_terminal_reuses_the_signed_in_connection_no_second_mfa(cluster):
    pr = ScriptedPrompter()
    s = _session(cluster, pr)
    assert s.run("true").ok and cluster.kbdint_logins == 1
    scr = Screen()
    sh = s.open_shell(80, 24, on_data=scr.data, on_exit=scr.exit)
    scr.wait_for(b"alice@mock:~$ ")
    sh.write(b"echo hello from the cluster\n")
    scr.wait_for(b"hello from the cluster\r\n")
    sh.resize(132, 40)
    sh.write(b"pwd\n")
    scr.wait_for(b"/home/alice\r\n")
    assert cluster.pty == ("xterm-256color", (80, 24)) and (132, 40) in cluster.resizes
    assert cluster.kbdint_logins == 1 and len(pr.kbdint_prompts) == 1      # the one sign-in, reused
    assert s.run("true").ok                                                 # commands still work alongside
    sh.write(b"exit\n")
    assert scr.exited.wait(10) and not sh.alive
    s.close()


def test_terminal_bytes_pass_through_unsplit_and_cwd(cluster):
    s = _session(cluster, ScriptedPrompter())
    job = f"{cluster.home}/molforge/proj/J1"
    cluster.local(job).mkdir(parents=True)
    scr = Screen()
    sh = s.open_shell(on_data=scr.data, on_exit=scr.exit, cwd=job)
    sh.write("echo ethanol é — ü\n".encode())
    scr.wait_for("ethanol é — ü\r\n".encode())                              # raw UTF-8 bytes, decoded by xterm.js
    sh.write(b"pwd\n")
    scr.wait_for(job.encode() + b"\r\n")
    sh.close()
    assert scr.exited.wait(10)
    s.close()


def test_listdir_and_download_with_progress_and_cancel(cluster, tmp_path):
    s = _session(cluster, ScriptedPrompter())
    job = f"{cluster.home}/molforge/proj/J2"
    d = cluster.local(job)
    (d / "restart").mkdir(parents=True)
    (d / "log.lammps").write_bytes(b"x" * (3 << 20) + b"END")
    (d / "in.protocol").write_text("units real\n")
    ents = s.listdir(job)
    assert [e.name for e in ents] == ["restart", "in.protocol", "log.lammps"]   # folders first
    assert ents[0].is_dir and ents[2].size == (3 << 20) + 3 and ents[2].path == f"{job}/log.lammps"
    seen = []
    out = s.download(f"{job}/log.lammps", tmp_path / "dl" / "log.lammps", progress=lambda a, b: seen.append((a, b)))
    assert out.read_bytes().endswith(b"END") and seen[-1] == ((3 << 20) + 3,) * 2 and len(seen) >= 3
    calls = []
    with pytest.raises(DownloadCancelled):
        s.download(f"{job}/log.lammps", tmp_path / "c" / "log.lammps",
                   progress=lambda a, b: calls.append(a), cancelled=lambda: len(calls) >= 1)
    assert not (tmp_path / "c" / "log.lammps").exists() and not list((tmp_path / "c").glob("*.part"))
    s.close()
