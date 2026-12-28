"""The This PC terminal (2026-11-20): a shell on this computer for the commands that must start there (scp up and
back, ssh host "squeue"), with cluster aliases usable as ssh host names. Nothing here connects anywhere:
``ssh -G`` only prints the configuration it would use."""
from __future__ import annotations

import os
import re
import time
from pathlib import Path

import pytest

from molforge.core.remote.profile import ClusterProfile, Hop
from molforge.core.remote.sshconfig import host_block, ssh_config_text, write_ssh_config

ANSI = re.compile(r"\x1b\[[0-9;?]*[A-Za-z]|\x1b\][^\x07]*\x07")


@pytest.fixture
def home(tmp_path, monkeypatch):
    monkeypatch.setenv("MOLFORGE_HOME", str(tmp_path / "home"))
    monkeypatch.setenv("MOLFORGE_SSH_DIR", str(tmp_path / "ssh"))
    return tmp_path


def _prof(**kw) -> ClusterProfile:
    d = dict(alias="testc", host="cluster.example.org", user="alice", port=2222, auth="key",
             key_path=r"C:\Users\Some One\.ssh\id_ed25519", jump=[Hop("gw.example.org", 22, "alice")])
    d.update(kw)
    return ClusterProfile(**d)


def test_ssh_config_has_the_profile_settings(home):
    text = ssh_config_text([_prof()], home / "kh", home / "ssh" / "config")
    assert "Host testc\n    HostName cluster.example.org\n    User alice\n    Port 2222\n" in text
    assert '    IdentityFile "C:/Users/Some One/.ssh/id_ed25519"\n    IdentitiesOnly yes\n' in text
    assert "    ProxyJump alice@gw.example.org\n" in text
    assert "UserKnownHostsFile" in text and "Include" not in text          # no ~/.ssh/config yet
    (home / "ssh").mkdir()
    (home / "ssh" / "config").write_text("Host mine\n  HostName x\n")
    assert ssh_config_text([], home / "kh", home / "ssh" / "config").rstrip().endswith(
        '"' + str(home / "ssh" / "config").replace("\\", "/") + '"')
    # an agent/password profile names no key; port 22 is not written
    t = "\n".join(host_block(_prof(auth="agent", port=22, jump=[])))
    assert "IdentityFile" not in t and "Port" not in t
    # a value that would end the config line is refused, not written
    assert host_block(_prof(host="evil.org\n    ProxyCommand calc"))[0].startswith("# testc: left out")


def test_ssh_config_file_from_saved_profiles(home):
    _prof().save()
    f = write_ssh_config()
    assert f.parent == home / "home" and "Host testc" in f.read_text()
    assert b"\r\n" not in f.read_bytes()


@pytest.mark.skipif(os.name != "nt", reason="ConPTY shell: the target platform")
def test_local_shell_runs_with_cluster_aliases(home, tmp_path):
    from molforge.gui.localshell import find_shell, open_local_shell
    found = find_shell()
    if found is None or found[0] != "bash":
        pytest.skip("Git Bash is not installed")
    _prof().save()
    buf, ex = [], []
    start = tmp_path / "proj dir"
    start.mkdir()
    sh = open_local_shell(100, 30, on_data=buf.append, on_exit=ex.append, cwd=start)
    try:
        time.sleep(2)
        sh.write(b'pwd; ssh -G testc | grep -iE "^(hostname|port|proxyjump) "; '
                 b'_molforge_paths "C:\\Users\\x y\\f.txt" rel/a; printf "[%s]\\n" "${_mf_args[@]}"; exit 3\r')
        for _ in range(60):
            if ex:
                break
            time.sleep(0.5)
    finally:
        sh.close()
    out = ANSI.sub("", b"".join(buf).decode("utf-8", "replace"))
    assert ex == [3], out[-2000:]
    assert "proj dir" in out                                   # started in the requested folder
    assert "hostname cluster.example.org" in out and "port 2222" in out and "proxyjump alice@gw.example.org" in out
    assert "[/c/Users/x y/f.txt]" in out and "[rel/a]" in out  # Windows paths converted for MSYS scp


@pytest.mark.skipif(os.name != "nt", reason="Windows paths: the shell choice is Windows-only")
def test_wsl_bash_is_never_the_local_shell():
    from molforge.gui.localshell import _is_wsl_bash
    assert _is_wsl_bash(Path(r"C:\Windows\System32\bash.exe"))
    assert not _is_wsl_bash(Path(r"C:\Program Files\Git\bin\bash.exe"))


@pytest.mark.gui
def test_terminal_pane_opens_a_shell_on_this_pc(qtbot, home, tmp_path):
    pytest.importorskip("PySide6.QtWebEngineWidgets", exc_type=ImportError)  # also when a system library is missing
    from molforge.gui.localshell import find_shell
    if os.name != "nt" or find_shell() is None:
        pytest.skip("no local shell")
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    w.show()
    try:
        w.terminals._fill_menu()
        first = w.terminals.new_menu.actions()[0].text()
        assert first.startswith("This PC")
        t = w.open_local_terminal(str(tmp_path))
        assert t.local and w.terminals.tabs.tabText(w.terminals.tabs.currentIndex()).startswith("This PC")
        qtbot.waitUntil(lambda: t.shell is not None and t.shell.alive, timeout=20000)
        t.send("echo molforge-$((6*7))\r")
        box = {"text": ""}

        def poll():
            t.screen_text(lambda s: box.__setitem__("text", s or ""))
            return "molforge-42" in box["text"]
        qtbot.waitUntil(poll, timeout=20000)
    finally:
        w.terminals.close_all()
