"""The user's own MolForge home is out of bounds for tests, examples and documentation scripts (user rule,
2026-11-29): the guard of core.home is on for every test and its subprocesses, reaching the real home or key folder
or credential store is refused, every documentation script isolates itself, and an example run with
``MOLFORGE_ISOLATED=1`` gets a home of its own. conftest's ``pytest_sessionfinish`` fails the whole session if any
test reached the real home, even where the error was caught."""
from __future__ import annotations

import ast
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

from molforge.core import home

ROOT = Path(__file__).parents[1]
REAL_HOME, REAL_SSH = home.default_home(), home.default_ssh_dir()
# the scripts that make real bundles for the user's own account, run by the user alone (their first lines say so)
YOURS = {"charge_benchmark.py", "ncmc_detailed_balance.py", "ncmc_gate_combine.py", "stress_relaxation_bundle.py", "tg_report.py", "vitrimer_pilot_bundle.py",
         "vitrimer_step_strain_bundle.py", "vitrimer_tg_bundle.py"}


@pytest.fixture
def probe_log(tmp_path, monkeypatch):
    """A deliberate probe logs into its own file, not the session's (which would fail the session)."""
    log = tmp_path / "probe.log"
    monkeypatch.setenv(home.LOG_ENV, str(log))
    return log


def test_every_test_runs_guarded_in_a_home_of_its_own():
    assert home.guard_on() and home._state["installed"]
    assert Path(os.environ["MOLFORGE_HOME"]) != REAL_HOME and Path(os.environ["MOLFORGE_SSH_DIR"]) != REAL_SSH
    from molforge.core.remote.profile import molforge_home, ssh_dir
    assert molforge_home() == Path(os.environ["MOLFORGE_HOME"]) and ssh_dir() == Path(os.environ["MOLFORGE_SSH_DIR"])
    import keyring
    home.check_keyring(keyring.get_keyring())          # the in-memory store of conftest passes


@pytest.mark.parametrize("touch", [
    lambda: open(REAL_HOME / "clusters" / "probe.toml", encoding="utf-8"),
    lambda: open(REAL_HOME / "allocations.json", "w", encoding="utf-8"),
    lambda: os.listdir(REAL_HOME),
    lambda: os.mkdir(REAL_HOME / "probe"),
    lambda: open(REAL_SSH / "id_ed25519", "rb"),
    lambda: list(REAL_SSH.iterdir()),
], ids=["profile", "allocations", "list", "mkdir", "key", "key folder"])
def test_reaching_the_real_home_or_keys_is_refused_before_the_file_is_reached(touch, probe_log):
    with pytest.raises(home.RealHomeTouched, match="user's own MolForge home or key folder"):
        touch()
    assert "reached the user's own" in probe_log.read_text(encoding="utf-8")


def test_losing_the_isolated_home_does_not_fall_back_to_the_real_one(monkeypatch, probe_log):
    monkeypatch.delenv("MOLFORGE_HOME")
    with pytest.raises(home.RealHomeTouched, match="MOLFORGE_HOME is not set"):
        home.molforge_home()
    from molforge.core import diagnostics
    from molforge.core.ff import qmcost
    with pytest.raises(home.RealHomeTouched):
        qmcost.history_file()
    with pytest.raises(home.RealHomeTouched):
        diagnostics.log_dir()
    monkeypatch.delenv("MOLFORGE_SSH_DIR")
    with pytest.raises(home.RealHomeTouched, match="MOLFORGE_SSH_DIR is not set"):
        home.ssh_dir()


def test_the_real_credential_store_is_refused(monkeypatch, probe_log):
    import keyring

    class Real(keyring.backend.KeyringBackend):          # stands for the Windows Credential Manager
        priority = 1

        def get_password(self, s, u):
            raise AssertionError("the real store was read")

        def set_password(self, s, u, p):
            raise AssertionError("the real store was written")

        def delete_password(self, s, u):
            raise AssertionError("the real store was changed")

    monkeypatch.setattr(keyring, "get_keyring", lambda: Real())
    from molforge.core.remote import secrets
    for call in (lambda: secrets.get("mycluster", "password"), lambda: secrets.put("mycluster", "password", "x"),
                 lambda: secrets.delete("mycluster", "password")):
        with pytest.raises(home.RealHomeTouched, match="credential store"):
            call()


def test_a_subprocess_inherits_the_guard(probe_log):
    code = f"import molforge; open({str(REAL_HOME / 'clusters' / 'probe.toml')!r})"
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=os.environ.copy())
    assert r.returncode != 0 and "RealHomeTouched" in r.stderr
    assert "probe.toml" in probe_log.read_text(encoding="utf-8")


def test_an_example_run_isolated_gets_a_home_of_its_own(tmp_path):
    """``MOLFORGE_ISOLATED=1`` (the manual's examples, run from a shell): a new home, key folder and credential
    store, the guard on, and nothing of the user's reached."""
    env = {k: v for k, v in os.environ.items() if k not in ("MOLFORGE_HOME", "MOLFORGE_SSH_DIR", home.GUARD_ENV)}
    env.update({"MOLFORGE_ISOLATED": "1", home.LOG_ENV: str(tmp_path / "log")})
    code = ("import os, keyring, molforge; from molforge.core import home; from molforge.core.remote import profile;"
            "print(profile.molforge_home()); print(profile.ssh_dir()); print(home.guard_on());"
            "print(getattr(keyring.get_keyring(), '_molforge_isolated', False))")
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=env, cwd=tmp_path)
    assert r.returncode == 0, r.stderr
    got_home, got_ssh, on, isolated = r.stdout.splitlines()
    assert Path(got_home) != REAL_HOME and Path(got_ssh) != REAL_SSH and on == "True" and isolated == "True"
    assert not (tmp_path / "log").exists()


def _imports_molforge(tree: ast.AST) -> bool:
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and (node.module or "").split(".")[0] == "molforge":
            return True
        if isinstance(node, ast.Import) and any(a.name.split(".")[0] == "molforge" for a in node.names):
            return True
    return False


def _calls_isolate(tree: ast.Module) -> bool:
    """A call of ``isolate(...)`` (core.home) anywhere in the script."""
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            f = node.func
            if (isinstance(f, ast.Name) and f.id == "isolate") or (isinstance(f, ast.Attribute) and f.attr == "isolate"):
                return True
    return False


def test_every_documentation_script_isolates_itself():
    """Each script in scripts/ that uses MolForge calls core.home.isolate, unless it is one of the user's own
    bundle tools, which says so in its first lines."""
    wrong, yours = [], set()
    for p in sorted((ROOT / "scripts").glob("*.py")):
        text = p.read_text(encoding="utf-8")
        tree = ast.parse(text)
        if not _imports_molforge(tree):
            continue
        if re.search(r"^# molforge-home: yours\. ", text, re.M):
            yours.add(p.name)
            assert not _calls_isolate(tree), f"{p.name} is marked yours and isolates itself"
        elif not _calls_isolate(tree):
            wrong.append(p.name)
    assert not wrong, f"scripts that use MolForge without core.home.isolate(): {wrong}"
    assert yours == YOURS, f"the user's own scripts changed: {sorted(yours ^ YOURS)}"


def test_the_examples_and_the_manual_never_name_the_real_home_in_code():
    """The example plugin and the manual's runnable lines do not reach ~/.molforge or ~/.ssh themselves."""
    pat = re.compile(r"Path\.home\(\)|expanduser\(|~[/\\]\.molforge|~[/\\]\.ssh|%USERPROFILE%")
    for p in (ROOT / "examples").rglob("*.py"):
        assert not pat.search(p.read_text(encoding="utf-8")), p
    text = (ROOT / "docs" / "manual" / "13-examples.md").read_text(encoding="utf-8")
    for block in re.findall(r"```[a-z]*\n(.*?)```", text, re.S):
        assert not pat.search(block), block[:200]


def test_no_default_ssh_key_is_offered_where_none_is_meant():
    """asyncssh reads ``client_keys=[]`` as "every default key in ~/.ssh": the guard found the mock-cluster tests
    reading the user's own key folder that way. A jump host and a password sign-in now offer no key; a key profile
    without a key file keeps the default keys, as OpenSSH does, except in a guarded process."""
    from molforge.core.remote.connection import RemoteSession
    from molforge.core.remote.profile import ClusterProfile, Hop
    from tests.mock_cluster import ScriptedPrompter
    for auth, expect in (("password", None), ("agent", None), ("key", None)):     # guarded: never ~/.ssh
        prof = ClusterProfile(alias="x", host="login.hpc.example.edu", user="you", auth=auth,
                              jump=[Hop("gateway.example.edu")])
        s = RemoteSession(prof, ScriptedPrompter())
        assert s._keys_for(prof.jump[0], []) is None                      # a jump host: never a default key
        assert s._keys_for(s.target, []) == expect, auth
        assert s._keys_for(s.target, ["k"]) == ["k"]
    import os
    os.environ[home.GUARD_ENV] = "0"                                          # the user's own window: as OpenSSH
    try:
        mine = RemoteSession(ClusterProfile(alias="y", host="h", user="u"), ScriptedPrompter())
        assert mine._keys_for(mine.target, []) == ()
    finally:
        os.environ[home.GUARD_ENV] = "1"
