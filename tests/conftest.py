import os
import shutil
import sys
import tempfile
from pathlib import Path

import pytest
from PySide6.QtCore import QCoreApplication, Qt

# The user's own MolForge home (cluster profiles, allocations, keys, credentials) is out of bounds for every test
# (user rule, 2026-11-29): the guard of core.home is on before molforge is imported, here and in every subprocess,
# and the session fails if anything reached the real home, even where the error was caught (pytest_sessionfinish).
_SESSION = Path(tempfile.mkdtemp(prefix="molforge_tests_"))
GUARD_LOG = _SESSION / "guard.log"
os.environ["MOLFORGE_HOME_GUARD"] = "1"
os.environ["MOLFORGE_GUARD_LOG"] = str(GUARD_LOG)

from molforge.core import home as _home  # noqa: E402
from molforge.core import tools  # noqa: E402

_home.isolate(_SESSION / "home")          # collection and session-scoped code; each test then gets its own (below)

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ["MOLFORGE_OFFLINE"] = "1"     # tests may only talk to the in-process mock cluster (loopback)
QCoreApplication.setAttribute(Qt.ApplicationAttribute.AA_ShareOpenGLContexts)   # before pytest-qt's QApplication
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def _lammps_has(package: str) -> bool:
    """Whether this machine's LAMMPS has ``package`` (conda-forge's lacks REACTION, so no fix bond/react)."""
    if not tools.lammps().ok:
        return False
    try:
        from molforge.core.engine import lammps as eng
        return package in eng.capabilities().packages
    except Exception:
        return False


def _gaff2_is_validated() -> bool:
    """MolForge's GAFF2 is gaff2.dat v2.2.30 (AmberTools 26); the amber tests check its line numbers and values."""
    try:
        from molforge.core.ff.amber import parse_dat
        return parse_dat(tools.gaff_file("gaff2")).version == "2.2.30"
    except Exception:
        return False


def pytest_sessionfinish(session, exitstatus):
    """A test, or a subprocess of one, that reached the user's own home fails the session, even if it caught the
    error."""
    lines = GUARD_LOG.read_text(encoding="utf-8").splitlines() if GUARD_LOG.exists() else []
    if lines:
        nl = "\n  "
        sys.stderr.write(f"\nThe user's own MolForge home was reached (core.home guard):{nl}{nl.join(lines)}\n")
        session.exitstatus = 1


def pytest_collection_modifyitems(config, items):
    have = {
        "lammps": tools.lammps().ok,
        "packmol": tools.packmol().ok,
        "orca": tools.orca().ok,
        "amber": tools.amberhome().ok,
        "foyer": tools.foyer().ok,
        "ligpargen": tools.ligpargen().ok,
        "pcff": (tools.tools_dir() / "frc" / "pcff_templates.dat").is_file(),
        "msi2lmp": tools.msi2lmp().ok,
        "iff": (tools.tools_dir() / "frc" / "iff_1_5" / "pcff_interface_v1_5.frc").is_file(),
        "mace": tools.mace().ok,
        "fairchem": tools.fairchem().ok,
        "xtb": tools.xtb().ok,
        "bond_react": _lammps_has("REACTION"),
        "mc": _lammps_has("MC"),
        "lammps_gpu": _lammps_has("GPU"),
    }
    if have["amber"] and not _gaff2_is_validated():   # CI's conda-forge AmberTools 25 ships gaff2.dat 2.2.20
        have["amber"] = False
    for item in items:
        for mark, ok in have.items():
            if mark in item.keywords and not ok:
                why = {"bond_react": "this LAMMPS has no REACTION package (fix bond/react)",
                       "mc": "this LAMMPS has no MC package (fix gcmc, fix widom)",
                       "lammps_gpu": "this LAMMPS has no GPU package (conda-forge's CPU build on Linux, macOS)",
                       "amber": "AmberTools with gaff2.dat v2.2.30 (AmberTools 26) not available"}.get(mark)
                item.add_marker(pytest.mark.skip(reason=why or f"{mark} not available on this machine"))


@pytest.fixture
def ethanol():
    from molforge.core.build.rdkit_bridge import from_smiles
    return from_smiles("CCO", "ethanol")


@pytest.fixture
def has_git():
    if not shutil.which("git"):
        pytest.skip("git not installed")


class _MemoryKeyring:
    """In-memory keyring backend: tests never read or write the real OS credential store."""

    priority = 1

    def __init__(self):
        self.store = {}

    def get_password(self, service, user):
        return self.store.get((service, user))

    def set_password(self, service, user, password):
        self.store[(service, user)] = password

    def delete_password(self, service, user):
        from keyring.errors import PasswordDeleteError
        if (service, user) not in self.store:
            raise PasswordDeleteError(user)
        del self.store[(service, user)]

    def get_credential(self, service, user):
        return None


@pytest.fixture(autouse=True)
def _diagnostics_undone():
    """A test that runs ``cli.main`` or ``gui.app.main`` starts MolForge's log and hooks (core.diagnostics); undo
    them after every test, so the next test's set-up is not skipped and writes into its own home."""
    yield
    from molforge.core import diagnostics
    diagnostics.shutdown()


@pytest.fixture(autouse=True)
def _no_active_project():
    """``Project.active`` (the last project opened in the process) is per test: one test's accepted parameters (a
    boron set) must not reach the next."""
    from molforge.core.project import Project
    Project.active = None
    yield
    Project.active = None


@pytest.fixture(autouse=True)
def _isolated_home(tmp_path_factory, monkeypatch):
    """Every test gets its own MolForge home, SSH key folder and in-memory keyring."""
    import keyring
    import keyring.backend

    home = tmp_path_factory.mktemp("mfhome")
    monkeypatch.setenv("MOLFORGE_HOME", str(home / ".molforge"))
    monkeypatch.setenv("MOLFORGE_SSH_DIR", str(home / ".ssh"))
    kr = type("MemKR", (_MemoryKeyring, keyring.backend.KeyringBackend), {"_molforge_isolated": True})()
    old = keyring.get_keyring()
    keyring.set_keyring(kr)
    yield kr
    keyring.set_keyring(old)


@pytest.fixture
def mock_cluster(tmp_path, monkeypatch):
    """(the command-line tests) The mock cluster, a detected profile 'mock' signing in with an installed key, and the command line's
    terminal prompter answering like the user would."""
    from molforge import cli
    from molforge.core.remote import detect, keys
    from molforge.core.remote.connection import LoopThread, RemoteSession, close_all
    from molforge.core.remote.profile import ClusterProfile
    from tests.mock_cluster import MockCluster, ScriptedPrompter
    c = MockCluster(tmp_path / "cluster")
    LoopThread.get().run(c.start())
    monkeypatch.setattr(cli, "_TerminalPrompter", lambda: ScriptedPrompter())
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
