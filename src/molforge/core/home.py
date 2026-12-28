"""MolForge's own folder, and the guard that keeps tests, examples and documentation scripts out of the user's.

The home folder (``~/.molforge``, ``MOLFORGE_HOME`` overrides) holds the cluster profiles, the allocations, the
speed and QM-timing registries, plugin approvals, logs and caches; ``~/.ssh`` (``MOLFORGE_SSH_DIR`` overrides) holds
the keys MolForge generates, and the credential store holds passphrases. None of it may be touched by a test, an
example or a documentation script (user rule, 2026-11-29).

- :func:`isolate` gives the running process a new home, key folder and an in-memory credential store, and turns the
  guard on. Every documentation script calls it first; ``MOLFORGE_ISOLATED=1`` makes ``import molforge`` call it,
  so a command-line example run that way is isolated too.
- :func:`guard` (on while ``MOLFORGE_HOME_GUARD=1``) is a Python audit hook: opening, listing, creating, renaming or
  removing anything under the real home or the real key folder raises :class:`RealHomeTouched`, before the file is
  reached, and so does reading a password from the real credential store. Each refusal is also appended to
  ``MOLFORGE_GUARD_LOG`` when it is set, so a refusal that some code catches still fails the test session.

The guard is inherited by subprocesses through the environment: ``import molforge`` installs it there too.
"""
from __future__ import annotations

import os
import sys
import tempfile
from pathlib import Path

GUARD_ENV, LOG_ENV, ROOTS_ENV, ISOLATED_ENV = ("MOLFORGE_HOME_GUARD", "MOLFORGE_GUARD_LOG", "MOLFORGE_GUARD_ROOTS",
                                               "MOLFORGE_ISOLATED")
_EVENTS = {"open", "os.listdir", "os.scandir", "os.mkdir", "os.remove", "os.rmdir", "os.rename", "os.replace",
           "os.chmod", "os.truncate", "os.utime", "shutil.copyfile", "shutil.copytree", "shutil.rmtree",
           "shutil.move", "os.startfile"}
_state = {"installed": False, "roots": None}


class RealHomeTouched(PermissionError):
    """A guarded process (a test, an example, a documentation script) reached the user's own MolForge home."""


def default_home() -> Path:
    return Path.home() / ".molforge"


def default_ssh_dir() -> Path:
    return Path.home() / ".ssh"


def molforge_home() -> Path:
    """``MOLFORGE_HOME``, else ``~/.molforge``. With the guard on, the default is refused: a guarded process that
    lost its isolated home must not fall back to the user's."""
    env = os.environ.get("MOLFORGE_HOME")
    if env:
        return Path(env)
    if guard_on():
        _refuse("MolForge home (MOLFORGE_HOME is not set)", default_home())
    return default_home()


def ssh_dir() -> Path:
    """Where generated keys are written: ``MOLFORGE_SSH_DIR``, else ``~/.ssh`` (refused with the guard on)."""
    env = os.environ.get("MOLFORGE_SSH_DIR")
    if env:
        return Path(env)
    if guard_on():
        _refuse("SSH key folder (MOLFORGE_SSH_DIR is not set)", default_ssh_dir())
    return default_ssh_dir()


def guard_on() -> bool:
    return os.environ.get(GUARD_ENV) == "1"


def roots() -> list[str]:
    """The guarded folders, normalised: ``MOLFORGE_GUARD_ROOTS`` (set by :func:`guard`, so a subprocess with another
    user profile still guards the same ones), else the real home and key folder."""
    env = os.environ.get(ROOTS_ENV)
    paths = env.split(os.pathsep) if env else [str(default_home()), str(default_ssh_dir())]
    return [os.path.normcase(os.path.abspath(p)).rstrip("\\/") for p in paths if p]


def _under(path, rts) -> str | None:
    if isinstance(path, int):
        return None
    try:
        p = os.fsdecode(path)
    except TypeError:
        return None
    p = os.path.normcase(os.path.abspath(p))
    for r in rts:
        if p == r or p.startswith(r + os.sep) or p.startswith(r + "/"):
            return p
    return None


def _refuse(what: str, path) -> None:
    msg = f"a guarded process reached the user's own {what}: {path}"
    log = os.environ.get(LOG_ENV)
    if log:
        try:
            with open(log, "a", encoding="utf-8") as f:
                f.write(f"{os.getpid()} {msg}\n")
                if os.environ.get("MOLFORGE_GUARD_TRACE") == "1":     # where it came from (debugging a refusal)
                    import traceback
                    f.write("".join(traceback.format_stack(limit=25)) + "\n")
        except OSError:
            pass
    raise RealHomeTouched(msg)


def _hook(event: str, args) -> None:
    if event not in _EVENTS or not guard_on():
        return
    rts = _state["roots"]
    for a in args[:2]:
        hit = _under(a, rts)
        if hit is not None:
            _refuse(f"MolForge home or key folder ({event})", hit)


def guard() -> None:
    """Turn the guard on for this process and its children (idempotent)."""
    os.environ[GUARD_ENV] = "1"
    if not os.environ.get(ROOTS_ENV):
        os.environ[ROOTS_ENV] = os.pathsep.join([str(default_home()), str(default_ssh_dir())])
    _state["roots"] = roots()
    os.environ.setdefault("PYTHON_KEYRING_BACKEND", "keyring.backends.null.Keyring")   # for child processes
    if not _state["installed"]:
        sys.addaudithook(_hook)
        _state["installed"] = True


def check_keyring(keyring_backend) -> None:
    """With the guard on, only an isolated credential store may be used: the in-memory one of :func:`isolate` (or
    the tests'), or keyring's null and fail back-ends."""
    if not guard_on():
        return
    if getattr(keyring_backend, "_molforge_isolated", False):
        return
    if type(keyring_backend).__module__ in ("keyring.backends.null", "keyring.backends.fail"):
        return
    _refuse("credential store", f"{type(keyring_backend).__module__}.{type(keyring_backend).__name__}")


def isolate(root: str | os.PathLike | None = None, *, prefix: str = "molforge_isolated_") -> Path:
    """A new MolForge home, key folder and in-memory credential store for this process (and its children), with the
    guard on. ``root``: the folder to hold them (made if missing), else a new temporary one. Returns ``root``."""
    base = Path(root) if root is not None else Path(tempfile.mkdtemp(prefix=prefix))
    (base / ".molforge").mkdir(parents=True, exist_ok=True)
    os.environ["MOLFORGE_HOME"] = str(base / ".molforge")
    os.environ["MOLFORGE_SSH_DIR"] = str(base / ".ssh")
    os.environ[ISOLATED_ENV] = "1"
    guard()
    try:
        import keyring
        import keyring.backend

        class _Memory(keyring.backend.KeyringBackend):
            priority = 1
            _molforge_isolated = True

            def __init__(self):
                super().__init__()
                self.store: dict = {}

            def get_password(self, service, user):
                return self.store.get((service, user))

            def set_password(self, service, user, password):
                self.store[(service, user)] = password

            def delete_password(self, service, user):
                from keyring.errors import PasswordDeleteError
                if (service, user) not in self.store:
                    raise PasswordDeleteError(user)
                del self.store[(service, user)]

        keyring.set_keyring(_Memory())
    except ImportError:
        pass
    return base


def isolate_from_env() -> None:
    """``import molforge``: isolate when ``MOLFORGE_ISOLATED=1`` names no home yet; guard when the guard is on."""
    if os.environ.get(ISOLATED_ENV) == "1" and not os.environ.get("MOLFORGE_HOME"):
        isolate()
    elif guard_on():
        guard()
