"""ed25519 key generation and an ``ssh-copy-id`` equivalent (ADR-0018 §2).

The key is written to ``~/.ssh/molforge_<alias>_ed25519`` (``MOLFORGE_SSH_DIR`` overrides; tests
always set it). Its optional passphrase goes to the OS keyring. Installation uses **SFTP**, not
shell commands, so no quoting can go wrong: create ``~/.ssh`` (0700), append the public key to
``authorized_keys`` only if it is not already there, set 0600. Verification is a fresh login that
may use **only** the new key.
"""
from __future__ import annotations

import os
from dataclasses import replace
from pathlib import Path, PurePosixPath

import asyncssh

from . import secrets
from .connection import AuthCancelled, RemoteSession
from .profile import ClusterProfile, ssh_dir


def key_path_for(alias: str) -> Path:
    return ssh_dir() / f"molforge_{alias}_ed25519"


def generate(alias: str, passphrase: str | None = None, comment: str = "molforge") -> tuple[Path, str]:
    """Create the key pair (refuses to overwrite). Returns (private key path, public key line)."""
    path = key_path_for(alias)
    if path.exists():
        raise FileExistsError(f"{path} already exists; import it instead of generating a new key")
    path.parent.mkdir(parents=True, exist_ok=True)
    key = asyncssh.generate_private_key("ssh-ed25519", comment=comment)
    data = key.export_private_key("openssh", passphrase) if passphrase else key.export_private_key("openssh")
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "wb") as f:
        f.write(data)
    pub = key.export_public_key("openssh").decode().strip()
    Path(str(path) + ".pub").write_text(pub + "\n", encoding="utf-8", newline="\n")
    if passphrase:
        secrets.put(alias, "key-passphrase", passphrase)
    return path, pub


def public_key_of(path: str | Path, passphrase: str | None = None) -> str:
    pub = Path(str(path) + ".pub")
    if pub.exists():
        return pub.read_text(encoding="utf-8").strip()
    k = asyncssh.read_private_key(str(path), passphrase)
    return k.export_public_key("openssh").decode().strip()


def install(session: RemoteSession, public_key: str) -> bool:
    """Append ``public_key`` to the remote ``~/.ssh/authorized_keys`` if missing. True if it was added."""
    home = session.profile.home or session.run('printf %s "$HOME"').stdout.strip()
    if not home:
        raise RuntimeError("could not determine the remote home directory")
    sshd = PurePosixPath(home) / ".ssh"
    ak = sshd / "authorized_keys"
    session.makedirs(sshd)
    session.chmod(sshd, 0o700)
    current = session.read_text(ak) or ""
    body = " ".join(public_key.split()[:2])
    if any(" ".join(ln.split()[:2]) == body for ln in current.splitlines()):
        session.chmod(ak, 0o600)
        return False
    new = current + ("" if current.endswith("\n") or not current else "\n") + public_key.strip() + "\n"
    session.write_text(ak, new, mode=0o600)
    return True


class _KeyOnly:
    """A prompter that refuses every interactive method, so success proves the key works alone."""

    def __init__(self, base):
        self.base = base

    def confirm_host_key(self, *a):
        return self.base.confirm_host_key(*a)

    def ask_password(self, *a):
        return None

    def ask_kbdint(self, *a):
        return None

    def ask_passphrase(self, *a):
        return self.base.ask_passphrase(*a)


def verify_key_login(profile: ClusterProfile, prompter, known_hosts: Path | None = None) -> bool:
    """Log in with the key only (no password, no MFA) and run ``true``. MFA-enforcing clusters may
    legitimately require a second factor even with a key; then this returns False and says so."""
    s = RemoteSession(replace(profile, auth="key"), _KeyOnly(prompter), known_hosts, preferred_auth="publickey")
    try:
        return s.run("true", login=False).ok
    except (AuthCancelled, asyncssh.PermissionDenied, asyncssh.DisconnectError):
        return False
    finally:
        try:
            s.close()
        except Exception:
            pass
