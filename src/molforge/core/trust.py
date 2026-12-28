"""Files that run code when MolForge opens them (ADR-0056 A): raw analysis scripts and ML model files.

Such a file is used only when its SHA-256 is on the person's own list, ``~/.molforge/trusted_files.json``.
MolForge adds the files it writes itself; anything else is added only when the person says yes (the GUI asks, the
command line needs ``--trust``). The list lives in the user's home, not in a project, so a project copied from
someone else cannot vouch for its own scripts. A file that changes gets a new hash and is asked about again.
"""
from __future__ import annotations

import hashlib
import json
import os
import time
from pathlib import Path

KINDS = {"script": "analysis script", "model": "model file"}
WARN = {
    "script": "This analysis script is not in the form MolForge reads without running it, so opening it runs it "
              "as Python on this computer, with your permissions.",
    "model": "Model files can run code when they are loaded (PyTorch pickles). Import only files from a source "
             "you trust.",
}


class Untrusted(Exception):
    """A file that would run code and is not on the person's trusted list."""

    def __init__(self, kind: str, path: Path, sha: str):
        self.kind, self.path, self.sha = kind, Path(path), sha
        super().__init__(f"{self.path.name}: {WARN[kind]} It is not on your trusted list (SHA-256 {sha[:16]}…); "
                         f"open it from the window to be asked, or pass --trust to run it anyway.")

    def preview(self, lines: int = 20) -> str:
        if self.kind != "script":
            return ""
        try:
            text = self.path.read_text(encoding="utf-8", errors="replace").splitlines()
        except OSError:
            return ""
        more = f"\n… ({len(text) - lines} more lines)" if len(text) > lines else ""
        return "\n".join(text[:lines]) + more


def trusted_file() -> Path:
    from .remote.profile import molforge_home
    return molforge_home() / "trusted_files.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _read() -> dict:
    try:
        return json.loads(trusted_file().read_text(encoding="utf-8")).get("files", {})
    except (OSError, ValueError):
        return {}


def _write(d: dict) -> None:
    p = trusted_file()
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps({"files": d}, indent=1, sort_keys=True), encoding="utf-8")
    os.replace(tmp, p)


def is_trusted(sha: str) -> bool:
    return sha in _read()


def add(kind: str, sha: str, path: Path | str, why: str) -> None:
    """Put a file's hash on the list. ``why``: "written by MolForge", "approved by the user", "built in"."""
    d = _read()
    d[sha] = {"kind": kind, "path": str(path), "why": why, "added": time.strftime("%Y-%m-%d %H:%M:%S")}
    _write(d)


def remove(sha: str) -> bool:
    d = _read()
    if d.pop(sha, None) is None:
        return False
    _write(d)
    return True


def entries() -> dict:
    return _read()


def require(kind: str, path: Path, sha: str | None = None, trust: bool = False) -> str:
    """Return the file's hash if it may run; ``trust=True`` adds it first (the person said yes). Otherwise raise
    :class:`Untrusted`."""
    sha = sha or sha256_file(path)
    if is_trusted(sha):
        return sha
    if trust:
        add(kind, sha, path, "approved by the user")
        return sha
    raise Untrusted(kind, path, sha)
