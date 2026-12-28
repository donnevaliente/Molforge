"""File-system helpers that survive Windows' file locks.

On Windows a folder cannot be removed while something holds it open: OneDrive syncing it, an Explorer window, an
antivirus scan, or a process that still has it as its working folder. ``shutil.rmtree`` then raises PermissionError
after it has emptied the folder (2026-11-30 report: Validate failed on a project in a OneDrive folder, "Access is
denied" on .molforge/cache/validate)."""
from __future__ import annotations

import os
import shutil
import stat
import time
from pathlib import Path


def _writable_retry(func, path, _exc) -> None:
    """``rmtree``'s error handler: clear a read-only flag and try once more (raises if that fails too)."""
    try:
        os.chmod(path, stat.S_IWRITE)
    except OSError:
        pass
    func(path)


def remove_tree(path: str | Path, tries: int = 3, wait_s: float = 0.2) -> bool:
    """Remove a folder, retrying briefly for transient locks. Returns False when it (or part of it) is still there."""
    p = Path(path)
    for k in range(tries):
        if not p.exists():
            return True
        try:
            shutil.rmtree(p, onexc=_writable_retry)
            return True
        except OSError:
            if k + 1 < tries:
                time.sleep(wait_s)
    return not p.exists()


def fresh_dir(path: str | Path) -> Path:
    """An empty folder at ``path``, or, when a lock keeps something in it, an empty numbered sibling (``path-2``, …).
    Returns the folder to use. A folder that only refuses its own removal is emptied and reused."""
    p = Path(path)
    if remove_tree(p):
        p.mkdir(parents=True, exist_ok=True)
        return p
    if p.is_dir() and not any(p.iterdir()):         # emptied; only the folder itself is held
        return p
    for k in range(2, 100):
        alt = p.with_name(f"{p.name}-{k}")
        if remove_tree(alt):
            alt.mkdir(parents=True, exist_ok=True)
            return alt
        if alt.is_dir() and not any(alt.iterdir()):
            return alt
    raise PermissionError(f"{p} and its numbered siblings are held by another program (OneDrive, Explorer, an "
                          "antivirus scan); close it, or move the project out of a synced folder")
