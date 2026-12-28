"""Whole-file writes that a crash, a full disk or a killed process cannot leave half done.

The project's own state (molecule, box, session, hand-edit record) is rewritten by autosave. Written in place, an
interruption left a truncated file and the project could not be reopened (found 2026-12-26). The text goes to a file
beside the target, which then takes its name in one step.
"""
from __future__ import annotations

import os
import threading
import time
from pathlib import Path


def write_text(path: str | Path, text: str) -> Path:
    """Write ``text`` (UTF-8, ``\\n``) to ``path``: the old file or the new one, never a part of either."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(f"{p.name}.{os.getpid()}-{threading.get_ident()}.tmp")
    try:
        with open(tmp, "w", encoding="utf-8", newline="\n") as f:
            f.write(text)
            f.flush()
            os.fsync(f.fileno())
        for wait in (0.05, 0.1, 0.2, 0.4, None):
            try:
                os.replace(tmp, p)
                break
            except PermissionError:            # Windows: a virus scanner or a sync client has the old file open
                if wait is None:
                    raise
                time.sleep(wait)
    finally:
        tmp.unlink(missing_ok=True)
    return p
