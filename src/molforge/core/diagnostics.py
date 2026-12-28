"""Logs, crash records and problem reports (Phase 5.6, the beta).

The installed window has no console, so anything that goes wrong must land in a file the user can send:

- ``~/.molforge/logs/molforge.log``: Python logging, rotated (1 MB × 3), one header line per session;
- ``~/.molforge/logs/crash.log``: what faulthandler writes when the process dies in native code (a segfault in Qt, VTK
  or a driver), which no Python handler can catch;
- uncaught exceptions (main thread and other threads) go to the log with their traceback; the window adds a dialog.

:func:`report` packs a problem report: what MolForge, the OS and the tools are, the plugins, the logs and the user's
note. It never includes cluster profiles, SSH files, allocations or keyring entries, and the home folder and user name
are replaced by ``~`` and ``<user>`` in every text it writes. :func:`report_entries` is the same content for a preview.
"""
from __future__ import annotations

import faulthandler
import getpass
import logging
import logging.handlers
import os
import platform
import sys
import threading
import time
import traceback
import zipfile
from collections.abc import Callable
from pathlib import Path

log = logging.getLogger("molforge")

LOG_NAME = "molforge.log"
CRASH_NAME = "crash.log"
MAX_LOG_BYTES = 1_000_000
TAIL_BYTES = 2_000_000          # at most this much of each log goes into a report

_state: dict = {"crash_file": None, "handler": None, "on_error": None, "previous": None}


def molforge_home() -> Path:
    from .home import molforge_home as _h
    return _h()


def log_dir() -> Path:
    return molforge_home() / "logs"


def _header(app: str) -> str:
    from molforge import __version__
    frozen = getattr(sys, "frozen", False)
    return (f"MolForge {__version__} ({app}{', installed' if frozen else ''}) on {platform.platform()}, "
            f"Python {platform.python_version()}, pid {os.getpid()}")


def setup(app: str = "gui", on_error: Callable[[str, str], None] | None = None) -> Path:
    """Start the log file, the crash file and the uncaught-exception hooks for this process; returns the log folder.

    ``on_error(summary, details)`` is called (from the thread that failed) after an uncaught exception is logged: the
    window uses it to show a dialog. Calling ``setup`` again only replaces ``on_error``."""
    d = log_dir()
    _state["on_error"] = on_error
    if _state["handler"] is not None:
        return d
    try:
        d.mkdir(parents=True, exist_ok=True)
        h = logging.handlers.RotatingFileHandler(d / LOG_NAME, maxBytes=MAX_LOG_BYTES, backupCount=3,
                                                 encoding="utf-8", delay=True)
    except OSError:                       # a read-only or full home folder: MolForge runs without a log
        return d
    h.setFormatter(logging.Formatter("%(asctime)s %(levelname)-7s %(name)s: %(message)s"))
    log.addHandler(h)
    log.setLevel(logging.INFO)
    _state["handler"] = h
    log.info("---- %s", _header(app))
    _state["previous"] = (sys.excepthook, threading.excepthook, faulthandler.is_enabled())
    try:
        f = open(d / CRASH_NAME, "a", encoding="utf-8")       # kept open: faulthandler writes to it while dying
        f.write(f"\n---- {time.strftime('%Y-%m-%d %H:%M:%S')} {_header(app)}\n")
        f.flush()
        faulthandler.enable(file=f, all_threads=True)
        _state["crash_file"] = f
    except (OSError, RuntimeError, ValueError):
        pass
    sys.excepthook = _excepthook
    threading.excepthook = _thread_excepthook
    return d


def shutdown() -> None:
    """Undo :func:`setup`: the hooks it replaced come back and its files are closed (tests; the window's exit)."""
    h, prev, f = _state["handler"], _state["previous"], _state["crash_file"]
    if prev is not None:
        sys.excepthook, threading.excepthook = prev[0], prev[1]
    if f is not None:
        try:
            faulthandler.disable()
            if prev and prev[2] and sys.__stderr__ is not None:
                faulthandler.enable(file=sys.__stderr__, all_threads=True)
        except (RuntimeError, ValueError, OSError):
            pass
        f.close()
    if h is not None:
        log.removeHandler(h)
        h.close()
    _state.update(crash_file=None, handler=None, on_error=None, previous=None)


def _report_error(exc_type, exc, tb, where: str) -> None:
    details = "".join(traceback.format_exception(exc_type, exc, tb))
    log.error("uncaught exception in %s\n%s", where, details.rstrip())
    cb = _state["on_error"]
    if cb is not None:
        try:
            cb(f"{exc_type.__name__}: {exc}", details)
        except Exception:                 # the dialog itself failed: the log has it
            log.exception("the error dialog failed")


def _excepthook(exc_type, exc, tb):
    if issubclass(exc_type, KeyboardInterrupt):
        sys.__excepthook__(exc_type, exc, tb)
        return
    _report_error(exc_type, exc, tb, "the main thread")
    if sys.__stderr__ is not None:        # a terminal still gets the traceback too
        try:
            sys.__excepthook__(exc_type, exc, tb)
        except Exception:
            pass


def _thread_excepthook(args):
    if args.exc_type is SystemExit:
        return
    _report_error(args.exc_type, args.exc_value, args.exc_traceback,
                  f"thread {args.thread.name if args.thread else '?'}")


# --------------------------------------------------------------------------- problem reports
def scrub(text: str) -> str:
    """The home folder becomes ``~`` and the user name ``<user>`` (both spellings of Windows paths)."""
    home = str(Path.home())
    for h in {home, home.replace("\\", "/"), os.path.expanduser("~")}:
        if h and len(h) > 3:
            text = text.replace(h, "~")
    try:
        user = getpass.getuser()
    except Exception:
        user = ""
    if user and len(user) > 2:
        import re
        text = re.sub(rf"(?i)(?<![A-Za-z0-9]){re.escape(user)}(?![A-Za-z0-9])", "<user>", text)
    return text


def _tail(path: Path, limit: int = TAIL_BYTES) -> str:
    try:
        size = path.stat().st_size
        with open(path, "rb") as f:
            if size > limit:
                f.seek(size - limit)
            data = f.read()
    except OSError:
        return ""
    text = data.decode("utf-8", errors="replace")
    return (f"[… the first {size - limit} bytes left out]\n" + text) if size > limit else text


def _about() -> str:
    from molforge import __version__
    lines = [f"MolForge {__version__}", f"installed build: {bool(getattr(sys, 'frozen', False))}",
             f"OS: {platform.platform()} ({platform.machine()})", f"Python: {sys.version.split()[0]}",
             f"time of report: {time.strftime('%Y-%m-%d %H:%M:%S %z')}"]
    # core never imports Qt (the import contract): Qt's version only when the window has loaded it already
    qtcore = sys.modules.get("PySide6.QtCore")
    if qtcore is not None:
        lines.append(f"PySide6 {getattr(sys.modules.get('PySide6'), '__version__', '?')}, Qt {qtcore.qVersion()}")
    import importlib.util
    from importlib import metadata
    for dist, module in (("PySide6", "PySide6"), ("numpy", "numpy"), ("rdkit", "rdkit"), ("vtk", "vtkmodules"), ("freud-analysis", "freud"),
                         ("qtconsole", "qtconsole"), ("torch", "torch"), ("mace-torch", "mace")):
        try:                              # the installed version, without importing the package (torch takes seconds)
            lines.append(f"{dist} {metadata.version(dist)}")
            continue
        except metadata.PackageNotFoundError:
            pass
        # the installed MolForge does not carry every package's metadata (VTK's, 2026-11-28): look for the module
        loaded = sys.modules.get(module)
        if loaded is not None and getattr(loaded, "__version__", None):
            lines.append(f"{dist} {loaded.__version__}")
        elif importlib.util.find_spec(module) is not None:
            lines.append(f"{dist}: present (version not recorded)")
        else:
            lines.append(f"{dist}: not installed")
    lines.append(f"offline mode: {os.environ.get('MOLFORGE_OFFLINE', '') not in ('', '0')}")
    return "\n".join(lines) + "\n"


def _tools() -> str:
    try:
        from . import toolsetup
        rows = toolsetup.status_table()
    except Exception as e:
        return f"could not read the tools: {e}\n"
    return "".join(f"{'ok' if r['ok'] else 'missing':8s}{r['title']:30s}{r['how']:9s}{r['path'] or '-'}\n"
                   for r in rows)


def _plugins() -> str:
    try:
        from . import plugins as pl
        found = pl.load()
    except Exception as e:
        return f"could not list the plugins: {e}\n"
    if not found:
        return "no plugins installed\n"
    return "".join(f"{s.name} [{s.status}] {s.kind} {s.version or ''} {s.path}"
                   + (f"\n  problem: {s.error}" if s.error else "") + "\n" for s in found)


def report_entries(note: str = "", extra: dict[str, str] | None = None) -> dict[str, str]:
    """What a report holds, file name → text, already scrubbed. ``extra``: more texts (the window adds the error it
    is reporting)."""
    out = {"note.txt": (note.strip() or "(no note)") + "\n", "about.txt": _about(), "tools.txt": _tools(),
           "plugins.txt": _plugins()}
    d = log_dir()
    for p in sorted(d.glob(f"{LOG_NAME}*")) + [d / CRASH_NAME]:
        if p.is_file():
            out[f"logs/{p.name}"] = _tail(p)
    for k, v in (extra or {}).items():
        out[k] = v
    return {k: scrub(v) for k, v in out.items()}


def default_report_path() -> Path:
    base = Path.home() / "Desktop"
    if not base.is_dir():
        base = Path.home()
    return base / f"molforge-report-{time.strftime('%Y%m%d-%H%M%S')}.zip"


def report(out: Path | None = None, note: str = "", extra: dict[str, str] | None = None) -> Path:
    """Write the problem report as a zip; returns its path. Nothing outside :func:`report_entries` goes in."""
    out = Path(out) if out else default_report_path()
    if out.suffix.lower() != ".zip":
        out = out.with_suffix(".zip")
    out.parent.mkdir(parents=True, exist_ok=True)
    entries = report_entries(note, extra)
    with zipfile.ZipFile(out, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for name, text in entries.items():
            z.writestr(f"molforge-report/{name}", text)
    log.info("problem report written: %s", out.name)
    return out
