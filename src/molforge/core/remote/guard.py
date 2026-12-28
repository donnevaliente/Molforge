"""Never the same runs twice on the cluster (user, 2026-12-22: "when you send a job that has already been processed or
has already been submitted to the cluster, it does not process it twice so that you don't waste SUs").

Three guards beside the ones each submit path already has (a bundle whose cluster folder records job numbers is
recorded, not submitted again; ``submit.sh`` refuses once its job numbers are written; a fetched bundle is refused):

* **A lock on the cluster.** Every ``submit.sh`` takes ``.molforge_submit.lock`` (``mkdir`` is atomic) before it
  submits and drops it when it ends, so two submissions of one bundle at the same moment (a double click, the window
  and a terminal) cannot both pass the check before either has written its job number.
* **Partial submissions are finished, not refused.** A multi-job ``submit.sh`` skips the jobs already listed in its
  record and submits only the rest; no job is sent twice and none is left behind.
* **The same runs in another bundle.** Exporting the same runs again makes a new bundle with a new folder. Each
  bundle's run inputs get a fingerprint (every file but the scheduler scripts, README, submit.sh and MolForge's own
  records, with the bundle's id taken out); a bundle whose fingerprint matches one already submitted from this folder
  is refused (``DuplicateRunsError``) unless the person says to send it again (``again=True``: the window asks, the
  command line takes ``--again``).
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
from pathlib import Path

from ..io import atomic

LOCK = ".molforge_submit.lock"
REGISTRY = ".molforge_submitted.json"          # in the bundles/ folder: what was submitted from here
SKIP_NAMES = {"README.txt", "submit.sh", "plan.json", "commands.txt"}
SKIP_SUFFIXES = (".slurm", ".pbs", ".sge", ".lsf", ".zip", ".log")

# the shell lines every submit.sh runs (in its own folder) before it submits anything
LOCK_SH = (f'if ! mkdir {LOCK} 2>/dev/null; then\n'
           f'    echo "Another submission of this bundle is running ({LOCK} exists): nothing was submitted. If none '
           f'is running, remove that folder (rmdir {LOCK}) and run submit.sh again."\n'
           '    exit 1\n'
           'fi\n'
           f"trap 'rmdir {LOCK} 2>/dev/null' EXIT\n")


class DuplicateRunsError(RuntimeError):
    """A bundle whose runs another bundle from this folder has already sent to the cluster."""

    def __init__(self, bid: str, matches: list[dict]):
        self.bid, self.matches = bid, matches
        said = "; ".join(f"{m['bundle']} (submitted {m.get('submitted', 'earlier')}"
                         + (f", job {', '.join(map(str, m['ids']))}" if m.get("ids") else "")
                         + (f"; fetched: {m['outcome']}" if m.get("outcome") else "") + ")" for m in matches)
        ended = [m for m in matches if m.get("outcome") and not m["outcome"].startswith("completed")]
        hint = (" The earlier run did not complete, so sending it again is likely what you want." if ended
                and len(ended) == len(matches) else "")
        super().__init__(f"bundle {bid} has the same runs as {said}: not submitted, so no SUs are spent twice."
                         f"{hint} Submit it again only if that is what you want (the window asks; molforge "
                         "submit-bundle --again)")


def fingerprint(folder: Path, bid: str) -> str:
    """The bundle's run inputs as one sha256: relative path and content of every file except scheduler scripts,
    README, submit.sh, archives, logs and MolForge's records (``.molforge_*``), with the bundle's id removed (its
    name appears in paths and comments)."""
    h = hashlib.sha256()
    folder = Path(folder)
    for f in sorted(p for p in folder.rglob("*") if p.is_file()):
        rel = f.relative_to(folder).as_posix()
        if (f.name in SKIP_NAMES or f.name.startswith(".molforge") or f.suffix in SKIP_SUFFIXES
                or any(part.startswith(".molforge") for part in f.relative_to(folder).parts)):
            continue
        h.update(rel.replace(bid, "").encode())
        h.update(b"\0")
        h.update(f.read_bytes().replace(bid.encode(), b""))
        h.update(b"\0")
    return h.hexdigest()


def _registry(bundles_dir: Path) -> dict:
    f = Path(bundles_dir) / REGISTRY
    try:
        return json.loads(f.read_text(encoding="utf-8")) if f.is_file() else {}
    except ValueError:                         # a damaged record never blocks a submission; it is rewritten
        return {}


def outcome(results: Path) -> str | None:
    """How a fetched job ended, from its results folder: its status file, else the scheduler's own line in its output
    (a cancel or a time limit before the job script could write a status). None when nothing was fetched."""
    results = Path(results)
    if not results.is_dir():
        return None
    st = results / ".molforge_status"
    text = st.read_text(encoding="utf-8", errors="replace").strip() if st.is_file() else ""
    for f in sorted(results.glob("slurm-*.out")) + sorted(results.glob("*.o[0-9]*")):
        tail = f.read_text(encoding="utf-8", errors="replace")[-4000:]
        if "CANCELLED" in tail and "DUE TO TIME LIMIT" in tail:
            return "stopped at the time limit"
        if "CANCELLED" in tail:
            return "cancelled" + (" before it ran" if not text or text == "running" else "")
    if text == "running":
        return "still running when last fetched"
    return text or None


def duplicates(bundles_dir: Path, bid: str, fp: str) -> list[dict]:
    """The other bundles from this folder with the same fingerprint that were submitted, with how each ended when its
    results were fetched (``outcome``)."""
    res = Path(bundles_dir).parent / "results"
    out = []
    for k, v in _registry(bundles_dir).items():
        if k != bid and v.get("fingerprint") == fp:
            out.append({"bundle": k, **v, "outcome": outcome(res / k)})
    return out


def check(bundles_dir: Path, bid: str, again: bool = False) -> str:
    """The bundle's fingerprint; ``DuplicateRunsError`` when another submitted bundle has the same runs and the
    person has not said to send them again."""
    fp = fingerprint(Path(bundles_dir) / bid, bid)
    dups = duplicates(bundles_dir, bid, fp)
    if dups and not again:
        raise DuplicateRunsError(bid, dups)
    return fp


def record(bundles_dir: Path, bid: str, fp: str | None = None, ids=None, again: bool = False) -> None:
    """Note a submitted bundle (its fingerprint, when, its job numbers) for later checks."""
    bundles_dir = Path(bundles_dir)
    reg = _registry(bundles_dir)
    if fp is None:
        fp = fingerprint(bundles_dir / bid, bid)
    row = reg.get(bid, {})
    row.update(fingerprint=fp, ids=sorted({str(i) for i in (ids or [])}) or row.get("ids", []))
    row.setdefault("submitted", _dt.datetime.now().isoformat(timespec="seconds"))
    if again:
        row["sent_again"] = True
    reg[bid] = row
    atomic.write_text(bundles_dir / REGISTRY, json.dumps(reg, indent=1))
