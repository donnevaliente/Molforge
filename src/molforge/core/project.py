"""Project folder, built-in git, job staging and the SQLite job database (ADR-0005, ADR-0010)."""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import os
import shutil
import socket
import sqlite3
import subprocess
import uuid
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar

LAYOUT = ("structures", "system", "forcefield", "protocol", "jobs", "analysis", "results", ".molforge")
GITIGNORE = ".molforge/cache/\njobs/*/dump.*\njobs/*/*.restart\nresults/**/dump.*\n__pycache__/\n"


def git_blob_sha1(data: bytes) -> str:
    return hashlib.sha1(b"blob %d\x00" % len(data) + data).hexdigest()


def git_tree_sha1(path: Path) -> str:
    """Hash of a directory exactly as ``git write-tree`` computes it (regular files, mode 100644)."""
    entries = []
    for p in sorted(Path(path).iterdir(), key=lambda q: q.name + ("/" if q.is_dir() else "")):
        if p.name == ".git":
            continue
        if p.is_dir():
            entries.append(b"40000 " + p.name.encode() + b"\x00" + bytes.fromhex(git_tree_sha1(p)))
        else:
            entries.append(b"100644 " + p.name.encode() + b"\x00" + bytes.fromhex(git_blob_sha1(p.read_bytes())))
    body = b"".join(entries)
    return hashlib.sha1(b"tree %d\x00" % len(body) + body).hexdigest()


SCHEMA_V = 3        # of the job database


class _Database:
    """The project's job database, closed as soon as this object is dropped; all else is the connection's. A bare
    connection is in a reference cycle (its statement cache), so it stayed open until Python's garbage collector ran,
    and Windows refused to move or delete the project folder (2026-12-26)."""

    def __init__(self, path: Path):
        object.__setattr__(self, "_con", sqlite3.connect(path))

    def __getattr__(self, name):
        return getattr(self._con, name)

    def __setattr__(self, name, value):
        setattr(self._con, name, value)

    def __del__(self):
        con = self.__dict__.get("_con")
        if con is not None:
            try:
                con.close()
            except sqlite3.ProgrammingError:        # dropped in another thread: left to the collector
                pass


@dataclass
class Project:
    # the project opened or created last in this process (the window's, or a command's): what reads a project's
    # accepted parameters without being given one (GAFF2 boron, ff/boron.py) uses it
    active: ClassVar[Project | None] = None
    root: Path

    @classmethod
    def create(cls, root: str | Path, name: str | None = None, git: bool = True) -> Project:
        r = Path(os.path.abspath(root))       # absolute: jobs and workers run with other working directories
        for d in LAYOUT:
            (r / d).mkdir(parents=True, exist_ok=True)
        toml = r / "molforge.toml"
        if not toml.exists():
            toml.write_text(f'[project]\nname = "{name or r.name}"\ncreated = "{_now()}"\nunits = "real"\n',
                            encoding="utf-8")
        p = cls(r)
        if git and not (r / ".git").exists() and shutil.which("git"):
            (r / ".gitignore").write_text(GITIGNORE, encoding="utf-8")
            p.git("init", "-q")
            p.git("config", "core.autocrlf", "false")  # job snapshots must stay byte-exact (input hash)
        p._db()
        Project.active = p
        return p

    @classmethod
    def open(cls, root: str | Path) -> Project:
        """Open an existing project (requires ``molforge.toml``; never initialises a folder).

        Jobs left ``running`` by a MolForge process that no longer exists are marked ``interrupted``.
        """
        r = Path(os.path.abspath(root))
        if not (r / "molforge.toml").is_file():
            raise FileNotFoundError(f"{r} is not a MolForge project (no molforge.toml)")
        for d in LAYOUT:
            (r / d).mkdir(parents=True, exist_ok=True)
        p = cls(r)
        p.recover_interrupted()
        Project.active = p
        return p

    def recover_interrupted(self) -> list[str]:
        """Mark LOCAL jobs whose owning MolForge process is gone as ``interrupted``.

        Cluster jobs are never touched here: they keep running when the GUI closes, so their
        status comes from the scheduler (``pending_cluster_jobs`` + ``remote.jobs.refresh``)."""
        con = self._db()
        out = []
        for jid, pid, host in con.execute("SELECT id, owner_pid, owner_host FROM jobs WHERE status IN ('running', 'staged') "
                                          "AND (backend = 'local' OR backend IS NULL)"):
            if host == _host() and pid and _pid_alive(int(pid)):
                continue
            out.append(jid)
        for jid in out:
            con.execute("UPDATE jobs SET status='interrupted' WHERE id=?", (jid,))
            con.execute("INSERT INTO job_events VALUES (?,?,?,?)",
                        (jid, _now(), "interrupted", "the MolForge session that ran this job ended before it finished"))
        con.commit()
        return out

    ACTIVE_REMOTE = ("staged", "submitted", "pending", "running", "unknown")

    def pending_cluster_jobs(self) -> list[dict]:
        """Cluster jobs whose last known status is not final: ask their scheduler on reopen."""
        con = self._db()
        con.row_factory = sqlite3.Row
        q = (f"SELECT * FROM jobs WHERE backend != 'local' AND backend IS NOT NULL AND status IN "
             f"({','.join('?' * len(self.ACTIVE_REMOTE))}) ORDER BY created")
        rows = [dict(r) for r in con.execute(q, self.ACTIVE_REMOTE)]
        # jobs exported as bundles are run by the user: MolForge never contacts a scheduler for them unasked
        return [r for r in rows if not (r.get("provenance") and json.loads(r["provenance"]).get("bundle"))]

    def job_dir(self, row: dict) -> Path:
        """A job's folder; stored relative to the project root (absolute in schema v1 databases)."""
        d = Path(row.get("job_dir") or "")
        if not d.is_absolute():
            d = self.root / d
        return d if d.exists() else self.path("jobs", row["id"])

    @property
    def name(self) -> str:
        return self.root.name

    def path(self, *parts) -> Path:
        return self.root.joinpath(*parts)

    # ---- git
    def git(self, *args) -> subprocess.CompletedProcess:
        return subprocess.run(["git", *args], cwd=self.root, capture_output=True, encoding="utf-8", errors="replace")

    def branch(self) -> str:
        """The branch the project is on, from .git/HEAD: no git started, the window asks for it on every change."""
        try:
            head = (self.root / ".git" / "HEAD").read_text(encoding="utf-8", errors="replace").strip()
        except OSError:
            return ""
        return head.removeprefix("ref: refs/heads/") if head.startswith("ref: ") else "HEAD"

    def commit(self, message: str) -> str | None:
        if not (self.root / ".git").exists():
            return None
        self.git("add", "-A")
        ident = []
        if not self.git("config", "user.name").stdout.strip():  # fall back only when the user has none
            ident = ["-c", "user.name=MolForge", "-c", "user.email=molforge@localhost"]
        r = self.git(*ident, "commit", "-q", "-m", message)
        if r.returncode != 0 and "nothing to commit" not in (r.stdout + r.stderr):
            return None
        return self.git("rev-parse", "HEAD").stdout.strip() or None

    # ---- jobs
    def _db(self) -> _Database:
        db = Path(self.path(".molforge", "jobs.sqlite"))
        db.parent.mkdir(parents=True, exist_ok=True)      # a project copied without its .molforge folder
        con = _Database(db)
        try:                                   # already this version: a read then takes no write lock (2026-12-26)
            if con.execute("SELECT v FROM schema_version").fetchone() == (SCHEMA_V,):
                return con
        except sqlite3.OperationalError:
            pass
        con.execute("PRAGMA journal_mode=WAL")
        con.executescript("""
            CREATE TABLE IF NOT EXISTS schema_version (v INTEGER);
            CREATE TABLE IF NOT EXISTS jobs (
              id TEXT PRIMARY KEY, project TEXT, name TEXT, backend TEXT, host TEXT, profile TEXT,
              scheduler_id TEXT, status TEXT, created TEXT, started TEXT, finished TEXT,
              remote_dir TEXT, job_dir TEXT, results_dir TEXT, command TEXT, lammps_version TEXT,
              capabilities TEXT, input_hash TEXT, git_commit TEXT, notes TEXT, summary TEXT);
            CREATE TABLE IF NOT EXISTS job_events (job_id TEXT, time TEXT, status TEXT, detail TEXT);
            CREATE TABLE IF NOT EXISTS job_groups (
              id TEXT PRIMARY KEY, name TEXT, property TEXT, n INTEGER, seeds TEXT, created TEXT, summary TEXT);
        """)
        if con.execute("SELECT COUNT(*) FROM schema_version").fetchone()[0] == 0:
            con.execute("INSERT INTO schema_version VALUES (1)")
        cols = {r[1] for r in con.execute("PRAGMA table_info(jobs)")}
        for col, typ in (("provenance", "TEXT"), ("owner_pid", "INTEGER"), ("owner_host", "TEXT"),   # schema v2
                         ("group_id", "TEXT"), ("replica", "INTEGER"), ("seed", "INTEGER")):        # schema v3
            if col not in cols:
                con.execute(f"ALTER TABLE jobs ADD COLUMN {col} {typ}")
        con.execute("UPDATE schema_version SET v = ? WHERE v < ?", (SCHEMA_V, SCHEMA_V))
        con.commit()
        return con

    def stage_job(self, name: str, files: dict[str, Path], backend: str = "local", group_id: str | None = None,
                  replica: int | None = None, seed: int | None = None) -> Job:
        """Copy input files into ``jobs/<id>/`` (the immutable snapshot), hash it git-style, record it."""
        jid = _dt.datetime.now().strftime("%Y%m%d-%H%M%S-") + uuid.uuid4().hex[:6]
        jdir = self.path("jobs", jid)
        jdir.mkdir(parents=True)
        for dst, src in files.items():
            shutil.copy2(src, jdir / dst)
            side = Path(src).with_name(Path(src).name + ".units")      # a data file's precursor units
            if side.exists() and f"{dst}.units" not in files:
                shutil.copy2(side, jdir / f"{dst}.units")
        if "citations.bib" not in files:              # what to cite for this job (core.citations); part of the inputs
            from . import citations
            citations.write_job(self, jdir, f"the MolForge job {jid} ({name})")
        ih = git_tree_sha1(jdir)
        commit = self.commit(f"Stage job {jid} ({name}) input {ih[:12]}")
        con = self._db()
        con.execute("INSERT INTO jobs (id, project, name, backend, status, created, job_dir, input_hash, git_commit, "
                    "owner_pid, owner_host, group_id, replica, seed) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                    (jid, self.name, name, backend, "staged", _now(), jdir.relative_to(self.root).as_posix(), ih, commit,
                     os.getpid(), _host(), group_id, replica, seed))
        con.execute("INSERT INTO job_events VALUES (?,?,?,?)", (jid, _now(), "staged", ""))
        con.commit()
        return Job(self, jid, jdir, ih)

    def jobs(self) -> list[dict]:
        con = self._db()
        con.row_factory = sqlite3.Row
        return [dict(r) for r in con.execute("SELECT * FROM jobs ORDER BY created DESC")]

    # ---- replica groups (schema v3): one property measurement = n replica jobs
    def create_group(self, name: str, prop: str, seeds: list[int]) -> str:
        gid = "G" + _dt.datetime.now().strftime("%Y%m%d-%H%M%S-") + uuid.uuid4().hex[:4]
        con = self._db()
        con.execute("INSERT INTO job_groups VALUES (?,?,?,?,?,?,?)",
                    (gid, name, prop, len(seeds), json.dumps(seeds), _now(), None))
        con.commit()
        return gid

    def group(self, gid: str) -> dict | None:
        con = self._db()
        con.row_factory = sqlite3.Row
        r = con.execute("SELECT * FROM job_groups WHERE id=?", (gid,)).fetchone()
        if r is None:
            return None
        d = dict(r)
        d["seeds"] = json.loads(d["seeds"] or "[]")
        d["summary"] = json.loads(d["summary"]) if d["summary"] else None
        d["jobs"] = sorted((j for j in self.jobs() if j.get("group_id") == gid), key=lambda j: j["replica"] or 0)
        return d

    def groups(self) -> list[dict]:
        """Every replica group, newest first (without its jobs; ``group`` has them)."""
        con = self._db()
        con.row_factory = sqlite3.Row
        out = []
        for r in con.execute("SELECT * FROM job_groups ORDER BY created DESC"):
            d = dict(r)
            d["seeds"] = json.loads(d["seeds"] or "[]")
            d["summary"] = json.loads(d["summary"]) if d["summary"] else None
            out.append(d)
        return out

    def set_group_summary(self, gid: str, summary: dict) -> None:
        con = self._db()
        con.execute("UPDATE job_groups SET summary=? WHERE id=?", (json.dumps(summary), gid))
        con.commit()


@dataclass
class Job:
    project: Project
    id: str
    dir: Path
    input_hash: str

    def update(self, status: str, detail: str = "", **fields) -> None:
        con = self.project._db()
        sets = ", ".join(f"{k}=?" for k in ["status", *fields])
        con.execute(f"UPDATE jobs SET {sets} WHERE id=?", (status, *[_js(v) for v in fields.values()], self.id))
        con.execute("INSERT INTO job_events VALUES (?,?,?,?)", (self.id, _now(), status, detail))
        con.commit()


def _js(v):
    return json.dumps(v) if isinstance(v, (dict, list)) else v


def _now() -> str:
    return _dt.datetime.now().isoformat(timespec="seconds")


def _host() -> str:
    return socket.gethostname()


def _pid_alive(pid: int) -> bool:
    """True if a process with ``pid`` exists (never sends a signal; os.kill(pid, 0) is unsafe on Windows)."""
    if os.name == "nt":
        import ctypes
        from ctypes import wintypes
        k32 = ctypes.WinDLL("kernel32", use_last_error=True)
        k32.OpenProcess.restype = wintypes.HANDLE
        h = k32.OpenProcess(0x1000, False, pid)        # PROCESS_QUERY_LIMITED_INFORMATION
        if not h:
            return False
        code = wintypes.DWORD()
        ok = k32.GetExitCodeProcess(h, ctypes.byref(code))
        k32.CloseHandle(h)
        return bool(ok) and code.value == 259          # STILL_ACTIVE
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True
