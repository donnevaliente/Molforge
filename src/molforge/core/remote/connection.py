"""SSH sessions: one authenticated, multiplexed connection per cluster (ADR-0009).

* **One asyncio loop** runs in a daemon thread (``LoopThread``); blocking wrappers call into it.
* **Host keys** (trust on first use): before connecting to each hop, MolForge fetches the server
  key, and if it is unknown asks the ``Prompter`` to confirm its SHA-256 fingerprint; accepted keys
  go to MolForge's own ``known_hosts`` (``~/.molforge/known_hosts``). A key that **differs** from
  the stored one is refused (``HostKeyChanged``); it is never auto-accepted.
* **Authentication:** public key (profile key, passphrase from the keyring or asked), the SSH agent
  (only if the profile says so), password, and **keyboard-interactive**, whose prompts (e.g. Duo
  "Passcode or option (1-3)") are relayed verbatim to the ``Prompter``. Secrets are never logged.
* **Multiplexing:** one connection (through any jump hosts) carries every command, one SFTP client
  and the log tails; commands are serialised (sshd's MaxSessions is small). Keep-alives every 30 s;
  after a real disconnect the next call reconnects and prompts again.
* Remote paths are POSIX (``PurePosixPath``); commands run in a login shell (``bash -lc``) so
  ``module`` (a shell function) works.
* **Embedded terminal:** ``open_shell`` starts an interactive PTY channel on the same
  authenticated connection (no second sign-in or Duo prompt), in bytes mode, with resize
  forwarded. ``listdir``/``download`` serve the per-job file list (one ``readdir`` with
  attributes; chunked, cancellable downloads that never leave a partial file).
"""
from __future__ import annotations

import asyncio
import concurrent.futures
import os
import shlex
import socket
import stat
import threading
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from typing import Protocol

import asyncssh

from . import secrets
from .profile import ClusterProfile, Hop, known_hosts_file, lookup_problem


# --------------------------------------------------------------------------- prompter
class Prompter(Protocol):
    def confirm_host_key(self, host: str, port: int, key_type: str, fingerprint: str) -> bool: ...
    def ask_password(self, user: str, host: str, prompt: str) -> str | None: ...
    def ask_kbdint(self, host: str, name: str, instructions: str, prompts: list[tuple[str, bool]]) -> list[str] | None: ...
    def ask_passphrase(self, key_path: str) -> str | None: ...


class AuthCancelled(Exception):
    pass


class HostKeyChanged(Exception):
    pass


class HostKeyRejected(Exception):
    pass


class HostNotFound(ConnectionError):
    pass


class OfflineMode(ConnectionError):
    """``MOLFORGE_OFFLINE=1``: connections to anything but this computer are refused."""


LOOPBACK = ("127.0.0.1", "::1", "localhost")


def check_offline(hosts) -> None:
    """Refuse non-loopback connections when ``MOLFORGE_OFFLINE`` is set. Automated runs (tests, scripts,
    AI agents) set it so that no code path can reach a real cluster; the job-bundle workflow needs none."""
    if os.environ.get("MOLFORGE_OFFLINE", "").strip() not in ("", "0"):
        bad = [h for h in hosts if h not in LOOPBACK]
        if bad:
            raise OfflineMode(f"MOLFORGE_OFFLINE is set: not connecting to {', '.join(bad)}. Export a job bundle "
                              "and run it yourself, or unset MOLFORGE_OFFLINE")


# --------------------------------------------------------------------------- loop thread
class LoopThread:
    _inst: LoopThread | None = None
    _lock = threading.Lock()

    def __init__(self):
        self.loop = asyncio.new_event_loop()
        self.thread = threading.Thread(target=self.loop.run_forever, name="molforge-ssh", daemon=True)
        self.thread.start()

    @classmethod
    def get(cls) -> LoopThread:
        with cls._lock:
            if cls._inst is None:
                cls._inst = LoopThread()
            return cls._inst

    def submit(self, coro) -> concurrent.futures.Future:
        return asyncio.run_coroutine_threadsafe(coro, self.loop)

    def run(self, coro, timeout: float | None = None):
        return self.submit(coro).result(timeout)


# --------------------------------------------------------------------------- known hosts
def _host_pattern(host: str, port: int) -> str:
    return host if port == 22 else f"[{host}]:{port}"


def _known_keys(path: Path, host: str, port: int) -> list[str]:
    if not path.exists():
        return []
    pat = _host_pattern(host, port)
    out = []
    for ln in path.read_text(encoding="utf-8").splitlines():
        parts = ln.split()
        if len(parts) >= 3 and pat in parts[0].split(","):
            out.append(f"{parts[1]} {parts[2]}")
    return out


def _add_known(path: Path, host: str, port: int, key: asyncssh.SSHKey) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    line = f"{_host_pattern(host, port)} {key.export_public_key('openssh').decode().strip()}\n"
    with path.open("a", encoding="utf-8", newline="\n") as f:
        f.write(line)


# --------------------------------------------------------------------------- client callbacks
class _Client(asyncssh.SSHClient):
    def __init__(self, session: RemoteSession, hop: Hop):
        self.s, self.hop = session, hop
        self._pw_tries = 0

    def password_auth_requested(self):
        return self._ask_password()

    async def _ask_password(self):
        self._pw_tries += 1
        if self._pw_tries > 3:
            return None
        if self._pw_tries == 1 and self.hop is self.s.target:
            stored = secrets.get(self.s.profile.alias, "password")
            if stored:
                return stored
        pw = await self.s._ask(self.s.prompter.ask_password, self.hop.user, self.hop.host, f"Password for {self.hop.user}@{self.hop.host}")
        if pw is None:
            raise AuthCancelled("password entry cancelled")
        return pw

    def kbdint_auth_requested(self):
        return ""        # let the server choose the submethods (Duo, OTP, password...)

    MAX_KBDINT = 3

    async def kbdint_challenge_received(self, name, instructions, lang, prompts):
        if not prompts:
            return []
        self._kbd_tries = getattr(self, "_kbd_tries", 0) + 1
        if self._kbd_tries > self.MAX_KBDINT:     # a wrong answer re-issues the challenge: stop after 3
            raise AuthCancelled(f"authentication to {self.hop.host} failed {self.MAX_KBDINT} times")
        ans = await self.s._ask(self.s.prompter.ask_kbdint, self.hop.host, name, instructions, list(prompts))
        if ans is None:
            raise AuthCancelled("authentication prompt cancelled")
        return ans


# --------------------------------------------------------------------------- results
@dataclass
class CmdResult:
    command: str
    stdout: str
    stderr: str
    exit_status: int

    @property
    def ok(self) -> bool:
        return self.exit_status == 0


def login_shell(cmd: str) -> str:
    return "bash -lc " + shlex.quote(cmd)


# --------------------------------------------------------------------------- files and shells
class DownloadCancelled(Exception):
    pass


@dataclass(frozen=True)
class RemoteEntry:
    name: str
    path: str            # POSIX
    size: int
    mtime: float         # seconds since the epoch
    is_dir: bool
    is_link: bool


MAX_SHELLS = 4


def _safe(cb, arg) -> None:
    """Call a terminal callback on the loop thread. Its receiver (a closed tab) may already be gone;
    that must never break the pump or raise on the SSH loop thread."""
    if cb is None:
        return
    try:
        cb(arg)
    except RuntimeError:
        pass


class Shell:
    """An interactive PTY channel. ``write``/``resize``/``close`` are safe from any thread; the
    callbacks run on the SSH loop thread (a GUI must hand them to its own thread, e.g. by a signal)."""

    def __init__(self, session: RemoteSession, process, on_data, on_exit):
        self.session, self.process = session, process
        self.on_data, self.on_exit = on_data, on_exit
        self.exit_status: int | None = None
        self._task: asyncio.Task | None = None

    @property
    def alive(self) -> bool:
        return self.exit_status is None and not self.process.is_closing()

    def start(self) -> None:          # loop thread
        self._task = asyncio.ensure_future(self._pump())

    async def _pump(self) -> None:
        try:
            while True:
                b = await self.process.stdout.read(65536)
                if not b:
                    break
                _safe(self.on_data, b)
        except (asyncssh.Error, OSError, asyncio.CancelledError):
            pass
        finally:
            st = self.process.exit_status
            self.exit_status = st if st is not None else -1
            _safe(self.on_exit, self.exit_status)

    def _call(self, fn, *a) -> None:
        self.session.loop.loop.call_soon_threadsafe(fn, *a)

    def write(self, data: bytes) -> None:
        if self.alive:
            self._call(self.process.stdin.write, bytes(data))

    def resize(self, cols: int, rows: int) -> None:
        if self.alive and cols > 0 and rows > 0:
            self._call(self.process.change_terminal_size, int(cols), int(rows))

    def close(self) -> None:
        self._call(self.close_now)

    def close_now(self) -> None:      # loop thread
        if not self.process.is_closing():
            self.process.close()


# --------------------------------------------------------------------------- session
class RemoteSession:
    """A persistent session to one cluster profile. Thread-safe blocking API (``*_sync`` free)."""

    def __init__(self, profile: ClusterProfile, prompter: Prompter, known_hosts: Path | None = None,
                 connect_timeout: float = 30.0, preferred_auth: str = "publickey,keyboard-interactive,password",
                 login_timeout: float = 900.0):
        self.profile = profile
        self.prompter = prompter
        self.known_hosts = known_hosts or known_hosts_file()
        self.connect_timeout = connect_timeout      # network only: TCP + key exchange (pre-flight)
        self.login_timeout = login_timeout          # sign-in, including the person typing and approving MFA
        self.preferred_auth = preferred_auth
        self.target = Hop(profile.host, profile.port, profile.user)
        self._conns: list[asyncssh.SSHClientConnection] = []
        self._sftp: asyncssh.SFTPClient | None = None
        self._lock: asyncio.Lock | None = None       # serialises commands on the connection
        self._conn_lock: asyncio.Lock | None = None  # serialises (re)connecting: one sign-in, never two
        self.loop = LoopThread.get()
        self.transcript: list[CmdResult] = []     # commands + outputs (never secrets), for "record probes"
        self.shells: list[Shell] = []              # embedded terminals on this connection

    # ---- prompting off the loop thread (GUI dialogs block)
    async def _ask(self, fn, *args):
        return await asyncio.get_running_loop().run_in_executor(None, fn, *args)

    # ---- connection
    @property
    def connected(self) -> bool:
        return bool(self._conns) and not self._conns[-1].is_closed()

    async def _check_host_key(self, hop: Hop, tunnel) -> None:
        # Pre-flight: TCP connect + key exchange, no authentication. Only this step is time-bounded, so a
        # person who needs a minute to approve Duo is never cut off by a network timeout.
        try:
            # no client keys and no agent: fetching the host key needs no sign-in, and asyncssh would otherwise
            # read every default key in ~/.ssh for it (found by the guard of core.home, 2026-11-29)
            bare = asyncssh.SSHClientConnectionOptions(client_keys=None, agent_path=None, config=[])
            key = await asyncio.wait_for(asyncssh.get_server_host_key(hop.host, hop.port, tunnel=tunnel, config=[],
                                                                      options=bare), self.connect_timeout)
        except socket.gaierror as e:          # the name does not resolve (Windows: Errno 11003)
            raise HostNotFound(lookup_problem(hop.host) or f"cannot resolve {hop.host!r}: {e}") from e
        if key is None:
            raise HostKeyRejected(f"{hop.host} did not present a host key")
        pub = " ".join(key.export_public_key("openssh").decode().split()[:2])
        known = _known_keys(self.known_hosts, hop.host, hop.port)
        if pub in known:
            return
        fp = key.get_fingerprint("sha256")
        if known:
            raise HostKeyChanged(f"The host key of {hop.host}:{hop.port} has CHANGED (now {key.get_algorithm()} {fp}). "
                                 "This can mean the server was reinstalled, or that someone is intercepting the "
                                 f"connection. Check with the cluster admins, then remove the old line from {self.known_hosts}.")
        ok = await self._ask(self.prompter.confirm_host_key, hop.host, hop.port, key.get_algorithm(), fp)
        if not ok:
            raise HostKeyRejected(f"host key of {hop.host} not accepted")
        _add_known(self.known_hosts, hop.host, hop.port, key)

    async def _client_keys(self):
        p = self.profile
        if p.auth != "key" or not p.key_path:
            return []
        try:
            return [asyncssh.read_private_key(p.key_path)]
        except asyncssh.KeyImportError:
            pass   # encrypted: passphrase from the keyring, else ask
        phrase = secrets.get(p.alias, "key-passphrase")
        if phrase is None:
            phrase = await self._ask(self.prompter.ask_passphrase, p.key_path)
            if phrase is None:
                raise AuthCancelled("key passphrase entry cancelled")
        return [asyncssh.read_private_key(p.key_path, phrase)]

    def _keys_for(self, hop, keys: list):
        """asyncssh reads an empty list as "the default keys in ~/.ssh", so "no key" must be None: a jump host and
        a password sign-in offer no key (until 2026-11-29 they offered every default key, and the tests read the
        user's own key folder; found by the guard of core.home). A key profile without a key file keeps the default
        keys, as OpenSSH does, except in a guarded process (tests, examples), which never reads ~/.ssh."""
        from ..home import guard_on
        if hop is not self.target:
            return None
        if keys:
            return keys
        return () if self.profile.auth == "key" and not guard_on() else None

    async def _connect(self) -> None:
        check_offline([h.host for h in (*self.profile.jump, self.target)])
        await self._close()
        tunnel = None
        hops = [*self.profile.jump, self.target]
        keys = await self._client_keys()
        for hop in hops:
            await self._check_host_key(hop, tunnel)
            conn = await asyncssh.connect(
                hop.host, hop.port, tunnel=tunnel, username=hop.user or self.profile.user,
                known_hosts=str(self.known_hosts), client_factory=lambda h=hop: _Client(self, h),
                client_keys=self._keys_for(hop, keys),
                agent_path=() if self.profile.auth == "agent" else None,
                config=[], keepalive_interval=30, keepalive_count_max=3,
                preferred_auth=self.preferred_auth, login_timeout=self.login_timeout)
            self._conns.append(conn)
            tunnel = conn

    async def _ensure(self) -> asyncssh.SSHClientConnection:
        if self._lock is None:                       # created on the loop thread
            self._lock = asyncio.Lock()
            self._conn_lock = asyncio.Lock()
        async with self._conn_lock:                  # a second caller waits for the first sign-in
            if not self.connected:
                await self._connect()
            return self._conns[-1]

    async def _close(self) -> None:
        for sh in self.shells:
            sh.close_now()
        self.shells = []
        if self._sftp is not None:
            self._sftp.exit()
            self._sftp = None
        for c in reversed(self._conns):
            c.close()
        self._conns = []

    # ---- commands
    async def arun(self, cmd: str, login: bool = True, timeout: float | None = 120) -> CmdResult:
        conn = await self._ensure()
        async with self._lock:
            r = await conn.run(login_shell(cmd) if login else cmd, check=False, timeout=timeout)
        res = CmdResult(cmd, _s(r.stdout), _s(r.stderr), r.exit_status if r.exit_status is not None else -1)
        self.transcript.append(res)
        return res

    async def _sftp_client(self) -> asyncssh.SFTPClient:
        conn = await self._ensure()
        async with self._conn_lock:                  # one SFTP client per connection
            if self._sftp is None:
                self._sftp = await conn.start_sftp_client()
            return self._sftp

    async def aput(self, local: Path, remote: str) -> None:
        sftp = await self._sftp_client()
        await sftp.put(str(local), remote)

    async def aget(self, remote: str, local: Path) -> None:
        sftp = await self._sftp_client()
        Path(local).parent.mkdir(parents=True, exist_ok=True)
        await sftp.get(remote, str(local))

    async def amakedirs(self, remote: str) -> None:
        sftp = await self._sftp_client()
        await sftp.makedirs(remote, exist_ok=True)

    async def aexists(self, remote: str) -> bool:
        sftp = await self._sftp_client()
        return await sftp.exists(remote)

    async def aread_from(self, remote: str, offset: int = 0, max_bytes: int = 4 << 20) -> bytes:
        """Bytes of ``remote`` from ``offset`` (for incremental log tails); b"" if it does not exist yet."""
        sftp = await self._sftp_client()
        try:
            async with sftp.open(remote, "rb") as f:
                await f.seek(offset)
                return await f.read(max_bytes)
        except (asyncssh.SFTPNoSuchFile, FileNotFoundError):
            return b""

    async def aread_text(self, remote: str) -> str | None:
        data = await self.aread_from(remote, 0, 64 << 20)
        return data.decode("utf-8", "replace") if data or await self.aexists(remote) else None

    async def awrite_text(self, remote: str, text: str, mode: int | None = None) -> None:
        sftp = await self._sftp_client()
        async with sftp.open(remote, "wb") as f:
            await f.write(text.encode("utf-8"))
        if mode is not None:
            await sftp.chmod(remote, mode)

    async def achmod(self, remote: str, mode: int) -> None:
        sftp = await self._sftp_client()
        await sftp.chmod(remote, mode)

    async def armtree(self, remote: str) -> None:
        sftp = await self._sftp_client()
        await sftp.rmtree(remote)

    async def alistdir(self, remote: str) -> list[RemoteEntry]:
        """One SFTP ``readdir`` (names *and* attributes in the same replies), folders first, then by name."""
        sftp = await self._sftp_client()
        out = []
        for e in await sftp.readdir(remote):
            name = e.filename if isinstance(e.filename, str) else e.filename.decode("utf-8", "replace")
            if name in (".", ".."):
                continue
            a = e.attrs
            perms = a.permissions or 0
            out.append(RemoteEntry(name, str(PurePosixPath(remote) / name), int(a.size or 0), float(a.mtime or 0),
                                   stat.S_ISDIR(perms), stat.S_ISLNK(perms)))
        return sorted(out, key=lambda r: (not r.is_dir, r.name.lower()))

    async def adownload(self, remote: str, local: Path, progress=None, cancelled=None, chunk: int = 1 << 20) -> Path:
        """Copy ``remote`` to ``local`` in chunks: ``progress(done, total)`` after each chunk, and
        ``cancelled()`` checked before each. A cancelled or failed download leaves no partial file."""
        sftp = await self._sftp_client()
        total = int((await sftp.stat(remote)).size or 0)
        local = Path(local)
        local.parent.mkdir(parents=True, exist_ok=True)
        part = local.with_name(local.name + ".part")
        done = 0
        try:
            async with sftp.open(remote, "rb") as f:
                with open(part, "wb") as out:
                    while True:
                        if cancelled is not None and cancelled():
                            raise DownloadCancelled(remote)
                        b = await f.read(chunk)
                        if not b:
                            break
                        out.write(b)
                        done += len(b)
                        if progress is not None:
                            progress(done, total)
            part.replace(local)
            return local
        finally:
            part.unlink(missing_ok=True)

    # ---- interactive shell (embedded terminal) on THIS connection: no second sign-in
    async def aopen_shell(self, cols: int = 80, rows: int = 24, on_data=None, on_exit=None,
                          term: str = "xterm-256color", cwd: str | None = None) -> Shell:
        """A login shell with a PTY on the session's existing (already authenticated) connection.

        ``on_data(bytes)`` and ``on_exit(status)`` are called on the SSH loop thread with raw bytes:
        the terminal decodes them itself, so a multibyte character split across reads stays intact."""
        conn = await self._ensure()
        if len([s for s in self.shells if s.alive]) >= MAX_SHELLS:
            raise RuntimeError(f"at most {MAX_SHELLS} terminals per cluster connection (sshd MaxSessions is small)")
        proc = await conn.create_process(term_type=term, term_size=(cols, rows), encoding=None, request_pty="force")
        sh = Shell(self, proc, on_data, on_exit)
        self.shells.append(sh)
        sh.start()
        if cwd:
            sh.write(f"cd {shlex.quote(cwd)}\n".encode())
        return sh

    # ---- blocking API (any thread except the loop thread)
    def connect(self, timeout: float | None = None) -> None:
        self.loop.run(self._ensure(), timeout)

    def run(self, cmd: str, login: bool = True, timeout: float | None = 120) -> CmdResult:
        return self.loop.run(self.arun(cmd, login, timeout))

    def put(self, local: Path, remote: str | PurePosixPath) -> None:
        self.loop.run(self.aput(Path(local), str(remote)))

    def get(self, remote: str | PurePosixPath, local: Path) -> None:
        self.loop.run(self.aget(str(remote), Path(local)))

    def makedirs(self, remote: str | PurePosixPath) -> None:
        self.loop.run(self.amakedirs(str(remote)))

    def exists(self, remote: str | PurePosixPath) -> bool:
        return self.loop.run(self.aexists(str(remote)))

    def read_from(self, remote: str | PurePosixPath, offset: int = 0) -> bytes:
        return self.loop.run(self.aread_from(str(remote), offset))

    def read_text(self, remote: str | PurePosixPath) -> str | None:
        return self.loop.run(self.aread_text(str(remote)))

    def write_text(self, remote: str | PurePosixPath, text: str, mode: int | None = None) -> None:
        self.loop.run(self.awrite_text(str(remote), text, mode))

    def chmod(self, remote: str | PurePosixPath, mode: int) -> None:
        self.loop.run(self.achmod(str(remote), mode))

    def rmtree(self, remote: str | PurePosixPath) -> None:
        """Remove a folder and everything in it, over SFTP (no shell). Callers check what they remove first."""
        self.loop.run(self.armtree(str(remote)))

    def listdir(self, remote: str | PurePosixPath) -> list[RemoteEntry]:
        return self.loop.run(self.alistdir(str(remote)))

    def download(self, remote: str | PurePosixPath, local: Path, progress=None, cancelled=None) -> Path:
        return self.loop.run(self.adownload(str(remote), Path(local), progress, cancelled))

    def open_shell(self, cols: int = 80, rows: int = 24, on_data=None, on_exit=None, cwd: str | None = None) -> Shell:
        return self.loop.run(self.aopen_shell(cols, rows, on_data, on_exit, cwd=cwd))

    def close(self) -> None:
        self.loop.run(self._close())


def _s(v) -> str:
    if v is None:
        return ""
    return v.decode("utf-8", "replace") if isinstance(v, bytes) else str(v)


# --------------------------------------------------------------------------- session registry
_SESSIONS: dict[str, RemoteSession] = {}
_REG_LOCK = threading.Lock()


def session_for(profile: ClusterProfile, prompter: Prompter) -> RemoteSession:
    """The shared session for a profile (one Duo prompt per MolForge session, ADR-0009)."""
    with _REG_LOCK:
        s = _SESSIONS.get(profile.alias)
        if s is None or (s.profile.host, s.profile.port, s.profile.user) != (profile.host, profile.port, profile.user):
            s = _SESSIONS[profile.alias] = RemoteSession(profile, prompter)
        s.prompter = prompter
        s.profile = profile
        return s


def close_all() -> None:
    with _REG_LOCK:
        for s in _SESSIONS.values():
            try:
                s.close()
            except Exception:
                pass
        _SESSIONS.clear()
