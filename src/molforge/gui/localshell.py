"""A shell on this PC for the Terminal panel (2026-11-20), next to the cluster terminals.

Why: the cluster terminal is a shell on the cluster, so the commands that have to start on the PC (``scp`` a bundle
up, ``scp`` results back, ``ssh host "squeue"`` from a bundle README) did nothing useful there. This shell runs them.

* **Which shell.** Git Bash (``MOLFORGE_BASH`` overrides; Git for Windows' ``bin\\bash.exe``, which sets up its own
  PATH), else Windows PowerShell. ``C:\\Windows\\System32\\bash.exe`` is WSL, not Git Bash, and is never chosen.
  Elsewhere: ``$SHELL`` or ``/bin/bash``.
* **A real console.** Windows ConPTY through pywinpty, so password, passphrase and Duo prompts from ``ssh``/``scp``
  work as in any terminal, and so do colours, Ctrl+C and full-screen programs.
* **Cluster names work.** The shell starts with ``ssh``, ``scp``, ``sftp`` (and ``rsync``, when installed) taking
  ``-F ~/.molforge/ssh_config`` (core/remote/sshconfig.py), so a cluster's MolForge alias is an ssh host name:
  ``scp -r bundle mycluster:/work/...``. In Git Bash, a Windows path such as ``C:\\Users\\...`` given to
  ``scp``/``rsync`` is converted to ``/c/Users/...`` first, because MSYS scp reads ``C:`` as a host name; the
  copy commands MolForge writes into bundle READMEs use Windows paths.
* It starts in the project folder (or the home folder) and sources the user's own ``~/.bash_profile`` or
  ``~/.bashrc``; nothing in the user's files is changed.
* MolForge never types into it on its own: it is the user's shell (agents are not allowed on the cluster).
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import threading
from pathlib import Path

from molforge.core.remote.profile import molforge_home
from molforge.core.remote.sshconfig import write_ssh_config


def _git_bash_candidates() -> list[Path]:
    out = []
    for var in ("ProgramFiles", "ProgramW6432", "ProgramFiles(x86)"):
        if os.environ.get(var):
            out.append(Path(os.environ[var]) / "Git" / "bin" / "bash.exe")
    if os.environ.get("LOCALAPPDATA"):
        out.append(Path(os.environ["LOCALAPPDATA"]) / "Programs" / "Git" / "bin" / "bash.exe")
    git = shutil.which("git")
    if git:                                      # ...\Git\cmd\git.exe -> ...\Git\bin\bash.exe
        out.append(Path(git).parent.parent / "bin" / "bash.exe")
    return out


def _is_wsl_bash(p: Path) -> bool:
    return p.parent.name.lower() in ("system32", "sysnative", "windowsapps")


def find_shell() -> tuple[str, Path] | None:
    """("bash" | "powershell" | "posix", executable), or None when there is no shell to start."""
    env = os.environ.get("MOLFORGE_BASH")
    if env and Path(env).exists():
        return "bash", Path(env)
    if os.name != "nt":
        sh = os.environ.get("SHELL") or "/bin/bash"
        return ("posix", Path(sh)) if Path(sh).exists() else None
    for c in _git_bash_candidates():
        if c.exists() and not _is_wsl_bash(c):
            return "bash", c
    w = shutil.which("bash")
    if w and not _is_wsl_bash(Path(w)):
        return "bash", Path(w)
    ps = shutil.which("powershell") or shutil.which("pwsh")
    return ("powershell", Path(ps)) if ps else None


def _sq(s: str) -> str:
    """Single-quote for bash."""
    return "'" + s.replace("'", "'\\''") + "'"


def bash_rc(config: Path) -> str:
    """The rc file the Git Bash starts with (``--rcfile``): what a login shell would read, then the ssh helpers."""
    cfg = str(config).replace("\\", "/")
    return f"""# MolForge This PC terminal (gui/localshell.py), rewritten each time a terminal opens
[ -f /etc/profile ] && . /etc/profile
if [ -f ~/.bash_profile ]; then . ~/.bash_profile; elif [ -f ~/.bashrc ]; then . ~/.bashrc; fi
[ -n "$MOLFORGE_START_DIR" ] && cd "$MOLFORGE_START_DIR" 2>/dev/null
export MOLFORGE_SSH_CONFIG={_sq(cfg)}
_molforge_paths() {{
  _mf_args=()
  local x
  for x in "$@"; do
    case "$x" in
      [A-Za-z]:[\\\\/]*) if command -v cygpath >/dev/null 2>&1; then x=$(cygpath -u "$x"); fi ;;
    esac
    _mf_args+=("$x")
  done
}}
ssh()  {{ command ssh -F "$MOLFORGE_SSH_CONFIG" "$@"; }}
sftp() {{ command sftp -F "$MOLFORGE_SSH_CONFIG" "$@"; }}
scp()  {{ _molforge_paths "$@"; command scp -F "$MOLFORGE_SSH_CONFIG" "${{_mf_args[@]}}"; }}
if command -v rsync >/dev/null 2>&1; then
  rsync() {{ _molforge_paths "$@"; command rsync -e "ssh -F '$MOLFORGE_SSH_CONFIG'" "${{_mf_args[@]}}"; }}
fi
printf '\\033[2m%s\\033[0m\\n' "MolForge: a shell on this PC. Cluster names from MolForge work in ssh/scp/sftp (e.g. scp -r folder ALIAS:/path/). Clusters: $(grep -h '^Host [^*]' "$MOLFORGE_SSH_CONFIG" 2>/dev/null | cut -d' ' -f2 | tr '\\n' ' ')"
"""


def powershell_init(config: Path) -> str:
    """The commands PowerShell runs first (``-NoExit -Command``)."""
    cfg = str(config).replace("'", "''")
    return ("$env:MOLFORGE_SSH_CONFIG = '" + cfg + "'; "
            "function ssh { ssh.exe -F $env:MOLFORGE_SSH_CONFIG @args }; "
            "function scp { scp.exe -F $env:MOLFORGE_SSH_CONFIG @args }; "
            "function sftp { sftp.exe -F $env:MOLFORGE_SSH_CONFIG @args }; "
            "Write-Host 'MolForge: a shell on this PC (PowerShell; install Git for Windows for Git Bash). "
            "Cluster names from MolForge work in ssh/scp/sftp.' -ForegroundColor DarkGray")


def shell_command(kind: str, exe: Path, config: Path) -> list[str]:
    if kind == "bash":
        rc = molforge_home() / "local_shell.bashrc"
        rc.parent.mkdir(parents=True, exist_ok=True)
        rc.write_bytes(bash_rc(config).encode("utf-8"))           # LF endings: bash rejects CR
        return [str(exe), "--rcfile", str(rc).replace("\\", "/"), "-i"]
    if kind == "powershell":
        return [str(exe), "-NoLogo", "-NoExit", "-Command", powershell_init(config)]
    return [str(exe), "-i"]


def shell_env(cwd: Path, config: Path) -> dict[str, str]:
    env = dict(os.environ)
    env.update({"TERM": "xterm-256color", "COLORTERM": "truecolor", "CHERE_INVOKING": "1",
                "MOLFORGE_START_DIR": str(cwd), "MOLFORGE_SSH_CONFIG": str(config).replace("\\", "/")})
    for k in ("PYTHONHOME", "PYTHONPATH", "VIRTUAL_ENV"):     # MolForge's own Python is not the user's
        env.pop(k, None)
    return env


class LocalShell:
    """A shell process on a pseudo-console. Same surface as the SSH ``Shell``: ``write``, ``resize``, ``close``,
    ``alive``; ``on_data(bytes)`` and ``on_exit(status)`` run on a reader thread."""

    def __init__(self, argv: list[str], cwd: Path, env: dict, cols: int, rows: int, on_data=None, on_exit=None):
        self.on_data, self.on_exit = on_data, on_exit
        self.exit_status: int | None = None
        self.argv = argv
        if os.name == "nt":
            import winpty
            self._pty = winpty.PTY(cols, rows)
            env_block = "\0".join(f"{k}={v}" for k, v in env.items()) + "\0"
            self._pty.spawn(argv[0], cmdline=" " + subprocess.list2cmdline(argv[1:]), cwd=str(cwd), env=env_block)
            self.pid = self._pty.pid
            self._fd = None
        else:                                                        # pragma: no cover - not the target platform
            import pty
            pid, fd = pty.fork()
            if pid == 0:
                os.chdir(cwd)
                os.execve(argv[0], argv, env)
            self.pid, self._fd, self._pty = pid, fd, None
            self.resize(cols, rows)
        self._thread = threading.Thread(target=self._pump, name="molforge-local-shell", daemon=True)
        self._thread.start()

    @property
    def alive(self) -> bool:
        return self.exit_status is None

    def _pump(self) -> None:
        try:
            while True:
                if self._pty is not None:
                    s = self._pty.read(blocking=True)
                    if s:
                        self.on_data and self.on_data(s.encode("utf-8"))
                    if self._pty.iseof() or (not s and not self._pty.isalive()):
                        break
                else:                                                # pragma: no cover
                    b = os.read(self._fd, 65536)
                    if not b:
                        break
                    self.on_data and self.on_data(b)
        except Exception:
            pass
        finally:
            st = None
            try:
                st = self._pty.get_exitstatus() if self._pty is not None else os.waitpid(self.pid, 0)[1] >> 8
            except Exception:
                pass
            self.exit_status = int(st) if st is not None else -1
            try:                        # the terminal's Qt objects may be gone already (window closed first)
                self.on_exit and self.on_exit(self.exit_status)
            except RuntimeError:
                pass

    def write(self, data: bytes) -> None:
        if not self.alive:
            return
        try:
            if self._pty is not None:
                self._pty.write(data.decode("utf-8", errors="replace"))
            else:                                                    # pragma: no cover
                os.write(self._fd, data)
        except Exception:
            pass

    def resize(self, cols: int, rows: int) -> None:
        try:
            if self._pty is not None:
                self._pty.set_size(int(cols), int(rows))
            else:                                                    # pragma: no cover
                import fcntl
                import struct
                import termios
                fcntl.ioctl(self._fd, termios.TIOCSWINSZ, struct.pack("HHHH", rows, cols, 0, 0))
        except Exception:
            pass

    def close(self) -> None:
        """End the shell and everything it started (Git Bash's bash.exe is a launcher with a child bash)."""
        if not self.alive:
            return
        try:
            if os.name == "nt":
                subprocess.run(["taskkill", "/PID", str(self.pid), "/T", "/F"], capture_output=True,
                               creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0), timeout=10)
            else:                                                    # pragma: no cover
                import signal
                os.kill(self.pid, signal.SIGHUP)
        except Exception:
            pass


def open_local_shell(cols: int, rows: int, on_data=None, on_exit=None, cwd: Path | None = None) -> LocalShell:
    found = find_shell()
    if found is None:
        raise FileNotFoundError("No shell found on this PC. Install Git for Windows (Git Bash), or set "
                                "MOLFORGE_BASH to a bash.exe.")
    kind, exe = found
    config = write_ssh_config()
    start = Path(cwd) if cwd and Path(cwd).is_dir() else Path.home()
    sh = LocalShell(shell_command(kind, exe, config), start, shell_env(start, config), cols, rows, on_data, on_exit)
    sh.kind = kind
    return sh


def shell_name() -> str:
    """What the menu calls the local shell."""
    found = find_shell()
    if found is None:
        return "This PC (no shell found)"
    return {"bash": "This PC (Git Bash)", "powershell": "This PC (PowerShell)"}.get(found[0], "This PC")


if __name__ == "__main__":                                           # pragma: no cover
    print(find_shell(), file=sys.stderr)
