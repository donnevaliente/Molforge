"""Explicit discovery of external programs (ADR-0001, ADR-0007).

Every tool is resolved from a known location (project ``tools/``, the detected LAMMPS install, ORCA)
or from an explicit environment override, never by trusting whatever is first on PATH: a stale
``packmol.exe`` on PATH once crashed with heap corruption (docs/environment.md).
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import threading
import time
from collections.abc import Callable
from contextlib import contextmanager
from dataclasses import dataclass, field
from functools import cache
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]


def frozen() -> bool:
    """MolForge runs from the installed (PyInstaller) build, not from a source checkout."""
    import sys
    return bool(getattr(sys, "frozen", False))


def app_dir() -> Path:
    """Where the installed app's own files are (PyInstaller's bundle folder); the source tree otherwise."""
    import sys
    return Path(getattr(sys, "_MEIPASS", REPO_ROOT))


def tools_dir() -> Path:
    """The external tools MolForge installs or builds: ``MOLFORGE_TOOLS``; in the installed app a folder the user
    can write to (``%LOCALAPPDATA%\\MolForge\\tools``, ``~/.local/share/molforge/tools``); else the checkout's
    ``tools/``."""
    if os.environ.get("MOLFORGE_TOOLS"):
        return Path(os.environ["MOLFORGE_TOOLS"])
    if frozen():
        base = os.environ.get("LOCALAPPDATA")
        return (Path(base) / "MolForge" / "tools") if base else Path.home() / ".local" / "share" / "molforge" / "tools"
    return REPO_ROOT / "tools"


def bundled_dir() -> Path:
    """Tools shipped inside the installed app (the permissively licensed ones: Packmol)."""
    return app_dir() / "bundled"


def module_cmd(module: str) -> list[str]:
    """The command that runs ``python -m module`` with MolForge's own Python: in the installed app its executable
    takes ``--molforge-module`` (gui/app.py) instead of ``-m``."""
    import sys
    return [sys.executable, "--molforge-module", module] if frozen() else [sys.executable, "-m", module]


def worker_file(name: str) -> Path:
    """A worker script that runs in another Python (Open Babel's environment): the file next to its package."""
    from .workers import __file__ as pkg
    return Path(pkg).with_name(name)



def https_context():
    """The TLS context for MolForge's downloads: the system's certificate store plus certifi's Mozilla bundle.

    A fresh Windows holds only a few root certificates and fetches the others when Windows itself verifies a site;
    Python's OpenSSL only reads the store, so a download from a clean install failed with "unable to get local
    issuer certificate" (Windows Sandbox, 2026-11-28). certifi's bundle (MPL-2.0) fills that gap, and the system
    store stays in, so a university or company root still works."""
    import ssl
    ctx = ssl.create_default_context()
    try:
        import certifi
        ctx.load_verify_locations(cafile=certifi.where())
    except (ImportError, OSError):
        pass
    return ctx

@dataclass
class Tool:
    name: str
    path: Path | None
    version: str | None = None
    env: dict[str, str] = field(default_factory=dict)
    notes: str = ""

    @property
    def ok(self) -> bool:
        return self.path is not None and Path(self.path).exists()

    def require(self) -> Path:
        if not self.ok:
            if self.notes.startswith("MOLFORGE_"):     # a path setting that points nowhere (_bad_override)
                raise FileNotFoundError(f"{self.name}: {self.notes}")
            if frozen():                    # the installed MolForge: its own way in, not the source tree's script
                raise FileNotFoundError(f"{self.name} not found. Install it with Window › Tools Setup…, or "
                                        "`molforge-cli tools install` in a terminal.")
            raise FileNotFoundError(f"{self.name} not found. Run `scripts/bootstrap_tools.py` or set its path. {self.notes}")
        return Path(self.path)


def _bad_override(name: str, var: str, *, exe: str | None = None) -> Tool | None:
    """A Tool that is not ok when the path setting ``var`` is set but points nowhere, so a mistyped path is reported
    instead of quietly replaced by another copy of the program; None when ``var`` is unset or exists."""
    v = os.environ.get(var)
    if not v or Path(v).exists():
        return None
    return Tool(name, Path(v) / exe if exe else Path(v), env={"AMBERHOME": v} if var == "MOLFORGE_AMBERHOME" else {},
                notes=f"{var} is set to {v}, which does not exist: correct the path or remove the setting")


def _first_existing(*cands) -> Path | None:
    for c in cands:
        if c and Path(c).exists():
            return Path(c)
    return None


@cache
def packmol() -> Tool:
    if (bad := _bad_override("packmol", "MOLFORGE_PACKMOL")) is not None:
        return bad
    p = _first_existing(os.environ.get("MOLFORGE_PACKMOL"), tools_dir() / "bin" / "packmol.exe",
                        tools_dir() / "bin" / "packmol", bundled_dir() / "packmol.exe", bundled_dir() / "packmol")
    return Tool("packmol", p, "21.2.3" if p else None, notes="Built from source by bootstrap_tools.py packmol")


# parmchk2 -a Y ends with system("cp -f all.frcmod ANTECHAMBER.FRCMOD") (AmberTools 26 parmchk2.c, cleanup_frcmod).
# On Windows system() runs cmd.exe, which has no cp unless a Unix tool folder (Git's usr\bin) is on PATH, so a
# MolForge started without one failed every typing with "cannot run cp -f ...". This shim copies like cp -f; its
# folder goes at the END of the AmberTools PATH, so a real cp earlier on PATH is still preferred.
_CP_SHIM = ("@echo off\r\n"
            "rem MolForge shim for parmchk2's system(\"cp -f SRC DST\") on Windows (core/tools.py)\r\n"
            ":opts\r\n"
            "set \"a=%~1\"\r\n"
            "if \"%a:~0,1%\"==\"-\" (\r\n"
            "  shift\r\n"
            "  goto opts\r\n"
            ")\r\n"
            "copy /Y \"%~1\" \"%~2\" >nul\r\n"
            "exit /b %errorlevel%\r\n")


def shim_dir() -> Path | None:
    """A folder with the Windows shims the AmberTools binaries need (``cp.cmd``); None elsewhere."""
    if os.name != "nt":
        return None
    d = tools_dir() / "shims"
    f = d / "cp.cmd"
    try:
        if not f.exists() or f.read_text(encoding="ascii", errors="replace") != _CP_SHIM:
            d.mkdir(parents=True, exist_ok=True)
            f.write_bytes(_CP_SHIM.encode("ascii"))
    except OSError:
        return None
    return d


def pixi_env(name: str) -> Path:
    """A pixi environment's folder in the tools folder (it may not exist)."""
    return tools_dir() / ".pixi" / "envs" / name


@cache
def amberhome() -> Tool:
    if (bad := _bad_override("antechamber", "MOLFORGE_AMBERHOME", exe="bin/antechamber")) is not None:
        return bad
    # MOLFORGE_AMBERHOME, the Windows pack, or (Linux, macOS) conda-forge's AmberTools in its pixi environment, whose
    # prefix is its AMBERHOME (bin/antechamber, dat/leap/parm)
    p = _first_existing(os.environ.get("MOLFORGE_AMBERHOME"), tools_dir() / "amber",
                        pixi_env("ambertools") if (pixi_env("ambertools") / "bin" / "antechamber").exists() else None)
    exe = None
    if p:
        exe = _first_existing(p / "bin" / "antechamber.exe", p / "bin" / "antechamber")
    env = {"AMBERHOME": p.as_posix()} if p else {}
    sd = shim_dir()
    if p and sd is not None:
        env["PATH"] = os.environ.get("PATH", "") + os.pathsep + str(sd)
    return Tool("antechamber", exe, (("AmberTools 26.0 (conda-forge)" if p == pixi_env("ambertools") else
                                      "AmberTools 26.0 (native subset)") if exe else None),
                env=env, notes="bootstrap_tools.py antechamber")


def amber_bin(name: str) -> Path:
    home = Path(amberhome().env["AMBERHOME"])
    return _first_existing(home / "bin" / f"{name}.exe", home / "bin" / name) or (home / "bin" / name)


def gaff_file(version: str = "gaff2") -> Path:
    home = Path(amberhome().env.get("AMBERHOME", tools_dir() / "amber"))
    return home / "dat" / "leap" / "parm" / f"{version}.dat"


@cache
def lammps() -> Tool:
    if (bad := _bad_override("lammps", "MOLFORGE_LAMMPS")) is not None:
        return bad
    env_p = os.environ.get("MOLFORGE_LAMMPS")
    cands = [env_p]
    local = os.environ.get("LOCALAPPDATA")
    if local:
        cands += sorted(Path(local).glob("LAMMPS 64-bit */bin/lmp.exe"), reverse=True)
    cands += [lammps_built_exe()]                     # Linux, macOS: built here with REACTION (Tools Setup), first
    cands += [pixi_env("lammps") / "bin" / n for n in ("lmp", "lmp_serial", "lmp_mpi")]   # Linux, macOS (Tools Setup)
    cands += [shutil.which("lmp"), shutil.which("lmp_serial"), shutil.which("lmp_mpi")]
    p = _first_existing(*cands)
    return Tool("lammps", p, notes="Install LAMMPS or set MOLFORGE_LAMMPS")


def lammps_built_exe() -> Path:
    """Where Tools Setup's LAMMPS build (Linux, macOS; core/toolsetup.build_lammps) installs ``lmp``."""
    return tools_dir() / "lammps-build" / "install" / "bin" / "lmp"


def lammps_built() -> Tool:
    p = _first_existing(lammps_built_exe())
    return Tool("lammps (built here)", p, "29Aug2024" if p else None,
                notes="Window › Tools Setup › LAMMPS built here, or `molforge-cli tools install lammps-build`")


def lammps_python_dir() -> Path | None:
    t = lammps()
    if not t.ok:
        return None
    d = t.path.parent.parent / "Python"
    return d if (d / "lammps").exists() else None


@cache
def orca() -> Tool:
    if (bad := _bad_override("orca", "MOLFORGE_ORCA")) is not None:
        return bad
    cands = [os.environ.get("MOLFORGE_ORCA")]
    cands += sorted(Path("C:/").glob("ORCA_*/orca.exe"), reverse=True) if os.name == "nt" else []
    cands += [shutil.which("orca")]
    p = _first_existing(*cands)
    return Tool("orca", p, notes="ORCA is detected, never bundled (EULA)")


@cache
def ligpargen() -> Tool:
    """The user's own LigParGen 3 desktop install (Jorgensen group; BOSS inside). Never bundled: BOSS's licence forbids
    passing it on (Cemcomco 2026-11, clause 4). Its command-line entry is ``resources/bin/ligpargen.cmd`` (Windows), the
    app's ``Contents/Resources/bin/ligpargen`` (macOS), or ``ligpargen`` on PATH."""
    if (bad := _bad_override("ligpargen", "MOLFORGE_LIGPARGEN")) is not None:
        return bad
    cands = [os.environ.get("MOLFORGE_LIGPARGEN")]
    if os.name == "nt":
        for base in (os.environ.get("ProgramFiles", "C:/Program Files"), os.environ.get("LOCALAPPDATA", "") + "/Programs"):
            cands.append(Path(base) / "LigParGen" / "resources" / "bin" / "ligpargen.cmd")
    cands += [Path("/Applications/LigParGen.app/Contents/Resources/bin/ligpargen"), shutil.which("ligpargen")]
    p = _first_existing(*cands)
    ver = None
    if p:
        try:
            out = run([*_ligpargen_argv(p), "--version"], timeout=60).stdout
            m = re.search(r"LigParGen\s+([\d.]+)", out or "")
            ver = m.group(1) if m else None
        except Exception:
            pass
    return Tool("ligpargen", p, ver, notes="LigParGen is never bundled (BOSS licence): download it free from "
                                           "jorgensenresearch.com/ligpargen/download and install it, or set "
                                           "MOLFORGE_LIGPARGEN")


def _ligpargen_argv(p: Path) -> list:
    return ["cmd", "/c", str(p)] if str(p).lower().endswith((".cmd", ".bat")) else [str(p)]


def ligpargen_cmd() -> list:
    """The argv prefix that starts the user's LigParGen (a .cmd needs cmd /c)."""
    return _ligpargen_argv(ligpargen().require())


def ligpargen_boss_dir() -> Path | None:
    """BOSS's folder inside the LigParGen install (its oplsaa.par and oplsaa.sb, read in place), or None."""
    t = ligpargen()
    if not t.ok:
        return None
    for d in (t.path.parent.parent / "boss", t.path.parent.parent / "Resources" / "boss"):
        if (d / "oplsaa.sb").exists():
            return d
    return None


@cache
def xtb() -> Tool:
    if (bad := _bad_override("xtb", "MOLFORGE_XTB")) is not None:
        return bad
    p = _first_existing(os.environ.get("MOLFORGE_XTB"),
                        tools_dir() / ".pixi" / "envs" / "default" / "Library" / "bin" / "xtb.exe",
                        tools_dir() / ".pixi" / "envs" / "default" / "bin" / "xtb")
    return Tool("xtb", p, notes="bootstrap_tools.py xtb")


def foyer() -> Tool:
    """foyer's own Python (OPLS-AA typing, ADR-0022 step 2): the pixi environment ``foyer`` (tools/pixi.toml), run as a
    separate process; installed by ``bootstrap_tools.py foyer``."""
    if (bad := _bad_override("foyer", "MOLFORGE_FOYER_PYTHON")) is not None:
        return bad
    p = _first_existing(os.environ.get("MOLFORGE_FOYER_PYTHON"),
                        tools_dir() / ".pixi" / "envs" / "foyer" / "python.exe",
                        tools_dir() / ".pixi" / "envs" / "foyer" / "bin" / "python")
    return Tool("foyer", p, notes="bootstrap_tools.py foyer")


def mace() -> Tool:
    """The MACE environment's Python (torch with CUDA, mace-torch; ADR-0022 step 5): the pixi environment ``mace``
    (tools/pixi.toml), run as a separate process for local ASE runs of ML potentials; ``bootstrap_tools.py mace``."""
    if (bad := _bad_override("mace", "MOLFORGE_MACE_PYTHON")) is not None:
        return bad
    p = _first_existing(os.environ.get("MOLFORGE_MACE_PYTHON"),
                        tools_dir() / ".pixi" / "envs" / "mace" / "python.exe",
                        tools_dir() / ".pixi" / "envs" / "mace" / "bin" / "python")
    return Tool("mace", p, notes="bootstrap_tools.py mace")


def fairchem() -> Tool:
    """The fairchem environment's Python (torch with CUDA, fairchem-core; ADR-0050 step A2): the pixi environment
    ``fairchem`` (tools/pixi.toml), run as a separate process for local ASE runs of UMA and other fairchem models;
    ``bootstrap_tools.py fairchem``."""
    if (bad := _bad_override("fairchem", "MOLFORGE_FAIRCHEM_PYTHON")) is not None:
        return bad
    p = _first_existing(os.environ.get("MOLFORGE_FAIRCHEM_PYTHON"),
                        tools_dir() / ".pixi" / "envs" / "fairchem" / "python.exe",
                        tools_dir() / ".pixi" / "envs" / "fairchem" / "bin" / "python")
    return Tool("fairchem", p, notes="bootstrap_tools.py fairchem")


def msi2lmp() -> Tool:
    """msi2lmp from LAMMPS tools/msi2lmp (GPL-2.0), built locally as a separate program: the reference MolForge's class II
    output is checked against (ADR-0022 step 3); never linked. ``bootstrap_tools.py msi2lmp``."""
    if (bad := _bad_override("msi2lmp", "MOLFORGE_MSI2LMP")) is not None:
        return bad
    p = _first_existing(os.environ.get("MOLFORGE_MSI2LMP"), tools_dir() / "msi2lmp" / "msi2lmp.exe",
                        tools_dir() / "msi2lmp" / "msi2lmp")
    return Tool("msi2lmp", p, notes="bootstrap_tools.py msi2lmp")


KETCHER_VERSION = "3.18.0"


def ketcher() -> Tool:
    """The Ketcher standalone build (2D sketcher), installed by ``bootstrap_tools.py ketcher``."""
    d = tools_dir() / "ketcher" / KETCHER_VERSION
    return Tool("ketcher", d / "index.html" if (d / "index.html").exists() else None, KETCHER_VERSION,
                notes="Install it with Window › Tools Setup… (or `molforge-cli tools install ketcher`).")


def openbabel() -> Tool:
    """Open Babel (GPL-2.0) in its own pixi environment (conda-forge, pinned by tools/pixi.lock): the installed app
    carries no Open Babel and runs ``workers/ob_worker.py`` in this Python (ADR-0016). A source checkout without the
    environment uses the openbabel-wheel of its venv instead (``ob_worker_cmd``)."""
    if (bad := _bad_override("openbabel", "MOLFORGE_OPENBABEL_PYTHON")) is not None:
        return bad
    p = _first_existing(os.environ.get("MOLFORGE_OPENBABEL_PYTHON"),
                        tools_dir() / ".pixi" / "envs" / "openbabel" / "python.exe",
                        tools_dir() / ".pixi" / "envs" / "openbabel" / "bin" / "python")
    return Tool("openbabel", p, notes="Window \u203a Tools Setup… installs it (or bootstrap_tools.py openbabel)")


def ob_worker_cmd() -> list[str]:
    """The Open Babel worker: in its own environment when installed there, else in MolForge's Python (a checkout with
    openbabel-wheel)."""
    ob = openbabel()
    if ob.ok:
        return [str(ob.path), "-I", str(worker_file("ob_worker.py"))]
    if frozen():
        raise FileNotFoundError("Open Babel is not installed: Window \u203a Tools Setup… installs it")
    return module_cmd("molforge.core.workers.ob_worker")


def full_speed(pid: int) -> bool:
    """Ask Windows not to power-throttle a child process (EcoQoS: efficiency cores at a low clock). Windows 11
    throttles processes it takes for background work, which includes a program started without a window: a
    600-bead CG run on one thread did 58 steps/s throttled and 387 unthrottled on the same PC (2026-12-25), and
    the same applies to local LAMMPS jobs and ORCA. SetProcessInformation(ProcessPowerThrottling) with the
    execution-speed state off; returns whether it took. Elsewhere it does nothing."""
    if os.name != "nt" or not pid:
        return False
    try:
        import ctypes
        from ctypes import wintypes

        class _State(ctypes.Structure):
            _fields_ = [("Version", wintypes.ULONG), ("ControlMask", wintypes.ULONG), ("StateMask", wintypes.ULONG)]
        k32 = ctypes.WinDLL("kernel32", use_last_error=True)
        h = k32.OpenProcess(0x0200, False, int(pid))            # PROCESS_SET_INFORMATION
        if not h:
            return False
        try:
            for mask in (0x1 | 0x4, 0x1):                        # execution speed (+ timer resolution, Windows 11)
                st = _State(1, mask, 0)
                if k32.SetProcessInformation(h, 4, ctypes.byref(st), ctypes.sizeof(st)):   # ProcessPowerThrottling
                    return True
            return False
        finally:
            k32.CloseHandle(h)
    except Exception:
        return False


class keep_awake:
    """While an external calculation runs, ask Windows not to sleep (SetThreadExecutionState with
    ES_CONTINUOUS | ES_SYSTEM_REQUIRED, for the calling thread; the display may still turn off). A local ORCA run
    was killed twice on 2026-11-20 because the PC slept. Closing the lid or choosing Sleep still sleeps; ``run``'s
    time limit leaves such sleeps out (since 2026-12-12). Elsewhere it does nothing."""
    _ES_CONTINUOUS, _ES_SYSTEM_REQUIRED = 0x80000000, 0x00000001

    def __enter__(self):
        self.on = False
        if os.name == "nt":
            try:
                import ctypes
                self.on = bool(ctypes.windll.kernel32.SetThreadExecutionState(
                    self._ES_CONTINUOUS | self._ES_SYSTEM_REQUIRED))
            except Exception:
                self.on = False
        return self

    def __exit__(self, *exc):
        if self.on:
            import ctypes
            ctypes.windll.kernel32.SetThreadExecutionState(self._ES_CONTINUOUS)
        return False


def foreign_python_env(extra: dict | None = None) -> dict:
    """This process's environment for a program that runs another Python (the MACE environment, a job script run
    here): without PYTHONHOME, PYTHONPATH and the launcher variables that a uv- or venv-made interpreter sets for its
    children, which would make the other Python use this one's home and miss its own packages."""
    drop = {"PYTHONHOME", "PYTHONPATH", "UV_INTERNAL__PYTHONHOME", "__PYVENV_LAUNCHER__", "VIRTUAL_ENV"}
    out = {k: v for k, v in os.environ.items() if k not in drop}
    out.update(extra or {})
    return out


class RunCancelled(RuntimeError):
    """The task that started the program was cancelled; the program and what it had started were stopped."""


_task = threading.local()


@contextmanager
def cancellable(check: Callable[[], bool]):
    """Within this block (and thread), :func:`run` stops its program when ``check()`` turns true. The window's tasks run
    in one: until 2026-12-26 Cancel left ORCA and the other programs running to their end."""
    before, _task.check = getattr(_task, "check", None), check
    try:
        yield
    finally:
        _task.check = before


def kill_tree(pid: int) -> None:
    """Stop a program and everything it started (ORCA's MPI ranks outlive a killed orca.exe and hold its pipes open)."""
    if os.name == "nt":
        subprocess.run(["taskkill", "/PID", str(pid), "/T", "/F"], capture_output=True,
                       creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0), timeout=30)
        return
    try:
        out = subprocess.run(["ps", "-A", "-o", "pid=,ppid="], capture_output=True, text=True, encoding="utf-8",
                             errors="replace", timeout=30).stdout
        kids: dict[int, list[int]] = {}
        for ln in out.splitlines():
            c, pp = map(int, ln.split()[:2])
            kids.setdefault(pp, []).append(c)
    except (OSError, ValueError, subprocess.SubprocessError):
        kids = {}
    todo, tree = [pid], []
    while todo:
        tree.append(todo.pop())
        todo += kids.get(tree[-1], [])
    for p in reversed(tree):
        try:
            os.kill(p, 9)
        except (ProcessLookupError, PermissionError):
            pass


_job = None


def end_with_me(p: subprocess.Popen) -> None:
    """Windows: ``p`` and what it starts end when this process does, also when it crashes or is ended from the Task
    Manager. An Open Babel left behind that way kept a core busy for three hours (2026-12-26). Only for programs whose
    result this process waits for; a LAMMPS run here writes its results to disk and is left to finish."""
    global _job
    if os.name != "nt":
        return
    import ctypes
    from ctypes import wintypes as w
    k = ctypes.WinDLL("kernel32", use_last_error=True)
    k.CreateJobObjectW.restype = w.HANDLE
    k.CreateJobObjectW.argtypes = [ctypes.c_void_p, w.LPCWSTR]
    k.SetInformationJobObject.argtypes = [w.HANDLE, ctypes.c_int, ctypes.c_void_p, w.DWORD]
    k.AssignProcessToJobObject.argtypes = [w.HANDLE, w.HANDLE]
    if _job is None:
        size = 144 if ctypes.sizeof(ctypes.c_void_p) == 8 else 112       # JOBOBJECT_EXTENDED_LIMIT_INFORMATION
        info = (ctypes.c_byte * size)()
        ctypes.c_uint32.from_buffer(info, 16).value = 0x2000             # LimitFlags: KILL_ON_JOB_CLOSE
        job = k.CreateJobObjectW(None, None)
        if not job or not k.SetInformationJobObject(job, 9, info, size):
            return
        _job = job                             # never closed: Windows closes it when this process ends
    k.AssignProcessToJobObject(_job, int(p._handle))


def run_helper(cmd: list, **kw) -> subprocess.CompletedProcess:
    """``subprocess.run`` for a helper that must not outlive this process."""
    given, timeout = kw.pop("input", None), kw.pop("timeout", None)
    if kw.pop("capture_output", False):
        kw["stdout"] = kw["stderr"] = subprocess.PIPE
    if given is not None:
        kw["stdin"] = subprocess.PIPE
    with subprocess.Popen(cmd, **kw) as p:
        end_with_me(p)
        try:
            out, err = p.communicate(given, timeout=timeout)
        except BaseException:
            p.kill()
            p.wait()
            raise
        return subprocess.CompletedProcess(cmd, p.returncode, out, err)


def hide_child_consoles() -> bool:
    """Windows: programs started from a process without a console get no window of their own. The installed MolForge is
    such a process, and LAMMPS, ORCA, git, antechamber and the rest each opened a terminal window over it, which also
    ended the run when it was closed (2026-12-26). Does nothing when MolForge itself runs in a terminal, or for a
    program started with a console choice of its own. Returns whether it applies."""
    if os.name != "nt":
        return False
    import ctypes
    if ctypes.windll.kernel32.GetConsoleWindow():
        return False
    if getattr(subprocess.Popen, "_molforge_hidden", False):
        return True
    own = subprocess.CREATE_NO_WINDOW | subprocess.CREATE_NEW_CONSOLE | subprocess.DETACHED_PROCESS
    init = subprocess.Popen.__init__

    def __init__(self, *a, **k):
        flags = k.get("creationflags", 0)
        if len(a) <= 13 and not flags & own:             # creationflags is Popen's 14th positional argument
            k["creationflags"] = flags | subprocess.CREATE_NO_WINDOW
        init(self, *a, **k)

    subprocess.Popen.__init__ = __init__
    subprocess.Popen._molforge_hidden = True
    return True


def run(cmd: list, cwd: Path | None = None, env: dict | None = None, timeout: float | None = None,
        stdin_path: Path | None = None) -> subprocess.CompletedProcess:
    """Run an external program with an explicit executable path and a merged environment. Within :func:`cancellable`,
    a cancelled task stops it (:class:`RunCancelled`)."""
    check = getattr(_task, "check", None)
    if check is not None and check():
        raise RunCancelled("cancelled")
    full_env = os.environ.copy()
    if env:
        full_env.update(env)
    args = [str(c) for c in cmd]
    stdin = open(stdin_path, "rb") if stdin_path else None
    try:
        with keep_awake(), subprocess.Popen(args, cwd=cwd, env=full_env, stdout=subprocess.PIPE,
                                            stderr=subprocess.PIPE, text=True, encoding="utf-8", errors="replace",
                                            stdin=stdin) as p:
            end_with_me(p)
            full_speed(p.pid)
            if timeout is None and check is None:
                out, err = p.communicate()
            else:
                out, err = _communicate_awake(p, args, timeout, check)
            return subprocess.CompletedProcess(args, p.returncode, out, err)
    finally:
        if stdin:
            stdin.close()


POLL_S = 10.0          # how often run() looks at a program it is timing
SLEPT_S = 60.0         # a poll that took this much longer than POLL_S means the computer slept in between


def _stop(p: subprocess.Popen) -> tuple[str, str]:
    kill_tree(p.pid)
    p.kill()
    try:
        return p.communicate(timeout=10)
    except subprocess.TimeoutExpired:                    # a survivor still holds the pipe: leave its output
        return "", ""


def _communicate_awake(p: subprocess.Popen, args: list, timeout: float | None,
                       cancelled: Callable[[], bool] | None = None) -> tuple[str, str]:
    """``p.communicate()`` with a time limit that counts only the time the computer was awake: a poll that took far
    longer than it should have spanned a sleep, and counts as one poll. On 2026-12-11 a local ORCA optimisation was
    stopped "after 6 h" of which 8 h were the laptop asleep with its lid closed."""
    awake, last = 0.0, time.monotonic()
    while True:
        try:
            return p.communicate(timeout=POLL_S if cancelled is None else min(POLL_S, 0.5))
        except subprocess.TimeoutExpired:
            if cancelled is not None and cancelled():
                _stop(p)
                raise RunCancelled("cancelled") from None
            now = time.monotonic()
            dt, last = now - last, now
            awake += dt if dt < POLL_S + SLEPT_S else POLL_S
            if timeout is not None and awake > timeout:
                out, err = _stop(p)
                raise subprocess.TimeoutExpired(args, timeout, out, err) from None


def doctor() -> list[Tool]:
    return [lammps(), packmol(), amberhome(), orca(), xtb(), ketcher()]


def end_process(rc: int = 0) -> None:
    """End this process at once while a worker thread is still inside native code. On Windows ``os._exit`` first
    unloads the libraries that thread is running in, an access violation (seen 2026-12-26); this does not."""
    if os.name == "nt":
        import ctypes
        k = ctypes.windll.kernel32
        k.GetCurrentProcess.restype = ctypes.c_void_p
        k.TerminateProcess.argtypes = [ctypes.c_void_p, ctypes.c_uint]
        k.TerminateProcess(k.GetCurrentProcess(), rc)
    os._exit(rc)
