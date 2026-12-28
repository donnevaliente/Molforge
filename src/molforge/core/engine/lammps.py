"""Local LAMMPS: capability detection, dry-run validation (``-skiprun``) and streaming runs (ADR-0007)."""
from __future__ import annotations

import json
import os
import subprocess
import threading
import time
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

from .. import tools
from ..io.lammps_log import LogParser, ThermoBlock

ACCEL = ("cpu", "omp", "gpu")


@dataclass
class Capabilities:
    version: int
    has_exceptions: bool
    has_mpi: bool
    packages: list[str]
    accelerators: dict
    styles: dict[str, bool]

    def gpu_api(self) -> str | None:
        api = self.accelerators.get("GPU", {}).get("api", [])
        return api[0] if api else None


def capabilities(queries: list[str] | None = None, lmp: Path | None = None) -> Capabilities:
    exe = Path(lmp) if lmp else tools.lammps().require()
    q = queries or ["pair:lj/cut/coul/long", "pair:lj/cut/coul/long/gpu", "pair:lj/long/coul/long",
                    "kspace:pppm/disp", "pair:lj/charmm/coul/long", "pair:lj/charmm/coul/long/gpu", "kspace:pppm/gpu",
                    "fix:bond/react", "fix:external", "pair:mliap", "pair:mace", "dihedral:fourier/omp"]
    r = subprocess.run([*tools.module_cmd("molforge.core.engine.caps_worker"), str(exe), *q],
                       capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=120)
    if r.returncode != 0:
        if "No module named 'lammps'" in r.stderr:
            # a LAMMPS without its Python module for this Python (conda-forge's, which Tools Setup installs on Linux
            # and macOS, keeps it in its own environment's Python): the same facts from its help text
            h = subprocess.run([str(exe), "-h"], capture_output=True, encoding="utf-8", errors="replace", timeout=120)
            if h.returncode == 0 and "Installed packages" in h.stdout:
                return parse_help(h.stdout, q)
        raise RuntimeError(f"LAMMPS capability probe failed: {r.stderr[-800:]}")
    d = json.loads(r.stdout)
    c = Capabilities(d["version"], d["has_exceptions"], d["has_mpi"], d["packages"], d["accelerators"], d["styles"])
    if not (exe.parent.parent / "Python").is_dir():
        # the worker imported whichever LAMMPS Python module this Python finds, which need not be this binary's (a
        # LAMMPS built here, static, beside a conda environment's module, WSL 2026-12-22): the binary's own help
        # text decides when the two disagree
        h = subprocess.run([str(exe), "-h"], capture_output=True, encoding="utf-8", errors="replace", timeout=120)
        if h.returncode == 0 and "Installed packages" in h.stdout:
            hc = parse_help(h.stdout, q)
            if (hc.version, hc.packages) != (c.version, c.packages):
                return hc
    return c


_MONTHS = {m: i + 1 for i, m in enumerate(("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct",
                                           "Nov", "Dec"))}


def parse_help(text: str, queries: list[str]) -> Capabilities:
    """Capabilities from ``lmp -h``: the version line, MPI, the accelerator configuration, the installed packages and
    the style lists (a query ``kind:name`` is looked up under ``* <Kind> styles``)."""
    import re
    m = re.search(r"Massively Parallel Simulator - (\d+) (\w{3})\w* (\d{4})", text)
    version = int(f"{m.group(3)}{_MONTHS.get(m.group(2), 0):02d}{int(m.group(1)):02d}") if m else 0
    mpi = re.search(r"^MPI v[^\n]*", text, re.M)
    accel: dict[str, dict[str, list[str]]] = {}
    for pkg, what, val in re.findall(r"^(\S+) package (API|precision): (.+)$", text, re.M):
        accel.setdefault(pkg, {})[what.lower()] = [v.lower() for v in val.split()]

    def block(title: str) -> list[str]:
        """The whitespace-separated words after a heading line, up to the next heading or blank line after them."""
        lines = text.splitlines()
        for i, ln in enumerate(lines):
            if ln.strip().rstrip(":").lower() == title.lower():
                out, seen = [], False
                for nxt in lines[i + 1:]:
                    if nxt.startswith("* ") or (seen and not nxt.strip()):
                        break
                    if nxt.strip():
                        seen = True
                        out += nxt.split()
                return out
        return []

    styles = {}
    for q in queries:
        kind, name = q.split(":", 1)
        heading = {"kspace": "KSpace"}.get(kind, kind.capitalize())
        styles[q] = name in block(f"* {heading} styles")
    return Capabilities(version=version,
                        has_exceptions=version >= 20230208 or "-DLAMMPS_EXCEPTIONS" in text,   # always on since then
                        has_mpi=bool(mpi) and "STUBS" not in mpi.group(0),
                        packages=sorted(block("Installed packages")), accelerators=accel, styles=styles)


_VERSIONS: dict[str, str] = {}


def version_string(lmp: Path | None = None) -> str:
    """The local LAMMPS's version line from ``lmp -h`` (``29 Aug 2024 - Update 3``), or "" when it cannot be read.
    Cached per executable."""
    import re
    try:
        exe = Path(lmp) if lmp else tools.lammps().require()
    except Exception:
        return ""
    key = str(exe)
    if key not in _VERSIONS:
        try:
            r = subprocess.run([str(exe), "-h"], capture_output=True, encoding="utf-8", errors="replace", timeout=60)
            m = re.search(r"Large-scale Atomic/Molecular Massively Parallel Simulator - (.+)", r.stdout or "")
            _VERSIONS[key] = m.group(1).strip() if m else ""
        except (OSError, subprocess.SubprocessError):
            _VERSIONS[key] = ""
    return _VERSIONS[key]


def accel_args(accel: str, threads: int = 4, gpus: int = 1, gpu_neigh: bool = True) -> list[str]:
    """Suffix flags. GPU runs use ``-sf hybrid gpu omp`` so styles without a /gpu variant
    (bonded terms, fixes) still get OpenMP threads. ``gpu_neigh=False`` builds the neighbour lists on the CPU,
    which LAMMPS requires with a hybrid pair style (the solvation windows' soft-core pairs, ADR-0044)."""
    if accel == "gpu":
        return ["-sf", "hybrid", "gpu", "omp", "-pk", "gpu", str(gpus), *([] if gpu_neigh else ["neigh", "no"]),
                "-pk", "omp", str(threads)]
    if accel == "omp":
        return ["-sf", "omp", "-pk", "omp", str(threads)]
    return []


def _env(threads: int) -> dict:
    return {"OMP_NUM_THREADS": str(threads)}


@dataclass
class ValidationResult:
    ok: bool
    errors: list[str]
    warnings: list[str]
    log: Path


def validate(job_dir: Path, input_file: str = "in.protocol", accel: str = "cpu", threads: int = 1,
             timeout: float = 600) -> ValidationResult:
    """Dry run: LAMMPS parses the whole script and sets up every run/minimize with zero steps."""
    exe = tools.lammps().require()
    log = Path(job_dir) / "validate.log"
    cmd = [exe, "-skiprun", "-nocite", "-in", input_file, "-log", log.name, "-screen", "none", *accel_args(accel, threads)]
    before = {f.name for f in Path(job_dir).iterdir()}
    r = tools.run(cmd, cwd=job_dir, env=_env(threads), timeout=timeout)
    # -skiprun still carries out write_data, write_restart and the like at step 0: a final.data left by the dry run
    # would pass for the end of a run that later fails, so whatever the dry run wrote, besides its log, goes
    for f in Path(job_dir).iterdir():
        if f.name not in before and f.name != log.name and f.is_file():
            f.unlink(missing_ok=True)
    p = LogParser()
    text = log.read_text(encoding="utf-8", errors="replace") if log.exists() else ""
    for line in (text + "\n" + r.stdout + "\n" + r.stderr).splitlines():
        p.feed(line)
    errors, warnings = list(dict.fromkeys(p.errors)), list(dict.fromkeys(p.warnings))
    script = Path(job_dir) / input_file
    if script.exists():                       # MolForge's own static rules (ff/nonbonded.py)
        from ..ff.nonbonded import lint_script
        from ..ff.plugins import plugin_of_script
        text = script.read_text(encoding="utf-8", errors="replace")
        ffp = plugin_of_script(text, job_dir)          # edited styles against the force field's conventions
        for sev, msg in lint_script(text, ffp.conventions() if ffp else None, ffp.name if ffp else ""):
            (errors if sev == "error" else warnings).append("MolForge: " + msg)
    ok = r.returncode == 0 and not errors
    return ValidationResult(ok, errors, warnings, log)


@dataclass
class RunResult:
    returncode: int
    parser: LogParser
    log: Path
    wall_s: float
    cancelled: bool = False
    errors: list[str] = field(default_factory=list)


def run(job_dir: Path, input_file: str = "in.protocol", accel: str = "gpu", threads: int = 4,
        on_thermo: Callable[[ThermoBlock, list[float]], None] | None = None,
        on_line: Callable[[str], None] | None = None, cancel: Callable[[], bool] | None = None,
        gpu_neigh: bool = True, hermetic: bool = False) -> RunResult:
    """Run LAMMPS as a subprocess, streaming stdout through the log parser (live thermo). ``hermetic``: LAMMPS reads
    only the job folder's files (LAMMPS_POTENTIALS unset), as on a cluster that has none of this install's files."""
    exe = tools.lammps().require()
    log = Path(job_dir) / "log.lammps"
    # no -nocite: LAMMPS writes the BibTeX of the code the run used into the log, which core.citations reads
    cmd = [str(exe), "-in", input_file, "-log", log.name, *accel_args(accel, threads, gpu_neigh=gpu_neigh)]
    env = os.environ.copy()
    env.update(_env(threads))
    if hermetic:
        env.pop("LAMMPS_POTENTIALS", None)
    t0 = time.time()
    parser = LogParser()
    cancelled = False
    # a local run must not be cut short by the PC sleeping; the with block closes the pipe, and an exception in a
    # callback stops LAMMPS instead of leaving it running with nobody reading its output
    with tools.keep_awake(), subprocess.Popen(cmd, cwd=job_dir, env=env, stdout=subprocess.PIPE,
                                              stderr=subprocess.STDOUT, encoding="utf-8", errors="replace", bufsize=1) as proc:
        tools.full_speed(proc.pid)
        ended = threading.Event()

        def watch():                       # LAMMPS can print nothing for minutes (a long minimisation, a big thermo)
            while not ended.wait(0.5):
                if cancel():
                    proc.terminate()
                    return
        if cancel:
            threading.Thread(target=watch, daemon=True, name="lammps cancel").start()
        try:
            for line in proc.stdout:
                if on_line:
                    on_line(line.rstrip("\n"))
                blk = parser.feed(line)
                if blk is not None and on_thermo:
                    on_thermo(blk, blk.rows[-1])
                if cancel and cancel():
                    cancelled = True
                    proc.terminate()
                    break
        except BaseException:
            proc.kill()
            raise
        finally:
            proc.wait()
            ended.set()
    cancelled = cancelled or bool(proc.returncode and cancel and cancel())      # stopped by watch()
    return RunResult(proc.returncode, parser, log, time.time() - t0, cancelled, list(parser.errors))
