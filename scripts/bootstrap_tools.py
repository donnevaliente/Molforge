"""Bootstrap MolForge's project-local native tools into ./tools (ADR-0001).

Every download is checksum-verified, every archive is unpacked into its own
fresh directory, and nothing outside ./tools is modified (no PATH, no registry,
no system Python).

Usage (from the repo root, with the project venv):
    .venv\\Scripts\\python.exe scripts\\bootstrap_tools.py all
    .venv\\Scripts\\python.exe scripts\\bootstrap_tools.py pixi winlibs packmol xtb ambertools
    .venv\\Scripts\\python.exe scripts\\bootstrap_tools.py status
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tarfile
import urllib.request
import zipfile
from pathlib import Path

from molforge.core.home import isolate

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "tools"
DL = TOOLS / "_downloads"
SRC = TOOLS / "src"
BIN = TOOLS / "bin"
MANIFEST = TOOLS / "manifest.json"

# Pinned artefacts. sha256 values for pixi/WinLibs are the digests GitHub publishes for the release
# assets; AmberTools' is the one used by the conda-forge ambertools-feedstock recipe. Packmol's tag
# tarball has no published digest: it is pinned here after first download (trust-on-first-use) and
# recorded in tools/README.md.
ARTEFACTS = {
    "pixi": dict(
        version="0.84.2",
        url="https://github.com/prefix-dev/pixi/releases/download/v0.84.2/pixi-x86_64-pc-windows-msvc.zip",
        sha256="aa4f02efac31566176d639007e65a36740aa7b56c22673c44ecfd2611e7a6b2c",
        licence="BSD-3-Clause",
    ),
    "winlibs": dict(
        version="GCC 16.2.0 + MinGW-w64 14.0.0 (UCRT) r3",
        url=(
            "https://github.com/brechtsanders/winlibs_mingw/releases/download/"
            "16.2.0posix-23.1.3-14.0.0-ucrt-r3/winlibs-x86_64-posix-seh-gcc-16.2.0-mingw-w64ucrt-14.0.0-r3.zip"
        ),
        sha256="3c69305081e4a647144339a936244fcf7d3d9e558319e1ad7be2cd2886d4b6a1",
        licence="GPL-3.0-or-later with GCC Runtime Library Exception (toolchain); MinGW-w64 runtime: ZPL/public domain",
    ),
    "packmol": dict(
        version="21.2.3",
        url="https://github.com/m3g/packmol/archive/refs/tags/v21.2.3.tar.gz",
        sha256=None,  # TOFU, see pin_file below
        licence="MIT",
    ),
    "ambertools": dict(
        version="26.0 (rc7 source)",
        url="https://ambermd.org/downloads/ambertools26_rc7.tar.bz2",
        sha256="5d46eef3c2bb7d5bf9e8c0c38add34406ea67e3f0e4097ac9d11d8a544538c9c",
        licence="AmberTools: mixed GPL-3.0-or-later / LGPL-3.0-or-later / BSD / MIT (per component)",
    ),
    # Ketcher standalone (2D sketcher, Phase 3a.1), shown in Qt WebEngine. Pinned on first download
    # (2026-11-18); the licence file is taken from the same tag.
    "innosetup": dict(
        version="6.7.4",
        url="https://github.com/jrsoftware/issrc/releases/download/is-6_7_4/innosetup-6.7.4.exe",
        sha256="a549929319f9120716677c685535ca4671e4b937b5fdc87e2585f32d8eb30e8c",   # GitHub's published digest
        licence="Inno Setup License (free, including commercial use)",
    ),
    "ketcher": dict(
        version="3.18.0",
        url="https://github.com/epam/ketcher/releases/download/v3.18.0/ketcher-standalone-3.18.0.zip",
        sha256="484e7f10a0e74808ae5f43f0e6448db6f4d884bdd2189aa271108474167a3e7e",
        licence="Apache-2.0",
        licence_url="https://raw.githubusercontent.com/epam/ketcher/v3.18.0/LICENSE",
    ),
}
PIN_FILE = TOOLS / "pins.json"


# one place for the pins the installed app uses too (core/toolsetup.py)
sys.path.insert(0, str(ROOT / "src"))
from molforge.core.toolsetup import KETCHER as _K  # noqa: E402
from molforge.core.toolsetup import PIXI as _P  # noqa: E402

ARTEFACTS["pixi"].update(version=_P["version"], url=_P["url"], sha256=_P["sha256"])
ARTEFACTS["ketcher"].update(version=_K["version"], url=_K["url"], sha256=_K["sha256"], licence_url=_K["licence_url"])


# --------------------------------------------------------------------------- helpers
def log(msg: str) -> None:
    print(f"[bootstrap] {msg}", flush=True)


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}


def save_json(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, sort_keys=True), encoding="utf-8")


def download(name: str) -> Path:
    art = ARTEFACTS[name]
    DL.mkdir(parents=True, exist_ok=True)
    dest = DL / Path(art["url"]).name
    expected = art["sha256"] or load_json(PIN_FILE).get(name)
    if dest.exists() and expected and sha256_of(dest) == expected:
        log(f"{name}: cached download verified")
        return dest
    log(f"{name}: downloading {art['url']}")
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(art["url"], headers={"User-Agent": "molforge-bootstrap"})
    with urllib.request.urlopen(req, timeout=120) as r, tmp.open("wb") as f:
        total = int(r.headers.get("Content-Length") or 0)
        done = 0
        while chunk := r.read(1 << 20):
            f.write(chunk)
            done += len(chunk)
            if total and done % (25 << 20) < (1 << 20):
                log(f"{name}: {done >> 20}/{total >> 20} MiB")
    digest = sha256_of(tmp)
    if expected and digest != expected:
        tmp.unlink()
        raise SystemExit(f"{name}: SHA-256 mismatch! expected {expected}, got {digest}")
    if not expected:
        pins = load_json(PIN_FILE)
        pins[name] = digest
        save_json(PIN_FILE, pins)
        log(f"{name}: no published digest; pinned sha256 {digest} (trust-on-first-use)")
    tmp.replace(dest)
    log(f"{name}: sha256 OK {digest}")
    return dest


def fresh_dir(path: Path) -> Path:
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True)
    return path


def extract(archive: Path, dest: Path, member_filter=None) -> Path:
    fresh_dir(dest)
    log(f"extracting {archive.name} -> {dest.relative_to(ROOT)}")
    if archive.suffix == ".zip":
        with zipfile.ZipFile(archive) as z:
            for m in z.infolist():
                target = (dest / m.filename).resolve()
                if not str(target).startswith(str(dest.resolve())):
                    raise SystemExit(f"unsafe path in archive: {m.filename}")
            z.extractall(dest)
    else:
        with tarfile.open(archive) as t:
            members = [m for m in t.getmembers() if member_filter is None or member_filter(m.name)]
            t.extractall(dest, members=members, filter="data")
    return dest


def record(name: str, **info) -> None:
    man = load_json(MANIFEST)
    man[name] = {**man.get(name, {}), **info}
    save_json(MANIFEST, man)


def winlibs_env() -> dict:
    gcc_bin = TOOLS / "winlibs" / "mingw64" / "bin"
    if not (gcc_bin / "gfortran.exe").exists():
        raise SystemExit("WinLibs not installed: run `bootstrap_tools.py winlibs` first")
    env = os.environ.copy()
    env["PATH"] = str(gcc_bin) + os.pathsep + env["PATH"]  # child processes only
    return env


def run(cmd, cwd=None, env=None) -> subprocess.CompletedProcess:
    cmd = list(cmd)
    if env is not None and not Path(str(cmd[0])).is_absolute():
        # Windows CreateProcess resolves bare names on the *parent* PATH, so resolve on the child's.
        found = shutil.which(str(cmd[0]), path=env.get("PATH"))
        if found:
            cmd[0] = found
    log("$ " + " ".join(map(str, cmd)))
    r = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)
    if r.returncode != 0:
        sys.stdout.write(r.stdout[-4000:])
        sys.stderr.write(r.stderr[-4000:])
        raise SystemExit(f"command failed ({r.returncode}): {cmd[0]}")
    return r


# --------------------------------------------------------------------------- stages
def stage_pixi() -> None:
    z = download("pixi")
    d = extract(z, TOOLS / "pixi")
    exe = d / "pixi.exe"
    v = run([exe, "--version"]).stdout.strip()
    record("pixi", version=v, path=str(exe.relative_to(ROOT)), licence=ARTEFACTS["pixi"]["licence"])
    log(f"pixi OK: {v}")


def stage_winlibs() -> None:
    z = download("winlibs")
    extract(z, TOOLS / "winlibs")
    env = winlibs_env()
    v = run(["gfortran", "--version"], env=env).stdout.splitlines()[0]
    record("winlibs", version=v, path="tools/winlibs/mingw64/bin", licence=ARTEFACTS["winlibs"]["licence"])
    log(f"WinLibs OK: {v}")


MACOS_MIN = "15.0"     # the macOS package's floor (user, 2026-12-22): PySide6 6.11's bindings need 15.0


def stage_packmol() -> None:
    tgz = download("packmol")
    d = extract(tgz, SRC / "packmol")
    srcdir = next(p for p in d.iterdir() if p.is_dir())
    # Packmol's Makefile defaults to -march=native, which tied the shipped binary to the build machine's CPU (AVX2 and
    # FMA here; 2026-12-21): the generic target of the compiler instead, so it runs on any x86-64 (or arm64) CPU
    flags = "-O3 -funroll-loops"
    if os.name == "nt":
        env = winlibs_env()
        run(["mingw32-make", "FORTRAN=gfortran", f"FLAGS={flags}"], cwd=srcdir, env=env)
    else:
        # Linux, macOS (roadmap 6.8): GCC's runtime linked in statically, so the one file runs without libgfortran
        fc = os.environ.get("FC") or shutil.which("gfortran") or "gfortran"
        static = " -static-libgfortran -static-libgcc"
        if sys.platform == "darwin":
            # Apple's linker has no -static-libquadmath: GCC's own archive is named instead, and dylibs nothing uses
            # (the driver still adds -lquadmath) are dropped, so the binary needs only the system's libraries
            qm = subprocess.run([fc, "-print-file-name=libquadmath.a"], capture_output=True, text=True).stdout.strip()
            if not Path(qm).is_file():
                raise SystemExit(f"{fc} has no libquadmath.a ({qm!r}): Packmol would need GCC's dylibs at run time")
            static += f" {qm} -Wl,-dead_strip_dylibs"
        else:
            static += " -static-libquadmath"
        env = dict(os.environ)
        if sys.platform == "darwin":
            # the compiler targets the macOS it runs on unless told (the CI runner's 26.0, 2026-12-22): the app's floor
            env["MACOSX_DEPLOYMENT_TARGET"] = MACOS_MIN
        run(["make", f"FORTRAN={fc}", f"FLAGS={flags}{static}"], cwd=srcdir, env=env)
    exe = srcdir / "packmol.exe"
    if not exe.exists():
        exe = srcdir / "packmol"
    BIN.mkdir(parents=True, exist_ok=True)
    out = BIN / ("packmol.exe" if os.name == "nt" else "packmol")
    shutil.copy2(exe, out)
    if sys.platform == "darwin":                 # the app bundles this file: it must not need Homebrew's GCC
        libs = subprocess.run(["otool", "-L", str(out)], capture_output=True, text=True).stdout.splitlines()[1:]
        foreign = [ln.split()[0] for ln in libs if ln.strip() and not ln.split()[0].startswith(("/usr/lib/",
                                                                                              "/System/"))]
        if foreign:
            raise SystemExit(f"Packmol links libraries a Mac without GCC lacks: {', '.join(foreign)}")
    # MinGW runtime DLLs next to the exe so it runs without WinLibs on PATH
    for dll in ("libgfortran-5.dll", "libgcc_s_seh-1.dll", "libquadmath-0.dll", "libwinpthread-1.dll", "libgomp-1.dll"):
        p = TOOLS / "winlibs" / "mingw64" / "bin" / dll
        if os.name == "nt" and p.exists():
            shutil.copy2(p, BIN / dll)
    record("packmol", version=ARTEFACTS["packmol"]["version"], path=f"tools/bin/{out.name}", flags=flags,
           licence="MIT", sha256_source=load_json(PIN_FILE).get("packmol"))
    log(f"Packmol built: tools/bin/{out.name}")


# The pixi manifest is tools/pixi.toml (tracked, with tools/pixi.lock); the stages below install from it and no
# longer rewrite it (a second copy here once lagged behind it).


def _pixi_env() -> dict:
    """This process's environment without the variables the uv venv's launcher sets for its children (PYTHONHOME,
    PYTHONPATH): with them, a package pixi builds from source (antlr4-python3-runtime, a hydra dependency of
    fairchem-core) ran conda's Python on the uv Python's standard library and failed (2026-12-19)."""
    env = os.environ.copy()
    for k in ("PYTHONHOME", "PYTHONPATH", "UV_INTERNAL__PYTHONHOME", "PYTHONEXECUTABLE", "__PYVENV_LAUNCHER__",
              "VIRTUAL_ENV"):
        env.pop(k, None)
    return env


def stage_xtb() -> None:
    pixi = TOOLS / "pixi" / "pixi.exe"
    if not pixi.exists():
        raise SystemExit("pixi not installed: run `bootstrap_tools.py pixi` first")
    manifest = TOOLS / "pixi.toml"
    env = _pixi_env()
    env["PIXI_HOME"] = str(TOOLS / "pixi" / "home")  # keep pixi's own state inside tools/
    env["PIXI_CACHE_DIR"] = str(TOOLS / "pixi" / "cache")
    run([pixi, "install", "--manifest-path", manifest], env=env)
    xtb = TOOLS / ".pixi" / "envs" / "default" / "Library" / "bin" / "xtb.exe"
    if not xtb.exists():
        cands = list((TOOLS / ".pixi").rglob("xtb.exe"))
        if not cands:
            raise SystemExit("xtb.exe not found after pixi install")
        xtb = cands[0]
    v = run([xtb, "--version"]).stdout
    line = next((l for l in v.splitlines() if "version" in l.lower()), v.strip()[:80])
    record("xtb", version=line.strip(), path=str(xtb.relative_to(ROOT)), licence="LGPL-3.0-or-later")
    log(f"xtb OK: {line.strip()}")


def stage_foyer() -> None:
    """foyer 1.3.0 (MIT) with gmso and OpenMM from conda-forge, in the pixi environment ``foyer`` (about 1.6 GB). Its
    OPLS-AA file comes from GROMACS (LGPL-2.1-or-later); it is installed with foyer, never bundled (ADR-0022 §5)."""
    pixi = TOOLS / "pixi" / "pixi.exe"
    if not pixi.exists():
        raise SystemExit("pixi not installed: run `bootstrap_tools.py pixi` first")
    manifest = TOOLS / "pixi.toml"
    env = _pixi_env()
    env["PIXI_HOME"] = str(TOOLS / "pixi" / "home")
    env["PIXI_CACHE_DIR"] = str(TOOLS / "pixi" / "cache")
    run([pixi, "install", "--manifest-path", manifest, "-e", "foyer"], env=env)
    py = TOOLS / ".pixi" / "envs" / "foyer" / "python.exe"
    if not py.exists():
        raise SystemExit("foyer's python not found after pixi install")
    v = run([py, "-I", "-c", "import foyer, openmm; print(foyer.__version__, openmm.__version__)"], env=_pixi_env()).stdout.split()
    record("foyer", version=f"foyer {v[0]}, OpenMM {v[1]}", path=str(py.relative_to(ROOT)),
           licence="foyer MIT; OpenMM MIT/LGPL; oplsaa.xml from GROMACS (LGPL-2.1-or-later)")
    log(f"foyer OK: {' '.join(v)}")


def stage_mace() -> None:
    """torch 2.7.1 (CUDA 12.6) and mace-torch 0.3.17 (MIT) in the pixi environment ``mace`` (about 5.8 GB), for local
    ASE runs of ML potentials (ADR-0022 step 5). No model is downloaded here: foundation models are downloaded on
    request with their licence shown (core/potentials/library.py)."""
    pixi = TOOLS / "pixi" / "pixi.exe"
    if not pixi.exists():
        raise SystemExit("pixi not installed: run `bootstrap_tools.py pixi` first")
    manifest = TOOLS / "pixi.toml"
    env = _pixi_env()
    env["PIXI_HOME"] = str(TOOLS / "pixi" / "home")
    env["PIXI_CACHE_DIR"] = str(TOOLS / "pixi" / "cache")
    run([pixi, "install", "--manifest-path", manifest, "-e", "mace"], env=env)
    py = TOOLS / ".pixi" / "envs" / "mace" / "python.exe"
    if not py.exists():
        raise SystemExit("the MACE environment's python not found after pixi install")
    v = run([py, "-I", "-c", "import torch, mace, e3nn; print(torch.__version__, mace.__version__, e3nn.__version__, "
                       "torch.cuda.is_available())"], env=_pixi_env()).stdout.split()
    record("mace", version=f"torch {v[0]}, mace-torch {v[1]}, e3nn {v[2]}; CUDA {v[3]}", path=str(py.relative_to(ROOT)),
           licence="mace-torch MIT; torch BSD-3; e3nn MIT")
    log(f"MACE OK: {' '.join(v)}")


LAMMPS_COMMIT = "098ffdefa525cabc82272925de02e9884f58c657"     # LAMMPS stable, 2026-10-29 (ADR-0022 step 3)
LAMMPS_RAW = f"https://raw.githubusercontent.com/lammps/lammps/{LAMMPS_COMMIT}/tools/msi2lmp"
PCFF_DATA = {"pcff.frc": "e9c9da613d663c9613fba7823839c71cd07b8679363f629d8ad83c1b1349fd4c",
             "compass_published.frc": "28156c9c95346a9efde17d0ae0aff8053410e1de86b05f8d284ef781c0bbadfe",
             "pcff_templates.dat": "dbde1d51aae2ce3a38d6bcb3e70c2c4ca2116a69904ea8c1b8ede58f06a60093"}
MSI2LMP_SRC = ["CheckLists.c", "Forcefield.h", "GetParameters.c", "InitializeItems.c", "MakeLists.c", "ReadCarFile.c",
               "ReadFrcFile.c", "ReadMdfFile.c", "SearchAndFill.c", "WriteDataFile.c", "msi2lmp.c", "msi2lmp.h"]
MSI2LMP_TESTS = [f"{m}-{c}.{e}" for m in ("ethane", "benzene", "naphthalene") for c in ("class2a", "class2b")
                 for e in ("car", "mdf")] + [f"{m}-class2b.{e}" for m in ("water", "h2-h2o", "hap_crystal")
                                             for e in ("car", "mdf")] + ["hydrogen-class2a.car", "hydrogen-class2a.mdf"]


def _fetch(url: str, dest: Path, sha: str | None = None) -> None:
    import hashlib
    import urllib.request
    with urllib.request.urlopen(url, timeout=60) as r:          # pinned https URLs
        raw = r.read()
    if sha and hashlib.sha256(raw).hexdigest() != sha:
        raise SystemExit(f"{url}: sha256 {hashlib.sha256(raw).hexdigest()} is not the pinned {sha}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(raw)


def stage_fairchem() -> None:
    """torch 2.13.0 (CUDA 13.0) and fairchem-core 2.27.0 (MIT) in the pixi environment ``fairchem``, for local ASE runs
    of UMA and other fairchem models (ADR-0050 step A2). No checkpoint is downloaded: UMA's weights are gated on Hugging
    Face (FAIR Chemistry License v1), so the user downloads them and imports the file."""
    pixi = TOOLS / "pixi" / "pixi.exe"
    if not pixi.exists():
        raise SystemExit("pixi not installed: run `bootstrap_tools.py pixi` first")
    manifest = TOOLS / "pixi.toml"
    env = _pixi_env()
    env["PIXI_HOME"] = str(TOOLS / "pixi" / "home")
    env["PIXI_CACHE_DIR"] = str(TOOLS / "pixi" / "cache")
    run([pixi, "install", "--manifest-path", manifest, "-e", "fairchem"], env=env)
    py = TOOLS / ".pixi" / "envs" / "fairchem" / "python.exe"
    if not py.exists():
        raise SystemExit("the fairchem environment's python not found after pixi install")
    v = run([py, "-I", "-c", "import importlib.metadata as m, torch; import fairchem.core; print(torch.__version__, "
                       "m.version('fairchem-core'), torch.cuda.is_available(), m.version('fairchem-lammps'))"],
            env=_pixi_env()).stdout.split()
    record("fairchem", version=f"torch {v[0]}, fairchem-core {v[1]}, fairchem-lammps {v[3]}; CUDA {v[2]}",
           path=str(py.relative_to(ROOT)), licence="fairchem-core MIT; torch BSD-3; fairchem-lammps GPL-2.0 (run, never imported)")
    log(f"fairchem OK: {' '.join(v)}")


def stage_pcff() -> None:
    """PCFF/COMPASS data and the msi2lmp reference (ADR-0022 step 3), from LAMMPS at a pinned commit:
    tools/frc/ (pcff.frc, compass_published.frc, pcff_templates.dat, sha256-checked), and msi2lmp built from its
    sources with WinLibs gcc (GPL-2.0, a separate program, never linked), with the class II test molecules."""
    readme = DL / f"lammps-msi2lmp-{LAMMPS_COMMIT}" / "frc_files" / "README"
    _fetch(f"{LAMMPS_RAW}/frc_files/README", readme)
    log("terms of the force-field files (LAMMPS tools/msi2lmp/frc_files/README):")
    log(readme.read_text(encoding="utf-8").strip())
    for name, sha in PCFF_DATA.items():
        _fetch(f"{LAMMPS_RAW}/frc_files/{name}", TOOLS / "frc" / name, sha)
    base = DL / f"lammps-msi2lmp-{LAMMPS_COMMIT}"
    for f in MSI2LMP_SRC:
        _fetch(f"{LAMMPS_RAW}/src/{f}", base / "src" / f)
    for f in MSI2LMP_TESTS:
        _fetch(f"{LAMMPS_RAW}/test/{f}", base / "test" / f)
    gcc = TOOLS / "winlibs" / "mingw64" / "bin" / "gcc.exe"
    if not gcc.exists():
        raise SystemExit("WinLibs gcc not installed: run `bootstrap_tools.py winlibs` first")
    out = TOOLS / "msi2lmp" / "msi2lmp.exe"
    out.parent.mkdir(parents=True, exist_ok=True)
    run([gcc, "-O2", "-std=c99", "-D_DEFAULT_SOURCE", "-o", out, *sorted((base / "src").glob("*.c")), "-lm"],
        env=winlibs_env())
    record("pcff", version=f"LAMMPS {LAMMPS_COMMIT[:7]}", path=str((TOOLS / "frc").relative_to(ROOT)),
           licence="frc_files README: openly available files in the public domain (not individually attributed)")
    record("msi2lmp", version=f"LAMMPS {LAMMPS_COMMIT[:7]}", path=str(out.relative_to(ROOT)), licence="GPL-2.0")
    log(f"pcff data and msi2lmp OK: {out}")


def _amber_filter(name: str) -> bool:
    keep = (
        "/AmberTools/src/antechamber/",
        "/dat/antechamber/",
        "/dat/leap/parm/gaff",
        "/AmberTools/src/cifparse/",
        "/AmberTools/src/etc/resp.F",
        "/AmberTools/src/etc/lapack.F",
        "/AmberTools/src/etc/limits.h",
        "/LICENSE",
        "/AmberTools/LICENSE",
        "/README",
    )
    return any(k in "/" + name for k in keep) or name.count("/") <= 1


def stage_ambertools_source() -> Path:
    tb = download("ambertools")
    d = extract(tb, SRC / "ambertools", member_filter=_amber_filter)
    record("ambertools-source", version=ARTEFACTS["ambertools"]["version"],
           path=str(d.relative_to(ROOT)), licence=ARTEFACTS["ambertools"]["licence"])
    return d


CIF_STUB = """\
/* MolForge native-Windows build of antechamber: mmCIF input is not supported (no flex/bison).
   These stubs replace the generated cifparse lexer/parser so the rest of antechamber links. */
#include <stdio.h>
FILE *cifpin = NULL;
int cifpparse(void) {
    fprintf(stderr, "antechamber (MolForge build): mmCIF input is not supported\\n");
    return 1;
}
"""


def stage_antechamber() -> None:
    """Native build of the AmberTools typing subset (ADR-0001 amendment).

    Builds antechamber, atomtype, bondtype, parmchk2 with WinLibs gcc into tools/amber (= AMBERHOME),
    plus dat/antechamber and the GAFF/GAFF2 parameter files. No sqm (AM1-BCC) and no mmCIF input.
    """
    roots = list((SRC / "ambertools").glob("ambertools*_src"))
    if not roots:
        raise SystemExit("AmberTools source missing: run `bootstrap_tools.py ambertools-source` first")
    s = roots[0]
    ac = s / "AmberTools" / "src" / "antechamber"
    cif = s / "AmberTools" / "src" / "cifparse"
    env = winlibs_env()
    amber = fresh_dir(TOOLS / "amber")
    build = fresh_dir(TOOLS / "amber" / "_build")
    (build / "cifstub.c").write_text(CIF_STUB, encoding="utf-8")
    cc = ["gcc", "-O2", "-w"]
    run(cc + ["-c", ac / "eprintf.c", "-o", build / "eprintf.o"], env=env)
    run(cc + [f"-I{cif}", "-c", cif / "cifparse.c", "-o", build / "cifparse.o"], env=env)
    run(cc + ["-c", build / "cifstub.c", "-o", build / "cifstub.o"], env=env)
    (amber / "bin").mkdir()
    progs = {
        "antechamber": [ac / "antechamber.c", build / "cifparse.o", build / "cifstub.o"],
        "atomtype": [ac / "atomtype.c"],
        "parmchk2": [ac / "parmchk2.c"],
        "bondtype": [ac / "bondtype.c", ac / "ncsu-penalties.c"],
        "respgen": [ac / "respgen.c"],      # two-stage RESP inputs (Phase 2)
        "espgen": [ac / "espgen.c"],        # reference for the ESP file layout MolForge writes
    }
    for name, srcs in progs.items():
        run(cc + [f"-I{cif}", f"-I{ac}", *srcs, build / "eprintf.o", "-lm",
                  "-o", amber / "bin" / f"{name}.exe"], env=env)
    shutil.copytree(s / "dat" / "antechamber", amber / "dat" / "antechamber")
    parm = amber / "dat" / "leap" / "parm"
    parm.mkdir(parents=True)
    for f in (s / "dat" / "leap" / "parm").glob("gaff*.dat"):
        shutil.copy2(f, parm / f.name)
    for lic in ("LICENSE", "README"):
        for cand in (s / lic, s / "AmberTools" / lic):
            if cand.exists():
                shutil.copy2(cand, amber / f"{cand.parent.name}_{lic}")
    shutil.rmtree(build)
    # smoke test: ethylamine N must be n8 under GAFF2 (the ADR-0001 pass criterion)
    test = fresh_dir(TOOLS / "amber" / "_selftest")
    (test / "eta.mol").write_text(_ETA_MOL, encoding="utf-8")
    tenv = os.environ.copy()
    tenv["AMBERHOME"] = amber.as_posix()
    run([amber / "bin" / "antechamber.exe", "-i", "eta.mol", "-fi", "mdl", "-o", "eta.mol2", "-fo", "mol2",
         "-at", "gaff2", "-an", "no", "-dr", "no"], cwd=test, env=tenv)
    mol2 = (test / "eta.mol2").read_text()
    if " n8 " not in mol2:
        raise SystemExit("antechamber self-test FAILED: ethylamine N is not typed n8")
    shutil.rmtree(test)
    record("antechamber", version="AmberTools 26.0 (rc7) antechamber/atomtype/bondtype/parmchk2, native MinGW",
           path="tools/amber (AMBERHOME)", licence=ARTEFACTS["ambertools"]["licence"],
           notes="no sqm/AM1-BCC, no mmCIF input; self-test ethylamine -> n8 passed")
    log("antechamber OK (self-test: ethylamine N -> n8)")


RESP_LIMITS = """c     MolForge: maxq lowered from 20000 (AmberTools limits.h) to 2000 so the static COMMON arrays
c     (4 x maxq^2 doubles, ~12.8 GB at 20000) fit a Windows executable image; 2000 atoms is far
c     beyond RESP's use on monomers and capped fragments.
      parameter (maxq   = 2000)
      parameter (maxlgr = 400)
      parameter (maxmol = 100)
"""


def stage_resp() -> None:
    """AmberTools ``resp`` (src/etc/resp.F + lapack.F) with WinLibs gfortran, -O0 as AmberTools' CMake
    applies NO_OPT_FFLAGS to it. Self-test: an unrestrained fit recovers known point charges exactly."""
    roots = list((SRC / "ambertools").glob("ambertools*_src"))
    if not roots:
        raise SystemExit("AmberTools source missing: run `bootstrap_tools.py ambertools-source` first")
    etc = roots[0] / "AmberTools" / "src" / "etc"
    env = winlibs_env()
    build = fresh_dir(TOOLS / "build" / "resp")
    for f in ("resp.F", "lapack.F"):
        shutil.copy2(etc / f, build / f)
    (build / "limits.h").write_text(RESP_LIMITS, encoding="ascii")   # same dir as resp.F: found first by #include
    (TOOLS / "amber" / "bin").mkdir(parents=True, exist_ok=True)
    run(["gfortran", "-O0", "-std=legacy", "-cpp", "resp.F", "lapack.F", "-static", "-o",
         TOOLS / "amber" / "bin" / "resp.exe"], cwd=build, env=env)
    # self-test: water-like charges (-0.8, +0.4, +0.4); V on two shells; qwt = 0 -> exact recovery
    import math
    test = fresh_dir(TOOLS / "build" / "resp_selftest")
    bohr = 0.529177249
    atoms = [(8, 0.0, 0.0, 0.1173), (1, 0.0, 0.7572, -0.4692), (1, 0.0, -0.7572, -0.4692)]
    q = (-0.8, 0.4, 0.4)
    pts = []
    for rad in (2.5, 3.5):
        for i in range(60):
            ph = math.acos(1 - 2 * (i + 0.5) / 60)
            th = math.pi * (1 + 5 ** 0.5) * (i + 0.5)
            pts.append((rad * math.cos(th) * math.sin(ph), rad * math.sin(th) * math.sin(ph), rad * math.cos(ph)))
    lines = [f"{3:5d}{len(pts):5d}{0:5d}"]
    lines += [f"{x / bohr:32.7E}{y / bohr:16.7E}{z / bohr:16.7E}" for _z, x, y, z in atoms]
    for x, y, z in pts:
        v = sum(qi / (math.dist((x, y, z), a[1:]) / bohr) for qi, a in zip(q, atoms))
        lines.append(f"{v:16.7E}{x / bohr:16.7E}{y / bohr:16.7E}{z / bohr:16.7E}")
    (test / "t.esp").write_text("\n".join(lines) + "\n", encoding="ascii")
    (test / "t.in").write_text("selftest\n &cntrl\n nmol = 1,\n ihfree = 1,\n qwt = 0.0,\n &end\n    1.0\n"
                               "selftest\n    0    3\n    8    0\n    1    0\n    1    2\n\n", encoding="ascii")
    run([TOOLS / "amber" / "bin" / "resp.exe", "-O", "-i", "t.in", "-o", "t.out", "-t", "t.chg", "-e", "t.esp"],
        cwd=test, env=env)
    got = [float(x) for x in (test / "t.chg").read_text().split()]
    if max(abs(a - b) for a, b in zip(got, q)) > 1e-4:
        raise SystemExit(f"resp self-test FAILED: recovered {got}, expected {q}")
    shutil.rmtree(test)
    record("resp", version="AmberTools 26.0 (rc7) resp.F, native MinGW gfortran -O0, maxq=2000",
           path="tools/amber/bin/resp.exe", licence=ARTEFACTS["ambertools"]["licence"],
           notes=f"self-test recovered {got} for (-0.8, 0.4, 0.4)")
    log("resp OK (self-test: exact recovery of known charges)")


# ethylamine with explicit H (MDL molfile), used for the antechamber self-test
_ETA_MOL = """eta
     RDKit          3D

 10  9  0  0  0  0  0  0  0  0999 V2000
    1.0450    0.4750   -0.0220 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.0880   -0.5240   -0.1750 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.3760    0.1450   -0.0510 N   0  0  0  0  0  0  0  0  0  0  0  0
    2.0100   -0.0310   -0.1240 H   0  0  0  0  0  0  0  0  0  0  0  0
    0.9910    1.2570   -0.7870 H   0  0  0  0  0  0  0  0  0  0  0  0
    1.0200    0.9570    0.9620 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.0030   -1.3040    0.5890 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.0240   -1.0070   -1.1560 H   0  0  0  0  0  0  0  0  0  0  0  0
   -2.1230   -0.5460   -0.1040 H   0  0  0  0  0  0  0  0  0  0  0  0
   -1.4520    0.5780    0.8690 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
  1  4  1  0
  1  5  1  0
  1  6  1  0
  2  7  1  0
  2  8  1  0
  3  9  1  0
  3 10  1  0
M  END
"""


def stage_ketcher() -> None:
    art = ARTEFACTS["ketcher"]
    z = download("ketcher")
    dest = extract(z, TOOLS / "ketcher" / art["version"])
    req = urllib.request.Request(art["licence_url"], headers={"User-Agent": "molforge-bootstrap"})
    with urllib.request.urlopen(req, timeout=60) as r:
        (dest / "LICENSE").write_bytes(r.read())
    if not (dest / "index.html").exists():
        raise SystemExit("ketcher: index.html missing from the standalone build")
    record("ketcher", version=art["version"], licence=art["licence"], path=str(dest.relative_to(ROOT)),
           sha256=art["sha256"])
    log(f"ketcher {art['version']}: {dest.relative_to(ROOT)}")


def stage_innosetup() -> None:
    """Inno Setup 6.7.4, which compiles MolForge's Windows installer (scripts/build_installer.py). Its setup is run
    per-user and silently into tools/innosetup (user, 2026-11-28: this leaves one uninstall entry under the user's
    account, an exception to "nothing outside tools/")."""
    exe = download("innosetup")
    dest = TOOLS / "innosetup"
    run([exe, "/VERYSILENT", "/SUPPRESSMSGBOXES", "/NORESTART", "/CURRENTUSER", "/NOICONS", f"/DIR={dest}",
         f"/LOG={TOOLS / 'innosetup-install.log'}"])
    iscc = dest / "ISCC.exe"
    if not iscc.exists():
        raise SystemExit(f"Inno Setup: {iscc} missing after the install (see tools/innosetup-install.log)")
    record("innosetup", version=ARTEFACTS["innosetup"]["version"], path=str(iscc.relative_to(ROOT)),
           licence=ARTEFACTS["innosetup"]["licence"], sha256=ARTEFACTS["innosetup"]["sha256"])
    log(f"Inno Setup {ARTEFACTS['innosetup']['version']}: {iscc.relative_to(ROOT)}")


def stage_openbabel() -> None:
    """Open Babel 3.1.1 (GPL-2.0) from conda-forge in the pixi environment ``openbabel`` (pinned by pixi.lock): the Open
    Babel worker runs in it (ADR-0016; Phase 5.5)."""
    exe = TOOLS / "pixi" / "pixi.exe"
    run([exe, "install", "--manifest-path", TOOLS / "pixi.toml", "-e", "openbabel"])
    py = TOOLS / ".pixi" / "envs" / "openbabel" / "python.exe"
    v = run([py, "-c", "from openbabel import openbabel as ob; print(ob.OBReleaseVersion())"]).stdout.strip()
    record("openbabel", version=f"Open Babel {v}", path=str(py.relative_to(ROOT)), licence="GPL-2.0")
    log(f"Open Babel {v}: {py.relative_to(ROOT)}")


def stage_status() -> None:
    man = load_json(MANIFEST)
    if not man:
        log("nothing installed yet")
    for k, v in sorted(man.items()):
        log(f"{k:18s} {v.get('version','?')}  [{v.get('licence','?')}]  {v.get('path','')}")


STAGES = {
    "pixi": stage_pixi,
    "winlibs": stage_winlibs,
    "packmol": stage_packmol,
    "xtb": stage_xtb,
    "foyer": stage_foyer,
    "mace": stage_mace,
    "fairchem": stage_fairchem,
    "pcff": stage_pcff,
    "ambertools-source": stage_ambertools_source,
    "antechamber": stage_antechamber,
    "resp": stage_resp,
    "ketcher": stage_ketcher,
    "openbabel": stage_openbabel,
    "innosetup": stage_innosetup,
    "status": stage_status,
}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stages", nargs="+", choices=[*STAGES, "all"])
    args = ap.parse_args()
    order = (["pixi", "winlibs", "packmol", "xtb", "ambertools-source", "antechamber", "resp", "ketcher",
              "openbabel"]
             if "all" in args.stages else args.stages)
    for s in order:
        STAGES[s]()


if __name__ == "__main__":
    main()
