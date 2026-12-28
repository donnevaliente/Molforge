"""The external programs MolForge runs, and how the installed app gets them (Phase 5.5; user decisions 2026-11-27/28).

Nothing under the GPL or LGPL ships inside the installer. Each program is one of:

==============  ===========================================================================================
bundled         in the installer: permissively licensed (Packmol, MIT, with the GCC runtime DLLs it needs, which the
                GCC Runtime Library Exception lets anyone ship)
pixi            a conda-forge environment made by pixi from the ``pixi.toml`` and ``pixi.lock`` shipped with the app:
                every package pinned by version and sha256 in the lock file (xtb, Open Babel, MACE, foyer; on Linux
                and macOS also the AmberTools programs and LAMMPS, roadmap 6.8, user 2026-12-21)
download        a pinned upstream file, checked against its sha256 (Ketcher; pixi itself)
pack            a MolForge-built archive of upstream programs, sha256-pinned here, with its build record and a pinned
                link to the source it was built from (the AmberTools programs on Windows)
external        found where the user installed it, with a link to the official installer (ORCA; LAMMPS on Windows)
build           compiled on this computer from a pinned upstream source, with compilers from a pinned pixi
                environment (LAMMPS with REACTION and FEP, on Linux and macOS)
==============  ===========================================================================================

``items()`` lists them, ``install(id, report, cancelled)`` installs one into ``tools.tools_dir()``.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import urllib.request
import zipfile
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

from . import tools

# Pinned upstream files (the same pins as scripts/bootstrap_tools.py, which imports them from here)
_PIXI_URL = "https://github.com/prefix-dev/pixi/releases/download/v0.84.2/"
PIXI_FILES = {   # per platform: the release file and its sha256 (from the release's .sha256 files, 2026-12-21)
    "win-64": ("pixi-x86_64-pc-windows-msvc.zip", "aa4f02efac31566176d639007e65a36740aa7b56c22673c44ecfd2611e7a6b2c"),
    "linux-64": ("pixi-x86_64-unknown-linux-musl.tar.gz",
                 "6d2a576bde0a7b26533a068fec0aea6e4ee21c36668efc1dc73fce90110906ae"),
    "osx-arm64": ("pixi-aarch64-apple-darwin.tar.gz", "039d4b48c7e17bc62a36faa2af1b13d0d187f5dd6e8fea17e0587302438df6e6"),
}


def platform_key() -> str:
    """This machine as a conda platform name (the ones pixi.toml lists)."""
    import platform
    m = platform.machine().lower()
    if sys.platform == "win32":
        return "win-64"
    if sys.platform == "darwin":
        return "osx-arm64" if m in ("arm64", "aarch64") else "osx-64"
    return "linux-aarch64" if m in ("arm64", "aarch64") else "linux-64"


def pixi_pin(key: str | None = None) -> dict:
    key = key or platform_key()
    if key not in PIXI_FILES:
        raise SetupError(f"MolForge has no pinned pixi for {key}; install pixi (https://pixi.sh) into "
                         f"{tools.tools_dir() / 'pixi'}")
    name, sha = PIXI_FILES[key]
    return {"version": "0.84.2", "licence": "BSD-3-Clause", "url": _PIXI_URL + name, "sha256": sha}


PIXI = pixi_pin("win-64")   # kept for scripts/bootstrap_tools.py (Windows)
KETCHER = {"version": "3.18.0", "licence": "Apache-2.0",
           "url": "https://github.com/epam/ketcher/releases/download/v3.18.0/ketcher-standalone-3.18.0.zip",
           "sha256": "484e7f10a0e74808ae5f43f0e6448db6f4d884bdd2189aa271108474167a3e7e",
           "licence_url": "https://raw.githubusercontent.com/epam/ketcher/v3.18.0/LICENSE"}
# MolForge-built packs. ``url`` stays None until a public host is chosen (docs/phase5.md 5.5): until then the pack is
# installed from the file (Tools Setup › Install from File…), and its sha256 must be the one pinned here.
PACKS = {
    "ambertools": {"file": "molforge-ambertools-26.0-win64.zip", "url": None,
                   "sha256": "b8dd4d0fac2d0562f603bee209faa9a8564f2ad51e6ed9569bcb8471b26bb44a",
                   "version": "AmberTools 26.0 (rc7): antechamber, atomtype, bondtype, parmchk2, respgen, espgen, resp",
                   "licence": "AmberTools: mixed GPL-3.0-or-later / LGPL-3.0-or-later / BSD / MIT (per component; AmberTools_LICENSE in the pack)",
                   "source": "https://ambermd.org/downloads/ambertools26_rc7.tar.bz2",
                   "source_sha256": "5d46eef3c2bb7d5bf9e8c0c38add34406ea67e3f0e4097ac9d11d8a544538c9c"},
}
LAMMPS_LINK = ("29Aug2024 (stable, update 3)", "https://packages.lammps.org/windows.html")
# conda-forge's LAMMPS (Linux, macOS) is built without the REACTION, FEP, QEQ and DRUDE packages, so fix bond/react
# and the soft-core pair styles of solvation free energies are missing there
LAMMPS_PIXI_NOTE = ("conda-forge's LAMMPS 29Aug2024, without the REACTION and FEP packages: curing, welding, bond "
                    "exchange and solvation free energies need LAMMPS built here (the next row) or a LAMMPS of your "
                    "own (set MOLFORGE_LAMMPS)")
# LAMMPS built on this computer (Linux, macOS; user 2026-12-21: conda-forge's LAMMPS now, a build with REACTION
# later): the stable release MolForge is tested with on Windows, compiled with conda-forge's compilers from the pixi
# environment lammps-build (tools/pixi.toml) with LAMMPS's own "most" preset, which holds every package of the
# Windows build except GPU and KOKKOS. VORONOI and MACHDYN are left out: CMake would download voro++ and Eigen while
# configuring, and MolForge uses neither. Run as a separate program (GPL-2.0), never linked.
LAMMPS_SOURCE = {"tag": "stable_29Aug2024_update3", "version": "29Aug2024 (stable, update 3)", "licence": "GPL-2.0",
                 "url": "https://github.com/lammps/lammps/archive/refs/tags/stable_29Aug2024_update3.tar.gz",
                 "sha256": "75a9fb55d3c10f44cbc7b30313351ce9b12ab3003c1400147fa3590b6d651c73"}
LAMMPS_BUILD_OFF = ("VORONOI", "MACHDYN")
ORCA_LINK = ("6.0.1", "https://orcaforum.kofo.mpg.de")

Report = Callable[[str], None]


class SetupError(RuntimeError):
    pass


@dataclass
class Item:
    id: str
    title: str
    purpose: str
    licence: str
    how: str                         # bundled | pixi | download | pack | external | build
    size: str                        # what the user downloads
    essential: bool
    check: Callable[[], object]      # a core.tools.Tool
    link: str = ""
    notes: list = field(default_factory=list)

    def tool(self):
        return self.check()

    @property
    def ok(self) -> bool:
        return bool(self.tool().ok)


def items() -> list[Item]:
    win = os.name == "nt"
    out = [
        Item("lammps", "LAMMPS", "runs every simulation on this PC", "GPL-2.0", "external", "about 100 MB", True,
             tools.lammps, LAMMPS_LINK[1], [f"MolForge is tested with LAMMPS {LAMMPS_LINK[0]}"]) if win else
        Item("lammps", "LAMMPS 29Aug2024", "runs every simulation on this computer", "GPL-2.0", "pixi",
             "about 300 MB", True, tools.lammps, "", [LAMMPS_PIXI_NOTE]),
        *([] if win else [Item(
            "lammps-build", "LAMMPS 29Aug2024 built here", "adds REACTION and FEP: curing, welding, bond exchange, "
            "solvation free energies", "GPL-2.0", "build", "about 140 MB and 1 GB of compilers; 5–40 min", False,
            tools.lammps_built, "", ["compiled on this computer from the LAMMPS source; used instead of conda-forge's "
                                     "LAMMPS once built"])]),
        Item("packmol", "Packmol 21.2.3", "packs boxes", "MIT", "bundled", "in the installer", True, tools.packmol),
        Item("ambertools", "AmberTools programs", "GAFF/GAFF2 typing (antechamber, parmchk2) and RESP fits",
             PACKS["ambertools"]["licence"], "pack" if win else "pixi", "about 4 MB", True, tools.amberhome),
        Item("openbabel", "Open Babel 3.1", "geometry clean-up and file formats it reads", "GPL-2.0", "pixi",
             "about 120 MB", True, tools.openbabel),
        Item("xtb", "xtb 6.7", "conformer searches before RESP; GFN2-xTB", "LGPL-3.0", "pixi", "about 150 MB", True,
             tools.xtb),
        Item("ketcher", "Ketcher 3.18", "the 2D sketcher", "Apache-2.0", "download", "35 MB", False, tools.ketcher),
        Item("orca", "ORCA", "RESP charges and every QM job here", "ORCA licence (free for academic use; not "
             "redistributable)", "external", "about 1 GB", False, tools.orca, ORCA_LINK[1],
             ["registration needed; install it yourself, MolForge finds it in C:\\ORCA_*" if win else
              "registration needed; install it yourself, then put orca on PATH or set MOLFORGE_ORCA"]),
        Item("ligpargen", "LigParGen 3", "OPLS-AA typing with 1.14*CM1A(-LBCC) charges (BOSS), run on this computer",
             "free; carries BOSS (Cemcomco licence: free, not redistributable)", "external", "about 170 MB", False,
             tools.ligpargen, "https://jorgensenresearch.com/ligpargen/download",
             ["never bundled with MolForge: download it yourself and accept the BOSS licence that applies to you; "
              "MolForge finds it in Program Files" if win else
              "never bundled with MolForge: download it yourself and accept the BOSS licence; MolForge finds the "
              "macOS app in /Applications, or ligpargen on PATH, or set MOLFORGE_LIGPARGEN"]),
        Item("mace", "MACE (torch with CUDA)", "ML potentials run here", "MIT (models carry their own licences)", "pixi",
             "about 6 GB", False, tools.mace),
        Item("foyer", "foyer and OpenMM", "OPLS-AA typing", "MIT", "pixi", "about 1.6 GB", False, tools.foyer),
    ]
    return out


def get(item_id: str) -> Item:
    for it in items():
        if it.id == item_id:
            return it
    raise SetupError(f"no tool {item_id!r}")


def missing_essentials() -> list[Item]:
    return [it for it in items() if it.essential and not it.ok]


# --------------------------------------------------------------------------- downloads
def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(url: str, dest: Path, sha256: str | None, report: Report | None = None,
             cancelled: Callable[[], bool] | None = None) -> Path:
    """``url`` into ``dest``, refused unless its sha256 is ``sha256`` (a file already there with that digest is kept)."""
    say = report or (lambda m: None)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and sha256 and sha256_of(dest) == sha256:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "MolForge-toolsetup"})
    with urllib.request.urlopen(req, timeout=120, context=tools.https_context()) as r, open(tmp, "wb") as f:
        total = int(r.headers.get("Content-Length") or 0)
        got = 0
        while True:
            if cancelled is not None and cancelled():
                f.close()
                tmp.unlink(missing_ok=True)
                raise SetupError("cancelled")
            chunk = r.read(1 << 20)
            if not chunk:
                break
            f.write(chunk)
            got += len(chunk)
            if total:
                say(f"downloading {dest.name}: {got * 100 // total} %")
    digest = sha256_of(tmp)
    if sha256 and digest != sha256:
        tmp.unlink(missing_ok=True)
        raise SetupError(f"{dest.name}: its sha256 is {digest}, not the pinned {sha256}; nothing was installed")
    os.replace(tmp, dest)
    return dest


def _extract(archive: Path, dest: Path) -> None:
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True)
    if archive.name.endswith((".tar.gz", ".tgz")):
        import tarfile
        with tarfile.open(archive) as t:
            try:
                t.extractall(dest, filter="data")     # refuses absolute paths, .. and links out of the folder
            except tarfile.FilterError as e:
                raise SetupError(f"{archive.name}: unsafe path ({e})") from None
        return
    with zipfile.ZipFile(archive) as z:
        for m in z.infolist():
            target = (dest / m.filename).resolve()
            if not str(target).startswith(str(dest.resolve())):          # no path escapes the folder
                raise SetupError(f"{archive.name}: unsafe path {m.filename}")
        z.extractall(dest)


# --------------------------------------------------------------------------- installers
def _pixi(report: Report, cancelled) -> Path:
    exe = tools.tools_dir() / "pixi" / ("pixi.exe" if os.name == "nt" else "pixi")
    if exe.exists():
        return exe
    pin = pixi_pin()
    z = download(pin["url"], tools.tools_dir() / "_downloads" / Path(pin["url"]).name, pin["sha256"], report,
                 cancelled)
    _extract(z, exe.parent)
    if not exe.exists():
        raise SetupError(f"{z.name} held no {exe.name}")
    exe.chmod(exe.stat().st_mode | 0o111)
    return exe


def _manifest() -> Path:
    """The pixi manifest and lock the app ships, copied into the tools folder (the lock pins every package)."""
    dst = tools.tools_dir()
    dst.mkdir(parents=True, exist_ok=True)
    src = tools.app_dir() / "tools" if tools.frozen() else tools.REPO_ROOT / "tools"
    for name in ("pixi.toml", "pixi.lock"):
        s, d = src / name, dst / name
        if s.resolve() != d.resolve() and (not d.exists() or d.read_bytes() != s.read_bytes()):
            shutil.copy2(s, d)
    return dst / "pixi.toml"


PIXI_ENV = {"xtb": "default", "openbabel": "openbabel", "mace": "mace", "foyer": "foyer",
            "ambertools": "ambertools", "lammps": "lammps"}       # the last two on Linux and macOS


def _install_pixi_env(item_id: str, report: Report, cancelled) -> None:
    exe = _pixi(report, cancelled)
    man = _manifest()
    env = PIXI_ENV[item_id]
    report(f"installing the {env} environment (pixi, from the pinned lock file)…")
    r = subprocess.run([str(exe), "install", "--frozen", "--manifest-path", str(man), "-e", env],
                       capture_output=True, encoding="utf-8", errors="replace", env=tools.foreign_python_env())
    if r.returncode != 0:
        raise SetupError(f"pixi could not install {env}: {(r.stderr or r.stdout)[-800:]}")


def lammps_cmake_args(src: Path, prefix: Path) -> list[str]:
    """The CMake configure arguments of the LAMMPS build (``$PREFIX``: the build environment pixi activated)."""
    lib = "libz.dylib" if sys.platform == "darwin" else "libz.so"
    return ["-S", str(src / "cmake"), "-C", str(src / "cmake" / "presets" / "most.cmake"),
            *[f"-DPKG_{p}=OFF" for p in LAMMPS_BUILD_OFF],
            "-DCMAKE_BUILD_TYPE=Release", f"-DCMAKE_INSTALL_PREFIX={prefix}", "-DBUILD_MPI=OFF", "-DBUILD_OMP=ON",
            "-DBUILD_SHARED_LIBS=OFF", "-DFFT=FFTW3", "-DCMAKE_PREFIX_PATH=$PREFIX",
            # nothing MolForge uses needs libcurl (LAMMPS's geturl), images or movies; CMake would otherwise link
            # whichever it finds, the environment's or the system's
            "-DWITH_CURL=OFF", "-DWITH_JPEG=OFF", "-DWITH_PNG=OFF", "-DWITH_FFMPEG=OFF",
            # conda's compilers do not search the system's /usr/include, yet CMake would find the system's zlib (the
            # same failure as on the user's cluster, core/remote/buildenv.ZLIB_ARGS): the environment's own
            "-DZLIB_INCLUDE_DIR=$PREFIX/include", f"-DZLIB_LIBRARY=$PREFIX/lib/{lib}"]


def lammps_build_script(src: Path, build: Path, prefix: Path, jobs: int) -> str:
    """The shell script the build runs inside the pixi environment (kept beside the build, so it can be rerun)."""
    args = " \\\n    ".join(f'"{a}"' for a in lammps_cmake_args(src, prefix))
    return f"""#!/bin/bash
# MolForge: LAMMPS {LAMMPS_SOURCE['version']} with LAMMPS's "most" preset, built in the pixi environment lammps-build
set -euo pipefail
PREFIX="$CONDA_PREFIX"                 # the environment pixi activated
echo "compilers: $("${{CXX:-c++}}" --version | head -n 1)"
# CMAKE_ARGS is set by the compilers' activation (tools such as ar and ranlib from the environment); ours come after
cmake -B "{build}" ${{CMAKE_ARGS:-}} \\
    {args}
cmake --build "{build}" -j {jobs}
cmake --install "{build}"
"{prefix}/bin/lmp" -h | sed -n '/Installed packages/,/^List of individual/p'
"""


def build_lammps(report: Report, cancelled: Callable[[], bool] | None = None, jobs: int | None = None) -> Path:
    """Compile LAMMPS here (Linux, macOS): the pinned source, the pinned compilers, LAMMPS's "most" preset."""
    import re
    import time
    if os.name == "nt":
        raise SetupError("on Windows MolForge uses the LAMMPS installer (Open Website)")
    exe = _pixi(report, cancelled)
    man = _manifest()
    report("installing the compilers (pixi environment lammps-build, from the pinned lock file)…")
    r = subprocess.run([str(exe), "install", "--frozen", "--manifest-path", str(man), "-e", "lammps-build"],
                       capture_output=True, encoding="utf-8", errors="replace", env=tools.foreign_python_env())
    if r.returncode != 0:
        raise SetupError(f"pixi could not install lammps-build: {(r.stderr or r.stdout)[-800:]}")
    top = tools.tools_dir() / "lammps-build"
    tarball = download(LAMMPS_SOURCE["url"], tools.tools_dir() / "_downloads" / f"lammps-{LAMMPS_SOURCE['tag']}.tar.gz",
                       LAMMPS_SOURCE["sha256"], report, cancelled)
    report("unpacking the LAMMPS source…")
    src_parent = top / "src"
    _extract(tarball, src_parent)
    src = src_parent / f"lammps-{LAMMPS_SOURCE['tag']}"
    if not (src / "cmake" / "presets" / "most.cmake").exists():
        raise SetupError(f"{tarball.name} did not hold the LAMMPS source tree")
    build, prefix = top / "build", top / "install"
    for d in (build, prefix):
        if d.exists():
            shutil.rmtree(d)
    jobs = jobs or max(1, os.cpu_count() or 1)
    script = top / "build.sh"
    script.write_text(lammps_build_script(src, build, prefix, jobs), encoding="utf-8", newline="\n")
    log = top / "build.log"
    report(f"compiling LAMMPS with {jobs} processes (5 min on 12 cores, longer on fewer; the full log is {log})…")
    with open(log, "w", encoding="utf-8") as lf:
        p = subprocess.Popen([str(exe), "run", "--frozen", "--manifest-path", str(man), "-e", "lammps-build",
                              "bash", str(script)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, encoding="utf-8", errors="replace",
                             env=tools.foreign_python_env())
        # make's percentages are no guide (the small programs LAMMPS builds beside lmp reach 100 % in seconds,
        # WSL 2026-12-22): files compiled and minutes elapsed instead
        t0, files = time.monotonic(), 0
        for line in p.stdout:
            lf.write(line)
            if cancelled is not None and cancelled():
                p.kill()
                p.wait()
                raise SetupError("cancelled; nothing was installed")
            if re.search(r"Building (CXX|C) object", line):
                files += 1
                if files % 100 == 0:
                    report(f"compiling LAMMPS: {files} files, {(time.monotonic() - t0) / 60:.0f} min")
        p.wait()
    lmp = prefix / "bin" / "lmp"
    if p.returncode != 0 or not lmp.exists():
        tail = "".join(log.read_text(encoding="utf-8", errors="replace").splitlines(keepends=True)[-15:])
        raise SetupError(f"the LAMMPS build failed (exit {p.returncode}); the end of {log}:\n{tail}")
    h = subprocess.run([str(lmp), "-h"], capture_output=True, encoding="utf-8", errors="replace", timeout=120)
    if h.returncode != 0 or "REACTION" not in h.stdout or "FEP" not in h.stdout:
        raise SetupError(f"the built {lmp} does not run or lacks REACTION/FEP: {(h.stderr or h.stdout)[-400:]}")
    (prefix / "BUILD.txt").write_text(
        f"LAMMPS {LAMMPS_SOURCE['version']} ({LAMMPS_SOURCE['licence']}), built on this computer by MolForge's Tools "
        f"Setup\nsource: {LAMMPS_SOURCE['url']}\n        sha256 {LAMMPS_SOURCE['sha256']}\n"
        f"compilers: the pixi environment lammps-build of {man}\nconfigure: cmake "
        + " ".join(lammps_cmake_args(src, prefix)) + "\n", encoding="utf-8")
    shutil.rmtree(build, ignore_errors=True)            # the objects and the unpacked source (about 1.5 GB); the
    shutil.rmtree(src_parent, ignore_errors=True)       # checked tarball stays in _downloads for a rebuild
    report(f"LAMMPS built: {lmp}")
    return lmp


def install_pack_file(path: Path, pack_id: str = "ambertools") -> Path:
    """A MolForge-built pack from a file, accepted only with the sha256 pinned in ``PACKS``."""
    p = PACKS[pack_id]
    path = Path(path)
    if not p["sha256"]:
        raise SetupError(f"no {pack_id} pack is pinned in this MolForge build")
    got = sha256_of(path)
    if got != p["sha256"]:
        raise SetupError(f"{path.name} is not the pinned {pack_id} pack (sha256 {got[:16]}…, pinned "
                         f"{p['sha256'][:16]}…); nothing was installed")
    dest = tools.tools_dir() / "amber"
    _extract(path, dest)
    tools.amberhome.cache_clear() if hasattr(tools.amberhome, "cache_clear") else None
    return dest


def install(item_id: str, report: Report | None = None, cancelled: Callable[[], bool] | None = None) -> None:
    say = report or (lambda m: None)
    it = get(item_id)
    if it.how == "external":
        raise SetupError(f"{it.title} is installed with its own installer: {it.link}")
    if it.how == "bundled":
        raise SetupError(f"{it.title} comes with MolForge; reinstall MolForge if it is missing")
    if it.how == "pixi":
        _install_pixi_env(item_id, say, cancelled)
    elif item_id == "lammps-build":
        build_lammps(say, cancelled)
    elif item_id == "ketcher":
        z = download(KETCHER["url"], tools.tools_dir() / "_downloads" / Path(KETCHER["url"]).name, KETCHER["sha256"],
                     say, cancelled)
        dest = tools.tools_dir() / "ketcher" / KETCHER["version"]
        _extract(z, dest)
        lic = download(KETCHER["licence_url"], dest / "LICENSE", None, say, cancelled)
        say(f"Ketcher {KETCHER['version']} installed ({lic.name} kept beside it)")
    elif item_id == "ambertools":
        p = PACKS["ambertools"]
        if not p["url"]:
            raise SetupError("the AmberTools pack has no download address in this build yet: Install from File… "
                             "with the pack you were given")
        z = download(p["url"], tools.tools_dir() / "_downloads" / p["file"], p["sha256"], say, cancelled)
        install_pack_file(z)
    else:
        raise SetupError(f"no installer for {item_id}")
    for f in (tools.lammps, tools.lammps_built, tools.orca, tools.ligpargen, tools.xtb, tools.amberhome, tools.foyer, tools.mace):
        if hasattr(f, "cache_clear"):
            f.cache_clear()


def status_table() -> list[dict]:
    """Every program: whether it is there, where, and how to get it (``molforge tools``)."""
    out = []
    for it in items():
        t = it.tool()
        out.append({"id": it.id, "title": it.title, "ok": bool(t.ok), "path": str(t.path) if t.path else "",
                    "how": it.how, "licence": it.licence, "essential": it.essential, "size": it.size,
                    "link": it.link, "purpose": it.purpose})
    return out


def pack_build_record(dest: Path, pack_id: str = "ambertools") -> Path:
    """``BUILD.txt`` for a pack: what it was built from, how, and where the source is (the GPL's source offer)."""
    p = PACKS[pack_id]
    text = (f"MolForge tool pack: {p['version']}\n\nBuilt by MolForge's scripts/bootstrap_tools.py (stages "
            "ambertools-source, antechamber, resp) with WinLibs GCC 16.2.0 + MinGW-w64 14.0.0 (UCRT) r3, from the\n"
            f"upstream source:\n    {p['source']}\n    sha256 {p['source_sha256']}\n\nThe programs are unmodified "
            "AmberTools code; the build adds only a stub for mmCIF input (MolForge does not use it). The source above "
            "is the complete corresponding source; the build script is in MolForge's repository.\nLicence: "
            f"{p['licence']}\n")
    dest.write_text(text, encoding="utf-8")
    return dest


def describe() -> str:
    return json.dumps(status_table(), indent=1)


if __name__ == "__main__":       # a quick look from a terminal
    print(describe())
    sys.exit(0)
