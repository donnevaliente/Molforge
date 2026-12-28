"""Build the Linux and macOS packages (roadmap 6.8; user, 2026-12-21: local builds, tar.gz and .dmg, unsigned).

    Linux:  dist/MolForge-<version>-linux-x86_64.tar.gz   (the app folder, install.sh, uninstall.sh, README-LINUX.txt)
    macOS:  dist/MolForge-<version>-macos-arm64.dmg       (MolForge.app and a link to /Applications)

1. PyInstaller (packaging/molforge.spec, as on Windows): the spec refuses to bundle anything under the GPL and writes
   THIRD_PARTY_NOTICES.txt.
2. The smoke test of the Windows build: the window opens off screen (``MolForge --selftest``) and the command line
   lists its tools.
3. The archive, with its sha256.

Packmol must be built first (``scripts/bootstrap_tools.py packmol``: generic CPU target, GCC runtime static). On
Linux, build it with conda-forge's compilers over ``sysroot_linux-64=2.28`` (``FC`` set to the conda gfortran): built
against the system's newer C library, it alone raised the package's floor to glibc 2.38.
A Linux package runs on distributions whose glibc is at least the newest version its bundled files ask for (the spec
leaves the build machine's own system libraries out); the README in the archive names that version. Programs MolForge installs later (Tools Setup: LAMMPS, AmberTools, xtb, Open Babel...) come from the
pinned tools/pixi.lock, not from this package.

    python scripts/build_package.py [--skip-pyinstaller] [--clean]
"""
from __future__ import annotations

import argparse
import hashlib
import os
import platform
import re
import shutil
import subprocess
import sys
import tarfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from molforge.core.home import isolate  # noqa: E402

isolate()   # a build script: its own MolForge home, never the user's (core.home)

INSTALL_SH = """#!/bin/sh
# Install MolForge {version} for this user (no root needed). Run from the folder this file is in:
#     ./install.sh            (installs into ~/.local/share/molforge/app)
#     ./install.sh DIR        (installs into DIR)
set -eu
here=$(cd "$(dirname "$0")" && pwd)
dest=${{1:-${{XDG_DATA_HOME:-$HOME/.local/share}}/molforge/app}}
bin=$HOME/.local/bin
apps=${{XDG_DATA_HOME:-$HOME/.local/share}}/applications
icons=${{XDG_DATA_HOME:-$HOME/.local/share}}/icons/hicolor/512x512/apps
if [ -e "$dest" ]; then
  echo "replacing the MolForge in $dest"
  rm -rf "$dest"
fi
mkdir -p "$(dirname "$dest")" "$bin" "$apps" "$icons"
cp -R "$here/MolForge" "$dest"
ln -sf "$dest/molforge-cli" "$bin/molforge-cli"
ln -sf "$dest/MolForge" "$bin/molforge"
cp "$dest/_internal/molforge/gui/assets/branding/mark-512.png" "$icons/molforge.png"
cat > "$apps/molforge.desktop" <<DESKTOP
[Desktop Entry]
Type=Application
Name=MolForge
Comment=Molecular dynamics set-up, runs and analysis
Exec=$dest/MolForge %F
Icon=molforge
Terminal=false
Categories=Science;Chemistry;Education;
StartupWMClass=MolForge
DESKTOP
command -v update-desktop-database >/dev/null 2>&1 && update-desktop-database "$apps" >/dev/null 2>&1 || true
echo "MolForge {version} installed in $dest"
echo "  window:        molforge   (or MolForge in your applications menu)"
echo "  command line:  molforge-cli"
case ":$PATH:" in *":$bin:"*) ;; *) echo "  add $bin to your PATH to run them by name";; esac
echo "Programs MolForge runs (LAMMPS, AmberTools, xtb...) are installed from the window: Window > Tools Setup,"
echo "or: molforge-cli tools install lammps"
"""

UNINSTALL_SH = """#!/bin/sh
# Remove MolForge installed by install.sh. Your projects, settings and installed tools are kept:
#   settings  ~/.molforge        tools  ~/.local/share/molforge/tools
set -eu
dest=${1:-${XDG_DATA_HOME:-$HOME/.local/share}/molforge/app}
rm -rf "$dest"
rm -f "$HOME/.local/bin/molforge-cli" "$HOME/.local/bin/molforge"
rm -f "${XDG_DATA_HOME:-$HOME/.local/share}/applications/molforge.desktop"
rm -f "${XDG_DATA_HOME:-$HOME/.local/share}/icons/hicolor/512x512/apps/molforge.png"
echo "MolForge removed from $dest"
"""

README = """MolForge {version} for Linux (x86_64)

Install:    ./install.sh          (per user, no root; puts molforge and molforge-cli in ~/.local/bin)
Uninstall:  ./uninstall.sh
Run without installing: ./MolForge/MolForge  (window), ./MolForge/molforge-cli  (command line)

Needs glibc {glibc} or newer (built on {distro}), and the usual desktop libraries, which the package does not
carry: OpenGL, fontconfig, FreeType, GLib, D-Bus, NSS, and X11 (xcb, xkbcommon)
or Wayland. On X11, Qt 6 also needs libxcb-cursor: if the window does not open, install libxcb-cursor0
(Debian, Ubuntu) or xcb-util-cursor (Fedora, Arch). This package is not signed.

The programs MolForge runs are installed from the window (Window > Tools Setup) or with
`molforge-cli tools install NAME`, into ~/.local/share/molforge/tools, from the pinned conda-forge lock file:
  lammps      LAMMPS 29Aug2024 (conda-forge, serial CPU build). It has no REACTION or FEP package, so curing,
              welding, bond exchange and solvation free energies need the next one, or a LAMMPS of your own
              (set MOLFORGE_LAMMPS to its lmp).
  lammps-build  the same LAMMPS release compiled on this computer (about 1 GB of compilers, 5 min on 12 cores)
              with REACTION, FEP, QEQ and DRUDE; used instead of conda-forge's once built.
  ambertools  AmberTools 26.0 (antechamber, parmchk2, tleap, resp)
  xtb, openbabel, foyer, mace
ORCA is never installed by MolForge: put orca on PATH or set MOLFORGE_ORCA.
Packmol (MIT) is included. THIRD_PARTY_NOTICES.txt in MolForge/_internal lists every bundled licence.
"""


def run(cmd, **kw):
    print("$", " ".join(str(c) for c in cmd), flush=True)
    r = subprocess.run([str(c) for c in cmd], **kw)
    if r.returncode != 0:
        raise SystemExit(f"failed ({r.returncode}): {cmd[0]}")
    return r


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def selftest(app_dir: Path) -> None:
    """The Windows build's smoke test: the window opens off screen and reports, and the command line lists its tools."""
    report = ROOT / "build" / "selftest.txt"
    report.parent.mkdir(exist_ok=True)
    report.unlink(missing_ok=True)
    env = dict(os.environ, QT_QPA_PLATFORM="offscreen")
    r = subprocess.run([app_dir / "MolForge", "--selftest", report], timeout=600, env=env)
    text = report.read_text(encoding="utf-8") if report.exists() else ""
    print(text or "(no report)")
    if r.returncode != 0 or "the window opened" not in text or "standard library modules: ok" not in text:
        raise SystemExit("the built MolForge failed its self-test")
    st = subprocess.run([app_dir / "molforge-cli", "tools", "status"], capture_output=True, text=True, timeout=300,
                        env=env)
    print(st.stdout + st.stderr)
    if st.returncode != 0 or "Packmol" not in st.stdout:
        raise SystemExit("the built molforge-cli did not list its tools")


def _tar_filter(ti: tarfile.TarInfo) -> tarfile.TarInfo:
    ti.uid = ti.gid = 0
    ti.uname = ti.gname = ""
    return ti


def glibc_floor(folder: Path) -> tuple[str, list[str]]:
    """The newest glibc symbol version any bundled ELF file asks for, and the files that ask for it (their
    ``GLIBC_2.N`` version names; glibc itself is never bundled, so every name found is a requirement)."""
    pat = re.compile(rb"GLIBC_2\.(\d+)")
    best, who = 0, []
    for p in folder.rglob("*"):
        if p.is_symlink() or not p.is_file():
            continue
        with open(p, "rb") as f:
            if f.read(4) != b"\x7fELF":
                continue
            f.seek(0)
            found = [int(m) for m in pat.findall(f.read())]
        if found:
            top = max(found)
            if top > best:
                best, who = top, []
            if top == best:
                who.append(str(p.relative_to(folder)))
    return (f"2.{best}" if best else "?"), who


def linux_package(version: str) -> Path:
    glibc, needs = glibc_floor(ROOT / "dist" / "MolForge")
    try:
        distro = platform.freedesktop_os_release().get("PRETTY_NAME", "Linux")
    except OSError:
        distro = "Linux"
    name = f"MolForge-{version}-linux-x86_64"
    stage = ROOT / "dist" / name
    if stage.exists():
        shutil.rmtree(stage)
    stage.mkdir(parents=True)
    shutil.copytree(ROOT / "dist" / "MolForge", stage / "MolForge", symlinks=True)
    for fname, text in (("install.sh", INSTALL_SH.format(version=version)), ("uninstall.sh", UNINSTALL_SH),
                        ("README-LINUX.txt", README.format(version=version, glibc=glibc, distro=distro))):
        p = stage / fname
        p.write_text(text, encoding="utf-8", newline="\n")
        if fname.endswith(".sh"):
            p.chmod(0o755)
    out = ROOT / "dist" / f"{name}.tar.gz"
    with tarfile.open(out, "w:gz", compresslevel=6) as t:
        t.add(stage, arcname=name, filter=_tar_filter)
    print(f"glibc floor {glibc} (built on {distro}; asked for by {', '.join(needs[:4])})")
    return out


MACOS_MIN = "15.0"   # the .dmg's floor (user, 2026-12-22); the spec's LSMinimumSystemVersion and Packmol's target


def macos_floor(app: Path) -> tuple[str, list[str]]:
    """The newest macOS any Mach-O file in ``app`` asks for (LC_BUILD_VERSION or LC_VERSION_MIN_MACOSX; the arm64
    slice of a universal file), and the files that ask for it."""
    import struct

    def minos(b: bytes):
        if len(b) >= 8 and struct.unpack(">I", b[:4])[0] == 0xCAFEBABE:            # universal: the arm64 slice
            for i in range(struct.unpack(">I", b[4:8])[0]):
                cpu, _, off, size, _ = struct.unpack(">iiIII", b[8 + 20 * i:28 + 20 * i])
                if cpu == 0x0100000C:
                    return minos(b[off:off + size])
            return None
        if len(b) < 32 or struct.unpack("<I", b[:4])[0] != 0xFEEDFACF:
            return None
        ncmds, o = struct.unpack_from("<I", b, 16)[0], 32
        for _ in range(ncmds):
            cmd, size = struct.unpack_from("<II", b, o)
            if cmd in (0x32, 0x24):                    # LC_BUILD_VERSION: platform, minos; LC_VERSION_MIN: version
                v = struct.unpack_from("<I", b, o + (12 if cmd == 0x32 else 8))[0]
                return (v >> 16, (v >> 8) & 255)
            o += size
        return None

    worst, files = (0, 0), []
    for f in app.rglob("*"):
        if f.is_symlink() or not f.is_file():
            continue
        with open(f, "rb") as fh:
            head = fh.read(4)
            if head not in (b"\xcf\xfa\xed\xfe", b"\xca\xfe\xba\xbe"):
                continue
            v = minos(head + fh.read())
        if v is None:
            continue
        if v > worst:
            worst, files = v, [str(f.relative_to(app))]
        elif v == worst:
            files.append(str(f.relative_to(app)))
    return f"{worst[0]}.{worst[1]}", files


def mac_package(version: str) -> Path:
    app = ROOT / "dist" / "MolForge.app"
    floor, files = macos_floor(app)
    print(f"macOS floor of the bundled binaries: {floor} ({len(files)} file(s) ask for it, e.g. {files[:3]})")
    if tuple(map(int, floor.split("."))) > tuple(map(int, MACOS_MIN.split("."))):
        raise SystemExit(f"bundled files need macOS {floor}, above the package's floor {MACOS_MIN}: {files[:10]}")
    stage = ROOT / "dist" / "dmg"
    if stage.exists():
        shutil.rmtree(stage)
    stage.mkdir()
    import release_sign  # ADR-0056 D3: signs only when a Developer ID is set
    release_sign.sign_mac_app(app)
    run(["ditto", app, stage / "MolForge.app"])
    (stage / "Applications").symlink_to("/Applications")
    out = ROOT / "dist" / f"MolForge-{version}-macos-{platform.machine()}.dmg"
    out.unlink(missing_ok=True)
    run(["hdiutil", "create", "-volname", f"MolForge {version}", "-srcfolder", stage, "-ov", "-format", "UDZO", out])
    release_sign.notarise_mac(out)
    return out


def main() -> None:
    if sys.platform == "win32":
        raise SystemExit("on Windows use scripts/build_installer.py")
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-pyinstaller", action="store_true", help="reuse dist/MolForge")
    ap.add_argument("--clean", action="store_true", help="PyInstaller from scratch")
    a = ap.parse_args()
    from molforge import __version__
    if not (ROOT / "tools" / "bin" / "packmol").exists():
        raise SystemExit("Packmol missing: run scripts/bootstrap_tools.py packmol")
    t0 = time.time()
    if not a.skip_pyinstaller:
        run([sys.executable, "-m", "PyInstaller", "--noconfirm", *(["--clean"] if a.clean else []),
             "--distpath", ROOT / "dist", "--workpath", ROOT / "build" / "pyinstaller",
             ROOT / "packaging" / "molforge.spec"])
    app_dir = ROOT / "dist" / ("MolForge.app/Contents/MacOS" if sys.platform == "darwin" else "MolForge")
    size = sum(f.stat().st_size for f in (ROOT / "dist" / "MolForge").rglob("*") if f.is_file() and not f.is_symlink())
    print(f"PyInstaller: {time.time() - t0:.0f} s; {size / 1e6:.0f} MB")
    selftest(app_dir)
    out = mac_package(__version__) if sys.platform == "darwin" else linux_package(__version__)
    import release_sign
    print(f"\n{out}  {out.stat().st_size / 1e6:.0f} MB  sha256 {sha256(out)}  ({release_sign.write_checksum(out).name})")


if __name__ == "__main__":
    main()
