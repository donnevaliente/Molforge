# PyInstaller spec for the installed MolForge (Phase 5.5; Linux and macOS since roadmap 6.8): one folder, two programs
# sharing it.
#   MolForge(.exe)      the window (no console)
#   molforge-cli(.exe)  the command line
# On macOS the folder is wrapped in MolForge.app (both programs in Contents/MacOS).
# Build with scripts/build_installer.py (Windows: then Inno Setup) or scripts/build_package.py (Linux, macOS).
import importlib.metadata as md
import re
import sys
from pathlib import Path

WIN, MAC = sys.platform == "win32", sys.platform == "darwin"

from PyInstaller.utils.hooks import collect_all, collect_data_files, collect_submodules

ROOT = Path(SPECPATH).parent
SRC = ROOT / "src" / "molforge"

hidden = collect_submodules("molforge")
# asyncssh 2.25 imports its key and key-exchange modules with importlib (sk_eddsa first), which PyInstaller cannot
# follow: the macOS build of 2026-12-22 failed its self-test with "No module named 'asyncssh.sk_eddsa'"
hidden += collect_submodules("asyncssh")
datas = collect_data_files("molforge", include_py_files=False)
# worker scripts that run in other Pythons (Open Babel's, MACE's, foyer's environments) must exist as files
for rel in ("core/workers/ob_worker.py", "core/potentials/ase_worker.py", "core/ff/foyer_worker.py"):
    datas.append((str(SRC / rel), str(Path("molforge") / Path(rel).parent)))
datas += [(str(ROOT / "docs" / "manual"), "docs/manual"),
          (str(ROOT / "tools" / "pixi.toml"), "tools"), (str(ROOT / "tools" / "pixi.lock"), "tools"),
          (str(ROOT / "LICENSE"), ".")]
# Packmol (MIT) and, on Windows, the GCC runtime DLLs it needs (GCC Runtime Library Exception), as files beside the
# app. On Linux and macOS Packmol is linked with the GCC runtime statically (scripts/build_package.py), one file.
for f in (ROOT / "tools" / "bin").iterdir():
    if (f.suffix.lower() in (".exe", ".dll")) if WIN else (f.name == "packmol"):
        datas.append((str(f), "bundled"))
binaries = []
# packages whose data or compiled parts PyInstaller's hooks miss (VTK has its own hooks: collecting all of it imports
# every module and took most of a 37-minute first build)
for pkg in ("freud", "rdkit", "netCDF4", "cftime", "qtconsole", "ipykernel", "ase", "pymatgen", "spglib", "jupyter_client", "zmq",
            *(["winpty"] if WIN else [])):
    try:
        d, b, h = collect_all(pkg)
        datas += d
        binaries += b
        hidden += h
    except Exception:
        pass

EXCLUDES = ["openbabel", "ovito", "pytest", "_pytest", "hypothesis", "tkinter", "PyQt5", "PyQt6", "PySide2",
            "torch", "mace", "e3nn", "importlinter", "ruff", "IPython.testing",
            "MDAnalysis", "pyvista", "pyvistaqt",       # used by the tests' cross-checks only, not by MolForge
            "docutils", "sphinx", "myst_parser", "alabaster"]   # the docs build's (pyproject docs extra), never MolForge's

a = Analysis([str(ROOT / "packaging" / "launch_gui.py"), str(ROOT / "packaging" / "launch_cli.py")],
             pathex=[str(ROOT / "src")], binaries=binaries, datas=datas, hiddenimports=hidden, excludes=EXCLUDES,
             noarchive=False)

# ---- Linux: a library the build's Python environment ships comes from that environment. PyInstaller resolved some
# through the system's library cache instead, so the package got Ubuntu's libexpat while Python's pyexpat was built
# against conda-forge's newer one, and every XML import failed (undefined symbol XML_SetHashSalt16Bytes; 2026-12-21).
if sys.platform.startswith("linux") and (Path(sys.prefix) / "conda-meta").is_dir():
    _env_lib = Path(sys.prefix) / "lib"
    _swapped, _fixed = [], []
    for dest, src, kind in a.binaries:
        cand = _env_lib / Path(dest).name
        if Path(dest).parent == Path(".") and cand.is_file() and not str(src).startswith(str(sys.prefix)):
            _fixed.append((dest, str(cand.resolve()), kind))
            _swapped.append(Path(dest).name)
        else:
            _fixed.append((dest, src, kind))
    a.binaries = _fixed
    print(f"[molforge.spec] {len(_swapped)} libraries taken from the Python environment, not the system: "
          + ", ".join(sorted(_swapped)))

# ---- Linux: no libraries of the build machine's own system. They came in with Qt's GTK 3 theme and CUPS printing
# plugins (GTK, Pango, Cairo, gnutls, avahi...) and as Qt's desktop libraries (X11, xcb, fontconfig, glib, dbus),
# and they set the package's glibc floor to the build machine's: 2.43 on Ubuntu 26.04 (2026-12-21). MolForge neither
# prints nor uses the GTK theme, so those two plugins are left out; the desktop libraries are the target system's.
if sys.platform.startswith("linux"):
    _plugins = ("platformthemes/libqgtk3.so", "printsupport/libcupsprintersupport.so")
    _system = ("/usr/lib", "/lib", "/usr/lib64", "/lib64")
    _kept, _dropped = [], []
    for dest, src, kind in a.binaries:
        d = str(dest).replace("\\", "/")
        if d.endswith(_plugins) or str(src).startswith(_system):
            _dropped.append(Path(d).name)
        else:
            _kept.append((dest, src, kind))
    a.binaries = _kept
    print(f"[molforge.spec] {len(_dropped)} system libraries and plugins left out: " + ", ".join(sorted(_dropped)))

# ---- third-party notices, and the check that nothing under the GPL is bundled (user decision, 2026-11-27)
dist_of = md.packages_distributions()
tops = {n.split(".")[0] for n, *_ in a.pure} | {Path(n).parts[0] for n, *_ in a.binaries + a.datas if "/" in n or "\\" in n}
dists = sorted({d for t in tops for d in dist_of.get(t, [])} - {"molforge"})
rows, gpl = [], []
for d in dists:
    try:
        m = md.metadata(d)
    except md.PackageNotFoundError:
        continue
    lic = (m.get("License-Expression") or m.get("License") or "").strip().splitlines()[0][:90] if (
        m.get("License-Expression") or m.get("License")) else ""
    classifiers = [c.split("::")[-1].strip() for c in (m.get_all("Classifier") or []) if c.startswith("License ::")]
    text = lic or "; ".join(classifiers) or "see the package"
    def _gpl(s):
        return bool(re.search(r"(?<!L)GPL|General Public License", s)) and not re.search(r"Lesser|LGPL|exception", s, re.I)
    alts = [x.strip(" ()") for x in re.split(r"\s+OR\s+", text)] if " OR " in text else [text]
    usable = [x for x in alts if not _gpl(x)]
    if not usable:
        gpl.append(f"{d}: {text}")
    elif len(alts) > 1 and len(usable) < len(alts):
        text = f"{text} (used under {usable[0]})"     # a dual licence: MolForge takes the non-GPL choice
    rows.append(f"{d} {m['Version']}: {text}")
if gpl:
    raise SystemExit("GPL-licensed packages would be bundled, against the packaging rule:\n  " + "\n  ".join(gpl))
notices = ROOT / "build" / "THIRD_PARTY_NOTICES.txt"
notices.parent.mkdir(exist_ok=True)
notices.write_text(
    "MolForge is BSD-3-Clause (LICENSE). It is built with PyInstaller and ships these Python distributions, each under "
    "its own licence:\n\n" + "\n".join(rows)
    + "\n\nQt (through PySide6) is used under the LGPL-3.0: its libraries are separate files in this folder and can be "
    "replaced; the source is at https://download.qt.io/official_releases/qt/.\n"
    "Packmol 21.2.3 (MIT, https://github.com/m3g/packmol) is in bundled/, with the GCC runtime libraries it needs "
    "(GPL-3.0 with the GCC Runtime Library Exception 3.1).\nSpace Grotesk (SIL Open Font License 1.1) is in the "
    "branding assets with its licence.\nPrograms MolForge installs later (Window > Tools Setup) keep their own "
    "licences and are not part of this package.\n", encoding="utf-8")
a.datas.append(("THIRD_PARTY_NOTICES.txt", str(notices), "DATA"))

pyz = PYZ(a.pure)
# Windows takes the .ico; macOS converts the PNG to .icns (PyInstaller, with Pillow); Linux programs carry no icon
# (the menu entry the install script writes points at the PNG)
icon = str(SRC / "gui" / "assets" / "branding" / ("molforge.ico" if WIN else "mark-512.png")) if (WIN or MAC) else None
# a.scripts is PyInstaller's runtime hooks (pyi_rth_*) followed by the two launchers: each program needs every hook
# and its own launcher (2026-11-28: taking a.scripts[0] gave both programs one hook and no launcher; they exited at once)
hooks = [s for s in a.scripts if s[0] not in ("launch_gui", "launch_cli")]
gui_script = [s for s in a.scripts if s[0] == "launch_gui"]
cli_script = [s for s in a.scripts if s[0] == "launch_cli"]
assert len(gui_script) == 1 and len(cli_script) == 1, [s[0] for s in a.scripts]
gui = EXE(pyz, hooks + gui_script, exclude_binaries=True, name="MolForge", icon=icon, console=False,
          version=None, upx=False)
cli = EXE(pyz, hooks + cli_script, exclude_binaries=True, name="molforge-cli", icon=icon, console=True, upx=False)
coll = COLLECT(gui, cli, a.binaries, a.datas, name="MolForge", upx=False)
if MAC:
    from molforge import __version__
    MACOS_MIN = "15.0"        # scripts/build_package.py MACOS_MIN (user, 2026-12-22: macOS 15 and newer)
    app = BUNDLE(coll, name="MolForge.app", icon=icon, bundle_identifier="org.molforge.MolForge",
                 info_plist={"CFBundleShortVersionString": __version__, "CFBundleVersion": __version__,
                             "NSHighResolutionCapable": True,
                             # the oldest macOS every bundled binary runs on (build_package.py checks it)
                             "LSMinimumSystemVersion": MACOS_MIN})
