"""Build the Windows installer (Phase 5.5): dist/MolForge-<version>-setup.exe.

1. PyInstaller (packaging/molforge.spec): dist/MolForge/ with MolForge.exe and molforge-cli.exe; the spec refuses to
   bundle anything under the GPL and writes THIRD_PARTY_NOTICES.txt.
2. A smoke test of the built folder: the window opens off screen (MolForge.exe --selftest), the command line runs.
3. Inno Setup (packaging/molforge.iss): the per-user installer, unsigned during 0.x.

Needs the `package` extra (PyInstaller) and `bootstrap_tools.py innosetup` (and packmol, which is bundled).

    .venv\\Scripts\\python.exe scripts\\build_installer.py [--skip-pyinstaller] [--clean]
"""
from __future__ import annotations

import argparse
import hashlib
import subprocess
import sys
import time
from pathlib import Path

from molforge.core.home import isolate

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))


def run(cmd, **kw):
    print("$", " ".join(str(c) for c in cmd), flush=True)
    r = subprocess.run([str(c) for c in cmd], **kw)
    if r.returncode != 0:
        raise SystemExit(f"failed ({r.returncode}): {cmd[0]}")
    return r


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-pyinstaller", action="store_true", help="reuse dist/MolForge")
    ap.add_argument("--clean", action="store_true", help="PyInstaller from scratch (else its cache in build/ is reused)")
    a = ap.parse_args()
    from molforge import __version__
    iscc = ROOT / "tools" / "innosetup" / "ISCC.exe"
    if not iscc.exists():
        raise SystemExit("Inno Setup missing: run scripts/bootstrap_tools.py innosetup")
    if not (ROOT / "tools" / "bin" / "packmol.exe").exists():
        raise SystemExit("Packmol missing: run scripts/bootstrap_tools.py packmol")
    app = ROOT / "dist" / "MolForge"
    t0 = time.time()
    if not a.skip_pyinstaller:
        run([sys.executable, "-m", "PyInstaller", "--noconfirm", *(["--clean"] if a.clean else []), "--distpath", ROOT / "dist", "--workpath",
             ROOT / "build" / "pyinstaller", ROOT / "packaging" / "molforge.spec"])
    print(f"PyInstaller: {time.time() - t0:.0f} s; {sum(f.stat().st_size for f in app.rglob('*') if f.is_file()) / 1e6:.0f} MB")
    report = ROOT / "build" / "selftest.txt"
    report.unlink(missing_ok=True)
    r = subprocess.run([app / "MolForge.exe", "--selftest", report], timeout=600)
    text = report.read_text(encoding="utf-8") if report.exists() else ""
    print(text or "(no report)")
    # a program that exits 0 without doing anything also passes a return-code check (2026-11-28): read what it wrote
    if r.returncode != 0 or "the window opened" not in text or "standard library modules: ok" not in text:
        raise SystemExit("the built MolForge failed its self-test")
    st = subprocess.run([app / "molforge-cli.exe", "tools", "status"], capture_output=True, text=True, timeout=300)
    print(st.stdout + st.stderr)
    if st.returncode != 0 or "Packmol" not in st.stdout:
        raise SystemExit("the built molforge-cli did not list its tools")
    import release_sign  # ADR-0056 D3: signs only when a certificate is set
    release_sign.sign_windows(app / "MolForge.exe", app / "molforge-cli.exe")
    run([iscc, f"/DAppVersion={__version__}", f"/DSourceDir={app}", f"/DOutputDir={ROOT / 'dist'}",
         ROOT / "packaging" / "molforge.iss"])
    setup = ROOT / "dist" / f"MolForge-{__version__}-setup.exe"
    release_sign.sign_windows(setup)
    sha = hashlib.sha256(setup.read_bytes()).hexdigest()
    print(f"\n{setup}  {setup.stat().st_size / 1e6:.0f} MB  sha256 {sha}  ({release_sign.write_checksum(setup).name})")


if __name__ == "__main__":
    main()
