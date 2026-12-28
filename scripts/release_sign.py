"""Release checksums and code signing (ADR-0056 D3), used by build_installer.py and build_package.py.

Checksums are always written: ``<package>.sha256`` beside each package (``sha256sum -c`` format), so a user can
check a download. Signing runs only when its settings are present, and says so plainly when they are not:

Windows (signtool, from the Windows SDK):
    MOLFORGE_SIGN_PFX       path of the code-signing certificate (.pfx)
    MOLFORGE_SIGN_PFX_PASS  its password
    MOLFORGE_SIGNTOOL       signtool.exe, if it is not on PATH
macOS (Xcode command-line tools):
    MOLFORGE_SIGN_IDENTITY  "Developer ID Application: NAME (TEAMID)", in the login or build keychain
    MOLFORGE_NOTARY_PROFILE a notarytool keychain profile (xcrun notarytool store-credentials), for notarisation

Secrets come from the environment (or CI secrets), never from files in the repository.
"""
from __future__ import annotations

import hashlib
import os
import shutil
import subprocess
from pathlib import Path

TIMESTAMP_URL = "http://timestamp.digicert.com"      # RFC 3161 timestamp: the signature outlives the certificate


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def write_checksum(path: Path) -> Path:
    """``<file>.sha256`` holding '<hash>  <name>', which ``sha256sum -c`` and ``shasum -a 256 -c`` check."""
    path = Path(path)
    out = path.with_name(path.name + ".sha256")
    out.write_text(f"{sha256(path)}  {path.name}\n", encoding="ascii", newline="\n")
    return out


def sign_windows(*files: Path) -> bool:
    pfx, pw = os.environ.get("MOLFORGE_SIGN_PFX"), os.environ.get("MOLFORGE_SIGN_PFX_PASS")
    if not pfx:
        print("not signed: no Windows certificate configured (MOLFORGE_SIGN_PFX); Windows will show 'unknown "
              "publisher'")
        return False
    tool = os.environ.get("MOLFORGE_SIGNTOOL") or shutil.which("signtool")
    if not tool:
        raise SystemExit("MOLFORGE_SIGN_PFX is set but signtool.exe was not found (Windows SDK); set MOLFORGE_SIGNTOOL")
    for f in files:
        cmd = [tool, "sign", "/fd", "sha256", "/tr", TIMESTAMP_URL, "/td", "sha256", "/f", pfx]
        if pw:
            cmd += ["/p", pw]
        subprocess.run([*cmd, str(f)], check=True)
        subprocess.run([tool, "verify", "/pa", str(f)], check=True)
    print(f"signed {len(files)} file(s) with {Path(pfx).name}")
    return True


def sign_mac_app(app: Path) -> bool:
    ident = os.environ.get("MOLFORGE_SIGN_IDENTITY")
    if not ident:
        print("not signed: no Developer ID configured (MOLFORGE_SIGN_IDENTITY); macOS Gatekeeper will block the app "
              "until the user allows it")
        return False
    subprocess.run(["codesign", "--force", "--deep", "--options", "runtime", "--timestamp", "--sign", ident,
                    str(app)], check=True)
    subprocess.run(["codesign", "--verify", "--deep", "--strict", "--verbose=2", str(app)], check=True)
    print(f"signed {app.name} as {ident}")
    return True


def notarise_mac(dmg: Path) -> bool:
    prof = os.environ.get("MOLFORGE_NOTARY_PROFILE")
    if not (prof and os.environ.get("MOLFORGE_SIGN_IDENTITY")):
        print("not notarised: MOLFORGE_NOTARY_PROFILE and MOLFORGE_SIGN_IDENTITY are both needed")
        return False
    subprocess.run(["codesign", "--force", "--timestamp", "--sign", os.environ["MOLFORGE_SIGN_IDENTITY"], str(dmg)],
                   check=True)
    subprocess.run(["xcrun", "notarytool", "submit", str(dmg), "--keychain-profile", prof, "--wait"], check=True)
    subprocess.run(["xcrun", "stapler", "staple", str(dmg)], check=True)
    print(f"notarised and stapled {dmg.name}")
    return True
