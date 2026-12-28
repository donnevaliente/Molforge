"""The clean-install gate (Phase 5.5) in Windows Sandbox: a fresh Windows, nothing of MolForge's on it.

Inside the sandbox (packaging/sandbox_inner.ps1, run at logon):
  1. the installer, silently, per-user;
  2. MolForge.exe --selftest and molforge-cli tools status;
  3. the AmberTools pack from file, Open Babel and xtb from their pinned sources (the network);
  4. the Chapter 1 density path from the command line: ethanol, Gasteiger charges (no ORCA in the sandbox), a short
     NVT and NPT with this PC's LAMMPS folder, mapped read-only (as a user who installed LAMMPS has it).
Results land in dist/sandbox/out/ (mapped read-write); the sandbox shuts itself down when done.

    .venv\\Scripts\\python.exe scripts\\sandbox_test.py [--timeout-min 60]
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

from molforge.core.home import isolate

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--timeout-min", type=float, default=60)
    a = ap.parse_args()
    from molforge import __version__
    from molforge.core import tools, toolsetup
    setup = ROOT / "dist" / f"MolForge-{__version__}-setup.exe"
    pack = ROOT / "dist" / "packs" / toolsetup.PACKS["ambertools"]["file"]
    lmp = tools.lammps().require()
    for f in (setup, pack):
        if not f.exists():
            raise SystemExit(f"{f} is missing: build it first (scripts/build_installer.py, scripts/build_tool_pack.py)")
    box = ROOT / "dist" / "sandbox"
    inp, out = box / "in", box / "out"
    shutil.rmtree(box, ignore_errors=True)
    inp.mkdir(parents=True)
    out.mkdir()
    shutil.copy2(setup, inp / setup.name)
    shutil.copy2(pack, inp / pack.name)
    shutil.copy2(ROOT / "packaging" / "sandbox_inner.ps1", inp / "inner.ps1")
    lammps_dir = lmp.parent.parent
    home = r"C:\Users\WDAGUtilityAccount\Desktop"
    wsb = box / "molforge.wsb"
    wsb.write_text(f"""<Configuration>
  <Networking>Enable</Networking>
  <MappedFolders>
    <MappedFolder><HostFolder>{inp}</HostFolder><SandboxFolder>{home}\\in</SandboxFolder><ReadOnly>true</ReadOnly></MappedFolder>
    <MappedFolder><HostFolder>{out}</HostFolder><SandboxFolder>{home}\\out</SandboxFolder><ReadOnly>false</ReadOnly></MappedFolder>
    <MappedFolder><HostFolder>{lammps_dir}</HostFolder><SandboxFolder>{home}\\lammps</SandboxFolder><ReadOnly>true</ReadOnly></MappedFolder>
  </MappedFolders>
  <LogonCommand>
    <Command>powershell -ExecutionPolicy Bypass -File {home}\\in\\inner.ps1 -Setup {setup.name} -Pack {pack.name} -Lmp {home}\\lammps\\bin\\{lmp.name}</Command>
  </LogonCommand>
</Configuration>
""", encoding="utf-8")
    print(f"starting Windows Sandbox with {wsb}")
    # the program itself: `start file.wsb` needs the .wsb file association, which a PC can lack (2026-11-28: nothing
    # started and the gate waited an hour for nothing)
    exe = Path(os.environ.get("WINDIR", r"C:\Windows")) / "System32" / "WindowsSandbox.exe"
    if not exe.exists():
        raise SystemExit("Windows Sandbox is not installed: turn on the Windows feature 'Windows Sandbox'")
    subprocess.Popen([str(exe), str(wsb)])
    t0 = time.time()
    while not (out / "done.txt").exists():
        if time.time() - t0 > a.timeout_min * 60:
            raise SystemExit(f"no result after {a.timeout_min} min; see {out}")
        time.sleep(15)
    print((out / "summary.txt").read_text(encoding="utf-8", errors="replace") if (out / "summary.txt").exists()
          else "(no summary)")
    print(f"results in {out}; {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
