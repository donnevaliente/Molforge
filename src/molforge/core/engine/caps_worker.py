"""Child process that loads the LAMMPS Python module and reports capabilities as JSON (ADR-0007).

The library is only ever loaded in this child process: a crash in liblammps cannot take down the
caller. Uses ``lammps_has_style`` / ``config`` queries (REA evidence ev_f3e86ed3…), not ``-h``.
Usage: python -m molforge.core.engine.caps_worker <lmp.exe path> <style-kind:name> ...
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path


def main() -> None:
    lmp_exe = Path(sys.argv[1])
    queries = sys.argv[2:]
    bindir = lmp_exe.parent
    pydir = bindir.parent / "Python"
    if hasattr(os, "add_dll_directory"):
        os.add_dll_directory(str(bindir))
    os.environ["PATH"] = str(bindir) + os.pathsep + os.environ.get("PATH", "")
    if pydir.exists():
        sys.path.insert(0, str(pydir))
    import lammps

    lmp = lammps.lammps(cmdargs=["-log", "none", "-screen", "none", "-nocite"])
    out = {
        "version": lmp.version(),
        "has_exceptions": bool(lmp.has_exceptions),
        "has_mpi": bool(lmp.has_mpi_support),
        "packages": sorted(lmp.installed_packages),
        "accelerators": lmp.accelerator_config,
        "gpu_device": bool(getattr(lmp, "has_gpu_device", False)),
        "styles": {q: bool(lmp.has_style(*q.split(":", 1))) for q in queries},
    }
    lmp.close()
    sys.stdout.write(json.dumps(out))


if __name__ == "__main__":
    main()
