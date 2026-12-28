"""Build MolForge's tool packs (Phase 5.5): ``dist/packs/molforge-ambertools-26.0-win64.zip``.

The pack holds the AmberTools programs built by ``bootstrap_tools.py`` (stages ambertools-source, antechamber, resp)
in ``tools/amber``: ``bin/*.exe``, ``dat/`` (antechamber's tables, gaff.dat, gaff2.dat), AmberTools' licence and
readme, and ``BUILD.txt`` (what it was built from and where the source is). The zip is reproducible (sorted entries,
fixed timestamps), so the same build gives the same sha256, which ``core/toolsetup.py`` pins.

    .venv\\Scripts\\python.exe scripts\\build_tool_pack.py ambertools
"""
from __future__ import annotations

import sys
import tempfile
import zipfile
from pathlib import Path

from molforge.core.home import isolate

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from molforge.core import toolsetup  # noqa: E402

EPOCH = (2026, 1, 1, 0, 0, 0)


def build_ambertools(out_dir: Path) -> Path:
    src = ROOT / "tools" / "amber"
    exes = sorted((src / "bin").glob("*.exe"))
    need = {"antechamber", "atomtype", "bondtype", "parmchk2", "respgen", "espgen", "resp"}
    missing = need - {p.stem for p in exes}
    if missing:
        raise SystemExit(f"tools/amber/bin lacks {', '.join(sorted(missing))}: run bootstrap_tools.py first")
    files = [*exes, *sorted(p for p in (src / "dat").rglob("*") if p.is_file()),
             *sorted(p for p in src.glob("*") if p.is_file())]
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / toolsetup.PACKS["ambertools"]["file"]
    with tempfile.TemporaryDirectory() as td:
        build = toolsetup.pack_build_record(Path(td) / "BUILD.txt")
        entries = sorted([(p.relative_to(src).as_posix(), p) for p in files] + [("BUILD.txt", build)])
        with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
            for name, path in entries:
                info = zipfile.ZipInfo(name, EPOCH)
                info.compress_type = zipfile.ZIP_DEFLATED
                info.external_attr = 0o644 << 16
                z.writestr(info, path.read_bytes())
    return out


if __name__ == "__main__":
    which = sys.argv[1:] or ["ambertools"]
    for w in which:
        if w != "ambertools":
            raise SystemExit(f"no pack {w!r}")
        p = build_ambertools(ROOT / "dist" / "packs")
        print(f"{p}  {p.stat().st_size / 1e6:.1f} MB  sha256 {toolsetup.sha256_of(p)}")
