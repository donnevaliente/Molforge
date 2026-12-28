"""``labelling.sample_regions`` in its own process: RDKit's bond-order search lets no other thread run, so in a thread
of the window it still froze it (up to 50 s on an ionic crystal, 2026-12-26).

    python -m molforge.core.qm.sample_worker BOX.cjson OUT_FOLDER N RADIUS
"""
from __future__ import annotations

import sys
import tempfile
from pathlib import Path


def main(argv: list[str] | None = None) -> int:
    from ..io.cjson import read_cjson, write_cjson
    from .labelling import QMJobError, RegionError, sample_regions
    box, out, n, radius = (argv or sys.argv[1:])[:4]
    try:
        regs = sample_regions([read_cjson(box)], int(n), radius=float(radius))
    except (QMJobError, RegionError) as e:
        (Path(out) / "error.txt").write_text(str(e), encoding="utf-8")
        return 2
    for k, r in enumerate(regs):
        write_cjson(r, Path(out) / f"r{k:05d}.cjson")
    return 0


def sample(box, n: int, radius: float) -> list:
    """The regions, cut by the worker."""
    from .. import tools
    from ..io.cjson import read_cjson, write_cjson
    from .labelling import QMJobError
    with tempfile.TemporaryDirectory(prefix="molforge_regions_") as d:
        src = write_cjson(box, Path(d) / "box.cjson")
        out = Path(d) / "out"
        out.mkdir()
        r = tools.run([*tools.module_cmd("molforge.core.qm.sample_worker"), src, out, n, radius])
        if (out / "error.txt").exists():
            raise QMJobError((out / "error.txt").read_text(encoding="utf-8"))
        if r.returncode != 0:
            raise QMJobError("cutting the regions failed: " + ((r.stderr or "").strip().splitlines() or ["no message"])[-1])
        return [read_cjson(p) for p in sorted(out.glob("r*.cjson"))]


if __name__ == "__main__":
    raise SystemExit(main())
