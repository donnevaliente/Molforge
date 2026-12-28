"""Trim a LAMMPS log into a small test fixture, redacting local paths.

  python scripts/make_log_fixture.py <log.lammps> <out> [--head 360] [--tail 53]
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("log", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--head", type=int, default=360)
    ap.add_argument("--tail", type=int, default=53)
    a = ap.parse_args()
    lines = a.log.read_text(encoding="utf-8", errors="replace").splitlines()
    keep = lines[: a.head] + lines[-a.tail:]
    red = [re.sub(r"[A-Za-z]:\\Users\\[^\\]+\\", r"<HOME>\\", ln) for ln in keep]
    a.out.write_text("\n".join(red) + "\n", encoding="utf-8", newline="\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
