"""Streaming ``log.lammps`` / stdout parser: thermo blocks, warnings, errors, performance (ADR-0007).

Thermo columns can change between runs, so the log is parsed block by block: a header line that
starts with ``Step`` opens a block; numeric rows follow; ``Loop time of`` closes it.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

_PERF = re.compile(r"Performance:\s+([\d.]+)\s+ns/day.*?([\d.]+)\s+timesteps/s")
_LOOP = re.compile(r"Loop time of ([\d.eE+-]+) on (\d+) procs for (\d+) steps with (\d+) atoms")


@dataclass
class ThermoBlock:
    columns: list[str]
    rows: list[list[float]] = field(default_factory=list)
    kind: str = "md"                 # "minimize" blocks report iterations, not time: excluded from time series
    loop_time_s: float | None = None
    steps: int | None = None
    ns_per_day: float | None = None
    timesteps_per_s: float | None = None

    def array(self) -> np.ndarray:
        return np.array(self.rows, float).reshape(-1, len(self.columns))

    def column(self, name: str) -> np.ndarray:
        idx = [c.lower() for c in self.columns].index(name.lower())
        return self.array()[:, idx]


class LogParser:
    """Feed lines incrementally with ``feed(line)``; inspect ``blocks``, ``warnings``, ``errors``."""

    def __init__(self):
        self.blocks: list[ThermoBlock] = []
        self.warnings: list[str] = []
        self.errors: list[str] = []
        self._cur: ThermoBlock | None = None
        self._next_kind = "md"
        self.last_perf: tuple[float, float] | None = None

    def feed(self, line: str) -> ThermoBlock | None:
        """Returns the block a new thermo row was appended to (for live plotting), else None."""
        s = line.strip()
        if not s:
            return None
        if s.startswith("ERROR"):
            self.errors.append(s)
            return None
        if s.startswith("WARNING"):
            self.warnings.append(s)
            return None
        toks = s.split()
        # LAMMPS echoes each input command to the log; the last minimize/run before a thermo header
        # decides the block kind. (Older builds also print "Setting up ... minimization"; 29Aug2024
        # does not, so relying on that line alone mis-tagged minimisations as MD.)
        if self._cur is None and toks[0] in ("minimize", "minimize/kk"):
            self._next_kind = "minimize"
        elif self._cur is None and toks[0] in ("run", "rerun"):
            self._next_kind = "md"
        if "Setting up" in s and "minimization" in s:
            self._next_kind = "minimize"
        if toks[0] == "Step" and len(toks) > 1 and all(not _isnum(t) for t in toks):
            self._cur = ThermoBlock(toks, kind=self._next_kind)
            self._next_kind = "md"
            self.blocks.append(self._cur)
            return None
        if self._cur is not None:
            m = _LOOP.match(s)
            if m:
                self._cur.loop_time_s, self._cur.steps = float(m.group(1)), int(m.group(3))
                self._cur = None
                return None
            if len(toks) == len(self._cur.columns) and all(_isnum(t) for t in toks):
                self._cur.rows.append([float(t) for t in toks])
                return self._cur
            if not _isnum(toks[0]):
                self._cur = None
        m = _PERF.search(s)
        if m:
            self.last_perf = (float(m.group(1)), float(m.group(2)))
            if self.blocks:
                self.blocks[-1].ns_per_day, self.blocks[-1].timesteps_per_s = self.last_perf
        return None

    def series(self, name: str, include_minimize: bool = False) -> tuple[np.ndarray, np.ndarray]:
        """Concatenate a column across all MD blocks that have it, keyed by Step."""
        xs, ys = [], []
        for b in self.blocks:
            if b.kind == "minimize" and not include_minimize:
                continue
            if any(c.lower() == name.lower() for c in b.columns) and b.rows:
                xs.append(b.column("Step"))
                ys.append(b.column(name))
        if not xs:
            return np.zeros(0), np.zeros(0)
        return np.concatenate(xs), np.concatenate(ys)


def _isnum(t: str) -> bool:
    try:
        float(t)
        return True
    except ValueError:
        return False


def parse_log(path: str | Path) -> LogParser:
    p = LogParser()
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            p.feed(line)
    return p
