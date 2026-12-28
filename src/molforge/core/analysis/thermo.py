"""Thermo analysis from ``log.lammps``: series export (CSV) and figures (PNG/SVG), headless."""
from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..io.lammps_log import LogParser, parse_log

# Okabe–Ito categorical palette (design-system §8)
OKABE_ITO = ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#F0E442"]


@dataclass
class Series:
    name: str
    step: np.ndarray
    value: np.ndarray
    time_ps: np.ndarray | None = None


def series(log: str | Path | LogParser, column: str, timestep_fs: float | None = None) -> Series:
    p = log if isinstance(log, LogParser) else parse_log(log)
    st, val = p.series(column)
    tps = None
    for b in p.blocks:
        if any(c.lower() == "time" for c in b.columns):
            tps = p.series("Time")[1] / 1000.0  # LAMMPS 'time' is in fs for units real
            break
    if tps is None and timestep_fs:
        tps = st * timestep_fs / 1000.0
    return Series(column, st, val, tps if tps is not None and len(tps) == len(st) else None)


def block_average(s: Series, last_fraction: float = 0.5) -> tuple[float, float]:
    n = len(s.value)
    tail = s.value[int(n * (1 - last_fraction)):]
    return float(tail.mean()), float(tail.std())


def export_csv(series_list: list[Series], path: str | Path) -> Path:
    p = Path(path)
    with p.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        base = series_list[0]
        head = ["step"] + (["time_ps"] if base.time_ps is not None else []) + [s.name for s in series_list]
        w.writerow(head)
        for i in range(len(base.step)):
            row = [int(base.step[i])] + ([f"{base.time_ps[i]:.6g}"] if base.time_ps is not None else [])
            row += [f"{s.value[i]:.8g}" for s in series_list]
            w.writerow(row)
    return p


def plot(s: Series, path: str | Path, ylabel: str, reference: float | None = None, ref_label: str = "") -> Path:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6.4, 3.6), dpi=150)
    x = s.time_ps if s.time_ps is not None else s.step
    ax.plot(x, s.value, color=OKABE_ITO[0], lw=1.4, label=s.name)
    mean, sd = block_average(s)
    ax.axhline(mean, color=OKABE_ITO[0], lw=0.8, ls="--", label=f"mean of last half {mean:.4f} ± {sd:.4f}")
    if reference is not None:
        ax.axhline(reference, color=OKABE_ITO[3], lw=1.0, label=ref_label or f"reference {reference}")
    ax.set_xlabel("time (ps)" if s.time_ps is not None else "step")
    ax.set_ylabel(ylabel)
    ax.grid(alpha=0.25, lw=0.6)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    p = Path(path)
    fig.savefig(p)
    plt.close(fig)
    return p
