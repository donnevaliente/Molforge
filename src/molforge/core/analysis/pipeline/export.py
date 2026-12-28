"""Results to files (ADR-0026 §4): every table to CSV with provenance lines, every plot to PNG (300 dpi) and SVG."""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

OKABE_ITO = ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#F0E442"]


def _version() -> str:
    try:
        from importlib.metadata import version
        return version("molforge")
    except Exception:
        return "unknown"


def provenance(pipeline, modifier_index: int | None, table) -> list[str]:
    """The comment lines at the top of a CSV: sources, pipeline hash, MolForge version, units, topology source and
    the modifier's defining settings."""
    lines = [f"MolForge {_version()} analysis pipeline {pipeline.name or '(unsaved)'}",
             f"pipeline hash: {pipeline.key()}"]
    root = getattr(pipeline.source, "root", None)
    for p in pipeline.source.files():
        try:
            size = p.stat().st_size
        except OSError:
            size = "missing"
        shown = p
        if root is not None:
            try:
                shown = p.relative_to(root)
            except ValueError:
                pass
        lines.append(f"source: {shown.as_posix()} ({size} bytes)")
    if modifier_index is not None:
        m = pipeline.modifiers[modifier_index]
        lines.append(f"modifier: {type(m).__name__} {m.settings()}")
    if table.units:
        lines.append("units: " + ", ".join(f"{k} [{v}]" for k, v in table.units.items()))
    for k, v in table.meta.items():
        lines.append(f"{k}: {v}")
    return lines


def write_csv(table, path: str | Path, comments: list[str] | None = None) -> Path:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    cols = list(table.columns)
    with p.open("w", newline="", encoding="utf-8") as f:
        for c in comments or []:
            f.write(f"# {c}\n")
        w = csv.writer(f)
        w.writerow(cols)
        data = [table.columns[c] for c in cols]
        for i in range(len(table)):
            w.writerow([_fmt(d[i]) for d in data])
    return p


def _fmt(v) -> str:
    if isinstance(v, np.integer | int) and not isinstance(v, bool):
        return str(int(v))
    if isinstance(v, np.floating | float):
        return f"{float(v):.8g}"
    return str(v)


def read_csv(path: str | Path) -> tuple[list[str], dict[str, np.ndarray]]:
    """The comment lines and the columns of a CSV written by :func:`write_csv` (numbers as floats)."""
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    comments = [ln[2:] for ln in lines if ln.startswith("# ")]
    body = [ln for ln in lines if not ln.startswith("#")]
    rows = list(csv.reader(body))
    head, rows = rows[0], rows[1:]
    out = {}
    for k, h in enumerate(head):
        col = [r[k] for r in rows]
        try:
            out[h] = np.array([float(x) for x in col])
        except ValueError:
            out[h] = np.array(col, dtype=object)
    return comments, out


def save_figure(fig, stem: str | Path) -> list[Path]:
    stem = Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    out = [stem.with_suffix(".png"), stem.with_suffix(".svg")]
    fig.savefig(out[0], dpi=300)
    fig.savefig(out[1])
    return out


def _axes(figsize=(6.4, 3.6)):
    import matplotlib.pyplot as plt
    plt.switch_backend("Agg")
    fig, ax = plt.subplots(figsize=figsize)
    ax.grid(alpha=0.25, lw=0.6)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    return plt, fig, ax


def plot_table(table, stem: str | Path, x: str | None = None, ys: list[str] | None = None,
               mean_of_last_half: bool = False, xlabel: str | None = None, ylabel: str | None = None,
               marks: list[tuple[float, float, str]] | None = None) -> list[Path]:
    """The table's numeric columns against its first (or ``x``), one line each, in the figure style of
    ``analysis/thermo.plot``. ``mean_of_last_half``: a dashed line at each series' mean over its last half.
    ``xlabel``/``ylabel`` replace the column-name labels; ``marks`` are (x, y, text) labels set just above
    points of the curve, e.g. a powder pattern's hkl. A single series without means gets no legend: the y
    label names it."""
    cols = [c for c, v in table.columns.items() if np.issubdtype(np.asarray(v).dtype, np.number)]
    if len(cols) < 2:
        return []
    x = x or cols[0]
    ys = ys or [c for c in cols if c != x and c not in ("step", "time_ps")] or [c for c in cols if c != x]
    plt, fig, ax = _axes()
    xv = table.columns[x]
    for k, c in enumerate(ys):
        colr = OKABE_ITO[k % len(OKABE_ITO)]
        yv = np.asarray(table.columns[c], float)
        ax.plot(xv, yv, color=colr, lw=1.4, label=c)
        if mean_of_last_half and len(yv):
            tail = yv[int(len(yv) * 0.5):]
            ax.axhline(tail.mean(), color=colr, lw=0.8, ls="--",
                       label=f"mean of last half {tail.mean():.4f} ± {tail.std():.4f}")
    for mx, my, text in marks or []:
        ax.annotate(text, (mx, my), xytext=(0, 4), textcoords="offset points", ha="center", va="bottom",
                    fontsize=7, color="#444444")
    if marks:
        ax.set_ylim(top=ax.get_ylim()[1] * 1.08)
    unit = table.units.get(x)
    ax.set_xlabel(xlabel or (f"{x} ({unit})" if unit else x))
    if ylabel:
        ax.set_ylabel(ylabel)
    elif len(ys) == 1:
        u = table.units.get(ys[0])
        ax.set_ylabel(f"{ys[0]} ({u})" if u else ys[0])
    if len(ys) > 1 or mean_of_last_half:
        ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    paths = save_figure(fig, stem)
    plt.close(fig)
    return paths


def export_results(pipeline, folder: str | Path, progress=None, cancel=None) -> list[Path]:
    """Every whole-trajectory result of ``pipeline`` to ``folder``: one CSV per table (with provenance lines) and
    the modifier's figures. Returns the paths written."""
    folder = Path(folder)
    written: list[Path] = []
    for j, tables in pipeline.all_results(progress, cancel).items():
        m = pipeline.modifiers[j]
        stem = folder / f"{j + 1:02d}_{type(m).__name__}"
        for t in tables.values():
            written.append(write_csv(t, stem.with_name(f"{stem.name}_{t.name}.csv"), provenance(pipeline, j, t)))
        written += m.figures(tables, stem)
    return written
