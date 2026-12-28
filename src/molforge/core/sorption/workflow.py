"""The sorption steps the command line (and later the window) call (ADR-0039): a host from a crystal file and a
framework model, an isotherm planned as prepared run folders, a pilot that times one run here, the replicas of each
pressure combined, and the table written as CSV.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np

from ..build import crystal as cr
from . import framework as fw
from . import run as sr
from .inputs import MCSettings
from .sorbates import Sorbate


def host_from(framework_file: Path, model: fw.FrameworkModel, repeats: tuple[int, int, int] | None = None) -> sr.Host:
    """The simulation cell: the crystal repeated enough for the model's cutoff (minimum image) unless ``repeats``
    says otherwise."""
    c = cr.read_crystal(framework_file)
    rep = tuple(repeats) if repeats else fw.repeats_for(c.cell, model.cutoff)
    cells = int(np.prod(rep))
    big = cr.supercell(c, list(rep)) if cells > 1 else c
    return sr.Host(big, model, cells)


def empty_box(length: float = 30.0, cutoff: float = 14.0, tail: bool = True) -> sr.Host:
    """No framework: a cubic box of bulk gas, to measure the sorbate model's own equation of state (its density
    against Peng-Robinson or NIST). One non-interacting placeholder atom stands in for the framework."""
    c = cr.Crystal("box", np.array([18]), np.zeros((1, 3)), np.eye(3) * float(length))
    model = fw.FrameworkModel("empty box", {"Ar": (0.0, 1.0, 0.0)}, cutoff, tail,
                              "no framework (bulk gas); one non-interacting placeholder atom", True)
    return sr.Host(c, model, 1)


def model_from(spec: str | Path) -> fw.FrameworkModel:
    if str(spec).lower() in ("trappe-zeo", "trappe_zeo", "trappezeo"):
        return fw.trappe_zeo()                          # refuses until the paper's values are given as a file
    return fw.load_model(spec)


def plan_isotherm(folder: Path, host: sr.Host, sorbate: Sorbate, T: float, pressures: list[float], replicas: int = 1,
                  cfg: MCSettings | None = None, pore_volume_A3: float | None = None, seed: int = 1000) -> list[Path]:
    """One prepared folder per pressure and replica: ``p03_r2`` is the fourth pressure's second replica."""
    runs = []
    for k, P in enumerate(pressures):
        for r in range(1, replicas + 1):
            d = Path(folder) / f"p{k:02d}_r{r}"
            sr.prepare_gcmc(host, sorbate, T, P, d, seed=seed + 100 * k + r, cfg=cfg, pore_volume_A3=pore_volume_A3,
                            replica=r)
            runs.append(d)
    return runs


def pilot(folder: Path, host: sr.Host, sorbate: Sorbate, T: float, P_bar: float, cfg: MCSettings,
          steps: int = 300) -> dict:
    """Time a short run at ``P_bar`` (the highest pressure: the most molecules) here, on one core. The seconds per
    step include LAMMPS's start-up, so the projection errs long."""
    pc = MCSettings(**{**cfg.__dict__, "steps": steps, "sample": max(1, min(cfg.sample, steps // 10))})
    sr.prepare_gcmc(host, sorbate, T, P_bar, folder, seed=7, cfg=pc)
    wall = sr.execute(folder)
    res = sr.finish(folder)
    per_step = wall / steps
    return {"s_per_step": per_step, "hours_per_run": per_step * cfg.steps / 3600.0, "P_bar": P_bar, "steps": steps,
            "acceptance": res.get("acceptance"), "N_end": res.get("N")}


def combine(results: dict[str, dict]) -> list[dict]:
    """Rows by pressure: replicas combined (mean; SE the larger of the propagated and the between-replica one)."""
    by_p: dict[float, list[dict]] = {}
    for r in results.values():
        if "P_bar" in r:
            by_p.setdefault(float(r["P_bar"]), []).append(r)
    rows = []
    for P, rs in sorted(by_p.items()):
        row = {"P_bar": P, "fugacity_bar": rs[0]["fugacity_bar"], "phi": rs[0]["phi"], "replicas": len(rs)}
        row["pr_density_mol_L"] = rs[0].get("pr_density_mol_L")
        for key in ("per_cell", "mol_per_kg", "excess_mol_per_kg", "q_st_kJ", "density_mol_L"):
            vals = [r.get(key) for r in rs]
            if any(v is None or not np.isfinite(v) for v in vals):
                continue
            ses = [r.get({"per_cell": "per_cell_se", "mol_per_kg": "mol_per_kg_se", "q_st_kJ": "q_st_se",
                          "excess_mol_per_kg": "mol_per_kg_se", "density_mol_L": "density_mol_L_se"}[key]) or 0.0
                   for r in rs]
            prop = math.sqrt(sum(s ** 2 for s in ses)) / len(rs)
            between = float(np.std(vals, ddof=1) / math.sqrt(len(rs))) if len(rs) > 1 else 0.0
            row[key] = float(np.mean(vals))
            row[key + "_se"] = max(prop, between)
        row["equilibrated"] = all(r["drift"]["equilibrated"] for r in rs)
        row["truncated"] = sum(1 for r in rs if r.get("truncated"))
        ins = [r["acceptance"]["insertion"] for r in rs if r.get("acceptance") and r["acceptance"].get("insertion")]
        row["insertion_acceptance"] = float(np.mean(ins)) if ins else None
        rows.append(row)
    return rows


COLUMNS = ("P_bar", "fugacity_bar", "phi", "replicas", "per_cell", "per_cell_se", "mol_per_kg", "mol_per_kg_se",
           "excess_mol_per_kg", "excess_mol_per_kg_se", "q_st_kJ", "q_st_kJ_se", "density_mol_L",
           "density_mol_L_se", "pr_density_mol_L", "insertion_acceptance", "equilibrated", "truncated")


BOX_ONLY = ("P_bar", "fugacity_bar", "phi", "replicas", "density_mol_L", "density_mol_L_se", "pr_density_mol_L",
            "insertion_acceptance", "equilibrated")


def write_csv(rows: list[dict], path: Path, head: list[str], bulk: bool = False) -> Path:
    """The isotherm table; ``bulk`` (an empty box) keeps only the density columns (no framework, no mol/kg)."""
    path = Path(path)
    cols = BOX_ONLY if bulk else COLUMNS
    with path.open("w", newline="", encoding="utf-8") as f:
        for h in head:
            f.write(f"# {h}\n")
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in cols})
    return path


def head_lines(meta: dict) -> list[str]:
    return [f"sorbate {meta.get('sorbate')}: {meta.get('sorbate_source')}",
            f"framework model {meta.get('framework')}: {meta.get('framework_source')}"
            + ("" if meta.get("framework_checked") else " (values not yet checked against the source)"),
            f"T {meta.get('T')} K; cutoff {meta.get('cutoff')} Å, tail corrections {'on' if meta.get('tail') else 'off'}",
            "fugacity: Peng-Robinson (eos.py, constants of Poling et al. 5th ed., to be checked)",
            "loading: absolute; excess only when a helium pore volume was given; SE: block-averaged, replicas combined"]


def read_meta(run: Path) -> dict:
    return json.loads((Path(run) / "meta.json").read_text(encoding="utf-8"))


def read_reference(path: Path) -> dict:
    """A reference isotherm to lay beside the result: a CSV with ``P_bar`` and one of ``mol_per_kg``, ``per_cell`` or
    ``density_mol_L`` (optionally ``*_se``), and a ``# label: ...`` comment line naming its source."""
    path = Path(path)
    label = path.stem
    lines = []
    for ln in path.read_text(encoding="utf-8").splitlines():
        if ln.startswith("#"):
            if ln[1:].strip().lower().startswith("label:"):
                label = ln.split(":", 1)[1].strip()
            continue
        if ln.strip():
            lines.append(ln)
    rows = list(csv.DictReader(lines))
    if not rows or "P_bar" not in rows[0]:
        raise ValueError(f"{path.name}: a reference needs a P_bar column")
    unit = next((u for u in ("mol_per_kg", "per_cell", "density_mol_L") if u in rows[0]), None)
    if unit is None:
        raise ValueError(f"{path.name}: give mol_per_kg, per_cell or density_mol_L beside P_bar")
    P = np.array([float(r["P_bar"]) for r in rows])
    y = np.array([float(r[unit]) for r in rows])
    se = np.array([float(r[unit + "_se"]) for r in rows]) if unit + "_se" in rows[0] else None
    return {"label": label, "unit": unit, "P_bar": P, "y": y, "se": se}


LABELS = {"mol_per_kg": "absolute loading (mol/kg)", "per_cell": "molecules per unit cell",
          "density_mol_L": "gas density (mol/L)", "excess_mol_per_kg": "excess loading (mol/kg)"}


def plot_isotherm(rows: list[dict], stem: Path, title: str, references: list[dict] | None = None,
                  unit: str | None = None) -> list[Path]:
    """The isotherm with its SE bars (MolForge's figure style, PNG and SVG), references as open markers; a bulk-gas
    box shows its density beside Peng–Robinson. The pressure axis is logarithmic when the points span two decades."""
    from ..analysis.pipeline.export import OKABE_ITO, _axes, save_figure
    references = references or []
    bulk = rows and rows[0].get("density_mol_L") is not None and rows[0].get("mol_per_kg") is None
    unit = unit or ("density_mol_L" if bulk else references[0]["unit"] if references else "mol_per_kg")
    P = np.array([r["P_bar"] for r in rows], float)
    y = np.array([r.get(unit, np.nan) for r in rows], float)
    se = np.array([r.get(unit + "_se", 0.0) or 0.0 for r in rows], float)
    plt, fig, ax = _axes((6.4, 4.0))
    ax.errorbar(P, y, yerr=se, color=OKABE_ITO[0], marker="o", ms=4.5, lw=1.2, capsize=2.5, label="MolForge GCMC")
    if bulk:
        ax.plot(P, [r.get("pr_density_mol_L") for r in rows], color="#444444", ls="--", lw=1.0,
                label="Peng-Robinson")
    for k, ref in enumerate(references):
        if ref["unit"] != unit:
            continue
        ax.errorbar(ref["P_bar"], ref["y"], yerr=ref["se"], color=OKABE_ITO[(k + 1) % len(OKABE_ITO)], marker="s",
                    mfc="none", ms=5, lw=0, elinewidth=0.8, capsize=2, label=ref["label"])
    every = np.concatenate([P] + [r["P_bar"] for r in references if r["unit"] == unit])
    if every.size and every.min() > 0 and every.max() / every.min() >= 100:
        ax.set_xscale("log")
    ax.set_xlabel("pressure (bar)")
    ax.set_ylabel(LABELS.get(unit, unit))
    ax.set_title(title, fontsize=9)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    paths = save_figure(fig, stem)
    plt.close(fig)
    return paths


def title_for(meta: dict) -> str:
    host = "bulk gas" if meta.get("framework") == "empty box" else meta.get("framework", "")
    return f"{meta.get('sorbate', '').upper()} — {host}, {meta.get('T', 0):g} K"


def cluster_seconds_per_step(run: Path) -> float | None:
    """Seconds per Monte Carlo step that a returned run took on the cluster (its log's loop time / steps)."""
    import re
    log = Path(run) / "log.lammps"
    if not log.exists():
        return None
    m = re.findall(r"Loop time of ([0-9.eE+-]+) on \d+ procs for (\d+) steps", log.read_text(errors="replace"))
    if not m:
        return None
    secs, steps = sum(float(a) for a, _ in m), sum(int(b) for _, b in m)
    return secs / steps if steps else None


def plan_continuation(src_runs: list[Path], folder: Path, steps: int, seed0: int = 5000) -> tuple[list[Path], float]:
    """Continuation folders for returned runs (``run.continue_run``) and the projected hours of the slowest, from
    the runs' own cluster timing."""
    out, worst = [], 0.0
    for k, src in enumerate(src_runs):
        dst = Path(folder) / src.name
        sr.continue_run(src, dst, steps, seed0 + k)
        s = cluster_seconds_per_step(src)
        if s:
            worst = max(worst, s * steps / 3600.0)
        out.append(dst)
    return out, worst


def cluster_seconds_per_attempt(bundle_dir: Path) -> tuple[float, str] | None:
    """The slowest returned run's cluster seconds per Monte Carlo attempt (exchange or move; each costs one full
    energy) and its name, from a returned bundle's logs: the timing of a framework at its full loading, which a
    pilot here cannot give."""
    import re
    worst = None
    for run in sorted((Path(bundle_dir) / "runs").glob("*")):
        s = cluster_seconds_per_step(run)
        inp = run / "in.gcmc"
        if not s or not inp.exists():
            continue
        m = re.search(r"^fix\s+\S+\s+\S+\s+gcmc\s+\d+\s+(\d+)\s+(\d+)", inp.read_text(), re.M)
        if not m or int(m.group(1)) + int(m.group(2)) == 0:
            continue
        per = s / (int(m.group(1)) + int(m.group(2)))
        if worst is None or per > worst[0]:
            worst = (per, run.name)
    return worst
