"""Surface tension of a liquid from a slab (ADR-0034 §3; user 2026-12-05).

* **Per run** (``slab_produce``): γ = (L_z / 2) ⟨P_zz − (P_xx + P_yy) / 2⟩ (Kirkwood and Buff 1949; two surfaces),
  from the block means of the pressure tensor (``slab_pressure.dat``), the SE from ten batches of them;
  1 atm·Å = 0.0101325 mN/m.
* **The density profile** (``slab_density.dat``, 1 Å slabs), each block re-centred on the slab's centre of mass (the
  slab may drift along z) before averaging: the bulk density of the slab's middle half, the vapour's beyond both
  interfaces, the slab's thickness where the density crosses halfway between them, and each interface's 10–90 width.
  Checked: the slab at least 4 nm thick (ADR-0034 §3), a flat middle (it reached the bulk), the vapour thin, and
  the middle's density against the same liquid's settled NPT density earlier in the log (a slab that lost its
  long-range cohesion swells: on 2026-12-06 pppm/disp with ``disp/auto yes`` gave 0.732 against 0.780 g/cm³).
* **Dispersion:** ``pppm/disp`` by default; the plain cutoff without the tail correction is labelled (it misses the
  long-range dispersion, which lowers γ).
* **Group:** mean ± SE over the replicas.
* **References:** ``system/references.json`` ``surface_tension`` (``gamma_mN_m``, ``T_K``, ``source``).
"""
from __future__ import annotations

import math
import re
from pathlib import Path
from typing import ClassVar

import numpy as np

from ..analysis.weld import read_profile
from ..io.lammps_log import parse_log
from ..protocol import references as refs
from ..protocol.properties import SurfaceTension
from ..protocol.property_stages import SLAB_DENSITY, SLAB_PRESSURE
from ..protocol.stages import Schema
from . import feasibility as fz
from .base import Need, PropertyModule, mean_se
from .transport import Z_AGREES

UNIT = "mN/m"
ATM_A_MN_M = 0.0101325                       # 1 atm·Å in mN/m
N_BATCH = 10
MIN_THICKNESS_A = 40.0                       # ADR-0034 §3: slab ≥ 4 nm
CUTOFF_LABEL = ("the plain cutoff without the tail correction: the long-range dispersion is missing, so γ is too low "
                "(often by several mN/m)")


def slab_box(folder: Path) -> tuple[float, float, float] | None:
    log = Path(folder) / "log.lammps"
    if not log.exists():
        return None
    m = re.findall(r"MOLFORGE_SLAB_BOX ([\d.eE+-]+) ([\d.eE+-]+) ([\d.eE+-]+)",
                   log.read_text(encoding="utf-8", errors="replace"))
    return tuple(float(x) for x in m[-1]) if m else None


def npt_density(folder: Path) -> float | None:
    """The liquid's settled density before the slab: the mean of the last half of the log's NPT rows (thermo blocks
    with Density and Volume columns whose volume changes), or None when the log has none."""
    log = Path(folder) / "log.lammps"
    if not log.exists():
        return None
    rows = []
    for b in parse_log(log).blocks:
        cols = [c.lower() for c in b.columns]
        if b.kind != "md" or "density" not in cols or "volume" not in cols or len(b.rows) < 2:
            continue
        v = b.column("Volume")
        if float(v.max() - v.min()) > 1e-9 * float(abs(v).max()):
            rows.extend(b.column("Density").tolist())
    if len(rows) < 4:
        return None
    return float(np.mean(rows[len(rows) // 2:]))


def centred(z: np.ndarray, rho: np.ndarray) -> np.ndarray:
    """``rho`` rolled so the slab's centre of mass (a circular mean over the periodic z) sits in the middle bin."""
    n = len(z)
    th = 2.0 * np.pi * np.arange(n) / n
    w = np.clip(rho, 0.0, None)
    c = math.atan2(float(np.sum(w * np.sin(th))), float(np.sum(w * np.cos(th))))
    k = int(round(c / (2.0 * np.pi) * n)) % n
    return np.roll(rho, n // 2 - k)


def _crossing(x: np.ndarray, y: np.ndarray, level: float) -> float:
    """First x where ``y`` (monotonic enough) crosses ``level``, linearly interpolated."""
    s = np.sign(y - level)
    idx = np.nonzero(s[:-1] * s[1:] <= 0)[0]
    if not len(idx):
        return float("nan")
    i = int(idx[0])
    if y[i + 1] == y[i]:
        return float(x[i])
    return float(x[i] + (level - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i]))


def profile_stats(z: np.ndarray, rho: np.ndarray) -> dict:
    """Bulk and vapour densities, thickness and the two 10–90 widths of a centred profile (Å, g/cm³)."""
    n = len(z)
    dz = float(z[1] - z[0]) if n > 1 else 1.0
    zz = (np.arange(n) - n // 2) * dz
    half0 = 0.5 * float(rho.max())
    t0 = float(np.sum(rho > half0)) * dz
    mid = np.abs(zz) < t0 / 4.0
    bulk = float(rho[mid].mean())
    far = np.abs(zz) > t0 / 2.0 + 10.0
    vap = float(rho[far].mean()) if far.any() else 0.0
    half = 0.5 * (bulk + vap)
    thick = float(np.sum(rho > half)) * dz
    widths = []
    for sgn in (1, -1):                                     # the upper interface, then the lower (mirrored)
        sel = sgn * zz >= 0
        x, y = sgn * zz[sel], rho[sel]
        order = np.argsort(x)
        x, y = x[order], y[order]
        a = _crossing(x, y, vap + 0.9 * (bulk - vap))
        b = _crossing(x, y, vap + 0.1 * (bulk - vap))
        widths.append(b - a)
    flat = float(rho[mid].std() / bulk) if bulk > 0 else float("inf")
    return {"bulk_g_cm3": bulk, "vapour_g_cm3": vap, "thickness_A": thick, "widths_10_90_A": widths,
            "middle_rel_sd": flat, "z": zz.tolist(), "rho": rho.tolist()}


def slab_job(folder: Path, run: dict, analysis: dict) -> dict:
    folder = Path(folder)
    box = slab_box(folder)
    if box is None:
        raise ValueError(f"{folder}: the log has no MOLFORGE_SLAB_BOX")
    lz = box[2]
    d = np.loadtxt(folder / SLAB_PRESSURE, comments="#", ndmin=2)
    if len(d) < N_BATCH:
        raise ValueError(f"{folder / SLAB_PRESSURE}: fewer than {N_BATCH} blocks")
    g_blocks = 0.5 * lz * (d[:, 3] - 0.5 * (d[:, 1] + d[:, 2])) * ATM_A_MN_M
    gamma = float(g_blocks.mean())
    nb = len(g_blocks) // N_BATCH
    batches = [float(g_blocks[b * nb:(b + 1) * nb].mean()) for b in range(N_BATCH)]
    se = float(np.std(batches, ddof=1) / math.sqrt(N_BATCH))
    frames = read_profile(folder / SLAB_DENSITY)
    if not frames:
        raise ValueError(f"{folder / SLAB_DENSITY}: no complete profile")
    nbin = min(len(f[2]) for f in frames)
    z = frames[0][1][:nbin]
    rho = np.mean([centred(z, f[2][:nbin]) for f in frames], axis=0)
    prof = profile_stats(z, rho)
    problems = []
    if prof["thickness_A"] < MIN_THICKNESS_A:
        problems.append(f"the slab is {prof['thickness_A']:.0f} Å thick, under {MIN_THICKNESS_A:g} Å: a taller liquid "
                        "box (its interfaces may overlap)")
    if prof["middle_rel_sd"] > float(analysis["flat_tol"]):
        problems.append(f"the slab's middle varies by {100 * prof['middle_rel_sd']:.1f} %: it has not reached a flat "
                        "bulk region")
    if prof["vapour_g_cm3"] > float(analysis["vapour_tol"]) * prof["bulk_g_cm3"]:
        problems.append(f"the vapour holds {100 * prof['vapour_g_cm3'] / prof['bulk_g_cm3']:.1f} % of the bulk density")
    npt = npt_density(folder)
    if npt and abs(prof["bulk_g_cm3"] / npt - 1.0) > float(analysis["npt_tol"]):
        problems.append(f"the slab's middle is {prof['bulk_g_cm3']:.4f} g/cm³ against {npt:.4f} under NPT before it "
                        f"({100 * (prof['bulk_g_cm3'] / npt - 1.0):+.1f} %): the slab's interactions differ from the "
                        "bulk's (missing long-range dispersion lowers both the density and γ)")
    return {"kind": "surface_tension", "T": float(run["T"]), "liquid": str(run.get("liquid") or ""), "gamma": gamma,
            "gamma_se": se, "Lz_A": lz, "area_A2": box[0] * box[1], "blocks": int(len(g_blocks)),
            "pppm_disp": bool(int(run.get("pppm_disp", 1))), "profile": prof, "profile_blocks": len(frames),
            "npt_g_cm3": npt, "window_ps": fz.production_window_ps(run),
            "problems": problems}


class SurfaceTensionModule(PropertyModule):
    id = "surface_tension"
    name = "Surface tension (liquid slab, Kirkwood–Buff)"
    property = "surface_tension"
    version = "1"
    protocol = SurfaceTension
    cites = ("lammps",)
    analysis_schema: ClassVar[Schema] = {
        "flat_tol": (0.03, "", "the slab's middle is bulk when its density varies by less than this fraction"),
        "vapour_tol": (0.01, "", "the vapour may hold up to this fraction of the bulk density"),
        "npt_tol": (0.02, "", "the slab's middle may differ from the liquid's NPT density by this fraction"),
    }

    def default_job(self) -> str:
        return "slab"

    def needs(self, run, job):
        return [Need(SLAB_PRESSURE, "P_xx, P_yy, P_zz, block means", f"{run.get('sample_ps', 10.0)} ps", "sample_ps"),
                Need(SLAB_DENSITY, "the mass density in 1 Å slabs along z", f"{run.get('sample_ps', 10.0)} ps"),
                Need("log.lammps", "the slab box's lengths (MOLFORGE_SLAB_BOX)")]

    def analyse_run(self, folder, run, job, analysis):
        return slab_job(folder, run, analysis)

    def summarise(self, project, results, analysis):
        T = results[0]["T"]
        vals = [r["gamma"] for r in results]
        ses = [r["gamma_se"] for r in results]
        p = [r["profile"] for r in results]
        out = {"property": "surface_tension", "T": T, "n": len(results), "liquid": str(results[0].get("liquid") or ""),
               "gamma": list(mean_se(vals)) if len(vals) > 1 else [vals[0], ses[0]],
               "pppm_disp": all(r["pppm_disp"] for r in results),
               "bulk_g_cm3": [x["bulk_g_cm3"] for x in p], "vapour_g_cm3": [x["vapour_g_cm3"] for x in p],
               "thickness_A": [x["thickness_A"] for x in p], "widths_10_90_A": [x["widths_10_90_A"] for x in p],
               "middle_rel_sd": [x["middle_rel_sd"] for x in p], "npt_g_cm3": [r.get("npt_g_cm3") for r in results],
               "scatter": {"gamma": {"values": vals, "thermal_se": ses, "unit": UNIT,
                                     "window_ps": fz.mean_window(results)}}}
        ref = refs.get(project, "surface_tension") if project is not None else None
        if ref and abs(float(ref["T_K"]) - T) <= 1.0 and math.isfinite(out["gamma"][1]):
            u = float(ref.get("u") or 0.0)
            out["reference"] = {**ref, "z": (out["gamma"][0] - float(ref["gamma_mN_m"])) / math.hypot(out["gamma"][1], u)}
        return out

    def values(self, g):
        return [{"name": "γ" + ("" if g["pppm_disp"] else " (cutoff, no tail correction)"), "value": g["gamma"][0],
                 "se": g["gamma"][1], "unit": UNIT},
                {"name": "bulk density in the slab's middle", "value": float(np.mean(g["bulk_g_cm3"])),
                 "se": mean_se(g["bulk_g_cm3"])[1] if len(g["bulk_g_cm3"]) > 1 else None, "unit": "g/cm³"}]

    def checks(self, g):
        s = g["analysis_settings"]
        out = [{"name": "route", "outcome": "reported",
                "text": f"Kirkwood–Buff pressure anisotropy of a slab with two free surfaces, NVT, {g['T']:g} K, "
                        + ("pppm/disp" if g["pppm_disp"] else "plain cutoff") + f"; {g['n']} replica(s)"}]
        if not g["pppm_disp"]:
            out.append({"name": "dispersion", "outcome": "labelled", "text": CUTOFF_LABEL})
        th = g["thickness_A"]
        out.append({"name": "thickness", "outcome": "passed" if min(th) >= MIN_THICKNESS_A else "warning",
                    "text": f"{', '.join(f'{x:.0f}' for x in th)} Å (at least {MIN_THICKNESS_A:g} Å wanted)"})
        fl = g["middle_rel_sd"]
        out.append({"name": "bulk middle", "outcome": "passed" if max(fl) <= s["flat_tol"] else "warning",
                    "text": f"the middle half's density varies by {', '.join(f'{100 * x:.1f}' for x in fl)} %; bulk "
                            f"{', '.join(f'{x:.4f}' for x in g['bulk_g_cm3'])} g/cm³"})
        npt = g.get("npt_g_cm3") or []
        if npt and all(npt):
            dev = [b / n - 1.0 for b, n in zip(g["bulk_g_cm3"], npt)]
            out.append({"name": "against NPT", "outcome": "passed" if max(abs(x) for x in dev) <= s.get("npt_tol", 0.02)
                        else "warning",
                        "text": f"the middle against the NPT density before the slab ({', '.join(f'{x:.4f}' for x in npt)} "
                                f"g/cm³): {', '.join(f'{100 * x:+.1f}' for x in dev)} % (within "
                                f"{100 * s.get('npt_tol', 0.02):g} % wanted; outside it the slab's interactions are "
                                "not the bulk's)"})
        else:
            out.append({"name": "against NPT", "outcome": "reported",
                        "text": "not checked: the log has no NPT stage before the slab"})
        vr = [v / b if b else float("inf") for v, b in zip(g["vapour_g_cm3"], g["bulk_g_cm3"])]
        out.append({"name": "vapour", "outcome": "passed" if max(vr) <= s["vapour_tol"] else "warning",
                    "text": f"{', '.join(f'{100 * x:.2f}' for x in vr)} % of the bulk density"})
        w = [x for pair in g["widths_10_90_A"] for x in pair]
        out.append({"name": "interfaces", "outcome": "reported",
                    "text": f"10–90 widths {', '.join(f'{x:.1f}' for x in w)} Å"})
        ref = g.get("reference")
        if ref:
            out.append({"name": "reference", "outcome": "agrees" if abs(ref["z"]) <= Z_AGREES else "differs",
                        "text": f"γ against {ref['gamma_mN_m']:g} {UNIT} at {ref['T_K']:g} K ({ref['source']}): "
                                f"z = {ref['z']:+.1f}"})
        return out

    def labels(self, results, group):
        return {**super().labels(results, group), "T_K": group["T"],
                "dispersion": "pppm/disp" if group["pppm_disp"] else "cutoff, no tail correction"}

    def series(self, r):
        p = r["profile"]
        return {"x": "z from the slab's centre (Å)", "y": "density (g/cm³)",
                "curves": [{"name": "density profile", "x": p["z"], "y": p["rho"], "style": "line"}]}

    def feasibility(self, project, run, replicas, atoms, noise, structure=None, cost_su=None):
        sc = fz.replica_scatter(self.id, "gamma", atoms)
        th, basis = fz.thermal_part(None, sc, atoms, fz.production_window_ps(run))
        return [fz.verdict("γ", UNIT, None, "", th, sc, replicas, atoms, cost_su,
                           basis if th is not None else
                           "thermal part not modelled before the run: the batches of each run give it")]

    def scatter_quantities(self, group):
        sc = group.get("scatter") or {}
        return {"gamma": sc["gamma"]} if "gamma" in sc else {}
