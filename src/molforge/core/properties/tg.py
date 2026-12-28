"""Glass transition from a cooling scan (ADR-0023 §5, ADR-0028).

Per job: the mean specific volume (1/ρ) of the last part of each temperature step from ``tg_density.dat``, the
bilinear and hyperbola Tg, their fit-range sensitivity, and the thermal expansion of glass and rubber
(``analysis/tg.py``).

**Thermal expansion (ADR-0031 §2, user 2026-12-03).** Each line's α_V = (dv/dT) / v̄ comes from its own straight-line
fit over the steps at least ``margin_K`` from Tg, so the glass line does not reach into the transition; with fewer
than three such steps, the bilinear fit's slope is used and the check warns. α_L = α_V / 3 in ppm/K, labelled
"isotropic assumption". It is a cooling-scan α, at the scan's rate; the ``thermal_expansion`` protocol gives the
equilibrium one. Per group: each fit's mean ± SE and the range of the sensitivity scan. The cooling rate is in
every result: a simulated Tg means nothing without it.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import ClassVar

import numpy as np

from ..analysis import tg as tga
from ..protocol.properties import TgScan
from ..protocol.stages import Schema
from . import feasibility as fz
from .base import Need, PropertyModule, mean_se


def temperatures(run: dict) -> list[float]:
    hi, lo, st = float(run["T_high"]), float(run["T_low"]), float(run["step"])
    return [hi - k * st for k in range(int(round((hi - lo) / st)) + 1)]


def tg_points(path: Path, temps: list[float], ps_per_step: float, timestep_fs: float = 1.0,
              keep: float = 0.5) -> dict:
    """The specific volume of each step, the mean of its last ``keep`` fraction, with its SE."""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)            # an empty file: said below, in MolForge's words
        data = np.loadtxt(path, ndmin=2)
    if data.size == 0 or data.shape[1] < 3:
        raise ValueError(f"{path}: no density samples: the scan stopped before its first sample")
    step, T, rho = data[:, :3].T
    per = int(round(ps_per_step * 1000 / timestep_fs))
    k = ((step - 1) // per).astype(int)
    v, se, tm = [], [], []
    for s in range(len(temps)):
        m = k == s
        if m.sum() < 2:
            raise ValueError(f"{path}: no density samples for step {s + 1} ({temps[s]:g} K): the scan did not finish")
        x = 1.0 / rho[m]
        h = len(x) - max(2, int(round(len(x) * keep))) if keep != 0.5 else len(x) // 2
        v.append(float(x[h:].mean()))
        se.append(float(x[h:].std(ddof=1) / math.sqrt(len(x) - h)))
        tm.append(float(T[m][h:].mean()))
    return {"T": temps, "v": v, "v_se": se, "T_measured": tm}


def tg_job(folder: Path, settings: dict, analysis: dict | None = None) -> dict:
    a = TgModule().analysis_values(analysis)
    temps = temperatures(settings)
    hi, lo = temps[0], temps[-1]
    pts = tg_points(Path(folder) / "tg_density.dat", temps, float(settings["ps_per_step"]), keep=a["keep_fraction"])
    T, v = np.array(temps), np.array(pts["v"])
    bl = tga.bilinear(T, v, margin=a["margin_K"])
    hy = tga.hyperbola(T, v, bl)
    lows = [lo + a["range_step_K"] * k for k in range(int(a["low_shifts"]))]
    highs = [hi - a["range_step_K"] * k for k in reversed(range(int(a["high_shifts"])))]
    vg = float(np.interp(bl["Tg"], T[::-1], v[::-1]))
    tg, margin = bl["Tg"], float(a["margin_K"])
    exp = {"glass": expansion(T, v, T <= tg - margin, bl["slope_glass"] / vg),
           "rubber": expansion(T, v, T >= tg + margin, bl["slope_melt"] / vg)}
    for e in exp.values():
        e["margin_K"] = margin
    return {"kind": "tg", **pts, "cooling_rate_K_per_ns": float(settings["step"]) / float(settings["ps_per_step"])
            * 1000.0, "bilinear": bl, "hyperbola": hy, "sensitivity": tga.sensitivity(T, v, lows, highs),
            "expansion": exp, "alpha_V_glass_per_K": exp["glass"]["alpha_V_per_K"],
            "alpha_V_rubber_per_K": exp["rubber"]["alpha_V_per_K"]}


def expansion(T: np.ndarray, v: np.ndarray, sel: np.ndarray, fallback: float) -> dict:
    """α_V and α_L of one line: a straight-line fit of v over the selected steps, α_V = slope / mean v; with fewer
    than three steps, ``fallback`` (the bilinear slope / v(Tg))."""
    sel = np.asarray(sel, bool)
    if sel.sum() >= 3:
        slope = float(np.polyfit(T[sel], v[sel], 1)[0])
        aV, rng, own = slope / float(v[sel].mean()), [float(T[sel].min()), float(T[sel].max())], True
    else:
        aV, rng, own = float(fallback), None, False
    return {"alpha_V_per_K": aV, "alpha_L_ppm_K": aV / 3.0 * 1e6, "range_K": rng, "n": int(sel.sum()), "own_fit": own}


WIDTH_BOUND_K = 495.0          # the hyperbola's width c is bounded at 500 K (analysis/tg.py); at it: no transition


def tg_group(results: list[dict]) -> dict:
    out = {"property": "tg", "n": len(results), "cooling_rate_K_per_ns": results[0]["cooling_rate_K_per_ns"]}
    Ts = [float(t) for r in results for t in r.get("T", [])]
    out["scan_K"] = [min(Ts), max(Ts)] if Ts else None
    for k in ("bilinear", "hyperbola"):
        # a hyperbola whose T0 sits on the edge of the data is not identified (analysis/tg.py): it is listed per
        # replica but left out of the mean, and the check says which end of the scan to extend
        edge = [bool(r[k].get("Tg_at_edge")) for r in results]
        kept = [r[k]["Tg"] for r, e in zip(results, edge) if not e]
        m, se = mean_se(kept) if kept else (float("nan"), float("nan"))
        rng = [x[k] for r in results for x in r["sensitivity"]["ranges"] if x.get(k) is not None]
        # an edge T0 with the width at its bound (analysis/tg.py: 500 K) is a curve with no transition the
        # hyperbola can place, not a transition cut off by one end of the scan
        flat = [e and float(r[k].get("width_c", 0.0)) >= WIDTH_BOUND_K for r, e in zip(results, edge)]
        side = []
        if out["scan_K"]:
            mid = sum(out["scan_K"]) / 2
            side = sorted({"top" if r[k]["Tg"] > mid else "bottom"
                           for r, e, f in zip(results, edge, flat) if e and not f})
        out[k] = {"Tg_mean": m, "Tg_se": se, "per_replica": [r[k]["Tg"] for r in results], "n_used": len(kept),
                  "at_edge": sum(edge), "no_transition": sum(flat), "edge_side": side,
                  "range_min": float(min(rng)) if rng else None, "range_max": float(max(rng)) if rng else None}
    for k in ("alpha_V_glass_per_K", "alpha_V_rubber_per_K"):
        out[k] = mean_se([r[k] for r in results])
    if all("expansion" in r for r in results):              # results analysed before version 3 have no ranges
        out["expansion"] = {}
        for side in ("glass", "rubber"):
            e = [r["expansion"][side] for r in results]
            rngs = [x["range_K"] for x in e if x["range_K"]]
            out["expansion"][side] = {
                "alpha_L_ppm_K": mean_se([x["alpha_L_ppm_K"] for x in e]),
                "range_K": [min(r[0] for r in rngs), max(r[1] for r in rngs)] if rngs else None,
                "fallback": sum(not x["own_fit"] for x in e), "margin_K": e[0]["margin_K"]}
    out["text"] = (f"Tg {_tg_text(out['bilinear'])} (bilinear), {_tg_text(out['hyperbola'])} (hyperbola) at "
                   f"{out['cooling_rate_K_per_ns']:g} K/ns, {len(results)} replicas")
    return out


def _tg_text(f: dict) -> str:
    n = f.get("n_used", len(f["per_replica"]))
    if n == 0:
        return "not identified"
    if n == 1:
        return f"{f['Tg_mean']:.0f} K (one replica)"
    return f"{f['Tg_mean']:.0f} ± {f['Tg_se']:.0f} K"


class TgModule(PropertyModule):
    id = "tg_scan"
    name = "Glass transition (cooling scan)"
    property = "tg"
    version = "4"            # 3: α from each line's own fit away from Tg, α_L (ADR-0031); 4: edge hyperbolas left out
    protocol = TgScan
    analysis_schema: ClassVar[Schema] = {
        "keep_fraction": (0.5, "", "fraction of each temperature step averaged (its last part)"),
        "margin_K": (20.0, "K", "the bilinear fit's breakpoint stays this far from either end of the scan, and each "
                     "expansion line this far from Tg"),
        "range_step_K": (20.0, "K", "the sensitivity scan moves each end of the fit range in steps of this"),
        "low_shifts": (4, "", "low ends tried: T_low, T_low + step, …"),
        "high_shifts": (3, "", "high ends tried: T_high, T_high − step, …"),
    }

    def default_job(self) -> str:
        return "scan"

    def needs(self, run: dict, job: str) -> list[Need]:
        return [Need("tg_density.dat", "step, temperature and density, averaged", f"{run.get('avg_ps', 10)} ps")]

    def analyse_run(self, folder, run, job, analysis):
        return tg_job(folder, run, analysis)

    def summarise(self, project, results, analysis):
        return tg_group(results)

    def values(self, g):
        out = [{"name": f"Tg ({k})", "value": g[k]["Tg_mean"], "se": g[k]["Tg_se"], "unit": "K"}
               for k in ("bilinear", "hyperbola") if g[k].get("n_used", 1)]
        for k, name in (("alpha_V_glass_per_K", "α_V glass"), ("alpha_V_rubber_per_K", "α_V rubber")):
            out.append({"name": name, "value": g[k][0], "se": g[k][1], "unit": "1/K"})
        for side in ("glass", "rubber") if g.get("expansion") else ():
            m, se = g["expansion"][side]["alpha_L_ppm_K"]
            out.append({"name": f"α_L {side} (α_V / 3, isotropic assumption)", "value": m, "se": se, "unit": "ppm/K"})
        return out

    def checks(self, g):
        out = []
        for k in ("bilinear", "hyperbola"):
            lo, hi = g[k].get("range_min"), g[k].get("range_max")
            if lo is not None:
                out.append({"name": f"fit range ({k})", "outcome": "reported",
                            "text": f"Tg {lo:.0f}–{hi:.0f} K over the fit ranges tried"})
        h = g["hyperbola"]
        used, flat = h.get("n_used", 0), h.get("no_transition", 0)
        cut = h.get("at_edge", 0) - flat
        if cut:
            ends = " and ".join(h.get("edge_side") or [])
            ext = {"top": "upward", "bottom": "downward"}
            how = " and ".join(ext[s] for s in h.get("edge_side") or [])
            out.append({"name": "transition inside the scan", "outcome": "warning",
                        "text": f"in {cut} of {g['n']} replicas the hyperbola puts Tg at the {ends} end of the scan "
                                f"({g['scan_K'][0]:.0f}–{g['scan_K'][1]:.0f} K): the transition is not finished "
                                f"inside it there, so that line is not reached; those replicas are left out of the "
                                f"hyperbola Tg ({used} used) and the bilinear Tg depends on where the scan ends. "
                                f"Extend the scan {how}"})
        if flat:
            out.append({"name": "hyperbola fit", "outcome": "warning",
                        "text": f"in {flat} of {g['n']} replicas the hyperbola found no transition (its width reached "
                                f"its {WIDTH_BOUND_K + 5:.0f} K bound): those replicas are left out of the hyperbola "
                                f"Tg ({used} used); the bilinear Tg uses them"})
        b = g["bilinear"]
        if h.get("n_used", 0) >= 2 and b.get("n_used", g["n"]) >= 2:
            d, s = abs(b["Tg_mean"] - h["Tg_mean"]), math.hypot(b["Tg_se"], h["Tg_se"])
            if d > 2 * s:
                out.append({"name": "bilinear vs hyperbola", "outcome": "warning",
                            "text": f"the two fits differ by {d:.0f} K, more than twice their combined SE "
                                    f"({s:.0f} K): the transition is broad or not well placed in this scan"})
        for side, e in (g.get("expansion") or {}).items():
            if e["fallback"]:
                out.append({"name": f"expansion ({side})", "outcome": "warning",
                            "text": f"in {e['fallback']} of {g['n']} replicas fewer than three steps lie "
                                    f"{e['margin_K']:g} K or more from Tg on the {side} side: "
                                    "α is the bilinear slope there, which includes the transition; extend the scan"})
            elif e["range_K"]:
                out.append({"name": f"expansion ({side})", "outcome": "reported",
                            "text": f"α fitted over {e['range_K'][0]:.0f}–{e['range_K'][1]:.0f} K, away from Tg; a "
                                    f"cooling-scan α at {g['cooling_rate_K_per_ns']:g} K/ns, not an equilibrium one"})
        return out

    def labels(self, results, group):
        return {**super().labels(results, group), "cooling_rate_K_per_ns": group["cooling_rate_K_per_ns"]}

    def series(self, r):
        T, v, bl = np.asarray(r["T"], float), np.asarray(r["v"], float), r["bilinear"]
        lo, hi = float(T.min()), float(T.max())
        tg, v0 = bl["Tg"], bl["v0"]
        glass = np.array([lo, tg])
        melt = np.array([tg, hi])
        return {"x": "T (K)", "y": "specific volume (cm³/g)", "curves": [
            {"name": "specific volume, per step", "x": T.tolist(), "y": v.tolist(), "style": "points"},
            {"name": f"bilinear fit, Tg {tg:.0f} K", "x": glass.tolist(),
             "y": (v0 + bl["slope_glass"] * (glass - tg)).tolist(), "style": "fit"},
            {"name": "", "x": melt.tolist(), "y": (v0 + bl["slope_melt"] * (melt - tg)).tolist(), "style": "fit"}]}

    # ------------------------------------------------------------------ feasibility (ADR-0028 §4)
    def noise_run(self, run):
        return float(run["T_high"]), 1                 # the density of a step: NPT, at the melt end of the scan

    def scatter_quantities(self, group):
        b = group.get("bilinear") or {}
        return {"tg_bilinear": {"values": b["per_replica"], "thermal_se": None, "unit": "K"}} if b.get(
            "per_replica") else {}

    def feasibility(self, project, run, replicas, atoms, noise, structure=None, cost_su=None):
        """Tg: the signal is a difference between systems, which the check cannot know, so it reports the SE and
        the smallest Tg difference it could resolve; the scatter from the registry. The thermal noise of a step's
        density is reported beside it (it is not propagated into Tg)."""
        a = self.analysis_values()
        d = noise.get("density")
        v = fz.verdict("Tg (bilinear)", "K", None, "", None, fz.replica_scatter(self.id, "tg_bilinear", atoms),
                       replicas, atoms, cost_su)
        if v["se"] is None:      # the generic text blames a missing noise pilot; Tg's SE needs Tg groups, not a pilot
            v["text"] = ("Tg (bilinear): the SE is not known yet. It comes from the scatter of Tg between replicas, "
                         "and the noise registry has no Tg scan group of a system this size yet; this group's "
                         "replicas will give it.")
        if d:
            se_step = d.se(float(run["ps_per_step"]) * a["keep_fraction"], atoms)
            v["text"] += (f" The density of each {float(run['step']):g} K step is averaged to ± {se_step:.2g} g/cm³ "
                          f"(noise pilot); that is not propagated into Tg.")
        return [v]
