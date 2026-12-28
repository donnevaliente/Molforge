"""Thermal expansion at equilibrium (ADR-0031 §2; user 2026-12-03).

* **Per run** (``expansion_<k>.dat``, one per temperature, from the ``expansion_steps`` stage): the mean volume and box
  lengths at each temperature with their block SE (``stats.replica_stat``, the whole sampled window: the stage
  equilibrates before it). α_V is the slope of ln V against T, from a straight-line fit weighted by each point's SE;
  α_x, α_y, α_z the same for ln lx, ln ly, ln lz. A fit's SE is scaled up by √(χ²/dof) when the points scatter more
  than their SEs (a curved V(T), or SEs too small). α_L is α_V / 3 with either barostat (user 2026-12-04): the three
  axis fits carry their own weights, so their mean need not add up to α_V when the points scatter, and the volume is
  the better-averaged quantity.
* **Isotropy (anisotropic NPT):** an amorphous network should expand alike along x, y and z. The per-axis α are a
  diagnostic only: their spread against their SEs is a check, and a spread beyond noise says the network is
  anisotropic at this size, or not at equilibrium.
* **Group:** mean ± SE over the replicas (for a network, over its networks).
* **Labels:** "equilibrium NPT at each temperature, heating", the temperatures and the run lengths, and the Tg the
  range was set from. It is not the cooling-scan α of the Tg module, which carries the scan's rate.
* **References:** ``system/references.json`` ``thermal_expansion`` (``alpha_L_ppm_K``, ``T_range_K``, ``source``).
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import ClassVar

import numpy as np

from ..analysis import stats
from ..protocol import references as refs
from ..protocol.properties import ThermalExpansion
from ..protocol.property_stages import EXPANSION_FILE
from ..protocol.stages import Schema
from . import feasibility as fz
from .base import Need, PropertyModule, mean_se

AXES = ("x", "y", "z")
QUANTITIES = ("vol", "lx", "ly", "lz")


def read_points(folder: Path, n: int, timestep_fs: float = 1.0) -> list[dict]:
    """Per temperature: T and the mean ± block SE of V, lx, ly, lz (Å³, Å), and how far V moved between the window's
    halves (second minus first, Å³) with that difference's SE: a volume still settling moves one way."""
    out = []
    for k in range(n):
        d = np.loadtxt(Path(folder) / EXPANSION_FILE.format(k=k), comments="#", ndmin=2)
        t = d[:, 0] * timestep_fs / 1000.0
        row = {"T": float(d[:, 1].mean()), "samples": int(len(d))}
        for j, q in enumerate(QUANTITIES):
            st = stats.replica_stat(d[:, 2 + j], t, drop_fraction=0.0)
            row[q] = [float(st.mean), float(st.se)]
        h = len(d) // 2
        if h >= 8:
            a, b = (stats.replica_stat(d[sl, 2], t[sl], drop_fraction=0.0) for sl in (slice(0, h), slice(h, None)))
            row["vol_halves"] = [float(b.mean - a.mean), float(math.hypot(a.se, b.se))]
        out.append(row)
    return out


def slope_of_log(T: np.ndarray, y: np.ndarray, se: np.ndarray) -> dict:
    """d ln y / dT from a weighted straight line, its SE (scaled by √(χ²/dof) when that is above 1), and χ²/dof."""
    ly, sl = np.log(y), np.maximum(se / y, 1e-12)
    w = 1.0 / sl ** 2
    A = np.vstack([np.ones_like(T), T]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    coef = cov @ (A.T @ (w * ly))
    r = ly - A @ coef
    dof = max(len(T) - 2, 1)
    chi2 = float(np.sum(w * r ** 2) / dof)
    return {"alpha_per_K": float(coef[1]), "se": float(math.sqrt(cov[1, 1]) * math.sqrt(max(chi2, 1.0))),
            "chi2_dof": chi2, "ln_y0": float(coef[0])}


def fit_line(r: dict, T: float) -> float:
    """The fitted volume at T: the weighted line's own intercept, so the drawn line is the fit's. A result stored
    before the intercept was kept (2026-12-09) is refitted from its stored points, the same fit."""
    f = r.get("fits", {}).get("vol", {})
    if "ln_y0" not in f:
        pts = r["points"]
        f = slope_of_log(np.array([p["T"] for p in pts]), np.array([p["vol"][0] for p in pts]),
                         np.array([p["vol"][1] for p in pts]))
    return math.exp(f["ln_y0"] + f["alpha_per_K"] * T)


def expansion_job(folder: Path, run: dict) -> dict:
    lo, hi = ThermalExpansion.range_of(run)
    pts = read_points(folder, int(run["n_T"]))
    T = np.array([p["T"] for p in pts])
    fits = {q: slope_of_log(T, np.array([p[q][0] for p in pts]), np.array([p[q][1] for p in pts])) for q in QUANTITIES}
    aniso = bool(int(run.get("aniso", 1)))
    aL, aL_se = fits["vol"]["alpha_per_K"] / 3.0, fits["vol"]["se"] / 3.0
    return {"kind": "thermal_expansion", "points": pts, "T_range_K": [lo, hi], "n_T": int(run["n_T"]),
            "Tg": float(run.get("Tg") or 0.0) or None, "aniso": aniso, "equil_ps": float(run["equil_ps"]),
            "avg_ps": float(run["avg_ps"]), "fits": fits,
            "alpha_V_per_K": fits["vol"]["alpha_per_K"], "alpha_V_se": fits["vol"]["se"],
            "alpha_L_ppm_K": aL * 1e6, "alpha_L_se_ppm_K": aL_se * 1e6,
            "alpha_axes_ppm_K": {a: fits[f"l{a}"]["alpha_per_K"] * 1e6 for a in AXES},
            "alpha_axes_se_ppm_K": {a: fits[f"l{a}"]["se"] * 1e6 for a in AXES}}


def isotropy(r: dict) -> dict:
    """How far the axes' α lie from their mean, in units of their SEs (the largest), for one run."""
    a = np.array([r["alpha_axes_ppm_K"][x] for x in AXES])
    se = np.maximum(np.array([r["alpha_axes_se_ppm_K"][x] for x in AXES]), 1e-12)
    z = np.abs(a - a.mean()) / se
    return {"max_z": float(z.max()), "spread_ppm_K": float(a.max() - a.min())}


def expansion_group(results: list[dict]) -> dict:
    out = {"property": "thermal_expansion", "n": len(results), "T_range_K": results[0]["T_range_K"],
           "n_T": results[0]["n_T"], "aniso": results[0]["aniso"], "Tg": results[0].get("Tg"),
           "equil_ps": results[0]["equil_ps"], "avg_ps": results[0]["avg_ps"]}
    if len(results) > 1:
        out["alpha_V_per_K"] = list(mean_se([r["alpha_V_per_K"] for r in results]))
        out["alpha_L_ppm_K"] = list(mean_se([r["alpha_L_ppm_K"] for r in results]))
        out["alpha_axes_ppm_K"] = {a: list(mean_se([r["alpha_axes_ppm_K"][a] for r in results])) for a in AXES}
    else:                                            # one replica: the fit's own SE, a lower bound
        r = results[0]
        out["alpha_V_per_K"] = [r["alpha_V_per_K"], r["alpha_V_se"]]
        out["alpha_L_ppm_K"] = [r["alpha_L_ppm_K"], r["alpha_L_se_ppm_K"]]
        out["alpha_axes_ppm_K"] = {a: [r["alpha_axes_ppm_K"][a], r["alpha_axes_se_ppm_K"][a]] for a in AXES}
    out["isotropy"] = [isotropy(r) for r in results] if out["aniso"] else []
    out["chi2_dof_V"] = [r["fits"]["vol"]["chi2_dof"] for r in results]
    out["settling"] = [[(k, p["vol_halves"][0] / max(p["vol_halves"][1], 1e-12)) for k, p in enumerate(r["points"])
                        if "vol_halves" in p] for r in results]
    out["scatter"] = {"alpha_L": {"values": [r["alpha_L_ppm_K"] for r in results],
                                  "thermal_se": [r["alpha_L_se_ppm_K"] for r in results], "unit": "ppm/K",
                                  "window_ps": float(results[0]["avg_ps"])}}
    lo, hi = out["T_range_K"]
    out["text"] = (f"α_L {out['alpha_L_ppm_K'][0]:.1f} ± {out['alpha_L_ppm_K'][1]:.1f} ppm/K over {lo:g}–{hi:g} K "
                   f"(equilibrium NPT), {len(results)} replicas")
    return out


SETTLE_Z = 3.0                                       # a window's halves differing by more is still settling


class ThermalExpansionModule(PropertyModule):
    id = "thermal_expansion"
    name = "Thermal expansion (equilibrium NPT at each temperature)"
    property = "thermal_expansion"
    version = "2"                                    # 2: α_L = α_V / 3 with either barostat (user 2026-12-04)
    protocol = ThermalExpansion
    analysis_schema: ClassVar[Schema] = {
        "isotropy_z": (3.0, "SE", "an axis's α further than this many SEs from the axes' mean is a warning"),
    }

    def default_job(self) -> str:
        return "expansion"

    def needs(self, run: dict, job: str) -> list[Need]:
        n = int(run.get("n_T", 5))
        return [Need(EXPANSION_FILE.format(k=k), "temperature, volume and box lengths, averaged",
                     f"{run.get('avg_ps', 500)} ps") for k in range(n)]

    def analyse_run(self, folder, run, job, analysis):
        return expansion_job(folder, run)

    def summarise(self, project, results, analysis):
        g = expansion_group(results)
        g["isotropy_z"] = float(analysis["isotropy_z"])
        return g

    def values(self, g):
        out = [{"name": "α_V", "value": g["alpha_V_per_K"][0], "se": g["alpha_V_per_K"][1], "unit": "1/K"},
               {"name": "α_L (α_V / 3)", "value": g["alpha_L_ppm_K"][0], "se": g["alpha_L_ppm_K"][1], "unit": "ppm/K"}]
        if g["aniso"]:
            out += [{"name": f"α_{a} (isotropy diagnostic)", "value": g["alpha_axes_ppm_K"][a][0],
                     "se": g["alpha_axes_ppm_K"][a][1], "unit": "ppm/K"} for a in AXES]
        return out

    def checks(self, g):
        lo, hi = g["T_range_K"]
        out = [{"name": "route", "outcome": "reported",
                "text": f"equilibrium NPT at {g['n_T']} temperatures, {lo:g}–{hi:g} K, heating; {g['equil_ps']:g} ps "
                        f"then {g['avg_ps']:g} ps sampled at each"
                        + (f"; Tg {g['Tg']:.0f} K" if g.get("Tg") else "")}]
        if g["n"] == 1:
            out.append({"name": "replicas", "outcome": "reported",
                        "text": "one replica: the SE is the fit's own, a lower bound (no scatter between networks)"})
        bad = [k + 1 for k, c in enumerate(g["chi2_dof_V"]) if c > 4.0]
        if bad:
            out.append({"name": "linearity", "outcome": "warning",
                        "text": f"ln V is not a straight line in T within its SEs in replica(s) {bad} (χ²/dof > 4): a "
                                "temperature near Tg, or a window too short to settle; the SE is scaled by √(χ²/dof)"})
        moved = [(rep + 1, k) for rep, st in enumerate(g.get("settling") or []) for k, z in st if abs(z) > SETTLE_Z]
        if g.get("settling") and any(g["settling"]):
            T = np.linspace(lo, hi, int(g["n_T"]))
            where = ", ".join(f"replica {rep} at {T[k]:.0f} K" for rep, k in moved)
            out.append({"name": "settling", "outcome": "warning" if moved else "pass",
                        "text": (f"the volume moved by more than {SETTLE_Z:g} SE between the halves of the window in "
                                 f"{where}: still settling, or wandering more slowly than the window, so that volume is less "
                                 "certain than its SE says; a longer equil_ps and avg_ps help")
                        if moved else f"every window's halves agree within {SETTLE_Z:g} SE"})
        if g["aniso"]:
            z = g["isotropy_z"]
            off = [k + 1 for k, i in enumerate(g["isotropy"]) if i["max_z"] > z]
            spread = max(i["spread_ppm_K"] for i in g["isotropy"])
            out.append({"name": "isotropy", "outcome": "warning" if off else "pass",
                        "text": (f"the axes differ by up to {spread:.1f} ppm/K, more than {z:g} SE in replica(s) {off}: "
                                 "the network is anisotropic at this size, or not at equilibrium") if off else
                                (f"x, y and z agree within {z:g} SE (largest spread {spread:.1f} ppm/K)")})
        return out

    def labels(self, results, group):
        return {**super().labels(results, group), "route": "equilibrium NPT at each temperature, heating",
                "T_range_K": group["T_range_K"], "barostat": "anisotropic" if group["aniso"] else "isotropic"}

    def series(self, r):
        pts = r["points"]
        T = [p["T"] for p in pts]
        v0 = pts[0]["vol"][0]
        return {"x": "T (K)", "y": "V / V(T_low)", "curves": [
            {"name": "volume, per temperature", "x": T, "y": [p["vol"][0] / v0 for p in pts], "style": "points"},
            {"name": f"α_V {r['alpha_V_per_K'] * 1e6:.0f} ppm/K", "x": [T[0], T[-1]],
             "y": [fit_line(r, t) / v0 for t in (T[0], T[-1])], "style": "fit"}]}

    # ------------------------------------------------------------------ feasibility (ADR-0028 §4)
    def noise_run(self, run):
        try:
            lo, hi = ThermalExpansion.range_of(run)
        except (KeyError, ValueError):
            return None
        return (lo + hi) / 2.0, 1                     # NPT, in the middle of the range

    def feasibility(self, project, run, replicas, atoms, noise, structure=None, cost_su=None):
        """α_L: the SE of a straight line through n_T points, each a window of avg_ps, from the noise pilot's box-length
        fluctuations (σ of ln lx); the signal is the reference α_L, else the smallest resolvable."""
        sx = noise.get("strain_x")
        th = None
        tb = ""
        try:
            lo, hi = ThermalExpansion.range_of(run)
            T = np.linspace(lo, hi, int(run["n_T"]))
            if sx:
                # α_L = α_V / 3 is the slope of ln L: with an isotropic barostat the three lengths are one, so their
                # noise is not averaged; with an anisotropic one the axes are independent and ln V sums them
                aniso = bool(int(run.get("aniso", 1)))
                se_pt = sx.se(float(run["avg_ps"]), atoms)
                th = se_pt / math.sqrt(float(np.sum((T - T.mean()) ** 2))) / (math.sqrt(3.0) if aniso else 1.0) * 1e6
                tb = (f"thermal {th:.3g} ppm/K per replica: σ of ln L over each {float(run['avg_ps']):g} ps window "
                      f"(noise pilot), {int(run['n_T'])} temperatures over {hi - lo:g} K"
                      + (", three independent axes" if aniso else ", one length (isotropic barostat)"))
        except (KeyError, ValueError):
            pass
        ref = refs.get(project, "thermal_expansion") if project is not None else None
        sig = float(ref["alpha_L_ppm_K"]) if ref else None
        basis = f"measured α_L {sig:g} ppm/K ({ref['source']})" if ref else ""
        sc = fz.replica_scatter(self.id, "alpha_L", atoms)
        try:
            window = float(run["avg_ps"])
        except (KeyError, TypeError, ValueError):
            window = 0.0
        th_used, why = fz.thermal_part(th, sc, atoms, window)
        if th_used is not None and th_used != th:
            tb = why + (f"; {tb}" if tb else "")
        return [fz.verdict("α_L", "ppm/K", sig, basis, th_used, sc, replicas, atoms, cost_su, tb)]
