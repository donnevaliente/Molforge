"""Tensile test (ADR-0029 §1): Young's modulus, Poisson's ratio and yield from tension along x at a constant
engineering strain rate, the sides at P (user, 2026-11-29).

Per run: E is the least-squares slope of σ_xx against ε_x over [0, ``fit_strain``]; ν = −d ln(1 + ε_lateral) /
d ln(1 + ε_x) over [0, ``poisson_strain``], the mean of y and z; the yield is the first maximum of the stress
averaged over ``smooth_strain`` (none in a rubber that only stiffens), the peak the largest such stress. The fit's SE
treats the residuals as independent, so it is a lower bound; the group's SE is the spread between the networks.
Every result states its strain rate.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import ClassVar

import numpy as np

from ..protocol import references as refs
from ..protocol.properties import Tensile
from ..protocol.stages import Schema
from . import feasibility as fz
from .base import Need, PropertyModule, mean_se

ATM_TO_MPA = 0.101325


def read_tensile(path: Path) -> dict:
    d = np.loadtxt(path, comments="#", ndmin=2)
    if not d.size:
        raise ValueError(f"{path}: empty (the test stopped before its first output)")
    return {"strain": d[:, 1], "sigma_MPa": -d[:, 2] * ATM_TO_MPA, "lx": d[:, 5], "ly": d[:, 6], "lz": d[:, 7]}


def _slope(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    if len(x) < 3:
        return float("nan"), float("nan")
    (b, a), cov = np.polyfit(x, y, 1, cov=True)
    return float(b), float(math.sqrt(max(cov[0, 0], 0.0)))


def first_maximum(strain: np.ndarray, sigma: np.ndarray, width: float) -> dict:
    """The stress averaged in strain bins of ``width``: its first maximum (two later bins lower), and the largest."""
    if len(strain) < 3 or width <= 0:
        return {"bins": [], "yield": None, "peak": None}
    edges = np.arange(0.0, strain.max() + width, width)
    bins = [(float(0.5 * (a + b)), float(sigma[(strain >= a) & (strain < b)].mean()))
            for a, b in zip(edges[:-1], edges[1:]) if ((strain >= a) & (strain < b)).any()]
    ys = [y for _, y in bins]
    yld = next((bins[k] for k in range(1, len(bins) - 2) if ys[k] > ys[k + 1] and ys[k] > ys[k + 2]
                and ys[k] >= max(ys[:k + 1])), None)
    k = int(np.argmax(ys))
    return {"bins": bins, "yield": {"strain": yld[0], "stress_MPa": yld[1]} if yld else None,
            "peak": {"strain": bins[k][0], "stress_MPa": bins[k][1], "at_end": k == len(bins) - 1}}


def tensile_job(folder: Path, run: dict, analysis: dict) -> dict:
    files = sorted(Path(folder).glob("tensile_*.dat"))
    c = read_tensile(files[0])
    e, s = c["strain"], c["sigma_MPa"]
    fit = (e >= analysis["fit_start"]) & (e <= analysis["fit_strain"])
    E, E_se = _slope(e[fit], s[fit] / 1000.0)

    def nu(lo: float, hi: float) -> list[float]:
        m = (e >= lo) & (e <= hi)
        lnx = np.log(c["lx"][m])
        return [-_slope(lnx, np.log(c[k][m]))[0] for k in ("ly", "lz")]
    p0, p1 = analysis["poisson_start"], analysis["poisson_strain"]
    nus = nu(p0, p1)
    later = nu(p1, p1 + (p1 - p0))
    early = e <= max(analysis["fit_strain"] / 4, e[min(3, len(e) - 1)])
    s0 = float(s[early].mean())
    s0_se = float(s[early].std(ddof=1) / math.sqrt(early.sum())) if early.sum() > 1 else float("nan")
    mx = first_maximum(e, s, analysis["smooth_strain"])
    rate = float(run["rate"])
    return {"kind": "tensile", "T": float(run["T"]), "rate_per_ns": rate, "rate_per_s": rate * 1e9,
            "file": files[0].name, "E_GPa": [E, E_se], "fit_points": int(fit.sum()), "poisson": float(np.mean(nus)),
            "poisson_y_z": nus, "poisson_later": float(np.mean(later)), "start_stress_MPa": [s0, s0_se], "yield": mx["yield"], "peak": mx["peak"], "strain_end": float(e[-1]),
            "curve": [[float(a), float(b)] for a, b in zip(e[:: max(1, len(e) // 400)], s[:: max(1, len(e) // 400)])],
            "smoothed": mx["bins"]}


def tensile_group(results: list[dict]) -> dict:
    one = len(results) == 1                      # one network: the fit's own SE (a lower bound), said in the checks
    out = {"property": "tensile", "n": len(results), "rate_per_s": results[0]["rate_per_s"], "T": results[0]["T"],
           "E_GPa": results[0]["E_GPa"] if one else mean_se([r["E_GPa"][0] for r in results]),
           "E_per_replica": [r["E_GPa"][0] for r in results],
           "poisson": mean_se([r["poisson"] for r in results]),
           "peak_MPa": mean_se([r["peak"]["stress_MPa"] for r in results if r.get("peak")]),
           "start_stress_MPa": [r.get("start_stress_MPa") for r in results],
           "poisson_early_later": [(r["poisson"], r.get("poisson_later")) for r in results]}
    ys = [r["yield"] for r in results if r.get("yield")]
    out["yield_found"] = len(ys)
    if ys:
        out["yield_MPa"] = mean_se([y["stress_MPa"] for y in ys])
        out["yield_strain"] = mean_se([y["strain"] for y in ys])
    out["scatter"] = {"E": {"values": out["E_per_replica"], "thermal_se": [r["E_GPa"][1] for r in results],
                            "unit": "GPa"}}
    out["text"] = (f"E {out['E_GPa'][0]:.2f} ± {out['E_GPa'][1]:.2f} GPa, ν {out['poisson'][0]:.3f} ± "
                   f"{out['poisson'][1]:.3f} at {out['rate_per_s']:.2g} /s and {out['T']:g} K, {len(results)} "
                   "networks")
    return out


class TensileModule(PropertyModule):
    id = "tensile"
    name = "Tensile test (Young's modulus, Poisson's ratio, yield)"
    property = "tensile"
    version = "1"
    protocol = Tensile
    analysis_schema: ClassVar[Schema] = {
        "fit_start": (0.0, "", "Young's modulus: the fit starts at this strain"),
        "fit_strain": (0.02, "", "Young's modulus: the slope of stress against strain up to this strain"),
        "poisson_start": (0.0, "", "Poisson's ratio: the fit starts at this strain"),
        "poisson_strain": (0.02, "", "Poisson's ratio: fitted up to this strain"),
        "smooth_strain": (0.005, "", "the stress is averaged over strain bins this wide to find the yield"),
    }

    def default_job(self) -> str:
        return "tensile"

    def needs(self, run, job):
        return [Need("tensile_*.dat", "strain, stress diagonal and box lengths along the test", f"{run.get('out_ps', 1)} ps",
                     "the uniaxial stage")]

    def analyse_run(self, folder, run, job, analysis):
        return tensile_job(folder, run, analysis)

    def summarise(self, project, results, analysis):
        return tensile_group(results)

    def values(self, g):
        out = [{"name": "Young's modulus E", "value": g["E_GPa"][0], "se": g["E_GPa"][1], "unit": "GPa"},
               {"name": "Poisson's ratio ν", "value": g["poisson"][0], "se": g["poisson"][1], "unit": ""}]
        if g.get("yield_MPa"):
            out += [{"name": "yield stress", "value": g["yield_MPa"][0], "se": g["yield_MPa"][1], "unit": "MPa"},
                    {"name": "yield strain", "value": g["yield_strain"][0], "se": g["yield_strain"][1], "unit": ""}]
        if g.get("peak_MPa"):
            out.append({"name": "peak stress", "value": g["peak_MPa"][0], "se": g["peak_MPa"][1], "unit": "MPa"})
        return out

    def checks(self, g):
        n = g["n"]
        out = []
        bad = [s for s in g.get("start_stress_MPa") or [] if s and math.isfinite(s[1]) and abs(s[0]) > 2 * s[1]]
        if bad:
            out.append({"name": "starting stress", "outcome": "warning",
                        "text": f"the box was not stress-free when the test started ({', '.join(f'{s[0]:+.0f} ± {s[1]:.0f}' for s in bad)} MPa): "
                                "the modulus fitted from 0 is biased; equilibrate longer, or start the fit later "
                                "(fit_start, a re-analysis)"})
        lag = [(a, b) for a, b in g.get("poisson_early_later") or [] if b is not None and math.isfinite(b)
               and b - a > 0.1]
        if lag:
            out.append({"name": "lateral response", "outcome": "warning",
                        "text": "the sides lag the extension at this rate: ν "
                                + ", ".join(f"{a:.2f} early against {b:.2f} just after" for a, b in lag)
                                + "; lower the rate, or fit ν over a later range (poisson_start, a re-analysis)"})
        if n == 1:
            out.append({"name": "replicas", "outcome": "reported",
                        "text": "one network: the SEs are the fits' own, a lower bound (no scatter between networks)"})
        return out + [{"name": "yield", "outcome": "reported",
                 "text": (f"a first stress maximum in {g['yield_found']} of {n} networks" if g["yield_found"] else
                          "no stress maximum within the strain range (the stress only rises: a rubber, or a test "
                          "too short)")},
                {"name": "strain rate", "outcome": "reported",
                 "text": f"{g['rate_per_s']:.2g} /s: MD rates are many orders above an experiment's, so the modulus "
                         "and the yield stress are higher than a measured one"}]

    def labels(self, results, group):
        return {**super().labels(results, group), "strain_rate_per_s": group["rate_per_s"], "T_K": group["T"],
                "axis": "x, the sides at P (barostat)"}

    def series(self, r):
        if not r.get("curve"):
            return {}
        e = np.array(r["curve"])
        E = r["E_GPa"][0]
        out = [{"name": "stress", "x": e[:, 0].tolist(), "y": e[:, 1].tolist(), "style": "line"}]
        if math.isfinite(E):
            x = [0.0, float(min(e[-1, 0], 3 * 0.02))]
            out.append({"name": f"E = {E:.2f} GPa", "x": x, "y": [E * 1000 * v for v in x], "style": "fit"})
        if r.get("yield"):
            out.append({"name": f"yield {r['yield']['stress_MPa']:.0f} MPa", "x": [r["yield"]["strain"]],
                        "y": [r["yield"]["stress_MPa"]], "style": "points"})
        return {"x": "engineering strain", "y": "σ_xx (MPa, tension positive)", "curves": out}

    # ------------------------------------------------------------------ feasibility (ADR-0028 §4)
    def noise_run(self, run):
        return float(run["T"]), 1

    def feasibility(self, project, run, replicas, atoms, noise, structure=None, cost_su=None):
        a = self.analysis_values()
        ns = noise.get("normal_stress")
        t_fit = a["fit_strain"] / float(run["rate"]) * 1000.0               # ps
        th = math.sqrt(12.0) * ns.se(t_fit, atoms) / a["fit_strain"] / 1000.0 if ns else None
        ref = refs.get(project, "youngs_modulus") if project is not None else None
        sig = float(ref["E_GPa"]) if ref else None
        basis = (f"measured E {sig:g} GPa at {ref['T_K']:g} K ({ref['source']})" if ref else "")
        sc = fz.replica_scatter(self.id, "E", atoms)
        tb = (f"thermal {th:.3g} per replica: the σ_xx noise of the pilot over the {t_fit:.0f} ps the fit spans"
              if th is not None else "")
        v = fz.verdict("Young's modulus E", "GPa", sig, basis, th, sc, replicas, atoms, cost_su, tb)
        return [v]
