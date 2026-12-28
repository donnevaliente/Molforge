"""Creep under a constant tensile stress (ADR-0040; user 2026-12-10).

* **Per run** (``creep_<tag>.dat`` and ``creep_<tag>.box0`` of the ``creep_hold`` stages): the strain
  ε = L_x / L_x0 − 1 of the reference hold (unloaded: the ageing drift) and, for each stress, of its loaded hold and
  recovery, all from the same equilibrated state, so their timesteps line up. The **paired strain** is the loaded
  (or recovering) strain minus the reference's at the same step. From it: the **elastic strain** ε₀ (the mean over
  ``elastic_from_ps``–``elastic_to_ps`` after the ramp), the **creep strain** Δε(t) = ε_paired(t) − ε₀, its value
  at the end of the hold (the mean over the last ``end_window_ns``, block SE), the **creep compliance** Δε/σ, the
  **creep rate** over the last half of the hold (a straight line through block means), and after unloading the
  **residual strain** and the **recovered fraction** of the strain at the end of the hold.
* **Fits, inside the hold only** (labelled "not for extrapolation"): Findley's power law ε = ε₀ + A tⁿ (Findley,
  Lai and Onaran 1976), and the Burgers four-element model ε = σ/E₁ + σt/η₁ + (σ/E₂)(1 − e^(−t/τ)), τ = η₂/E₂ (user
  2026-12-10), whose long-time dashpot η₁ is poorly determined from a few nanoseconds. Both are fitted on bins
  spaced evenly in log time from ``elastic_from_ps`` (so the primary creep is not one block); a fit whose
  parameters are not each at least 2 SE, or that sits at a bound, is not determined and is left out of the group's
  values with a warning.
* **Group:** per stress, mean ± SE over the networks; the checks: creep resolved (2 SE), linearity (the creep
  compliances of the stresses equal within 2 SE), the elastic modulus σ/ε₀ against the project's Young's modulus,
  the reference hold's drift, and the time scale. Every result names the hold and the stress as a fraction of a yield
  measured at a stated rate.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import ClassVar

import numpy as np

from ..analysis import stats
from ..protocol.properties import Creep
from ..protocol.stages import Schema
from . import feasibility as fz
from . import runfiles as rf
from .base import Need, PropertyModule, mean_se

TIME_SCALE = ("an MD hold reaches about 1e-8 s; laboratory creep runs 1e3–1e7 s, 11 to 15 decades longer, so nothing "
              "here extrapolates to laboratory times; a stress that creeps measurably in nanoseconds is near yield, "
              "where a laboratory test is nonlinear")


def read_creep(folder: Path, tag: str, timestep_fs: float = 1.0) -> dict:
    """The stage's output, continuations merged: step, t (ns from the start of the stage), the stress diagonal (MPa,
    tension positive) and ε_x against the stage's starting box."""
    fs = rf.merged(folder, f"creep_{tag}")
    if not fs:
        raise FileNotFoundError(f"{folder}: no creep_{tag}.dat")
    d = np.vstack([np.loadtxt(f, comments="#", ndmin=2) for f in fs])
    _, keep = np.unique(d[:, 0], return_index=True)       # a continuation repeats its first step
    d = d[np.sort(keep)]
    box0 = np.loadtxt(Path(folder) / f"creep_{tag}.box0", ndmin=1)
    return {"step": d[:, 0].astype(np.int64), "t": d[:, 0] * timestep_fs / 1e6,
            "sigma_MPa": -d[:, 1:4] * 0.101325, "lx": d[:, 4], "lx0": float(box0[0]),
            "eps": d[:, 4] / float(box0[0]) - 1.0, "files": [f.name for f in fs]}


def paired(load: dict, ref: dict, offset_steps: int = 0, lx0: float | None = None) -> tuple[np.ndarray, np.ndarray]:
    """(t, ε_paired): the stage's strain (against ``lx0``, default its own start) minus the reference's at the same
    step (the reference's step = the stage's + ``offset_steps``). Steps the reference lacks are dropped."""
    eps = load["lx"] / (lx0 or load["lx0"]) - 1.0
    idx = {int(s): k for k, s in enumerate(ref["step"])}
    m = [(k, idx[int(s) + offset_steps]) for k, s in enumerate(load["step"]) if int(s) + offset_steps in idx]
    if not m:
        return np.array([]), np.array([])
    a, b = np.array(m).T
    return load["t"][a], eps[a] - ref["eps"][b]


def blocks(t: np.ndarray, y: np.ndarray, width: float) -> tuple[np.ndarray, np.ndarray]:
    """Means of y over consecutive blocks of ``width`` (ns) of t, each with at least 2 points."""
    if not len(t):
        return np.array([]), np.array([])
    edges = np.arange(t.min(), t.max() + width, width)
    out = [((a + b) / 2, y[(t >= a) & (t < b)].mean()) for a, b in zip(edges[:-1], edges[1:])
           if ((t >= a) & (t < b)).sum() >= 2]
    return (np.array([o[0] for o in out]), np.array([o[1] for o in out])) if out else (np.array([]), np.array([]))


def log_bins(t: np.ndarray, y: np.ndarray, lo: float, hi: float, n: int = 24) -> tuple[np.ndarray, ...]:
    """Means of y in ``n`` log-spaced bins of t between lo and hi (ns), each with at least 2 points: (t, mean, weight
    ∝ 1/√points). Primary creep happens in the first ~100 ps, so 0.1 ns blocks put all of it in one point and the fits
    degenerate (Findley n → 0); log bins sample it as evenly as the slow part."""
    if hi <= lo or lo <= 0:
        return np.array([]), np.array([]), np.array([])
    edges = np.geomspace(lo, hi, n + 1)
    out = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (t >= a) & (t < b)
        if m.sum() >= 2:
            out.append((float(np.sqrt(a * b)), float(y[m].mean()), 1.0 / math.sqrt(m.sum())))
    if not out:
        return np.array([]), np.array([]), np.array([])
    return tuple(np.array(c) for c in zip(*out))


def window_mean(t: np.ndarray, y: np.ndarray, lo: float, hi: float) -> list[float]:
    """[mean, block SE] of y over lo <= t <= hi (stats.replica_stat, nothing dropped)."""
    m = (t >= lo) & (t <= hi)
    if m.sum() < 4:
        return [float("nan"), float("nan")]
    st = stats.replica_stat(y[m], t[m], drop_fraction=0.0)
    return [float(st.mean), float(st.se)]


def line(t: np.ndarray, y: np.ndarray) -> list[float]:
    """[slope, SE] of a straight line (the points taken as independent: block means)."""
    if len(t) < 3:
        return [float("nan"), float("nan")]
    (b, _a), cov = np.polyfit(t, y, 1, cov=True)
    return [float(b), float(math.sqrt(max(cov[0, 0], 0.0)))]


def findley(t: np.ndarray, e: np.ndarray, w: np.ndarray | None = None) -> dict | None:
    """ε(t) = ε₀ + A tⁿ on block means of the paired strain, t in ns from the end of the ramp (ε₀ fitted with A and
    n: the elastic strain read just after the ramp already holds some creep)."""
    from scipy.optimize import curve_fit
    m = t > 0
    if m.sum() < 6:
        return None
    tt, ee = t[m], e[m]
    try:
        p, cov = curve_fit(lambda x, e0, A, n: e0 + A * np.power(x, n), tt, ee,
                           sigma=None if w is None else w[m], p0=(ee[0], max(ee[-1] - ee[0], 1e-5), 0.3),
                           bounds=([-1.0, 0.0, 0.0], [1.0, np.inf, 1.5]), maxfev=20000)
    except (RuntimeError, ValueError):
        return None
    se = np.sqrt(np.maximum(np.diag(cov), 0.0))
    at_bound = abs(p[0]) > 0.999 or p[2] < 1e-3 or p[2] > 1.499
    return {"e0": float(p[0]), "A": float(p[1]), "A_se": float(se[1]), "n": float(p[2]), "n_se": float(se[2]),
            "determined": bool(not at_bound and np.isfinite(se[2]) and p[2] > 2 * se[2])}


def burgers(t: np.ndarray, e: np.ndarray, sigma: float, w: np.ndarray | None = None) -> dict | None:
    """ε(t) = a + b t + c (1 − e^(−t/τ)) on block means of the paired strain from the end of the ramp (t in ns):
    E₁ = σ/a, η₁ = σ/b, E₂ = σ/c, η₂ = E₂ τ. Viscosities in Pa·s (1 MPa·ns = 1e-3 Pa·s)."""
    from scipy.optimize import curve_fit
    m = t > 0
    if m.sum() < 6:
        return None
    tt, ee = t[m], e[m]
    try:
        p, cov = curve_fit(lambda x, a, b, c, tau: a + b * x + c * (1 - np.exp(-x / tau)), tt, ee,
                           sigma=None if w is None else w[m], p0=(max(ee[0], 1e-4), 0.0, max(ee[-1] - ee[0], 1e-5), max(tt[-1] / 5, 1e-3)),
                           bounds=([0.0, 0.0, 0.0, 1e-4], [1.0, 1.0, 1.0, 10 * tt[-1]]), maxfev=40000)
    except (RuntimeError, ValueError):
        return None
    a, b, c, tau = (float(x) for x in p)
    se = [float(x) for x in np.sqrt(np.maximum(np.diag(cov), 0.0))]
    out = {"a": a, "b_per_ns": b, "c": c, "tau_ns": tau, "se": se,
           "E1_GPa": sigma / a / 1000 if a > 0 else None, "E2_GPa": sigma / c / 1000 if c > 0 else None,
           "eta2_Pa_s": sigma / c * tau * 1e-3 if c > 0 else None,
           "eta1_Pa_s": sigma / b * 1e-3 if b > 0 else None,
           "eta1_determined": bool(b > 0 and se[1] > 0 and b > 2 * se[1]),
           "determined": bool(all(np.isfinite(se[i]) and p[i] > 2 * se[i] for i in (0, 2, 3)))}
    return out


def creep_job(folder: Path, run: dict, job: str, analysis: dict) -> dict:
    sig = Creep.stresses(run)
    ramp_ns, hold, rec_ns = float(run["ramp_ps"]) / 1000.0, float(run["hold_ns"]), float(run["recover_ns"])
    ref = read_creep(folder, "ref")
    blk = float(analysis["block_ns"])
    w_end = min(float(analysis["end_window_ns"]), hold / 2)
    el = (ramp_ns + float(analysis["elastic_from_ps"]) / 1000.0, ramp_ns + float(analysis["elastic_to_ps"]) / 1000.0)
    out = {"kind": "creep", "job": job, "T": float(run["T"]), "hold_ns": hold, "recover_ns": rec_ns,
           "ramp_ps": float(run["ramp_ps"]), "yield_MPa": float(run.get("yield_MPa") or 0.0) or None,
           "yield_source": run.get("yield_source") or None, "stresses": []}
    tr = ref["t"]
    out["reference"] = {"drift": window_mean(tr, ref["eps"], tr.max() - w_end, tr.max()),
                        "blocks": [list(map(float, x)) for x in zip(*blocks(tr, ref["eps"], blk))]}
    for k, s in enumerate(sig, start=1):
        ld = read_creep(folder, f"load{k}")
        t, ep = paired(ld, ref)
        e0 = window_mean(t, ep, *el)
        end = window_mean(t, ep, t.max() - w_end, t.max())
        d_end = [end[0] - e0[0], math.hypot(end[1], e0[1])]
        th = t - ramp_ns
        bt, be = blocks(th[th > 0], ep[th > 0], blk)
        rate = line(bt[bt >= hold / 2], be[bt >= hold / 2])
        lt, le, lw = log_bins(th, ep, float(analysis["elastic_from_ps"]) / 1000.0, hold)
        row = {"k": k, "sigma_MPa": s, "fraction_of_yield": s / out["yield_MPa"] if out["yield_MPa"] else None,
               "elastic_strain": e0, "strain_end": end, "creep_strain_end": d_end,
               "creep_compliance_end_per_GPa": [d_end[0] / s * 1000, d_end[1] / s * 1000],
               "elastic_modulus_GPa": s / e0[0] / 1000 if e0[0] > 0 else None,
               "creep_rate_per_ns": rate,
               "applied_stress_MPa": window_mean(ld["t"], ld["sigma_MPa"][:, 0], el[0], float(ld["t"].max())),
               "findley": findley(lt, le, lw), "burgers": burgers(lt, le, s, lw),
               "fit_from_ns": float(analysis["elastic_from_ps"]) / 1000.0,
               "blocks": [[float(a), float(b)] for a, b in zip(bt, be)]}
        try:
            rc = read_creep(folder, f"rec{k}")
            off = int(round((ramp_ns + hold) * 1e6 / 1.0))      # the reference's step at the start of the recovery
            t2, ep2 = paired(rc, ref, off, lx0=ld["lx0"])
            res = window_mean(t2, ep2, t2.max() - min(w_end, rec_ns / 2), t2.max())
            tot = end[0]
            row["residual_strain"] = res
            row["recovered_fraction"] = (tot - res[0]) / tot if tot > 0 else None
            b2t, b2e = blocks(t2, ep2, blk)
            row["recovery_blocks"] = [[float(a + ramp_ns + hold), float(b)] for a, b in zip(b2t, b2e)]
        except FileNotFoundError:
            row["residual_strain"] = None
        out["stresses"].append(row)
    return out


def _ms(vals: list) -> list[float]:
    v = [x for x in vals if x is not None and math.isfinite(x)]
    if not v:
        return [float("nan"), float("nan")]
    return list(mean_se(v)) if len(v) > 1 else [v[0], float("nan")]


def creep_group(results: list[dict], project=None) -> dict:
    r0 = results[0]
    n = len(results)
    out = {"property": "creep", "n": n, "T": r0["T"], "hold_ns": r0["hold_ns"], "recover_ns": r0["recover_ns"],
           "yield_MPa": r0.get("yield_MPa"), "yield_source": r0.get("yield_source"), "stresses": []}
    one = n == 1
    for k, row in enumerate(r0["stresses"]):
        rows = [r["stresses"][k] for r in results]
        g = {"k": row["k"], "sigma_MPa": row["sigma_MPa"], "fraction_of_yield": row.get("fraction_of_yield")}
        for key in ("creep_strain_end", "creep_compliance_end_per_GPa", "elastic_strain", "creep_rate_per_ns",
                    "residual_strain"):
            vals = [x[key] for x in rows if x.get(key)]
            g[key] = vals[0] if one and vals else _ms([v[0] for v in vals])
        g["elastic_modulus_GPa"] = _ms([x.get("elastic_modulus_GPa") for x in rows])
        g["applied_stress_MPa"] = _ms([x["applied_stress_MPa"][0] for x in rows if x.get("applied_stress_MPa")])
        g["recovered_fraction"] = _ms([x.get("recovered_fraction") for x in rows])
        fa = [x["findley"] for x in rows if x.get("findley")]
        f = [x for x in fa if x.get("determined", True)]
        g["findley_n"] = _ms([x["n"] for x in f]) if f else None
        g["findley_undetermined"] = len(fa) - len(f) + sum(1 for x in rows if not x.get("findley"))
        ba = [x["burgers"] for x in rows if x.get("burgers")]
        b = [x for x in ba if x.get("determined", True)]
        g["burgers_undetermined"] = len(ba) - len(b) + sum(1 for x in rows if not x.get("burgers"))
        g["burgers"] = ({"E1_GPa": _ms([x["E1_GPa"] for x in b]), "E2_GPa": _ms([x["E2_GPa"] for x in b]),
                         "tau_ns": _ms([x["tau_ns"] for x in b]),
                         "eta1_determined": sum(1 for x in b if x["eta1_determined"]), "fits": len(b)} if b else None)
        g["applied_per_network"] = [x["applied_stress_MPa"] if x.get("applied_stress_MPa") else None for x in rows]
        g["recovered_per_network"] = [x.get("recovered_fraction") for x in rows]
        g["per_network"] = [x["creep_strain_end"][0] for x in rows]
        g["thermal_se"] = [x["creep_strain_end"][1] for x in rows]
        out["stresses"].append(g)
    out["reference_drift"] = _ms([r["reference"]["drift"][0] for r in results]) if not one else \
        r0["reference"]["drift"]
    E = None
    if project is not None:
        for gg in project.groups():
            s = gg.get("summary") or {}
            if gg.get("property") == "tensile" and s.get("E_GPa"):
                E = {"E_GPa": s["E_GPa"], "group": gg["id"], "rate_per_s": s.get("rate_per_s")}
                break
    out["tensile_E"] = E
    out["scatter"] = {"creep_strain": {"values": out["stresses"][-1]["per_network"],
                                       "thermal_se": out["stresses"][-1]["thermal_se"], "unit": "",
                                       "window_ps": 500.0}} if out["stresses"] else {}
    top = out["stresses"][-1] if out["stresses"] else None
    out["text"] = (f"creep strain {top['creep_strain_end'][0] * 100:.3f} ± {top['creep_strain_end'][1] * 100:.3f} % "
                   f"after {out['hold_ns']:g} ns at {top['sigma_MPa']:.4g} MPa, {out['T']:g} K, {n} networks"
                   if top else "no stresses")
    return out


class CreepModule(PropertyModule):
    id = "creep"
    name = "Creep (constant tensile stress, recovery)"
    property = "creep"
    version = "1"
    protocol = Creep
    analysis_schema: ClassVar[Schema] = {
        "elastic_from_ps": (5.0, "ps", "the elastic strain is the mean from this long after the ramp ..."),
        "elastic_to_ps": (25.0, "ps", "... to this long after it"),
        "end_window_ns": (0.5, "ns", "the strain at the end of a hold is the mean over its last this long"),
        "block_ns": (0.1, "ns", "block means for the plots, the creep rate and the fits"),
    }

    def default_job(self) -> str:
        return "off"

    def needs(self, run, job):
        try:
            n = len(Creep.stresses(run))
        except KeyError:
            n = 1
        return [Need("creep_ref.dat", "box lengths of the unloaded reference hold", f"{run.get('out_ps', 1)} ps",
                     "the creep_hold stage")] + [
            Need(f"creep_load{k}.dat", f"box lengths under stress {k}", f"{run.get('out_ps', 1)} ps",
                 "the creep_hold stage") for k in range(1, n + 1)]

    def analyse_run(self, folder, run, job, analysis):
        return creep_job(folder, run, job, analysis)

    def summarise(self, project, results, analysis):
        offs = [r for r in results if r.get("job", "off") == "off"] or results
        g = creep_group(offs, project)
        ons = [r for r in results if r.get("job") == "on"]
        if ons:
            g["exchange_on"] = creep_group(ons, None)
        return g

    def values(self, g):
        out = []
        for s in g["stresses"]:
            lab = f"σ {s['sigma_MPa']:.4g} MPa"
            out += [{"name": f"creep strain after {g['hold_ns']:g} ns, {lab}", "value": s["creep_strain_end"][0],
                     "se": s["creep_strain_end"][1], "unit": ""},
                    {"name": f"creep compliance ΔD, {lab}", "value": s["creep_compliance_end_per_GPa"][0],
                     "se": s["creep_compliance_end_per_GPa"][1], "unit": "1/GPa"},
                    {"name": f"elastic modulus σ/ε₀, {lab}", "value": s["elastic_modulus_GPa"][0],
                     "se": s["elastic_modulus_GPa"][1], "unit": "GPa"},
                    {"name": f"creep rate (last half), {lab}", "value": s["creep_rate_per_ns"][0],
                     "se": s["creep_rate_per_ns"][1], "unit": "1/ns"}]
            if s.get("recovered_fraction") and math.isfinite(s["recovered_fraction"][0]):
                out.append({"name": f"recovered after {g['recover_ns']:g} ns, {lab}",
                            "value": s["recovered_fraction"][0], "se": s["recovered_fraction"][1], "unit": ""})
            if s.get("findley_n"):
                out.append({"name": f"Findley n (inside the hold), {lab}", "value": s["findley_n"][0],
                            "se": s["findley_n"][1], "unit": ""})
            b = s.get("burgers")
            if b:
                out += [{"name": f"Burgers E₁, {lab}", "value": b["E1_GPa"][0], "se": b["E1_GPa"][1], "unit": "GPa"},
                        {"name": f"Burgers E₂, {lab}", "value": b["E2_GPa"][0], "se": b["E2_GPa"][1], "unit": "GPa"},
                        {"name": f"Burgers τ = η₂/E₂, {lab}", "value": b["tau_ns"][0], "se": b["tau_ns"][1],
                         "unit": "ns"}]
        return out

    def checks(self, g):
        out = []
        for s in g["stresses"]:
            d, se = s["creep_strain_end"]
            ok = math.isfinite(se) and se > 0 and d > 2 * se
            out.append({"name": f"creep resolved, σ {s['sigma_MPa']:.4g} MPa", "outcome": "pass" if ok else "fail",
                        "text": (f"{d * 100:.3f} ± {se * 100:.3f} % after {g['hold_ns']:g} ns, the reference hold's "
                                 "drift taken off") if ok else
                                (f"no creep resolved in {g['hold_ns']:g} ns at this stress: {d * 100:.3f} ± "
                                 f"{se * 100:.3f} % (under 2 SE)")})
        # each network's own hold (2026-12-11: one network held 92.8 MPa for a 78.6 MPa target while the mean of the
        # three passed; a network that got another stress is another experiment, whatever the mean)
        off = []
        for s in g["stresses"]:
            per = s.get("applied_per_network") or ([s["applied_stress_MPa"]] if s.get("applied_stress_MPa") else [])
            for k, a in enumerate(per):
                if not a or not math.isfinite(a[0]):
                    continue
                se = a[1] if len(a) > 1 and math.isfinite(a[1]) else 0.0
                if abs(a[0] - s["sigma_MPa"]) > max(0.05 * s["sigma_MPa"], 2 * se):
                    off.append((k, s["sigma_MPa"], a[0]))
        out.append({"name": "stress held", "outcome": "warning" if off else "pass",
                    "text": ("the mean σ_xx over the hold differs from its target by more than 5 % and 2 SE in "
                             + ", ".join(f"network {k + 1} ({v:.4g} MPa against {t:.4g})" for k, t, v in off)
                             + "; the barostat lags a box still extending fast (yielding); that network's strain is "
                               "at the stress it actually held")
                            if off else "each network's mean σ_xx over each hold is within 5 % or 2 SE of its target"})
        for s in g["stresses"]:
            rf_ = s.get("recovered_fraction")
            if rf_ and math.isfinite(rf_[0]):
                se = rf_[1] if len(rf_) > 1 and math.isfinite(rf_[1]) else 0.0
                # decided only when half is outside 2 SE (2026-12-11: 0.50 ± 0.36 had been called "mostly permanent")
                flow, back = rf_[0] + 2 * se < 0.5, rf_[0] - 2 * se > 0.5
                per = [x for x in (s.get("recovered_per_network") or []) if x is not None and math.isfinite(x)]
                spread = (f"; the networks: {', '.join(f'{x:.2f}' for x in per)}" if len(per) > 1 else "")
                over = (" (above 1: the network shrank past its start, by more than the unloaded hold's drift taken "
                        "off)" if any(x > 1 for x in per) else "")
                out.append({"name": f"recovery, σ {s['sigma_MPa']:.4g} MPa",
                            "outcome": "mostly permanent" if flow else "mostly recovered" if back else "not determined",
                            "text": f"{rf_[0] * 100:.0f} ± {se * 100:.0f} % of the strain at the end of the hold "
                                    f"recovered in {g['recover_ns']:g} ns{spread}{over}"
                                    + ("; more than half stays: the network flowed (viscoplastic), so this stress is "
                                       "beyond linear viscoelastic creep and the fits describe flow" if flow else
                                       "" if back else "; half is within 2 SE, so whether it flowed is not decided")})
        if len(g["stresses"]) >= 2:
            a, b = g["stresses"][0], g["stresses"][-1]
            ca, cb = a["creep_compliance_end_per_GPa"], b["creep_compliance_end_per_GPa"]
            se = math.hypot(ca[1], cb[1])
            if math.isfinite(se) and se > 0:
                lin = abs(ca[0] - cb[0]) <= 2 * se
                # agreement within 2 SE says "linear" only when 2 SE is small against the compliance itself
                # (2026-12-11: ±0.42 and ±0.45 on about 1.05 1/GPa could not have told a doubling from linear)
                weak = lin and 2 * se > 0.5 * abs(0.5 * (ca[0] + cb[0]))
                out.append({"name": "linearity",
                            "outcome": "not determined" if weak else "linear in this range" if lin else "nonlinear",
                            "text": f"creep compliance {ca[0]:.3g} ± {ca[1]:.2g} at {a['sigma_MPa']:.4g} MPa against "
                                    f"{cb[0]:.3g} ± {cb[1]:.2g} 1/GPa at {b['sigma_MPa']:.4g} MPa"
                                    + ("; they agree only because the errors are as large as the values: the networks "
                                       "differ more than the stresses do" if weak else "")})
        E = g.get("tensile_E")
        if E and g["stresses"]:
            s = g["stresses"][0]
            em = s["elastic_modulus_GPa"]
            se = math.hypot(em[1] if math.isfinite(em[1]) else 0.0, E["E_GPa"][1])
            agree = se > 0 and abs(em[0] - E["E_GPa"][0]) <= 2 * se
            out.append({"name": "elastic check", "outcome": "pass" if agree else "warning",
                        "text": f"σ/ε₀ {em[0]:.2f} GPa at {s['sigma_MPa']:.4g} MPa against the tensile test's "
                                f"{E['E_GPa'][0]:.2f} ± {E['E_GPa'][1]:.2f} GPa ({E['group']}, "
                                f"{float(E.get('rate_per_s') or 0):.2g} /s); ε₀ is read 5–25 ps after the ramp, so "
                                "some fast creep is in it"})
        dr = g.get("reference_drift")
        if dr:
            out.append({"name": "ageing", "outcome": "reported",
                        "text": f"the unloaded reference hold's strain at its end: {dr[0] * 100:+.3f} % "
                                "(taken off every loaded strain, step by step)"})
        if g["n"] == 1:
            out.append({"name": "replicas", "outcome": "reported",
                        "text": "one network: the SEs are the blocks' own, a lower bound (no scatter between networks)"})
        bad = [f"Findley at {s['sigma_MPa']:.4g} MPa ({s['findley_undetermined']} of {g['n']})"
               for s in g["stresses"] if s.get("findley_undetermined")]
        bad += [f"Burgers at {s['sigma_MPa']:.4g} MPa ({s['burgers_undetermined']} of {g['n']})"
                for s in g["stresses"] if s.get("burgers_undetermined")]
        if bad:
            out.append({"name": "fits not determined", "outcome": "warning",
                        "text": "left out of the values: " + ", ".join(bad) + "; a Findley n at its bound or under "
                                "2 SE (often a strain growing about as ln t, which tⁿ cannot separate from ε₀), or a "
                                "Burgers a, c or τ under 2 SE; the strain curve itself is in the series"})
        if any(s.get("burgers") for s in g["stresses"]):
            und = [s for s in g["stresses"] if s.get("burgers") and
                   s["burgers"]["eta1_determined"] < s["burgers"]["fits"]]
            out.append({"name": "fits", "outcome": "reported",
                        "text": "Findley and Burgers are fitted inside the hold only, from the start of the elastic window, on "
                                "log-spaced bins; not for extrapolation"
                                + ("; the Burgers long-time dashpot η₁ is not determined (its flow slope is under "
                                   f"2 SE in some networks) from a {g['hold_ns']:g} ns hold" if und else "")})
        out.append({"name": "time scale", "outcome": "reported", "text": TIME_SCALE})
        if g.get("yield_MPa"):
            out.append({"name": "stresses", "outcome": "reported",
                        "text": ", ".join(f"{s['sigma_MPa']:.4g} MPa = {s['fraction_of_yield']:.2f}"
                                          for s in g["stresses"])
                                + f" of the yield {g['yield_MPa']:.4g} MPa ({g.get('yield_source')}); an MD yield is "
                                  "measured at 1e8–1e9 /s and is higher than a laboratory one"})
        return out

    def labels(self, results, group):
        return {**super().labels(results, group), "T_K": group["T"], "hold_ns": group["hold_ns"],
                "recover_ns": group["recover_ns"], "stresses_MPa": [s["sigma_MPa"] for s in group["stresses"]],
                "loading": "uniaxial tension along x by the barostat, the sides at P",
                "yield": (f"{group['yield_MPa']:.4g} MPa ({group['yield_source']})" if group.get("yield_MPa")
                          else None)}

    def series(self, r):
        curves = [{"name": "reference (unloaded)", "x": [b[0] for b in r["reference"]["blocks"]],
                   "y": [b[1] for b in r["reference"]["blocks"]], "style": "line"}]
        ramp = r["ramp_ps"] / 1000.0
        for s in r["stresses"]:
            curves.append({"name": f"σ {s['sigma_MPa']:.4g} MPa (paired)", "x": [b[0] + ramp for b in s["blocks"]],
                           "y": [b[1] for b in s["blocks"]], "style": "line"})
            if s.get("recovery_blocks"):
                curves.append({"name": f"σ {s['sigma_MPa']:.4g} MPa, recovery",
                               "x": [b[0] for b in s["recovery_blocks"]], "y": [b[1] for b in s["recovery_blocks"]],
                               "style": "line"})
            f = s.get("findley")
            if f and f.get("determined", True):
                t = np.linspace(0.05, r["hold_ns"], 60)
                curves.append({"name": f"Findley n = {f['n']:.2f}", "x": (t + ramp).tolist(),
                               "y": (f.get("e0", s["elastic_strain"][0]) + f["A"] * t ** f["n"]).tolist(), "style": "fit"})
        return {"x": "t (ns)", "y": "ε_x (loaded minus reference)", "curves": curves}

    # ------------------------------------------------------------------ feasibility (ADR-0028 §4)
    def noise_run(self, run):
        return float(run["T"]), 1                     # NPT: the box-length noise of the pilot

    def feasibility(self, project, run, replicas, atoms, noise, structure=None, cost_su=None):
        """The creep strain at the end of a hold is two windows differenced (the end and the elastic one), each of
        a loaded hold minus the reference: four window means of ε_x, from the pilot's box-length noise. The signal is
        not known in advance: the check gives the smallest creep strain resolvable at 2 SE."""
        a = self.analysis_values()
        sx = noise.get("strain_x")
        th, tb = None, ""
        if sx:
            w_end = min(a["end_window_ns"], float(run["hold_ns"]) / 2) * 1000.0
            w_el = a["elastic_to_ps"] - a["elastic_from_ps"]
            th = math.sqrt(2 * sx.se(w_end, atoms) ** 2 + 2 * sx.se(w_el, atoms) ** 2)
            tb = (f"thermal {th:.3g} per replica: ε_x noise of the pilot over a {w_end:g} ps end window and a "
                  f"{w_el:g} ps elastic window, loaded minus reference")
        sc = fz.replica_scatter(self.id, "creep_strain", atoms)
        th_used, why = fz.thermal_part(th, sc, atoms, min(a["end_window_ns"], float(run["hold_ns"]) / 2) * 1000.0)
        if th_used is not None and th_used != th:
            tb = why + (f"; {tb}" if tb else "")
        return [fz.verdict("creep strain at the end of the hold", "", None, "", th_used, sc, replicas, atoms,
                           cost_su, tb)]
