"""Exchange rate against temperature (ADR-0023 §5, ADR-0028).

Per job: partner changes per dynamic bond per ns from the bond dumps at the job's temperature, and the conservation
check of the hold. Per group: per temperature the rate's mean ± SE, an Arrhenius fit of the simulated rate (an
accelerated simulation rate, at a fixed probability per attempt or one scaled by a given activation energy), and
whether every run conserved the network.
"""
from __future__ import annotations

import math
from typing import ClassVar

import numpy as np

from ..protocol import references as refs
from ..protocol.properties import ExchangeRate
from ..protocol.stages import Schema
from . import runfiles as rf
from .base import Need, PropertyModule, mean_se

R_J = 8.314462618


def rate_job(folder, settings: dict, job: str, analysis: dict | None = None) -> dict:
    a = ExchangeRateModule().analysis_values(analysis)
    T = float(job.lstrip("T"))
    tag = ExchangeRate.tag(T)
    top = rf.exchange_topology(folder, tag, None, wanted=a["wanted_per_bond"])
    if top is None:
        raise FileNotFoundError(f"{folder}: no bonds.{tag}.dump")
    from ..react.exchange import PRODUCTION_T
    prob = ExchangeRate().probability({**ExchangeRate().values(), **settings}, T)
    Ea = float(settings.get("Ea_kJ_mol", -1.0))
    return {"kind": "exchange_rate", "job": job, "T": T, "tag": tag, "prob": prob,
            "prob_Ea_kJ_mol": Ea if Ea >= 0 else None,
            "rate_per_bond_per_ns": top.get("partner_changes_per_bond_per_ns"), "topology": top,
            "conservation": rf.hold_conservation(folder, tag), "mechanisms": rf.mechanisms(folder),
            "retries": rf.retries(folder),
            "accelerated": T > PRODUCTION_T[1]}


def arrhenius_fit(T: list[float], k: list[float]) -> dict | None:
    """ln k = ln A - Ea / (R T) by least squares on every replica's rate; None with fewer than two temperatures with a
    positive rate. SEs from the fit's residuals (with three or more points)."""
    pts = [(float(t), float(r)) for t, r in zip(T, k) if r and r > 0]
    if len({t for t, _ in pts}) < 2:
        return None
    x = np.array([1.0 / t for t, _ in pts])
    y = np.log([r for _, r in pts])
    A = np.vstack([np.ones_like(x), x]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    out = {"Ea_kJ_mol": float(-coef[1] * R_J / 1000.0), "A_per_ns": float(np.exp(coef[0])), "n_points": len(pts),
           "Ea_se_kJ_mol": None}
    if len(pts) > 2:
        res = y - A @ coef
        cov = np.linalg.inv(A.T @ A) * float(res @ res) / (len(pts) - 2)
        out["Ea_se_kJ_mol"] = float(math.sqrt(cov[1, 1]) * R_J / 1000.0)
    return out


def rate_group(project, results: list[dict]) -> dict:
    from ..react.exchange import RATE_LABEL
    by_T: dict[float, list[dict]] = {}
    for r in results:
        by_T.setdefault(r["T"], []).append(r)
    rows = []
    for T in sorted(by_T):
        ks = [r["rate_per_bond_per_ns"] for r in by_T[T] if r["rate_per_bond_per_ns"] is not None]
        m, se = mean_se(ks) if ks else (None, None)
        rows.append({"T": T, "n": len(ks), "rate_mean": m, "rate_se": se, "accelerated": by_T[T][0]["accelerated"]})
    fit = arrhenius_fit([r["T"] for r in results], [r["rate_per_bond_per_ns"] for r in results])
    cons = [r.get("conservation") for r in results]
    bad = [f"{r['job']}: {', '.join(c['failures'])}" for r, c in zip(results, cons) if c and not c["conserved"]]
    missing = sum(1 for c in cons if c is None)
    out = {"property": "exchange_rate", "per_T": rows, "arrhenius_sim": fit, "label": RATE_LABEL,
           "prob_per_attempt": results[0].get("prob"),
           "prob_by_T": {f"{r['T']:g}": r.get("prob") for r in sorted(results, key=lambda r: r["T"])},
           "prob_Ea_kJ_mol": results[0].get("prob_Ea_kJ_mol"),
           "note": ("the probability per attempt is the same at every temperature, so the fitted activation energy is "
                    "that of the encounters at this probability, not of the chemistry"
                    if results[0].get("prob_Ea_kJ_mol") is None else
                    f"the probability per attempt scales with temperature by the given activation energy "
                    f"({results[0]['prob_Ea_kJ_mol']:g} kJ/mol), so the fitted activation energy combines it with "
                    f"that of the encounters"),
           "conservation": {"runs": len(cons), "checked": len(cons) - missing, "conserved": not bad and missing == 0,
                            "failures": bad},
           "mechanisms": sorted({m for r in results for m in r.get("mechanisms", [])})}
    retried = [f"{r['job']}: {len(r['retries'])}" for r in results if r.get("retries")]
    if retried:          # a hold that continued after a bad swap, from a checkpoint with new seeds (2026-12-27)
        out["retries"] = retried
        out["note"] += ("; continued after a lost bond from a checkpoint with new exchange seeds (retries per "
                        "run: " + ", ".join(retried) + ")")
    ar = refs.get(project, "arrhenius")
    if ar and fit:
        out["reference_Ea"] = {"Ea_kJ_mol": float(ar["Ea_kJ_mol"]), "source": ar.get("source")}
    out["report_first"] = ("network conserved in every run" if out["conservation"]["conserved"] else
                           "NETWORK NOT CONSERVED: " + "; ".join(bad) if bad else
                           f"conservation not checked for {missing} run(s) (data files missing)")
    if fit:
        se = f" ± {fit['Ea_se_kJ_mol']:.0f}" if fit["Ea_se_kJ_mol"] is not None else ""
        out["text"] = (f"simulated Ea {fit['Ea_kJ_mol']:.0f}{se} kJ/mol from {fit['n_points']} runs at "
                       f"{rows[0]['T']:g}-{rows[-1]['T']:g} K ({RATE_LABEL})")
    return out


class ExchangeRateModule(PropertyModule):
    id = "exchange_rate"
    name = "Exchange rate against temperature"
    property = "exchange_rate"
    version = "3"
    protocol = ExchangeRate
    analysis_schema: ClassVar[Schema] = {
        "wanted_per_bond": (float(rf.PARTNER_CHANGES_WANTED), "", "partner changes per dynamic bond a hold should "
                                                                    "reach (user, 2026-11-22)"),
    }

    def series(self, r):
        top = r.get("topology") or {}
        if not top.get("time_ps"):
            return {}
        return {"x": "time (ps)", "y": "fraction of the original partnerships intact", "curves": [
            {"name": f"{r.get('tag', '')} at {r.get('T', '')} K", "x": top["time_ps"], "y": top["fraction_intact"],
             "style": "line"}]}

    def needs(self, run: dict, job: str) -> list[Need]:
        tag = ExchangeRate.tag(float(job.lstrip("T"))) if job else "x*"
        return [Need(f"bonds.{tag}.dump", "the dynamic bonds", f"{run.get('bond_dump_ps', '')} ps", "bond_dump_ps"),
                Need("eq.data", "the state the hold starts from", optional=True),
                Need(f"{tag}.data", "the state at the hold's end", optional=True)]

    def analyse_run(self, folder, run, job, analysis):
        return rate_job(folder, run, job, analysis)

    def summarise(self, project, results, analysis):
        return rate_group(project, results)

    def values(self, g):
        out = [{"name": f"rate at {r['T']:g} K", "value": r["rate_mean"], "se": r["rate_se"],
                "unit": "partner changes per bond per ns"} for r in g["per_T"] if r["rate_mean"] is not None]
        f = g.get("arrhenius_sim")
        if f:
            out.append({"name": "simulated Ea", "value": f["Ea_kJ_mol"], "se": f["Ea_se_kJ_mol"], "unit": "kJ/mol"})
        return out

    def checks(self, g):
        c = g["conservation"]
        return [{"name": "network conservation",
                 "outcome": "pass" if c["conserved"] else "fail" if c["failures"] else "not checked",
                 "text": g["report_first"]}]

    def labels(self, results, group):
        return {**super().labels(results, group), "rate": group["label"],
                "prob_per_attempt": ", ".join(f"{T} K: {p:.3g}" for T, p in group["prob_by_T"].items())
                if group.get("prob_Ea_kJ_mol") is not None else group.get("prob_per_attempt"),
                "accelerated_T_K": [r["T"] for r in group["per_T"] if r["accelerated"]] or None}
