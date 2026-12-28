"""Shape-memory cycle (ADR-0029 §3; user, 2026-11-29): shape fixity R_f and recovery R_r, exchange off and on.

Per run (``sm_<job>.dat``; rows that span two phases are left out): ε_m, the strain at the end of the deformation;
ε_u, the mean strain over the last ``keep_fraction`` of the unloading; ε_p, over the last ``keep_fraction`` of the
recovery. R_f = ε_u / ε_m and R_r = (ε_m − ε_p) / ε_m, the first cycle in the usual definitions (Lendlein and
Kelch 2002), with SEs from the block errors of the strain means. Also the stress at the start and the end of the
hot hold at fixed strain: how much of it the exchange (or the segments) relaxed.

Per group: R_f and R_r of each job, mean ± SE over the networks; exchange on against off paired by network, by the
three-outcome rule (beyond 2 SE: the exchange changes it; within: inconclusive).
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import ClassVar

import numpy as np

from ..analysis import stats
from ..protocol.properties import ShapeMemory
from ..protocol.property_stages import SM_PHASES
from ..protocol.stages import Schema
from . import feasibility as fz
from . import runfiles as rf
from .base import Need, PropertyModule, mean_se

ATM_TO_MPA = 0.101325


def read_cycle(path: Path, timestep_fs: float = 1.0) -> dict:
    d = np.loadtxt(path, comments="#", ndmin=2)
    if not d.size:
        raise ValueError(f"{path}: empty")
    whole = np.isclose(d[:, 1], np.round(d[:, 1]))
    d = d[whole]
    return {"t_ps": d[:, 0] * timestep_fs / 1000.0, "phase": np.round(d[:, 1]).astype(int), "eps": d[:, 2],
            "T": d[:, 3], "sigma_MPa": -d[:, 4] * ATM_TO_MPA}


def _tail(c: dict, phase: int, keep: float, key: str = "eps") -> stats.ReplicaStat | None:
    m = c["phase"] == phase
    if m.sum() < 4:
        return None
    t, x = c["t_ps"][m], c[key][m]
    n = max(4, int(round(len(t) * keep)))
    return stats.replica_stat(x[-n:], t[-n:], drop_fraction=0.0)


def cycle_job(folder: Path, run: dict, job: str, analysis: dict) -> dict:
    c = read_cycle(Path(folder) / f"sm_{job}.dat")
    keep = float(analysis["keep_fraction"])
    dep = c["phase"] == 2
    eps_m = float(c["eps"][dep][-1]) if dep.any() else float(run["strain"])
    u, p = _tail(c, 5, keep), _tail(c, 7, keep)
    hold = c["phase"] == 3
    out = {"kind": "shape_memory", "job": job, "exchange": job == "on", "T_high": float(run["T_high"]),
           "T_low": float(run["T_low"]), "rate_per_ns": float(run["rate"]), "eps_m": eps_m, "problems": []}
    if u is None or p is None:
        out["problems"].append("the cycle did not reach its unloading and recovery (fewer than 4 rows each)")
    else:
        out["eps_u"], out["eps_p"] = [u.mean, u.se], [p.mean, p.se]
        out["Rf"] = [u.mean / eps_m, u.se / eps_m]
        out["Rr"] = [(eps_m - p.mean) / eps_m, p.se / eps_m]
    if hold.sum() >= 4:
        s = c["sigma_MPa"][hold]
        k = max(2, len(s) // 10)
        out["sigma_hold_MPa"] = [float(s[:k].mean()), float(s[-k:].mean())]
    if job == "on":
        out["topology"] = rf.exchange_topology(folder, job, None)
    step = max(1, len(c["t_ps"]) // 600)
    out["curve"] = [[float(a), float(b), int(ph)] for a, b, ph in
                    zip(c["t_ps"][::step], c["eps"][::step], c["phase"][::step])]
    return out


def _paired(on: list[dict], off: list[dict], key: str) -> dict | None:
    by = {r.get("replica"): r for r in off if key in r}
    pairs = [(by[r.get("replica")], r) for r in on if key in r and r.get("replica") in by]
    if not pairs:
        return None
    d = np.array([b[key][0] - a[key][0] for a, b in pairs])
    prop = math.sqrt(sum(a[key][1] ** 2 + b[key][1] ** 2 for a, b in pairs)) / len(pairs)
    spread = float(d.std(ddof=1) / math.sqrt(len(d))) if len(d) > 1 else float("nan")
    se = max(prop, spread) if math.isfinite(spread) else prop
    outcome = "differs" if abs(d.mean()) > 2 * se else "inconclusive"
    return {"difference": float(d.mean()), "se": se, "per_network": d.tolist(), "n": len(d), "outcome": outcome,
            "text": f"on − off {d.mean():+.3f} ± {se:.3f} over {len(d)} networks"
                    + (": the exchange changes it" if outcome == "differs" else ": within 2 SE")}


def cycle_group(results: list[dict]) -> dict:
    off = [r for r in results if r["job"] == "off"]
    on = [r for r in results if r["job"] == "on"]
    r0 = results[0]
    out = {"property": "shape_memory", "T_high": r0["T_high"], "T_low": r0["T_low"], "eps_m": r0["eps_m"],
           "rate_per_ns": r0["rate_per_ns"], "n_off": len(off), "n_on": len(on),
           "problems": sorted({p for r in results for p in r["problems"]})}
    for name, rs in (("off", off), ("on", on)):
        for k in ("Rf", "Rr"):
            v = [r[k][0] for r in rs if k in r]
            if v:
                out[f"{k}_{name}"] = mean_se(v)
    out["on_vs_off"] = {k: _paired(on, off, k) for k in ("Rf", "Rr")}
    out["scatter"] = {f"{k}_{name}": {"values": [r[k][0] for r in rs if k in r],
                                      "thermal_se": [r[k][1] for r in rs if k in r], "unit": ""}
                      for name, rs in (("off", off), ("on", on)) for k in ("Rf", "Rr")}
    bits = [f"R_f {out[f'Rf_{n}'][0]:.3f}, R_r {out[f'Rr_{n}'][0]:.3f} exchange {n}" for n in ("off", "on")
            if f"Rf_{n}" in out and f"Rr_{n}" in out]
    out["text"] = "; ".join(bits) + f" (ε_m {out['eps_m']:.3g}, {out['T_high']:g}/{out['T_low']:g} K)"
    return out


class ShapeMemoryModule(PropertyModule):
    id = "shape_memory"
    name = "Shape-memory cycle (fixity and recovery, exchange off and on)"
    property = "shape_memory"
    version = "1"
    protocol = ShapeMemory
    analysis_schema: ClassVar[Schema] = {
        "keep_fraction": (0.5, "", "the unloaded and the recovered strain are the mean of this last part of their "
                                   "phase"),
    }

    def default_job(self) -> str:
        return "off"

    def needs(self, run, job):
        out = [Need(f"sm_{job}.dat", "the phase, strain, T, stress diagonal and box lengths of the cycle",
                    f"{run.get('out_ps', 1)} ps", "the sm_cycle stage")]
        if job == "on":
            out.append(Need("bonds.on.dump", "the dynamic bonds", "bond_dump_ps", "bond_dump_ps", optional=True))
        return out

    def analyse_run(self, folder, run, job, analysis):
        return cycle_job(folder, run, job, analysis)

    def summarise(self, project, results, analysis):
        return cycle_group(results)

    def values(self, g):
        out = []
        for n in ("off", "on"):
            for k, name in (("Rf", "shape fixity R_f"), ("Rr", "shape recovery R_r")):
                if f"{k}_{n}" in g:
                    out.append({"name": f"{name}, exchange {n}", "value": g[f"{k}_{n}"][0], "se": g[f"{k}_{n}"][1],
                                "unit": ""})
        return out

    def checks(self, g):
        out = [{"name": f"exchange on against off: {k.replace('R', 'R_')}", "outcome": c["outcome"], "text": c["text"]}
               for k, c in (g.get("on_vs_off") or {}).items() if c]
        if g.get("problems"):
            out.append({"name": "cycle", "outcome": "fail", "text": "; ".join(g["problems"])})
        out.append({"name": "barostat", "outcome": "reported",
                    "text": "Berendsen on the free directions in both jobs (bond/react's integration group); the mean "
                            "strain is right, its fluctuations are not"})
        return out

    def labels(self, results, group):
        return {**super().labels(results, group), "T_high_K": group["T_high"], "T_low_K": group["T_low"],
                "programmed_strain": group["eps_m"], "strain_rate_per_s": group["rate_per_ns"] * 1e9}

    def series(self, r):
        if not r.get("curve"):
            return {}
        c = np.array(r["curve"])
        curves = []
        for ph, name in SM_PHASES.items():
            m = c[:, 2] == ph
            if m.any():
                curves.append({"name": name, "x": c[m, 0].tolist(), "y": c[m, 1].tolist(), "style": "line"})
        return {"x": "time (ps)", "y": "strain along x", "curves": curves}

    # ------------------------------------------------------------------ feasibility (ADR-0028 §4)
    def noise_run(self, run):
        return float(run["T_high"]), 1

    def feasibility(self, project, run, replicas, atoms, noise, structure=None, cost_su=None):
        """The difference exchange on − off is what the protocol is for, and its size is not known before: the SE
        of R_f and R_r, and the smallest difference resolvable. The strain noise is the NPT pilot's at T_high, which
        over-states it at T_low (conservative)."""
        a = self.analysis_values()
        ns = noise.get("strain_x")
        em = float(run["strain"])
        out = []
        for k, phase_ps, name in (("Rf", float(run["unload_ps"]), "shape fixity R_f"),
                                  ("Rr", float(run["recover_ps"]), "shape recovery R_r")):
            th = math.sqrt(2.0) * ns.se(phase_ps * a["keep_fraction"], atoms) / em if ns else None
            sc = fz.replica_scatter(self.id, f"{k}_off", atoms)
            tb = (f"thermal {th:.3g} per network pair: the strain noise of the pilot at {float(run['T_high']):g} K over "
                  f"{phase_ps * a['keep_fraction']:g} ps, on and off" if th is not None else "")
            out.append(fz.verdict(f"exchange on − off, {name}", "", None, "", th, sc, replicas, atoms, cost_su, tb))
        return out
