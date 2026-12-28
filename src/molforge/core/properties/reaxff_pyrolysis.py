"""Thermal degradation with ReaxFF (ADR-0052 §3), analysed as Li et al. 2021 (Comput. Theor. Chem. 1200, 113240).

Per job, from ``species.out`` (``fix reaxff/species``) and ``pyro_temp.dat``: the molecules against time and the
programmed temperature; when each product first appears; the molecule counts by class (inorganic, C1, C2, C3, C4+:
Li's Fig. 3); the carbons in the largest cluster and the mean carbons of the C4+ species (Fig. 4); and the residual
mass β(t), the mass in molecules with at least ``volatile_below_C`` carbons (a molecule with fewer is gas: Li's
criterion n < I, §3.2.1), relative to the start.

A ramp gives the programmed temperatures where β falls to 95 % and 50 %. Isothermal holds give Li's kinetics (§3.2):
per temperature the replicas' β and C4+ means are averaged; the end of the first stage t_m is the minimum of the
(smoothed) C4+ mean, or the end of the run when that minimum is not reached; k is the rate of dβ/dt = −k[β − β(t_m)]
that maximises the correlation of the model with β over t ≤ t_m; Ea and A come from ln k = ln A − Ea/RT over the
temperatures up to ``arrhenius_T_max``. Each replica's own k (with the same t_m) gives the spread.

ReaxFF degradation runs at thousands of kelvin and tens of K/ps, so every number is labelled with the heating rate or
the temperatures it came from: they are accelerated simulation values.
"""
from __future__ import annotations

import math
import re
from pathlib import Path
from typing import ClassVar

import numpy as np

from ..model.elements import MASS, Z_OF
from ..protocol import references as refs
from ..protocol.properties import ReaxffPyrolysis
from ..protocol.property_stages import PYRO_TEMP, SPECIES_FILE
from ..protocol.stages import Schema
from .base import Need, PropertyModule, mean_se
from .exchange_rate import arrhenius_fit

# the small products the papers report (Diao 2013, Li 2021), in Hill order; others are listed by count
NAMED = ("H2", "H2O", "CO", "CO2", "CH4", "CH2O", "C2H2", "C2H4", "NH3", "HCN", "N2", "C6H6O")
_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)")


def atoms_of(formula: str) -> dict[str, int]:
    """``{"C": 3, "H": 6, ...}`` of a species name as LAMMPS writes it (any element order)."""
    out: dict[str, int] = {}
    pos = 0
    for m in _TOKEN.finditer(formula):
        if m.start() != pos:
            raise ValueError(f"not a formula: {formula!r}")
        out[m.group(1)] = out.get(m.group(1), 0) + (int(m.group(2)) if m.group(2) else 1)
        pos = m.end()
    if pos != len(formula) or not out:
        raise ValueError(f"not a formula: {formula!r}")
    return out


def hill(atoms: dict[str, int]) -> str:
    """The Hill formula: C, then H, then the rest alphabetically (H alphabetically too without C)."""
    order = (["C", "H"] + sorted(k for k in atoms if k not in ("C", "H"))) if "C" in atoms else sorted(atoms)
    return "".join(f"{e}{atoms[e] if atoms[e] > 1 else ''}" for e in order if atoms.get(e))


def mass_of(atoms: dict[str, int]) -> float:
    return sum(MASS[Z_OF[e]] * n for e, n in atoms.items())


def read_species(path: Path) -> list[tuple[int, dict[str, int]]]:
    """Each output of ``fix reaxff/species``: (step, {Hill formula: count})."""
    out, names = [], None
    for ln in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        w = ln.split()
        if not w:
            continue
        if w[0] == "#":
            names = w[4:]                       # "# Timestep No_Moles No_Specs <species...>"
            continue
        if names is None:
            continue
        vals = [int(x) for x in w]
        counts: dict[str, int] = {}
        for nm, c in zip(names, vals[3:]):
            h = hill(atoms_of(nm))
            counts[h] = counts.get(h, 0) + c
        out.append((vals[0], counts))
        names = None
    return out


def read_temperature(path: Path) -> dict[int, float]:
    out = {}
    if not Path(path).exists():
        return out
    for ln in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        w = ln.split()
        if len(w) >= 2 and not ln.startswith("#"):
            out[int(w[0])] = float(w[1])
    return out


def _first_below(x: np.ndarray, y: np.ndarray, level: float) -> float | None:
    """x where y first falls to ``level`` (linear between the outputs); None if it never does."""
    idx = np.flatnonzero(y <= level)
    if not len(idx):
        return None
    k = int(idx[0])
    if k == 0 or y[k] == y[k - 1]:
        return float(x[k])
    return float(x[k - 1] + (level - y[k - 1]) * (x[k] - x[k - 1]) / (y[k] - y[k - 1]))


def smooth(y: np.ndarray, n: int) -> np.ndarray:
    """Centred running mean over ``n`` points (shorter at the ends); unchanged for n <= 1."""
    y = np.asarray(y, float)
    if n <= 1 or len(y) < 3:
        return y
    c = np.cumsum(np.insert(y, 0, 0.0))
    h = n // 2
    lo = np.clip(np.arange(len(y)) - h, 0, len(y))
    hi = np.clip(np.arange(len(y)) + h + 1, 0, len(y))
    return (c[hi] - c[lo]) / (hi - lo)


def first_stage_end(t: np.ndarray, c4: np.ndarray, smooth_n: int, end_fraction: float = 0.05) -> tuple[float, bool]:
    """Li's t_m: the time of the minimum of the C4+ species' mean carbon count (smoothed). (t_m, reached): when the
    minimum lies in the last ``end_fraction`` of the run, the second stage has not started and t_m is the run's end.
    A minimum in the first ``end_fraction`` (the mean has not fallen: nothing has happened yet), or a run of fewer
    than twice ``smooth_n`` outputs, places no t_m either: the run's end, not reached."""
    c = smooth(np.where(np.isfinite(c4), c4, np.nan), smooth_n)
    ok = np.isfinite(c)
    if not ok.any() or len(t) < 2 * max(1, smooth_n):
        return float(t[-1]), False
    k = int(np.nanargmin(np.where(ok, c, np.inf)))
    span = t[-1] - t[0]
    if t[k] >= t[0] + (1.0 - end_fraction) * span or t[k] <= t[0] + end_fraction * span:
        return float(t[-1]), False
    return float(t[k]), True


def first_order_k(t: np.ndarray, beta: np.ndarray, tm: float) -> float | None:
    """Li's k: the rate of dβ/dt = −k[β − β(t_m)], whose solution is β(t_m) + (β(0) − β(t_m)) e^{−kt}, that maximises
    the correlation coefficient with β over 0 <= t <= t_m (the correlation does not depend on β(t_m), only on k).
    None when β does not fall or fewer than five outputs lie before t_m."""
    w = (t <= tm + 1e-12) & np.isfinite(beta)
    tt, bb = t[w] - t[w][0], beta[w]
    if len(tt) < 5 or np.ptp(bb) <= 0 or bb[-1] >= bb[0]:
        return None

    def corr(lk):
        m = np.exp(-np.exp(lk) * tt)
        if np.ptp(m) <= 0:
            return -1.0
        return float(np.corrcoef(m, bb)[0, 1])
    span = max(tt[-1], 1e-9)
    grid = np.linspace(math.log(0.01 / span), math.log(1000.0 / span), 400)
    vals = [corr(g) for g in grid]
    j = int(np.argmax(vals))
    a, b = grid[max(0, j - 1)], grid[min(len(grid) - 1, j + 1)]
    for _ in range(60):                                         # golden section on ln k
        c1, c2 = b - 0.618034 * (b - a), a + 0.618034 * (b - a)
        if corr(c1) > corr(c2):
            b = c2
        else:
            a = c1
    return float(math.exp(0.5 * (a + b)))


_STAGE_VAR = re.compile(r"^variable\s+(s\d+)_(\w+)\s+equal\s+(\S+)", re.M)


def stage_settings(folder: Path) -> dict | None:
    """The settings of the ``reax_pyrolysis`` stage that ran in ``folder`` (its ``in.protocol``: the stage whose
    ``reaxff/species`` fix wrote the file), or None without one. They are what ran, so they take precedence over
    the protocol's settings: a smoke test's scaled times, a run from outside a protocol group."""
    f = Path(folder) / "in.protocol"
    if not f.exists():
        return None
    text = f.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"^fix\s+(s\d+)_spec\s+all\s+reaxff/species", text, re.M)
    if not m:
        return None
    got = {k: v for sid, k, v in _STAGE_VAR.findall(text) if sid == m.group(1)}
    try:
        return {k: float(got[k]) for k in ("T_start", "T_end", "ramp_ps", "hold_ps", "timestep")} | {
            "thermostat": "qtb" if int(float(got.get("thermostat", 0))) == 1 else "nh"}
    except (KeyError, ValueError):
        return None


def pyrolysis_job(folder: Path, run: dict, job: str, a: dict) -> dict:
    folder = Path(folder)
    rec = [r for r in read_species(folder / SPECIES_FILE) if r[0] > 0]     # step 0: no averaged bond orders yet
    if len(rec) < 2:
        raise ValueError(f"{folder}: {SPECIES_FILE} holds fewer than two outputs after the start")
    st = stage_settings(folder)
    if st is not None:                          # what ran: the stage's own temperatures, times and thermostat
        dt, T0, T1 = st["timestep"], st["T_start"], st["T_end"]
        ramp_ps, hold_ps, thermostat = st["ramp_ps"], st["hold_ps"], st["thermostat"]
        # a protocol job says its mode by its name; a folder analysed on its own gets the default name "ramp",
        # so a stage with no ramp is a hold whatever it is called
        iso = job != "ramp" or ramp_ps == 0
        if iso and ramp_ps == 0:
            T0 = T1
        if iso and job == "ramp":
            job = f"T{T1:.0f}"
    else:
        dt = float(run.get("timestep", 0.25))
        T0 = float(run.get("T_start", 300.0))
        thermostat = str(run.get("thermostat", "nh"))
        iso = job != "ramp"
        if iso:
            T1 = float(job.lstrip("T"))
            ramp_ps, hold_ps = float(run.get("heat_ps", 0.0)), float(run.get("iso_ps", 500.0))
        else:
            T1 = float(run.get("T_end", 3000.0))
            ramp_ps = (T1 - T0) / float(run.get("rate", 10.0))
            hold_ps = float(run.get("end_hold_ps", 0.0))
    steps = np.array([s for s, _ in rec])
    t = steps * dt / 1000.0
    T_set = np.where(t < ramp_ps, T0 + (T1 - T0) * t / ramp_ps if ramp_ps > 0 else T1, T1)
    Tm = read_temperature(folder / PYRO_TEMP)
    T_meas = np.array([Tm.get(int(s), math.nan) for s in steps])

    formulas = sorted({f for _, c in rec for f in c})
    atoms = {f: atoms_of(f) for f in formulas}
    mass = {f: mass_of(atoms[f]) for f in formulas}
    nC = {f: atoms[f].get("C", 0) for f in formulas}
    I = int(a["volatile_below_C"])

    def residual(counts):
        return sum(mass[f] * n for f, n in counts.items() if nC[f] >= I)

    res = np.array([residual(c) for _, c in rec])
    beta = res / res[0] if res[0] > 0 else np.full(len(res), np.nan)
    classes = {"inorganic": [], "C1": [], "C2": [], "C3": [], "C4+": []}
    c4_mean, cmax = [], []
    for _, c in rec:
        n = {k: 0 for k in classes}
        c4 = []
        for f, k in c.items():
            key = "inorganic" if nC[f] == 0 else f"C{nC[f]}" if nC[f] < 4 else "C4+"
            n[key] += k
            if nC[f] >= 4:
                c4 += [nC[f]] * k
        for key in classes:
            classes[key].append(n[key])
        c4_mean.append(float(np.mean(c4)) if c4 else math.nan)
        cmax.append(max(nC[f] for f, k in c.items() if k > 0))

    start = set(f for f, n in rec[0][1].items() if n > 0)
    first = {}
    for k, (_, c) in enumerate(rec):
        for f, n in c.items():
            if n > 0 and f not in start and f not in first:
                first[f] = {"t_ps": float(t[k]), "T_set_K": float(T_set[k]), "T_K": float(T_meas[k])}
    end = rec[-1][1]
    top = sorted(((f, n) for f, n in end.items() if n > 0), key=lambda x: (-x[1], x[0]))[:int(a["top_n"])]
    named = {f: [int(c.get(f, 0)) for _, c in rec] for f in NAMED}

    out = {"kind": "reaxff_pyrolysis", "job": job, "mode": "isothermal" if iso else "ramp", "T_K": T1,
           "T_start_K": T0, "ramp_ps": ramp_ps, "hold_ps": hold_ps, "timestep_fs": dt,
           "rate_K_ps": None if iso else ((T1 - T0) / ramp_ps if ramp_ps > 0 else None),
           "thermostat": thermostat, "volatile_below_C": I,
           "time_ps": t.tolist(), "T_set_K": T_set.tolist(), "T_meas_K": T_meas.tolist(),
           "beta": beta.tolist(), "classes": classes, "c4_mean_C": c4_mean, "max_cluster_C": cmax,
           "named": named, "molecules": [sum(c.values()) for _, c in rec], "outputs": len(rec),
           "first_products": [{"formula": f, **v} for f, v in sorted(first.items(), key=lambda x: x[1]["t_ps"])
                              ][:int(a["top_n"])],
           "products_end": [{"formula": f, "count_end": n, "C": nC[f], **(first.get(f) or {"t_ps": None})}
                            for f, n in top]}
    if not np.isfinite(beta).all():
        out["note"] = (f"no molecule had {I} or more carbons at the start: no residual mass; the products and their "
                       "first appearance are still listed")
    elif iso:
        h = t >= ramp_ps
        tm, reached = first_stage_end(t[h], np.array(c4_mean)[h], int(a["tm_smooth_points"]))
        out.update({"t_m_ps": tm - ramp_ps, "t_m_reached": reached,
                    "k_per_ps": first_order_k(t[h] - ramp_ps, beta[h], tm - ramp_ps), "beta_end": float(beta[-1])})
    else:
        out["T_beta95_K"] = _first_below(T_set, beta, 0.95)
        out["T_beta50_K"] = _first_below(T_set, beta, 0.50)
        out["beta_end"] = float(beta[-1])
    return out


def _mean_curve(curves: list[list[float]]) -> np.ndarray:
    n = min(len(c) for c in curves)
    return np.nanmean(np.array([np.asarray(c[:n], float) for c in curves]), axis=0)


def pyrolysis_group(project, results: list[dict], a: dict) -> dict:
    ramps = [r for r in results if r["mode"] == "ramp"]
    isos = [r for r in results if r["mode"] == "isothermal" and "t_m_ps" in r]
    out: dict = {"property": "reaxff_pyrolysis", "label": "ReaxFF, accelerated (high T, fast heating)",
                 "volatile_below_C": int(a["volatile_below_C"])}
    if ramps:
        rates = sorted({r["rate_K_ps"] for r in ramps})
        out["ramp"] = {"rate_K_ps": rates[0] if len(rates) == 1 else rates, "replicas": len(ramps)}
        for key in ("T_beta95_K", "T_beta50_K"):
            v = [r[key] for r in ramps if r.get(key) is not None]
            out["ramp"][key] = mean_se(v) if v else None
            out["ramp"][key + "_reached"] = f"{len(v)} of {len(ramps)}"
        firsts: dict[str, list[float]] = {}
        for r in ramps:
            for p in r["first_products"]:
                firsts.setdefault(p["formula"], []).append(p["T_set_K"])
        out["ramp"]["first_products"] = sorted(
            ({"formula": f, "T_set_K": mean_se(v), "replicas": len(v)} for f, v in firsts.items()
             if len(v) == len(ramps)), key=lambda x: x["T_set_K"][0])[:15]
    if isos:
        by_T: dict[float, list[dict]] = {}
        for r in isos:
            by_T.setdefault(r["T_K"], []).append(r)
        rows = []
        for T in sorted(by_T):
            rs = by_T[T]
            n = min(len(r["time_ps"]) for r in rs)
            t = np.asarray(rs[0]["time_ps"][:n]) - rs[0]["ramp_ps"]
            beta, c4 = _mean_curve([r["beta"] for r in rs]), _mean_curve([r["c4_mean_C"] for r in rs])
            h = t >= 0
            tm, reached = first_stage_end(t[h], c4[h], int(a["tm_smooth_points"]))
            k = first_order_k(t[h], beta[h], tm)
            ks = [first_order_k(np.asarray(r["time_ps"][:n])[h] - r["ramp_ps"], np.asarray(r["beta"][:n])[h], tm)
                  for r in rs]
            ks = [x for x in ks if x]
            m, se = mean_se(ks) if len(ks) > 1 else (ks[0] if ks else None, None)
            rows.append({"T": T, "replicas": len(rs), "t_m_ps": tm, "t_m_reached": reached,
                         "beta_t_m": float(np.interp(tm, t[h], beta[h])), "k_per_ps": k,
                         "k_replicas_mean": m, "k_replicas_se": se, "k_replicas_n": len(ks)})
        out["per_T"] = rows
        use = [r for r in rows if r["k_per_ps"] and r["T"] <= float(a["arrhenius_T_max"])]
        fit = arrhenius_fit([r["T"] for r in use], [r["k_per_ps"] * 1000.0 for r in use])     # per ns
        if fit:
            fit["A_per_ps"] = fit.pop("A_per_ns") / 1000.0
            fit["T_range_K"] = [use[0]["T"], use[-1]["T"]]
            fit["method"] = "Li et al. 2021: k from the replica-averaged residual mass, Arrhenius over T"
        out["arrhenius"] = fit
        pts = [(r["T_K"], first_order_k(np.asarray(r["time_ps"]) - r["ramp_ps"], np.asarray(r["beta"]),
                                        next(x["t_m_ps"] for x in rows if x["T"] == r["T_K"])))
               for r in isos if r["T_K"] <= float(a["arrhenius_T_max"])]
        rep = arrhenius_fit([p[0] for p in pts if p[1]], [p[1] * 1000.0 for p in pts if p[1]])
        out["arrhenius_replicas"] = ({"Ea_kJ_mol": rep["Ea_kJ_mol"], "Ea_se_kJ_mol": rep["Ea_se_kJ_mol"],
                                      "n_points": rep["n_points"]} if rep else None)
    ref = refs.get(project, "reaxff_pyrolysis") if project is not None else None
    if ref:
        out["reference"] = dict(ref)
        if ref.get("Ea_kJ_mol") is not None and out.get("arrhenius"):
            out["reference"]["difference_pct"] = 100.0 * (out["arrhenius"]["Ea_kJ_mol"] / float(ref["Ea_kJ_mol"]) - 1.0)
    return out


class ReaxffPyrolysisModule(PropertyModule):
    id = "reaxff_pyrolysis"
    name = "Thermal degradation (ReaxFF)"
    property = "reaxff_pyrolysis"
    version = "1"
    protocol = ReaxffPyrolysis
    analysis_schema: ClassVar[Schema] = {
        "volatile_below_C": (6, "", "a molecule with fewer carbons than this is gas (Li et al. 2021's I; they used "
                                    "4-13, Ea nearly the same for 6-12)"),
        "tm_smooth_points": (21, "", "outputs in the running mean of the C4+ carbon count before its minimum (t_m) "
                                     "is taken (21 = 2 ps at 0.1 ps)"),
        "arrhenius_T_max": (2100.0, "K", "highest temperature in the Arrhenius fit (Li: above 2,100 K t_m is too "
                                         "short to fit)"),
        "top_n": (25, "", "products listed per run"),
    }

    def default_job(self) -> str:
        return "ramp"

    def needs(self, run: dict, job: str) -> list[Need]:
        every = f"{run.get('species_ps', '')} ps"
        return [Need(SPECIES_FILE, "the molecules (fix reaxff/species)", every, "species_ps"),
                Need(PYRO_TEMP, "the temperature at each species output", every, "species_ps", optional=True)]

    def analyse_run(self, folder, run, job, analysis):
        return pyrolysis_job(folder, run, job, analysis)

    def summarise(self, project, results, analysis):
        return pyrolysis_group(project, results, analysis)

    def series(self, r):
        ramp = r["mode"] == "ramp"
        x = r["T_set_K"] if ramp else r["time_ps"]
        cur = [{"name": "residual mass β", "x": x, "y": r["beta"], "style": "line"}] if all(
            math.isfinite(b) for b in r["beta"]) else []
        n = max(1, max(max(v) for v in r["classes"].values()))
        cur += [{"name": f"{k} molecules / {n}", "x": x, "y": [c / n for c in v], "style": "line"}
                for k, v in r["classes"].items()]
        return {"x": "programmed temperature (K)" if ramp else "time (ps)", "y": "fraction", "curves": cur}

    def values(self, g):
        out = []
        rp = g.get("ramp") or {}
        for key, nm in (("T_beta95_K", "T at 95 % residual mass"), ("T_beta50_K", "T at 50 % residual mass")):
            if rp.get(key):
                out.append({"name": f"{nm} ({rp['rate_K_ps']} K/ps)", "value": rp[key][0], "se": rp[key][1],
                            "unit": "K"})
        for row in g.get("per_T") or []:
            if row["k_per_ps"] is not None:
                out.append({"name": f"k at {row['T']:g} K", "value": row["k_per_ps"], "se": row["k_replicas_se"],
                            "unit": "1/ps"})
        f = g.get("arrhenius")
        if f:
            out.append({"name": f"Ea, first stage ({f['T_range_K'][0]:g}-{f['T_range_K'][1]:g} K)",
                        "value": f["Ea_kJ_mol"], "se": f["Ea_se_kJ_mol"], "unit": "kJ/mol"})
        return out

    def checks(self, g):
        out = []
        rp = g.get("ramp") or {}
        if rp:
            out.append({"name": "ramp reached 50 % residual mass", "outcome": "pass" if rp.get("T_beta50_K") else "no",
                        "text": f"{rp.get('T_beta50_K_reached')} replicas"})
        late = [f"{r['T']:g} K" for r in g.get("per_T") or [] if not r["t_m_reached"]]
        if late:
            out.append({"name": "end of the first stage (t_m)", "outcome": "not reached",
                        "text": "at " + ", ".join(late) + ": the run's end used as t_m (as Li et al. 2021 did below "
                                "1,700 K)"})
        ref = g.get("reference")
        if ref and ref.get("difference_pct") is not None:
            out.append({"name": "Ea against the reference", "outcome": f"{ref['difference_pct']:+.0f} %",
                        "text": f"{ref['Ea_kJ_mol']} kJ/mol, {ref.get('source', '')}"})
        return out

    def labels(self, results, group):
        rp = group.get("ramp") or {}
        return {**super().labels(results, group), "method": group["label"],
                "heating_rate_K_ps": rp.get("rate_K_ps"),
                "T_iso_K": [r["T"] for r in group.get("per_T") or []] or None,
                "thermostat": sorted({r.get("thermostat", "nh") for r in results}),
                "gas_criterion": f"fewer than {group['volatile_below_C']} carbons",
                "timestep_fs": sorted({r["timestep_fs"] for r in results})[0] if results else None}
