"""Dielectric constant of the model from its dipole fluctuations (ADR-0034 §2; user 2026-12-05).

* **Per run** (``transport_produce`` with ``dipole_every``): the box's total dipole M (e·Å) at a fixed volume; with
  Ewald sums and conducting boundaries (Neumann, Mol. Phys. 1983, 50, 841),
  ε = 1 + (⟨M²⟩ − ⟨M⟩²) / (3 ε₀ V k_B T). The running ε against time is kept (it converges over nanoseconds in polar
  liquids), the two halves of the run are compared, and the SE comes from four time blocks.
* **Neutral molecules.** The formula needs every molecule neutral: a box with ions has a dipole that grows with the
  ions' displacement, and its ε is not defined this way (refused).
* **Group:** mean ± SE over the replicas. The model has no electronic polarisation, so it lacks about ε∞ − 1 (ε∞ ≈ 2
  for organics). Only when the user gives a refractive index with its source is ε + (n² − 1) reported beside it,
  labelled (⚑ b). No built-in ε∞.
* **References:** ``system/references.json`` ``dielectric_constant`` (``epsilon``, ``T_K``, ``source``), compared with
  the corrected value when there is one, else with the model's (and the comparison says so).
"""
from __future__ import annotations

import math
import re
from pathlib import Path
from typing import ClassVar

import numpy as np

from ..protocol import references as refs
from ..protocol.properties import DielectricConstant
from ..protocol.property_stages import DIPOLE_FILE
from ..protocol.stages import Schema
from . import feasibility as fz
from .base import Need, PropertyModule, mean_se
from .transport import KB, Z_AGREES, transport_volume

E_CHARGE = 1.602176634e-19                    # C
EPS0 = 8.8541878128e-12                       # F/m
N_BLOCKS = 4
NEUTRAL_TOL = 1e-3                            # e: a molecule's net charge counted as zero
NO_ELECTRONIC = ("a fixed-charge model has no electronic polarisation: its ε lacks about ε∞ − 1 (ε∞ ≈ n², about 2 for "
                 "organic liquids)")


def read_dipole(path: Path) -> tuple[np.ndarray, np.ndarray]:
    d = np.loadtxt(path, comments="#", ndmin=2)
    if len(d) < 10:
        raise ValueError(f"{path}: too few samples")
    return d[:, 0], d[:, 1:4]


def epsilon(M: np.ndarray, V_A3: float, T: float) -> float:
    """ε from dipoles M (samples × 3, e·Å) at volume V (Å³) and T (K), conducting boundaries."""
    fluct = float(np.mean(np.sum(M * M, axis=1)) - np.sum(M.mean(axis=0) ** 2))      # (e·Å)²
    return 1.0 + fluct * (E_CHARGE * 1e-10) ** 2 / (3.0 * EPS0 * V_A3 * 1e-30 * KB * T)


def running_epsilon(M: np.ndarray, V_A3: float, T: float, points: int = 200) -> tuple[np.ndarray, np.ndarray]:
    """ε over the first k samples, at ``points`` k spaced evenly (from 10 samples)."""
    n = len(M)
    c1 = np.cumsum(M, axis=0)
    c2 = np.cumsum(np.sum(M * M, axis=1))
    k = np.unique(np.linspace(10, n, points).astype(int))
    fl = c2[k - 1] / k - np.sum((c1[k - 1] / k[:, None]) ** 2, axis=1)
    return k, 1.0 + fl * (E_CHARGE * 1e-10) ** 2 / (3.0 * EPS0 * V_A3 * 1e-30 * KB * T)


def molecule_charges(folder: Path) -> np.ndarray | None:
    """Each molecule's net charge (e) from the data file the run's input reads, or None when it cannot be read."""
    from ..io.lammps_data import read_data
    folder = Path(folder)
    try:
        m = re.search(r"^\s*read_data\s+(\S+)",
                      (folder / "in.protocol").read_text(encoding="utf-8", errors="replace"), re.M)
        s = read_data(folder / m.group(1))
    except (OSError, AttributeError, ValueError):
        return None
    mol, q = np.asarray(s.atoms["mol"], int), np.asarray(s.atoms["charge"], float)
    return np.array([q[mol == k].sum() for k in np.unique(mol)])


def dielectric_job(folder: Path, run: dict, analysis: dict) -> dict:
    folder = Path(folder)
    T = float(run["T"])
    steps, M = read_dipole(folder / DIPOLE_FILE)
    V = transport_volume(folder)
    if V is None:
        raise ValueError(f"{folder}: the log has no MOLFORGE_TRANSPORT_VOLUME")
    dt_fs = float(run.get("timestep", 1.0) or 1.0)
    q = molecule_charges(folder)
    if q is not None and np.any(np.abs(q) > NEUTRAL_TOL):
        raise ValueError(f"{folder}: {int(np.sum(np.abs(q) > NEUTRAL_TOL))} molecule(s) carry a net charge: the total "
                         "dipole of a box with ions grows with their displacement, so ε is not defined from its "
                         "fluctuations (ADR-0034)")
    eps = epsilon(M, V, T)
    n = len(M)
    h = n // 2
    e1, e2 = epsilon(M[:h], V, T), epsilon(M[h:], V, T)
    nb = n // N_BLOCKS
    blocks = [epsilon(M[b * nb:(b + 1) * nb], V, T) for b in range(N_BLOCKS)]
    se = float(np.std(blocks, ddof=1) / math.sqrt(N_BLOCKS))
    k, run_eps = running_epsilon(M, V, T)
    t = (steps[k - 1] - steps[0]) * dt_fs / 1000.0
    halves = abs(e1 - e2) / max(eps - 1.0, 1e-12)
    problems = []
    if halves > float(analysis["half_tol"]):
        problems.append(f"the run's halves give ε {e1:.3g} and {e2:.3g} ({100 * halves:.0f} % of ε − 1 apart): "
                        "not converged; a longer production")
    return {"kind": "dielectric_constant", "T": T, "liquid": str(run.get("liquid") or ""), "epsilon": eps,
            "epsilon_se": se, "halves": [e1, e2], "half_difference": halves, "blocks": blocks, "volume_A3": V,
            "samples": int(n), "prod_ps": float((steps[-1] - steps[0]) * dt_fs / 1000.0),
            "mean_M_eA": M.mean(axis=0).tolist(), "running": {"t": t.tolist(), "epsilon": run_eps.tolist()},
            "neutral_checked": q is not None, "window_ps": fz.production_window_ps(run), "problems": problems}


class DielectricModule(PropertyModule):
    id = "dielectric_constant"
    name = "Dielectric constant (dipole fluctuations; liquids and uncured mixtures)"
    property = "dielectric_constant"
    version = "1"
    protocol = DielectricConstant
    cites = ("lammps",)
    analysis_schema: ClassVar[Schema] = {
        "half_tol": (0.2, "", "converged when the run's two halves agree within this fraction of ε − 1"),
        "n_refractive": (0.0, "", "a refractive index for the labelled electronic correction ε + (n² − 1) (0 = none)"),
        "n_source": ("", "", "where that refractive index comes from (required with it)"),
    }

    def default_job(self) -> str:
        return "transport"

    def needs(self, run, job):
        return [Need(DIPOLE_FILE, "the box's total dipole moment", f"{run.get('dipole_fs', 10.0)} fs", "dipole_fs"),
                Need("log.lammps", "the production's volume (MOLFORGE_TRANSPORT_VOLUME)")]

    def analyse_run(self, folder, run, job, analysis):
        out = dielectric_job(folder, run, analysis)
        out["glass"] = bool(int(run.get("allow_glass", 0) or 0))
        return out

    def summarise(self, project, results, analysis):
        T = results[0]["T"]
        vals = [r["epsilon"] for r in results]
        ses = [r["epsilon_se"] for r in results]
        out = {"property": "dielectric_constant", "T": T, "n": len(results),
               "liquid": str(results[0].get("liquid") or ""),
               "epsilon": list(mean_se(vals)) if len(vals) > 1 else [vals[0], ses[0]],
               "half_difference": [r["half_difference"] for r in results],
               "glass": any(r.get("glass") for r in results),
               "neutral_checked": all(r.get("neutral_checked") for r in results)}
        n_ref = float(analysis.get("n_refractive") or 0.0)
        if n_ref > 0:
            src = str(analysis.get("n_source") or "").strip()
            if not src:
                raise ValueError("a refractive index for the electronic correction needs its source (n_source)")
            if n_ref < 1.0:
                raise ValueError(f"refractive index {n_ref:g} < 1")
            out["electronic"] = {"n": n_ref, "eps_inf": n_ref ** 2, "source": src}
            out["epsilon_corrected"] = [out["epsilon"][0] + n_ref ** 2 - 1.0, out["epsilon"][1]]
        out["scatter"] = {"epsilon": {"values": vals, "thermal_se": ses, "unit": "", "window_ps": fz.mean_window(results)}}
        ref = refs.get(project, "dielectric_constant") if project is not None else None
        if ref and abs(float(ref["T_K"]) - T) <= 1.0:
            sim = out.get("epsilon_corrected", out["epsilon"])
            u = float(ref.get("u") or 0.0)
            if math.isfinite(sim[1]) and math.hypot(sim[1], u) > 0:
                out["reference"] = {**ref, "z": (sim[0] - float(ref["epsilon"])) / math.hypot(sim[1], u),
                                    "compared": "ε + (n² − 1)" if "epsilon_corrected" in out else
                                    "the model's ε (no electronic part: expected below the measured value)"}
        return out

    def values(self, g):
        out = [{"name": "ε (the model's, no electronic polarisation)", "value": g["epsilon"][0], "se": g["epsilon"][1],
                "unit": ""}]
        if "epsilon_corrected" in g:
            out.append({"name": f"ε + (n² − 1), n = {g['electronic']['n']:g} (labelled)",
                        "value": g["epsilon_corrected"][0], "se": g["epsilon_corrected"][1], "unit": ""})
        return out

    def checks(self, g):
        out = [{"name": "route", "outcome": "reported",
                "text": f"total-dipole fluctuations, NVT at the NPT mean volume, conducting boundaries, {g['T']:g} K; "
                        f"{g['n']} replica(s)"},
               {"name": "electronic polarisation", "outcome": "labelled",
                "text": NO_ELECTRONIC + (f"; corrected with n = {g['electronic']['n']:g} ({g['electronic']['source']})"
                                         if "electronic" in g else "; not corrected (no refractive index given)")}]
        tol = g["analysis_settings"]["half_tol"]
        bad = [k + 1 for k, h in enumerate(g["half_difference"]) if h > tol]
        out.append({"name": "convergence", "outcome": "warning" if bad else "passed",
                    "text": "the halves of each run differ by " + ", ".join(f"{100 * h:.0f}" for h in g["half_difference"])
                            + " % of ε − 1" + (f"; replica(s) {bad} beyond {100 * tol:.0f} %: not converged" if bad else "")})
        if g.get("glass"):
            out.append({"name": "glass", "outcome": "warning",
                        "text": "a network below its Tg, run on request: its dipoles barely reorient within the run, so "
                                "ε is not converged (a lower bound)"})
        if not g.get("neutral_checked"):
            out.append({"name": "neutral molecules", "outcome": "not checked",
                        "text": "the data file could not be read: every molecule must be neutral for this formula"})
        ref = g.get("reference")
        if ref:
            out.append({"name": "reference", "outcome": "agrees" if abs(ref["z"]) <= Z_AGREES else "differs",
                        "text": f"{ref['compared']} against {ref['epsilon']:g} at {ref['T_K']:g} K ({ref['source']}): "
                                f"z = {ref['z']:+.1f}"})
        return out

    def labels(self, results, group):
        lab = {**super().labels(results, group), "T_K": group["T"], "ensemble": "NVT at the NPT mean volume",
               "electronic": f"n² − 1 added (n {group['electronic']['n']:g})" if "electronic" in group else "none"}
        if group.get("glass"):
            lab["converged"] = "no (glass)"
        return lab

    def series(self, r):
        return {"x": "t (ps)", "y": "running ε",
                "curves": [{"name": "ε over the run so far", "x": r["running"]["t"], "y": r["running"]["epsilon"],
                            "style": "line"}]}

    def feasibility(self, project, run, replicas, atoms, noise, structure=None, cost_su=None):
        sc = fz.replica_scatter(self.id, "epsilon", atoms)
        th, basis = fz.thermal_part(None, sc, atoms, fz.production_window_ps(run))
        return [fz.verdict("ε", "", None, "", th, sc, replicas, atoms, cost_su,
                           basis if th is not None else
                           "thermal part not modelled before the run: the time blocks of each run give it")]

    def scatter_quantities(self, group):
        sc = group.get("scatter") or {}
        return {"epsilon": sc["epsilon"]} if "epsilon" in sc else {}
