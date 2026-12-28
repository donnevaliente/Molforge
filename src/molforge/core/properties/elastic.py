"""Elastic constants by finite ± strains (ADR-0029 §2; user, 2026-11-29: stress time-averaged at temperature,
constants from a minimised box labelled "0 K, minimised", no Born / fluctuation route).

Per run: C_ij = [σ_i(+ε_j) − σ_i(−ε_j)] / 2ε, σ = −P, each with its SE from the block errors of the two stresses;
C symmetrised, with its asymmetry against its SE as a check (a large one: noise, or a box not at equilibrium);
the bulk and shear moduli as Voigt, Reuss and Hill averages; E and ν from Hill. Voigt order: xx, yy, zz, yz, xz,
xy (shear components as engineering strains).
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import ClassVar

import numpy as np

from ..analysis import stats
from ..protocol import references as refs
from ..protocol.properties import ELASTIC_STATES, ElasticConstants, elastic_tag
from ..protocol.stages import Schema
from . import feasibility as fz
from .base import Need, PropertyModule, mean_se

ATM_TO_GPA = 1.01325e-4
LAMMPS_TO_VOIGT = [0, 1, 2, 5, 4, 3]          # pxx pyy pzz pxy pxz pyz -> xx yy zz yz xz xy
NAMES = ["xx", "yy", "zz", "yz", "xz", "xy"]
# the 12 constants that vanish for an isotropic (and a cubic) solid: normal-shear and shear-shear couplings
NULL = [(i, j) for i in range(3) for j in range(3, 6)] + [(3, 4), (3, 5), (4, 5)]


def read_state(path: Path, timestep_fs: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    """Mean stress (GPa, Voigt order, tension positive) of one strained state and its SE (0 for a minimised box)."""
    d = np.loadtxt(path, comments="#", ndmin=2)
    if not d.size:
        raise ValueError(f"{path}: empty")
    sig = -d[:, 1:7] * ATM_TO_GPA
    sig = sig[:, LAMMPS_TO_VOIGT]
    if len(d) == 1:
        return sig[0], np.zeros(6)
    t = d[:, 0] * timestep_fs / 1000.0
    st = [stats.replica_stat(sig[:, k], t, drop_fraction=0.0) for k in range(6)]
    return np.array([s.mean for s in st]), np.array([s.se for s in st])


def moduli(C: np.ndarray) -> dict:
    S = np.linalg.inv(C)
    KV = (C[0, 0] + C[1, 1] + C[2, 2] + 2 * (C[0, 1] + C[0, 2] + C[1, 2])) / 9.0
    GV = (C[0, 0] + C[1, 1] + C[2, 2] - (C[0, 1] + C[0, 2] + C[1, 2]) + 3 * (C[3, 3] + C[4, 4] + C[5, 5])) / 15.0
    KR = 1.0 / (S[0, 0] + S[1, 1] + S[2, 2] + 2 * (S[0, 1] + S[0, 2] + S[1, 2]))
    GR = 15.0 / (4 * (S[0, 0] + S[1, 1] + S[2, 2]) - 4 * (S[0, 1] + S[0, 2] + S[1, 2]) + 3 * (S[3, 3] + S[4, 4]
                                                                                               + S[5, 5]))
    KH, GH = (KV + KR) / 2, (GV + GR) / 2
    return {"K_voigt": float(KV), "K_reuss": float(KR), "K_hill": float(KH), "G_voigt": float(GV),
            "G_reuss": float(GR), "G_hill": float(GH), "E_hill": float(9 * KH * GH / (3 * KH + GH)),
            "nu_hill": float((3 * KH - 2 * GH) / (2 * (3 * KH + GH))),
            "eigenvalues": [float(x) for x in np.linalg.eigvalsh(C)]}


def elastic_job(folder: Path, run: dict) -> dict:
    e = float(run["strain"])
    C, se = np.zeros((6, 6)), np.zeros((6, 6))
    for comp in range(1, 7):
        sp, ep = read_state(Path(folder) / f"elastic_{elastic_tag(comp, 1)}.dat")
        sm, em = read_state(Path(folder) / f"elastic_{elastic_tag(comp, -1)}.dat")
        C[:, comp - 1] = (sp - sm) / (2 * e)
        se[:, comp - 1] = np.hypot(ep, em) / (2 * e)
    asym = np.abs(C - C.T)
    asym_se = np.hypot(se, se.T)
    i, j = np.unravel_index(int(np.argmax(asym)), asym.shape)
    Cs = (C + C.T) / 2
    se_s = np.hypot(se, se.T) / 2
    null = np.array([Cs[i, j] for i, j in NULL])
    null_se = float(np.mean([se_s[i, j] for i, j in NULL]))
    zero_K = bool(int(run.get("minimise", 0)))
    return {"kind": "elastic_constants", "T": float(run["T"]), "strain": e, "zero_K": zero_K,
            "conditions": "0 K, minimised" if zero_K else f"{float(run['T']):g} K, stress time-averaged",
            "C_GPa": Cs.tolist(), "C_se_GPa": (np.hypot(se, se.T) / 2).tolist(), "C_raw_GPa": C.tolist(),
            "asymmetry": {"max_GPa": float(asym[i, j]), "pair": f"C{i + 1}{j + 1}/C{j + 1}{i + 1}",
                          "se_GPa": float(asym_se[i, j])},
            "isotropy_null": {"rms_GPa": float(np.sqrt(np.mean(null ** 2))), "block_se_GPa": null_se}, **moduli(Cs)}


def elastic_group(results: list[dict]) -> dict:
    C = np.array([r["C_GPa"] for r in results])
    out = {"property": "elastic_constants", "n": len(results), "T": results[0]["T"], "strain": results[0]["strain"],
           "conditions": results[0]["conditions"], "zero_K": results[0]["zero_K"],
           "C_GPa": C.mean(axis=0).tolist(),
           "C_se_GPa": (C.std(axis=0, ddof=1) / math.sqrt(len(C))).tolist() if len(C) > 1 else
           results[0]["C_se_GPa"]}
    for k in ("K_voigt", "K_reuss", "K_hill", "G_voigt", "G_reuss", "G_hill", "E_hill", "nu_hill"):
        out[k] = mean_se([r[k] for r in results])
    out["stable"] = all(min(r["eigenvalues"]) > 0 for r in results)
    nulls = [r["isotropy_null"] for r in results if r.get("isotropy_null")]          # results before it: none
    out["isotropy_null"] = max(nulls, key=lambda a: a["rms_GPa"]) if nulls else {}
    out["asymmetry"] = max((r["asymmetry"] for r in results), key=lambda a: a["max_GPa"] / (a["se_GPa"] or 1e-12))
    out["scatter"] = {"E_hill": {"values": [r["E_hill"] for r in results], "thermal_se": None, "unit": "GPa"}}
    out["text"] = (f"K {out['K_hill'][0]:.2f} ± {out['K_hill'][1]:.2f} GPa, G {out['G_hill'][0]:.2f} ± "
                   f"{out['G_hill'][1]:.2f} GPa (Hill), {out['conditions']}, {len(results)} networks")
    return out


class ElasticModule(PropertyModule):
    id = "elastic_constants"
    name = "Elastic constants (finite ± strains)"
    property = "elastic_constants"
    version = "1"
    protocol = ElasticConstants
    analysis_schema: ClassVar[Schema] = {}

    def default_job(self) -> str:
        return "elastic"

    def needs(self, run, job):
        return [Need(f"elastic_{elastic_tag(c, s)}.dat", f"the stress of the {'+' if s > 0 else '−'}{NAMES[c - 1]} "
                     "strained box", "0.1 ps", "the strain_state stage") for c, s in ELASTIC_STATES]

    def analyse_run(self, folder, run, job, analysis):
        return elastic_job(folder, run)

    def summarise(self, project, results, analysis):
        return elastic_group(results)

    def values(self, g):
        C, se = np.array(g["C_GPa"]), np.array(g["C_se_GPa"])
        out = [{"name": f"C{i + 1}{j + 1}", "value": float(C[i, j]), "se": float(se[i, j]), "unit": "GPa"}
               for i, j in ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2), (3, 3), (4, 4), (5, 5))]
        for k, name, unit in (("K_hill", "bulk modulus K (Hill)", "GPa"), ("G_hill", "shear modulus G (Hill)", "GPa"),
                              ("E_hill", "Young's modulus E (Hill)", "GPa"), ("nu_hill", "Poisson's ratio ν (Hill)", "")):
            out.append({"name": name, "value": g[k][0], "se": g[k][1], "unit": unit})
        return out

    def checks(self, g):
        a = g["asymmetry"]
        z = a["max_GPa"] / a["se_GPa"] if a["se_GPa"] else math.inf
        out = [{"name": "mechanical stability", "outcome": "pass" if g["stable"] else "fail",
                "text": "every replica's C is positive definite" if g["stable"] else
                "a replica's C has a negative eigenvalue: the box was not at equilibrium, or the strain is too large"},
               {"name": "symmetry", "outcome": "pass" if z <= 3 else "warning",
                "text": f"largest |C_ij − C_ji| {a['max_GPa']:.3g} GPa ({a['pair']}) is {z:.2g} SE, the largest of "
                        "15 pairs (noise alone stays under 3 SE)"
                        + ("" if z <= 3 else ": more than noise; check the equilibration or the strain")},
               self._null_check(g),
               {"name": "conditions", "outcome": "reported", "text": g["conditions"]
                + (" (user rule: constants from a minimised box are labelled so)" if g["zero_K"] else "")}]
        return out

    @staticmethod
    def _null_check(g: dict) -> dict:
        """The 12 constants an isotropic network does not have: their scatter is an SE measured from the result
        itself. Far above the block SE, the stresses carry slow fluctuations the block error misses (as the step-
        strain stresses did, docs/phase3b.md §19), or the network is anisotropic at this size: either way the
        constants are uncertain by about that much."""
        n = g.get("isotropy_null") or {}
        rms, bse = n.get("rms_GPa"), n.get("block_se_GPa")
        if rms is None or not bse:
            return {"name": "isotropy null test", "outcome": "reported", "text": "no block SE (minimised boxes)"
                    + (f"; the constants an isotropic network does not have scatter by {rms:.3g} GPa" if rms else "")}
        ratio = rms / bse
        ok = ratio <= 2
        return {"name": "isotropy null test", "outcome": "pass" if ok else "warning",
                "text": f"the 12 constants an isotropic network does not have scatter by {rms:.3g} GPa, {ratio:.2g} "
                        "times their block SE" + ("" if ok else
                        f": the block SEs are too small (slow stress fluctuations, or a network anisotropic at this "
                        f"size); take {rms:.2g} GPa as the uncertainty of each constant. Longer averaging (avg_ps), a "
                        "larger box or more networks reduce it; the 0 K route (minimise) has no thermal noise but is "
                        "labelled 0 K")}

    def labels(self, results, group):
        return {**super().labels(results, group), "conditions": group["conditions"], "strain": group["strain"],
                "T_K": None if group["zero_K"] else group["T"]}

    def series(self, r):
        if not r.get("C_GPa"):
            return {}
        C = np.array(r["C_GPa"])
        return {"x": "Voigt component j", "y": "C_ij (GPa)", "curves": [
            {"name": f"row {NAMES[i]}", "x": list(range(1, 7)), "y": C[i].tolist(), "style": "points"}
            for i in range(6)]}

    # ------------------------------------------------------------------ feasibility (ADR-0028 §4)
    def noise_run(self, run):
        return None if int(run.get("minimise", 0)) else (float(run["T"]), 1)

    def feasibility(self, project, run, replicas, atoms, noise, structure=None, cost_su=None):
        ns = noise.get("normal_stress")
        e = float(run["strain"])
        th = math.sqrt(2.0) * ns.se(float(run["avg_ps"]), atoms) / (2 * e) / 1000.0 if ns else None
        ref = refs.get(project, "youngs_modulus") if project is not None else None
        sig = float(ref["E_GPa"]) if ref else None
        basis = f"measured E {sig:g} GPa ({ref['source']}), the order of C11" if ref else ""
        if int(run.get("minimise", 0)):
            th, tb = 0.0, "no thermal noise: each box is minimised (0 K)"
        else:
            tb = (f"thermal {th:.3g} per replica: the σ noise of the pilot over {float(run['avg_ps']):g} ps, at ± "
                  f"{e:g} strain" if th is not None else "")
        return [fz.verdict("each elastic constant C_ij", "GPa", sig, basis, th,
                           fz.replica_scatter(self.id, "E_hill", atoms), replicas, atoms, cost_su, tb)]
