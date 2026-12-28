"""Thermal conductivity (ADR-0034 §1; user 2026-12-05): rNEMD by default, Green–Kubo as an option for liquids.

* **rNEMD, per run** (``rnemd_produce``): the swaps' cumulative energy E(t) (``rnemd_energy.dat``) and the slabs'
  temperatures (``rnemd_profile.dat``), the first ``steady_ps`` dropped. The flux is J = (dE/dt) / (2 A) (the energy
  leaves the swap slab both ways along z); the gradient is the mean of the two halves' fitted slopes, each fitted away
  from the swap slabs (``exclude_bins`` slabs next to each left out); κ = J / |dT/dz|. The run's SE comes from four
  time blocks. Checked: ΔT between the swap slabs within 5–20 K (Müller-Plathe's range: a larger ΔT is non-linear
  response, a smaller one is lost in the noise), and the two halves' slopes agreeing.
* **Green–Kubo, per run** (``transport_produce`` with ``heatflux_every``): the heat flux's autocorrelation (FFT, mean
  removed, the three components averaged; the k-space part of the flux from the ordinary per-atom stress, as this
  LAMMPS's pppm has no centroid form, labelled) and the running integral κ(t) = 1/(3 V k_B T²) ∫₀ᵗ ⟨J·J⟩ dt′ (J·V from
  LAMMPS, centroid stress); the value at ``gk_cut_ps``.
* **Group:** mean ± SE over the replicas (rNEMD), or the mean running integral read at the cut (Green–Kubo).
* **Labels:** classical (every mode at its full k_B T: a polymer's κ includes vibrations frozen at room temperature),
  one box length (the length dependence not extrapolated).
* **References:** ``system/references.json`` ``thermal_conductivity`` (``kappa_W_mK``, ``T_K``, ``source``); none
  shipped until the user checks them (ADR-0034 §4).
"""
from __future__ import annotations

import math
import re
from pathlib import Path
from typing import ClassVar

import numpy as np

from ..analysis.weld import read_profile
from ..protocol import references as refs
from ..protocol.properties import ThermalConductivity
from ..protocol.property_stages import HEATFLUX_FILE, RNEMD_ENERGY, RNEMD_PROFILE
from ..protocol.stages import Schema
from . import feasibility as fz
from .base import Need, PropertyModule, mean_se
from .transport import KB, Z_AGREES, transport_volume

UNIT = "W/(m·K)"
KCAL_MOL_J = 4184.0 / 6.02214076e23          # J per kcal/mol
DT_LOW, DT_HIGH = 5.0, 20.0                  # K: the swap slabs' temperature difference (ADR-0034 §1)
N_BLOCKS = 4
CLASSICAL = "classical MD: every vibrational mode at its full k_B T, so modes frozen at room temperature conduct heat too"


# --------------------------------------------------------------------------- rNEMD
def rnemd_box(folder: Path) -> tuple[float, float, float] | None:
    log = Path(folder) / "log.lammps"
    if not log.exists():
        return None
    m = re.findall(r"MOLFORGE_RNEMD_BOX ([\d.eE+-]+) ([\d.eE+-]+) ([\d.eE+-]+)",
                   log.read_text(encoding="utf-8", errors="replace"))
    return tuple(float(x) for x in m[-1]) if m else None


def read_energy(path: Path) -> tuple[np.ndarray, np.ndarray]:
    d = np.loadtxt(path, comments="#", ndmin=2)
    return d[:, 0], d[:, 1]


def half_fits(z: np.ndarray, T: np.ndarray, exclude: int) -> dict:
    """The two halves' linear fits, the swap slabs (0 and n/2) and ``exclude`` slabs beside each left out:
    slope (K/Å), its SE, R² per half."""
    n = len(z)
    h = n // 2
    out = {}
    for name, lo, hi in (("lower", 1 + exclude, h - 1 - exclude), ("upper", h + 1 + exclude, n - 1 - exclude)):
        idx = np.arange(lo, hi + 1)
        if len(idx) < 3:
            raise ValueError(f"too few slabs to fit ({n} slabs, {exclude} excluded beside each swap slab)")
        x, y = z[idx], T[idx]
        A = np.vstack([x, np.ones_like(x)]).T
        coef, res, *_ = np.linalg.lstsq(A, y, rcond=None)
        fit = A @ coef
        ss_res = float(np.sum((y - fit) ** 2))
        ss_tot = float(np.sum((y - y.mean()) ** 2)) or 1e-30
        se = math.sqrt(ss_res / max(1, len(x) - 2) / float(np.sum((x - x.mean()) ** 2)))
        out[name] = {"slope": float(coef[0]), "intercept": float(coef[1]), "se": se, "r2": 1.0 - ss_res / ss_tot,
                     "slabs": [int(lo), int(hi)]}
    return out


def kappa_of(rate_kcal_mol_fs: float, area_A2: float, slope_K_A: float) -> float:
    """κ in W/(m·K) from the swapped energy's rate (kcal/mol per fs), the cross-section (Å²) and |dT/dz| (K/Å)."""
    J = abs(rate_kcal_mol_fs) * KCAL_MOL_J / 1e-15 / (2.0 * area_A2 * 1e-20)       # W/m²
    return J / (abs(slope_K_A) * 1e10)


def rnemd_job(folder: Path, run: dict, analysis: dict) -> dict:
    folder = Path(folder)
    box = rnemd_box(folder)
    if box is None:
        raise ValueError(f"{folder}: the log has no MOLFORGE_RNEMD_BOX")
    lx, ly, lz = box
    area = lx * ly
    dt_fs = float(run.get("timestep", 1.0) or 1.0)
    steady = float(run.get("steady_ps", 1000.0)) * 1000.0 / dt_fs
    s_e, e = read_energy(folder / RNEMD_ENERGY)
    frames = [(s, c, d) for s, c, d in read_profile(folder / RNEMD_PROFILE) if s > steady]
    keep = s_e > steady
    if len(frames) < N_BLOCKS or keep.sum() < 2:
        raise ValueError(f"{folder}: fewer than {N_BLOCKS} profile blocks after the {steady * dt_fs / 1000:g} ps to "
                         "steady state")
    z = frames[0][1] * lz
    Tm = np.mean([d for _s, _c, d in frames], axis=0)
    ex = int(analysis["exclude_bins"])
    fits = half_fits(z, Tm, ex)
    slope = 0.5 * (abs(fits["lower"]["slope"]) + abs(fits["upper"]["slope"]))
    t_e = s_e[keep] * dt_fs
    rate = float(np.polyfit(t_e, e[keep], 1)[0])                          # kcal/mol per fs
    kappa = kappa_of(rate, area, slope)
    n = len(Tm)
    dT = float(abs(Tm[n // 2] - Tm[0]))
    # four time blocks: each its own profile and energy rate
    blocks = []
    nb = len(frames) // N_BLOCKS
    for b in range(N_BLOCKS):
        fr = frames[b * nb:(b + 1) * nb]
        s0, s1 = fr[0][0] - (fr[1][0] - fr[0][0] if len(fr) > 1 else 0), fr[-1][0]
        sel = (s_e >= s0) & (s_e <= s1)
        if sel.sum() < 2:
            continue
        try:
            fb = half_fits(z, np.mean([d for _s, _c, d in fr], axis=0), ex)
        except ValueError:
            continue
        sb = 0.5 * (abs(fb["lower"]["slope"]) + abs(fb["upper"]["slope"]))
        rb = float(np.polyfit(s_e[sel] * dt_fs, e[sel], 1)[0])
        blocks.append(kappa_of(rb, area, sb))
    se = float(np.std(blocks, ddof=1) / math.sqrt(len(blocks))) if len(blocks) > 1 else None
    lo, up = fits["lower"], fits["upper"]
    asym = abs(abs(lo["slope"]) - abs(up["slope"])) / slope if slope else float("inf")
    problems = []
    if not DT_LOW <= dT <= DT_HIGH:
        problems.append(f"ΔT between the swap slabs {dT:.1f} K, outside {DT_LOW:g}–{DT_HIGH:g} K: "
                        + ("raise the swap rate (a smaller swap_every)" if dT < DT_LOW else
                           "lower the swap rate (a larger swap_every): the response may not be linear"))
    if asym > float(analysis["asym_tol"]):
        problems.append(f"the two halves' gradients differ by {100 * asym:.0f} % (not yet steady, or too noisy)")
    return {"kind": "thermal_conductivity", "route": "rnemd", "T": float(run["T"]),
            "liquid": str(run.get("liquid") or ""), "kappa": kappa, "kappa_se": se, "blocks": blocks,
            "flux_rate_kcal_mol_ps": rate * 1000.0, "area_A2": area, "Lz_A": lz, "gradient_K_A": slope,
            "fits": fits, "dT_K": dT, "asymmetry": asym, "profile": {"z": z.tolist(), "T": Tm.tolist()},
            "profile_blocks": len(frames), "window_ps": fz.production_window_ps(run), "problems": problems}


# --------------------------------------------------------------------------- Green–Kubo
def read_flux(path: Path, timestep_fs: float = 1.0) -> tuple[float, np.ndarray]:
    d = np.loadtxt(path, comments="#", ndmin=2)
    if len(d) < 3:
        raise ValueError(f"{path}: too few samples")
    return float(d[1, 0] - d[0, 0]) * timestep_fs, d[:, 1:4]


def gk_running(folder: Path, T: float, t_max_ps: float, stride_ps: float = 0.02, timestep_fs: float = 1.0) -> dict:
    """κ(t) in W/(m·K): 1/(3 V k_B T²) ∫ ⟨(JV)(0)·(JV)(t)⟩ dt, JV in (kcal/mol)·Å/fs."""
    dt_fs, J = read_flux(Path(folder) / HEATFLUX_FILE, timestep_fs)
    V = transport_volume(folder)
    if V is None:
        raise ValueError(f"{folder}: the log has no MOLFORGE_TRANSPORT_VOLUME")
    n = len(J)
    J = J - J.mean(axis=0)
    X = np.fft.rfft(J, n=2 * n, axis=0)
    ac = np.fft.irfft(X * X.conj(), axis=0)[:n] / (n - np.arange(n))[:, None]
    C = ac.mean(axis=1)                                         # ((kcal/mol)·Å/fs)², per component
    kmax = min(n - 1, int(round(t_max_ps * 1000.0 / dt_fs)))
    integ = np.concatenate([[0.0], np.cumsum(0.5 * (C[1:kmax + 1] + C[:kmax]))]) * dt_fs
    # ⟨J·J⟩/3 = C; (kcal/mol)² Å² fs⁻² · fs / (J/K · K² · Å³) → W/(m·K)
    fac = KCAL_MOL_J ** 2 / 1e-15 / 1e-10 / (KB * T * T * V)
    step = max(1, int(round(stride_ps * 1000.0 / dt_fs)))
    k = np.arange(0, kmax + 1, step)
    return {"t": (k * dt_fs / 1000.0).tolist(), "kappa_t": (integ[k] * fac).tolist(), "volume_A3": V, "dt_fs": dt_fs,
            "samples": int(n), "prod_ps": n * dt_fs / 1000.0}


def gk_job(folder: Path, run: dict, analysis: dict) -> dict:
    T = float(run["T"])
    ri = gk_running(folder, T, float(analysis["t_max_ps"]), timestep_fs=float(run.get("timestep", 1.0) or 1.0))
    t, k = np.array(ri["t"]), np.array(ri["kappa_t"])
    cut = float(analysis["gk_cut_ps"])
    return {"kind": "thermal_conductivity", "route": "green_kubo", "T": T, "liquid": str(run.get("liquid") or ""),
            **ri, "gk_cut_ps": cut, "kappa": float(np.interp(cut, t, k)), "kappa_se": None,
            "problems": [] if t[-1] >= cut else [f"the running integral ends at {t[-1]:g} ps, before the cut {cut:g} ps"]}


# --------------------------------------------------------------------------- the module
class ThermalConductivityModule(PropertyModule):
    id = "thermal_conductivity"
    name = "Thermal conductivity (rNEMD; Green–Kubo for liquids)"
    property = "thermal_conductivity"
    version = "1"
    protocol = ThermalConductivity
    cites = ("lammps",)
    analysis_schema: ClassVar[Schema] = {
        "exclude_bins": (1, "", "rNEMD: slabs beside each swap slab left out of the gradient fits"),
        "asym_tol": (0.2, "", "rNEMD: the two halves' gradients may differ by this fraction"),
        "t_max_ps": (50.0, "ps", "Green–Kubo: the running integral is kept up to this time"),
        "gk_cut_ps": (10.0, "ps", "Green–Kubo: κ is read from the running integral here"),
    }

    def route(self, run: dict) -> str:
        return str(run.get("route") or "rnemd").strip().lower()

    def default_job(self) -> str:
        return "rnemd"

    def needs(self, run, job):
        if self.route(run) == "green_kubo":
            return [Need(HEATFLUX_FILE, "the heat flux J·V with the centroid stress, NVE",
                         f"{run.get('heatflux_every', 2)} steps", "heatflux_every"),
                    Need("log.lammps", "the production's volume (MOLFORGE_TRANSPORT_VOLUME)")]
        return [Need(RNEMD_PROFILE, "the slabs' temperatures, block-averaged", f"{run.get('profile_ps', 100.0)} ps",
                     "profile_ps"),
                Need(RNEMD_ENERGY, "the kinetic energy the swaps moved, cumulative", f"{run.get('profile_ps', 100.0)} ps"),
                Need("log.lammps", "the long box's lengths (MOLFORGE_RNEMD_BOX)")]

    def analyse_run(self, folder, run, job, analysis):
        return gk_job(folder, run, analysis) if self.route(run) == "green_kubo" else rnemd_job(folder, run, analysis)

    def summarise(self, project, results, analysis):
        T = results[0]["T"]
        route = results[0]["route"]
        vals = [r["kappa"] for r in results]
        ses = [r.get("kappa_se") for r in results]
        out = {"property": "thermal_conductivity", "route": route, "T": T, "n": len(results),
               "liquid": str(results[0].get("liquid") or ""), "problems": {k + 1: r["problems"]
                                                                            for k, r in enumerate(results) if r["problems"]}}
        if len(vals) > 1:
            out["kappa"] = list(mean_se(vals))
        else:
            out["kappa"] = [vals[0], ses[0] if ses[0] is not None else float("nan")]
        if route == "rnemd":
            out["dT_K"] = [r["dT_K"] for r in results]
            out["Lz_A"] = float(np.mean([r["Lz_A"] for r in results]))
            out["asymmetry"] = [r["asymmetry"] for r in results]
        else:
            n_t = min(len(r["t"]) for r in results)
            K = np.array([r["kappa_t"][:n_t] for r in results])
            out["mean_curve"] = {"t": results[0]["t"][:n_t], "kappa": K.mean(axis=0).tolist(),
                                 "sd": (K.std(axis=0, ddof=1) if len(K) > 1 else np.zeros(n_t)).tolist()}
            out["gk_cut_ps"] = results[0]["gk_cut_ps"]
        out["scatter"] = {"kappa": {"values": vals, "thermal_se": ses, "unit": UNIT,
                                    "window_ps": fz.mean_window(results)}}
        ref = refs.get(project, "thermal_conductivity") if project is not None else None
        if ref and abs(float(ref["T_K"]) - T) <= 1.0 and math.isfinite(out["kappa"][1]):
            u = float(ref.get("u") or 0.0)
            out["reference"] = {**ref, "z": (out["kappa"][0] - float(ref["kappa_W_mK"])) / math.hypot(out["kappa"][1], u)}
        return out

    def values(self, g):
        how = "rNEMD" if g["route"] == "rnemd" else f"Green–Kubo at {g.get('gk_cut_ps', 0):g} ps"
        return [{"name": f"κ ({how}, classical)", "value": g["kappa"][0], "se": g["kappa"][1], "unit": UNIT}]

    def checks(self, g):
        if g["route"] == "rnemd":
            text = (f"reverse non-equilibrium MD (Müller-Plathe swaps along z), box {g['Lz_A']:.1f} Å long, {g['T']:g} K; "
                    f"{g['n']} replica(s)")
        else:
            text = (f"Green–Kubo, heat flux with the centroid stress, NVE at the NPT mean volume, {g['T']:g} K; "
                    f"{g['n']} replica(s)")
        out = [{"name": "route", "outcome": "reported", "text": text},
               {"name": "classical", "outcome": "labelled", "text": CLASSICAL}]
        if g["route"] == "green_kubo":
            out.append({"name": "k-space heat flux", "outcome": "labelled",
                        "text": "the centroid stress for the pair and bonded terms; the long-range electrostatics' part "
                                "uses the ordinary per-atom stress (this LAMMPS's pppm has no centroid form)"})
        if g["n"] == 1:
            out.append({"name": "replicas", "outcome": "reported",
                        "text": "one replica: " + ("the SE is from four time blocks, a lower bound" if g["route"] == "rnemd"
                                                   else "no SE")})
        if g["route"] == "rnemd":
            dts = g["dT_K"]
            ok = all(DT_LOW <= d <= DT_HIGH for d in dts)
            out.append({"name": "ΔT", "outcome": "passed" if ok else "warning",
                        "text": f"between the swap slabs: {', '.join(f'{d:.1f}' for d in dts)} K "
                                f"(within {DT_LOW:g}–{DT_HIGH:g} K wanted)"})
            tol = g["analysis_settings"]["asym_tol"]
            bad = [k + 1 for k, a in enumerate(g["asymmetry"]) if a > tol]
            out.append({"name": "symmetry", "outcome": "warning" if bad else "passed",
                        "text": f"the two halves' gradients differ by {', '.join(f'{100 * a:.0f}' for a in g['asymmetry'])} %"
                                + (f"; replica(s) {bad} beyond {100 * tol:.0f} %" if bad else "")})
            out.append({"name": "box length", "outcome": "reported",
                        "text": "one box length: κ's dependence on L_z is not extrapolated (small for amorphous "
                                "systems; a crystal needs it)"})
        ref = g.get("reference")
        if ref:
            out.append({"name": "reference", "outcome": "agrees" if abs(ref["z"]) <= Z_AGREES else "differs",
                        "text": f"κ against {ref['kappa_W_mK']:g} {UNIT} at {ref['T_K']:g} K ({ref['source']}): "
                                f"z = {ref['z']:+.1f}"})
        return out

    def labels(self, results, group):
        return {**super().labels(results, group), "T_K": group["T"],
                "route": "rNEMD" if group["route"] == "rnemd" else "Green–Kubo (centroid stress)",
                "classical": "yes"}

    def series(self, r):
        if r["route"] == "green_kubo":
            return {"x": "t (ps)", "y": f"running κ ({UNIT})",
                    "curves": [{"name": "running Green–Kubo integral", "x": r["t"], "y": r["kappa_t"], "style": "line"}]}
        z = r["profile"]["z"]
        curves = [{"name": "slab temperatures", "x": z, "y": r["profile"]["T"], "style": "points"}]
        for name, f in r["fits"].items():
            lo, hi = f["slabs"]
            xs = [z[lo], z[hi]]
            curves.append({"name": f"{name} half fit", "x": xs, "y": [f["slope"] * x + f["intercept"] for x in xs],
                           "style": "fit"})
        return {"x": "z (Å)", "y": "T (K)", "curves": curves}

    def feasibility(self, project, run, replicas, atoms, noise, structure=None, cost_su=None):
        sc = fz.replica_scatter(self.id, "kappa", atoms)
        th, basis = fz.thermal_part(None, sc, atoms, fz.production_window_ps(run))
        return [fz.verdict("κ", UNIT, None, "", th, sc, replicas, atoms, cost_su,
                           basis if th is not None else
                           "thermal part not modelled before the run: the time blocks of each run give it")]

    def scatter_quantities(self, group):
        sc = group.get("scatter") or {}
        return {"kappa": sc["kappa"]} if "kappa" in sc else {}
