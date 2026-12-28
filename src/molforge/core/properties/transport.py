"""Transport in liquids (ADR-0033; user 2026-12-03): self-diffusion and shear viscosity.

* **Jobs** (``protocol.properties.SelfDiffusion`` / ``Viscosity``): liquid validation's settling, then the volume
  averaged under NPT, the box scaled to it, and an NVT production (``transport_produce``) that writes the molecules'
  centres of mass (``com.dat``) or the five shear components of the pressure tensor (``shear.dat``).
* **Self-diffusion, per run:** the mean-square displacement of each species' centres of mass over every time origin
  (FFT), D = slope / 6 over the diffusive range (where the log–log slope stays within ``slope_tol`` of 1, up to
  ``upper_fraction`` of the run; reported), the run's SE from four time blocks.
* **Self-diffusion, group:** mean ± SE over the replicas, and D∞ = D + ξ k_B T / (6π η L) (Yeh and Hummer, J. Phys.
  Chem. B 2004, 108, 15873; ξ = 2.837297, cubic box) beside it when a viscosity is known: one given in the analysis
  settings with its source, the project's newest viscosity group at the same temperature, a checked reference, or
  the project's ``references.json`` ``viscosity``. Without one, D is reported uncorrected and labelled so.
* **Viscosity, per run:** the shear components' autocorrelation (FFT, mean removed, averaged over the five), and the
  running Green–Kubo integral η(t) = V / (k_B T) ∫₀ᵗ C dt′ up to ``t_max_ps``; the plain Green–Kubo value at
  ``gk_cut_ps`` beside it.
* **Viscosity, group:** the time-decomposition method (Zhang, Otani and Maginn, J. Chem. Theory Comput. 2015, 11,
  3537): the replicas' mean η(t) and SD σ(t); σ fitted as A·t^b; the cut where σ reaches ``cut_fraction`` of the mean;
  a double exponential fitted to the mean up to the cut with weights 1/t^b; η its long-time limit. Its SE comes from
  resampling the replicas (bootstrap).
* **References:** collected values (``core.transport_refs``) are used only once the user has checked them; else the
  project's ``references.json`` keys ``self_diffusion`` and ``viscosity``.
"""
from __future__ import annotations

import math
import re
from pathlib import Path
from typing import ClassVar

import numpy as np

from ..protocol.properties import IonicConductivity, SelfDiffusion, Viscosity
from ..protocol.property_stages import COM_FILE, SHEAR_FILE
from ..protocol.stages import Schema
from . import feasibility as fz
from .base import Need, PropertyModule, mean_se

KB = 1.380649e-23                 # J/K, exact (2019 SI)
ATM = 101325.0                    # Pa
YH_XI = 2.837297                  # Yeh–Hummer constant, cubic box
Z_AGREES = 2.0                    # the three-outcome rule's 2 SE (user rule, 2026-11-24)
D_UNIT = "1e-9 m²/s"
ETA_UNIT = "mPa·s"
N_BLOCKS = 4
BOOTSTRAP = 200


# --------------------------------------------------------------------------- shared readers
def transport_volume(folder: Path) -> float | None:
    """The volume (Å³) the production ran at, from the log's ``MOLFORGE_TRANSPORT_VOLUME``."""
    log = Path(folder) / "log.lammps"
    if not log.exists():
        return None
    m = re.findall(r"MOLFORGE_TRANSPORT_VOLUME ([\d.eE+-]+)", log.read_text(encoding="utf-8", errors="replace"))
    return float(m[-1]) if m else None


def read_com(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """``com.dat`` (fix ave/time, mode vector): the steps and the centres, shape (frames, molecules, 3), in Å."""
    lines = [ln for ln in Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
             if ln.strip() and not ln.startswith("#")]
    if not lines:
        raise ValueError(f"{path}: no frames")
    n = int(lines[0].split()[1])
    blk = n + 1
    nf = len(lines) // blk
    if nf == 0:
        raise ValueError(f"{path}: no complete frame")
    steps = np.array([int(lines[k * blk].split()[0]) for k in range(nf)])
    body = " ".join(" ".join(lines[k * blk + 1:(k + 1) * blk]) for k in range(nf))
    arr = np.array(body.split(), float).reshape(nf, n, 4)
    return steps, arr[:, :, 1:]


def species_of(folder: Path) -> dict[str, np.ndarray]:
    """Each species' molecule IDs (from 1), named by formula, from the data file the run's input reads."""
    from ..io.lammps_data import read_data
    from ..model.elements import SYMBOL
    folder = Path(folder)
    m = re.search(r"^\s*read_data\s+(\S+)", (folder / "in.protocol").read_text(encoding="utf-8", errors="replace"),
                  re.M)
    if not m or not (folder / m.group(1)).exists():
        raise FileNotFoundError(f"{folder}: the data file the input reads is missing")
    s = read_data(folder / m.group(1))
    mol, el = np.asarray(s.atoms["mol"], int), np.asarray(s.atoms["element"], int)
    out: dict[str, list[int]] = {}
    for mid in np.unique(mol):
        zs = el[mol == mid]
        counts = {SYMBOL[int(z)]: int(np.sum(zs == z)) for z in np.unique(zs)}
        first = [k for k in ("C", "H") if k in counts] if "C" in counts else []
        order = first + sorted(k for k in counts if k not in first)          # Hill order
        name = "".join(f"{k}{counts[k] if counts[k] > 1 else ''}" for k in order)
        out.setdefault(name, []).append(int(mid))
    return {k: np.array(v) for k, v in out.items()}


# --------------------------------------------------------------------------- self-diffusion
def msd_fft(r: np.ndarray) -> np.ndarray:
    """MSD(lag) averaged over every time origin and over the molecules, for positions (frames, molecules, 3)."""
    F, N = r.shape[0], r.shape[1]
    d = np.sum(r ** 2, axis=2)
    d = np.vstack([d, np.zeros((1, N))])
    q = 2.0 * d.sum(axis=0)
    s1 = np.empty((F, N))
    for m in range(F):
        q = q - d[m - 1] - d[F - m]
        s1[m] = q / (F - m)
    X = np.fft.rfft(r, n=2 * F, axis=0)
    ac = np.fft.irfft(X * X.conj(), axis=0)[:F].sum(axis=2)
    s2 = ac / (F - np.arange(F))[:, None]
    return (s1 - 2.0 * s2).mean(axis=1)


def diffusive_range(t: np.ndarray, msd: np.ndarray, tol: float, upper_fraction: float) -> tuple[int, int, bool]:
    """(first, last) frame of the fit and whether a diffusive range was found: from the first lag after which the
    log–log slope over each doubling, ln(MSD(2τ)/MSD(τ))/ln 2, stays within ``tol`` of 1, up to ``upper_fraction``
    of the run."""
    hi = max(2, int(upper_fraction * (len(t) - 1)))
    kmax = hi // 2
    ok = np.zeros(kmax + 1, bool)
    for k in range(1, kmax + 1):
        if msd[k] > 0 and msd[2 * k] > 0:
            ok[k] = abs(math.log(msd[2 * k] / msd[k]) / math.log(2.0) - 1.0) <= tol
    for k in range(1, kmax + 1):
        if ok[k:].all():
            return k, hi, True
    return max(1, hi // 5), hi, False


def slope_D(t: np.ndarray, msd: np.ndarray, lo: int, hi: int) -> float:
    """D in 1e-9 m²/s from the MSD's slope (Å²/ps) over frames lo..hi: D = slope / 6; 1 Å²/ps = 10 × 1e-9 m²/s."""
    return float(np.polyfit(t[lo:hi + 1], msd[lo:hi + 1], 1)[0]) / 6.0 * 10.0


def molecule_masses(folder: Path) -> np.ndarray:
    """Each molecule's mass (amu), by molecule ID − 1, from the data file the run's input reads."""
    from ..io.lammps_data import read_data
    folder = Path(folder)
    m = re.search(r"^\s*read_data\s+(\S+)", (folder / "in.protocol").read_text(encoding="utf-8", errors="replace"),
                  re.M)
    s = read_data(folder / m.group(1))
    mol = np.asarray(s.atoms["mol"], int)
    out = np.zeros(int(mol.max()))
    np.add.at(out, mol - 1, s.masses())
    return out


def without_drift(r: np.ndarray, masses: np.ndarray) -> tuple[np.ndarray, float]:
    """Molecule centres relative to the whole box's centre of mass (frames × molecules × 3), and how far that centre
    moved (Å, largest from the first frame). A thermostat that does not conserve momentum (the rigid bodies' own, for
    one) lets the whole box drift; the drift adds the same apparent D to every species (LP57 2026-12-24: 146 Å in
    10 ns, every D near 2.9 × 1e-9 m²/s)."""
    com = (r * masses[None, :, None]).sum(axis=1) / masses.sum()
    return r - com[:, None, :], float(np.linalg.norm(com - com[0], axis=1).max())


def diffusion_job(folder: Path, run: dict, analysis: dict) -> dict:
    steps, r = read_com(Path(folder) / COM_FILE)
    t = (steps - steps[0]) * 1.0e-3                                     # ps at 1 fs
    species = species_of(folder)
    V = transport_volume(folder)
    masses = molecule_masses(folder)
    drift = None
    if masses.size == r.shape[1]:
        r, drift = without_drift(r, masses)
    out = {"kind": "self_diffusion", "T": float(run["T"]), "liquid": str(run.get("liquid") or ""), "volume_A3": V, "L_A": V ** (1.0 / 3.0) if V else None,
           "prod_ps": float(t[-1]), "frames": int(len(t)), "species": {}, "msd": {}, "problems": [],
           "com_drift_A": drift}
    if drift is None:
        out["problems"].append(f"the box's drift was not removed: {r.shape[1]} centres but {masses.size} molecules "
                               "in the data file")
    for name, ids in species.items():
        rr = r[:, ids - 1, :]
        msd = msd_fft(rr)
        lo, hi, ok = diffusive_range(t, msd, float(analysis["slope_tol"]), float(analysis["upper_fraction"]))
        D = slope_D(t, msd, lo, hi)
        blocks = []
        nb = len(t) // N_BLOCKS
        hi_b = min(hi, int(float(analysis["upper_fraction"]) * (nb - 1)))
        if nb > 4 and hi_b >= 2 * lo:
            for b in range(N_BLOCKS):
                mb = msd_fft(rr[b * nb:(b + 1) * nb])
                blocks.append(slope_D(t[:nb], mb, lo, hi_b))
        se = float(np.std(blocks, ddof=1) / math.sqrt(len(blocks))) if len(blocks) > 1 else None
        out["species"][name] = {"molecules": int(len(ids)), "D": D, "D_se": se, "fit_ps": [float(t[lo]), float(t[hi])],
                                "diffusive": ok, "blocks": blocks}
        k = np.unique(np.geomspace(1, len(t) - 1, 80).astype(int))
        out["msd"][name] = {"t": t[k].tolist(), "msd": msd[k].tolist()}
        if not ok:
            out["problems"].append(f"{name}: no range where the MSD grows linearly within {analysis['slope_tol']:g} "
                                   f"of slope 1 in log–log; fitted over {t[lo]:g}–{t[hi]:g} ps (a longer production, "
                                   "or a liquid too slow at this temperature)")
    return out


def yeh_hummer(T: float, eta_mPa_s: float, L_A: float) -> float:
    """The finite-size correction ξ k_B T / (6π η L), in 1e-9 m²/s."""
    return YH_XI * KB * T / (6.0 * math.pi * eta_mPa_s * 1e-3 * L_A * 1e-10) * 1e9


def known_viscosity(project, T: float, liquid: str, analysis: dict) -> dict | None:
    """The η for the box-size correction, with its source: the analysis settings', the project's newest viscosity
    group at T (within 1 K), a checked reference, or the project's ``references.json`` ``viscosity``."""
    if float(analysis.get("eta_mPa_s") or 0.0) > 0:
        src = str(analysis.get("eta_source") or "").strip()
        if not src:
            raise ValueError("a viscosity given for the box-size correction needs its source (eta_source)")
        return {"eta": float(analysis["eta_mPa_s"]), "se": 0.0, "source": f"given: {src}"}
    if project is not None:
        for g in project.groups():
            s = g.get("summary") or {}
            if s.get("module") == "viscosity" and s.get("eta_mPa_s") and abs(float(s.get("T", -1e9)) - T) <= 1.0:
                return {"eta": float(s["eta_mPa_s"][0]), "se": float(s["eta_mPa_s"][1] or 0.0),
                        "source": f"this project's viscosity group {g['id']} ({s.get('n')} replicas)"}
    from .. import transport_refs
    ref = transport_refs.reference(liquid, "eta", project)
    if ref and abs(float(ref["T"]) - T) <= 1.0:
        return {"eta": float(ref["value"]), "se": float(ref.get("u") or 0.0), "source": f"measured: {ref['source']}"}
    return None


def diffusion_group(project, results: list[dict], analysis: dict, liquid: str = "") -> dict:
    T = results[0]["T"]
    names = list(results[0]["species"])
    out = {"property": "self_diffusion", "T": T, "n": len(results), "species": {}, "liquid": liquid,
           "fit_ps": {n: [r["species"][n]["fit_ps"] for r in results] for n in names},
           "not_diffusive": {n: [k + 1 for k, r in enumerate(results) if not r["species"][n]["diffusive"]]
                             for n in names}}
    Ls = [r["L_A"] for r in results if r.get("L_A")]
    L = float(np.mean(Ls)) if Ls else None
    eta = known_viscosity(project, T, liquid, analysis)
    out["eta_used"], out["L_A"] = eta, L
    scatter = {}
    for n in names:
        vals = [r["species"][n]["D"] for r in results]
        ses = [r["species"][n]["D_se"] for r in results]
        if len(vals) > 1:
            D = list(mean_se(vals))
        else:
            D = [vals[0], ses[0] if ses[0] is not None else float("nan")]
        row = {"D": D, "molecules": results[0]["species"][n]["molecules"]}
        if eta and L:
            dd = yeh_hummer(T, eta["eta"], L)
            dd_se = dd * eta["se"] / eta["eta"] if eta["eta"] else 0.0
            row["D_inf"] = [D[0] + dd, float(math.hypot(D[1], dd_se)) if math.isfinite(D[1]) else float("nan")]
            row["correction"] = dd
        out["species"][n] = row
        scatter[f"D {n}"] = {"values": vals, "thermal_se": ses, "unit": D_UNIT}
    out["scatter"] = scatter
    from .. import transport_refs
    ref = transport_refs.reference(liquid, "D", project)
    if ref and len(names) == 1 and abs(float(ref["T"]) - T) <= 1.0:
        row = out["species"][names[0]]
        sim = row.get("D_inf", row["D"])
        if math.isfinite(sim[1]):
            z = (sim[0] - float(ref["value"])) / float(np.hypot(sim[1], float(ref.get("u") or 0.0)))
            out["reference"] = {**ref, "z": z, "compared": "D∞" if "D_inf" in row else "D (uncorrected)"}
    return out


class SelfDiffusionModule(PropertyModule):
    id = "self_diffusion"
    name = "Self-diffusion (liquids)"
    property = "self_diffusion"
    version = "1"
    protocol = SelfDiffusion
    cites = ("lammps",)
    analysis_schema: ClassVar[Schema] = {
        "slope_tol": (0.1, "", "the diffusive range: log–log slope of the MSD within this of 1"),
        "upper_fraction": (0.5, "", "the fit ends at this fraction of the production (fewer time origins beyond)"),
        "eta_mPa_s": (0.0, "mPa·s", "a viscosity for the box-size correction (0 = from the project or a reference)"),
        "eta_source": ("", "", "where that viscosity comes from (required with it)"),
    }

    def default_job(self) -> str:
        return "transport"

    def needs(self, run, job):
        return [Need(COM_FILE, "every molecule's centre of mass, unwrapped", f"{run.get('com_ps', 1.0)} ps", "com_ps"),
                Need("log.lammps", "the production's volume (MOLFORGE_TRANSPORT_VOLUME)")]

    def analyse_run(self, folder, run, job, analysis):
        return diffusion_job(folder, run, analysis)

    def summarise(self, project, results, analysis):
        return diffusion_group(project, results, analysis, str(results[0].get("liquid") or ""))

    def values(self, g):
        out = []
        for n, row in g["species"].items():
            out.append({"name": f"D {n} (in the simulated box)", "value": row["D"][0], "se": row["D"][1],
                        "unit": D_UNIT})
            if "D_inf" in row:
                out.append({"name": f"D∞ {n} (Yeh–Hummer)", "value": row["D_inf"][0], "se": row["D_inf"][1],
                            "unit": D_UNIT})
        return out

    def checks(self, g):
        out = [{"name": "route", "outcome": "reported",
                "text": f"MSD of the molecules' centres at {g['T']:g} K, NVT at the NPT mean volume; "
                        f"{g['n']} replica(s)"}]
        if g["n"] == 1:
            out.append({"name": "replicas", "outcome": "reported",
                        "text": "one replica: the SE is from four time blocks, a lower bound"})
        bad = {n: v for n, v in g["not_diffusive"].items() if v}
        if bad:
            out.append({"name": "diffusive range", "outcome": "warning",
                        "text": "; ".join(f"{n}: replica(s) {v} never reached slope 1" for n, v in bad.items())})
        e = g.get("eta_used")
        if e and g.get("L_A"):
            dd = next(iter(g["species"].values())).get("correction", 0.0)
            out.append({"name": "box size", "outcome": "corrected",
                        "text": f"Yeh–Hummer: + {dd:.3g} {D_UNIT} for L = {g['L_A']:.1f} Å with η = {e['eta']:.3g} "
                                f"{ETA_UNIT} ({e['source']})"})
        else:
            out.append({"name": "box size", "outcome": "not corrected",
                        "text": "no viscosity known (none given, no viscosity group at this temperature, no checked "
                                "reference): D is the simulated box's, smaller than the infinite system's"})
        ref = g.get("reference")
        if ref:
            out.append({"name": "reference", "outcome": "agrees" if abs(ref["z"]) <= Z_AGREES else "differs",
                        "text": f"{ref['compared']} against {ref['value']:g} {D_UNIT} at {ref['T']:g} K "
                                f"({ref['source']}): z = {ref['z']:+.1f}"})
        return out

    def labels(self, results, group):
        return {**super().labels(results, group), "T_K": group["T"], "ensemble": "NVT at the NPT mean volume",
                "box_correction": "Yeh–Hummer" if group.get("eta_used") else "none"}

    def series(self, r):
        curves = []
        for n, m in r["msd"].items():
            curves.append({"name": f"MSD {n}", "x": m["t"], "y": m["msd"], "style": "line"})
            lo, hi = r["species"][n]["fit_ps"]
            D = r["species"][n]["D"]
            curves.append({"name": f"D {D:.3g} × 1e-9 m²/s", "x": [lo, hi], "y": [
                float(np.interp(lo, m["t"], m["msd"])), float(np.interp(lo, m["t"], m["msd"])) + 6 * D / 10 * (hi - lo)],
                "style": "fit"})
        return {"x": "lag (ps)", "y": "MSD (Å²)", "curves": curves}

    def feasibility(self, project, run, replicas, atoms, noise, structure=None, cost_su=None):
        sc = fz.replica_scatter(self.id, "D", atoms)
        return [fz.verdict("D", D_UNIT, None, "", None, sc, replicas, atoms, cost_su,
                           "thermal part not modelled before the run: the time blocks of each run give it")]

    def scatter_quantities(self, group):
        sc = group.get("scatter") or {}
        first = next(iter(sc.values()), None)
        return {"D": first} if first else {}


# --------------------------------------------------------------------------- viscosity
def read_shear(path: Path, timestep_fs: float = 1.0) -> tuple[float, np.ndarray]:
    """``shear.dat``: the sampling interval (fs) and the five components (atm), shape (samples, 5)."""
    d = np.loadtxt(path, comments="#", ndmin=2)
    if len(d) < 3:
        raise ValueError(f"{path}: too few samples")
    return float(d[1, 0] - d[0, 0]) * timestep_fs, d[:, 1:6]


def running_integral(folder: Path, T: float, t_max_ps: float, stride_ps: float = 0.05) -> dict:
    """The running Green–Kubo integral η(t) (mPa·s) of one run, sampled every ``stride_ps`` up to ``t_max_ps``."""
    dt_fs, P = read_shear(Path(folder) / SHEAR_FILE)
    V = transport_volume(folder)
    if V is None:
        raise ValueError(f"{folder}: the log has no MOLFORGE_TRANSPORT_VOLUME")
    n = len(P)
    P = P - P.mean(axis=0)
    X = np.fft.rfft(P, n=2 * n, axis=0)
    ac = np.fft.irfft(X * X.conj(), axis=0)[:n] / (n - np.arange(n))[:, None]
    C = ac.mean(axis=1)                                                  # atm², the five components averaged
    kmax = min(n - 1, int(round(t_max_ps * 1000.0 / dt_fs)))
    integ = np.concatenate([[0.0], np.cumsum(0.5 * (C[1:kmax + 1] + C[:kmax]))]) * dt_fs
    fac = V * 1e-30 / (KB * T) * ATM ** 2 * 1e-15 * 1e3                  # → mPa·s
    step = max(1, int(round(stride_ps * 1000.0 / dt_fs)))
    k = np.arange(0, kmax + 1, step)
    return {"t": (k * dt_fs / 1000.0).tolist(), "eta": (integ[k] * fac).tolist(), "volume_A3": V, "dt_fs": dt_fs,
            "samples": int(n), "prod_ps": n * dt_fs / 1000.0}


def viscosity_job(folder: Path, run: dict, analysis: dict) -> dict:
    T = float(run["T"])
    ri = running_integral(folder, T, float(analysis["t_max_ps"]))
    t, e = np.array(ri["t"]), np.array(ri["eta"])
    cut = float(analysis["gk_cut_ps"])
    return {"kind": "viscosity", "T": T, "liquid": str(run.get("liquid") or ""), **ri, "gk_cut_ps": cut, "eta_gk": float(np.interp(cut, t, e)),
            "problems": [] if t[-1] >= cut else [f"the running integral ends at {t[-1]:g} ps, before the Green–Kubo "
                                                 f"cut {cut:g} ps"]}


def _double_exp(t, A, alpha, tau1, tau2):
    return A * alpha * tau1 * (1 - np.exp(-t / tau1)) + A * (1 - alpha) * tau2 * (1 - np.exp(-t / tau2))


def tdm_fit(t: np.ndarray, E: np.ndarray, cut_fraction: float, t_fit_lo: float = 1.0) -> dict:
    """The time-decomposition fit of replicas' running integrals ``E`` (replicas × times)."""
    from scipy.optimize import curve_fit
    mean, sd = E.mean(axis=0), E.std(axis=0, ddof=1)
    sel = (t >= t_fit_lo) & (sd > 0)
    b = float(np.polyfit(np.log(t[sel]), np.log(sd[sel]), 1)[0]) if sel.sum() >= 3 else 0.5
    over = np.nonzero((t >= t_fit_lo) & (sd >= cut_fraction * np.abs(mean)))[0]
    i_cut = int(over[0]) if len(over) else len(t) - 1
    m = (t > 0) & (np.arange(len(t)) <= i_cut)
    tc, yc = t[m], mean[m]
    y_end = max(float(yc[-1]), 1e-12)
    p0 = (y_end / (0.5 * 0.05 + 0.5 * 2.0), 0.5, 0.05, 2.0)
    popt, _ = curve_fit(_double_exp, tc, yc, p0=p0, sigma=np.maximum(tc, 1e-6) ** b, maxfev=20000,
                        bounds=([0.0, 0.0, 1e-4, 1e-4], [np.inf, 1.0, 1e4, 1e4]))
    A, alpha, tau1, tau2 = (float(x) for x in popt)
    return {"eta": A * alpha * tau1 + A * (1 - alpha) * tau2, "b": b, "t_cut_ps": float(t[i_cut]),
            "cut_reached": bool(len(over)), "params": {"A": A, "alpha": alpha, "tau1_ps": tau1, "tau2_ps": tau2}}


def viscosity_group(results: list[dict], analysis: dict, liquid: str = "", project=None) -> dict:
    T = results[0]["T"]
    n_t = min(len(r["t"]) for r in results)
    t = np.array(results[0]["t"][:n_t])
    E = np.array([r["eta"][:n_t] for r in results])
    gk = [r["eta_gk"] for r in results]
    out = {"property": "viscosity", "T": T, "n": len(results), "liquid": liquid, "gk_cut_ps": results[0]["gk_cut_ps"],
           "eta_gk_mPa_s": list(mean_se(gk)) if len(gk) > 1 else [gk[0], float("nan")],
           "mean_curve": {"t": t.tolist(), "eta": E.mean(axis=0).tolist(),
                          "sd": (E.std(axis=0, ddof=1) if len(E) > 1 else np.zeros(n_t)).tolist()}}
    if len(results) >= 2:
        cf = float(analysis["cut_fraction"])
        fit = tdm_fit(t, E, cf)
        rng = np.random.default_rng(0)
        boot = []
        for _ in range(BOOTSTRAP):
            idx = rng.integers(0, len(E), len(E))
            if len(set(idx.tolist())) < 2:
                continue
            try:
                boot.append(tdm_fit(t, E[idx], cf)["eta"])
            except (RuntimeError, ValueError):
                continue
        se = float(np.std(boot, ddof=1)) if len(boot) > 10 else float("nan")
        out.update(tdm=fit, eta_mPa_s=[fit["eta"], se], bootstrap=len(boot))
        i_cut = int(np.searchsorted(t, fit["t_cut_ps"]))
        vals = E[:, min(i_cut, n_t - 1)].tolist()
    else:
        out["eta_mPa_s"] = None
        vals = gk
    out["scatter"] = {"eta": {"values": vals, "thermal_se": [None] * len(vals), "unit": ETA_UNIT}}
    from .. import transport_refs
    ref = transport_refs.reference(liquid, "eta", project)
    if ref and out.get("eta_mPa_s") and abs(float(ref["T"]) - T) <= 1.0 and math.isfinite(out["eta_mPa_s"][1]):
        z = (out["eta_mPa_s"][0] - float(ref["value"])) / float(np.hypot(out["eta_mPa_s"][1], float(ref.get("u")
                                                                                                      or 0.0)))
        out["reference"] = {**ref, "z": z}
    return out


class ViscosityModule(PropertyModule):
    id = "viscosity"
    name = "Shear viscosity (liquids, time-decomposition method)"
    property = "viscosity"
    version = "1"
    protocol = Viscosity
    cites = ("lammps",)
    analysis_schema: ClassVar[Schema] = {
        "t_max_ps": (100.0, "ps", "the running integrals are kept up to this time"),
        "cut_fraction": (0.4, "", "the time-decomposition cut: where the replicas' SD reaches this fraction of the "
                                  "mean (Zhang et al. 2015)"),
        "gk_cut_ps": (20.0, "ps", "where the plain Green–Kubo value of each run is read (reported beside)"),
    }

    def default_job(self) -> str:
        return "transport"

    def needs(self, run, job):
        return [Need(SHEAR_FILE, "the five shear components of the pressure tensor, instantaneous",
                     f"{run.get('shear_every', 2)} steps", "shear_every"),
                Need("log.lammps", "the production's volume (MOLFORGE_TRANSPORT_VOLUME)")]

    def analyse_run(self, folder, run, job, analysis):
        return viscosity_job(folder, run, analysis)

    def summarise(self, project, results, analysis):
        liquid = str(results[0].get("liquid") or "")
        return viscosity_group(results, analysis, liquid, project)

    def values(self, g):
        out = []
        if g.get("eta_mPa_s"):
            out.append({"name": "η (time-decomposition)", "value": g["eta_mPa_s"][0], "se": g["eta_mPa_s"][1],
                        "unit": ETA_UNIT})
        out.append({"name": f"η (Green–Kubo at {g['gk_cut_ps']:g} ps, mean of the runs)",
                    "value": g["eta_gk_mPa_s"][0], "se": g["eta_gk_mPa_s"][1], "unit": ETA_UNIT})
        return out

    def checks(self, g):
        out = [{"name": "route", "outcome": "reported",
                "text": f"Green–Kubo running integrals of the five shear components, NVT at the NPT mean volume, "
                        f"{g['T']:g} K; {g['n']} replica(s)"}]
        if g["n"] < 2:
            out.append({"name": "replicas", "outcome": "warning",
                        "text": "one run: the time-decomposition method needs many replicas; only the Green–Kubo value "
                                "at its cut is reported, without an SE"})
        elif g["n"] < 10:
            out.append({"name": "replicas", "outcome": "warning",
                        "text": f"{g['n']} replicas: the method's SD and cut rest on few runs (30 by default)"})
        if g.get("tdm"):
            f = g["tdm"]
            out.append({"name": "cut", "outcome": "reported" if f["cut_reached"] else "warning",
                        "text": (f"σ(t) reached {100 * g['analysis_settings']['cut_fraction']:.0f} % of the mean at "
                                 f"{f['t_cut_ps']:g} ps" if f["cut_reached"] else
                                 f"σ(t) stayed below the cut fraction up to {f['t_cut_ps']:g} ps: the fit uses the "
                                 "whole kept integral; t_max_ps may be too short to see the noise grow")
                                + f"; σ ∝ t^{f['b']:.2f}; {g.get('bootstrap', 0)} bootstrap fits for the SE"})
        ref = g.get("reference")
        if ref:
            out.append({"name": "reference", "outcome": "agrees" if abs(ref["z"]) <= Z_AGREES else "differs",
                        "text": f"η against {ref['value']:g} {ETA_UNIT} at {ref['T']:g} K ({ref['source']}): "
                                f"z = {ref['z']:+.1f}"})
        return out

    def labels(self, results, group):
        return {**super().labels(results, group), "T_K": group["T"], "ensemble": "NVT at the NPT mean volume",
                "method": "time decomposition" if group.get("tdm") else "Green–Kubo, one run"}

    def series(self, r):
        return {"x": "t (ps)", "y": "running η (mPa·s)",
                "curves": [{"name": "running Green–Kubo integral", "x": r["t"], "y": r["eta"], "style": "line"}]}

    def feasibility(self, project, run, replicas, atoms, noise, structure=None, cost_su=None):
        sc = fz.replica_scatter(self.id, "eta", atoms)
        return [fz.verdict("η", ETA_UNIT, None, "", None, sc, replicas, atoms, cost_su,
                           "thermal part not modelled before the run: the replicas' scatter gives it")]


# --------------------------------------------------------------------------- ionic conductivity (ADR-0051 §4)
E_CHARGE = 1.602176634e-19        # C, exact (2019 SI)
SIGMA_UNIT = "mS/cm"


def molecule_charges(folder: Path) -> np.ndarray:
    """Each molecule's net charge (e, the simulation's own: scaled when charge scaling is on), by molecule ID − 1."""
    from ..io.lammps_data import read_data
    folder = Path(folder)
    m = re.search(r"^\s*read_data\s+(\S+)", (folder / "in.protocol").read_text(encoding="utf-8", errors="replace"),
                  re.M)
    s = read_data(folder / m.group(1))
    mol = np.asarray(s.atoms["mol"], int)
    q = np.asarray(s.atoms["charge"], float)
    out = np.zeros(int(mol.max()))
    np.add.at(out, mol - 1, q)
    return out


def sigma_from_slope(slope_e2A2_ps: float, V_A3: float, T: float) -> float:
    """σ in mS/cm from the slope of ⟨|ΔM_J|²⟩ (e²Å²/ps): σ = slope / (6 V k_B T)."""
    return slope_e2A2_ps * E_CHARGE ** 2 * 1.0e-8 / (6.0 * V_A3 * 1.0e-30 * KB * T) * 10.0


def conductivity_job(folder: Path, run: dict, analysis: dict) -> dict:
    """Einstein–Helfand: M_J(t) = Σ_m Q_m R_m(t) over the molecules' centres (whole molecules: Σ q_i r_i differs from
    it only by the molecules' own dipoles, which stay bounded), σ from the slope of its MSD over every time origin;
    the ions' D and the Nernst–Einstein σ_NE = Σ N_s q_s² D_s / (V k_B T) beside it."""
    out = diffusion_job(folder, run, analysis)
    out["kind"] = "ionic_conductivity"
    steps, r = read_com(Path(folder) / COM_FILE)
    t = (steps - steps[0]) * 1.0e-3
    Q = molecule_charges(folder)
    if Q.size != r.shape[1]:
        raise ValueError(f"{folder}: {r.shape[1]} centres of mass but {Q.size} molecules in the data file")
    V, T = out["volume_A3"], out["T"]
    if not V:
        raise ValueError(f"{folder}: the production's volume is missing from the log")
    ions = np.abs(Q) > 1e-6
    if not ions.any():
        raise ValueError(f"{folder}: no charged molecules: ionic conductivity needs ions")
    M = np.einsum("m,fmk->fk", Q[ions], r[:, ions, :])[:, None, :]
    msd = msd_fft(M)
    lo, hi, ok = diffusive_range(t, msd, float(analysis["slope_tol"]), float(analysis["upper_fraction"]))
    slope = float(np.polyfit(t[lo:hi + 1], msd[lo:hi + 1], 1)[0])
    sig = sigma_from_slope(slope, V, T)
    blocks = []
    nb = len(t) // N_BLOCKS
    hi_b = min(hi, int(float(analysis["upper_fraction"]) * (nb - 1)))
    if nb > 4 and hi_b >= 2 * lo:
        for b in range(N_BLOCKS):
            mb = msd_fft(M[b * nb:(b + 1) * nb])
            blocks.append(sigma_from_slope(float(np.polyfit(t[:nb][lo:hi_b + 1], mb[lo:hi_b + 1], 1)[0]), V, T))
    se = float(np.std(blocks, ddof=1) / math.sqrt(len(blocks))) if len(blocks) > 1 else None
    species = species_of(folder)
    ne, charges = 0.0, {}
    for name, ids in species.items():
        q = float(np.mean(Q[ids - 1]))
        charges[name] = q
        if abs(q) > 1e-6:
            D = out["species"][name]["D"] * 1.0e-9                          # m²/s
            ne += len(ids) * (q * E_CHARGE) ** 2 * D
    sig_ne = ne / (V * 1.0e-30 * KB * T) * 10.0                              # S/m → mS/cm
    k = np.unique(np.geomspace(1, len(t) - 1, 80).astype(int))
    out.update({"sigma": sig, "sigma_se": se, "sigma_blocks": blocks, "sigma_fit_ps": [float(t[lo]), float(t[hi])],
                "sigma_diffusive": ok, "sigma_ne": sig_ne, "ionicity": sig / sig_ne if sig_ne > 0 else None,
                "species_charges": charges, "msd_J": {"t": t[k].tolist(), "msd": msd[k].tolist()},
                "charge_scaling": _charge_scaling(folder)})
    if not ok:
        out["problems"].append(f"the collective charge displacement never grew linearly within {analysis['slope_tol']:g} "
                               f"of slope 1; σ fitted over {t[lo]:g}–{t[hi]:g} ps (a longer production)")
    return out


def _charge_scaling(folder: Path):
    """The charge-scaling factor the box was built with (ADR-0051 §3): the parameter include's
    ``MOLFORGE_CHARGE_SCALING`` line, written beside the run's inputs; None without scaling."""
    for p in sorted(Path(folder).glob("*.params")):
        m = re.search(r"MOLFORGE_CHARGE_SCALING ([\d.eE+-]+)", p.read_text(encoding="utf-8", errors="replace"))
        if m:
            return float(m.group(1))
    return None


def conductivity_group(results: list[dict], project=None) -> dict:
    sig = [r["sigma"] for r in results]
    ne = [r["sigma_ne"] for r in results]
    S = list(mean_se(sig)) if len(sig) > 1 else [sig[0], results[0]["sigma_se"] if results[0]["sigma_se"] is not None
                                                 else float("nan")]
    NE = list(mean_se(ne)) if len(ne) > 1 else [ne[0], float("nan")]
    first = results[0]                    # "charges" before 2026-12-24 (it clashed with the charge-method label)
    per = first.get("species_charges") or (first["charges"] if isinstance(first.get("charges"), dict) else {})
    ions = {n: q for n, q in per.items() if abs(q) > 1e-6}
    D = {}
    for n in ions:
        vals = [r["species"][n]["D"] for r in results]
        D[n] = list(mean_se(vals)) if len(vals) > 1 else [vals[0], results[0]["species"][n]["D_se"] or float("nan")]
    out_ref = None
    if project is not None:
        from .. import transport_refs
        ref = transport_refs.reference("", "sigma", project)
        if ref and abs(float(ref["T"]) - results[0]["T"]) <= 1.0 and math.isfinite(S[1]):
            u = float(ref.get("u") or 0.0)
            out_ref = {**ref, "z": (S[0] - float(ref["value"])) / float(np.hypot(S[1], u)) if (S[1] or u) else None,
                       "difference_pct": 100.0 * (S[0] - float(ref["value"])) / float(ref["value"])}
    return {"property": "ionic_conductivity", "T": results[0]["T"], "n": len(results), "sigma": S, "sigma_ne": NE,
            **({"reference": out_ref} if out_ref else {}),
            "ionicity": S[0] / NE[0] if NE[0] else None, "ions": ions, "D_ions": D,
            "charge_scaling": results[0].get("charge_scaling"),
            "not_diffusive": [k + 1 for k, r in enumerate(results) if not r["sigma_diffusive"]],
            "scatter": {"sigma": {"values": sig, "thermal_se": [r["sigma_se"] for r in results],
                                  "unit": SIGMA_UNIT}}}


class IonicConductivityModule(SelfDiffusionModule):
    id = "ionic_conductivity"
    name = "Ionic conductivity (electrolytes)"
    property = "ionic_conductivity"
    version = "1"
    protocol = IonicConductivity
    analysis_schema: ClassVar[Schema] = {
        "slope_tol": (0.1, "", "the diffusive range: log–log slope of each MSD within this of 1"),
        "upper_fraction": (0.5, "", "the fit ends at this fraction of the production (fewer time origins beyond)"),
    }

    def needs(self, run, job):
        return [Need(COM_FILE, "every molecule's centre of mass, unwrapped", f"{run.get('com_ps', 1.0)} ps", "com_ps"),
                Need("log.lammps", "the production's volume (MOLFORGE_TRANSPORT_VOLUME)")]

    def analyse_run(self, folder, run, job, analysis):
        return conductivity_job(folder, run, analysis)

    def summarise(self, project, results, analysis):
        return conductivity_group(results, project)

    def values(self, g):
        out = [{"name": "σ (Einstein–Helfand)", "value": g["sigma"][0], "se": g["sigma"][1], "unit": SIGMA_UNIT},
               {"name": "σ_NE (Nernst–Einstein, from the ions' D)", "value": g["sigma_ne"][0], "se": g["sigma_ne"][1],
                "unit": SIGMA_UNIT}]
        if g.get("ionicity") is not None:
            out.append({"name": "ionicity σ / σ_NE", "value": g["ionicity"], "se": None, "unit": ""})
        for n, d in g["D_ions"].items():
            out.append({"name": f"D {n} (in the simulated box)", "value": d[0], "se": d[1], "unit": D_UNIT})
        return out

    def checks(self, g):
        z = g.get("charge_scaling")
        out = [{"name": "route", "outcome": "reported",
                "text": f"Einstein–Helfand collective charge displacement at {g['T']:g} K, NVT at the NPT mean volume; "
                        f"{g['n']} replica(s); ions {', '.join(f'{n} ({q:+.3g} e)' for n, q in g['ions'].items())}"},
               {"name": "charges", "outcome": "scaled" if z else "full",
                "text": (f"ion charges scaled by {z} (opt-in, ADR-0051 §3): σ is the scaled model's" if z else
                         "ion charges unscaled")}]
        if g["n"] == 1:
            out.append({"name": "replicas", "outcome": "reported",
                        "text": "one replica: the SE is from four time blocks, a lower bound"})
        if g["not_diffusive"]:
            out.append({"name": "diffusive range", "outcome": "warning",
                        "text": f"replica(s) {g['not_diffusive']}: the collective term never reached slope 1"})
        ref = g.get("reference")
        if ref:
            zt = f", z {ref['z']:+.1f}" if ref.get("z") is not None else ""
            out.append({"name": "reference", "outcome": ("agrees" if ref.get("z") is not None and abs(ref["z"]) <= Z_AGREES
                                                         else "differs"),
                        "text": f"σ against {ref['value']:g} mS/cm at {ref['T']:g} K ({ref['source']}): "
                                f"{ref['difference_pct']:+.0f} %{zt}"
                                + (" (the model's charges are scaled)" if z else "")})
        return out

    def labels(self, results, group):
        return {**super(SelfDiffusionModule, self).labels(results, group), "T_K": group["T"],
                "ensemble": "NVT at the NPT mean volume", "charge_scaling": group.get("charge_scaling") or "none"}

    def series(self, r):
        m = r["msd_J"]
        lo, hi = r["sigma_fit_ps"]
        return {"x": "lag (ps)", "y": "⟨|ΔM_J|²⟩ (e²Å²)",
                "curves": [{"name": "collective charge displacement", "x": m["t"], "y": m["msd"], "style": "line"},
                           {"name": f"σ {r['sigma']:.3g} mS/cm", "x": [lo, hi],
                            "y": [float(np.interp(lo, m["t"], m["msd"])), float(np.interp(hi, m["t"], m["msd"]))],
                            "style": "fit"}]}

    def feasibility(self, project, run, replicas, atoms, noise, structure=None, cost_su=None):
        sc = fz.replica_scatter(self.id, "sigma", atoms)
        return [fz.verdict("σ", SIGMA_UNIT, None, "", None, sc, replicas, atoms, cost_su,
                           "the collective term is noisy: its SE comes from the replicas and each run's time blocks")]

    def scatter_quantities(self, group):
        return {"sigma": (group.get("scatter") or {}).get("sigma")}
