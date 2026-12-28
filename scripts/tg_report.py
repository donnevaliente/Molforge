"""Usage: python scripts/tg_report.py PROJECT [--group GROUP_ID]

Plan A read-back (user decision 2026-11-22): the glass transition of the three DGEBA + 4-aminophenyl disulfide
networks from the cooling scans of scripts/vitrimer_tg_bundle.py (results copied back to PROJECT/results).

Per network: tg_density.dat holds the density averaged every 10 ps; each 200 ps temperature step contributes the
mean specific volume (1/rho) of its last 100 ps (the first half is the response to the 10 K step). Tg from both fits of
core/analysis/tg.py (bilinear, hyperbola), their fit-range sensitivity, then mean +- SE over the three networks.
Also: the melt-reference hold (heat.lammps) drift, the volumetric expansion coefficients of glass and rubber, and the
actual SUs (LAMMPS total wall time x cores) into the allocation ledger.

Writes docs/phase3b_tg.json and docs/img/phase3b_tg.png.
"""
# molforge-home: yours. records the SUs a finished job used in your allocation ledger. Run it yourself; tests, examples and
# documentation scripts never do (core.home).
import argparse
import json
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from molforge.core.analysis import tg
from molforge.core.project import Project
from molforge.core.remote import allocations

COL = ["#2a78d6", "#eb6834", "#1baf7a"]      # dataviz reference palette, slots 1-3 (validated)
LOWS, HIGHS = [300.0, 320.0, 340.0, 360.0], [560.0, 580.0, 600.0]


def stages(path: Path, temps: list[float], ps_per_step: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    step, T, rho = np.loadtxt(path).T
    per = int(ps_per_step * 1000)
    k = ((step - 1) // per).astype(int)
    v, se, tm = [], [], []
    for s in range(len(temps)):
        x = 1.0 / rho[k == s]
        x = x[len(x) // 2:]
        v.append(x.mean())
        se.append(x.std(ddof=1) / np.sqrt(len(x)))
        tm.append(T[k == s][len(x):].mean())
    return np.array(v), np.array(se), np.array(tm)


def thermo(path: Path) -> list[dict]:
    rows, cols = [], None
    for ln in path.read_text(encoding="utf-8", errors="replace").splitlines():
        p = ln.split()
        if p[:2] == ["Step", "Temp"]:
            cols = p
            continue
        if cols and len(p) == len(cols):
            try:
                rows.append(dict(zip(cols, map(float, p))))
            except ValueError:
                cols = None
        elif cols and p[:1] == ["Loop"]:
            cols = None
    return rows


def wall_hours(log: Path) -> float:
    m = re.search(r"Total wall time: (\d+):(\d+):(\d+)", log.read_text(encoding="utf-8", errors="replace"))
    return int(m.group(1)) + int(m.group(2)) / 60 + int(m.group(3)) / 3600


ap = argparse.ArgumentParser()
ap.add_argument("project")
ap.add_argument("--group")
a = ap.parse_args()
proj = Project.create(Path(a.project), "vitrimer")
gfiles = sorted(proj.path("system", "tg").glob("*.json"))
g = json.loads((proj.path("system", "tg") / f"{a.group}.json").read_text() if a.group else gfiles[-1].read_text())
temps = [float(t) for t in g["temperatures"]]
T = np.array(temps)
pps = 1000.0 * 10.0 / g["cooling_rate_K_per_ns"]
nets = []
for j in g["jobs"]:
    d = proj.path("results", j["job"])
    if (d / ".molforge_exit").read_text().strip() != "0":
        raise SystemExit(f"{j['job']} did not finish (exit code {(d / '.molforge_exit').read_text().strip()})")
    v, se, tmeas = stages(d / "tg_density.dat", temps, pps)
    bl = tg.bilinear(T, v)
    hy = tg.hyperbola(T, v, bl)
    sens = tg.sensitivity(T, v, LOWS, HIGHS)
    hold = [r for r in thermo(d / "heat.lammps") if r["Step"] > 150000]
    rho_hold = np.array([r["Density"] for r in hold])
    half = len(rho_hold) // 2
    hrs = wall_hours(d / "cool.lammps")
    su = hrs * g["cores"]
    allocations.set_actual(j["job"], round(su, 2))
    nets.append({"job": j["job"], "network": j["network"], "v": v.tolist(), "v_se": se.tolist(),
                 "T_measured": tmeas.tolist(), "bilinear": bl, "hyperbola": hy, "sensitivity": sens,
                 "alpha_V_glass_per_K": bl["slope_glass"] / float(np.interp(bl["Tg"], T[::-1], v[::-1])),
                 "alpha_V_rubber_per_K": bl["slope_melt"] / float(np.interp(bl["Tg"], T[::-1], v[::-1])),
                 "melt_hold": {"rho_first_half": float(rho_hold[:half].mean()),
                               "rho_second_half": float(rho_hold[half:].mean()),
                               "rho_sd": float(rho_hold.std(ddof=1))},
                 "wall_h": hrs, "SU_actual": su, "SU_projected": j["SU"]})
    print(f"{j['job']}: bilinear {bl['Tg']:.1f} ({bl['Tg_lo']:.0f}-{bl['Tg_hi']:.0f}), hyperbola {hy['Tg']:.1f} "
          f"+- {hy['Tg_se']:.1f} (c {hy['width_c']:.0f} K); range sd {sens['bilinear']['sd']:.1f} / "
          f"{sens['hyperbola']['sd']:.1f} K; {su:.1f} SU")

out = {"cooling_rate_K_per_ns": g["cooling_rate_K_per_ns"], "ps_per_step": pps, "averaged": "last half of each step",
       "temperatures": temps, "fit_ranges": {"lows": LOWS, "highs": HIGHS}, "networks": nets}
for k in ("bilinear", "hyperbola"):
    m, se = tg.replicas([n[k]["Tg"] for n in nets])
    rng = [r[k] for n in nets for r in n["sensitivity"]["ranges"] if r[k] is not None]
    out[k] = {"Tg_mean": m, "Tg_se": se, "per_network": [n[k]["Tg"] for n in nets],
              "range_min": float(min(rng)), "range_max": float(max(rng))}
vm = np.mean([n["v"] for n in nets], axis=0)
pb = tg.bilinear(T, vm)
out["pooled"] = {"v": vm.tolist(), "bilinear": pb, "hyperbola": tg.hyperbola(T, vm, pb)}
for k in ("alpha_V_glass_per_K", "alpha_V_rubber_per_K"):
    out[k] = tg.replicas([n[k] for n in nets])
out["SU_actual_total"] = sum(n["SU_actual"] for n in nets)
out["SU_projected_total"] = sum(n["SU_projected"] for n in nets)
out["ledger"] = allocations.readme_line(g["account"])
Path("docs").mkdir(exist_ok=True)
Path("docs/phase3b_tg.json").write_text(json.dumps(out, indent=1), encoding="utf-8")

plt.switch_backend("Agg")

plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#52514e", "axes.labelcolor": "#0b0b0b",
                     "xtick.color": "#52514e", "ytick.color": "#52514e", "axes.spines.top": False,
                     "axes.spines.right": False, "figure.facecolor": "#fcfcfb", "axes.facecolor": "#fcfcfb"})
fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.8), dpi=150, sharey=True)
for k, (ax, n) in enumerate(zip(axes, nets)):
    v = np.array(n["v"])
    ax.errorbar(T, v, yerr=np.array(n["v_se"]), fmt="o", ms=4.5, color=COL[k], ecolor=COL[k], elinewidth=1,
                label="specific volume (last 100 ps of each step)")
    bl, hy = n["bilinear"], n["hyperbola"]
    tt = np.linspace(T.min(), T.max(), 300)
    ax.plot(tt, bl["v0"] + bl["slope_glass"] * np.minimum(tt - bl["Tg"], 0) + bl["slope_melt"]
            * np.maximum(tt - bl["Tg"], 0), color="#52514e", lw=1.2, ls="--", label="bilinear fit")
    ax.axvline(bl["Tg"], color="#52514e", lw=0.8, ls="--")
    ax.axvline(hy["Tg"], color="#52514e", lw=0.8, ls=":")
    ax.text(0.03, 0.95, f"network {k + 1}\nbilinear Tg {bl['Tg']:.0f} K\nhyperbola Tg {hy['Tg']:.0f} K",
            transform=ax.transAxes, va="top", fontsize=8, color="#0b0b0b")
    ax.set_xlabel("T (K)")
    ax.grid(axis="y", color="#e4e3df", lw=0.6)
axes[0].set_ylabel("specific volume (cm³/g)")
axes[0].legend(loc="lower right", fontsize=7, frameon=False)
fig.suptitle(f"Cooling scans at {g['cooling_rate_K_per_ns']:g} K/ns (NPT, 1 atm, no exchange); dotted line: "
             "hyperbola Tg", fontsize=9)
fig.tight_layout()
Path("docs/img").mkdir(exist_ok=True)
fig.savefig("docs/img/phase3b_tg.png")
print(json.dumps({k: out[k] for k in ("bilinear", "hyperbola", "alpha_V_glass_per_K", "alpha_V_rubber_per_K",
                                      "SU_actual_total", "ledger")}, indent=1))
print("pooled:", round(pb["Tg"], 1), round(out["pooled"]["hyperbola"]["Tg"], 1))
for n in nets:
    print(n["job"], n["melt_hold"], [(r["low"], r["high"], round(r["bilinear"]), r["hyperbola"] and round(r["hyperbola"]))
                                     for r in n["sensitivity"]["ranges"]])
