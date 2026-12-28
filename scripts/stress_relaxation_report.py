"""Usage: python scripts/stress_relaxation_report.py RESULTS_FOLDER FITS_FOLDER OUT_JSON IMG_FOLDER

The 3b.2 stress-relaxation comparison (exchange on vs off, DGEBA + 4-aminophenyl disulfide, 3 replicas) read from
the job folders copied back from the cluster, and the C-S-S-C scan. Writes the numbers to OUT_JSON and two figures.

Stress: the deviatoric stress along the strain, sigma = -(Pxx - (Pyy + Pzz)/2), from the thermo output (1 ps).
sigma0 is the mean over 1-3 ps of both holds of a replica: the step-0 value (about 24 GPa) is the affine stretch of
every bond by change_box ... remap and is gone within 1 ps. Windows are log-spaced; the SE within a window is from
10 ps blocks; across replicas mean +- SE (n = 3, each replica its own network). Fits: KWW with a free plateau,
g_inf + (1 - g_inf) exp(-(t/tau)^beta), and pure KWW, per replica, weighted by the window SE.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit

EDGES = np.array([1, 2, 5, 10, 20, 50, 100, 200, 350, 500, 750, 1000, 1250, 1500, 1750, 2001], float)
SAMPLE_SD = 1800.0                   # measured sample sd of the stress (atm), for windows of one or two samples
BLOCK_PS, S0_WIN = 10.0, (1.0, 3.0)
COL = {"off": "#2a78d6", "on": "#eb6834", "third": "#1baf7a"}   # dataviz reference palette, slots 1-3 (validated)


def thermo(path):
    """The last thermo block of a LAMMPS log as (columns, array)."""
    blocks, cols, rows = [], None, []
    for line in Path(path).read_text(errors="replace").splitlines():
        s = line.split()
        if s and s[0] == "Step":
            cols, rows = s, []
        elif cols is not None and line.startswith("Loop time"):
            blocks.append((cols, np.array(rows)))
            cols = None
        elif cols is not None:
            try:
                rows.append([float(x) for x in s])
            except ValueError:
                pass
    return blocks[-1]


def stress(path):
    c, a = thermo(path)
    i = {k: n for n, k in enumerate(c)}
    t = (a[:, 0] - a[0, 0]) / 1000.0
    return t, -(a[:, i["Pxx"]] - 0.5 * (a[:, i["Pyy"]] + a[:, i["Pzz"]])), a, i


def window(t, s, lo, hi):
    x = s[(t >= lo) & (t < hi)]
    nb = int((hi - lo) // BLOCK_PS)
    if nb >= 4:
        return x.mean(), np.std([b.mean() for b in np.array_split(x, nb)], ddof=1) / np.sqrt(nb)
    return x.mean(), (x.std(ddof=1) if len(x) > 2 else SAMPLE_SD) / np.sqrt(len(x))


def kww_p(t, g, tau, beta):
    return g + (1 - g) * np.exp(-(t / tau) ** beta)


def kww(t, tau, beta):
    return np.exp(-(t / tau) ** beta)


def fit(tc, y, e, plateau):
    f, p0, lo, hi = (kww_p, (0.05, 20, 0.4), [-0.5, 1e-3, 0.05], [1, 1e6, 1]) if plateau else \
        (kww, (20, 0.4), [1e-3, 0.05], [1e6, 1])
    p, cov = curve_fit(f, tc, y, p0=p0, sigma=e, absolute_sigma=True, bounds=(lo, hi), maxfev=20000)
    chi2 = float(np.sum(((y - f(tc, *p)) / e) ** 2) / (len(y) - len(p)))
    return {"p": p.tolist(), "err": np.sqrt(np.diag(cov)).tolist(), "chi2_red": chi2}


def ss_bonds(path):
    sec, mass, typ, out = None, {}, {}, set()
    for ln in Path(path).read_text().splitlines():
        s = ln.split("#")[0].split()
        if s and s[0] in ("Masses", "Atoms", "Velocities", "Bonds", "Angles", "Dihedrals", "Impropers"):
            sec = s[0]
            continue
        if not s:
            continue
        if sec == "Masses":
            mass[int(s[0])] = float(s[1])
        elif sec == "Atoms":
            typ[int(s[0])] = int(s[2])
        elif sec == "Bonds":
            a, b = int(s[2]), int(s[3])
            if abs(mass[typ[a]] - 32.06) < 0.1 and abs(mass[typ[b]] - 32.06) < 0.1:
                out.add(frozenset((a, b)))
    return out


def mse(v):
    v = np.asarray(v, float)
    return float(v.mean()), float(v.std(ddof=1) / np.sqrt(len(v)))


def main():
    res_dir, fits_dir, out_json, img = (Path(x) for x in sys.argv[1:5])
    tc = np.sqrt(EDGES[:-1] * EDGES[1:])
    reps = sorted(p for p in res_dir.iterdir() if p.is_dir() and (p / "hold_on.lammps").exists())
    R = {"t_window_ps": EDGES.tolist(), "t_centre_ps": tc.tolist(), "replicas": {}}
    for d in reps:
        r = {}
        h = {k: stress(d / f"hold_{k}.lammps") for k in ("off", "on")}
        r["sigma_step0_atm"] = float(h["off"][1][0])
        s0 = float(np.mean([s[(t >= S0_WIN[0]) & (t <= S0_WIN[1])].mean() for t, s, _, _ in h.values()]))
        r["sigma0_atm"] = s0
        _, se, _, _ = stress(d / "equil.lammps")
        r["pre_strain_deviatoric_atm"] = float(se.mean())
        for k, (t, s, a, i) in h.items():
            w = [window(t, s, lo, hi) for lo, hi in zip(EDGES[:-1], EDGES[1:])]
            m, e = np.array([x[0] for x in w]), np.array([x[1] for x in w])
            late = s[t >= 1000]
            bm = [b.mean() for b in np.array_split(late, 100)]
            sl, cov = np.polyfit(t[t >= 1000], late, 1, cov=True)
            r[k] = {"mean_atm": m.tolist(), "se_atm": e.tolist(),
                    "late_1_2ns_atm": [float(late.mean()), float(np.std(bm, ddof=1) / 10)],
                    "late_slope_atm_per_ns": [float(sl[0] * 1000), float(np.sqrt(cov[0, 0]) * 1000)],
                    "fit_plateau": fit(tc, m / s0, e / s0, True), "fit_kww": fit(tc, m / s0, e / s0, False),
                    "T_mean_K": float(a[:, i["Temp"]].mean())}
            if "f_rxn[1]" in i:
                r[k]["exchange_events"] = int(a[-1, i["f_rxn[1]"]])
                r[k]["exchange_events_at_ns"] = {str(x): int(a[t <= x * 1000, i["f_rxn[1]"]][-1]) for x in (0.5, 1, 1.5, 2)}
        for lo, hi in ((10, 100), (100, 1000), (1000, 2001)):
            t = h["off"][0]
            m = (t >= lo) & (t < hi)
            dd = h["on"][1][m] - h["off"][1][m]
            nb = max(4, int((hi - lo) // 10))
            r.setdefault("paired_on_minus_off_atm", {})[f"{lo}-{hi}"] = [
                float(dd.mean()), float(np.std([b.mean() for b in np.array_split(dd, nb)], ddof=1) / np.sqrt(nb))]
        e0, e1 = ss_bonds(d / "equil.data"), ss_bonds(d / "hold_on.data")
        r["ss_bonds"] = {"before": len(e0), "after_on": len(e1), "original_kept": len(e0 & e1),
                         "after_off_same": len(e0 & ss_bonds(d / "hold_off.data"))}
        R["replicas"][d.name] = r
    rv = list(R["replicas"].values())
    agg = {"sigma0_atm": mse([r["sigma0_atm"] for r in rv]),
           "pre_strain_deviatoric_atm": mse([r["pre_strain_deviatoric_atm"] for r in rv]),
           "ss_original_kept_fraction": mse([r["ss_bonds"]["original_kept"] / r["ss_bonds"]["before"] for r in rv]),
           "exchange_events": mse([r["on"]["exchange_events"] for r in rv])}
    for k in ("off", "on"):
        N = np.array([np.array(r[k]["mean_atm"]) / r["sigma0_atm"] for r in rv])
        agg[k] = {"norm_mean": N.mean(0).tolist(), "norm_se": (N.std(0, ddof=1) / np.sqrt(len(rv))).tolist(),
                  "late_1_2ns_atm": mse([r[k]["late_1_2ns_atm"][0] for r in rv]),
                  "late_slope_atm_per_ns": mse([r[k]["late_slope_atm_per_ns"][0] for r in rv])}
        for fk in ("fit_plateau", "fit_kww"):
            P = np.array([r[k][fk]["p"] for r in rv])
            agg[k][fk] = {"mean": P.mean(0).tolist(), "se": (P.std(0, ddof=1) / np.sqrt(len(rv))).tolist(),
                          "chi2_red": [r[k][fk]["chi2_red"] for r in rv]}
    agg["paired_on_minus_off_atm"] = {w: mse([r["paired_on_minus_off_atm"][w][0] for r in rv])
                                      for w in rv[0]["paired_on_minus_off_atm"]}
    R["aggregate"] = agg

    css = json.loads((fits_dir / "ca-ss-ss-ca.json").read_text())
    ang, eq, ef = np.array(css["angles"]), np.array(css["e_qm"]), np.array(css["e_mm_fitted"])

    def vertex(e):
        k = int(np.argmin(e))
        x, y = ang[k - 1:k + 2], e[k - 1:k + 2]
        c = np.polyfit(x, y, 2)
        return float(-c[1] / (2 * c[0])), float(np.polyval(c, -c[1] / (2 * c[0])))
    R["cssc"] = {"level": css["level"], "angles": css["angles"], "e_qm": css["e_qm"], "e_fit": css["e_mm_fitted"],
                 "e_without": css["e_mm_without"], "min_qm_deg": vertex(eq), "min_fit_deg": vertex(ef),
                 "terms": css["terms"]}
    Path(out_json).write_text(json.dumps(R, indent=1), encoding="utf-8")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#52514e", "axes.labelcolor": "#0b0b0b",
                         "xtick.color": "#52514e", "ytick.color": "#52514e", "axes.spines.top": False,
                         "axes.spines.right": False, "figure.facecolor": "#fcfcfb", "axes.facecolor": "#fcfcfb"})
    fig, ax = plt.subplots(figsize=(7.2, 4.2), dpi=150)
    for k, lab, ls, mk in (("off", "exchange off", "-", "o"), ("on", "exchange on", "--", "s")):
        y, e = np.array(agg[k]["norm_mean"]), np.array(agg[k]["norm_se"])
        ax.fill_between(tc, y - e, y + e, color=COL[k], alpha=0.15, lw=0)
        ax.plot(tc, y, ls, color=COL[k], lw=2, marker=mk, ms=5, label=lab)
    ax.axhline(0, color="#52514e", lw=0.8)
    rub = 40 / agg["sigma0_atm"][0]
    ax.axhline(rub, color="#52514e", lw=0.8, ls=":")
    ax.text(1.05, rub + 0.012, "affine rubber estimate (about 40 atm)", color="#52514e", fontsize=8)
    ax.set_xscale("log")
    ax.set_xlabel("time after the step strain (ps)")
    ax.set_ylabel("σ(t) / σ₀   (σ₀ = mean over 1–3 ps)")
    ax.set_title("Stress relaxation at 450 K, 10 % step strain: mean ± SE of 3 replicas", fontsize=10, loc="left")
    ax.grid(axis="y", color="#e4e3df", lw=0.6)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(img / "phase3b_stress_relaxation.png")

    fig, ax = plt.subplots(figsize=(7.2, 4.0), dpi=150)
    for y, lab, ls, mk, c in ((eq, "QM (B3LYP-D3(BJ)/def2-TZVP)", "-", "o", COL["off"]),
                              (ef, "GAFF2 + fitted ca-ss-ss-ca", "--", "s", COL["on"]),
                              (np.array(css["e_mm_without"]), "GAFF2 without the term", ":", "^", COL["third"])):
        ax.plot(ang, y, ls, color=c, lw=2, marker=mk, ms=5, label=lab)
    for x0 in (0, 180):
        ax.annotate(f"{eq[ang == x0][0]:.2f}", (x0, eq[ang == x0][0]), textcoords="offset points",
                    xytext=(6 if x0 == 0 else -28, 4), fontsize=8, color="#0b0b0b")
    ax.set_xlabel("C–S–S–C dihedral (°)")
    ax.set_ylabel("relative energy (kcal/mol)")
    ax.set_xticks(range(0, 181, 30))
    ax.set_title("C–S–S–C relaxed scan of 4-aminophenyl disulfide", fontsize=10, loc="left")
    ax.grid(axis="y", color="#e4e3df", lw=0.6)
    ax.legend(frameon=False, loc="upper center")
    fig.tight_layout()
    fig.savefig(img / "phase3b_cssc_scan.png")
    print(json.dumps({"aggregate": agg, "cssc": {k: R["cssc"][k] for k in ("min_qm_deg", "min_fit_deg")}}, indent=1))


if __name__ == "__main__":
    main()
