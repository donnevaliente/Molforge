"""Usage: python scripts/pilot_report.py RESULTS_FOLDER OUT_JSON

The pilot for plans A and B (scripts/vitrimer_pilot_bundle.py), read from the job folders copied back:

1. Speed per core count: ns/day from LAMMPS's "Performance:" line, SUs per ns = 24 x cores / (ns/day), and the core
   count of the user's rule (2026-11-22): the fastest costing at most 20 % more SUs per ns than the cheapest.
2. B's feasibility from the 200 ps NVT run at 450 K (exchange off, 16-core job):
   - stress-fluctuation formula (LAMMPS compute born/matrix documentation; Lutsko, J. Appl. Phys. 1989, 65, 2991):
     G = <C^B> - (V/kT) Var(sigma) + N kT / V for each shear component (Voigt 4, 5, 6 = yz, xz, xy; LAMMPS's
     virial order is xx yy zz xy xz yz, so Voigt 4 <-> component 6 and 6 <-> 4). The Born term from
     born/matrix numdiff at two strain magnitudes (1e-5 and 1e-6), divided by V (it is extensive, in energy units).
   - the shear-stress autocorrelation C(t) = (V/kT) <d sigma(0) d sigma(t)> from the full pressure tensor every 5 fs,
     averaged over the five shear-type components (xy, xz, yz, (xx-yy)/2, (yy-zz)/2).
   - the statistical error of a correlation function at lags beyond its decay (the standard large-T estimate for a
     Gaussian process): sigma_C ~ C(0) sqrt(2 tau2 / T), tau2 = integral of (C(s)/C(0))^2 ds, divided by
     sqrt(5 components x replicas) taken as independent. The same factor gives the error of the fluctuation term.
     Projected against run length and replicas, compared with the rubbery plateau expected from rubber elasticity.
"""
import json
import sys
from pathlib import Path

import numpy as np

KCAL_A3_TO_PA = 4184.0 / 6.02214076e23 / 1e-30       # 1 kcal/mol/A^3 in Pa
ATM_TO_PA = 101325.0
KB_KCAL = 0.0019872043
KB_J = 1.380649e-23


def perf(path: Path):
    for ln in path.read_text(errors="replace").splitlines():
        if ln.startswith("Performance:"):
            return float(ln.split()[1])
    return None


def thermo_last(path: Path, col: str) -> np.ndarray:
    cols, rows = None, []
    for ln in path.read_text(errors="replace").splitlines():
        s = ln.split()
        if s and s[0] == "Step":
            cols, rows = s, []
        elif cols and ln.startswith("Loop time"):
            break
        elif cols:
            try:
                rows.append([float(x) for x in s])
            except ValueError:
                pass
    a = np.array(rows)
    return a[:, cols.index(col)]


def speeds(res: Path) -> dict:
    out = {}
    for j in sorted(res.iterdir()):
        if not (j / "speed_npt.lammps").exists():
            continue
        n = int(next(ln.split("=")[1] for ln in (j / "job.slurm").read_text().splitlines() if "--ntasks=" in ln))
        row = {"job": j.name}
        for st in ("speed_npt", "speed_gk", "fluct"):
            if (j / f"{st}.lammps").exists():
                v = perf(j / f"{st}.lammps")
                row[st] = {"ns_per_day": v, "SU_per_ns": 24 * n / v}
        out[n] = row
    choice = {}
    for st in ("speed_npt", "speed_gk"):
        cheapest = min(r[st]["SU_per_ns"] for r in out.values())
        ok = [n for n, r in out.items() if r[st]["SU_per_ns"] <= 1.2 * cheapest]
        best = max(ok, key=lambda n: out[n][st]["ns_per_day"])
        choice[st] = {"cores": best, "SU_per_ns": out[best][st]["SU_per_ns"],
                      "extra_vs_cheapest_pct": 100 * (out[best][st]["SU_per_ns"] / cheapest - 1)}
    return {"by_cores": out, "choice": choice}


def acf(x: np.ndarray, nlag: int) -> np.ndarray:
    x = x - x.mean()
    n = len(x)
    f = np.fft.rfft(x, 2 * n)
    c = np.fft.irfft(f * np.conj(f))[:nlag] / (n - np.arange(nlag))
    return c


def feasibility(j: Path) -> dict:
    T = float(thermo_last(j / "fluct.lammps", "Temp").mean())
    V = float(thermo_last(j / "fluct.lammps", "Volume").mean())            # A^3
    N = 4032
    d = np.loadtxt(j / "stress_5fs.dat", comments="#")
    vir, tot = d[:, 1:7], d[:, 7:13]                                         # atm: xx yy zz xy xz yz
    dt_ps = (d[1, 0] - d[0, 0]) / 1000.0
    T_run_ps = (d[-1, 0] - d[0, 0]) / 1000.0
    vkt = V * 1e-30 / (KB_J * T)                                             # 1/Pa
    out = {"T_K": T, "V_A3": V, "samples": len(d), "dt_ps": dt_ps, "run_ps": T_run_ps}
    # stress-fluctuation formula, three shear components
    kin = N * KB_J * T / (V * 1e-30)
    comps = {"yz": (6, 3), "xz": (5, 4), "xy": (4, 5)}                       # Voigt index (1-based) -> virial column
    born = {}
    for tag in ("1e-5", "1e-6"):
        b = np.loadtxt(j / f"born_{tag}.dat", comments="#")[:, 1:]
        born[tag] = b
    G = {}
    for name, (voigt, col) in comps.items():
        sig = -vir[:, col] * ATM_TO_PA                                       # stress = -pressure (virial part)
        muF = vkt * sig.var()
        row = {"fluctuation_GPa": muF / 1e9, "kinetic_GPa": kin / 1e9}
        for tag, b in born.items():
            cb = b[:, voigt - 1] / V * KCAL_A3_TO_PA
            row[f"born_{tag}_GPa"] = float(cb.mean() / 1e9)
            row[f"born_{tag}_sd_GPa"] = float(cb.std() / 1e9)
            row[f"G_eq_{tag}_GPa"] = float((cb.mean() - muF + kin) / 1e9)
        G[name] = row
    out["stress_fluctuation"] = G
    # shear-stress autocorrelation, five components, full pressure tensor
    p = tot * ATM_TO_PA
    shear = [-p[:, 3], -p[:, 4], -p[:, 5], -(p[:, 0] - p[:, 1]) / 2, -(p[:, 1] - p[:, 2]) / 2]
    nlag = int(20.0 / dt_ps)                                                 # lags to 20 ps
    C = np.mean([acf(s, nlag) for s in shear], axis=0) * vkt                 # Pa
    lag = np.arange(nlag) * dt_ps
    C0 = C[0]
    rho = C / C0
    tau2 = float(np.trapezoid(rho ** 2, dx=dt_ps))                           # ps
    tau1 = float(np.trapezoid(rho, dx=dt_ps))
    # empirical error of C(t) at 1-20 ps from 4 independent 50 ps blocks
    blocks = np.array_split(np.arange(len(p)), 4)
    Cb = np.array([np.mean([acf(s[b], nlag) for s in shear], axis=0) * vkt for b in blocks])
    sel = (lag >= 5) & (lag <= 20)
    emp = float(np.mean(Cb[:, sel].std(axis=0, ddof=1)) / 2.0)               # SE of the mean of 4 blocks, 200 ps
    out["autocorrelation"] = {
        "C0_GPa": C0 / 1e9, "tau_int_ps": tau1, "tau2_ps": tau2,
        "C_at_ps_GPa": {str(t): float(C[int(t / dt_ps)] / 1e9) for t in (0.01, 0.1, 0.5, 1, 2, 5, 10, 19.9)},
        "empirical_SE_at_5_20ps_200ps_GPa": emp / 1e9,
        "theory_SE_200ps_GPa": float(C0 * np.sqrt(2 * tau2 / T_run_ps) / 1e9),
    }
    # projection: G(t) noise vs run length and replicas, against the expected rubbery plateau
    proj = {}
    for T_ns in (10, 30, 100, 1000):
        for reps in (3, 10):
            se = C0 * np.sqrt(2 * tau2 / (T_ns * 1000.0)) / np.sqrt(5 * reps)
            proj[f"{T_ns}ns_x{reps}"] = se / 1e6                             # MPa
    out["projection_MPa"] = proj
    out["plateau_estimate_MPa"] = {"affine_nu_kT": 13.0, "phantom_half": 6.5,
                                   "basis": "about 100 elastic strands in the box at 450 K (docs/phase3b.md section 6)"}
    return out


def main():
    res, outp = Path(sys.argv[1]), Path(sys.argv[2])
    sp = speeds(res)
    fj = next(Path(res / r["job"]) for r in sp["by_cores"].values() if "fluct" in r)
    out = {"speed": sp, "feasibility": feasibility(fj)}
    outp.write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
