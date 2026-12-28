"""Usage: python scripts/polarisation_correction.py BENCHMARK_PROJECT OUT_JSON [--nprocs 8] [--skip-qm]

Polarisation-corrected heats of vaporisation for the charge benchmark (user request 2026-11-22), next to the raw values.

Method (Berendsen, Grigera & Straatsma, J. Phys. Chem. 1987, 91, 6269, the SPC/E correction): a fixed-charge model
carries its condensed-phase dipole into the gas phase, where a real molecule would relax to its gas dipole mu_gas.
The energy of polarising a molecule from mu_gas to the model's dipole is

    E_pol = (mu_model,liq - mu_gas)^2 / (2 alpha)        (Gaussian units; alpha as a polarisability volume, A^3)

and the corrected heat of vaporisation is dHvap(corr) = dHvap(raw) - E_pol. With mu in e*A, alpha in A^3:
E_pol [kcal/mol] = 332.0637 (d mu)^2 / (2 alpha). (Check: water, mu 2.35 / 1.85 D, alpha 1.445 A^3, gives 1.25
kcal/mol, the SPC/E value.)

Inputs, all stated in the output:
* mu_model,liq: |sum q_i r_i| of each molecule in the final configuration of every liquid task (500 molecules x 3
  replicas; molecules unwrapped with their image flags), mean +- SE over the 3 replicas. This samples the conformations
  the liquid actually visits, which a single-geometry RESP dipole does not.
* mu_gas and alpha: experimental values from NIST CCCBDB (per-molecule experimental pages, read 2026-11-22) where
  CCCBDB lists them; otherwise QM: ORCA B3LYP-D3(BJ)/def2-TZVPD single point (dipole; isotropic static polarisability
  from the coupled-perturbed SCF, %elprop Polar 1) at the molecule's RESP geometry (the HF/6-31G* minimum). The QM
  values are computed for all seven molecules, so their agreement with experiment where both exist is reported too.
"""
import argparse
import json
import re
import subprocess
from pathlib import Path

import numpy as np

from molforge.core import tools
from molforge.core.home import isolate
from molforge.core.io.cjson import read_cjson

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

E_A_PER_DEBYE = 0.2081943
COULOMB_KCAL = 332.0637
AU_TO_A3 = 0.1481847
KCAL_TO_KJ = 4.184
LEVEL = "B3LYP D3BJ def2-TZVPD TightSCF"

# NIST CCCBDB experimental data pages (https://cccbdb.nist.gov/exp2x.asp?casno=...), read 2026-11-22.
CCCBDB = {
    "methanol": {"casno": "67561", "mu": 1.672, "mu_ref": "Sastry, Lees & Van der Linde, J. Mol. Spectrosc. 1981, 88, 228 (MW)",
                 "alpha": 3.210, "alpha_ref": "Gussoni, Rui & Zerbi, J. Mol. Struct. 1998, 447, 163 (compilation)"},
    "ethanol": {"casno": "64175", "mu": 1.679, "mu_ref": "Kakar & Quade, J. Chem. Phys. 1980, 72, 4300 (MW); CCCBDB also "
                "lists 1.520 D (Landolt-Bornstein II/6, for CH3CHDOH)",
                "alpha": 5.112, "alpha_ref": "Gray & Gubbins, Theory of Molecular Fluids vol. 1, 1984 (textbook value)"},
    "acetone": {"casno": "67641", "mu": 2.880, "mu_ref": "Nelson, Lide & Maryott, NSRDS-NBS 10, 1967 (MW)",
                "alpha": 6.270, "alpha_ref": "Gussoni, Rui & Zerbi 1998 (compilation)"},
    "ethyl_acetate": {"casno": "141786", "mu": 1.780, "mu_ref": "NSRDS-NBS 10, 1967 (dielectric, T-dependence)",
                      "alpha": 8.620, "alpha_ref": "Gussoni, Rui & Zerbi 1998 (compilation)"},
    "diethylamine": {"casno": "109897", "mu": 0.920, "mu_ref": "NSRDS-NBS 10, 1967 (dielectric, T-dependence)"},
    "dimethyl_disulfide": {"casno": "624920"},          # page has no dipole or polarisability value
    "benzophenone_imine": {"casno": "1013880"},          # not in CCCBDB
}
# raw dHvap (kJ/mol), mean +- SE of 3 replicas, from docs/benchmark.md (arrays 944940 and 945207)
RAW = {"methanol": (38.19, 0.06, 37.83), "ethanol": (43.66, 0.08, 42.46), "acetone": (34.65, 0.08, 31.27),
       "ethyl_acetate": (41.93, 0.11, 35.69), "dimethyl_disulfide": (35.81, 0.09, 38.2),
       "diethylamine": (33.91, 0.12, 31.47), "benzophenone_imine": (80.56, 0.15, 75.7)}


def read_liquid(path: Path):
    """Charges, unwrapped positions and molecule ids of a LAMMPS data file (atom_style full, with image flags)."""
    lines = path.read_text().splitlines()
    L = {}
    for ln in lines[:40]:
        s = ln.split()
        if len(s) >= 4 and s[2] in ("xlo", "ylo", "zlo"):
            L[s[2][0]] = float(s[1]) - float(s[0])
    box = np.array([L["x"], L["y"], L["z"]])
    i = next(k for k, ln in enumerate(lines) if ln.startswith("Atoms"))
    rows = []
    for ln in lines[i + 2:]:
        s = ln.split()
        if not s:
            if rows:
                break
            continue
        rows.append([float(x) for x in s[:10]])
    a = np.array(rows)
    pos = a[:, 4:7] + a[:, 7:10] * box
    return a[:, 1].astype(int), a[:, 3], pos


def molecular_dipoles_debye(mol, q, pos) -> np.ndarray:
    out = []
    for m in np.unique(mol):
        sel = mol == m
        d = (q[sel, None] * pos[sel]).sum(0)          # molecules are neutral: origin-independent
        out.append(np.linalg.norm(d) / E_A_PER_DEBYE)
    return np.array(out)


def liquid_dipoles(project: Path) -> dict:
    res = {}
    for arr in sorted((project / "results").glob("2026*")):
        for tj in sorted(arr.glob("t*/task.json")):
            task = json.loads(tj.read_text())
            fd = tj.parent / "final.data"
            if not fd.exists():
                continue
            mu = molecular_dipoles_debye(*read_liquid(fd))
            res.setdefault(task["liquid"], {})[task["replica"]] = (float(mu.mean()), float(mu.std(ddof=1)), len(mu))
    out = {}
    for liq, reps in res.items():
        means = np.array([v[0] for v in reps.values()])
        out[liq] = {"mean_D": float(means.mean()), "se_D": float(means.std(ddof=1) / np.sqrt(len(means))),
                    "per_replica_D": [round(v[0], 4) for v in reps.values()],
                    "molecule_sd_D": float(np.mean([v[1] for v in reps.values()])),
                    "molecules": int(sum(v[2] for v in reps.values()))}
    return out


def qm_props(name: str, s, wd: Path, nprocs: int) -> dict:
    """B3LYP-D3(BJ)/def2-TZVPD dipole (D) and isotropic polarisability (A^3) at the given geometry."""
    wd.mkdir(parents=True, exist_ok=True)
    out = wd / "qm.out"
    if not (out.exists() and "ORCA TERMINATED NORMALLY" in out.read_text(errors="replace")):
        xyz = "\n".join(f"{el:2s} {x:.8f} {y:.8f} {z:.8f}" for el, (x, y, z) in zip(s.symbols(), s.positions))
        (wd / "qm.inp").write_text(f"! {LEVEL}\n%pal nprocs {nprocs} end\n%maxcore 3000\n%elprop Polar 1 end\n"
                                   f"* xyz {int(round(s.net_charge()))} 1\n{xyz}\n*\n")
        orca = str(getattr(tools.orca(), "path", tools.orca()))
        with tools.keep_awake():
            r = subprocess.run([orca, "qm.inp"], cwd=wd, capture_output=True, text=True, errors="replace")
        out.write_text(r.stdout)
    text = out.read_text(errors="replace")
    mu = float(re.findall(r"Magnitude \(Debye\)\s*:\s*([-\d.]+)", text)[-1])
    iso = float(re.findall(r"Isotropic polarizability\s*:\s*([-\d.]+)", text)[-1])
    return {"mu_D": mu, "alpha_A3": iso * AU_TO_A3, "alpha_au": iso, "level": LEVEL}


def resp_dipole(s) -> float:
    q = np.asarray(s.atoms["charge"], float)
    return float(np.linalg.norm((q[:, None] * np.asarray(s.positions)).sum(0)) / E_A_PER_DEBYE)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("project")
    ap.add_argument("out")
    ap.add_argument("--nprocs", type=int, default=8)
    ap.add_argument("--skip-qm", action="store_true")
    a = ap.parse_args()
    proj = Path(a.project)
    liq = liquid_dipoles(proj)
    result = {"method": "E_pol = (mu_liq - mu_gas)^2 / (2 alpha) (Berendsen, Grigera & Straatsma 1987); "
                        "dHvap(corr) = dHvap(raw) - E_pol", "qm_level": LEVEL, "liquids": {}}
    for name, (raw, raw_se, exp) in RAW.items():
        s = read_cjson(proj / "structures" / "benchmark" / f"{name}.cjson")
        row = {"mu_liq": liq.get(name), "mu_resp_at_qm_minimum_D": resp_dipole(s), "dHvap_raw": [raw, raw_se],
               "dHvap_exp": exp}
        if not a.skip_qm:
            row["qm"] = qm_props(name, s, proj / ".molforge" / "cache" / "polarisation" / name, a.nprocs)
        c = CCCBDB[name]
        if "mu" in c:
            row["mu_gas"], row["mu_gas_source"] = c["mu"], "experiment (CCCBDB): " + c["mu_ref"]
        elif "qm" in row:
            row["mu_gas"], row["mu_gas_source"] = row["qm"]["mu_D"], f"QM {LEVEL} (no CCCBDB value)"
        if "alpha" in c:
            row["alpha"], row["alpha_source"] = c["alpha"], "experiment (CCCBDB): " + c["alpha_ref"]
        elif "qm" in row:
            row["alpha"], row["alpha_source"] = row["qm"]["alpha_A3"], f"QM {LEVEL} (no CCCBDB value)"
        if row.get("mu_liq") and "mu_gas" in row and "alpha" in row:
            dmu = (row["mu_liq"]["mean_D"] - row["mu_gas"]) * E_A_PER_DEBYE
            e_kcal = COULOMB_KCAL * dmu ** 2 / (2 * row["alpha"])
            # SE of E_pol from the liquid dipole's SE only (mu_gas and alpha have no stated uncertainty)
            e_se = COULOMB_KCAL * abs(dmu) * row["mu_liq"]["se_D"] * E_A_PER_DEBYE / row["alpha"]
            row["E_pol_kJ"] = [e_kcal * KCAL_TO_KJ, e_se * KCAL_TO_KJ]
            row["dHvap_corr"] = [raw - e_kcal * KCAL_TO_KJ, float(np.hypot(raw_se, e_se * KCAL_TO_KJ))]
            row["dev_raw_pct"] = 100 * (raw - exp) / exp
            row["dev_corr_pct"] = 100 * (row["dHvap_corr"][0] - exp) / exp
            if row["mu_liq"]["mean_D"] < row["mu_gas"]:
                row["note"] = ("the model's liquid dipole is below the gas dipole: the correction assumes an "
                               "over-polarised model and is not meaningful here")
        result["liquids"][name] = row
    Path(a.out).write_text(json.dumps(result, indent=1), encoding="utf-8")
    for name, r in result["liquids"].items():
        q = r.get("qm", {})
        print(f"{name:20s} mu_liq {r['mu_liq']['mean_D'] if r.get('mu_liq') else float('nan'):.3f}  "
              f"mu_RESP {r['mu_resp_at_qm_minimum_D']:.3f}  mu_gas {r.get('mu_gas', float('nan')):.3f}  "
              f"alpha {r.get('alpha', float('nan')):.3f}  QM mu {q.get('mu_D', float('nan')):.3f} "
              f"alpha {q.get('alpha_A3', float('nan')):.3f}  E_pol {r.get('E_pol_kJ', [float('nan')])[0]:.2f}  "
              f"raw {r['dHvap_raw'][0]:.2f} corr {r.get('dHvap_corr', [float('nan')])[0]:.2f} exp {r['dHvap_exp']}")


if __name__ == "__main__":
    main()
