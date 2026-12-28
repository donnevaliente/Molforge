"""Usage: python scripts/vitrimer_tg_bundle.py PROJECT CLUSTER --account ALLOCATION [--cores 16] [--T-high 600]
                                             [--T-low 300] [--step 10] [--ps-per-step 200] [--partition single]

Plan A (user decision 2026-11-22): the glass transition of the three DGEBA + 4-aminophenyl disulfide networks, one
job per network (each replica's own cured network: equil.data of the stress-relaxation runs, 450 K, 4032 atoms;
RESP charges and the fitted terms in its ff.params). No exchange: no fix bond/react, so the disulfides cannot change
partners and the temperature above 480 K is not an exchange run.

Per job (one LAMMPS input):
1. NPT at 1 atm from 450 K to T-high in 150 ps, then 350 ps at T-high (melt reference);
2. cooling in steps of ``step`` K: NPT for ``ps-per-step`` ps at each temperature, T-high down to T-low. Cooling rate
   = step / ps-per-step (10 K per 200 ps = 50 K/ns by default);
3. density averaged every 10 ps into tg_density.dat (fix ave/time); the analysis (scripts/tg_report.py,
   core/analysis/tg.py) takes the last half of each step, converts it to specific volume and fits Tg (bilinear and
   hyperbola, with the fit-range sensitivity), mean +- SE over the three networks.

Core count: 16, the pilot's choice by the user's rule (docs/phase3b.md section 8). Charged to ALLOCATION with an
explicit #SBATCH --account line; the README shows the projection and the allocation's running total.
"""
# molforge-home: yours. makes a real bundle for your account: reads your cluster profile (--cluster). Run it yourself; tests, examples and
# documentation scripts never do (core.home).
import argparse
import json
import shutil
from pathlib import Path

from molforge.core.project import Project
from molforge.core.remote import bundle as rb
from molforge.core.remote.profile import ClusterProfile
from molforge.core.remote.scheduler import Resources

# measured in the pilot (docs/phase3b_pilot.json): NPT at 450 K, 4032 atoms
NS_PER_DAY = {8: 28.962, 16: 48.559, 32: 75.939}
SETUP_MIN = 3.0


def header(src: Path) -> str:
    lines = []
    for ln in (src / "in.protocol").read_text(encoding="utf-8").splitlines():
        if ln.startswith("read_data"):
            ln = "read_data       equil.data " + ln.split(None, 2)[2]
        lines.append(ln)
        if ln.startswith("neigh_modify"):
            break
    start = next(i for i, ln in enumerate(lines) if ln.startswith("units"))
    return "\n".join(lines[start:]) + "\n"


def protocol(src: Path, a, seed: int) -> tuple[str, list[float], float]:
    temps = [float(t) for t in range(int(a.T_high), int(a.T_low) - 1, -int(a.step))]
    steps = int(a.ps_per_step * 1000)
    rate = a.step / a.ps_per_step * 1000.0
    p = [f"# MolForge glass-transition scan (plan A, 2026-11-22): heat to {a.T_high:g} K, then cool in {a.step:g} K "
         f"steps of {a.ps_per_step:g} ps ({rate:g} K/ns) to {a.T_low:g} K, NPT 1 atm, no reactions.",
         header(src),
         "timestep        1.0",
         f"velocity        all create 450.0 {seed} mom yes rot yes dist gaussian",
         "thermo_style    custom step temp press pe density vol",
         "thermo_modify   flush yes",
         "thermo          5000",
         "variable        rho equal density",
         "log             heat.lammps",
         f"fix             int all npt temp 450.0 {a.T_high:g} 100.0 iso 1.0 1.0 1000.0",
         "run             150000",
         "unfix           int",
         f"fix             int all npt temp {a.T_high:g} {a.T_high:g} 100.0 iso 1.0 1.0 1000.0",
         "run             350000",
         "unfix           int",
         "log             cool.lammps",
         "reset_timestep  0",
         "fix             dens all ave/time 100 100 10000 c_thermo_temp v_rho file tg_density.dat"]
    for t in temps:
        p += [f"# ---- {t:g} K",
              f"fix             int all npt temp {t:g} {t:g} 100.0 iso 1.0 1.0 1000.0",
              f"run             {steps}",
              "unfix           int"]
    p += ["unfix           dens", "write_data      tg_end.data nocoeff nofix"]
    total_ns = 0.5 + len(temps) * a.ps_per_step / 1000.0
    return "\n".join(p) + "\n", temps, total_ns


ap = argparse.ArgumentParser()
ap.add_argument("project")
ap.add_argument("cluster")
ap.add_argument("--account", required=True)
ap.add_argument("--cores", type=int, default=16)
ap.add_argument("--T-high", type=float, default=600.0)
ap.add_argument("--T-low", type=float, default=300.0)
ap.add_argument("--step", type=float, default=10.0)
ap.add_argument("--ps-per-step", type=float, default=200.0)
ap.add_argument("--partition", default="single")
a = ap.parse_args()
proj = Project.create(Path(a.project), "vitrimer")
sources = sorted(p for p in proj.path("results").iterdir()
                 if (p / "equil.data").exists() and (p / "hold_on.lammps").exists())   # the stress-relaxation networks
if len(sources) != 3:
    raise SystemExit(f"expected the three stress-relaxation networks in results/, found {len(sources)}")
prof = ClusterProfile.load(a.cluster)
ns_day = NS_PER_DAY.get(a.cores)
if ns_day is None:
    raise SystemExit(f"no measured speed for {a.cores} cores (pilot: {sorted(NS_PER_DAY)})")
stage = proj.path(".molforge", "cache", "tg")
gid = proj.create_group("tg_scan", "tg", [9101, 9102, 9103])
out = []
for k, src in enumerate(sources):
    d = stage / f"r{k + 1}"
    shutil.rmtree(d, ignore_errors=True)
    d.mkdir(parents=True)
    for f in ("equil.data", "ff.params"):
        shutil.copy2(src / f, d / f)
    text, temps, total_ns = protocol(src, a, 9101 + k)
    (d / "in.protocol").write_text(text, encoding="utf-8", newline="\n")
    hours = total_ns / ns_day * 24 + SETUP_MIN / 60
    su = hours * a.cores
    walltime = int(round(max(60, hours * 2.0 * 60)))
    est = (f"{su:.1f} SUs ({hours:.1f} h x {a.cores} cores: {total_ns:g} ns of NPT at the pilot's {ns_day:g} ns/day "
           f"for {a.cores} cores, plus start-up; 1 SU per core-hour). Wall time requested: {walltime} min.")
    res = Resources(partition=a.partition, nodes=1, ntasks=a.cores, cpus_per_task=1, gpus=0, walltime_min=walltime,
                    account=a.account)
    files = {"equil.data": d / "equil.data", "ff.params": d / "ff.params", "in.protocol": d / "in.protocol"}
    b = rb.export(proj, files, prof, res, "tg_scan", log=print, group_id=gid, replica=k + 1, seed=9101 + k,
                  estimate=est, su=su)
    out.append({"job": b.job.id, "network": src.name, "SU": round(su, 1), "walltime_min": walltime})
    print(f"network {k + 1} ({src.name}): bundle {b.job.id}, projected {su:.1f} SUs on {a.account}")
summary = {"group": gid, "jobs": out, "temperatures": temps, "cooling_rate_K_per_ns": a.step / a.ps_per_step * 1000,
           "ns_per_job": total_ns, "cores": a.cores, "account": a.account,
           "SU_total": round(sum(j["SU"] for j in out), 1)}
proj.path("system", "tg").mkdir(parents=True, exist_ok=True)
(proj.path("system", "tg") / f"{gid}.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
print(json.dumps(summary, indent=1))
