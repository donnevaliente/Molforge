"""Usage: python scripts/vitrimer_pilot_bundle.py PROJECT CLUSTER --account ALLOCATION [--cores 8 16 32]
                                                [--source RESULTS_JOB_FOLDER] [--partition single]

Pilot for plan A (Tg) then B (G(t)) on the DGEBA + 4-aminophenyl disulfide networks (user decisions 2026-11-22).
One job per core count, all on the same cured network (replica 1's equil.data from the stress-relaxation run, 450 K,
4032 atoms), each charged to ALLOCATION with an explicit #SBATCH --account line (never the default account):

1. speed_npt.lammps: 50 ps NPT at 450 K, as in the Tg cooling scan (plan A).
2. speed_gk.lammps: 50 ps NVT at 450 K with disulfide exchange (fix bond/react, probability 1) and the
   on-the-fly stress correlator (fix ave/correlate/long on the five shear-type components), as in plan B.
3. Only in the job with --fluct-cores (default 16): fluct.lammps, 200 ps NVT at 450 K with exchange off, writing
   the stress tensor every 5 fs (virial part and full pressure) and the Born term every 100 steps at two strain
   magnitudes (compute born/matrix numdiff 1e-5 and 1e-6, as the LAMMPS documentation recommends a sensitivity
   check). This measures the size of the Born and fluctuation terms of the stress-fluctuation formula and the noise
   of the stress autocorrelation, so the run length B needs for a resolved plateau can be projected before B is
   built.

The LAMMPS "Performance:" line of each stage gives ns/day; with 1 SU per core-hour, SUs per ns = 24 x cores /
(ns/day). The core count for A and B is the fastest one costing at most about 20 % more SUs per ns than the
cheapest (user rule, 2026-11-22). Nothing is run here and no connection is made.
"""
# molforge-home: yours. makes a real bundle for your account: reads your cluster profile (--cluster). Run it yourself; tests, examples and
# documentation scripts never do (core.home).
import argparse
import shutil
from pathlib import Path

from molforge.core.project import Project
from molforge.core.remote import bundle as rb
from molforge.core.remote.profile import ClusterProfile
from molforge.core.remote.scheduler import Resources

HEADER_END = "neigh_modify"
# measured on the cluster (stress-relaxation run, 8 cores, 4032 atoms): 0.75 h/ns plain MD, 0.92 h/ns with exchange
H_PER_NS_8, H_PER_NS_8_X = 0.75, 0.92
SETUP_MIN = 2.0          # module load, lmp -h, PPPM set-up: about two minutes of a job's wall time


def header(src: Path) -> str:
    """The force-field block of the stress-relaxation input (units ... neigh_modify), reading equil.data."""
    lines = []
    for ln in (src / "in.protocol").read_text(encoding="utf-8").splitlines():
        if ln.startswith("read_data"):
            ln = "read_data       equil.data " + ln.split(None, 2)[2]
        lines.append(ln)
        if ln.startswith(HEADER_END):
            break
    start = next(i for i, ln in enumerate(lines) if ln.startswith("units"))
    return "\n".join(lines[start:]) + "\n"


def exchange_lines(src: Path, seed: int) -> str:
    text = (src / "in.protocol").read_text(encoding="utf-8").splitlines()
    i = next(k for k, ln in enumerate(text) if ln.startswith("molecule") and "disulfide_metathesis_pre" in ln)
    mol = text[i:i + 2]
    k = next(k for k, ln in enumerate(text) if ln.strip().startswith("react disulfide_metathesis"))
    rxn = [text[k - 1], text[k]]                       # "fix rxn all bond/react ... &" and its "react ..." line
    assert rxn[0].startswith("fix") and "bond/react" in rxn[0], rxn[0]
    old_seed = rxn[1].split(" prob ")[1].split()[1]
    rxn[1] = rxn[1].replace(f" {old_seed} ", f" {seed} ", 1)
    return "\n".join(mol + rxn) + "\n"


def protocol(src: Path, fluct: bool) -> str:
    h = header(src)
    p = [f"# MolForge pilot (plans A and B, 2026-11-22): speed per core count{' + stress-fluctuation sizes' if fluct else ''}.",
         "# Network: DGEBA + 4-aminophenyl disulfide, RESP charges, fitted C-S-S-C and aryl impropers (ff.params).",
         h,
         "timestep        1.0",
         "velocity        all create 450.0 31415 mom yes rot yes dist gaussian",
         "# ---- 1. plan A speed: NPT 450 K",
         "log             speed_npt.lammps",
         "thermo_style    custom step temp press pe density",
         "thermo          1000",
         "fix             int all npt temp 450.0 450.0 100.0 iso 1.0 1.0 1000.0",
         "run             50000",
         "unfix           int",
         "# ---- 2. plan B speed: NVT 450 K, exchange on, stress correlator",
         "log             speed_gk.lammps",
         exchange_lines(src, 27183),
         "fix             int statted_REACT nvt temp 450.0 450.0 100.0",
         "variable        sxy equal pxy",
         "variable        sxz equal pxz",
         "variable        syz equal pyz",
         "variable        n1 equal 0.5*(pxx-pyy)",
         "variable        n2 equal 0.5*(pyy-pzz)",
         "fix             gk all ave/correlate/long 5 10000 v_sxy v_sxz v_syz v_n1 v_n2 file gk_pilot.dat",
         "thermo_style    custom step temp press pe pxy pxz pyz f_rxn[1]",
         "thermo          1000",
         "run             50000",
         "unfix           gk",
         "unfix           int",
         "unfix           rxn"]
    if fluct:
        p += ["# ---- 3. stress-fluctuation sizes: NVT 450 K, exchange off, 200 ps",
              "log             fluct.lammps",
              "fix             int all nvt temp 450.0 450.0 100.0",
              "compute         vir all pressure NULL virial",
              "compute         born5 all born/matrix numdiff 1.0e-5 vir",
              "compute         born6 all born/matrix numdiff 1.0e-6 vir",
              "fix             s5 all ave/time 5 1 5 c_vir[*] c_thermo_press[*] file stress_5fs.dat",
              "fix             b5 all ave/time 100 1 100 c_born5[*] file born_1e-5.dat",
              "fix             b6 all ave/time 100 1 100 c_born6[*] file born_1e-6.dat",
              "thermo_style    custom step temp press pe vol pxx pyy pzz pxy pxz pyz",
              "thermo          1000",
              "run             200000",
              "write_data      fluct.data nocoeff nofix"]
    return "\n".join(p) + "\n"


ap = argparse.ArgumentParser()
ap.add_argument("project")
ap.add_argument("cluster")
ap.add_argument("--account", required=True, help="the allocation to charge (named in every job script)")
ap.add_argument("--cores", type=int, nargs="+", default=[8, 16, 32])
ap.add_argument("--fluct-cores", type=int, default=16)
ap.add_argument("--partition", default="single")
ap.add_argument("--source", help="the stress-relaxation job folder with equil.data (default: the first in results/)")
a = ap.parse_args()
proj = Project.create(Path(a.project), "vitrimer")
src = Path(a.source) if a.source else sorted(p for p in proj.path("results").iterdir()
                                             if (p / "equil.data").exists())[0]
prof = ClusterProfile.load(a.cluster)
stage = proj.path(".molforge", "cache", "pilot")
total = 0.0
for n in a.cores:
    fluct = n == a.fluct_cores
    d = stage / f"c{n}"
    shutil.rmtree(d, ignore_errors=True)
    d.mkdir(parents=True)
    files = {}
    for f in ("equil.data", "ff.params", "disulfide_metathesis_pre.mol", "disulfide_metathesis_post.mol",
              "disulfide_metathesis.map"):
        shutil.copy2(src / f, d / f)
        files[f] = d / f
    (d / "in.protocol").write_text(protocol(src, fluct), encoding="utf-8", newline="\n")
    files["in.protocol"] = d / "in.protocol"
    # projection: ideal scaling from the measured 8-core speed (the pilot measures the real one); Born numdiff
    # adds 24 force evaluations per 100 steps (two deltas x 12 strains) in stage 3
    ns_h = 0.05 * H_PER_NS_8 + 0.05 * H_PER_NS_8_X + (0.2 * H_PER_NS_8 * 1.24 if fluct else 0.0)
    hours = ns_h * 8 / n + SETUP_MIN / 60
    su = hours * n
    total += su
    est = (f"{su:.1f} SUs ({hours * 60:.0f} min x {n} cores; from the measured 0.75 h/ns plain and 0.92 h/ns "
           f"with exchange on 8 cores, assuming ideal scaling, which the pilot measures; 1 SU per core-hour)")
    res = Resources(partition=a.partition, nodes=1, ntasks=n, cpus_per_task=1, gpus=0, walltime_min=60,
                    account=a.account)
    b = rb.export(proj, files, prof, res, f"pilot_{n}cores", log=print, estimate=est)
    print(f"{n} cores: {b.folder}  projected {su:.1f} SUs, account {a.account}")
print(f"total projected: {total:.1f} SUs on {a.account}")
