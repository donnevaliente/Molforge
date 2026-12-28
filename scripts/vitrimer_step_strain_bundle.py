"""Usage: python scripts/vitrimer_step_strain_bundle.py PROJECT CLUSTER --account ALLOCATION --T 600
            [--strains 0.20 0.30] [--strain-on 0.30] [--hold-off-ns 10] [--hold-on-ns 10] [--ramp-ps 10]
            [--cores-off 16] [--cores-on 8] [--wall-factor 1.3] [--partition single] [--dry-run] [--smoke F]

The step-strain fallback for plan B (accepted by the user 2026-11-22; B's G(t) was shown infeasible by the pilot,
docs/phase3b.md section 8): stress relaxation above the simulated Tg (section 9), on the same three cured networks
(each replica its own network: equil.data of the stress-relaxation runs, RESP charges and the fitted terms in its
ff.params). Two jobs per network:

* **off** (exchange off, ``--cores-off``): NPT 450 K -> T in 150 ps, 350 ps NPT at T, the box set to the mean volume
  of the last 200 ps (``change_box`` isotropic), 100 ps NVT (``eqT.data``); 200 ps NVT at zero strain (the baseline
  stress); then for each strain in ``--strains``, from ``eqT.data``: a volume-conserving extension along x as a
  ``--ramp-ps`` ramp (``fix deform``), then NVT at fixed box shape for ``--hold-off-ns``.
* **on** (exchange on, ``--cores-on``): the same equilibration and baseline on its own (so the two jobs start from
  equivalent, not identical, states), the ``--strain-on`` ramp with exchange off, then NVT with disulfide exchange
  (fix bond/react, probability 1: the cap, an accelerated rate) for ``--hold-on-ns``, the S-S bonds written every
  10 ps (topological relaxation) and ``hold_on.data`` written at the end, so the hold can be continued if the
  partner changes per bond fall short of 5 (user rule, 2026-11-22).

Every hold writes a checkpoint every 1 ns of simulated time (user rule, 2026-11-23): ``ckpt_<hold>_<step>.data``,
a data file with velocities, written as ckpt.tmp and then renamed so the newest is always complete. ``continue.sh``
in the bundle resumes from the newest one (``cont_<hold>.in`` templates: the rest of that hold, then any later
stage), or extends the exchange-on hold (``--extend-ns N``). Continuations write ``*.c<step>.*`` files; the analysis
merges them (``step_strain.read_stress``, ``exchange.read_bond_dumps``: a later file replaces the stopped run's
frames from its first timestep on).

The stress tensor diagonal is averaged every 1 ps (``fix ave/time``, 100 samples 10 fs apart) into
``stress_<stage>.dat``; time 0 of a hold is the end of its ramp. Analysis: the deviatoric stress
sigma = -(Pxx - (Pyy + Pzz)/2) against time, the plateau as the mean over the last 5 ns of exchange off, checked across
the two strains against rubber elasticity sigma = G (lambda^2 - 1/lambda).

Core counts: the pilot's choice by the user's 20 % rule (16 for NVT/NPT without exchange, 8 with exchange). Charged
to ALLOCATION with an explicit #SBATCH --account line; the README shows the projection and the running total.
``--dry-run`` writes the inputs without exporting bundles or touching the ledger. ``--smoke F`` (with --dry-run)
scales every step count by F, for a local test of the input.
"""
# molforge-home: yours. makes a real bundle for your account: reads your cluster profile (--cluster). Run it yourself; tests, examples and
# documentation scripts never do (core.home).
import argparse
import json
import re
import shutil
from pathlib import Path

from molforge.core.project import Project
from molforge.core.react.exchange import BOND_DUMP_EVERY, PRODUCTION_T, RATE_LABEL
from molforge.core.remote import bundle as rb
from molforge.core.remote.profile import ClusterProfile
from molforge.core.remote.scheduler import Resources

# measured (docs/phase3b_pilot.json): ns/day at 4032 atoms
NS_DAY = {("md", 8): 28.962, ("md", 16): 48.559, ("md", 32): 75.939, ("x", 8): 22.42, ("x", 16): 33.46,
          ("x", 32): 38.92}
SETUP_MIN = 3.0
XFILES = ("disulfide_metathesis_pre.mol", "disulfide_metathesis_post.mol", "disulfide_metathesis.map")


def header(src: Path, data: str) -> str:
    lines = []
    for ln in (src / "in.protocol").read_text(encoding="utf-8").splitlines():
        if ln.startswith("read_data"):
            ln = f"read_data       {data} " + ln.split(None, 2)[2]
        lines.append(ln)
        if ln.startswith("neigh_modify"):
            break
    start = next(i for i, ln in enumerate(lines) if ln.startswith("units"))
    return "\n".join(lines[start:])


def exchange_lines(src: Path, seed: int) -> list[str]:
    text = (src / "in.protocol").read_text(encoding="utf-8").splitlines()
    i = next(k for k, ln in enumerate(text) if ln.startswith("molecule") and "disulfide_metathesis_pre" in ln)
    k = next(k for k, ln in enumerate(text) if ln.strip().startswith("react disulfide_metathesis"))
    rxn = [text[k - 1], text[k]]
    if not (rxn[0].startswith("fix") and "bond/react" in rxn[0]) or " prob 1.0 " not in rxn[1]:
        raise SystemExit(f"unexpected exchange block in {src / 'in.protocol'}: {rxn}")
    old = rxn[1].split(" prob ")[1].split()[1]
    rxn[1] = rxn[1].replace(f" {old} ", f" {seed} ", 1)
    return text[i:i + 2] + rxn


def ss_types(src: Path) -> tuple[int, int]:
    """LAMMPS atom type of GAFF2 'ss' and bond type of 'ss-ss', read from the comments of ff.params."""
    text = (src / "ff.params").read_text(encoding="utf-8")
    a = [int(m.group(1)) for m in re.finditer(r"^pair_coeff (\d+) \1 .*# ss \|", text, re.M)]
    b = [int(m.group(1)) for m in re.finditer(r"^bond_coeff (\d+) .*# ss-ss \|", text, re.M)]
    if len(a) != 1 or len(b) != 1:
        raise SystemExit(f"expected one ss atom type and one ss-ss bond type in {src / 'ff.params'}: {a}, {b}")
    return a[0], b[0]


def equilibrate(src: Path, T: float, seed: int, f: float) -> list[str]:
    n = lambda ps: max(10, int(round(ps * 100 * f)) * 10)       # steps, a multiple of 10
    avg = n(200)
    return [header(src, "equil.data"),
            "timestep        1.0",
            f"velocity        all create 450.0 {seed} mom yes rot yes dist gaussian",
            "thermo_style    custom step temp press pe density vol pxx pyy pzz",
            "thermo_modify   flush yes",
            f"thermo          {max(10, int(5000 * f))}",
            "log             heat.lammps",
            f"fix             int all npt temp 450.0 {T:g} 100.0 iso 1.0 1.0 1000.0",
            f"run             {n(150)}",
            "unfix           int",
            "reset_timestep  0",
            f"fix             int all npt temp {T:g} {T:g} 100.0 iso 1.0 1.0 1000.0",
            "variable        vbox equal vol",
            f"fix             vave all ave/time 10 {avg // 10} {n(350)} v_vbox",
            f"run             {n(350)}",
            "unfix           int",
            "variable        s equal (f_vave/vol)^(1.0/3.0)",
            "print           \"box scaled to the mean NPT volume: factor ${s}\"",
            "change_box      all x scale ${s} y scale ${s} z scale ${s} remap",
            "unfix           vave",
            f"fix             int all nvt temp {T:g} {T:g} 100.0",
            f"run             {n(100)}",
            "unfix           int",
            "write_data      eqT.data nocoeff nofix",
            "log             base.lammps",
            "reset_timestep  0",
            f"fix             int all nvt temp {T:g} {T:g} 100.0",
            "fix             sav all ave/time 10 100 1000 c_thermo_press[1] c_thermo_press[2] c_thermo_press[3] "
            "file stress_base.dat",
            f"run             {n(200)}",
            "unfix           sav",
            "unfix           int"]


def ramp(src: Path, T: float, strain: float, tag: str, ramp_ps: float, f: float) -> list[str]:
    lam = 1.0 + strain
    lat = lam ** -0.5
    return ["clear", header(src, "eqT.data"),
            "timestep        1.0",
            "thermo_style    custom step temp press pe density pxx pyy pzz",
            "thermo_modify   flush yes",
            f"thermo          {max(10, int(10000 * f))}",
            f"log             {tag}.lammps",
            "reset_timestep  0",
            f"fix             int all nvt temp {T:g} {T:g} 100.0",
            "fix             sav all ave/time 10 100 1000 c_thermo_press[1] c_thermo_press[2] c_thermo_press[3] "
            f"file stress_{tag}.dat",
            f"fix             def all deform 1 x scale {lam!r} y scale {lat!r} z scale {lat!r} remap x",
            f"run             {max(10, int(round(ramp_ps * 1000 * f)))}",
            "unfix           def"]


def hold(src: Path, a, kind: str, tag: str, seed: int, f: float, end: int, ck: int, cont: bool) -> list[str]:
    """One NVT hold at fixed box shape, from the end of its ramp (``cont`` False) or from a checkpoint (``cont`` True:
    the continuation template, with @CKPT@, @STEP@ and @END@ filled in by continue.sh). It writes a checkpoint
    (a data file with velocities) every ``ck`` steps: written as ckpt.tmp, then renamed, so the newest ckpt_*.data
    is always complete."""
    p = []
    sfx = ".c@STEP@" if cont else ""
    if cont:
        p += ["clear", header(src, "@CKPT@"), "timestep        1.0",
              "thermo_style    custom step temp press pe density pxx pyy pzz", "thermo_modify   flush yes",
              f"thermo          {max(10, int(10000 * f))}", f"log             {tag}{sfx}.lammps",
              "reset_timestep  @STEP@"]
        if kind == "off":
            p += [f"fix             int all nvt temp {a.T:g} {a.T:g} 100.0"]
        p += ["fix             sav all ave/time 10 100 1000 c_thermo_press[1] c_thermo_press[2] c_thermo_press[3] "
              f"file stress_{tag}{sfx}.dat"]
    if kind == "on":
        sat, _ = ss_types(src)
        if not cont:
            p += ["unfix           int"]
        p += [*exchange_lines(src, seed + (11 if cont else 7)),
              f"fix             int statted_REACT nvt temp {a.T:g} {a.T:g} 100.0",
              "thermo_style    custom step temp press pe density pxx pyy pzz f_rxn[1]",
              f"group           dynx type {sat}",
              "compute         dynb dynx property/local batom1 batom2 btype",
              f"dump            bdump dynx local {max(10, int(BOND_DUMP_EVERY * f))} bonds.{tag}{sfx}.dump "
              "c_dynb[1] c_dynb[2] c_dynb[3]"]
    p += ["variable        stp equal step",
          f"run             {'@END@' if cont else end} upto every {ck} \"write_data ckpt.tmp nocoeff nofix\" "
          f"\"shell mv ckpt.tmp ckpt_{tag}_${{stp}}.data\""]
    if kind == "on":
        p += ["undump          bdump",
              "thermo_style    custom step temp press pe density pxx pyy pzz"]   # drop f_rxn before the fix goes
    p += ["unfix           sav", "unfix           int"]
    if kind == "on":
        p += ["unfix           rxn", "write_data      hold_on.data nocoeff nofix"]
    else:
        p += [f"write_data      {tag}.data nocoeff nofix"]
    return p


def steps(ns: float, f: float) -> int:
    return max(10, int(round(ns * 1e6 * f)))


def off_protocol(src, a, seed, f=1.0) -> tuple[str, float, dict]:
    ramp_n = max(10, int(round(a.ramp_ps * 1000 * f)))
    end, ck = ramp_n + steps(a.hold_off_ns, f), steps(1.0, f)
    p = [f"# MolForge step strain above Tg, exchange OFF (plan B fallback, 2026-11-23): T {a.T:g} K, strains "
         f"{', '.join(f'{s:g}' for s in a.strains)} (volume-conserving extension along x, {a.ramp_ps:g} ps ramp), "
         f"NVT {a.hold_off_ns:g} ns per strain at fixed box shape, a checkpoint every 1 ns.",
         *equilibrate(src, a.T, seed, f)]
    stages, conts = [], {}
    for s in a.strains:
        tag = f"off{round(s * 100):d}"
        stages.append((tag, [*ramp(src, a.T, s, tag, a.ramp_ps, f), *hold(src, a, "off", tag, seed, f, end, ck, False)]))
    for i, (tag, lines) in enumerate(stages):
        p += lines
        rest = [ln for _, later in stages[i + 1:] for ln in later]
        conts[tag] = {"lines": hold(src, a, "off", tag, seed, f, end, ck, True) + rest, "end": end, "ck": ck,
                      "rest_ns": (len(stages) - 1 - i) * (a.ramp_ps / 1000 + a.hold_off_ns), "extendable": False}
    ns = 0.8 + len(a.strains) * (a.ramp_ps / 1000 + a.hold_off_ns)
    return "\n".join(p) + "\n", ns, conts


def on_protocol(src, a, seed, f=1.0) -> tuple[str, float, float, dict]:
    tag = f"on{round(a.strain_on * 100):d}"
    ramp_n = max(10, int(round(a.ramp_ps * 1000 * f)))
    end, ck = ramp_n + steps(a.hold_on_ns, f), steps(1.0, f)
    p = [f"# MolForge step strain above Tg, exchange ON (plan B fallback, 2026-11-23): T {a.T:g} K, strain "
         f"{a.strain_on:g} ({a.ramp_ps:g} ps ramp with exchange off), then NVT {a.hold_on_ns:g} ns with disulfide "
         f"exchange at probability 1 per encounter ({RATE_LABEL}), a checkpoint every 1 ns.",
         *equilibrate(src, a.T, seed, f),
         *ramp(src, a.T, a.strain_on, tag, a.ramp_ps, f),
         *hold(src, a, "on", tag, seed, f, end, ck, False)]
    conts = {tag: {"lines": hold(src, a, "on", tag, seed, f, end, ck, True), "end": end, "ck": ck, "rest_ns": 0.0,
                   "extendable": True}}
    return "\n".join(p) + "\n", 0.8 + a.ramp_ps / 1000, a.hold_on_ns, conts


def cont_template(tag: str, c: dict, min_per_ns: float, wall_factor: float, last: bool) -> str:
    """cont_<tag>.in: the continuation input, with the numbers continue.sh needs in its first lines."""
    head = [f"# MolForge continuation template for hold {tag}: continue.sh fills in @CKPT@, @STEP@ and @END@.",
            f"# end_step {c['end']}", f"# steps_per_ns {c['ck']}", f"# min_per_ns {min_per_ns:.3f}",
            f"# rest_min {c['rest_ns'] * min_per_ns:.1f}", f"# wall_factor {wall_factor:g}",
            f"# last {1 if last else 0}", f"# extendable {1 if c['extendable'] else 0}"]
    return "\n".join(head + c["lines"]) + "\n"


CONTINUE_SH = r"""#!/bin/bash
# Continue this MolForge job from its newest checkpoint (every hold writes ckpt_<hold>_<step>.data every 1 ns).
# Run it on the cluster, inside this job's folder:
#     bash -l continue.sh                  resume after a wall-time kill or a failure, to the planned end
#     bash -l continue.sh --extend-ns N    (exchange-on job) run the exchange hold N whole ns past its planned end
#     bash -l continue.sh --dry-run        write in.continue and job.continue.slurm only, do not submit
# The continuation charges the account named in job.slurm, writes its own logs and stress files (*.c<step>.*),
# and leaves everything already written in place.
set -e
cd "$(dirname "$0")"
ext=0; dry=0
while [ $# -gt 0 ]; do
    case "$1" in
        --extend-ns) ext="$2"; shift 2 ;;
        --dry-run) dry=1; shift ;;
        *) echo "unknown option: $1"; exit 2 ;;
    esac
done
case "$ext" in ''|*[!0-9]*) echo "--extend-ns takes a whole number of ns"; exit 2 ;; esac
f=$(ls -t ckpt_*_*.data 2>/dev/null | head -n 1 || true)
if [ -z "$f" ]; then
    echo "No checkpoint yet: the job stopped before its first hold reached 1 ns. Start it again from the beginning:"
    echo "    rm -f .molforge_jobid && bash -l submit.sh"
    exit 1
fi
b=${f%.data}; step=${b##*_}; tag=${b#ckpt_}; tag=${tag%_*}
t="cont_$tag.in"
[ -f "$t" ] || { echo "no continuation template $t"; exit 1; }
val() { sed -n "s/^# $1 //p" "$t"; }
end=$(val end_step); per=$(val steps_per_ns); last=$(val last)
if [ "$ext" != "0" ]; then
    [ "$(val extendable)" = "1" ] || { echo "--extend-ns applies to the exchange-on hold only"; exit 2; }
    end=$((end + ext * per))
fi
if [ "$step" -ge "$end" ] && [ "$last" = "1" ]; then
    echo "$f is the end of the last hold (step $end): nothing to continue. To run longer: bash -l continue.sh --extend-ns N"
    exit 1
fi
mins=$(awk -v s="$step" -v e="$end" -v p="$per" -v m="$(val min_per_ns)" -v r="$(val rest_min)" -v w="$(val wall_factor)" \
       'BEGIN { x = ((e - s) / p * m + r) * w + 15; printf "%d", (x < 60 ? 60 : x) }')
grep -q -- '-in in.protocol -log log.lammps' job.slurm || { echo "job.slurm was edited: its srun line no longer reads in.protocol"; exit 1; }
sed -e "s/@CKPT@/$f/g" -e "s/@STEP@/$step/g" -e "s/@END@/$end/g" "$t" > in.continue
sed -e "s/^#SBATCH --time=.*/#SBATCH --time=$((mins / 60)):$(printf %02d $((mins % 60))):00/" \
    -e "s/^#SBATCH --job-name=\(.*\)/#SBATCH --job-name=\1-cont/" \
    -e "s/-in in.protocol -log log.lammps/-in in.continue -log log.continue.$step.lammps/" job.slurm > job.continue.slurm
echo "Continuing hold $tag from $f (step $step) to step $end; wall time $mins min."
if [ "$dry" = "1" ]; then echo "Dry run: wrote in.continue and job.continue.slurm"; exit 0; fi
if ! type sbatch >/dev/null 2>&1; then [ -r /etc/profile ] && . /etc/profile; fi
out=$(sbatch --parsable job.continue.slurm)
id=${out%%;*}
echo "$id" > ".molforge_jobid.continue.$step"
echo "Submitted job $id. Finished when .molforge_exit is rewritten (0 means success)."
"""


def notes(kind: str, account: str, su_per_10ns: float | None) -> str:
    n = ["Checkpoints: every hold writes ckpt_<hold>_<step>.data every 1 ns of simulated time (atoms, bonds and",
         "velocities). Each is written under a temporary name and then renamed, so the newest one is always complete.",
         "A wall-time kill loses at most 1 ns.",
         "",
         "To continue after a wall-time kill or a failure inside a hold, on the cluster:",
         "",
         "    cd {remote_dir}",
         "    bash -l continue.sh",
         "",
         "It finds the newest checkpoint, writes in.continue and job.continue.slurm (same account and cores, the wall",
         "time for what is left) and submits it. Add --dry-run to see the files without submitting. If the job stopped",
         "before its first checkpoint (during the first 0.8 ns of equilibration), start it again with",
         "rm -f .molforge_jobid && bash -l submit.sh."]
    if kind == "on":
        n += ["",
              "Extension (decided after the first 10 ns are read back: fewer than 5 partner changes per S-S bond):",
              "",
              "    bash -l continue.sh --extend-ns 10",
              "",
              f"runs the exchange hold 10 ns longer from its last checkpoint: about {su_per_10ns:.1f} SUs on {account}",
              "(the pilot's 22.42 ns/day with exchange on 8 cores). MolForge records it in the allocation ledger when the",
              "results come back."]
    n += ["", "Copy the whole folder back as usual after any continuation: the analysis merges the *.c<step>.* files."]
    return "\n".join(n)


ap = argparse.ArgumentParser()
ap.add_argument("project")
ap.add_argument("cluster")
ap.add_argument("--account", required=True)
ap.add_argument("--T", type=float, required=True)
ap.add_argument("--strains", type=float, nargs="+", default=[0.20, 0.30])
ap.add_argument("--strain-on", type=float, default=0.30)
ap.add_argument("--hold-off-ns", type=float, default=10.0)
ap.add_argument("--hold-on-ns", type=float, default=10.0)
ap.add_argument("--ramp-ps", type=float, default=10.0)
ap.add_argument("--cores-off", type=int, default=16)
ap.add_argument("--cores-on", type=int, default=8)
ap.add_argument("--wall-factor", type=float, default=1.3)
ap.add_argument("--partition", default="single")
ap.add_argument("--dry-run", action="store_true")
ap.add_argument("--smoke", type=float, default=1.0)
a = ap.parse_args()
if a.smoke != 1.0 and not a.dry_run:
    raise SystemExit("--smoke only with --dry-run")
accelerated = a.T > PRODUCTION_T[1]
proj = Project.create(Path(a.project), "vitrimer")
sources = sorted(p for p in proj.path("results").iterdir()
                 if (p / "equil.data").exists() and (p / "hold_on.lammps").exists())
if len(sources) != 3:
    raise SystemExit(f"expected the three stress-relaxation networks in results/, found {len(sources)}")
prof = None if a.dry_run else ClusterProfile.load(a.cluster)
stage = proj.path(".molforge", "cache", "step_strain")
gid = None if a.dry_run else proj.create_group("step_strain", "step_strain", [9201, 9202, 9203])
label = (f"ACCELERATED TEST: {a.T:g} K is above the production range {PRODUCTION_T[0]:g}-{PRODUCTION_T[1]:g} K "
         "(user rule, 2026-11-20)" if accelerated else "production temperature")
out, total = [], 0.0
for k, src in enumerate(sources):
    seed = 9201 + k
    for kind in ("off", "on"):
        d = stage / f"r{k + 1}_{kind}"
        shutil.rmtree(d, ignore_errors=True)
        d.mkdir(parents=True, exist_ok=True)      # rmtree can leave the empty folder on Windows
        names = ("equil.data", "ff.params") + (XFILES if kind == "on" else ())
        for f in names:
            shutil.copy2(src / f, d / f)
        if kind == "off":
            text, ns, conts = off_protocol(src, a, seed, a.smoke)
            cores = a.cores_off
            hours = ns / NS_DAY[("md", cores)] * 24 + SETUP_MIN / 60
            basis = f"{ns:g} ns of NPT/NVT at the pilot's {NS_DAY[('md', cores)]:g} ns/day on {cores} cores"
            min_per_ns = 24 * 60 / NS_DAY[("md", cores)]
        else:
            text, ns_md, ns_x, conts = on_protocol(src, a, seed, a.smoke)
            cores = a.cores_on
            hours = (ns_md / NS_DAY[("md", cores)] + ns_x / NS_DAY[("x", cores)]) * 24 + SETUP_MIN / 60
            ns = ns_md + ns_x
            basis = (f"{ns_md:g} ns without exchange at {NS_DAY[('md', cores)]:g} ns/day and {ns_x:g} ns with "
                     f"exchange at {NS_DAY[('x', cores)]:g} ns/day on {cores} cores (pilot)")
            min_per_ns = 24 * 60 / NS_DAY[("x", cores)]
        (d / "in.protocol").write_text(f"# {label}\n" + text, encoding="utf-8", newline="\n")
        tags = list(conts)
        for tag, c in conts.items():
            (d / f"cont_{tag}.in").write_text(cont_template(tag, c, min_per_ns, a.wall_factor, tag == tags[-1]),
                                              encoding="utf-8", newline="\n")
        (d / "continue.sh").write_text(CONTINUE_SH, encoding="utf-8", newline="\n")
        names = names + tuple(f"cont_{t}.in" for t in tags) + ("continue.sh",)
        su = hours * cores
        total += su
        walltime = int(round(max(60, hours * a.wall_factor * 60)))
        row = {"network": src.name, "kind": kind, "ss_bond_type": ss_types(src)[1], "cores": cores, "ns": round(ns, 3), "hours": round(hours, 2),
               "SU": round(su, 1), "walltime_min": walltime, "stage": str(d)}
        if not a.dry_run:
            est = (f"{su:.1f} SUs ({hours:.1f} h x {cores} cores: {basis}, plus start-up; 1 SU per core-hour). "
                   f"Wall time requested: {walltime} min ({a.wall_factor:g} x the projection).")
            res = Resources(partition=a.partition, nodes=1, ntasks=cores, cpus_per_task=1, gpus=0,
                            walltime_min=walltime, account=a.account)
            files = {f: d / f for f in names + ("in.protocol",)}
            su10 = 10.0 / NS_DAY[("x", a.cores_on)] * 24 * a.cores_on
            b = rb.export(proj, files, prof, res, f"step_strain_{kind}", log=print, group_id=gid, replica=k + 1,
                          seed=seed, estimate=est, su=su, notes=notes(kind, a.account, su10))
            row["job"] = b.job.id
        out.append(row)
        print(f"network {k + 1} ({src.name}) {kind}: {row.get('job', d)}  {su:.1f} SUs, {walltime} min")
summary = {"group": gid, "T": a.T, "label": label, "strains_off": a.strains, "strain_on": a.strain_on,
           "hold_off_ns": a.hold_off_ns, "hold_on_ns": a.hold_on_ns, "ramp_ps": a.ramp_ps, "account": a.account,
           "jobs": out, "SU_total": round(total, 1), "dry_run": a.dry_run, "rate_kind": RATE_LABEL}
if not a.dry_run:
    proj.path("system", "step_strain").mkdir(parents=True, exist_ok=True)
    (proj.path("system", "step_strain") / f"{gid}.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
print(json.dumps({k: v for k, v in summary.items() if k != "jobs"}, indent=1))
