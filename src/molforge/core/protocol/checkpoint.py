"""Checkpoints and continuation for every hold of a property protocol (user rule 2026-11-23; ADR-0023 §3).

A ``strain_hold`` stage with ``ckpt_ns`` > 0 writes ``ckpt_<tag>_<step>.data`` every ``ckpt_ns`` (as ckpt.tmp, then
renamed, so the newest is always complete). For each such hold the bundle carries ``cont_<tag>.in``: the rest of that
hold from a checkpoint (``StrainHold.continuation``), then every later stage of the job unchanged. ``continue.sh``
finds the newest checkpoint, fills in the template, writes ``job.continue.slurm`` with the wall time for what is left,
and submits it. ``--extend-ns N`` lengthens an exchange hold; ``--dry-run`` writes the files only. An exchange
hold checkpoints every 0.1 ns, and ``retry.sh`` continues it inside the job after a lost-bond stop (2026-12-27). Tested end to end
on the DGEBA + 4-AFD step-strain jobs (docs/phase3b.md §9).
"""
from __future__ import annotations

from .property_stages import StrainHold, _tag
from .script import Protocol
from .stages import RawBlock, Stage


def stage_ns(st: Stage) -> float:
    """Simulated time of one stage in ns (0 for stages without dynamics)."""
    p = st.params
    if st.kind == "heat_equilibrate":
        return (float(p["heat_ps"]) + float(p["hold_ps"]) + float(p["nvt_ps"])) / 1000.0
    if st.kind == "cool_scan":
        return len(st.temperatures()) * float(p["ps_per_step"]) / 1000.0
    if st.kind in ("strain_hold", "creep_hold"):
        return (float(p["ramp_ps"]) / 1000.0 if st.has_ramp() else 0.0) + float(p["hold_ns"])
    if st.kind == "weld_hold":
        return float(p["hold_ns"])
    if st.kind == "uniaxial":                               # strain / rate (1/ns)
        return float(p["strain_max"]) / float(p["rate"])
    if st.kind == "strain_state":
        return 0.0 if int(p["minimise"]) else (float(p["eq_ps"]) + float(p["avg_ps"])) / 1000.0
    if st.kind == "sm_cycle":
        return float(p["strain"]) / float(p["rate"]) + sum(
            float(p[k]) for k in ("hold_ps", "cool_ps", "unload_ps", "reheat_ps", "recover_ps")) / 1000.0
    if st.kind == "noise_sample":
        return (float(p["equil_ps"]) + float(p["run_ps"])) / 1000.0
    if st.kind == "settle_produce":                         # the longest it can take: NPT to the cap, production
        return float(p["max_ns"]) + float(p["prod_ns"])
    if st.kind == "pull":                                   # strain / rate (1/ns)
        return float(p["strain_max"]) / float(p["rate"])
    if st.kind == "interaction":
        return float(p["avg_ps"]) / 1000.0
    if st.kind == "interface_slide":                        # distance / velocity: Å / (m/s × 0.01 Å/ps)
        return float(p["slide_A"]) / (float(p["v"]) * 0.01) / 1000.0
    if st.kind == "transport_produce":                      # the volume's NPT, the NVT, the production
        return (float(p["vol_ps"]) + float(p["nvt_ps"])) / 1000.0 + float(p["prod_ns"])
    if st.kind == "rnemd_produce":                          # the volume's NPT, NVT of the long box, the swaps
        return (float(p["vol_ps"]) + float(p["nvt_ps"]) + float(p["steady_ps"])) / 1000.0 + float(p["prod_ns"])
    if st.kind == "slab_produce":
        return float(p["equil_ps"]) / 1000.0 + float(p["prod_ns"])
    if st.kind == "reax_pyrolysis":
        return (float(p["ramp_ps"]) + float(p["hold_ps"])) / 1000.0
    if st.kind == "expansion_steps":                        # n_T × (equilibration + sampled window)
        return int(p["n_T"]) * (float(p["equil_ps"]) + float(p["avg_ps"])) / 1000.0
    if "steps" in p:
        return float(p["steps"]) * float(p.get("timestep", 1.0)) / 1e6
    return 0.0


def stage_kind(st: Stage) -> str:
    """``exchange`` for a hold with exchange reactions, else ``md`` (the two speeds of the cost model)."""
    ex = getattr(st, "exchange", None)
    return "exchange" if callable(ex) and ex() else "md"


# the slab's cost per atom-step against the bulk box: 1.66 measured with pppm/disp on the ethanol example (2026-12-05,
# 9,000 atoms, 4 OpenMP threads) with disp/auto's 2 x 2 x 2 dispersion grid; the documented accuracies (8 x 8 x 45)
# cost 1.11 x that (2026-12-06, 10 threads), so about 1.84; 2.0 leaves room for its FFTs over more MPI ranks
SLAB_PPPM_DISP_FACTOR = 2.0


def cost_weight(st: Stage, box_z: float | None = None) -> float:
    """The stage's cost per simulated ns relative to the starting box (1 for most stages): rNEMD's long box is
    ``n_z`` times the atoms after its first NPT; the slab is the box repeated to ``min_thickness`` with the slab's
    k-space. ``box_z``: the starting box's height (Å), from the data file."""
    import math
    p = st.params
    if st.kind == "rnemd_produce":
        total = stage_ns(st)
        first = float(p["vol_ps"]) / 1000.0
        return (first + int(p["n_z"]) * (total - first)) / total if total > 0 else 1.0
    if st.kind == "slab_produce":
        nz = max(1, math.ceil(float(p["min_thickness"]) / box_z)) if box_z else 1
        return nz * (SLAB_PPPM_DISP_FACTOR if int(p["pppm_disp"]) else 1.0)
    return 1.0


def cost_ns(p: Protocol, box_z: float | None = None) -> dict[str, float]:
    """``split_ns`` weighted by each stage's ``cost_weight``: ns at the starting box's speed that cost the same."""
    out = split_ns(p)
    for st in p.stages():
        if "md" in out and st.enabled and stage_kind(st) == "md":
            w = cost_weight(st, box_z)
            if w != 1.0:
                out["md"] += (w - 1.0) * stage_ns(st)
    return out


def split_ns(p: Protocol) -> dict[str, float]:
    """ns of the protocol per kind; an exchange hold's ramp runs without exchange."""
    if p.ctx.get("reaxff"):                   # a ReaxFF box: every stage at ReaxFF's own speed (ADR-0052 §4)
        return {"reaxff": sum(stage_ns(st) for st in p.stages() if st.enabled)}
    out = {"md": 0.0, "exchange": 0.0}
    for st in p.stages():
        if not st.enabled:
            continue
        if stage_kind(st) == "exchange" and not isinstance(st, StrainHold):   # a shape-memory cycle: all of it
            out["exchange"] += stage_ns(st)
        elif stage_kind(st) == "exchange":
            ramp = float(st.params["ramp_ps"]) / 1000.0 if st.has_ramp() else 0.0
            out["md"] += ramp
            out["exchange"] += float(st.params["hold_ns"])
        else:
            out["md"] += stage_ns(st)
    return out


def continuation_templates(p: Protocol, min_per_ns: dict[str, float], wall_factor: float) -> dict[str, str]:
    """``cont_<tag>.in`` text for every checkpointed hold of ``p``. ``min_per_ns``: wall minutes per simulated ns for
    ``md`` and ``exchange`` (from the speeds the cost used)."""
    p.to_script()                                   # puts the settings into the context
    ctx = p.ctx
    blocks = p.blocks
    holds = [k for k, b in enumerate(blocks) if isinstance(b, StrainHold) and b.enabled and b.checkpoints()]
    out = {}
    for k in holds:
        st: StrainHold = blocks[k]
        tag = _tag(st)
        later = blocks[k + 1:]
        rest_min = sum(stage_ns(b) * min_per_ns[stage_kind(b)] for b in later if isinstance(b, Stage) and b.enabled)
        lines = [f"# MolForge continuation template for hold {tag}: continue.sh fills in @CKPT@, @STEP@ and @END@.",
                 f"# end_step {st.end_step()}", f"# steps_per_ns {max(1, round(st.steps_per_ns() * float(ctx.get('time_scale', 1.0))))}",
                 f"# min_per_ns {min_per_ns[stage_kind(st)]:.3f}", f"# rest_min {rest_min:.1f}",
                 f"# wall_factor {wall_factor:g}", f"# last {1 if k == holds[-1] else 0}",
                 f"# extendable {1 if st.exchange() else 0}"]
        lines += st.continuation(ctx)
        for idx, b in enumerate(later, start=k + 2):
            lines += b.generate(idx, ctx) if not isinstance(b, RawBlock) else b.text.split("\n")
        out[tag] = "\n".join(lines) + "\n"
    return out


CONTINUE_SH = r"""#!/bin/bash
# Continue this MolForge job from its newest checkpoint (every hold writes ckpt_<hold>_<step>.data every 1 ns,
# an exchange hold every 0.1 ns).
# Run it on the cluster, inside this job's folder:
#     bash -l continue.sh                  resume after a wall-time kill or a failure, to the planned end
#     bash -l continue.sh --extend-ns N    (exchange hold) run it N whole ns past its planned end
#     bash -l continue.sh --dry-run        write in.continue and job.continue.slurm only, do not submit
# The continuation charges the account named in job.slurm, writes its own logs and output files (*.c<step>.*),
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
    echo "No checkpoint yet: the job stopped before its first hold reached its first checkpoint. Start it again:"
    echo "    rm -f .molforge_jobid && bash -l submit.sh"
    exit 1
fi
b=${f%.data}; step=${b##*_}; tag=${b#ckpt_}; tag=${tag%_*}
t="cont_$tag.in"
[ -f "$t" ] || { echo "no continuation template $t"; exit 1; }
val() { sed -n "s/^# $1 //p" "$t"; }
end=$(val end_step); per=$(val steps_per_ns); last=$(val last)
if [ "$ext" != "0" ]; then
    [ "$(val extendable)" = "1" ] || { echo "--extend-ns applies to an exchange hold only"; exit 2; }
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
out=$(sbatch --parsable job.continue.slurm 2>&1) || true
id=$(printf '%s\n' "$out" | grep -E '^[0-9]+(;[^ ]*)?$' | tail -n 1 || true)
printf '%s\n' "$out" | grep -Ev '^[0-9]+(;[^ ]*)?$' || true
if [ -z "$id" ]; then
    echo "sbatch did not accept the continuation (no job number above): nothing was submitted."
    exit 1
fi
id=${id%%;*}
echo "$id" > ".molforge_jobid.continue.$step"
echo "Submitted job $id. Finished when .molforge_exit is rewritten (0 means success)."
"""


MAX_RETRIES = 3              # retries of an exchange hold inside one job (user 2026-12-27)
RETRY_SH = r"""#!/bin/bash
# MolForge (user 2026-12-27): an exchange hold that stops on a lost bond or atom (a rare bad swap) continues inside
# the same job from its newest checkpoint, with new exchange seeds. job.slurm calls this with the number of retries
# so far; exit 0 means in.retry.<n+1> is written and is run next, anything else means the job stops as it is.
# Every retry is recorded in .molforge_retries, which the analysis reports.
cd "$(dirname "$0")"
n=${1:-0}
pat='(Bond|Angle|Dihedral|Improper) atoms? .*missing|Out of range atoms|Lost atoms'
out=""
if [ -n "${SLURM_JOB_ID:-}" ]; then
    out=$(scontrol show job "$SLURM_JOB_ID" 2>/dev/null | sed -n 's/^ *StdOut=//p' | head -n 1)
    [ -n "$out" ] && [ -f "$out" ] || out="slurm-$SLURM_JOB_ID.out"
fi
lg=$(ls -t log*.lammps 2>/dev/null | head -n 1)
errs() { { [ -f "$out" ] && cat "$out"; [ -n "$lg" ] && cat "$lg"; } 2>/dev/null | grep -E '^ERROR'; }
count=$(errs | wc -l | tr -d ' ')
seen=$(cat .molforge_retry_errors 2>/dev/null || echo 0)
echo "$count" > .molforge_retry_errors
if [ "$count" -le "$seen" ]; then echo "retry: no new LAMMPS error: not retried"; exit 1; fi
err=$(errs | tail -n 1)
printf '%s\n' "$err" | grep -Eq "$pat" || { echo "retry: not a lost bond or atom: $err"; exit 1; }
f=$(ls -t ckpt_*_*.data 2>/dev/null | head -n 1 || true)
[ -n "$f" ] || { echo "retry: no checkpoint yet: not retried"; exit 1; }
b=${f%.data}; step=${b##*_}; tag=${b#ckpt_}; tag=${tag%_*}
t="cont_$tag.in"
[ -f "$t" ] || { echo "retry: no continuation template $t"; exit 1; }
val() { sed -n "s/^# $1 //p" "$t"; }
[ "$(val extendable)" = "1" ] || { echo "retry: $f is not in an exchange hold: not retried"; exit 1; }
end=$(val end_step)
if [ "$step" -ge "$end" ] && [ "$(val last)" = "1" ]; then echo "retry: $f is the end of the last hold"; exit 1; fi
shift_by=$(( (n + 1) * 1000 ))
sed -e "s/@CKPT@/$f/g" -e "s/@STEP@/$step/g" -e "s/@END@/$end/g" "$t" |
    awk -v s="$shift_by" '{ for (i = 1; i < NF - 1; i++) if ($i == "prob" && $(i + 2) ~ /^[0-9]+$/) { $(i + 2) += s; c++ } print }
                          END { if (!c) exit 3 }' > "in.retry.$((n + 1))" || { echo "retry: no exchange seed in $t"; exit 1; }
echo "retry $((n + 1)): from $f (step $step), exchange seeds +$shift_by, after: $err" >> .molforge_retries
echo "retry $((n + 1)): continuing hold $tag from $f with new exchange seeds"
exit 0
"""


def readme_notes(extendable: bool, account: str | None, su_per_10ns: float | None) -> str:
    """The README section on checkpoints and continuation. ``{remote_dir}`` is filled in by bundle.export."""
    n = ["Checkpoints: every hold writes ckpt_<hold>_<step>.data every 1 ns of simulated time (atoms, bonds and",
         "velocities), an exchange hold every 0.1 ns. Each is written under a temporary name and then renamed, so the",
         "newest one is always complete. A wall-time kill loses at most 1 ns.",
         "",
         "To continue after a wall-time kill or a failure inside a hold, on the cluster:",
         "",
         "    cd {remote_dir}",
         "    bash -l continue.sh",
         "",
         "It finds the newest checkpoint, writes in.continue and job.continue.slurm (same account and cores, the wall",
         "time for what is left) and submits it. Add --dry-run to see the files without submitting. If the job stopped",
         "before its first checkpoint, start it again with rm -f .molforge_jobid && bash -l submit.sh."]
    if extendable:
        n += ["",
              "If an exchange hold stops on a lost bond or atom (a rare bad swap), the job continues by itself from the",
              f"newest checkpoint with new exchange seeds, up to {MAX_RETRIES} times (retry.sh; each retry is listed in",
              ".molforge_retries and reported by the analysis). The wall time includes room for them."]
    if extendable and su_per_10ns is not None:
        n += ["",
              "To run the exchange hold longer:",
              "",
              "    bash -l continue.sh --extend-ns 10",
              "",
              f"runs it 10 ns longer from its last checkpoint: about {su_per_10ns:.1f} SUs"
              + (f" on {account}." if account else "."),
              "MolForge records it in the allocation ledger when the results come back."]
    n += ["", "Copy the whole folder back as usual after any continuation: the analysis merges the *.c<step>.* files."]
    return "\n".join(n)
