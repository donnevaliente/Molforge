"""Cluster bundles for sorption (ADR-0039 §5): an isotherm's points and replicas are independent one-core LAMMPS
runs (``fix gcmc`` with ``full_energy`` and molecule moves refuses more than one MPI process), packed one per core
into jobs of 32, 16 or 8 cores. Each job names its allocation (``scheduler.require_account``) and the README shows the
projected SUs. MolForge connects only when the person asks (``remote/multibundle.py``: submit-bundle, jobs --bundles,
fetch, over their own sign-in). ``import_results`` analyses the folder once it is back.
"""
from __future__ import annotations

import datetime as _dt
import json
import math
import os
import re
import shlex
import shutil
from pathlib import Path

import numpy as np

from . import analysis

SIZES = (32, 16, 8)
CHECK_EVERY_S = 30

from ..remote.guard import LOCK_SH  # noqa: E402

SUBMIT_SH = ("#!/bin/bash\n# Submit every job of this bundle (each names its account). The job numbers go in\n"
             "# .molforge_jobids, so MolForge (molforge jobs --bundles, molforge fetch) can follow them.\n"
             'cd "$(dirname "$0")"\n'
             "if ! type sbatch >/dev/null 2>&1; then [ -r /etc/profile ] && . /etc/profile; fi\n"
             + LOCK_SH +
             # a job already listed is skipped, so a submission that stopped part-way is finished, never repeated
             "for j in job_*.slurm; do\n"
             '    if [ -f .molforge_jobids ] && grep -q "^$j " .molforge_jobids; then\n'
             '        echo "$j: already submitted as job $(grep "^$j " .molforge_jobids | tail -n 1 | cut -d\' \' -f2); '
             'skipped"\n'
             "        continue\n"
             "    fi\n"
             # some clusters' sbatch prints its SU check on stdout before the number ("sbatch: lua: Submitted job N",
             # 2026-12-21): keep only the line that is the number, show the rest
             '    out=$(sbatch --parsable "$j" 2>&1) || { printf \'%s\\n\' "$out"; exit 1; }\n'
             "    id=$(printf '%s\\n' \"$out\" | grep -E '^[0-9]+(;[^ ]*)?$' | tail -n 1)\n"
             "    printf '%s\\n' \"$out\" | grep -Ev '^[0-9]+(;[^ ]*)?$'\n"
             '    if [ -z "$id" ]; then echo "$j: sbatch gave no job number (above): not submitted"; exit 1; fi\n'
             "    id=${id%%;*}\n"
             '    echo "$j $id" >> .molforge_jobids\n'
             '    echo "$j: $id"\n'
             "done\n")


class SorptionBundleError(ValueError):
    pass


def pack(n_runs: int) -> list[int]:
    """Core counts of the jobs that hold ``n_runs`` one-core runs: 32s, then the rest in as few 8-core blocks as cover
    it (16 + 8 for 24, not a 32 with 8 cores idle and charged)."""
    if n_runs <= 0:
        return []
    jobs, left = [], n_runs
    while left > 32:
        jobs.append(32)
        left -= 32
    jobs += {1: [8], 2: [16], 3: [16, 8], 4: [32]}[-(-left // 8)]
    return jobs


def serial_command(profile, res, input_file: str, cores: int = 1, log: str = "log.lammps") -> str:
    """One LAMMPS run on ``cores`` MPI ranks (one by default), as a job step that shares the allocation."""
    from ..remote.scheduler import install_for
    li = install_for(profile, res)
    lmp = [li.exe or "lmp", "-in", input_file, "-log", log]
    if li.launcher == "srun":
        launch = ["srun", *li.launcher_args, "--exact", "-n", str(cores), "-c", "1"]
    elif li.launcher == "mpirun":
        launch = ["mpirun", "-np", str(cores)]
    else:
        launch = []
    return " ".join(shlex.quote(x) for x in [*launch, *lmp])


def export(root: Path, runs: list[Path], profile, account: str, hours_per_run: float, label: str,
           partition: str = "single", margin: float = 1.5, log=None, timing: str = "a pilot here",
           importer: str = "sorption-import", kind: str = "sorption", cores_per_run: int = 1,
           run_command=None) -> dict:
    """Bundle the prepared run folders (each holding its LAMMPS input ``in.gcmc`` or ``in.widom`` and data files).

    ``hours_per_run`` is the projected wall time of the slowest run (from a pilot); each job asks for ``margin``
    times that. SUs are projected as cores × requested hours (``single`` charges per core-hour). ``kind`` names the
    bundle (its id prefix, README title and ledger entry): the solvation windows (ADR-0044) are one-core runs too.

    ``cores_per_run`` (1, 2, 4 or 8) gives each run that many cores, jobs still 8, 16 or 32 cores wide; then
    ``run_command(profile, res, run_name, cores)`` gives the run's shell line (without the ``cd``), which must
    leave ``.exit`` (ADR-0047: a gas-in-polymer MD, then its Widom runs, in one folder)."""
    from ..remote import allocations
    from ..remote import bundle as rb
    from ..remote.scheduler import Resources, backend, env_for, install_for, require_account, setup_lines
    say = log or (lambda m: None)
    res0 = Resources(partition=partition, account=account)
    require_account(res0, f"{kind} bundle")
    if not runs:
        raise SorptionBundleError("no runs to bundle")
    root = Path(root).resolve()
    bid = f"{kind}-" + _dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    folder = root / "bundles" / bid
    folder.mkdir(parents=True)
    names = []
    for r in runs:
        r = Path(r)
        dest = folder / "runs" / r.name
        shutil.copytree(r, dest, ignore=shutil.ignore_patterns("log.lammps", "samples.txt", "acceptance.txt",
                                                                "result.json", "*.out"))
        names.append(r.name)
    wall_h = max(0.25, math.ceil(hours_per_run * margin * 4) / 4)
    be = backend(profile.scheduler)
    jobs, total, k0 = [], 0.0, 0
    if cores_per_run not in (1, 2, 4, 8):
        raise SorptionBundleError(f"cores per run {cores_per_run}: 1, 2, 4 or 8")
    for j, cores in enumerate(pack(len(names) * cores_per_run)):
        per = cores // cores_per_run
        mine = names[k0:k0 + per]
        k0 += per
        res = Resources(partition=partition, ntasks=cores, walltime_min=int(round(wall_h * 60)), account=account)
        lines = ["#!/bin/bash", *be.qm_header(f"mf-{kind[:4]}-{j + 1}", res), f'cd "${{{be.workdir_var}:-$PWD}}"',
                 "if ! type module >/dev/null 2>&1; then [ -r /etc/profile ] && . /etc/profile; fi",
                 *setup_lines(env_for(profile, res), install_for(profile, res)),
                 f"# {len(mine)} {cores_per_run}-core run(s) on {cores} core(s); each writes .exit when it ends"]
        for nm in mine:
            if run_command is not None:
                lines.append(f"(cd runs/{shlex.quote(nm)} && {run_command(profile, res, nm, cores_per_run)}) &")
                continue
            inp = next(f for f in ("in.gcmc", "in.fep", "in.widom") if (folder / "runs" / nm / f).exists())
            lines.append(f"(cd runs/{shlex.quote(nm)} && {serial_command(profile, res, inp)} > lammps.out 2>&1; "
                         f"echo $? > .exit) &")
        lines += ["wait", 'echo "done: $(ls runs/*/.exit 2>/dev/null | wc -l) run(s) ended"', ""]
        name = f"job_{j + 1}.slurm"
        (folder / name).write_text("\n".join(lines), encoding="ascii", newline="\n")
        su = cores * wall_h
        total += su
        jobs.append({"job": name, "cores": cores, "runs": mine, "walltime_h": wall_h, "su_cap": su})
    (folder / "submit.sh").write_text(SUBMIT_SH, encoding="ascii", newline="\n")
    allocations.record(bid, account, total, f"{kind}: {label}")
    rdir = str(profile.workdir).rstrip("/") + "/" + bid
    cmds = rb.commands(profile, bid, folder, root / "results", rdir)
    plan = {"id": bid, "label": label, "account": account, "partition": partition, "jobs": jobs, "su": total,
            "hours_per_run": hours_per_run, "remote_dir": rdir, "cluster": profile.alias,
            "importer": importer, "kind": kind, "created": _dt.datetime.now().isoformat(timespec="seconds")}
    (folder / "plan.json").write_text(json.dumps(plan, indent=1), encoding="utf-8")
    rows = "\n".join(f"  {j['job']}: {j['cores']} cores, {len(j['runs'])} run(s), {j['walltime_h']} h -> at most "
                     f"{j['su_cap']:.1f} SU" for j in jobs)
    readme = f"""MolForge {kind} bundle: {label}
{'=' * (18 + len(kind) + len(label))}

Charged to:  allocation {account} (named in every job_*.slurm)
Partition:   {partition} (charged per core-hour)
Runs:        {len(names)} {cores_per_run}-core LAMMPS run(s), packed {cores_per_run} core(s) each
Jobs:
{rows}
Projected:   at most {total:.1f} SU in all (cores x requested hours; a job that ends early is charged less)
Timing:      the slowest run projected at {hours_per_run:.2f} h (from {timing}); each job asks for {margin:g}x that

With your cluster profile in MolForge (it signs in as you; nothing runs until you ask):

  molforge submit-bundle "{root}" {bid}
  molforge jobs "{root}" --bundles
  molforge fetch "{root}" {bid}        (copies the results back and runs molforge {importer})

Or by hand:

1. Upload:    {cmds['mkdir']}
              {cmds['upload']}
2. Submit:    {cmds['submit']}
3. Watch:     {cmds['queue']}
              each finished run leaves runs/<name>/.exit (0 = success)
4. Copy back: {cmds['sync']}
5. In MolForge: molforge {importer} "{root}" {bid}
"""
    (folder / "README.txt").write_text(readme, encoding="utf-8", newline="\r\n" if os.name == "nt" else "\n")
    say(f"{kind} bundle {bid}: {len(names)} run(s) in {len(jobs)} job(s), at most {total:.1f} SU on {account}")
    return {"id": bid, "folder": folder, "jobs": jobs, "su": total, "commands": cmds}


def import_results(root: Path, bid: str, source: Path | None = None) -> dict:
    """Analyse a returned bundle: every run folder's ``result`` from its samples and the ``meta.json`` written beside
    its input at export."""
    root = Path(root).resolve()
    src = Path(source) if source else root / "results" / bid
    if not (src / "runs").is_dir():
        nested = src / bid
        if (nested / "runs").is_dir():
            src = nested
        else:
            raise SorptionBundleError(f"no runs/ folder in {src}: copy the bundle's folder back first")
    out = {"id": bid, "runs": {}, "failed": {}}
    for d in sorted((src / "runs").iterdir()):
        meta = json.loads((d / "meta.json").read_text(encoding="utf-8")) if (d / "meta.json").exists() else {}
        code = (d / ".exit").read_text().strip() if (d / ".exit").exists() else None
        if code == "0" and (d / "samples.txt").exists():
            out["runs"][d.name] = interpret(d, meta)
            continue
        # A run stopped by the wall-time limit leaves no .exit, but its samples so far are good Monte Carlo: kept
        # when at least half the planned steps were sampled (the first quarter is dropped as equilibration anyway).
        planned = int(meta.get("steps", 0)) // max(1, int(meta.get("sample", 1)))
        got = len(analysis.read_samples(d / "samples.txt")) if (d / "samples.txt").exists() else 0
        if code is None and meta.get("kind", "gcmc") in ("gcmc", "uptake") and planned and got >= planned // 2:
            res = interpret(d, meta)
            res["truncated"] = f"stopped early (wall time?): {got} of {planned} samples analysed"
            out["runs"][d.name] = res
            continue
        out["failed"][d.name] = (f"exit {code}" if code is not None else
                                 f"did not finish (no .exit; {got} of {planned} samples)")
    (src / "sorption_results.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    return out


def interpret(d: Path, meta: dict) -> dict:
    if meta.get("kind") == "uptake":
        from .uptake import point
        return point(d)
    rows = analysis.read_samples(d / "samples.txt")
    if (d / "samples_before.txt").exists():               # a continued run: its history first
        before = analysis.read_samples(d / "samples_before.txt")
        if before.size:
            rows = np.vstack([before, rows]) if rows.size else before
    kind = meta.get("kind", "gcmc")
    if kind == "fep_window":
        raise ValueError("an FEP window of water's saturated chemical potential: read it with molforge water-mu-import")
    if kind == "gcmc":
        every = re.search(r"^run \d+ every (\d+)", (d / "in.gcmc").read_text(encoding="ascii"), re.M) \
            if (d / "in.gcmc").exists() else None
        res = analysis.point(rows, meta["T"], meta["P_bar"], meta["phi"], meta.get("gas"), meta["volume_A3"],
                             meta["framework_mass"], meta.get("cells", 1), meta.get("pore_volume_A3"),
                             every=int(every.group(1)) if every else None)
        acc = analysis.read_table(d / "acceptance.txt").ravel() if (d / "acceptance.txt").exists() else []
        if len(acc) == 8:
            res["acceptance"] = {nm: (float(acc[2 * k + 1] / acc[2 * k]) if acc[2 * k] else None)
                                 for k, nm in enumerate(("translation", "insertion", "deletion", "rotation"))}
            res["attempts"] = {nm: int(acc[2 * k]) for k, nm in
                               enumerate(("translation", "insertion", "deletion", "rotation"))}
    elif kind == "henry":
        res = analysis.henry(rows[:, 1], meta["T"], meta["framework_density"], rows[:, 2])
    else:
        w, se = analysis.boltzmann_factor(rows[:, 1], meta["T"], rows[:, 2])
        res = {"void_fraction": w, "void_fraction_se": se, "pore_volume_A3": w * meta["volume_A3"]}
    res.update({k: meta[k] for k in ("sorbate", "framework", "seed", "replica", "kspace_self_kcal", "kspace_warning") if k in meta})
    return res
