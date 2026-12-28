"""QM labels for structures sampled from MD (Phase 5.4): the training data of a fine-tune.

A box from MD is too large for DFT, so ``sample_regions`` cuts regions (``region.cut_region``: hydrogen link atoms,
the charge that closes every valence) around centre atoms drawn at random from evenly spaced frames, with a fixed
seed. Neutral closed-shell regions are kept by default (MACE's foundation models take no charge). Each region is
then labelled with an energy and forces (an ORCA ``EnGrad`` job): here (``run_here``) or as one job bundle that works
through all of them (``export_bundle``), read back with ``import_bundle``.
"""
from __future__ import annotations

import datetime as _dt
import json
import re
import shutil
from dataclasses import asdict
from pathlib import Path, PurePosixPath

import numpy as np

from .orca import JOB, QMJob, QMJobError, orca_input
from .region import RegionError, cut_region
from .result import QMResult, read_orca

GIVE_UP = 30        # centres refused in a row from the start before sampling stops


def sample_regions(frames: list, n: int, radius: float = 4.0, seed: int = 20261128, elements=(6, 7, 8, 16),
                   neutral_only: bool = True, max_atoms: int = 120, log=None) -> list:
    """``n`` regions from ``frames`` (Systems with bonds and positions: a cured network's frames, say): frame by
    frame in turn, around a random atom of ``elements``. Regions over ``max_atoms`` atoms or (by default) charged
    ones are skipped and another centre is drawn. Returns the regions' Systems, each with ``meta['region']``."""
    say = log or (lambda m: None)
    rng = np.random.default_rng(seed)
    out, tries, refused = [], 0, 0
    while len(out) < n and tries < 20 * n:
        s = frames[len(out) % len(frames)]
        z = np.asarray(s.atoms["element"], int)
        pool = np.flatnonzero(np.isin(z, list(elements)))
        if not len(pool):
            raise QMJobError(f"no atom of elements {elements} to centre a region on")
        c = int(rng.choice(pool))
        tries += 1
        try:
            r = cut_region(s, [c], radius=radius, max_atoms=max_atoms, name=f"sample{len(out):03d}")
        except RegionError as e:
            say(f"centre {c + 1}: {e}")
            refused += 1
            if refused == GIVE_UP and not out:      # an ionic crystal, say: 1000 tries took half a minute (2026-12-26)
                raise QMJobError(f"none of {GIVE_UP} centres tried gave a region that can be cut out; the last: {e}") from e
            continue
        if neutral_only and (r.charge != 0 or r.multiplicity != 1):
            continue
        r.system.meta["region"]["frame"] = len(out) % len(frames)
        out.append(r.system)
    if len(out) < n:
        say(f"only {len(out)} of {n} regions could be cut")
    return out


def run_here(structures: list, job: QMJob, workdir: Path, log=None, cancelled=None) -> list[QMResult]:
    """Label each structure with ``job`` (an EnGrad job, typically) using this PC's ORCA."""
    from .orca import run_here as one
    say = log or (lambda m: None)
    out = []
    for k, s in enumerate(structures):
        if cancelled is not None and cancelled():
            break
        q = int(s.meta.get("region", {}).get("charge", job.charge))
        j = QMJob(**{**asdict(job), "charge": q})
        say(f"QM label {k + 1} of {len(structures)}: {s.n_atoms} atoms")
        out.append(one(j, s.symbols(), s.positions, Path(workdir) / f"s{k:03d}", s.name))
    return out


LOOP = """for d in s[0-9][0-9][0-9]; do
    ( cd "$d" && "$ORCA" job.inp > job.out 2>&1 ) || true
    grep -q "ORCA TERMINATED NORMALLY" "$d/job.out" && echo "$d" >> done.txt || echo "$d" >> failed.txt
done
[ -s failed.txt ] && rc=1 || rc=0"""


def export_bundle(project, structures: list, job: QMJob, profile, res, name: str = "labels", log=None) -> dict:
    """One job bundle that labels every structure in turn (``s000/``, ``s001/``, …). It names its allocation and
    projects its SUs from the wall time (the upper bound)."""
    from ..ff.qmbundle import _header, setup_lines
    from ..remote import allocations
    from ..remote import bundle as rb
    from ..remote.scheduler import backend
    say = log or (lambda m: None)
    if not res.account:
        raise QMJobError("name the allocation the labelling job is charged to")
    if not profile.qm_setup:
        raise QMJobError(f"profile {profile.alias} does not say how to find ORCA on the cluster")
    job.nprocs = int(res.ntasks)
    slug = re.sub(r"[^A-Za-z0-9_.-]", "_", name)[:40]
    bid = f"qml-{slug}-" + _dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    root = project.root.resolve()
    folder = root / "bundles" / bid
    folder.mkdir(parents=True)
    for k, s in enumerate(structures):
        d = folder / f"s{k:03d}"
        d.mkdir()
        q = int(s.meta.get("region", {}).get("charge", job.charge))
        (d / "job.inp").write_text(orca_input(QMJob(**{**asdict(job), "charge": q}), s.symbols(), s.positions, s.name),
                                   encoding="ascii", newline="\n")
    be = backend(profile.scheduler)
    header, submit_dir = _header(profile, res, bid[:64])
    script = JOB.format(title=f"{name}: {len(structures)} structures", what=job.describe(), header=header,
                        submit_dir=submit_dir, setup="\n".join(setup_lines(profile.qm_setup)), nprocs=res.ntasks)
    script = script.replace('"$ORCA" job.inp > job.out 2>&1        # ORCA must be called with its full path to run in '
                            'parallel\nrc=$?\ngrep -q "ORCA TERMINATED NORMALLY" job.out || { [ "$rc" -eq 0 ] && rc=1; }',
                            LOOP)
    script = script.replace('echo "failed: see job.out" > .molforge_status',
                            'echo "failed: see failed.txt" > .molforge_status')
    (folder / be.script_name).write_text(script, encoding="utf-8", newline="\n")
    lines, queue = be.bundle_submit()
    (folder / "submit.sh").write_text(rb.SUBMIT_SH.format(submit_lines=lines, queue_cmd=queue,
                                                          submit_exe=be.submit_exe).replace("log.lammps", "done.txt"),
                                      encoding="utf-8", newline="\n")
    cap = profile.su(res.walltime_min / 60.0, res.ntasks)
    est = (f"at most {cap:.1f} SU ({res.ntasks} cores for the {res.walltime_min}-min wall time at "
           f"{profile.su_per_core_hour:g} SU per core hour)")
    rdir = str(PurePosixPath(profile.workdir) / bid)
    plan = {"id": bid, "name": name, "job": asdict(job), "n": len(structures),
            "origins": [s.meta.get("region", {}) for s in structures], "cluster": profile.alias,
            "remote_dir": rdir, "account": res.account, "cores": res.ntasks, "projected_su": cap}
    (folder / "plan.json").write_text(json.dumps(plan, indent=1, default=str), encoding="utf-8")
    allocations.record(bid, res.account, cap, f"QM labels {name} ({len(structures)})")
    cmds = rb.commands(profile, bid, folder, root / "results", rdir)
    so, _co, target = rb.ssh_target(profile)
    cmds["tail"] = f'ssh {so} {target} "wc -l {rdir}/done.txt"'.replace("  ", " ")
    (folder / "README.txt").write_text(f"""MolForge QM labelling bundle
============================

Structures: {len(structures)} ({name})
Job:        {job.describe()}, one after another in a single job
Request:    partition {res.partition or '(default)'}, {res.ntasks} cores, wall time {res.walltime_min} min
{rb.charge_lines(profile, res, est)}

1. Upload:    {cmds['mkdir']}
              {cmds['upload']}
2. Submit:    {cmds['submit']}
3. Watch:     {cmds['queue']}
              {cmds['tail']}
              finished when this prints a number (0 = every structure worked): {cmds['done']}
4. Copy back: {cmds['sync']}
5. In MolForge: molforge finetune labels-import "{root}" {bid}
""", encoding="utf-8", newline="\r\n" if rb._win() else "\n")
    from .. import citations  # citations.bib: ORCA, which labels the structures
    citations.write_job(None, folder, f"the MolForge labelling bundle {bid}", citations.of(
        ("orca5", f"{job.describe()} for each structure (this bundle)"),
        *citations.level_refs(job.level_keywords())))
    say(f"labelling bundle {bid}: {len(structures)} structures; {est}")
    return {"id": bid, "folder": folder, "su": cap, "estimate": est}


def import_bundle(project, bid: str, source: Path | None = None) -> list[QMResult]:
    """Every structure of a labelling bundle copied back, read and saved as ``<project>/qm/<id>/sNNN.json``. A
    structure whose ORCA run failed is left out (and named in ``failed.txt``)."""
    dest = project.path("results", bid)
    if source is not None and Path(source).resolve() != dest.resolve():
        shutil.copytree(source, dest, dirs_exist_ok=True)
    out = []
    for d in sorted(dest.glob("s[0-9][0-9][0-9]")):
        p = d / "job.out"
        if p.exists():
            try:
                r = read_orca(p)
            except ValueError:                       # a run that crashed before ORCA wrote its output
                continue
            if r.normal:
                r.save(project.path("qm", bid, f"{d.name}.json"))
                out.append(r)
    return out
