"""Export the expensive QM steps of RESP as a job bundle the user runs on a cluster.

Offered for large molecules (more than ``qmcost.LARGE_ATOMS`` atoms); local stays the default.
MolForge never connects: the bundle is a folder with a job script, ``submit.sh`` and ``README.txt``,
exactly like a LAMMPS job bundle (``core.remote.bundle``).

What runs where:

* **Here, before export:** the deterministic xtb conformer search and the choice of candidates
  (``resp.hf_candidates``). Their geometries go into the bundle as ``cand_<label>.xyz``.
* **On the cluster:** HF/6-31G* single points on all candidates, then full HF/6-31G* optimisation
  of the best 2–4 by single-point energy. The job script applies the same rule as
  ``resp.pick_for_opt``.
* **Here, after the folder is copied back:** stereochemistry check and de-duplication of the
  optimised minima, one HF/6-31G* single point on the lowest minimum (it regenerates the
  wavefunction with the local ORCA, so the result does not depend on the cluster's ORCA file
  format), the Merz–Kollman ESP and the two-stage RESP fit. ``resp.resp_orca(qm_results=...)``.

The cluster's ORCA is not something MolForge can detect without connecting, so the profile's
``qm_setup`` lines (for example ``module load orca``, or an ``export PATH=...``) are supplied by
the user and written into the job script verbatim.
"""
from __future__ import annotations

import datetime as _dt
import json
import re
import zipfile
from dataclasses import dataclass
from pathlib import Path, PurePosixPath

import numpy as np

from ..model.system import System
from . import conformers as cf
from . import qmcost, resp

JOB = """#!/bin/bash
# MolForge QM job (HF/6-31G* single points, then optimisation of the best conformers) for RESP charges.
{header}
cd "${{{submit_dir}:-$PWD}}"
if ! type module >/dev/null 2>&1; then
    [ -r /etc/profile ] && . /etc/profile      # a batch job is not always a login shell
fi
{setup}
fail() {{   # fail CODE MESSAGE: the reason goes to qm_error.txt and to the scheduler's output file
    echo "$2" | tee qm_error.txt
    echo "$1" > .molforge_exit
    exit "$1"
}}
ORCA=$(command -v orca)
[ -n "$ORCA" ] || fail 127 "orca is not on PATH after the set-up lines of this script. A set-up line must be a shell command, for example: export PATH=/path/to/orca_folder:\\$PATH (or: module load orca)."
if [ {nprocs} -gt 1 ] && ! command -v mpirun >/dev/null 2>&1; then
    fail 127 "ORCA runs on {nprocs} cores through OpenMPI, but mpirun is not on PATH: add the line that loads the OpenMPI your ORCA build needs (for example: module load openmpi/...) to the set-up lines."
fi
echo "ORCA: $ORCA; mpirun: $(command -v mpirun)"
echo running > .molforge_status
rm -f qm_error.txt
run() {{   # run BASE "KEYWORDS" XYZFILE   (ORCA must be called with its full path to run in parallel)
    {{ echo "! $2"; echo "%pal nprocs {nprocs} end"; echo "* xyzfile {net} {mult} $3"; }} > "$1.inp"
    "$ORCA" "$1.inp" > "$1.out" 2>&1
    grep -q "ORCA TERMINATED NORMALLY" "$1.out"
}}
energy() {{ grep "FINAL SINGLE POINT ENERGY" "$1" | tail -1 | awk '{{print $5}}'; }}
: > sp_energies.txt
if [ {do_sp} = 1 ]; then
    for c in {labels}; do
        if run "sp_$c" "HF 6-31G* TightSCF" "cand_$c.xyz"; then
            echo "$c $(energy "sp_$c.out")" >> sp_energies.txt
        else
            echo "single point on $c failed; see sp_$c.out" >> qm_error.txt
        fi
    done
    # the best {min_opt} always; a 3rd and 4th (up to {max_opt}) only within {window} kcal/mol of the best
    chosen=$(sort -s -g -k2 sp_energies.txt | awk -v min={min_opt} -v max={max_opt} -v win={window} \\
        'NR==1{{b=$2}} NR<=max && (NR<=min || ($2-b)*{kcal}<=win){{print $1}}')
else
    chosen="{labels}"
fi
echo $chosen > chosen.txt
: > opt_energies.txt
for c in $chosen; do
    if run "opt_$c" "HF 6-31G* TightSCF Opt" "cand_$c.xyz"; then
        echo "$c $(energy "opt_$c.out")" >> opt_energies.txt
    else
        echo "optimisation of $c failed; see opt_$c.out" >> qm_error.txt
    fi
done
rc=0
[ -s qm_error.txt ] && rc=1
[ -s opt_energies.txt ] || rc=1
echo "$rc" > .molforge_exit
exit $rc
"""


@dataclass
class QmBundle:
    id: str
    folder: Path
    zip: Path
    remote_dir: str
    estimate: qmcost.CostEstimate
    commands: dict


def _header(profile, res, name: str) -> tuple[str, str]:
    from ..remote.scheduler import backend
    be = backend(profile.scheduler)
    return "\n".join(be.qm_header(name, res)), be.workdir_var


_BARE_PATH = re.compile(r"""^(~|/)[^\s;&|<>`'"=$]*$""")


def setup_lines(lines: list[str]) -> list[str]:
    """The profile's ORCA set-up lines as shell lines. A line that is only a folder (or the path of the ``orca``
    file) is turned into the PATH and LD_LIBRARY_PATH exports ORCA needs: as written, bash would try to run the
    folder, fail, and leave orca off PATH (user report 2026-11-20)."""
    out = []
    for ln in lines:
        ln = ln.strip()
        if _BARE_PATH.match(ln):
            d = ln[:-len("/orca")] if ln.endswith("/orca") else ln.rstrip("/")
            out += [f"# MolForge: the set-up line was the folder {ln}; ORCA needs it on PATH and LD_LIBRARY_PATH",
                    f'export PATH="{d}:$PATH"', f'export LD_LIBRARY_PATH="{d}:${{LD_LIBRARY_PATH:-}}"']
        elif ln:
            out.append(ln)
    return out


def su_projection(est: qmcost.CostEstimate, cores: int) -> tuple[float, str]:
    """Projected SUs (core-hours) of a QM job and the README's line for it."""
    su = est.seconds / 3600.0 * cores
    return su, (f"{su:.1f} SUs ({est.low / 3600.0 * cores:.1f} to {est.high / 3600.0 * cores:.1f}): {cores} cores "
                f"x the estimate's {est.seconds / 3600.0:.1f} h")


def export_qm(project, s: System, profile, res, hf_window: float = resp.HF_WINDOW, max_hf: int = resp.MAX_HF,
              search_nprocs: int = 4, log=None, finish: str | None = None, plan_extra: dict | None = None,
              record: bool = True) -> QmBundle:
    """Write the QM job bundle for ``s`` into ``<project>/bundles/qm-<name>-<stamp>/``. Runs the xtb
    conformer search locally; makes no connection. ``res.ntasks`` is the number of cores ORCA uses.
    ``finish``: the README's last step (default ``molforge import-qm``); ``plan_extra``: kept in ``plan.json``.
    The README names the account and the projected SUs, which go into the SU ledger (``record``)."""
    from ..remote import bundle as rb
    from ..remote.scheduler import backend, require_account
    require_account(res, "QM bundle")                 # before the conformer search, not after it
    say = log or (lambda m: None)
    from ..remote.scheduler import names as scheduler_names
    if profile.scheduler not in scheduler_names():
        raise ValueError(f"profile {profile.alias} has no scheduler MolForge knows ({profile.scheduler!r}); choose one "
                         "in the cluster form")
    if not profile.qm_setup:
        raise ValueError(f"profile {profile.alias} does not say how to find ORCA on the cluster. Give the set-up "
                         "line(s) your cluster needs, for example \"module load orca\" or "
                         "\"export PATH=/path/to/orca:$PATH\" (MolForge cannot look this up without connecting)")
    if not profile.workdir:
        raise ValueError(f"profile {profile.alias} has no remote work directory; set it in the cluster form")
    name = re.sub(r"[^A-Za-z0-9_.-]", "_", s.name or "molecule")
    root = project.root.resolve()
    stamp = f"qm-{name}-" + _dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    bid, k = stamp, 1
    while (root / "bundles" / bid).exists() or (root / "bundles" / f"{bid}.zip").exists():
        k += 1                                    # a second bundle within the same second
        bid = f"{stamp}-{k}"
    folder = root / "bundles" / bid
    folder.mkdir(parents=True)
    (root / "results").mkdir(exist_ok=True)
    search = cf.search(s, nprocs=search_nprocs, workdir=folder / ".search", log=say)
    cands, notes = resp.hf_candidates(s, search, hf_window)
    net = int(s.atoms.get("formal_charge", np.zeros(1)).sum())
    mult = 1 if (int(s.atoms["element"].sum()) - net) % 2 == 0 else 2
    syms = s.symbols()
    for c in cands:
        body = "\n".join(f"{sym:2s} {x:16.10f} {y:16.10f} {z:16.10f}" for sym, (x, y, z) in zip(syms, c.xyz))
        (folder / f"cand_{c.label}.xyz").write_text(f"{len(syms)}\n{c.label}\n{body}\n", encoding="ascii", newline="\n")
    do_sp = len(cands) > resp.MIN_OPT
    est = qmcost.estimate(s.elements, len(cands) if do_sp else 0, min(len(cands), max_hf), res.ntasks)
    su, su_text = su_projection(est, res.ntasks)
    if est.high / 60.0 > res.walltime_min:
        say(f"the wall time asked for ({res.walltime_min} min) is below the estimate's upper end "
            f"({est.high / 60.0:.0f} min): the job may be stopped before it ends")
    elif res.walltime_min > max(4 * est.high / 60.0, 240):
        say(f"the wall time asked for ({res.walltime_min} min) is far above the estimate's upper end "
            f"({est.high / 60.0:.0f} min); the scheduler may require the allocation to cover all of it at submission")
    be = backend(profile.scheduler)
    header, submit_dir = _header(profile, res, bid[:64])
    setup = setup_lines(profile.qm_setup)
    script = JOB.format(header=header, submit_dir=submit_dir, setup="\n".join(setup), nprocs=res.ntasks,
                        net=net, mult=mult, do_sp=int(do_sp), labels=" ".join(c.label for c in cands),
                        min_opt=resp.MIN_OPT, max_opt=max_hf, window=resp.OPT_WINDOW, kcal=cf.HARTREE_KCAL)
    (folder / be.script_name).write_text(script, encoding="utf-8", newline="\n")
    lines, queue = backend(profile.scheduler).bundle_submit()
    (folder / "submit.sh").write_text(rb.SUBMIT_SH.format(submit_lines=lines, queue_cmd=queue,
                                                          submit_exe=backend(profile.scheduler).submit_exe)
                                      .replace("log.lammps", "sp_energies.txt"), encoding="utf-8", newline="\n")
    rdir = str(PurePosixPath(profile.workdir) / bid)
    cmds = rb.commands(profile, bid, folder, root / "results", rdir)
    cmds["tail"] = cmds["tail"].replace("tail -n 20 " + rdir + "/log.lammps",
                                        f"cat {rdir}/sp_energies.txt {rdir}/opt_energies.txt")
    (folder / "plan.json").write_text(json.dumps({
        "id": bid, "molecule": name, "n_atoms": int(s.n_atoms), "elements": [int(z) for z in s.elements],
        "net_charge": net, "multiplicity": mult, "hf_window": hf_window, "max_hf": max_hf,
        "candidates": [c.label for c in cands], "single_points": do_sp, "notes": notes + search.notes,
        "estimate": est.to_dict(), "su_projected": round(su, 2), "account": res.account, "cluster": profile.alias,
        "remote_dir": rdir, **(plan_extra or {})}, indent=1), encoding="utf-8")
    if record:                                        # the running total per allocation, as for LAMMPS bundles
        from ..remote import allocations
        allocations.record(bid, res.account, round(su, 2), f"RESP QM steps for {name}")
    (folder / "README.txt").write_text(_readme(profile, bid, name, res, cmds, root, rdir, be.script_name, est,
                                               len(cands), do_sp, su_text, finish),
                                       encoding="utf-8", newline="\r\n" if rb._win() else "\n")
    import shutil
    shutil.rmtree(folder / ".search", ignore_errors=True)
    from .. import citations  # citations.bib: ORCA, then its own .bibtex lists after the run
    citations.write_job(None, folder, f"the MolForge QM bundle {bid}", citations.of(
        ("orca5", "the HF/6-31G* single points of this bundle"), ("resp", "the RESP fit of these results"),
        ("xtb", "the conformer search before this bundle (GFN2-xTB)"), ("gfn2", "the conformer search")))
    zp = root / "bundles" / f"{bid}.zip"
    with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
        for f in sorted(folder.iterdir()):
            if f.is_file():
                z.write(f, f"{bid}/{f.name}")
    say(f"QM bundle written to {folder}; see README.txt. " + est.text())
    return QmBundle(bid, folder, zp, rdir, est, cmds)


def _readme(profile, bid, name, res, cmds, root, rdir, script_name, est, n_cands, do_sp, su_text=None,
            finish=None) -> str:
    from ..remote import bundle as rb
    finish = (finish or f"molforge import-qm {rb._q(root)} {bid}").replace("{bid}", bid)
    shell = ("MolForge's This PC terminal (Run › New Terminal on This PC, Ctrl+Alt+T), or a Command Prompt or "
             "PowerShell window on this PC") if rb._win() else "a terminal on this computer"
    steps = (f"HF/6-31G* single points on {n_cands} conformers, then full optimisation of the best 2 to 4"
             if do_sp else f"full HF/6-31G* optimisation of {n_cands} conformer(s)")
    return f"""MolForge QM job bundle (RESP charges for {name})
===================================================

Bundle:   {bid}
Cluster:  {profile.alias}   ({profile.user}@{profile.host}, {profile.scheduler.upper()})
Request:  partition {res.partition or '(cluster default)'}, {res.ntasks} cores, wall time {res.walltime_min} min
Runs in:  {rdir}
Work:     {steps}
Cost:     {est.text()}

{rb.charge_lines(profile, res, su_text)}

MolForge does not connect to the cluster. You run the commands below yourself, in
{shell}. Copy each one exactly as it is written.

The job script finds ORCA with these lines, which came from your cluster profile. If they are not
right for your cluster, edit them in {script_name} before you upload:

    {chr(10).join('    ' + ln for ln in setup_lines(profile.qm_setup)).strip()}

1. Upload the folder

    {cmds['mkdir']}
    {cmds['upload']}

2. Submit the job

    {cmds['submit']}

{_account_note(res, cmds)}3. Watch it

    {cmds['queue']}
    {cmds['tail']}

The job has ended when this prints a number. 0 means every step worked:

    {cmds['done']}

If something failed, this says what:

    {cmds['error']}

4. Copy the results back

    {cmds['sync']}

5. Finish the charges in MolForge (the ESP and the RESP fit run on this computer)

    {finish}
"""


def _account_note(res, cmds) -> str:
    return ""                                         # the job script always names the account (require_account)


def molecule_key(s: System) -> dict:
    """What says a QM job belongs to a molecule: its name, atom count and a hash of its elements in order."""
    import hashlib
    return {"molecule": s.name, "n_atoms": int(s.n_atoms),
            "elements_sha": hashlib.sha256(np.asarray(s.elements, np.int64).tobytes()).hexdigest()[:16]}


def belongs_to(qm: dict | None, s: System | None) -> bool:
    """The QM job's results fit ``s`` (the molecule MolForge sent: for a chain, its oligomer)."""
    if not qm or s is None:
        return False
    k = molecule_key(s)
    return all(qm.get(x) == k[x] for x in ("n_atoms", "elements_sha"))


def submit_qm(project, s: System, profile, session, res, hf_window: float = resp.HF_WINDOW, log=None):
    """RESP's QM steps for ``s`` submitted from MolForge (user 2026-12-03): the bundle is written as for an export,
    then staged as a project job (its inputs committed), uploaded and submitted with the account named. The Jobs
    page follows it like a LAMMPS job; fetching it brings back what ``read_results`` reads. Returns the Job."""
    import shutil

    from ..remote import allocations
    from ..remote import jobs as rjobs
    if not res.account:
        raise ValueError("name the allocation to charge: every job MolForge submits names its account explicitly")
    b = export_qm(project, s, profile, res, hf_window=hf_window, log=log, record=False)
    su, _ = su_projection(b.estimate, res.ntasks)
    qm = {"kind": "resp", **molecule_key(s), "hf_window": hf_window, "bundle_id": b.id,
          "estimate_s": round(b.estimate.seconds), "su_projected": round(su, 2)}
    try:
        job = rjobs.submit_folder(project, b.folder, profile, session, res, f"qm_{b.id[3:]}", {"qm": qm}, log)
    finally:
        shutil.rmtree(b.folder, ignore_errors=True)             # the job folder holds the inputs now
        b.zip.unlink(missing_ok=True)
    allocations.record(job.id, res.account, round(su, 2), f"RESP QM steps for {s.name}")
    return job


def read_results(folder: Path) -> dict:
    """``{chosen: [labels], sp: {label: Eh}, opt: {label: (Eh, xyz Å)}, errors: [str]}`` from a copied-back folder."""
    folder = Path(folder)
    inner = folder / folder.name
    if inner.is_dir() and not (folder / "plan.json").exists():
        folder = inner                                   # scp -r into an existing folder nests it once
    if not (folder / "plan.json").exists():
        raise FileNotFoundError(f"{folder} is not a MolForge QM bundle (no plan.json)")
    plan = json.loads((folder / "plan.json").read_text(encoding="utf-8"))

    def table(name: str) -> dict:
        f = folder / name
        out = {}
        if f.exists():
            for ln in f.read_text(encoding="utf-8", errors="replace").splitlines():
                w = ln.split()
                if len(w) == 2:
                    out[w[0]] = float(w[1])
        return out

    opt = {}
    for label, e in table("opt_energies.txt").items():
        xyz = folder / f"opt_{label}.xyz"
        if xyz.exists():
            opt[label] = (e, resp._read_xyz(xyz))
    err = folder / "qm_error.txt"
    errors = err.read_text(encoding="utf-8", errors="replace").splitlines() if err.exists() else []
    if not opt:
        marker = folder / ".molforge_exit"
        jid = folder / ".molforge_jobid"
        said = jid.read_text(encoding="utf-8", errors="replace").strip() if jid.exists() else ""
        from ..remote.bundle import job_number
        if said and job_number(said) is None:
            raise FileNotFoundError(f"{folder}: the job was never run. The scheduler refused it at submission, and "
                                    "a submit.sh from before 2026-12-04 kept its message as the job number: "
                                    + " ".join(said.split()))
        state = ("the job has not ended (no .molforge_exit)" if not marker.exists()
                 else "the job ended without an optimised geometry")
        raise FileNotFoundError(f"{folder}: no optimised geometries yet; {state}. " + " ".join(errors))
    return {"plan": plan, "folder": folder, "sp": table("sp_energies.txt"), "opt": opt, "errors": errors}
