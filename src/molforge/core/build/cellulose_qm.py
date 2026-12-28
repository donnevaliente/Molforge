"""The cellulose ring-bond QM job (ADR-0032; user 2026-12-05: the fit runs here, its QM checks on the cluster). A job
bundle the person runs; MolForge makes no connection.

* **Here, before export:**
  - the held cellotetraose: cut from the crystal (``cellulose.fit_oligomer``), its 24 held dihedrals at the crystal's
    values;
  - its RESP charges: the prepared file's own fit, done again from the cellulose QM bundle so the whole molecule's
    charges are known (they must give the prepared file's residue table back);
  - the cellobiose: its start geometry (the held QM optimisation made here, when there is one) and its RESP charges.
* **On the cluster** (``torsion_fit.LEVEL``, the level of the local fit):
  1. ``tetra_held``: the cellotetraose optimised with its 24 dihedrals held. Its two interior residues have no cap
     near them, so the fit on them (``cellulose.fit_ring_bonds(..., n=4)``) sees the crystal's bonding.
  2. ``bio_freq``: the cellobiose optimised freely, then analytic frequencies (``bio_freq.hess``) for MolForge's ring
     check (``ff.hessian.check``: ring bonds, angles and ring modes against QM).
* **Here, after the folder is copied back** (``import_results``): the fit on the cellotetraose, the ring check with
  GAFF2's r₀ and with the fitted ones, and a report. The prepared file changes only on request (``apply``).

The projection (``estimate``) comes from the held cellobiose optimisation measured on this PC (26.6 min on 12 cores,
9 cycles, 845 basis functions, 2026-12-05), scaled to the cellotetraose's basis by the 2.5th power, with 15 cycles for
the held cellotetraose, 40 for the free cellobiose and 30 cycles' worth for its frequencies. The range is 0.6 to 2
times that.
"""
from __future__ import annotations

import datetime as _dt
import json
import shutil
from pathlib import Path, PurePosixPath

import numpy as np

from . import cellulose as cel

LOCAL_CORE_MIN_PER_CYCLE = 26.6 * 12 / 9          # core-minutes per optimisation cycle, 845 basis functions
LOCAL_NBF = 845
SCALING = 2.5
CYCLES = {"tetra_held": 15, "bio_opt": 40, "bio_freq": 30}
RANGE = (0.6, 2.0)
MAXCORE_MB = 3000
_TZVP = {1: 6, 6: 31, 7: 31, 8: 31}                 # def2-TZVP spherical functions per element


class RingQmError(RuntimeError):
    pass


def n_tzvp(elements) -> int:
    return int(sum(_TZVP[int(z)] for z in elements))


def estimate(n_bio: int, n_tetra: int) -> tuple[float, float, float]:
    """Core-hours (projection, low, high) of the job; ``n_*`` are the molecules' def2-TZVP basis sizes."""
    per = LOCAL_CORE_MIN_PER_CYCLE
    t = per * (CYCLES["tetra_held"] * (n_tetra / LOCAL_NBF) ** SCALING
               + (CYCLES["bio_opt"] + CYCLES["bio_freq"]) * (n_bio / LOCAL_NBF) ** SCALING) / 60.0
    return t, t * RANGE[0], t * RANGE[1]


def tetra_charges(rec: dict, qm_results: Path | None, workdir: Path, log=None) -> tuple[np.ndarray, str]:
    """The cellotetraose's RESP charges, by the prepared file's own recipe (``parametrize_oligomer``) from the
    cellulose QM bundle ``qm_results`` (without it, the QM runs here). They must give the prepared residue table
    back within 1e-4 e."""
    olig, groups, _, _ = cel.fit_oligomer(rec, 4)
    table, _ = cel.parametrize_oligomer(olig, groups, "resp", workdir=workdir, log=log, qm_results=qm_results)
    worst = max(abs(table["residue"][nm]["charge"] - rec["table"]["residue"][nm]["charge"]) for nm in cel.RESIDUE)
    if worst > 1e-4:
        raise RingQmError(f"the cellotetraose's RESP charges do not give the prepared residue table back (largest "
                          f"difference {worst:.4f} e): use the QM results the prepared file was made from")
    return np.asarray(olig.atoms["charge"], float), table["charges"].get("method", "RESP")


def _xyz(path: Path, symbols, x, title: str) -> None:
    path.write_text(f"{len(symbols)}\n{title}\n" + "".join(f"{s:2s} {p[0]:16.10f} {p[1]:16.10f} {p[2]:16.10f}\n"
                                                          for s, p in zip(symbols, x)), encoding="ascii", newline="\n")


def _inputs(level: str, nprocs: int, holds) -> dict[str, str]:
    cons = "".join(f"  {{ D {a} {b} {c} {d} {v:.4f} C }}\n" for (a, b, c, d), v, _ in holds)
    head = f"%pal nprocs {nprocs} end\n%maxcore {MAXCORE_MB}\n"
    return {"tetra_held.inp": f"! {level} Opt\n{head}%geom Constraints\n{cons}end\nMaxIter 200\nend\n"
                              "* xyzfile 0 1 tetra_start.xyz\n",
            "bio_freq.inp": f"! {level} TightOpt Freq\n{head}%geom MaxIter 300 end\n* xyzfile 0 1 bio_start.xyz\n"}


JOB = """#!/bin/bash
# MolForge cellulose ring-bond QM job (ADR-0032): {level}
#   1. tetra_held: cellotetraose cut from the crystal, its 24 glycosidic, omega and hydroxyl dihedrals held
#   2. bio_freq:   cellobiose optimised freely, then analytic frequencies (bio_freq.hess)
# MolForge reads the results back (molforge cellulose-ring-import).
{header}
cd "${{{submit_dir}:-$PWD}}"
if ! type module >/dev/null 2>&1; then
    [ -r /etc/profile ] && . /etc/profile
fi
{setup}
fail() {{ echo "$2" | tee qm_error.txt; echo "$1" > .molforge_exit; exit "$1"; }}
ORCA=$(command -v orca)
[ -n "$ORCA" ] || fail 127 "orca is not on PATH after the set-up lines of this script"
if [ {nprocs} -gt 1 ] && ! command -v mpirun >/dev/null 2>&1; then
    fail 127 "ORCA runs on {nprocs} cores through OpenMPI, but mpirun is not on PATH"
fi
echo running > .molforge_status
rm -f qm_error.txt
start=$(date +%s)
run() {{   # ORCA must be called with its full path to run in parallel
    echo "$1 started $(date)" >> progress.txt
    "$ORCA" "$1.inp" > "$1.out" 2>&1
    grep -q "ORCA TERMINATED NORMALLY" "$1.out"
}}
run tetra_held || echo "the held cellotetraose optimisation failed; see tetra_held.out" >> qm_error.txt
run bio_freq || echo "the cellobiose optimisation with frequencies failed; see bio_freq.out" >> qm_error.txt
echo "finished $(date)" >> progress.txt
rc=0
[ -s qm_error.txt ] && rc=1
echo $(( $(date +%s) - start )) > .molforge_elapsed
echo "$rc" > .molforge_exit
if [ "$rc" -eq 0 ]; then echo completed > .molforge_status; else echo "failed: see qm_error.txt" > .molforge_status; fi
exit $rc
"""


def export(project, prepared: Path, profile, res, bio_charges, bio_charge_text: str, tetra_q, tetra_charge_text: str,
           bio_start: np.ndarray | None = None, log=None) -> dict:
    """The bundle in ``<project>/bundles/ringqm-<stamp>/``. ``res.account`` is required (the allocation named in
    the job script)."""
    from ..citations import level_refs, of, write_job
    from ..ff import torsion_fit as tf
    from ..ff.qmbundle import _header, setup_lines
    from ..remote import allocations
    from ..remote import bundle as rb
    from ..remote.scheduler import backend
    say = log or (lambda m: None)
    if not res.account:
        raise RingQmError("name the allocation this QM job is charged to")
    if not profile.qm_setup:
        raise RingQmError(f"profile {profile.alias} does not say how to find ORCA on the cluster (qm_setup)")
    rec = cel.load_prepared(prepared)
    tetra, _, _, t_holds = cel.fit_oligomer(rec, 4)
    bio, _, _, b_holds = cel.fit_oligomer(rec, 2)
    if len(tetra_q) != tetra.n_atoms or len(bio_charges) != bio.n_atoms:
        raise RingQmError("the charges do not match the oligomers' atoms")
    bid = "ringqm-" + _dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    root = project.root.resolve()
    folder = root / "bundles" / bid
    folder.mkdir(parents=True)
    (root / "results").mkdir(exist_ok=True)
    _xyz(folder / "tetra_start.xyz", tetra.symbols(), tetra.positions, "cellotetraose at the crystal's geometry")
    xb = bio.positions if bio_start is None else np.asarray(bio_start, float)
    _xyz(folder / "bio_start.xyz", bio.symbols(), xb, "cellobiose")
    for name, text in _inputs(tf.LEVEL, res.ntasks, t_holds).items():
        (folder / name).write_text(text, encoding="ascii", newline="\n")
    be = backend(profile.scheduler)
    header, submit_dir = _header(profile, res, bid[:64])
    (folder / be.script_name).write_text(JOB.format(level=tf.LEVEL, header=header, submit_dir=submit_dir,
                                                    setup="\n".join(setup_lines(profile.qm_setup)), nprocs=res.ntasks),
                                         encoding="utf-8", newline="\n")
    lines, queue = be.bundle_submit()
    (folder / "submit.sh").write_text(rb.SUBMIT_SH.format(submit_lines=lines, queue_cmd=queue,
                                                          submit_exe=be.submit_exe).replace("log.lammps", "progress.txt"),
                                      encoding="utf-8", newline="\n")
    nb, nt = n_tzvp(bio.elements), n_tzvp(tetra.elements)
    ch, lo, hi = estimate(nb, nt)
    su, su_lo, su_hi = (profile.su(h / res.ntasks, res.ntasks) for h in (ch, lo, hi))
    est = (f"about {su:.0f} SU ({su_lo:.0f} to {su_hi:.0f}): {ch:.0f} core-hours, about {ch / res.ntasks:.1f} h on "
           f"{res.ntasks} cores at {profile.su_per_core_hour:g} SU per core hour. From the held cellobiose measured on "
           f"this PC (26.6 min, 12 cores, 9 cycles); cellotetraose {nt} and cellobiose {nb} def2-TZVP functions")
    rdir = str(PurePosixPath(profile.workdir) / bid)
    plan = {"id": bid, "kind": "cellulose ring-bond QM", "level": tf.LEVEL, "prepared": str(Path(prepared).resolve()),
            "cif_sha256": rec["cif_sha256"], "labels": list(cel.FIT_LABELS),
            "bond_fit_at_export": (rec["table"].get("bond_fit") or {}).get("r0"),
            "tetra": {"atoms": tetra.n_atoms, "holds": [[list(q), v, nm] for q, v, nm in t_holds],
                      "charges": [float(v) for v in tetra_q], "charge_method": tetra_charge_text},
            "bio": {"atoms": bio.n_atoms, "charges": [float(v) for v in bio_charges], "charge_method": bio_charge_text,
                    "start": "the held cellobiose optimisation made here" if bio_start is not None else
                    "the crystal's geometry"},
            "cluster": profile.alias, "remote_dir": rdir, "account": res.account, "cores": res.ntasks,
            "walltime_min": res.walltime_min, "projected_su": su, "created": _dt.datetime.now().isoformat(timespec="seconds")}
    (folder / "plan.json").write_text(json.dumps(plan, indent=1), encoding="utf-8")
    cmds = rb.commands(profile, bid, folder, root / "results", rdir)
    so, _co, target = rb.ssh_target(profile)
    cmds["tail"] = (f'ssh {so} {target} "cat {rdir}/progress.txt; grep -c \'GEOMETRY OPTIMIZATION CYCLE\' '
                    f'{rdir}/tetra_held.out {rdir}/bio_freq.out"').replace("  ", " ")
    if su is not None:                                   # before README.txt: its ledger line includes this job
        allocations.record(bid, res.account, su, "cellulose ring-bond QM")
    readme = f"""MolForge cellulose ring-bond QM bundle
=====================================

Bundle:   {bid}
QM:       {tf.LEVEL}
          1. tetra_held: cellotetraose ({tetra.n_atoms} atoms) cut from the crystal, {len(t_holds)} dihedrals held at
             the crystal's values (glycosidic phi/psi, omega, hydroxyls); for the bond fit on its interior residues
          2. bio_freq:   cellobiose ({bio.n_atoms} atoms) optimised freely, then analytic frequencies; for the ring
             check (bonds, angles, ring modes) with GAFF2's and the fitted rest lengths
Request:  partition {res.partition or '(default)'}, {res.ntasks} cores, wall time {res.walltime_min} min
{rb.charge_lines(profile, res, est)}

MolForge does not connect to the cluster. Run these yourself:

1. Upload:    {cmds['mkdir']}
              {cmds['upload']}
2. Submit:    {cmds['submit']}
3. Watch:     {cmds['queue']}
              {cmds['tail']}
              finished when this prints a number (0 = success): {cmds['done']}
              if something failed: {cmds['error']}
4. Copy back: {cmds['sync']}
5. In MolForge: molforge cellulose-ring-import "{root}" {bid}
   (a report only; add --apply to keep the cellotetraose fit in the prepared file)
"""
    (folder / "README.txt").write_text(readme, encoding="utf-8", newline="\r\n" if rb._win() else "\n")
    write_job(None, folder, f"the MolForge cellulose ring-bond QM bundle {bid}",
              of(("orca5", f"the {tf.LEVEL} optimisations and frequencies of this bundle"), *level_refs(tf.LEVEL)))
    say(f"ring-bond QM bundle {bid} written to {folder}; projected {est}")
    return {"id": bid, "folder": folder, "estimate": est, "su": su, "su_range": (su_lo, su_hi), "commands": cmds}


# --------------------------------------------------------------------------- import
def _finished(out: Path) -> bool:
    return out.exists() and "ORCA TERMINATED NORMALLY" in out.read_text(errors="replace")


def _typed(rec: dict, n: int, charges, workdir: Path):
    from .. import workflow as wf
    olig, groups, res, holds = cel.fit_oligomer(rec, n)
    r = wf.parametrize(olig, "gasteiger", allow_analogs=True, workdir=workdir)
    if not r.ok:
        raise RingQmError("the oligomer could not be typed: " + "; ".join(str(i) for i in r.issues)[:400])
    olig.set_column("charge", np.asarray(charges, float))
    return olig


def import_results(project, bid: str, source: Path | None = None, apply: bool = False, log=None) -> dict:
    """Fit and check a finished ring-bond QM bundle copied back into ``results/<id>/`` (or from ``source``)."""
    from ..ff import bond_fit, hessian
    from ..ff.resp import _read_xyz
    from ..remote import allocations
    say = log or (lambda m: None)
    plan = json.loads((project.root / "bundles" / bid / "plan.json").read_text(encoding="utf-8"))
    dest = project.path("results", bid)
    if source is not None and Path(source).resolve() != dest.resolve():
        shutil.copytree(source, dest, dirs_exist_ok=True)
    if (dest / bid).is_dir() and not (dest / "tetra_held.out").exists():       # scp -r into an existing folder
        for f in (dest / bid).iterdir():
            shutil.move(str(f), dest / f.name)
    if not (dest / "tetra_held.out").exists() and not (dest / "bio_freq.out").exists():
        raise RingQmError(f"{dest} has no tetra_held.out or bio_freq.out: copy the job folder back first "
                          "(README.txt step 4)")
    rec = cel.load_prepared(plan["prepared"])
    wd = dest / "molforge_import"
    wd.mkdir(exist_ok=True)
    out = {"id": bid, "level": plan["level"], "problems": [], "bond_fit_at_export": plan.get("bond_fit_at_export")}
    el = dest / ".molforge_elapsed"
    if el.exists() and el.read_text().strip().isdigit():
        out["su_actual"] = round(int(el.read_text().strip()) / 3600 * int(plan["cores"]), 2)
        allocations.set_actual(bid, out["su_actual"])
    err = dest / "qm_error.txt"
    if err.exists() and err.read_text().strip():
        out["problems"].append(err.read_text().strip())
    fit = None
    if _finished(dest / "tetra_held.out"):
        x = _read_xyz(dest / "tetra_held.xyz")
        holds = [(tuple(q), v) for q, v, _ in plan["tetra"]["holds"]]
        from ..engine.held import held_error
        worst, k = held_error(x, holds)
        if worst > 1.0:
            out["problems"].append(f"the QM cellotetraose's held dihedral {plan['tetra']['holds'][k][2]} ended "
                                   f"{worst:.2f}° from its value")
        fit = cel.fit_ring_bonds(rec, 4, x, plan["tetra"]["charges"], wd / "tetra_fit", plan["level"],
                                 f"ORCA constrained optimisation of cellotetraose cut from the crystal, "
                                 f"{len(holds)} dihedrals held (bundle {bid})", plan["tetra"]["charge_method"],
                                 labels=plan["labels"], log=say)
        out["tetra_fit"] = fit.to_dict()
        out["tetra_fit_text"] = fit.text()
        if plan.get("bond_fit_at_export"):
            out["r0_change_from_export"] = {lb: fit.r0[lb] - plan["bond_fit_at_export"].get(lb, np.nan)
                                            for lb in fit.r0}
        say(fit.text())
    if (dest / "bio_freq.hess").exists():
        bio = _typed(rec, 2, plan["bio"]["charges"], wd / "bio_types")
        r0 = fit.r0 if fit is not None else (rec["table"].get("bond_fit") or {}).get("r0")
        checks = {"gaff2": bio}
        if r0:
            checks["fitted"] = bond_fit.with_r0(bio, r0)
        out["ring_check"] = {}
        for tag, m in checks.items():
            chk = hessian.check(m, dest / "bio_freq.hess", ["c6-c6-c6-c6"], wd / f"ring_{tag}")
            d = {"passed": chk.passed, "geometry": chk.geometry, "modes": chk.modes, "notes": chk.notes,
                 "r0": r0 if tag == "fitted" else None}
            out["ring_check"][tag] = d
            bonds = [g for g in chk.geometry if g["what"].startswith("bond")]
            say(f"ring check, {tag} r0: {'PASSED' if chk.passed else 'FAILED'}; ring bonds MM-QM "
                f"{min(g['diff'] for g in bonds):+.3f} to {max(g['diff'] for g in bonds):+.3f} Å; "
                f"{sum(m_['ok'] for m_ in chk.modes)}/{len(chk.modes)} ring modes within 10 %")
    if apply:
        if fit is None or not fit.converged:
            raise RingQmError("there is no converged cellotetraose fit to keep")
        cel.set_bond_fit(plan["prepared"], fit)
        out["applied"] = True
        say(f"the cellotetraose fit is kept in {plan['prepared']}; run the lattice check again")
    (dest / "ringqm_report.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    return out
