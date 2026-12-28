"""Fit Term on a cluster (Phase 3c, user decisions 2026-11-25): a QM job bundle for one fit plan
(``audit.FitPlan``), run by the person, and its import. MolForge makes no connection.

* **Here, before export:**
  - the model compound (``model_compound``);
  - its GAFF2 types and RESP charges (HF/6-31G*, as for every molecule);
  - its lowest GFN2-xTB conformer as the start.

  The scanned dihedral and the 24-point grid (15° steps, two branches from the start so that no step crosses ±180°)
  are fixed here.
* **On the cluster:**
  - an optimisation with frequencies at ``torsion_fit.LEVEL`` (the ``.hess`` for the ring check);
  - then the relaxed scan as constrained optimisations, each starting from the previous point (as ``orca_scan``
    does here). ORCA's own ``%geom Scan`` is not used: its property step aborts on this PC's ORCA 6.0.1, so MolForge
    keeps one method for both places.
* **Here, after the folder is copied back:**
  - the fit (``torsion_fit.fit_scan``: carriers fitted, the others fixed);
  - the ring check (``hessian.check``);
  - a report.

  Nothing enters a type set until the person accepts it (``accept``).
"""
from __future__ import annotations

import datetime as _dt
import json
import re
import shutil
from dataclasses import asdict, dataclass
from pathlib import Path, PurePosixPath

import numpy as np

from ..model.system import System
from . import torsion_fit as tf

STEP_DEG = 15.0
NPOINTS = 24
EXPECTED_HOURS = 1.0                      # see _estimate
WALL_HOURS = 3


class FitBundleError(RuntimeError):
    pass


@dataclass
class Prepared:
    model: System                         # typed (gaff_type), RESP-charged, at its start geometry
    spec: tf.ScanSpec | None
    plan: dict
    smiles: str
    notes: list


def _grid(phi0: float) -> tuple[list[float], list[float]]:
    """Two branches from the start angle (rounded to the grid): up to +180° and down to (not including) −180°."""
    s0 = round(phi0 / STEP_DEG) * STEP_DEG
    s0 = ((s0 + 180.0) % 360.0) - 180.0 if s0 != 180.0 else 180.0
    if s0 <= -180.0 + 1e-9:                               # the grid is (-180, 180]: -180 is 180
        s0 = 180.0
    up, a = [], s0
    while a <= 180.0 + 1e-9 and len(up) < NPOINTS:
        up.append(float(a))
        a += STEP_DEG
    down, a = [], s0 - STEP_DEG
    while a > -180.0 + 1e-9 and len(up) + len(down) < NPOINTS:
        down.append(float(a))
        a -= STEP_DEG
    return up, down


def prepare(parent: System, plan, workdir: Path, log=None) -> Prepared:
    """The model compound for ``plan`` (an ``audit.FitPlan``) from the typed ``parent``, charged and at its start."""
    from .. import workflow as wf
    from . import conformers as cf
    from .model_compound import model_compound
    say = log or (lambda m: None)
    wd = Path(workdir)
    wd.mkdir(parents=True, exist_ok=True)
    first = plan.scan_label or plan.labels[0]
    kind = "improper" if plan.kind == "improper" else "dihedral"
    inst = tf.instances(parent, first, kind) or tf.instances(parent, "-".join(reversed(first.split("-"))), kind)
    if not inst:
        raise FitBundleError(f"the molecule has no {kind} of type {first}")
    mc = model_compound(parent, inst[0], plan.labels, kind, workdir=wd / "fragment")
    m = mc.system
    m.name = re.sub(r"[^A-Za-z0-9_]+", "_", f"model_{first}")[:40]
    say(f"model compound {mc.smiles} ({m.n_atoms} atoms, radius {mc.radius})")
    search = cf.search(m, workdir=wd / "xtb", log=say)
    m.atoms["position"] = np.asarray(search.conformers[0].xyz, float)
    wf.parametrize(m, "resp", allow_analogs=True, workdir=wd / "resp", log=say)
    spec = None
    if plan.kind in ("scan", "improper"):
        sl = plan.scan_label
        q = tf.instances(m, sl, kind) or [tuple(reversed(x)) for x in tf.instances(m, "-".join(reversed(sl.split("-"))),
                                                                                   kind)]
        if not q:
            raise FitBundleError(f"the model compound has no {kind} of type {sl}")
        atoms = tuple(int(a) for a in q[0])
        if kind == "dihedral":
            up, down = _grid(tf.dihedral(m.positions, *atoms))
            angles = up + down
        else:
            angles = [150.0 + 10.0 * k for k in range(7)]
        spec = tf.ScanSpec(sl, atoms, angles, tuple(plan.multiplicities), kind, tuple(plan.carriers),
                           {k: [tuple(x) for x in v] for k, v in plan.fixed.items()}, plan.fixed_source)
    return Prepared(m, spec, plan.to_dict(), mc.smiles, mc.notes + search.notes)


# --------------------------------------------------------------------------- the job
JOB = """#!/bin/bash
# MolForge Fit Term job: {what}
# Level: {level}. Optimisation with frequencies, then a relaxed scan of {npts} points (constrained optimisations,
# each from the previous point). MolForge reads the results back (molforge fit-import).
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
start=$(date +%s)
run() {{   # run BASE: ORCA must be called with its full path to run in parallel
    "$ORCA" "$1.inp" > "$1.out" 2>&1
    grep -q "ORCA TERMINATED NORMALLY" "$1.out"
}}
inp() {{   # inp BASE XYZ [CONSTRAINT]
    {{ echo "! {level} $4"; echo "%pal nprocs {nprocs} end"
       [ -n "$3" ] && printf '%%geom Constraints\\n  {{ %s C }}\\nend end\\n' "$3"
       echo "* xyzfile {net} {mult} $2"; }} > "$1.inp"
}}
inp opt start.xyz "" "TightOpt Freq"
run opt || fail 2 "the optimisation with frequencies failed; see opt.out"
: > scan_points.txt
{scan}
rc=0
[ -s qm_error.txt ] && rc=1
echo $(( $(date +%s) - start )) > .molforge_elapsed
echo "$rc" > .molforge_exit
if [ "$rc" -eq 0 ]; then echo completed > .molforge_status; else echo "failed: see qm_error.txt" > .molforge_status; fi
exit $rc
"""


def _scan_lines(spec: tf.ScanSpec) -> list[str]:
    if spec is None:
        return ["# no scan: a ring check only"]
    i, j, k, m = spec.atoms
    out = []
    first = spec.angles[0]                                # _grid: the up branch from the start, then the down branch
    branches = [[a for a in spec.angles if a >= first], [a for a in spec.angles if a < first]]
    n = 0
    for branch in branches:
        out.append("prev=opt.xyz")
        for a in branch:
            base = f"p{n:02d}"
            out += [f'inp {base} "$prev" "D {i} {j} {k} {m} {a:.4f}" Opt',
                    f'if run {base}; then prev={base}.xyz; echo "{base} {a:.4f}" >> scan_points.txt; '
                    f'else echo "scan point {a:.1f} failed; see {base}.out" >> qm_error.txt; fi']
            n += 1
    return out


def _estimate(profile, cores: int) -> tuple[float | None, float | None, str]:
    """Projected SUs. Basis: the user's wB97X-D3/def2-TZVP gradients on the cluster (31 atoms, 536 basis functions,
    about 2 min on 16 cores; the user's methacrylate DFT, 2026-11). A 14-atom model compound has about 234
    def2-TZVP functions, (234/536)^3 of that cost per gradient. Optimisation plus frequencies plus 24 constrained
    optimisations of about 10 cycles comes to well under an hour; the projection takes 1 h and the 3-h limit caps
    it."""
    exp = profile.su(EXPECTED_HOURS, cores)
    cap = profile.su(WALL_HOURS, cores)
    return exp, cap, (f"about {exp:.0f} SU ({cores} cores for about {EXPECTED_HOURS:g} h at "
                      f"{profile.su_per_core_hour:g} SU per core hour; the {WALL_HOURS}-h limit caps it at {cap:.0f} SU)")


def export(project, prep: Prepared, profile, res, log=None, level: str = tf.LEVEL, ring_labels=()) -> dict:
    """The bundle for ``prep`` in ``<project>/bundles/fit-<plan>-<stamp>/``. ``res.account`` is required.
    ``ring_labels``: ring dihedrals of the same model compound to check against the optimisation's Hessian in the
    same job. ``level``: the QM level (MolForge's ``torsion_fit.LEVEL`` unless a test asks for a cheap one)."""
    from ..build.rdkit_bridge import to_molblock
    from ..remote import allocations
    from ..remote import bundle as rb
    from ..remote.scheduler import backend
    from .charges import charge_set_of
    from .qmbundle import _header, setup_lines
    say = log or (lambda m: None)
    if not res.account:
        raise FitBundleError("name the allocation this QM job is charged to")
    if not profile.qm_setup:
        raise FitBundleError(f"profile {profile.alias} does not say how to find ORCA on the cluster (qm_setup)")
    m, spec = prep.model, prep.spec
    if spec is not None and spec.kind != "dihedral":
        raise FitBundleError("a cluster Fit Term bundle scans dihedrals; impropers are fitted here (torsion_fit)")
    slug = re.sub(r"[^A-Za-z0-9]+", "-", prep.plan["id"]).strip("-")
    bid = f"fit-{slug}-" + _dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    root = project.root.resolve()
    folder = root / "bundles" / bid
    folder.mkdir(parents=True)
    (root / "results").mkdir(exist_ok=True)
    syms = m.symbols()
    (folder / "start.xyz").write_text(f"{m.n_atoms}\n{m.name}\n" + "".join(
        f"{s:2s} {x:16.10f} {y:16.10f} {z:16.10f}\n" for s, (x, y, z) in zip(syms, m.positions)),
        encoding="ascii", newline="\n")
    net = int(round(float(m.atoms["formal_charge"].sum()))) if "formal_charge" in m.atoms else 0
    mult = 1
    header, submit_dir = _header(profile, res, bid[:64])
    be = backend(profile.scheduler)
    script = JOB.format(what=prep.plan["id"], level=level, npts=len(spec.angles) if spec else 0, header=header,
                        submit_dir=submit_dir, setup="\n".join(setup_lines(profile.qm_setup)), nprocs=res.ntasks,
                        net=net, mult=mult, scan="\n".join(_scan_lines(spec)))
    (folder / be.script_name).write_text(script, encoding="utf-8", newline="\n")
    lines, queue = backend(profile.scheduler).bundle_submit()
    (folder / "submit.sh").write_text(rb.SUBMIT_SH.format(submit_lines=lines, queue_cmd=queue,
                                                          submit_exe=backend(profile.scheduler).submit_exe)
                                      .replace("log.lammps", "scan_points.txt"), encoding="utf-8", newline="\n")
    exp, cap, est = _estimate(profile, res.ntasks)
    rdir = str(PurePosixPath(profile.workdir) / bid)
    plan = {"id": bid, "plan": prep.plan, "smiles": prep.smiles, "level": level, "ring_labels": list(ring_labels), "molblock": to_molblock(m),
            "charges": [float(q) for q in m.atoms["charge"]], "gaff_types": [str(t) for t in m.atoms["gaff_type"]],
            "charge_method": m.meta.get("charges", {}).get("method", ""),
            "charge_set": charge_set_of(m.meta.get("charges")), "spec": asdict(spec) if spec else None,
            "notes": prep.notes, "cluster": profile.alias, "remote_dir": rdir, "account": res.account,
            "cores": res.ntasks, "projected_su": exp, "created": _dt.datetime.now().isoformat(timespec="seconds")}
    (folder / "plan.json").write_text(json.dumps(plan, indent=1), encoding="utf-8")
    cmds = rb.commands(profile, bid, folder, root / "results", rdir)
    so, _co, target = rb.ssh_target(profile)
    cmds["tail"] = f'ssh {so} {target} "cat {rdir}/scan_points.txt"'.replace("  ", " ")
    if exp is not None:                                   # before README.txt: its ledger line includes this job
        allocations.record(bid, res.account, exp, f"fit {prep.plan['id']}")
    readme = f"""MolForge Fit Term bundle
========================

Plan:     {prep.plan['id']} ({', '.join(prep.plan['labels'])}){'; ring check: ' + ', '.join(ring_labels) if ring_labels else ''}
Model:    {prep.smiles} ({m.n_atoms} atoms), GAFF2 + RESP charges
QM:       {level}; optimisation with frequencies, then {len(spec.angles) if spec else 0} scan points
Request:  partition {res.partition or '(default)'}, {res.ntasks} cores, wall time {res.walltime_min} min
{rb.charge_lines(profile, res, est)}

MolForge does not connect to the cluster. Run these yourself:

1. Upload:   {cmds['mkdir']}
             {cmds['upload']}
2. Submit:   {cmds['submit']}
3. Watch:    {cmds['queue']}
             {cmds['tail']}
             finished when this prints a number (0 = success): {cmds['done']}
4. Copy back: {cmds['sync']}
5. In MolForge: molforge fit-import "{root}" {bid}
"""
    (folder / "README.txt").write_text(readme, encoding="utf-8", newline="\r\n" if rb._win() else "\n")
    from .. import citations  # citations.bib: ORCA and the level, then ORCA's own lists
    citations.write_job(None, folder, f"the MolForge Fit Term bundle {bid}", citations.of(
        ("orca5", f"the {level} scan of this bundle"), *citations.level_refs(level)))
    say(f"fit bundle {bid} written to {folder}; projected {est}")
    return {"id": bid, "folder": folder, "estimate": est, "su": exp, "cap": cap, "commands": cmds}


# --------------------------------------------------------------------------- import
def _model_from_plan(plan: dict, workdir: Path) -> System:
    from rdkit import Chem

    from ..build.rdkit_bridge import system_from_rdkit
    from .gaff import assign_gaff
    mol = Chem.MolFromMolBlock(plan["molblock"], removeHs=False)
    m = system_from_rdkit(mol, "model")
    assign_gaff(m, allow_analogs=True, workdir=workdir / "types")
    got = [str(t) for t in m.atoms["gaff_type"]]
    if got != plan["gaff_types"]:
        raise FitBundleError("the model compound no longer types as it did at export: "
                             f"{[(i, a, b) for i, (a, b) in enumerate(zip(plan['gaff_types'], got)) if a != b][:5]}")
    m.atoms["charge"] = np.array(plan["charges"], float)
    m.meta["charges"] = {"method": plan.get("charge_method") or "RESP (from the fit bundle)"}
    return m


def import_results(project, bid: str, source: Path | None = None, log=None) -> dict:
    """Fit and check a finished Fit Term bundle copied back into ``results/<id>/`` (or from ``source``)."""
    from ..remote import allocations
    from . import hessian
    from .resp import _final_energy, _read_xyz
    say = log or (lambda m: None)
    folder = project.root / "bundles" / bid
    plan = json.loads((folder / "plan.json").read_text(encoding="utf-8"))
    dest = project.path("results", bid)
    if source is not None and Path(source).resolve() != dest.resolve():
        shutil.copytree(source, dest, dirs_exist_ok=True)
    if (dest / bid).is_dir() and not (dest / "opt.out").exists():          # scp -r into an existing folder
        for f in (dest / bid).iterdir():
            shutil.move(str(f), dest / f.name)
    if not (dest / "opt.out").exists():
        raise FitBundleError(f"{dest} has no opt.out: copy the job folder back first (README.txt step 4)")
    wd = dest / "molforge_fit"
    wd.mkdir(exist_ok=True)
    m = _model_from_plan(plan, wd)
    out = {"id": bid, "plan": plan["plan"], "smiles": plan["smiles"], "level": plan["level"], "problems": []}
    el = dest / ".molforge_elapsed"
    if el.exists() and el.read_text().strip().isdigit():
        su = round(int(el.read_text().strip()) / 3600 * int(plan["cores"]), 2)
        allocations.set_actual(bid, su)
        out["su_actual"] = su
    err = dest / "qm_error.txt"
    if err.exists() and err.read_text().strip():
        out["problems"].append(err.read_text().strip())
    spec = plan.get("spec")
    if spec:
        spec = tf.ScanSpec(**{**spec, "atoms": tuple(spec["atoms"]), "multiplicities": tuple(spec["multiplicities"]),
                              "carriers": tuple(spec["carriers"]),
                              "fixed": {k: [tuple(x) for x in v] for k, v in spec["fixed"].items()}})
        pts = [ln.split() for ln in (dest / "scan_points.txt").read_text().splitlines() if ln.strip()]
        angles, energies, geoms = [], [], []
        for base, a in pts:
            x = _read_xyz(dest / f"{base}.xyz")
            got = tf.dihedral(x, *spec.atoms)
            if abs(((got - float(a)) + 180) % 360 - 180) > 1.0:
                out["problems"].append(f"{base}: the dihedral ended at {got:.2f}°, not {float(a):.1f}°: left out")
                continue
            angles.append(float(a))
            energies.append(_final_energy((dest / f"{base}.out").read_text(errors="replace")))
            geoms.append(x)
        order = np.argsort(angles)
        angles = [angles[k] for k in order]
        energies = [energies[k] for k in order]
        geoms = [geoms[k] for k in order]
        if len(angles) < 0.75 * len(spec.angles):
            raise FitBundleError(f"only {len(angles)} of {len(spec.angles)} scan points finished: not enough to fit")
        res = tf.fit_scan(m, spec, angles, energies, geoms, wd, plan["level"])
        res.charges = plan_charge_set(plan)
        out["fit"] = asdict(res)
        out["fits"] = [asdict(r) for r in tf.split_fit(res)]
        say(f"fit {res.label}: RMSE {res.rmse:.3f} kcal/mol, max error {res.max_error:.3f}; barrier QM "
            f"{res.barriers()['qm']:.2f}, MM fitted {res.barriers()['mm_fitted']:.2f}, without "
            f"{res.barriers()['mm_without_term']:.2f} kcal/mol")
    ring = list(plan.get("ring_labels") or (plan["plan"]["labels"] if plan["plan"]["kind"] == "hessian" else []))
    hess = dest / "opt.hess"
    if ring and hess.exists():
        chk = hessian.check(m, hess, ring, wd / "hessian")
        out["hessian"] = asdict(chk)
        out["checked"] = [asdict(r) for r in checked_terms(m, chk, plan, bid)]
        say(f"ring check {'PASSED' if chk.passed else 'FAILED'}: " + "; ".join(
            f"{g['what']} {g['diff']:+.3f}" for g in chk.geometry) + "; modes " + ", ".join(
            f"{r['qm']:.0f}->{r['mm']:.0f}" for r in chk.modes))
    (dest / "fit_report.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    return out


def plan_charge_set(plan: dict) -> dict:
    """The charge set of the bundle's model compound. Bundles exported before charge sets were recorded
    (2026-11-25) have only the method text; ``prepare`` has always charged the model compound with "resp", so a
    RESP text there is resp at the version current then (1, unchanged since)."""
    from .charges import charge_set
    cs = plan.get("charge_set")
    if cs and cs.get("model") and cs.get("version") is not None:
        return cs
    if str(plan.get("charge_method", "")).startswith("RESP HF/6-31G*"):
        return {**charge_set("resp"), "inferred": "from the bundle's charge method (fitbundle.prepare uses resp)"}
    return cs or {}


def checked_terms(m: System, chk, plan: dict, bid: str) -> list[tf.FitResult]:
    """One "checked" record per ring dihedral of a ring check: the analog value the check was made with, and what it
    found. Accepting them (``accept(..., ring="keep")``) keeps that value and marks it checked (user decision
    2026-11-25 for the epoxide's ring dihedrals)."""
    found = "; ".join(f"{g['what']} {g['diff']:+.3f}" for g in chk.geometry)
    modes = "; ".join(f"mode QM {r['qm']:.0f} / MM {r['mm']:.0f} cm-1 ({r['diff']:+.1%}; zeroing the checked terms moves "
                      f"it {r['terms_effect']:+.1%})" for r in chk.modes)
    source = (f"{'passed' if chk.passed else 'failed'} ring check against the {plan['level']} Hessian of {plan['smiles']} "
              f"(Fit Term bundle {bid}): {found}; {modes}")
    out = []
    for lab in chk.labels:
        row = next((r for r in m.types["dihedral"] if r.label in (lab, "-".join(reversed(lab.split("-"))))), None)
        if row is None:
            continue
        out.append(tf.FitResult(row.label, plan["level"], [], [], [], [], [tuple(row.params)], 0.0, 0.0,
                                notes=list(chk.notes), kind="dihedral", role="checked", source=source,
                                charges=plan_charge_set(plan)))
    return out


def accept(project, bid: str, ring: str | None = None) -> list[Path]:
    """Put an imported fit into the project's fits (``structures/fits/<label>.json``), the files recipes read.
    ``ring="keep"`` also records the bundle's checked ring terms: their analog values stay, marked as checked."""
    rep = json.loads(project.path("results", bid, "fit_report.json").read_text(encoding="utf-8"))
    if ring not in (None, "keep"):
        raise FitBundleError(f"ring must be 'keep' or left out, not {ring!r} (a Hessian refit is not built)")
    if ring == "keep" and not rep.get("checked"):
        raise FitBundleError(f"{bid} has no ring check to keep: re-import it (molforge fit-import) first")
    todo = list(rep.get("fits") or []) + (list(rep["checked"]) if ring == "keep" else [])
    if not todo:
        raise FitBundleError(f"{bid} has no fit to accept; for a ring check, accept with ring='keep'")
    d = project.path("structures", "fits")
    d.mkdir(parents=True, exist_ok=True)
    out = []
    for f in todo:
        f = {**f, "notes": [*f["notes"], f"accepted {_dt.date.today().isoformat()} from Fit Term bundle {bid}"]}
        p = d / f"{f['label']}.json"
        p.write_text(json.dumps(f, indent=1), encoding="utf-8")
        out.append(p)
    return out
