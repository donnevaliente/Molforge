"""Fitting MolForge's boron type to QM (ADR-0053, user decisions 2026-12-22): two Fit Term bundles on the cluster,
imported here into one boron parameter set.

The aryl boronic esters of Röttger et al. 2017 need, besides GAFF2's own terms (``boron.py``): the bonds b3-ca and
b3-os; the angles b3-ca-ca, ca-b3-os, os-b3-os and b3-os-c3; the torsions about the boron's bonds, ca-ca-b3-os,
c3-os-b3-ca and c3-os-b3-os; and an improper keeping the boron planar. Two model compounds (``MODELS``):

* **ring**: 2-phenyl-4-methyl-1,3,2-dioxaborolane, the pendant and crosslinker rings. Optimisation with
  frequencies (the Hessian), then a relaxed scan of the Ph–B rotation (ca-ca-b3-os).
* **open**: dimethyl phenylboronate, PhB(OMe)2: the B–O rotation outside a ring (c3-os-b3-ca with c3-os-b3-os, on
  one scan, the two types fitted together).

Each is an ordinary Fit Term bundle (``fitbundle.export``: the same job script, lock, ledger and README); its
plan records ``"boron"``. The import (``import_set``), in order:

1. bonds and angles with b3 from the ring model's Hessian at its QM minimum, by the Modified Seminario Method
   (``seminario``);
2. those bonds and angles and the improper matched to QM (``calibrate``): the same Seminario analysis of the MM
   Hessian at the MM minimum, each K scaled until MM's value equals QM's (the method's bias cancels), each r0/θ0
   shifted until the MM minimum has QM's geometry, the improper scaled until the boron's out-of-plane curvature
   matches;
3. the Ph–B torsion fitted to the ring model's scan, then the B–O torsions to the open model's scan with Ph–B fixed
   (``torsion_fit.fit_scan``: MM single points on the QM geometries);
4. steps 2–3 once more with the fitted torsions in place;
5. a ring check of the dioxaborolane against the ring model's Hessian (``hessian.check``: ring geometry and ring
   normal modes).

The result is a proposed set (``results/<ring bundle>/boron_set.json``) and a report. Nothing is used until the
person accepts it (``accept``: ``structures/fits/boron/b3.json`` in the project).
"""
from __future__ import annotations

import datetime as _dt
import json
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

from ..model.system import System
from . import boron as bo
from . import fitbundle as fb
from . import seminario as se
from . import torsion_fit as tf


class BoronFitError(RuntimeError):
    pass


@dataclass(frozen=True)
class Model:
    key: str
    smiles: str
    name: str
    scan: tuple[str, str, str, str]          # the scanned dihedral's types, in the order the atoms are found
    multiplicities: tuple[int, ...]
    carriers: tuple[str, ...]


MODELS = (
    Model("ring", "CC1COB(c2ccccc2)O1", "2-phenyl-4-methyl-1,3,2-dioxaborolane", ("ca", "ca", "b3", "os"), (2, 4),
          ("ca-ca-b3-os",)),
    Model("open", "COB(OC)c1ccccc1", "dimethyl phenylboronate", ("c3", "os", "b3", "ca"), (1, 2, 3),
          ("c3-os-b3-ca", "c3-os-b3-os")),
)
RING_LABELS = ("c3-os-b3-os",)               # the dioxaborolane's ring torsion through the boron
IMPROPER_START = (1.1, 180.0, 2)             # before the fit (GAFF2's X-X-ca-ha size); scaled in step 2
LEVEL_NOTE = "MolForge's Fit Term level (torsion_fit.LEVEL)"


def _canon(key) -> str:
    key = tuple(key)
    return "-".join(min(key, key[::-1]))


def dihedrals_of(s: System) -> list[tuple[int, int, int, int]]:
    """Every proper dihedral from the bonds (typing drops the ones it has no term for)."""
    nb = s.neighbors()
    out = []
    for j in range(s.n_atoms):
        for k in nb[j]:
            if k <= j:
                continue
            for i in nb[j]:
                if i == k:
                    continue
                for m in nb[k]:
                    if m not in (j, i):
                        out.append((i, j, k, m))
    return out


def _find(s: System, types) -> tuple[int, int, int, int]:
    gt = [str(t) for t in s.atoms["gaff_type"]]
    for q in dihedrals_of(s):
        for qq in (q, q[::-1]):
            if tuple(gt[a] for a in qq) == tuple(types):
                return tuple(int(a) for a in qq)
    raise BoronFitError(f"the model compound has no dihedral {'-'.join(types)}")


def start_set(terms=()) -> bo.BoronSet:
    """The UFF LJ, the given terms, and zeros or the start value for whatever a typing needs before the fit."""
    lj, src = bo.uff_lj()
    s = bo.BoronSet(lj=lj, lj_source=src, terms=list(terms))
    pending = "not fitted yet (placeholder during the fit)"
    for lab in ("ca-ca-b3-os", "c3-os-b3-ca", "c3-os-b3-os"):
        if s.find("dihedral", tuple(lab.split("-"))) is None:
            s.terms.append(bo.BoronTerm("dihedral", tuple(lab.split("-")), ((1, 0.0, 0.0, 1),), pending, "pending"))
    if not any(t.kind == "improper" for t in s.terms):
        s.terms.append(bo.BoronTerm("improper", ("os", "os", "b3", "ca"), IMPROPER_START, pending, "pending"))
    return s


def _replace(s: bo.BoronSet, term: bo.BoronTerm) -> None:
    old = s.find(term.kind, term.types)
    if old is not None:
        s.terms.remove(old)
    s.terms.append(term)


# --------------------------------------------------------------------------- export
def prepare(model: Model, workdir: Path, log=None) -> fb.Prepared:
    """The model compound: lowest xtb conformer, GAFF2 + b3 types, RESP charges; the scan on its dihedral."""
    from .. import workflow as wf
    from ..build.rdkit_bridge import from_smiles
    from . import conformers as cf
    say = log or (lambda m: None)
    wd = Path(workdir)
    wd.mkdir(parents=True, exist_ok=True)
    m = from_smiles(model.smiles, f"boron_{model.key}")
    search = cf.search(m, workdir=wd / "xtb", log=say)
    m.atoms["position"] = np.asarray(search.conformers[0].xyz, float)
    wf.parametrize(m, "resp", version="gaff2", workdir=wd / "resp", log=say)   # types and charges; b3 terms come later
    if "charge" not in m.atoms or not np.any(m.atoms["charge"]):
        raise BoronFitError(f"RESP gave no charges for {model.name}")
    q = _find(m, model.scan)
    up, down = fb._grid(tf.dihedral(m.positions, *q))
    spec = tf.ScanSpec(_canon(model.scan), q, up + down, model.multiplicities, "dihedral", model.carriers)
    plan = {"id": f"boron-{model.key}", "labels": list(model.carriers), "kind": "scan",
            "scan_label": _canon(model.scan), "boron": asdict(model)}
    return fb.Prepared(m, spec, plan, model.smiles, search.notes)


def export(project, profile, res, workdir: Path | None = None, log=None, level: str = tf.LEVEL) -> list[dict]:
    """Both bundles (ring first). Returns fitbundle's export records."""
    wd = Path(workdir) if workdir else project.path("structures", "boron_fit")
    out = []
    for model in MODELS:
        prep = prepare(model, wd / model.key, log)
        b = fb.export(project, prep, profile, res, log, level,
                      ring_labels=list(RING_LABELS) if model.key == "ring" else [])
        p = b["folder"] / "plan.json"
        plan = json.loads(p.read_text(encoding="utf-8"))
        plan["boron"] = asdict(model)
        p.write_text(json.dumps(plan, indent=1), encoding="utf-8")
        out.append(b)
    root = project.root
    step5 = (f'5. In MolForge, when both bundles are back: molforge boron-fit-import "{root}" {out[0]["id"]} '
             f'{out[1]["id"]}')
    for b in out:
        r = b["folder"] / "README.txt"
        r.write_text("\n".join(step5 if ln.startswith("5. In MolForge:") else ln
                               for ln in r.read_text(encoding="utf-8").splitlines()) + "\n", encoding="utf-8")
    return out


# --------------------------------------------------------------------------- import
@dataclass
class Loaded:
    bid: str
    model: Model
    plan: dict
    system: System                             # typed (b3 from the current set), charged
    dest: Path
    spec: tf.ScanSpec | None
    angles: list
    energies: list
    geoms: list
    problems: list


def _retype(m: System, gaff_types: list[str], bset: bo.BoronSet, wd: Path) -> None:
    charges = np.array(m.atoms["charge"], float)
    meta = dict(m.meta.get("charges", {}))
    bo.type_boron(m, bset=bset, workdir=wd)
    got = [str(t) for t in m.atoms["gaff_type"]]
    if got != list(gaff_types):
        raise BoronFitError("the model compound no longer types as it did at export: "
                            f"{[(i, a, b) for i, (a, b) in enumerate(zip(gaff_types, got)) if a != b][:5]}")
    m.atoms["charge"] = charges
    m.meta["charges"] = meta


def load(project, bid: str, bset: bo.BoronSet) -> Loaded:
    from rdkit import Chem

    from ..build.rdkit_bridge import system_from_rdkit
    from .resp import _final_energy, _read_xyz
    plan = json.loads((project.root / "bundles" / bid / "plan.json").read_text(encoding="utf-8"))
    if "boron" not in plan:
        raise BoronFitError(f"{bid} is not a boron fit bundle")
    model = Model(**{k: tuple(v) if isinstance(v, list) else v for k, v in plan["boron"].items()})
    dest = project.path("results", bid)
    if (dest / bid).is_dir() and not (dest / "opt.out").exists():          # scp -r into an existing folder
        for f in (dest / bid).iterdir():
            f.rename(dest / f.name)
    if not (dest / "opt.out").exists():
        raise BoronFitError(f"{dest} has no opt.out: copy the job folder back first (README.txt step 4)")
    m = system_from_rdkit(Chem.MolFromMolBlock(plan["molblock"], removeHs=False), f"boron_{model.key}")
    m.atoms["charge"] = np.array(plan["charges"], float)
    m.meta["charges"] = {"method": plan.get("charge_method") or "RESP (from the fit bundle)"}
    wd = dest / "molforge_boron"
    wd.mkdir(exist_ok=True)
    _retype(m, plan["gaff_types"], bset, wd / "types")
    problems = []
    err = dest / "qm_error.txt"
    if err.exists() and err.read_text().strip():
        problems.append(err.read_text().strip())
    spec, angles, energies, geoms = None, [], [], []
    if plan.get("spec"):
        sp = plan["spec"]
        spec = tf.ScanSpec(sp["label"], tuple(sp["atoms"]), list(sp["angles"]), tuple(sp["multiplicities"]),
                           sp["kind"], tuple(sp["carriers"]))
        for ln in (dest / "scan_points.txt").read_text().splitlines():
            if not ln.strip():
                continue
            base, a = ln.split()
            x = _read_xyz(dest / f"{base}.xyz")
            got = tf.dihedral(x, *spec.atoms)
            if abs(((got - float(a)) + 180) % 360 - 180) > 1.0:
                problems.append(f"{base}: the dihedral ended at {got:.2f}°, not {float(a):.1f}°: left out")
                continue
            angles.append(float(a))
            energies.append(_final_energy((dest / f"{base}.out").read_text(errors="replace")))
            geoms.append(x)
        order = np.argsort(angles)
        angles, energies, geoms = ([v[k] for k in order] for v in (angles, energies, geoms))
        if len(angles) < 0.75 * len(spec.angles):
            raise BoronFitError(f"{bid}: only {len(angles)} of {len(spec.angles)} scan points finished")
    return Loaded(bid, model, plan, m, dest, spec, angles, energies, geoms, problems)


def oop_curvature(H: np.ndarray, x: np.ndarray, b: int, nbrs) -> float:
    """The curvature (kcal/mol/Å²) of moving atom ``b`` alone along the normal of its three neighbours' plane."""
    p = x[list(nbrs)]
    n = np.cross(p[1] - p[0], p[2] - p[0])
    n /= np.linalg.norm(n)
    return float(n @ H[3 * b:3 * b + 3, 3 * b:3 * b + 3] @ n)


def _mm_side(ring: Loaded, bset: bo.BoronSet, wd: Path):
    """The MM minimum and Hessian of the ring model with ``bset``."""
    from . import hessian
    m = ring.system.copy()
    _retype(m, ring.plan["gaff_types"], bset, wd / "types")
    x = hessian.mm_minimum(m, wd / "min")
    return m, x, hessian.mm_hessian(m, x, wd / "hess")


def _seminario(m: System, H: np.ndarray, x: np.ndarray) -> dict[tuple[str, str], se.Constant]:
    gt = [str(t) for t in m.atoms["gaff_type"]]
    b_rows, a_rows = m.topology["bonds"]["atoms"], m.topology["angles"]["atoms"]
    return {(c.kind, c.label): c for c in se.constants(H, x, b_rows, a_rows, [_canon([gt[i] for i in r]) for r in b_rows],
                                                        [_canon([gt[i] for i in r]) for r in a_rows],
                                                        want=lambda lab: bo.BORON in lab.split("-"))}


BO_RCOND = 1e-3
MAX_SHIFT = {"bond": 0.03, "angle": 5.0}       # Å, degrees: how far r0/θ0 may move from the QM value


def calibrate(ring: Loaded, bset: bo.BoronSet, H_qm: np.ndarray, x_qm: np.ndarray, wd: Path,
              iterations: int = 8, tol: float = 0.01) -> dict:
    """Bonds, angles and the improper of b3 matched to QM through the same analysis on both sides: each constant is
    scaled until the Modified Seminario value of the MM Hessian equals the QM Hessian's (so the method's own bias,
    largest for angles at two-connected atoms, cancels), each r0/θ0 shifted until the MM minimum has QM's bond length
    or angle, and the improper's K scaled until the boron's out-of-plane curvature matches. Each r0/θ0 stays within
    MAX_SHIFT of the QM value, and a term at the cap is reported: in the ring, closure sets the angles and θ0 has little
    leverage (the 2026-12-24 fit, uncapped, pushed O-B-O's θ0 from 112.9 to 146.9° while the MM angle stayed near 111°). ``bset`` is updated in place; returns the history."""
    b = next(i for i, t in enumerate(ring.system.atoms["gaff_type"]) if str(t) == bo.BORON)
    nbrs = sorted(ring.system.neighbors()[b])
    qm = _seminario(ring.system, H_qm, x_qm)
    k_qm = oop_curvature(H_qm, x_qm, b, nbrs)
    capped: set[str] = set()
    hist = []
    for it in range(iterations):
        m, x, H = _mm_side(ring, bset, wd / f"it{it}")
        mm = _seminario(m, H, x)
        k_mm = oop_curvature(H, x, b, nbrs)
        worst = abs(k_mm / k_qm - 1.0) if k_qm > 0 else 0.0
        row = {"iteration": it, "oop": {"qm": k_qm, "mm": k_mm}}
        for key, c in qm.items():
            t = bset.find(key[0], tuple(key[1].split("-")))
            if t is None or key not in mm:
                continue
            K, x0 = t.values
            ratio = c.K / mm[key].K if mm[key].K > 0 else 1.0
            shift = c.x0 - mm[key].x0
            cap = MAX_SHIFT[key[0]]
            new_x0 = min(max(x0 + shift, c.x0 - cap), c.x0 + cap)
            if abs(new_x0 - c.x0) >= cap - 1e-9:
                capped.add(key[1])
                shift = 0.0                                   # at the cap: no further leverage counted
            worst = max(worst, abs(ratio - 1.0), abs(shift) / (0.001 if key[0] == "bond" else 0.1) * 0.01)
            t.values = (round(K * ratio, 3), round(new_x0, 5))
            row[key[1]] = {"qm_K": c.K, "mm_K": mm[key].K, "qm_x0": c.x0, "mm_x0": mm[key].x0}
        imp = next(t for t in bset.terms if t.kind == "improper")
        if k_mm > 0 and imp.values[0] > 0:
            imp.values = (round(imp.values[0] * k_qm / k_mm, 4), imp.values[1], imp.values[2])
        hist.append(row)
        if worst < tol:
            break
    return {"iterations": hist, "converged": worst < tol, "worst": worst, "capped": sorted(capped)}


def _torsions(ld: Loaded, bset: bo.BoronSet, wd: Path, fixed: dict | None = None) -> tf.FitResult:
    m = ld.system.copy()
    _retype(m, ld.plan["gaff_types"], bset, wd / "types")
    spec = tf.ScanSpec(ld.spec.label, ld.spec.atoms, ld.spec.angles, ld.spec.multiplicities, "dihedral",
                       ld.spec.carriers, fixed or {}, "fitted on the ring model's Ph-B scan" if fixed else "")
    # the open model's two B-O types rotate together (180° apart), so their columns nearly coincide: truncate the
    # near-zero singular values for the minimum-norm split instead of large cancelling terms (2026-12-24 fit:
    # V1 40 and 37 kcal/mol at rcond 1e-8)
    rc = BO_RCOND if len(ld.spec.carriers or ()) > 1 else 1e-8
    return tf.fit_scan(m, spec, ld.angles, ld.energies, ld.geoms, wd, ld.plan["level"], rcond=rc)


def _terms_of(res: tf.FitResult, lab: str, where: str) -> bo.BoronTerm:
    terms = (res.group or {res.label: res.terms}).get(lab) or res.terms
    vals = tuple((1, float(k), float(d), int(n)) for k, n, d in terms)
    return bo.BoronTerm("dihedral", tuple(lab.split("-")), vals,
                        f"fitted to the {where} (RMSE {res.rmse:.3f} kcal/mol, max {res.max_error:.3f})", "fitted")


def import_set(project, ring_bid: str, open_bid: str, log=None) -> dict:
    """The proposed boron set from both bundles (module docstring); written beside the ring bundle's results."""
    from . import hessian
    say = log or (lambda m: None)
    bset = start_set()
    ring = load(project, ring_bid, bset)
    opn = load(project, open_bid, bset)
    if ring.model.key != "ring" or opn.model.key != "open":
        raise BoronFitError("give the ring model's bundle first, then the open model's")
    wd = ring.dest / "molforge_boron"
    hfile = ring.dest / "opt.hess"
    h = hessian.read_hess(hfile)
    H, x = h["hessian"], h["xyz"]
    consts = list(_seminario(ring.system, H, x).values())
    src = (f"Modified Seminario on the {ring.plan['level']} Hessian of {ring.model.name} (bundle {ring_bid}), matched "
           "through the same analysis of the MM Hessian (calibrate)")
    for c in consts:
        _replace(bset, bo.BoronTerm(c.kind, tuple(c.label.split("-")), (round(c.K, 2), round(c.x0, 4)), src, "fitted"))
    imp0 = next(t for t in bset.terms if t.kind == "improper")
    _replace(bset, bo.BoronTerm("improper", imp0.types, imp0.values,
                                f"scaled until the boron's out-of-plane curvature matches the {ring.plan['level']} "
                                f"Hessian of {ring.model.name} (bundle {ring_bid})", "fitted"))
    report = {"ring": ring_bid, "open": open_bid, "level": ring.plan["level"],
              "seminario_qm": [asdict(c) for c in consts], "passes": [], "problems": ring.problems + opn.problems}
    for p in (1, 2):
        info = calibrate(ring, bset, H, x, wd / f"pass{p}" / "cal")
        r1 = _torsions(ring, bset, wd / f"pass{p}" / "phb")
        _replace(bset, _terms_of(r1, "ca-ca-b3-os", f"Ph-B scan of {ring.model.name} (bundle {ring_bid})"))
        fixed = {"ca-ca-b3-os": [tuple(t) for t in r1.terms]}
        r2 = _torsions(opn, bset, wd / f"pass{p}" / "bo", fixed)
        for lab in opn.model.carriers:
            _replace(bset, _terms_of(r2, lab, f"B-O scan of {opn.model.name} (bundle {open_bid})"))
        report["passes"].append({"bonded": info, "phb": asdict(r1), "bo": asdict(r2)})
        imp = next(t for t in bset.terms if t.kind == "improper")
        say(f"pass {p}: bonded terms {'converged' if info['converged'] else 'NOT converged'} "
            f"({len(info['iterations'])} iterations, worst {info['worst']:.3f}); improper K {imp.values[0]:.3f}; "
            f"Ph-B RMSE {r1.rmse:.3f}, B-O RMSE {r2.rmse:.3f} kcal/mol"
            + (f"; at the r0/θ0 cap: {', '.join(info['capped'])}" if info["capped"] else ""))
    final = ring.system.copy()
    _retype(final, ring.plan["gaff_types"], bset, wd / "final" / "types")
    chk = hessian.check(final, hfile, list(RING_LABELS), wd / "final" / "hessian")
    report["ring_check"] = asdict(chk)
    say(f"ring check {'PASSED' if chk.passed else 'FAILED'}: " + "; ".join(
        f"{g['what']} {g['diff']:+.3f}" for g in chk.geometry) + "; modes " + ", ".join(
        f"{r['qm']:.0f}->{r['mm']:.0f}" for r in chk.modes))
    bset.level = ring.plan["level"]
    bset.notes = [f"proposed {_dt.date.today().isoformat()} from boron fit bundles {ring_bid} and {open_bid}",
                  f"ring check {'passed' if chk.passed else 'FAILED'}",
                  "the open model's one B-O scan fixes only the sum of c3-os-b3-ca and c3-os-b3-os; the fit shares "
                  "it between them (the minimum-norm split, near-coincident columns truncated)",
                  f"charges: {ring.plan.get('charge_method', 'RESP')}"]
    (ring.dest / "boron_set.json").write_text(json.dumps(bo.set_to_dict(bset), indent=1), encoding="utf-8")
    (ring.dest / "boron_report.json").write_text(json.dumps(report, indent=1, default=str), encoding="utf-8")
    report["set"] = bo.set_to_dict(bset)
    report["passed"] = bool(chk.passed and report["passes"][-1]["bonded"]["converged"])
    return report


def validation_of(report_path: Path) -> dict:
    """What the fit's report says passed and failed, in a few lines (kept in the accepted set)."""
    if not Path(report_path).exists():
        return {}
    r = json.loads(Path(report_path).read_text(encoding="utf-8"))
    rc, last = r.get("ring_check") or {}, (r.get("passes") or [{}])[-1]
    bonded = last.get("bonded") or {}
    failed = []
    if rc and not rc.get("passed", True):
        geo = [f"{g['what']} {g['diff']:+.3f}" for g in rc.get("geometry", []) if not g.get("ok", True)]
        modes = [f"{m['qm']:.0f}->{m['mm']:.0f} cm-1" for m in rc.get("modes", []) if not m.get("ok", True)]
        failed.append("ring check: " + "; ".join([*(["geometry " + ", ".join(geo)] if geo else []),
                                                   *(["ring modes " + ", ".join(modes)] if modes else [])]))
    if bonded and not bonded.get("converged", True):
        failed.append(f"bonded calibration not converged (worst {bonded.get('worst', float('nan')):.3f})")
    if bonded.get("capped"):
        failed.append("r0/θ0 at the cap (0.03 Å / 5° from QM): " + ", ".join(bonded["capped"]))
    return {"passed": bool(r.get("passed")), "failed": failed,
            "rmse_kcal_mol": {k: round(float(last[k]["rmse"]), 3) for k in ("phb", "bo") if k in last},
            "report": str(Path(report_path).name)}


def accept(project, ring_bid: str) -> Path:
    """Put a proposed boron set into the project (``structures/fits/boron/b3.json``), where typing reads it."""
    src = project.path("results", ring_bid, "boron_set.json")
    if not src.exists():
        raise BoronFitError(f"{ring_bid} has no proposed boron set: import it first (molforge boron-fit-import)")
    d = project.path("structures", "fits", "boron")
    d.mkdir(parents=True, exist_ok=True)
    s = json.loads(src.read_text(encoding="utf-8"))
    s["validation"] = validation_of(project.path("results", ring_bid, "boron_report.json"))
    s["notes"] = [*s.get("notes", []), f"accepted {_dt.date.today().isoformat()} from bundle {ring_bid}"
                  + ("" if s["validation"].get("passed") else " with its checks failed (validation)")]
    out = d / "b3.json"
    out.write_text(json.dumps(s, indent=1), encoding="utf-8")
    return out
