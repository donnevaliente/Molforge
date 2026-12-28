"""Atomic partial charges (ADR-0006 amendment: ORCA CHELPG in Phase 1, RESP in Phase 2).

* ``chelpg_orca``: HF/6-31G* single point + CHELPG ESP fit in the locally installed ORCA.
  Symmetry-equivalent atoms (RDKit canonical ranks) are averaged, as RESP equivalencing does, and the
  residual is spread so the total equals the formal charge exactly. The geometry used is recorded.
* ``gasteiger``: RDKit Gasteiger–Marsili, a labelled PREVIEW only.
"""
from __future__ import annotations

import re
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from rdkit import Chem

from .. import tools
from ..build.rdkit_bridge import gasteiger_charges, rdkit_from_system
from ..model.system import System


@dataclass
class ChargeResult:
    charges: np.ndarray
    method: str
    note: str
    workdir: Path | None = None


class ChargeError(RuntimeError):
    pass


def equivalence_classes(s: System) -> np.ndarray:
    mol = rdkit_from_system(s)
    return np.array(list(Chem.CanonicalRankAtoms(mol, breakTies=False)))


def symmetrize(q: np.ndarray, classes: np.ndarray, total: float) -> np.ndarray:
    out = q.astype(float).copy()
    for c in np.unique(classes):
        m = classes == c
        out[m] = out[m].mean()
    out += (total - out.sum()) / len(out)  # exact integral net charge
    return out


def chelpg_orca(s: System, method: str = "HF", basis: str = "6-31G*", nprocs: int | None = None,
                workdir: str | Path | None = None, timeout: float = 3600) -> ChargeResult:
    from . import qmcost
    nprocs = nprocs or qmcost.nprocs_for(s.elements)
    orca = tools.orca().require()
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="molforge_orca_"))
    wd.mkdir(parents=True, exist_ok=True)
    net = int(s.atoms.get("formal_charge", np.zeros(1)).sum())
    nel = int(s.atoms["element"].sum()) - net
    mult = 1 if nel % 2 == 0 else 2
    lines = [f"! {method} {basis} CHELPG TightSCF", f"%pal nprocs {max(1, nprocs)} end", f"* xyz {net} {mult}"]
    for sym, (x, y, z) in zip(s.symbols(), s.positions):
        lines.append(f"{sym:2s} {x:14.8f} {y:14.8f} {z:14.8f}")
    lines += ["*", ""]
    (wd / "chelpg.inp").write_text("\n".join(lines), encoding="utf-8")
    # ORCA needs its own directory first on PATH for its helper executables (orca_chelpg, ...).
    r = tools.run([orca, "chelpg.inp"], cwd=wd, env={"PATH": str(orca.parent) + ";" + __import__("os").environ["PATH"]},
                  timeout=timeout)
    out = r.stdout
    (wd / "chelpg.out").write_text(out, encoding="utf-8")
    if "ORCA TERMINATED NORMALLY" not in out:
        raise ChargeError(f"ORCA did not terminate normally (see {wd / 'chelpg.out'})\n{out[-1200:]}")
    q = _parse_chelpg(out, s.n_atoms)
    q = symmetrize(q, equivalence_classes(s), float(net))
    ver = re.search(r"Program Version\s+([\d.]+)", out)
    note = (f"ORCA {ver.group(1) if ver else '?'} {method}/{basis} CHELPG on the current geometry; "
            f"symmetry-equivalent atoms averaged; net charge fixed to {net}")
    return ChargeResult(q, f"CHELPG {method}/{basis} (ORCA)", note, wd)


def _parse_chelpg(out: str, n: int) -> np.ndarray:
    i = out.rfind("CHELPG Charges")
    if i < 0:
        raise ChargeError("no 'CHELPG Charges' block in ORCA output")
    q = []
    for line in out[i:].splitlines()[2:]:
        m = re.match(r"\s*(\d+)\s+\S+\s*:\s*([-+]?\d+\.\d+)", line)
        if not m:
            if q:
                break
            continue
        q.append(float(m.group(2)))
    if len(q) != n:
        raise ChargeError(f"parsed {len(q)} CHELPG charges for {n} atoms")
    return np.array(q)


def gasteiger(s: System) -> ChargeResult:
    net = float(s.atoms.get("formal_charge", np.zeros(1)).sum())
    raw = np.asarray(gasteiger_charges(s), float)
    bad = np.flatnonzero(~np.isfinite(raw))
    if bad.size:      # RDKit has no Gasteiger parameters for some atoms (hypervalent P in PF6-, Hg, most metals)
        syms = s.symbols()
        raise ChargeError(f"Gasteiger charges are not defined for {s.name}: RDKit has no Gasteiger parameters for "
                          f"atom(s) {', '.join(f'{i + 1} ({syms[i]})' for i in bad[:6])}. Choose another charge method "
                          "(RESP, or QEq with UFF or DREIDING).")
    q = symmetrize(raw, equivalence_classes(s), net)
    return ChargeResult(q, "Gasteiger (RDKit) PREVIEW", "Gasteiger–Marsili charges: preview only, not for production MD")


NEUTRAL_TOL = 1e-4      # e: a net charge this close to an integer is rounding in the fit's output


def apply(s: System, result: ChargeResult, model: str | None = None) -> None:
    """Set the charges. RESP prints its charges to 6 decimals, so a neutral molecule can sum to 1e-6 e off;
    over 150 molecules LAMMPS then reports a net charge (seen in the user's cluster run, 2026-11-18). A
    residual below ``NEUTRAL_TOL`` is spread evenly over all atoms (symmetry-equivalent atoms stay equal),
    so the molecule's charge is exactly an integer; a larger one is left alone and stays visible."""
    q = np.asarray(result.charges, float).copy()
    if not np.all(np.isfinite(q)):          # never let NaN/inf charges reach a data file
        raise ChargeError(f"{result.method}: the charges of {s.name} are not all finite numbers "
                          f"({int((~np.isfinite(q)).sum())} of {q.size}); nothing was applied")
    resid = float(round(q.sum()) - q.sum())
    note = result.note
    if q.size and 0 < abs(resid) < NEUTRAL_TOL:
        q += resid / q.size
        note = (note + "; " if note else "") + f"rounding residual {resid:+.1e} e spread over the atoms"
    s.set_column("charge", q)
    s.meta["charges"] = {"method": result.method, "note": note}
    if model in CHARGE_SET_VERSIONS:
        s.meta["charges"].update(model=model, version=CHARGE_SET_VERSIONS[model])


# --------------------------------------------------------------------------- one entry point
METHODS = {
    "resp": "RESP HF/6-31G*, lowest-energy conformer (xtb search + HF; ORCA + AmberTools resp, local; default)",
    "resp_multi": "RESP HF/6-31G*, multi-conformation (3 lowest HF minima + mirror images, Boltzmann weights)",
    "chelpg": "CHELPG HF/6-31G* (ORCA, local)",
    "gasteiger": "Gasteiger (preview only)",
}
SHORT_NAMES = {"resp": "RESP HF/6-31G* (default)", "resp_multi": "RESP, multi-conformation",
               "chelpg": "CHELPG HF/6-31G*", "gasteiger": "Gasteiger (preview only)"}   # menus; METHODS is the tooltip
# Offered only by the generic force fields (UFF, DREIDING; ADR-0043 b, user decision 2026-12-13), not by GAFF2.
GENERIC_METHODS = {"qeq": "QEq (Rappé–Goddard 1991): the published method, solved once on the build geometry and "
                          "kept fixed; H C N O F Si P S Cl Br I Li Na K Rb Cs only (no QM)"}
SHORT_NAMES["qeq"] = "QEq (Rappé–Goddard 1991)"
DEFAULT_METHOD = "resp"   # user decision: RESP HF/6-31G* becomes the default once validated (docs/phase2.md)

# Charge sets (user decision 2026-11-25). A fitted torsion depends on the charges it was fitted with, so a fit records
# its charge set (model + version) and every parameter file and protocol preflight compares it with the system's.
# Raise a model's version whenever what it computes changes: the QM level or basis, the ESP grid, the RESP restraint
# weights or stages, the conformer selection.
CHARGE_SET_VERSIONS = {"resp": 1, "resp_multi": 1, "chelpg": 1, "gasteiger": 1, "qeq": 1}


def charge_set(model: str) -> dict:
    """The current charge set of ``model`` (a METHODS key)."""
    return {"model": model, "version": CHARGE_SET_VERSIONS[model],
            "description": {**METHODS, **GENERIC_METHODS}[model]}


def charge_set_of(meta: dict | None) -> dict:
    """The charge set recorded in a System's ``meta["charges"]``. Systems charged before charge sets were recorded
    (2026-11-25) have only the method text; the model is then read from it where it is unambiguous, and the
    version is None (unrecorded)."""
    meta = meta or {}
    if meta.get("model"):
        return {"model": meta["model"], "version": meta.get("version"), "description": meta.get("method", "")}
    text = str(meta.get("method", ""))
    model = ("qeq" if text.startswith("QEq") else "gasteiger" if "Gasteiger" in text else "chelpg" if text.startswith("CHELPG")
             else "resp or resp_multi" if text.startswith("RESP") else None)
    return {"model": model, "version": None, "description": text}


def charge_set_label(cs: dict | None) -> str:
    if not cs or not cs.get("model"):
        return "an unrecorded charge set"
    return f"{cs['model']} v{cs['version']}" if cs.get("version") is not None else f"{cs['model']} (version unrecorded)"


def fit_charge_check(fitted_with: dict | None, system: dict | None, what: str = "torsions") -> tuple[str, str] | None:
    """Compare the charge set a fit was made with (``fitted_with``) to a system's (``charge_set_of``). Returns None
    when they agree, ("warning", text) when the model or version differs, ("note", text) when either is unrecorded
    and cannot be compared."""
    f, s = fitted_with or {}, system or {}
    if not f.get("model") or f.get("version") is None:
        return ("note", f"{what} fitted with {charge_set_label(f)}: the charge set cannot be checked; refit, or "
                        "re-accept the fit to record it")
    if not s.get("model"):
        return ("note", f"{what} fitted with {charge_set_label(f)}; this system's charge set is not recorded")
    if s["model"] != f["model"] and f["model"] not in str(s["model"]).split(" or "):
        return ("warning", f"{what} fitted with {charge_set_label(f)}, but this system's charges are "
                           f"{charge_set_label(s)}; refit recommended")
    if s.get("version") is None:
        return ("note", f"{what} fitted with {charge_set_label(f)}; this system's charges are {s['model']} with no "
                        "recorded version (charged before 2026-11-25): re-parametrise to check")
    if s["model"] != f["model"] or int(s["version"]) != int(f["version"]):
        return ("warning", f"{what} fitted with {charge_set_label(f)}, but this system's charges are "
                           f"{charge_set_label(s)}; refit recommended")
    return None


def compute(s: System, method: str = DEFAULT_METHOD, workdir: str | Path | None = None, log=None,
            conformers: int | None = None, hf_window: float | None = None, confirm=None,
            qm_results: str | Path | None = None, groups: list | None = None, weighting: str = "boltzmann",
            equivalent: list | None = None, mirrors: bool = True) -> ChargeResult:
    """Charges by ``method`` ("resp" | "resp_multi" | "chelpg" | "gasteiger" | "qeq"); never applied implicitly.

    "resp" fits the lowest-energy conformer: xtb conformer search, then HF/6-31G* optimisation of the
    xtb conformers within ``hf_window`` kcal/mol (default 3), then the lowest HF minimum
    (docs/phase2_1.md). ``hf_window=0`` HF-optimises only xtb's best conformer. ``confirm`` receives the
    cost estimate before any HF calculation (return False to stop); ``qm_results`` is a QM job bundle's
    folder copied back from a cluster (docs/phase2_2.md).
    "resp_multi" fits the 3 lowest HF minima and their mirror images together, Boltzmann-weighted.
    Its smaller hydroxyl charges lower the ethanol density by about 3 % (docs/phase2_1.md).
    ``weighting``, ``equivalent`` and ``mirrors`` are passed to ``resp.resp_orca``."""
    wd = Path(workdir) if workdir else None
    if method in ("resp", "resp_multi"):
        from .resp import resp_orca
        n = conformers if conformers is not None else (3 if method == "resp_multi" else 1)
        from .resp import HF_WINDOW
        return resp_orca(s, conformers=n, workdir=(wd / "resp") if wd else None, log=log,
                         hf_window=HF_WINDOW if hf_window is None else hf_window, confirm=confirm,
                         qm_results=qm_results, groups=groups, weighting=weighting, equivalent=equivalent,
                         mirrors=mirrors)
    if groups or equivalent:
        raise ValueError("charge-group constraints need a RESP method")
    if method == "chelpg":
        return chelpg_orca(s, workdir=(wd / "orca") if wd else None)
    if method == "gasteiger":
        return gasteiger(s)
    if method == "qeq":
        from . import qeq
        try:
            return qeq.compute(s)
        except qeq.QEqError as e:
            raise ChargeError(str(e)) from None
    raise ValueError(f"unknown charge method {method!r}; choose from {list(METHODS) + list(GENERIC_METHODS)}")
