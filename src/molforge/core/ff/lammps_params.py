"""LAMMPS coefficient include file (``forcefield/<name>.params``) with a provenance comment per line."""
from __future__ import annotations

import math
from pathlib import Path

from ..model.system import System

REFIT_PENALTY = 50.0   # keep in sync with ff.gaff.REFIT_PENALTY

_KINDS = (("atom", "pair_coeff"), ("bond", "bond_coeff"), ("angle", "angle_coeff"),
          ("dihedral", "dihedral_coeff"), ("improper", "improper_coeff"))


RIGID_GROUP = "molforge_rigid"      # rigid bodies' atoms (ADR-0051 §2); protocol/stages.py integrates them
FREE_GROUP = "molforge_free"

def hybrid_styles(s: System, kind: str) -> list[str]:
    """The styles of ``kind``'s types when there is more than one (UFF's angles are ``fourier`` and
    ``cosine/periodic``; a box of UFF and GAFF2 molecules mixes ``harmonic`` with them): LAMMPS then needs
    ``<kind>_style hybrid ...`` and the style name on every coefficient line. Empty when one style serves them all."""
    if kind == "atom":
        return []
    out: list[str] = []
    for r in s.types[kind]:
        st = (r.style or "").split()[0] if r.style else ""
        if st and st not in out:
            out.append(st)
    return out if len(out) > 1 else []


def coeff_rows(s: System, kind: str) -> list[tuple[int, tuple, str]]:
    """(numeric type, coefficient values, label) rows for a data-file Coeffs section or an include file. Under a
    hybrid style each row's values start with its style name."""
    out = []
    hyb = hybrid_styles(s, kind)
    for i, r in enumerate(s.types[kind]):
        if not r.params:
            continue
        out.append((i + 1, ((r.style.split()[0],) if hyb else ()) + tuple(r.params), r.label))
    return out


def _fmt(v) -> str:
    if isinstance(v, (int,)) and not isinstance(v, bool):
        return str(v)
    if isinstance(v, float) and v.is_integer() and abs(v) < 1e6:
        return f"{v:.1f}"
    return f"{v:.10g}" if isinstance(v, float) else str(v)


def is_preview_charges(method: str | None) -> bool:
    """Gasteiger charges are a preview (charges.gasteiger labels them so): never for property protocols."""
    return bool(method) and "gasteiger" in str(method).lower()


FIT_TIERS = ("fitted", "generic", "checked")


def fit_charge_checks(s: System) -> list[tuple[str, str]]:
    """The charge set of every fitted, generic or checked term against the system's charges (user decision
    2026-11-25): ("warning" | "note", text) per group of terms that share a charge set and outcome. Written into the
    parameter file's header, where the protocol preflight reads them back (``params_fit_checks``)."""
    from .charges import charge_set_of, fit_charge_check
    system = charge_set_of(s.meta.get("charges"))
    groups: dict[tuple, list[str]] = {}
    for kind, _ in _KINDS:
        for r in s.types[kind]:
            pv = r.provenance
            if pv is None or pv.tier not in FIT_TIERS:
                continue
            chk = fit_charge_check(pv.charges, system, "terms")
            if chk:
                groups.setdefault(chk, []).append(f"{kind} {r.label}")
    return [(lvl, f"{len(labels)} {text.replace('terms', 'term(s) (' + ', '.join(labels) + ')', 1)}")
            for (lvl, text), labels in groups.items()]


def params_fit_checks(params_text: str) -> list[tuple[str, str]]:
    """The fitted-term charge checks written in a parameter file's header by ``write_params``."""
    import re
    return [(m.group(1).lower(), m.group(2)) for m in
            re.finditer(r"^#\s*(WARNING|NOTE) \(fitted terms\):\s*(.+?)\s*$", params_text, re.M)]


def write_params(s: System, path: str | Path) -> Path:
    ff = s.meta.get("forcefield", {})
    if not len(s.types["atom"]) and not ff:
        raise ValueError(f"{s.name} has no force field: assign one (Force Field page, or molforge parametrize) "
                         "before writing its parameters")
    for kind, _ in _KINDS:
        for r in s.types[kind]:
            if any(isinstance(v, float) and not math.isfinite(v) for v in r.params):
                raise ValueError(f"the {kind} parameters of {r.label} are not all numbers ({r.params}): "
                                 "assign the force field again")
    lines = [
        f"# LAMMPS force-field parameters for '{s.name}', written by MolForge",
        f"# Force field: {ff.get('name', '?')} from {ff.get('file', '?')} (sha256 {str(ff.get('sha256', ''))[:16]}...)",
        f"# Citation: {ff.get('citation', '?')}",
        f"# Style conventions: {s.meta.get('styles_source', '?')}",
        # the force field's own note on provenance (ADR-0022); GAFF's, written since Phase 1, by default
        *(ff.get("header_notes") or [
            "# Every line ends with its provenance: <source>:<line>. EQUIVALENT (penalty 0; accepted by default) and",
            "# ANALOG (penalty > 0; opt-in only) lines were filled by parmchk2 and name the source atom types and "
            "penalty."]),
    ]
    mixed = s.meta.get("forcefields") or {}
    if mixed.get("plugins"):                   # a documented combination of two force fields (ADR-0022 §4)
        lines += [f"# Mixed force fields: {' + '.join(p.upper() for p in mixed['plugins'])}; {mixed.get('combination', '')}",
                  f"# Cross interactions: {mixed.get('cross', '')}"]
        if mixed.get("label"):
            lines.append(f"# LABEL: {mixed['label']}")
    method = (s.meta.get("charges") or {}).get("method")
    if method:
        # read back by workflow.params_charge_method: property protocols refuse preview charges
        lines.append(f"# Charges: {method}")
        if is_preview_charges(method):
            lines.append("# HARD WARNING: preview charges (Gasteiger); MolForge refuses property protocols with them")
    lines += [f"# {lvl.upper()} (fitted terms): {text}" for lvl, text in fit_charge_checks(s)]
    lines.append("")
    counts = {"equivalent": 0, "analog": 0, "refit": 0}
    for kind, cmd in _KINDS:
        rows = s.types[kind]
        if not len(rows):
            continue
        hyb = hybrid_styles(s, kind)
        for i, r in enumerate(rows):
            n = i + 1
            vals = " ".join(_fmt(v) for v in r.params)
            if hyb:                                    # <kind>_style hybrid: each line names its style
                vals = f"{r.style.split()[0]} {vals}"
            if kind == "atom":
                left = f"pair_coeff {n} {n} {vals}"
            else:
                left = f"{cmd} {n} {vals}"
            prov = r.provenance.comment() if r.provenance else "no provenance"
            if r.provenance and r.provenance.analog:
                counts[r.provenance.tier] = counts.get(r.provenance.tier, 0) + 1
                if r.provenance.tier == "analog" and (r.provenance.penalty or 0) > REFIT_PENALTY:
                    counts["refit"] += 1
            lines.append(f"{left:<58} # {r.label} | {prov}")
            for kw, vals, comment in r.extra:          # class II cross terms of the same type
                extra = f"{cmd} {n} {kw} " + " ".join(_fmt(float(v)) for v in vals)
                lines.append(f"{extra:<58} # {r.label} {kw} | {comment}")
        if kind == "atom":
            lines += own_mixing_lines(s)
        lines.append("")
    for c in s.meta.get("rigid", []):          # rigid water (core/ff/water.py): SHAKE on its bond and angle
        b = [str(s.types["bond"].index(lb) + 1) for lb in c.get("bonds", []) if _has(s, "bond", lb)]
        a = [str(s.types["angle"].index(lb) + 1) for lb in c.get("angles", []) if _has(s, "angle", lb)]
        if b or a:
            left = (f"fix molforge_rigid_{c['model'].lower()} all shake 0.0001 20 0"
                    + (f" b {' '.join(b)}" if b else "") + (f" a {' '.join(a)}" if a else ""))
            lines += [f"# {c['model']} is a rigid model: its O-H bonds and H-O-H angle are held by SHAKE",
                      f"{left:<58} # {c['model']} rigid | {c.get('source', '')}", ""]
    z = s.meta.get("charge_scaling")
    if z:                                      # opt-in charge scaling (ADR-0051 §3): stated in every run's files
        files = ", ".join(sorted({f"{p.get('species')} ({p.get('file')})" for p in s.meta.get("param_files") or []}))
        lines += [f"# MOLFORGE_CHARGE_SCALING {z} : the ion charges are the published ones x {z} ({files})", ""]
    bodies = s.meta.get("rigid_bodies") or []
    if bodies:                                 # rigid ions (ADR-0051 §2): the protocol's stages integrate these groups
        labels = sorted({lb for b in bodies for lb in b.get("labels", [])})
        ids = [str(s.types["atom"].index(lb) + 1) for lb in labels if lb in s.types["atom"].labels()]
        names = ", ".join(sorted({b.get("species", "?") for b in bodies}))
        lines += [f"# rigid bodies ({names}): every stage integrates them with fix rigid/small, the rest as usual",
                  f"group           {RIGID_GROUP} type {' '.join(ids)}",
                  f"group           {FREE_GROUP} subtract all {RIGID_GROUP}", ""]
    if counts["refit"]:
        lines.insert(6, f"# WARNING: {counts['refit']} of them have penalty > {REFIT_PENALTY:g}: a QM torsion refit is recommended.")
    if counts["analog"]:
        lines.insert(6, f"# WARNING: {counts['analog']} ANALOG parameter type(s) below (penalty > 0; user opted in).")
    if counts["equivalent"]:
        lines.insert(6, f"# NOTE: {counts['equivalent']} EQUIVALENT-type parameter type(s) below (penalty 0; accepted by default).")
    p = Path(path)
    p.write_text("\n".join(lines), encoding="utf-8", newline="\n")
    return p


def own_mixing_pairs(s: System) -> list[tuple[int, int, float, float, str, str]]:
    """(i, j, ε, σ, label i, label j) for the pairs of two different atom types of a mixed box's force field that keeps
    its own mixing rule (``meta["forcefields"]["own_mixing"]``, set by ``build.packmol.combine_forcefields``; UFF's
    geometric rule beside GAFF2's arithmetic one, ADR-0043 c). Empty for a box of one force field."""
    own = (s.meta.get("forcefields") or {}).get("own_mixing") or {}
    labels = set(own.get("labels") or ())
    if not labels:
        return []
    rule = own.get("rule", "geometric")
    rows = [(k + 1, r) for k, r in enumerate(s.types["atom"]) if r.label in labels and len(r.params) >= 2]
    out = []
    for a in range(len(rows)):
        for b in range(a + 1, len(rows)):
            (i, ri), (j, rj) = rows[a], rows[b]
            e1, s1, e2, s2 = float(ri.params[0]), float(ri.params[1]), float(rj.params[0]), float(rj.params[1])
            eps = math.sqrt(e1 * e2)
            sig = math.sqrt(s1 * s2) if rule == "geometric" else 0.5 * (s1 + s2)
            out.append((i, j, eps, sig, ri.label, rj.label))
    return out


def own_mixing_lines(s: System) -> list[str]:
    own = (s.meta.get("forcefields") or {}).get("own_mixing") or {}
    pairs = own_mixing_pairs(s)
    if not pairs:
        return []
    out = [f"# {own.get('plugin', '?').upper()} atom types among themselves keep {own.get('rule')} mixing; the box's "
           "pair_modify rule mixes only the cross pairs"]
    for i, j, eps, sig, li, lj in pairs:
        left = f"pair_coeff {i} {j} {_fmt(eps)} {_fmt(sig)}"
        out.append(f"{left:<58} # {li}-{lj} | {own.get('rule')} mean ({own.get('plugin')})")
    return out


def _has(s: System, kind: str, label: str) -> bool:
    return any(r.label == label for r in s.types[kind])


def style_block(s: System) -> list[str]:
    st = dict(s.meta.get("styles", {}))
    for kind in ("bond", "angle", "dihedral", "improper"):
        hyb = hybrid_styles(s, kind)
        if hyb:
            st[f"{kind}_style"] = "hybrid " + " ".join(hyb)
    order = ["units", "atom_style", "bond_style", "angle_style", "dihedral_style", "improper_style",
             "pair_style", "pair_modify", "special_bonds", "kspace_style", "kspace_modify"]
    return [f"{k:<15} {st[k]}" for k in order if k in st]
