"""A published intermolecular potential applied to typed molecules (ADR-0048, user 2026-12-22: urea with Lifson's
potential, to test MolForge's attachment energies against Docherty 1993 on the same potential).

Crystal-morphology papers sum atom–atom potentials of the form ``A/r¹² − C/r⁶ + q_i q_j / r`` with A and C combined
geometrically (Lifson, Hagler & Dauber 1979; HABIT). That is a Lennard-Jones potential with ε = C²/(4A),
σ = (A/C)^(1/6) and geometric mixing of both, so MolForge runs it as ``lj/cut/coul/long`` with ``mix geometric``.
An ``*.mfinter.toml`` file gives, for every atom of the molecules, its A and C (or σ and ε) and its charge,
matched by type label or by element, with the source:

    form = "A-C"                 # A/r^12 - C/r^6 (A in energy·Å¹², C in energy·Å⁶); or "sigma-epsilon"
    energy_unit = "kcal/mol"     # or kJ/mol
    [source]
    citation = "Lifson, S.; Hagler, A. T.; Dauber, P. J. Am. Chem. Soc. 1979, 101, 5111-5121"
    tables = "Table II, 12-6-1 potential (amide set, part A)"
    [[atom]]
    element = "O"                # or type = "o"
    A = 275000.0
    C = 502.0
    charge = -0.38

Only the nonbonded terms change; the molecule's bonded terms stay as typed (they cancel in lattice, slice and
attachment energies at a fixed geometry). Refused: an atom no entry matches, a molecule whose new charges do not
add up to its old net charge, an unknown form or unit.
"""

from __future__ import annotations

import hashlib
import tomllib
from pathlib import Path

import numpy as np

from molforge.core.model.elements import SYMBOL
from molforge.core.model.system import Provenance, System, TypeRow, TypeTable

KJ_TO_KCAL = 1 / 4.184
FORMS = ("A-C", "sigma-epsilon")


class IntermolecularError(ValueError):
    pass


def read(path: str | Path) -> dict:
    p = Path(path)
    raw = p.read_bytes()
    try:
        d = tomllib.loads(raw.decode("utf-8"))
    except (tomllib.TOMLDecodeError, UnicodeDecodeError) as e:
        raise IntermolecularError(f"{p.name}: not a TOML file ({e})") from None
    form = d.get("form")
    if form not in FORMS:
        raise IntermolecularError(f"{p.name}: form is one of {', '.join(FORMS)}, not {form!r}")
    unit = d.get("energy_unit")
    if unit not in ("kcal/mol", "kJ/mol"):
        raise IntermolecularError(f"{p.name}: energy_unit is kcal/mol or kJ/mol, not {unit!r}")
    src = d.get("source") or {}
    if not src.get("citation"):
        raise IntermolecularError(f"{p.name}: [source] citation is required")
    f = KJ_TO_KCAL if unit == "kJ/mol" else 1.0
    rows = []
    for k, a in enumerate(d.get("atom") or [], 1):
        key = ("type", a["type"]) if "type" in a else ("element", a.get("element"))
        if not key[1]:
            raise IntermolecularError(f"{p.name}, atom {k}: give a type or an element")
        if "charge" not in a:
            raise IntermolecularError(f"{p.name}, atom {k}: charge is required")
        if form == "A-C":
            A, C = float(a["A"]) * f, float(a["C"]) * f
            if A < 0 or C < 0 or (A == 0) != (C == 0):
                raise IntermolecularError(f"{p.name}, atom {k}: A and C are both positive, or both 0")
            eps, sig = (C * C / (4 * A), (A / C) ** (1 / 6)) if A > 0 else (0.0, 1.0)
        else:
            eps, sig = float(a["epsilon"]) * f, float(a["sigma"])
        rows.append({"key": key, "epsilon": eps, "sigma": sig, "charge": float(a["charge"]),
                     "given": {k2: a[k2] for k2 in ("A", "C", "sigma", "epsilon") if k2 in a}})
    if not rows:
        raise IntermolecularError(f"{p.name}: no [[atom]] entries")
    return {"name": p.name, "path": str(p), "sha256": hashlib.sha256(raw).hexdigest(), "form": form,
            "energy_unit": unit, "source": src, "atoms": rows}


def apply(s: System, d: dict) -> System:
    """``s`` with every atom's LJ and charge replaced by the file's (in place), styles set to geometric mixing."""
    labels = [r.label for r in s.types["atom"]]
    tcol = np.asarray(s.atoms["type"], int)
    elems = [SYMBOL[int(z)] for z in s.atoms["element"]]
    by_type = {r["key"][1]: r for r in d["atoms"] if r["key"][0] == "type"}
    by_el = {r["key"][1]: r for r in d["atoms"] if r["key"][0] == "element"}
    pick = []
    for i in range(len(tcol)):
        r = by_type.get(labels[tcol[i]]) or by_el.get(elems[i])
        if r is None:
            raise IntermolecularError(f"{d['name']}: no entry for atom {i + 1} of {s.name} ({elems[i]}, type "
                                      f"{labels[tcol[i]]})")
        pick.append(r)
    q_old = float(np.sum(s.atoms["charge"])) if "charge" in s.atoms else 0.0
    q_new = np.array([r["charge"] for r in pick], float)
    if abs(q_new.sum() - round(q_old)) > 1e-4:
        raise IntermolecularError(f"{d['name']}: the charges on {s.name} add up to {q_new.sum():+.4f} e, "
                                  f"not its net charge {round(q_old):+d}")
    src = d["source"]
    cite = src["citation"] + (f", doi {src['doi']}" if src.get("doi") else "")
    prov = Provenance(d["name"], None, d["sha256"], cite, False, src.get("tables"))
    at = TypeTable()
    new_t = np.empty(len(tcol), np.int32)
    masses = s.masses() if callable(s.masses) else s.masses
    for i, r in enumerate(pick):
        lab = f"{labels[tcol[i]]}~{r['key'][1]}"
        new_t[i] = at.get_or_add(TypeRow(lab, (r["epsilon"], r["sigma"]), "lj", float(masses[i]), prov))
    s.types["atom"] = at
    s.set_column("type", new_t)
    s.set_column("charge", q_new)
    st = dict(s.meta.get("styles", {}))
    pm = [w for w in st.get("pair_modify", "").split()]
    if "mix" in pm:
        pm[pm.index("mix") + 1] = "geometric"
    else:
        pm = ["mix", "geometric", *pm]
    st["pair_modify"] = " ".join(pm)
    s.meta["styles"] = st
    s.meta["charges"] = {**(s.meta.get("charges") or {}), "method": f"{d['name']} ({cite})"}
    s.meta["intermolecular"] = {"file": d["name"], "sha256": d["sha256"], "citation": cite, "form": d["form"],
                                "mixing": "geometric", "tables": src.get("tables")}
    return s
