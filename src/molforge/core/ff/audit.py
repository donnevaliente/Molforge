"""Penalty audit and fit plans (Phase 3c, user decisions 2026-11-25).

:func:`audit` lists every term of a typed system that parmchk2 filled by analogy (``tier == "analog"``):
* its penalty and parameters;
* how many places in the system it acts on;
* for a dihedral, the bond it turns about, and whether that bond is in a ring;
* whether it is already fitted.

Run on a cured network box, it is the "penalty audit on cured atom types".

:func:`plans` groups the analog dihedrals by bond and proposes how to replace them:
* **A scannable bond** (not in a ring) gets one relaxed scan. The fit goes on the types without hydrogen at either
  end (the heavy-atom types). The types with a hydrogen end are set to GAFF2's generic term for that bond, or, for
  two sp3 carbons with none, to GAFF2's generic sp3-sp3 term ``X -c3-c3-X`` (the user's choice for the epoxide's
  ring-C–CH2 bond, 2026-11-25).
* **A ring bond** cannot be scanned. Its dihedrals keep the analog values and are checked against a QM Hessian
  (``hessian_check``).
* **An analog improper** is scanned about planarity, as in 3c-lite.
"""
from __future__ import annotations

import re
from dataclasses import asdict, dataclass, field
from pathlib import Path

from ..model.system import System

REFIT_PENALTY = 50.0                      # gaff.REFIT_PENALTY: above it MolForge recommends a refit
SP3_C = {"c3", "cx", "cy"}                # GAFF2 sp3 carbons (cx: 3-ring, cy: 4-ring)
# GAFF2's generic sp3-sp3 term (gaff2.dat v2.2.x line 11317: "X -c3-c3-X 9 1.400 0.000 3.000 JCC,7,(1986),230"):
# 1.400/9 kcal/mol per dihedral, n = 3, phase 0
SP3_GENERIC = {"label": "X -c3-c3-X", "terms": [(1.4 / 9, 3, 0.0)],
               "source": "GAFF2 generic X -c3-c3-X (gaff2.dat line 11317, Jorgensen et al., J. Comput. Chem. 7 (1986) "
                         "230): 1.400/9 kcal/mol, n = 3"}


@dataclass
class AuditRow:
    kind: str                             # bond | angle | dihedral | improper
    label: str
    penalty: float | None
    params: tuple
    note: str
    count: int                            # places it acts on in the system
    bond: str = ""                        # dihedral: "a-b", its central atom types (sorted)
    in_ring: bool = False                 # dihedral: its central bond is in a ring
    fitted: bool = False


@dataclass
class FitPlan:
    id: str                               # e.g. "dihedral cx-c3"
    kind: str                             # "scan" | "improper" | "hessian"
    labels: list[str]                     # every analog type the plan replaces or checks
    carriers: list[str] = field(default_factory=list)
    fixed: dict = field(default_factory=dict)          # label -> [(K, n, delta)]
    fixed_source: str = ""
    scan_label: str = ""                  # the type whose dihedral is scanned
    multiplicities: tuple = (1, 2, 3)
    notes: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return asdict(self)


def _rings(s: System) -> set[frozenset]:
    from ..build.rdkit_bridge import rdkit_from_system
    mol = rdkit_from_system(s)
    ri = mol.GetRingInfo()
    out = set()
    for ring in ri.BondRings():
        for b in ring:
            bd = mol.GetBondWithIdx(b)
            out.add(frozenset((bd.GetBeginAtomIdx(), bd.GetEndAtomIdx())))
    return out


def audit(s: System, min_penalty: float = 0.0) -> list[AuditRow]:
    """The analog (and fitted) terms of ``s``, most penalised first."""
    ring_bonds = _rings(s) if s.n_atoms else set()
    out = []
    for kind in ("bond", "angle", "dihedral", "improper"):
        topo = s.topology.get(kind + "s")
        if topo is None:
            continue
        types = list(s.types[kind])
        counts = {}
        central = {}
        for q, t in zip(topo["atoms"], topo["type"]):
            counts[int(t)] = counts.get(int(t), 0) + 1
            if kind == "dihedral":
                central.setdefault(int(t), []).append(frozenset((int(q[1]), int(q[2]))))
        for k, row in enumerate(types):
            pv = row.provenance
            tier = getattr(pv, "tier", "direct") if pv else "direct"
            if tier not in ("analog", "fitted", "generic", "checked"):
                continue
            pen = getattr(pv, "penalty", None)
            if tier == "analog" and (pen or 0) < min_penalty:
                continue
            bond, ring = "", False
            if kind == "dihedral":
                a, b = row.label.split("-")[1:3]
                bond = "-".join(sorted((a, b)))
                ring = any(c in ring_bonds for c in central.get(k, []))
            out.append(AuditRow(kind, row.label, pen, tuple(row.params), (pv.note or "") if pv else "",
                                counts.get(k, 0), bond, ring, tier in ("fitted", "generic", "checked")))
    return sorted(out, key=lambda r: (r.fitted, -(r.penalty or 0), r.kind, r.label))


def _generic_for(bond: str) -> dict | None:
    """GAFF2's generic dihedral for a central bond ``a-b`` (X -a-b-X in either order), or for two sp3 carbons
    without one, the generic sp3-sp3 term."""
    a, b = bond.split("-")
    from .. import tools
    path = tools.gaff_file("gaff2")
    text = Path(path).read_text(errors="replace") if path and Path(path).exists() else ""
    for x, y in ((a, b), (b, a)):
        m = re.search(rf"^X -{re.escape(x):<2s}-{re.escape(y):<2s}-X\s+(\d+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)",
                      text, re.M)
        if m:
            div, k, phase, n = int(m.group(1)), float(m.group(2)), float(m.group(3)), abs(float(m.group(4)))
            line = text[:m.start()].count("\n") + 1
            return {"label": f"X -{x}-{y}-X", "terms": [(k / div, int(n), phase)],
                    "source": f"GAFF2 generic X -{x}-{y}-X (gaff2.dat line {line}): {k:.3f}/{div} kcal/mol, n = {int(n)}"}
    if a in SP3_C and b in SP3_C:
        return dict(SP3_GENERIC)
    return None


def plans(rows: list[AuditRow], min_penalty: float = REFIT_PENALTY) -> list[FitPlan]:
    """Fit plans for the analog terms above ``min_penalty`` that are not fitted yet."""
    todo = [r for r in rows if not r.fitted and (r.penalty or 0) > min_penalty]
    out = []
    by_bond: dict[str, list[AuditRow]] = {}
    for r in todo:
        if r.kind == "dihedral":
            by_bond.setdefault(r.bond, []).append(r)
        elif r.kind == "improper":
            out.append(FitPlan(f"improper {r.label}", "improper", [r.label], carriers=[r.label], scan_label=r.label,
                               multiplicities=(2,), notes=[f"penalty {r.penalty}; scanned about planarity"]))
        else:
            out.append(FitPlan(f"{r.kind} {r.label}", "manual", [r.label],
                               notes=[f"an analog {r.kind} (penalty {r.penalty}): MolForge fits dihedrals and "
                                      "impropers only"]))
    for bond, group in by_bond.items():
        ring = [r for r in group if r.in_ring]
        open_ = [r for r in group if not r.in_ring]
        if ring:
            out.append(FitPlan(f"dihedral {bond} (ring)", "hessian", [r.label for r in ring],
                               notes=["the bond is in a ring, so its dihedrals cannot be scanned: they keep the analog "
                                      "values and are checked against a QM Hessian (ring geometry and ring modes)"]))
        if not open_:
            continue
        heavy = [r.label for r in open_ if not (r.label.split("-")[0].startswith("h") or
                                                r.label.split("-")[3].startswith("h"))]
        light = [r.label for r in open_ if r.label not in heavy]
        gen = _generic_for(bond) if light else None
        notes = [f"one relaxed scan of the {bond} bond sees all {len(open_)} types on it"]
        if light and gen is None:
            notes.append(f"no generic GAFF2 term for {bond}: the hydrogen types are fitted too")
            heavy, light = heavy + light, []
        if not heavy:                                   # only hydrogen types: they carry the fit themselves
            heavy, light = light, []
        out.append(FitPlan(f"dihedral {bond}", "scan", [r.label for r in open_], carriers=heavy,
                           fixed={lb: gen["terms"] for lb in light} if light else {},
                           fixed_source=gen["source"] if light else "", scan_label=heavy[0],
                           notes=notes + ([f"the fit goes on {', '.join(heavy)}; {', '.join(light)} are set to "
                                           f"{gen['label']}"] if light else [])))
    return out
