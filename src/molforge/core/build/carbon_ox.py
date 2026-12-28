"""Oxidised graphite (ADR-0037 ⚑ b option; user 2026-12-09): hydroxyl, carboxyl and epoxide groups on the outer
sheets of a graphite (001) slab.

**Typing (user 2026-12-09).** The sheet stays GAFF2's aromatic ``ca``; only the carbon a group is bonded to changes:
``c3`` under a hydroxyl (``oh``, ``ho``) or a carboxyl (``c``, ``o``, ``oh``, ``ho``), ``cx`` for the two carbons an
epoxide oxygen (``op``) bridges. Hydroxyl and carboxyl need no analog beyond the accepted ``ca-ca-ca-ca`` improper;
the epoxide needs five parmchk2 analogs (``EPOXIDE_ANALOGS``), used and labelled for this surface only.

**Charges (user 2026-12-09).** RESP (HF/6-31G*) on a closed-shell model compound for each group: coronene with the
group on an inner carbon and, for a hydroxyl or a carboxyl, a hydrogen on the para inner carbon of the same ring
(one group alone would leave an unpaired electron, which RESP cannot fit; the hydrogen is only in the model). The
group and the carbon(s) it is bonded to are constrained to a neutral total in the fit, and in the slab they take
those charges; every other sheet carbon stays 0. The QM steps run as cluster bundles (``molforge
carbon-qm-bundle``), the fit here (``molforge carbon-charges``).
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from ..model.system import System
from .carbon import CarbonError

GROUPS = ("OH", "COOH", "epoxide")
# coronene, its six inner carbons last ("c1c2c3c4c5c61": a ring, consecutive atoms bonded); a group's carbon is the
# first inner carbon, the para one the fourth, the epoxide's second carbon the second
_CORE = "c1cc2ccc3ccc4ccc5ccc6ccc1"
MODEL_SMILES = {"OH": _CORE + "C1(O)c2c3[CH]4c5c61",
                "COOH": _CORE + "C1(C(=O)O)c2c3[CH]4c5c61",
                "epoxide": _CORE + "C18C2(O8)c3c4c5c61"}
# the roles of a group's atoms, in the order the slab places them (``roles``)
ROLES = {"OH": ("C*", "O", "HO"), "COOH": ("C*", "C", "O=", "O", "HO"), "epoxide": ("C*", "C*2", "O")}
TYPES = {"OH": {"C*": "c3", "O": "oh", "HO": "ho"},
         "COOH": {"C*": "c3", "C": "c", "O=": "o", "O": "oh", "HO": "ho"},
         "epoxide": {"C*": "cx", "C*2": "cx", "O": "op"}}
EPOXIDE_ANALOGS = ("dihedral ca-ca-cx-ca", "dihedral ca-ca-cx-cx", "dihedral ca-ca-cx-op", "dihedral ca-cx-op-cx",
                   "improper ca-ca-ca-cx")


def model_compound(group: str) -> tuple[System, dict[str, int]]:
    """The RESP model compound of ``group`` and the index of each role's atom in it (``ROLES``)."""
    from .rdkit_bridge import from_smiles
    if group not in GROUPS:
        raise CarbonError(f"group {group!r} is not one of {GROUPS}")
    s = from_smiles(MODEL_SMILES[group], f"coronene_{group}")
    return s, roles(s, group)


def roles(s: System, group: str) -> dict[str, int]:
    """The atoms of ``group`` in its model compound, by role: the oxygens, the carboxyl carbon and the hydroxyl
    hydrogen found from the graph, the sheet carbon(s) as the ring carbons bonded to them."""
    el = np.asarray(s.atoms["element"])
    nb = s.neighbors()
    ox = [i for i in range(s.n_atoms) if el[i] == 8]
    out: dict[str, int] = {}
    if group == "epoxide":
        (o,) = ox
        a, b = sorted(nb[o])
        out = {"C*": a, "C*2": b, "O": o}
    elif group == "OH":
        (o,) = ox
        c = next(j for j in nb[o] if el[j] == 6)
        out = {"C*": c, "O": o, "HO": next(j for j in nb[o] if el[j] == 1)}
    else:
        cc = next(i for i in range(s.n_atoms) if el[i] == 6 and [int(el[j]) for j in nb[i]].count(8) == 2)
        oh = next(o for o in ox if any(el[j] == 1 for j in nb[o]))
        o_ = next(o for o in ox if o != oh)
        out = {"C*": next(j for j in nb[cc] if el[j] == 6), "C": cc, "O=": o_, "O": oh,
               "HO": next(j for j in nb[oh] if el[j] == 1)}
    if set(out) != set(ROLES[group]):
        raise CarbonError(f"{group}: the model compound's roles {sorted(out)} are not {ROLES[group]}")
    return out


CHARGES_FILE = ("system", "surfaces", "graphite_ox_charges.json")


def fit_charges(group: str, qm_results, workdir=None, log=None) -> dict:
    """RESP (HF/6-31G*) on ``group``'s model compound from a QM bundle's results: the group and its sheet carbon(s)
    constrained to a neutral total, an epoxide's two carbons held equal. Returns the record ``save_charges`` keeps."""
    import datetime

    from ..ff import resp
    s, r = model_compound(group)
    idx = [r[k] for k in ROLES[group]]
    ties = [[r["C*"], r["C*2"]]] if group == "epoxide" else None
    res = resp.resp_orca(s, workdir=workdir, log=log, qm_results=qm_results, groups=[(idx, 0.0)], equivalent=ties)
    q = np.asarray(res.charges, float)
    return {"charges": {k: round(float(q[r[k]]), 6) for k in ROLES[group]},
            "sum": round(float(q[idx].sum()), 6), "model": MODEL_SMILES[group], "rrms": res.rrms,
            "method": f"{res.method}: {res.note}"[:400], "qm_results": str(qm_results),
            "date": datetime.date.today().isoformat()}


def load_charges(path) -> dict:
    import json
    from pathlib import Path
    p = Path(path)
    try:
        return json.loads(p.read_text(encoding="utf-8")).get("groups", {})
    except (OSError, ValueError):
        return {}


def save_charges(path, group: str, record: dict) -> None:
    import json
    from pathlib import Path
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    groups = load_charges(p)
    groups[group] = record
    p.write_text(json.dumps({"groups": groups}, indent=1), encoding="utf-8")


# --------------------------------------------------------------------------- the oxidised slab
# Group geometry, outward from the sheet (normal n): bond lengths are GAFF2's rest lengths to the nearest 0.01 Å and
# the angles tetrahedral or trigonal; minimisation before any run settles them. The carbon(s) a group is bonded to
# are lifted LIFT_A out of the sheet, towards sp3.
LIFT_A = 0.3
_R = {"c3-oh": 1.43, "oh-ho": 0.97, "c3-c": 1.52, "c-o": 1.21, "c-oh": 1.35, "cx-op": 1.44}
MIN_SHEETS = 2


class OxidationError(CarbonError):
    pass


def _outer(s: System) -> tuple[np.ndarray, np.ndarray]:
    z = s.positions[:, 2]
    top = np.flatnonzero(z > z.max() - 0.5)
    bottom = np.flatnonzero(z < z.min() + 0.5)
    return top, bottom


def counts_for(s: System, densities: dict[str, float]) -> dict[str, int]:
    """Groups per face for ``densities`` (groups per nm² of each face, by group), rounded to the nearest whole
    group."""
    area = float(s.cell.matrix[0, 0] * s.cell.matrix[1, 1]) / 100.0
    bad = sorted(set(densities) - set(GROUPS))
    if bad:
        raise OxidationError(f"groups {bad} are not among {GROUPS}")
    if any(float(v) < 0 for v in densities.values()):
        raise OxidationError("a group density is negative")
    return {g: int(round(float(densities.get(g, 0.0)) * area)) for g in GROUPS}


# the closest two atoms of different groups may come when placed: heavy atoms 2.6 Å, any pair with a hydrogen 1.7 Å
# (an O-H···O hydrogen bond is 1.8-2.0 Å, so a hydroxyl may point at its neighbour's oxygen)
CLASH_HEAVY_A = 2.6
CLASH_H_A = 1.7
CLASH_TRIES = 12      # orientations tried about the normal


def _clearance(s: System, pos: np.ndarray, el: np.ndarray, others: np.ndarray, el_o: np.ndarray) -> float:
    """The smallest distance between ``pos`` and ``others`` less the limit for that pair (negative: a clash)."""
    d = s.cell.minimum_image((pos[:, None, :] - others[None, :, :]).reshape(-1, 3))
    r = np.sqrt(np.einsum("ij,ij->i", d, d)).reshape(len(pos), len(others))
    heavy = (el[:, None] > 1) & (el_o[None, :] > 1)
    return float((r - np.where(heavy, CLASH_HEAVY_A, CLASH_H_A)).min())


def _unit(v: np.ndarray) -> np.ndarray:
    return v / np.linalg.norm(v)


def _group_atoms(g: str, xyz: np.ndarray, carbons: list[int], sign: int, t: np.ndarray, cell):
    """(elements, positions, roles in ROLES order after the sheet carbons, bonds as role pairs)."""
    n = np.array([0.0, 0.0, float(sign)])
    c = xyz[carbons[0]]
    if g == "OH":
        o = c + _R["c3-oh"] * n
        h = o + _R["oh-ho"] * _unit(n * math.cos(math.radians(71.0)) + t * math.sin(math.radians(71.0)))
        return [8, 1], [o, h], [("C*", "O"), ("O", "HO")]
    if g == "COOH":
        cc = c + _R["c3-c"] * n
        o2 = cc + _R["c-o"] * _unit(0.5 * n + 0.866 * t)
        o1 = cc + _R["c-oh"] * _unit(0.5 * n - 0.866 * t)
        h = o1 + _R["oh-ho"] * n
        return [6, 8, 8, 1], [cc, o2, o1, h], [("C*", "C"), ("C", "O="), ("C", "O"), ("O", "HO")]
    bond = cell.minimum_image((xyz[carbons[1]] - c)[None, :])[0]       # the pair may straddle the cell's edge
    mid = c + 0.5 * bond
    half = 0.5 * np.linalg.norm(bond)
    o = mid + math.sqrt(max(_R["cx-op"] ** 2 - half ** 2, 0.5)) * n
    return [8], [o], [("C*", "O"), ("C*2", "O")]


def oxidise(slab: System, per_face: dict[str, int], seed: int = 1) -> tuple[System, list[dict]]:
    """``slab`` (a graphite (001) slab from ``build.carbon.graphite``, at least two sheets) with ``per_face`` groups
    on each outer sheet, at random sites (``seed``). Returns the slab (types in ``gaff_type``, charges not yet set) and
    one record per group: its kind, face, and atom index by role.

    **Where groups may go.** No two groups on neighbouring carbons (user 2026-12-09), nor on carbons that share a
    neighbour: a group's carbons, their neighbours and their neighbours' neighbours are closed to the next group. Two
    groups one carbon apart crowd each other (O–O 1.7 Å, H–H 1.6 Å in a trial) and make terms GAFF2 lacks (c3-ca-cx,
    c3-ca-cx-cx: analogs nobody accepted). Each group is turned about the normal (``CLASH_TRIES`` ways) until it
    clears the groups already placed; a site where no turn clears is passed over for the next."""
    import copy
    if (slab.meta.get("carbon") or {}).get("layers", 0) < MIN_SHEETS:
        raise OxidationError(f"oxidised graphite needs a slab of at least {MIN_SHEETS} sheets (both outer sheets "
                             "carry groups)")
    s = copy.deepcopy(slab)
    rng = np.random.default_rng(seed)
    nb = s.neighbors()
    n_sheet = s.n_atoms
    xyz = s.positions.copy()
    els_all: list[int] = []
    gt = ["ca"] * n_sheet
    groups: list[dict] = []
    top, bottom = _outer(s)
    for sign, face in ((+1, top), (-1, bottom)):
        free = set(int(i) for i in face)
        closed: set[int] = set()
        # epoxides first: they need two adjacent open carbons, which the others use up fastest
        for g in ("epoxide", "COOH", "OH"):
            for _ in range(per_face.get(g, 0)):
                open_ = sorted(free - closed)
                rng.shuffle(open_)
                done = None
                for c in open_:
                    carbons = [c]
                    if g == "epoxide":
                        mates = [int(m) for m in nb[c] if m in free and m not in closed]
                        if not mates:
                            continue
                        carbons.append(int(rng.choice(mates)))
                    lifted = xyz.copy()
                    for k in carbons:
                        lifted[k, 2] += sign * LIFT_A
                    a0 = rng.uniform(0.0, 2.0 * math.pi)
                    for k in range(CLASH_TRIES):
                        ang = a0 + 2.0 * math.pi * k / CLASH_TRIES
                        t = np.array([math.cos(ang), math.sin(ang), 0.0])
                        els, pos, bonds = _group_atoms(g, lifted, carbons, sign, t, s.cell)
                        if not els_all or _clearance(s, np.array(pos), np.array(els), xyz[n_sheet:],
                                                     np.array(els_all)) >= 0.0:
                            done = (carbons, lifted, els, pos, bonds)
                            break
                    if done:
                        break
                if done is None:
                    have = sum(1 for x in groups if x["face"] == ("top" if sign > 0 else "bottom"))
                    raise OxidationError(f"no room for another {g} on the {'top' if sign > 0 else 'bottom'} sheet "
                                         f"after {have} groups (no two groups on neighbouring carbons or on carbons "
                                         f"that share a neighbour, none closer than {CLASH_HEAVY_A} Å between heavy "
                                         f"atoms or {CLASH_H_A} Å with a hydrogen): lower the densities or use a "
                                         "larger slab")
                carbons, xyz, els, pos, bonds = done
                for c in carbons:
                    closed.add(c)
                    for m in nb[c]:
                        closed.add(int(m))
                        closed.update(int(k) for k in nb[m])
                idx = {"C*": carbons[0], **({"C*2": carbons[1]} if g == "epoxide" else {})}
                new = s.add_atoms(els, np.array(pos))
                xyz = np.vstack([xyz, np.array(pos)])
                els_all += list(els)
                gt += [""] * len(new)
                rest = [r for r in ROLES[g] if r not in idx]
                idx.update({r: int(i) for r, i in zip(rest, new)})
                s.add_bonds([(idx[x], idx[y]) for x, y in bonds])
                for r, i in idx.items():
                    gt[i] = TYPES[g][r]
                groups.append({"group": g, "face": "top" if sign > 0 else "bottom", "atoms": idx})
    # the sheet bonds of a group's carbon are single now (sp3)
    bo = s.topology["bonds"]
    hit = {i for rec in groups for k, i in rec["atoms"].items() if k.startswith("C*")}
    for k, (i, j) in enumerate(bo["atoms"]):
        if int(i) in hit or int(j) in hit:
            bo["order"][k] = 1.0
    s.atoms["position"] = s.cell.to_cartesian(s.cell.to_fractional(xyz) % 1.0)
    s.set_column("gaff_type", np.array(gt, dtype=object))
    return s, groups


def set_charges(s: System, groups: list[dict], charges: dict[str, dict[str, float]]) -> None:
    """Each group and its sheet carbon(s) take their fitted charges (``charges``: by group, by role), shifted on the
    sheet carbon so each group is exactly neutral; every other carbon stays 0."""
    q = np.zeros(s.n_atoms)
    missing = sorted({rec["group"] for rec in groups} - set(charges))
    if missing:
        raise OxidationError(f"no fitted charges for {missing}: run molforge carbon-charges for each")
    for rec in groups:
        ch = charges[rec["group"]]
        for role, i in rec["atoms"].items():
            q[i] = float(ch[role])
        q[rec["atoms"]["C*"]] -= sum(float(ch[r]) for r in rec["atoms"])
    s.set_column("charge", q)


def accepted_analogs(groups: list[dict]) -> set[str]:
    from .carbon import IMPROPER_ANALOG
    out = {IMPROPER_ANALOG}
    if any(rec["group"] == "epoxide" for rec in groups):
        out |= set(EPOXIDE_ANALOGS)
    return out


def _terms(atoms: set[int], gt, nb) -> set[tuple]:
    """The bonded terms (by type) among ``atoms`` that touch a group atom (not ``ca``): bonds, angles, proper
    dihedrals, and impropers by centre and sorted neighbours."""
    out: set[tuple] = set()

    def add(kind, ts):
        if any(t != "ca" for t in ts):
            out.add((kind, *min(ts, ts[::-1])) if kind != "i" else (kind, *ts))
    for j in atoms:
        nj = [int(m) for m in nb[j] if m in atoms]
        for i in nj:
            add("b", (gt[i], gt[j]))
        for x in range(len(nj)):
            for y in range(x + 1, len(nj)):
                add("a", (gt[nj[x]], gt[j], gt[nj[y]]))
        if len(nj) == 3:
            add("i", (gt[j], *sorted(gt[m] for m in nj)))
        for k in nj:
            if k < j:
                continue
            for i in nj:
                if i == k:
                    continue
                for m in nb[k]:
                    m = int(m)
                    if m in atoms and m != j and m != i:
                        add("d", (gt[i], gt[j], gt[k], gt[m]))
    return out


def _term_reference(s: System) -> System:
    """What parmchk2 needs to see every term of ``s`` (it takes minutes on thousands of atoms). Every term that touches
    a group lies within three bonds of that group's atoms; most groups' neighbourhoods repeat the same terms, so they
    are taken one at a time, each only if it adds a term the ones before lack, until every term of the slab is seen
    (exact: the union covers the slab's terms). A small graphite beside them gives the bare sheet's terms. Types and
    bonds only; parmchk2 does not read the coordinates."""
    from .carbon import graphite
    gt = np.asarray(s.atoms["gaff_type"], dtype=object)
    nb = s.neighbors()
    nonca = set(int(i) for i in np.flatnonzero(gt != "ca"))
    # the groups: connected sets of non-ca atoms (groups never share a carbon)
    seen: set[int] = set()
    regions = []
    for i in sorted(nonca):
        if i in seen:
            continue
        comp, stack = set(), [i]
        while stack:
            a = stack.pop()
            if a in comp:
                continue
            comp.add(a)
            stack += [int(m) for m in nb[a] if int(m) in nonca and int(m) not in comp]
        seen |= comp
        region, shell = set(comp), set(comp)
        for _ in range(3):
            shell = {int(m) for a in shell for m in nb[a]} - region
            region |= shell
        regions.append(region)
    need = _terms(set().union(*regions), gt, nb)
    have: set[tuple] = set()
    keep: set[int] = set()
    for region in regions:
        t = _terms(region, gt, nb)
        if t - have:
            keep |= region
            have |= t
        if need <= have:
            break
    order = sorted(keep)
    at = {i: k for k, i in enumerate(order)}
    sheet = graphite(2, 2, 2)
    ref = System("terms")
    ref.add_atoms(np.asarray(s.atoms["element"])[order], s.positions[order])
    bo = s.topology["bonds"]
    pairs = [(at[int(i)], at[int(j)]) for i, j in bo["atoms"] if int(i) in at and int(j) in at]
    orders = [float(o) for (i, j), o in zip(bo["atoms"], bo["order"]) if int(i) in at and int(j) in at]
    ref.add_bonds(pairs, orders)
    n0 = ref.n_atoms
    ref.add_atoms(np.asarray(sheet.atoms["element"]), sheet.positions + 100.0)
    ref.add_bonds(np.asarray(sheet.topology["bonds"]["atoms"]) + n0, sheet.topology["bonds"]["order"])
    ref.set_column("gaff_type", np.array(list(gt[order]) + ["ca"] * sheet.n_atoms, dtype=object))
    return ref


def type_oxidised(s: System, groups: list[dict], charges: dict, lj: str = "gaff", workdir=None):
    """GAFF2 terms for the oxidised slab from its ``gaff_type`` column: parmchk2 once on the slab's atoms near its
    groups (``_term_reference``), every analog outside the accepted ones refused,
    the sheet carbons' Lennard-Jones GAFF1's when ``lj`` is "gaff" (the groups keep GAFF2's), the fitted charges."""
    import tempfile

    from ..ff.gaff import parametrize_typed, run_parmchk2, write_typed_mol2
    from .carbon import LJ_CHOICES, _use_lj
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="molforge_carbon_ox_"))
    ref = wd / "reference"
    ref.mkdir(parents=True, exist_ok=True)
    piece = _term_reference(s)
    write_typed_mol2(piece, list(piece.atoms["gaff_type"]), ref / "typed.mol2")
    fm = run_parmchk2(ref, "gaff2")
    set_charges(s, groups, charges)
    r = parametrize_typed(s, list(s.atoms["gaff_type"]), workdir=wd, allow_analogs=True, frcmod=fm)
    errors = [str(i) for i in r.issues if i.severity == "error"]
    if errors:
        raise OxidationError(f"{s.name}: {len(errors)} terms could not be typed: " + "; ".join(errors[:4]))
    other = sorted(set(r.analog_terms) - accepted_analogs(groups))
    if other:
        raise OxidationError(f"{s.name}: analog terms outside the accepted ones: {other}")
    if lj not in LJ_CHOICES:
        raise OxidationError(f"lj: {lj!r} is not one of {sorted(LJ_CHOICES)}")
    if lj != "gaff2":
        _use_lj(s, lj, labels={"ca"})
    return r


def oxygen_ratio(s: System) -> dict:
    """O/C of the outer sheets (the oxygens over the two outer sheets' carbons, as a surface-sensitive XPS estimate
    reads it) and of the whole slab."""
    el = np.asarray(s.atoms["element"])
    n_o, n_c = int((el == 8).sum()), int((el == 6).sum())
    rec = s.meta.get("carbon") or {}
    outer = 2 * int(rec.get("atoms", n_c)) // max(int(rec.get("layers", 1)), 1)
    return {"O_per_C_outer": round(n_o / max(outer, 1), 4), "O_per_C_slab": round(n_o / max(n_c, 1), 4)}
