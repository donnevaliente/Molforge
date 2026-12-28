"""Cellulose crystals with GAFF2 types and charges from an oligomer (ADR-0032 §1–2; user 2026-12-03).

* **Residues** (``name_residues``): every β-(1→4)-linked glucose residue of a structure, found by its pyranose ring,
  with its atoms named C1–C6, O2–O6, H1–H5, H61, H62, HO2, HO3, HO6 (21 atoms, C₆H₁₀O₅). The glycosidic O4 belongs to
  the residue whose C4 it is bonded to. Chain ends carry caps: HO4 (the non-reducing end's C4–OH) and O1, HO1 (the
  reducing end's C1–OH). H61 and H62 are told apart by their handedness about C6, the same in every residue of a
  crystal.
* **The oligomer** (``cut_oligomer``): four consecutive residues of one chain of the crystal, at the crystal's
  geometry, capped as cellotetraose: the cap atoms sit where the next residue's atoms were (O1 at the old O4′, HO1
  and HO4 0.97 Å from their O towards the old neighbour). Its configuration is the crystal's.
* **Types and charges** (``residue_table``): antechamber types the oligomer; the charge method is the project's
  (RESP by default, on the lowest-energy conformer). For RESP, the charges of the first residue with its cap and of
  the two middle residues are each constrained to sum to zero (``respgen`` groups, as for polymers), so the last
  residue with its cap is neutral too. Every residue of the crystal takes the two middle residues' types (they must
  agree) and the mean of their charges, shifted to sum to exactly zero (the shift is reported).
* **The crystal** (``parametrize_crystal``): the table applied by atom name, then GAFF2's terms for every bond, angle
  and torsion (``parametrize_typed`` with the oligomer's parmchk2 result: the crystal's terms are the oligomer's
  interior terms, so nothing is looked up that the oligomer did not have).
* **Ring bonds fitted to QM** (``fit_ring_bonds``, user 2026-12-05): GAFF2's ring C–C bonds sit 0.02–0.05 Å longer
  than QM and the chain comes out 2.5 % long. r₀ of ``FIT_LABELS`` is fitted (``ff.bond_fit``) to the QM geometry of an
  oligomer cut from the crystal, its glycosidic, ω and hydroxyl torsions held at the crystal's values on both sides
  (``held_dihedrals``); k stays GAFF2's. The fit is kept in the prepared file (``set_bond_fit``) and every crystal,
  slab and surface built from it carries it (``parametrize_crystal``).
* **As a surface** (``surface_labels``): the same parameters under labels with a suffix (``c3_cel``), so the slab's
  types are its own in a box with a GAFF2 network (``NetworkFF.with_surface``: a surface never reacts).
"""
from __future__ import annotations

import copy
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..model.system import System

RESIDUE = ("C1", "C2", "C3", "C4", "C5", "C6", "O2", "O3", "O4", "O5", "O6",
           "H1", "H2", "H3", "H4", "H5", "H61", "H62", "HO2", "HO3", "HO6")
CAPS = ("O1", "HO1", "HO4")
OLIGOMER = 4
OH_BOND = 0.97
SUFFIX = "_cel"


class CelluloseError(ValueError):
    pass


@dataclass
class Residues:
    index: np.ndarray                 # residue of each atom (-1: none)
    names: np.ndarray                 # atom name within its residue ("" for none)
    n: int
    next: dict[int, int] = field(default_factory=dict)      # residue -> the residue its C1 is bonded to (via O4')
    atoms: list[dict[str, int]] = field(default_factory=list)

    def of(self, r: int) -> list[int]:
        return sorted(self.atoms[r].values())


def _vec(s: System, i: int, j: int) -> np.ndarray:
    d = s.positions[j] - s.positions[i]
    return s.cell.minimum_image(d) if s.cell is not None else d


def name_residues(s: System, allow_other: bool = False) -> Residues:
    """The glucose residues of ``s`` (see the module text). Raises ``CelluloseError`` for an incomplete residue, and
    for atoms in no residue unless ``allow_other``."""
    nb = s.neighbors()
    z = np.asarray(s.elements, int)
    C, O, H = 6, 8, 1

    def of(i, el, exclude=()):
        return [j for j in nb[i] if z[j] == el and j not in exclude]

    rings = []
    seen = set()
    for o5 in np.flatnonzero(z == O):
        cs = of(o5, C)
        if len(cs) != 2 or len(nb[o5]) != 2:
            continue
        # a path of five carbons from one neighbour of O5 to the other
        for start, end in ((cs[0], cs[1]),):
            stack = [(start, [start])]
            while stack:
                a, path = stack.pop()
                if len(path) == 5:
                    if a == end:
                        key = frozenset(path)
                        if key not in seen:
                            seen.add(key)
                            rings.append((int(o5), path))
                    continue
                for c in of(a, C):
                    if c not in path and (c != end or len(path) == 4):
                        stack.append((c, path + [c]))
    index = np.full(s.n_atoms, -1)
    names = np.array([""] * s.n_atoms, dtype=object)
    res_atoms: list[dict[str, int]] = []
    problems = []
    for o5, path in rings:
        ends = (path[0], path[-1])
        exo_o = {e: of(e, O, (o5,)) for e in ends}
        exo_c = {e: of(e, C, path) for e in ends}
        c1 = [e for e in ends if exo_o[e] and not exo_c[e]]
        c5 = [e for e in ends if exo_c[e] and not exo_o[e]]
        if len(c1) != 1 or len(c5) != 1:
            continue                                         # not an aldopyranose ring of this kind
        ring = path if path[0] == c1[0] else path[::-1]      # C1, C2, C3, C4, C5
        r = len(res_atoms)
        a: dict[str, int] = {f"C{k + 1}": int(ring[k]) for k in range(5)}
        a["O5"] = o5
        try:
            (c6,) = of(a["C5"], C, ring)
            a["C6"] = int(c6)
            for k, cn in ((2, "C2"), (3, "C3"), (4, "C4")):
                (ox,) = of(a[cn], O)
                a[f"O{k}"] = int(ox)
            (o6,) = of(c6, O)
            a["O6"] = int(o6)
            for k in range(1, 6):
                (hx,) = of(a[f"C{k}"], H)
                a[f"H{k}"] = int(hx)
            h6 = of(c6, H)
            if len(h6) != 2:
                raise ValueError
            hand = [np.dot(np.cross(_vec(s, c6, a["C5"]), _vec(s, c6, a["O6"])), _vec(s, c6, h)) for h in h6]
            a["H61"], a["H62"] = (int(h6[0]), int(h6[1])) if hand[0] > 0 else (int(h6[1]), int(h6[0]))
            for k in (2, 3, 6):
                (hx,) = of(a[f"O{k}"], H)
                a[f"HO{k}"] = int(hx)
            h4 = of(a["O4"], H)
            if h4:
                a["HO4"] = int(h4[0])
            (o1,) = of(a["C1"], O, (o5,))
            h1 = of(o1, H)
            if h1:                                           # a reducing end: C1–OH
                a["O1"], a["HO1"] = int(o1), int(h1[0])
        except ValueError:
            problems.append(f"the ring at atom {o5 + 1} is not a complete glucose residue (C₆H₁₀O₅ with its hydrogens)")
            continue
        res_atoms.append(a)
        for nm, i in a.items():
            if index[i] >= 0:
                problems.append(f"atom {i + 1} is in two residues")
            index[i] = r
            names[i] = nm
    if problems:
        raise CelluloseError("; ".join(problems[:5]))
    if not res_atoms:
        raise CelluloseError(f"{s.name}: no glucose residue found")
    other = np.flatnonzero(index < 0)
    if len(other) and not allow_other:
        raise CelluloseError(f"{s.name}: {len(other)} atoms belong to no glucose residue (first: atom {other[0] + 1})")
    nxt = {}
    for r, a in enumerate(res_atoms):
        (o_link,) = [j for j in nb[a["C1"]] if j != a["O5"] and z[j] == O]
        if "O1" not in a and index[o_link] >= 0 and names[o_link] == "O4":
            nxt[r] = int(index[o_link])
    return Residues(index, names, len(res_atoms), nxt, res_atoms)


# --------------------------------------------------------------------------- the oligomer
def cut_oligomer(s: System, n: int = OLIGOMER, name: str = "cellotetraose") -> tuple[System, list[list[int]]]:
    """``n`` consecutive residues of one chain of ``s`` (a crystal with infinite chains: its cell repeated along c if
    a chain has fewer than ``n + 1`` residues), capped, at the crystal's geometry. Returns the molecule and its
    residues' atom lists, the caps with their residue (non-reducing end first)."""
    from ..model.system import supercell
    res = name_residues(s)
    if s.cell is not None:
        per_chain = _residues_per_chain(res)
        if per_chain < n + 1:
            reps = -(-(n + 1) // per_chain)
            s = supercell(s, (1, 1, reps))
            res = name_residues(s)
    prev = {v: k for k, v in res.next.items()}
    start = next(iter(sorted(res.next)))
    chain = [start]
    while len(chain) < n:
        nxt_r = prev.get(chain[-1])                    # the residue whose C1 is bonded to this one's O4
        if nxt_r is None or nxt_r in chain:
            raise CelluloseError("no chain of four consecutive residues found")
        chain.append(nxt_r)
    # chain runs from the reducing side to the non-reducing side; turn it so the non-reducing end is first
    chain = chain[::-1]
    keep = []
    for r in chain:
        keep += res.of(r)
    keep_set = set(keep)
    order = {old: k for k, old in enumerate(keep)}
    # whole molecule: positions by walking the bonds with minimum images
    nb = s.neighbors()
    pos = {keep[0]: s.positions[keep[0]].copy()}
    stack = [keep[0]]
    while stack:
        a = stack.pop()
        for b in nb[a]:
            if b in keep_set and b not in pos:
                pos[b] = pos[a] + _vec(s, a, b)
                stack.append(b)
    out = System(name)
    el = [int(s.elements[i]) for i in keep]
    out.add_atoms(el, np.array([pos[i] for i in keep]))
    bonds = [(order[int(i)], order[int(j)]) for i, j in s.topology["bonds"]["atoms"] if i in keep_set and j in keep_set]
    out.add_bonds(bonds)
    first, last = res.atoms[chain[0]], res.atoms[chain[-1]]
    # non-reducing end: O4 of the first residue lost its C1' (of the residue before it)
    c1_prev = [j for j in nb[first["O4"]] if j not in keep_set and int(s.elements[j]) == 6]
    o4 = pos[first["O4"]]
    h4 = o4 + OH_BOND * _unit(_vec(s, first["O4"], c1_prev[0]))
    # reducing end: C1 of the last residue lost its O4'' (of the residue after it)
    o_next = [j for j in nb[last["C1"]] if j not in keep_set and int(s.elements[j]) == 8]
    o1 = pos[last["C1"]] + _vec(s, last["C1"], o_next[0])
    c4_next = [j for j in nb[o_next[0]] if j != last["C1"] and int(s.elements[j]) == 6]
    h1 = o1 + OH_BOND * _unit(_vec(s, o_next[0], c4_next[0]))
    k = out.add_atoms([1, 8, 1], np.array([h4, o1, h1]))
    out.add_bonds([(order[first["O4"]], int(k[0])), (order[last["C1"]], int(k[1])), (int(k[1]), int(k[2]))])
    out.set_column("formal_charge", np.zeros(out.n_atoms, np.int8))
    groups = [[order[i] for i in res.of(r)] for r in chain]
    groups[0].append(int(k[0]))
    groups[-1] += [int(k[1]), int(k[2])]
    out.meta["oligomer_of"] = {"crystal": (s.meta.get("crystal") or {}).get("file"), "residues": n}
    return out, groups


def _unit(v: np.ndarray) -> np.ndarray:
    return v / np.linalg.norm(v)


def _residues_per_chain(res: Residues) -> int:
    """Residues in one chain of the structure (following next until it closes or ends)."""
    best = 0
    for start in range(res.n):
        k, r, seen = 0, start, set()
        while r is not None and r not in seen:
            seen.add(r)
            k += 1
            r = res.next.get(r)
        best = max(best, k)
    return best


def residue_table(olig: System, groups: list[list[int]]) -> dict:
    """{atom name: {"type", "charge"}} of an interior residue, from a typed and charged oligomer whose residues are
    ``groups`` (``cut_oligomer``), and the agreement of its two middle residues."""
    res = name_residues(olig)
    gt = np.asarray(olig.atoms["gaff_type"]).astype(str)
    q = np.asarray(olig.atoms["charge"], float)
    mids = groups[1:-1]
    if len(mids) < 2:
        raise CelluloseError("the oligomer needs two interior residues")
    per = []
    for g in mids[:2]:
        r = int(res.index[g[0]])
        per.append({nm: int(i) for nm, i in res.atoms[r].items()})
    if set(per[0]) != set(RESIDUE) or set(per[1]) != set(RESIDUE):
        raise CelluloseError("an interior residue of the oligomer has caps or misses atoms")
    differ = [f"{nm}: {gt[per[0][nm]]} / {gt[per[1][nm]]}" for nm in RESIDUE if gt[per[0][nm]] != gt[per[1][nm]]]
    if differ:
        raise CelluloseError("the two middle residues of the oligomer have different GAFF2 types: " + "; ".join(differ))
    qa = np.array([q[per[0][nm]] for nm in RESIDUE])
    qb = np.array([q[per[1][nm]] for nm in RESIDUE])
    mean = (qa + qb) / 2
    shift = float(mean.sum() / len(mean))
    mean -= shift
    return {"residue": {nm: {"type": str(gt[per[0][nm]]), "charge": float(mean[k])} for k, nm in enumerate(RESIDUE)},
            "middle_residue_sums": [float(qa.sum()), float(qb.sum())],
            "largest_middle_difference": float(np.max(np.abs(qa - qb))),
            "shift_per_atom": shift}


FIT_MINIMA = 2      # user 2026-12-05: fit the two HF minima jointly (one minimum left the buried ring atoms 0.34 e apart)


def middle_ties(olig: System, groups: list[list[int]]) -> list[list[int]]:
    """For each residue atom name, its index in the oligomer's second and third residues: the pairs RESP holds equal.
    One fit to one minimum left the buried ring atoms of the two identical middle residues up to 0.34 e apart
    (C3, C5, O5, C1; 2026-12-05)."""
    res = name_residues(olig)
    per = [res.atoms[int(res.index[g[0]])] for g in groups[1:3]]
    if len(per) < 2 or set(per[0]) != set(RESIDUE) or set(per[1]) != set(RESIDUE):
        raise CelluloseError("the oligomer needs two interior residues with every atom named")
    return [[int(per[0][nm]), int(per[1][nm])] for nm in RESIDUE]


def parametrize_oligomer(olig: System, groups: list[list[int]], charge_method: str = "resp", workdir=None, log=None,
                         confirm=None, allow_analogs: bool = False, qm_results=None) -> tuple[dict, object]:
    """Type and charge the oligomer (RESP groups as in the module text) and return the residue table, with the
    parmchk2 result's text and the charge record, and the typing result."""
    from .. import workflow as wf
    resp_like = charge_method in ("resp", "resp_multi")
    fit = resp_like or bool(qm_results)
    ties = middle_ties(olig, groups) if fit else None
    # residue 3's "sums to zero" is implied by the ties (it equals residue 2's), so it is left out: a redundant
    # constraint makes resp's system singular. The fourth residue follows from the total.
    cg = [(g, 0.0) for g in groups[:2]] if fit else None
    res = wf.parametrize(olig, "resp" if qm_results else charge_method, allow_analogs=allow_analogs, log=log,
                         workdir=workdir, confirm=confirm, charge_groups=cg, qm_results=qm_results,
                         resp_conformers=FIT_MINIMA if fit else None, resp_weighting="equal",
                         charge_equivalent=ties, resp_mirrors=False)
    if not res.ok:
        raise CelluloseError("the oligomer could not be typed: " + "; ".join(str(i) for i in res.issues if
                                                                            i.severity == "error")[:600])
    table = residue_table(olig, groups)
    if fit:
        table["fit"] = (f"two-stage RESP with the two middle residues held equal atom by atom, over the lowest "
                        f"{FIT_MINIMA} HF/6-31G* minima with equal weights (Cieplak et al. 1995; user 2026-12-05)")
    if not resp_like and not qm_results:
        table["note"] = "charges without group constraints (a preview method): each residue shifted to zero"
    fr = Path(res.workdir) / "all.frcmod"
    table["frcmod"] = fr.read_text(encoding="utf-8")
    table["charges"] = dict(olig.meta.get("charges") or {"method": charge_method})
    table["oligomer"] = {"residues": len(groups), "atoms": olig.n_atoms, "analog_terms": list(res.analog_terms),
                         "refit_terms": list(res.refit_terms), "equivalent_terms": list(res.equivalent_terms)}
    table["allow_analogs"] = allow_analogs
    return table, res


def parametrize_crystal(s: System, table: dict, workdir=None, charge_set: dict | None = None) -> object:
    """``s`` (a crystal, a supercell or a slab of infinite chains) typed and charged from ``table``; with
    ``charge_set`` (an entry of the prepared file's ``charge_sets``, ADR-0046 d) its residue charges instead of the
    table's, labelled with the set's own label."""
    import tempfile

    from ..ff.amber import parse_frcmod
    from ..ff.gaff import parametrize_typed
    res = name_residues(s)
    if (res.names == "").any() or any(set(a) != set(RESIDUE) for a in res.atoms):
        raise CelluloseError(f"{s.name}: a residue has caps or atoms missing: the chains must be infinite")
    rt = table["residue"]
    gtypes = [rt[str(nm)]["type"] for nm in res.names]
    qmap = charge_set["residue"] if charge_set else {k: v["charge"] for k, v in rt.items()}
    q = np.array([qmap[str(nm)] for nm in res.names], float)
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="molforge_cellulose_"))
    wd.mkdir(parents=True, exist_ok=True)
    (wd / "oligomer.frcmod").write_text(table["frcmod"], encoding="utf-8")
    fm = parse_frcmod(wd / "oligomer.frcmod")
    r = parametrize_typed(s, gtypes, frcmod=fm, workdir=wd, allow_analogs=bool(table.get("allow_analogs")))
    if table.get("bond_fit"):
        from ..ff import bond_fit
        done = bond_fit.apply(s, table["bond_fit"])
        s.meta["bond_fit"] = {lb: table["bond_fit"]["r0"][lb] for lb in done}
    s.set_column("charge", q)
    s.set_column("residue_name", np.array([str(x) for x in res.names], dtype=object))
    if charge_set:
        s.meta["charges"] = {"method": charge_set["label"], "set": charge_set.get("name"),
                             "note": charge_set.get("note", "")}
        return r
    ch = table.get("charges") or {}
    s.meta["charges"] = {**({"model": ch["model"], "version": ch.get("version")} if ch.get("model") else {}),
                         "method": f"cellulose residue from the {table.get('oligomer', {}).get('residues', OLIGOMER)}-mer: "
                                   f"{ch.get('method', '?')}",
                         "note": (table.get("fit", "") + "; " if table.get("fit") else "")
                                 + f"mean of the two middle residues (largest difference "
                                 f"{table['largest_middle_difference']:.4f} e), shifted by "
                                 f"{table['shift_per_atom']:+.5f} e per atom to sum to zero"}
    return r


def surface_labels(s: System, suffix: str = SUFFIX) -> None:
    """Rename every type of ``s`` with ``suffix`` (``c3`` → ``c3_cel``; bonded labels part by part, bonds sorted as
    ``NetworkFF`` rebuilds them), parameters unchanged."""
    for kind, tt in s.types.items():
        for row in tt.rows:
            parts = row.label.split("-")
            new = [p + suffix for p in parts]
            if kind == "bond":
                new = sorted(new)
            row.label = "-".join(new)
        tt._index = {r.label: i for i, r in enumerate(tt.rows)}
    s.set_column("gaff_type", np.array([str(x) + suffix for x in s.atoms["gaff_type"]], dtype=object))


# --------------------------------------------------------------------------- ring bonds fitted to QM
FIT_LABELS = ("c6-c6", "c3-c6", "c6-os")     # user 2026-12-05: the ring C-C, C5-C6 and the ring/glycosidic C-O


def held_dihedrals(s: System, res: Residues) -> list[tuple[tuple[int, int, int, int], float, str]]:
    """The dihedrals a QM or MM optimisation of an oligomer holds at ``s``'s values (the crystal's, for a cut
    oligomer): φ (O5–C1–O4′–C4′) and ψ (C1–O4′–C4′–C3′) of every link, ω (O5–C5–C6–O6) and the hydroxyl torsions
    (HO2–O2–C2–C1, HO3–O3–C3–C2, HO6–O6–C6–C5) of every residue, and the caps' (HO4–O4–C4–C3, HO1–O1–C1–O5).
    Rings, bonds and angles stay free. 0-based atoms, degrees, a name."""
    from ..engine.held import dihedral
    x = s.positions
    out = []

    def add(q, name):
        out.append((tuple(int(a) for a in q), dihedral(x, *q), name))
    for r in sorted(res.next):
        a, b = res.atoms[r], res.atoms[res.next[r]]
        add((a["O5"], a["C1"], b["O4"], b["C4"]), f"phi {r + 1}-{res.next[r] + 1}")
        add((a["C1"], b["O4"], b["C4"], b["C3"]), f"psi {r + 1}-{res.next[r] + 1}")
    for r, a in enumerate(res.atoms):
        add((a["O5"], a["C5"], a["C6"], a["O6"]), f"omega {r + 1}")
        add((a["HO2"], a["O2"], a["C2"], a["C1"]), f"HO2 {r + 1}")
        add((a["HO3"], a["O3"], a["C3"], a["C2"]), f"HO3 {r + 1}")
        add((a["HO6"], a["O6"], a["C6"], a["C5"]), f"HO6 {r + 1}")
        if "HO4" in a:
            add((a["HO4"], a["O4"], a["C4"], a["C3"]), f"HO4 {r + 1}")
        if "HO1" in a:
            add((a["HO1"], a["O1"], a["C1"], a["O5"]), f"HO1 {r + 1}")
    return out


def fit_oligomer(rec: dict, n: int) -> tuple[System, list[list[int]], Residues, list]:
    """The oligomer of ``n`` residues a ring-bond fit uses: cut from the prepared crystal at its geometry (the QM
    input's atom order), its residues and its held dihedrals."""
    name = {2: "cellobiose", 3: "cellotriose", 4: "cellotetraose"}.get(n, f"cello{n}")
    olig, groups = cut_oligomer(crystal_of(rec), n, name)
    res = name_residues(olig)
    return olig, groups, res, held_dihedrals(olig, res)


def fit_ring_bonds(rec: dict, n: int, x_qm: np.ndarray, charges, workdir, level: str, source: str,
                   charge_text: str, labels=FIT_LABELS, interior_only: bool | None = None, log=None,
                   charge_model: str = "resp"):
    """r₀ of ``labels`` fitted to the QM geometry ``x_qm`` of the ``n``-residue oligomer (``fit_oligomer``'s atoms,
    optimised with its held dihedrals). ``charges``: the oligomer's own (its RESP). Types are the oligomer's GAFF2
    types, which must equal the residue table's on every residue atom away from the caps. ``interior_only`` (default:
    for four residues or more) counts only bonds inside the residues without caps."""
    from .. import workflow as wf
    from ..ff import bond_fit
    from ..ff.charges import charge_set
    olig, groups, res, holds = fit_oligomer(rec, n)
    if x_qm.shape != olig.positions.shape:
        raise CelluloseError(f"the QM geometry has {len(x_qm)} atoms, the {olig.name} {olig.n_atoms}")
    wd = Path(workdir)
    r = wf.parametrize(olig, "gasteiger", allow_analogs=True, workdir=wd / "types")   # types only; charges below
    if not r.ok:
        raise CelluloseError("the oligomer could not be typed: " + "; ".join(str(i) for i in r.issues)[:400])
    olig.set_column("charge", np.asarray(charges, float))
    gt = np.asarray(olig.atoms["gaff_type"]).astype(str)
    rt = rec["table"]["residue"]
    caps_near = {i for a in res.atoms for nm, i in a.items() if nm in CAPS}
    caps_near |= {j for i in caps_near for j in olig.neighbors()[i]}
    differ = [f"{res.names[i]} {gt[i]}/{rt[res.names[i]]['type']}" for i in range(olig.n_atoms)
              if i not in caps_near and res.names[i] in rt and gt[i] != rt[res.names[i]]["type"]]
    if differ:
        raise CelluloseError("the oligomer's types differ from the residue table's: " + "; ".join(differ[:5]))
    inner = interior_only if interior_only is not None else n >= 4
    keep = {i for g in groups[1:-1] for i in g} if inner else None
    names = [f"{res.names[i]}{int(res.index[i]) + 1}" for i in range(olig.n_atoms)]
    fit = bond_fit.fit_r0(olig, x_qm, [(q, v) for q, v, _ in holds], labels, wd / "fit",
                          select=(lambda i, j: i in keep and j in keep) if keep else None, level=level,
                          source=source, charges=charge_text, names=names, log=log,
                          charge_set=charge_set(charge_model) if charge_model else None)
    if inner:
        fit.notes.append(f"only bonds inside residues {', '.join(str(k + 2) for k in range(len(groups) - 2))} count "
                         "(no cap among their atoms)")
    return fit


def set_bond_fit(prepared, fit) -> dict:
    """Keep ``fit`` (a ``bond_fit.BondFit``) in the prepared file. A lattice check made with other bond lengths is
    moved to ``lattice_checks_before`` (the surface is refused until the check is run again)."""
    p = Path(prepared)
    rec = json.loads(p.read_text(encoding="utf-8"))
    d = fit.to_dict() if hasattr(fit, "to_dict") else dict(fit)
    old = rec["table"].get("bond_fit")
    if rec.get("lattice_check"):
        rec.setdefault("lattice_checks_before", []).append({**rec.pop("lattice_check"),
                                                            "bond_fit": (old or {}).get("r0")})
    rec["table"]["bond_fit"] = d
    p.write_text(json.dumps(rec, indent=1, default=float), encoding="utf-8")
    return rec


# --------------------------------------------------------------------------- the prepared surface (a JSON file)
def save_prepared(path: str | Path, cif: str | Path, keep: str | None, table: dict, extra: dict | None = None) -> Path:
    """The prepared cellulose: the CIF (its path and sha256), the arrangement, the residue table and its parmchk2
    text. ``load_model`` of the ``gaff2_cellulose`` force field rebuilds any slab of it from this file."""
    import hashlib
    cif = Path(cif).resolve()
    rec = {"version": 1, "cif": str(cif), "cif_sha256": hashlib.sha256(cif.read_bytes()).hexdigest(), "keep": keep,
           "table": table, **(extra or {})}
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(rec, indent=1), encoding="utf-8")
    return p


def load_prepared(path: str | Path) -> dict:
    import hashlib
    rec = json.loads(Path(path).read_text(encoding="utf-8"))
    cif = Path(rec["cif"])
    if not cif.exists():
        raise CelluloseError(f"the crystal file {cif} of {Path(path).name} is missing")
    if hashlib.sha256(cif.read_bytes()).hexdigest() != rec["cif_sha256"]:
        raise CelluloseError(f"{cif.name} changed since {Path(path).name} was prepared: prepare it again")
    return rec


DEFAULT_CHARGES = "default"


def charge_set_names(rec: dict) -> list[str]:
    """The charge sets of a prepared file: ``default`` (the residue table's, from the cellotetraose) first, then the
    labelled sets added with ``add_charge_set`` (ADR-0046 d)."""
    return [DEFAULT_CHARGES, *sorted((rec.get("charge_sets") or {}).keys())]


def charge_set(rec: dict, name: str | None) -> dict | None:
    """The set ``name`` (None or ``default``: the residue table's, returned as None)."""
    if not name or name == DEFAULT_CHARGES:
        return None
    sets = rec.get("charge_sets") or {}
    if name not in sets:
        raise CelluloseError(f"no charge set {name!r} in this prepared cellulose (it has: "
                             f"{', '.join(charge_set_names(rec))})")
    return {**sets[name], "name": name}


def residue_charges_from(rec: dict, positions: np.ndarray, symbols: list[str], charges, cell=None) -> dict:
    """Per-residue charges by atom name from a charge set on a unit cell of this prepared crystal (relaxed or not):
    each atom matched to the CIF's by element and nearest position (minimum image, one to one), the residues named,
    each name's charge the mean over the cell's residues. Returns the names' charges shifted to sum to zero, the
    shift, the largest spread of one name between residues and the largest matching distance."""
    from scipy.optimize import linear_sum_assignment
    s = crystal_of(rec)
    sym = list(s.symbols())
    if len(sym) != len(symbols) or sorted(sym) != sorted(symbols):
        raise CelluloseError(f"the charges are for {len(symbols)} atoms that are not this crystal's unit cell "
                             f"({len(sym)} atoms)")
    cm = np.asarray(cell if cell is not None else s.cell.matrix, float)
    inv = np.linalg.inv(cm)
    pos, symb, q = np.asarray(positions, float), np.array(symbols), np.asarray(charges, float)
    order = np.empty(len(sym), dtype=int)
    worst = 0.0
    for el in sorted(set(sym)):
        ia = np.flatnonzero(np.array(sym) == el)
        ib = np.flatnonzero(symb == el)
        df = (pos[ib][None, :, :] - s.positions[ia][:, None, :]) @ inv
        df -= np.round(df)
        cost = np.linalg.norm(df @ cm, axis=2)
        r, c = linear_sum_assignment(cost)
        order[ia[r]] = ib[c]
        worst = max(worst, float(cost[r, c].max()))
    if worst > 1.0:
        raise CelluloseError(f"an atom is {worst:.2f} Å from every atom of its element in the crystal: not this cell")
    res = name_residues(s)
    per: dict[str, list[float]] = {nm: [] for nm in RESIDUE}
    for i in range(len(sym)):
        per[str(res.names[i])].append(float(q[order[i]]))
    mean = {nm: float(np.mean(v)) for nm, v in per.items()}
    shift = -sum(mean.values()) / len(mean)
    return {"residue": {nm: v + shift for nm, v in mean.items()}, "shift_per_atom": shift,
            "largest_spread": max(max(v) - min(v) for v in per.values()), "match_max_A": worst}


def add_charge_set(path: str | Path, name: str, residue: dict, label: str, note: str = "",
                   source: dict | None = None) -> dict:
    """Add (or replace) a labelled charge set in a prepared cellulose file (ADR-0046 d). The residue table's
    charges stay the default; a slab takes the set only when asked for it by name."""
    if name == DEFAULT_CHARGES or not name.replace("_", "").replace("-", "").isalnum():
        raise CelluloseError(f"charge set name {name!r}: letters, digits, - and _, not {DEFAULT_CHARGES!r}")
    if set(residue) != set(RESIDUE):
        raise CelluloseError(f"a charge set needs every residue atom: missing {sorted(set(RESIDUE) - set(residue))}")
    total = sum(residue.values())
    if abs(total) > 1e-6:
        raise CelluloseError(f"the residue's charges sum to {total:+.6f}, not zero")
    p = Path(path)
    rec = json.loads(p.read_text(encoding="utf-8"))
    rec.setdefault("charge_sets", {})[name] = {"residue": {k: float(v) for k, v in residue.items()}, "label": label,
                                               "note": note, "source": source or {}}
    p.write_text(json.dumps(rec, indent=1), encoding="utf-8")
    return rec["charge_sets"][name]


def crystal_of(rec: dict) -> System:
    from .chain_crystal import read_crystal
    return read_crystal(rec["cif"], keep=rec.get("keep"))


def bulk(rec: dict, reps=(4, 4, 4), workdir=None) -> System:
    """The typed bulk crystal (the lattice check's box)."""
    from ..model.system import supercell
    s = supercell(crystal_of(rec), reps)
    s.meta["crystal"] = copy.deepcopy(crystal_of(rec).meta.get("crystal"))
    r = parametrize_crystal(s, rec["table"], workdir)
    if not r.ok:
        raise CelluloseError("; ".join(str(i) for i in r.issues if i.severity == "error")[:600])
    return s


# --------------------------------------------------------------------------- preparation and the lattice check (§3)
LENGTH_TOL, GAMMA_TOL_DEG, DENSITY_TOL = 0.02, 2.0, 0.02        # user 2026-12-03 (ADR-0032 ⚑ d)
SHEET_SHIFT_A = 2.0          # a chain axis this far from its lattice site (after the box's own change) left its sheet


def prepare(cif, out_json, keep: str | None = "A", charge_method: str = "resp", face: str = "110", workdir=None,
            log=None, confirm=None, qm_results=None, allow_analogs: bool = False) -> Path:
    """Read the crystal, cut the capped oligomer, type and charge it, and save the prepared cellulose (no lattice
    check yet: ``lattice_check`` adds it)."""
    import datetime

    from .chain_crystal import read_crystal
    s = read_crystal(cif, keep=keep)
    wd = Path(workdir) if workdir else None
    olig, groups = cut_oligomer(s)
    table, _ = parametrize_oligomer(olig, groups, charge_method, workdir=(wd / "oligomer") if wd else None, log=log,
                                    confirm=confirm, allow_analogs=allow_analogs, qm_results=qm_results)
    cr = s.meta["crystal"]
    return save_prepared(out_json, cif, cr.get("arrangement"), table,
                         {"face": face, "prepared": datetime.date.today().isoformat(), "crystal": cr})


def reference_of(rec: dict) -> dict:
    """The paper's cell (the CIF's) and its density."""
    s = crystal_of(rec)
    a, b, c, al, be, ga = s.meta["crystal"]["cellpar"]
    rho = s.total_mass_amu() / (s.cell.volume * 0.602214076)
    return {"a": a, "b": b, "c": c, "alpha": al, "beta": be, "gamma": ga, "density": rho}


def lattice_input(s: System, T: float = 298.15, equil_ps: float = 500.0, avg_ps: float = 2000.0, seed: int = 4928459,
                  data: str = "data.bulk", params: str = "ff.params") -> str:
    from ..benchmark import _styles
    ne, na = int(equil_ps * 1000), int(avg_ps * 1000)
    # k-space after read_data: PPPM set up before the box exists takes it as orthogonal and then refuses the
    # monoclinic cell ("Must redefine kspace_style after changing to triclinic box", 2026-12-05, the first real run)
    styles = _styles(s)
    kspace = [ln for ln in styles if ln.split()[0] in ("kspace_style", "kspace_modify")]
    styles = [ln for ln in styles if ln not in kspace]
    return "\n".join([
        "# MolForge: cellulose lattice check (ADR-0032 §3)", *styles, f"read_data       {data}", *kspace,
        f"include         {params}", "neighbor        2.0 bin", "neigh_modify    delay 0 every 1 check yes",
        "thermo_style    custom step temp press pe density cella cellb cellc cellalpha cellbeta cellgamma",
        "thermo          1000", "min_style       cg", "minimize        1e-6 1e-8 2000 20000", "reset_timestep  0",
        f"velocity        all create {T!r} {seed} mom yes rot yes dist gaussian", "timestep        1.0",
        f"fix             int all npt temp {T!r} {T!r} 100.0 tri 1.0 1.0 1000.0",
        f"run             {ne}", "reset_timestep  0",
        "variable        ca equal cella", "variable        cb equal cellb", "variable        cc equal cellc",
        "variable        cal equal cellalpha", "variable        cbe equal cellbeta",
        "variable        cga equal cellgamma", "variable        rho equal density",
        "fix             cell all ave/time 10 100 1000 v_ca v_cb v_cc v_cal v_cbe v_cga v_rho file lattice.dat",
        f"run             {na}", "write_data      lattice_end.data", ""])


def _block_se(x: np.ndarray, blocks: int = 10) -> float:
    m = np.array([b.mean() for b in np.array_split(np.asarray(x, float), blocks)])
    return float(m.std(ddof=1) / np.sqrt(len(m)))


def chain_metrics(s0: System, s1: System) -> dict:
    """How the chains moved between the start (``s0``) and the end (``s1``, the same atoms): each chain's axis from
    its lattice site after the box's affine change, its rotation about the axis (the ring's C3→O5 direction, mod
    180°), and the share of residues whose ω (O5–C5–C6–O6) stayed in its starting 120° sector."""
    res = name_residues(s0)
    f0 = s0.cell.to_fractional(s0.positions)
    target = s1.cell.to_cartesian(f0)
    d = s1.cell.minimum_image(s1.positions - target)
    mol = s0.molecule_ids()
    shifts, rots = [], []
    names = res.names
    for k in np.unique(mol):
        idx = np.flatnonzero(mol == k)
        dd = d[idx].mean(axis=0)
        shifts.append(float(np.hypot(dd[0], dd[1])))            # in the plane perpendicular to the chains (c ∥ z)
        dphi = []
        for r in sorted(set(res.index[idx]) - {-1}):
            a = res.atoms[r]
            v0 = s0.cell.minimum_image(s0.positions[a["O5"]] - s0.positions[a["C3"]])
            v1 = s1.cell.minimum_image(s1.positions[a["O5"]] - s1.positions[a["C3"]])
            p0, p1 = np.degrees(np.arctan2(v0[1], v0[0])), np.degrees(np.arctan2(v1[1], v1[0]))
            dphi.append((p1 - p0 + 90.0) % 180.0 - 90.0)
        rots.append(float(np.mean(dphi)) if dphi else 0.0)

    def omega(s, a):
        p = [s.positions[a[n]] for n in ("O5", "C5", "C6", "O6")]
        b1, b2, b3 = (s.cell.minimum_image(p[i + 1] - p[i]) for i in range(3))
        n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
        return np.degrees(np.arctan2(np.dot(np.cross(n1, n2), b2 / np.linalg.norm(b2)), np.dot(n1, n2)))
    same = [int(((omega(s0, a) + 360) % 360) // 120 == ((omega(s1, a) + 360) % 360) // 120) for a in res.atoms]
    del names
    return {"chains": len(shifts), "axis_shift_A": {"max": max(shifts), "mean": float(np.mean(shifts))},
            "rotation_deg": {"max_abs": float(np.max(np.abs(rots))), "mean": float(np.mean(rots))},
            "omega_same_sector": float(np.mean(same)), "left_sheet": int(sum(x > SHEET_SHIFT_A for x in shifts))}


def lattice_result(folder, s0: System, ref: dict, reps=(4, 4, 4), drop: float = 0.0) -> dict:
    """The lattice check's numbers and verdict from a finished run in ``folder`` (``lattice.dat``,
    ``lattice_end.data``), against ``ref`` (``reference_of``)."""
    from ..io.lammps_data import read_data
    folder = Path(folder)
    d = np.loadtxt(folder / "lattice.dat", comments="#", ndmin=2)
    d = d[int(len(d) * drop):]
    na, nb, nc = reps
    cols = {"a": (1, na), "b": (2, nb), "c": (3, nc), "alpha": (4, 1), "beta": (5, 1), "gamma": (6, 1),
            "density": (7, 1)}
    got = {k: [float(d[:, c].mean() / n), _block_se(d[:, c]) / n] for k, (c, n) in cols.items()}
    dev = {k: (got[k][0] - ref[k]) / ref[k] for k in ("a", "b", "c", "density")}
    dev_g = got["gamma"][0] - ref["gamma"]
    out = {"cell": got, "reference": ref, "relative_deviation": dev, "gamma_deviation_deg": dev_g,
           "samples": int(len(d))}
    end = folder / "lattice_end.data"
    if end.exists():
        out["chains"] = chain_metrics(s0, read_data(end))
    fails = [f"{k} {100 * v:+.2f} %" for k, v in dev.items() if abs(v) > (DENSITY_TOL if k == "density" else LENGTH_TOL)]
    if abs(dev_g) > GAMMA_TOL_DEG:
        fails.append(f"γ {dev_g:+.2f}°")
    if out.get("chains", {}).get("left_sheet"):
        fails.append(f"{out['chains']['left_sheet']} chains left their sheets (axis > {SHEET_SHIFT_A} Å from the site)")
    out["passed"] = not fails and "chains" in out
    out["text"] = (("passed: " if out["passed"] else "failed: " + "; ".join(fails or ["no end structure"]) + "; ")
                   + ", ".join(f"{k} {got[k][0]:.3f} ± {got[k][1]:.3f} ({100 * dev[k]:+.2f} %)" for k in ("a", "b", "c"))
                   + f", γ {got['gamma'][0]:.2f}° ({dev_g:+.2f}°), density {got['density'][0]:.4f} g/cm³ "
                     f"({100 * dev['density']:+.2f} %)")
    return out


def lattice_check(prepared, workdir, reps=(4, 4, 4), T: float = 298.15, equil_ps: float = 500.0,
                  avg_ps: float = 2000.0, threads: int = 8, accel: str = "omp", log=None) -> dict:
    """Run the lattice check here and record its result in the prepared file. ``accel`` is the engine's suffix:
    "omp" (default) so ``threads`` are used; "cpu" adds no suffix and runs every style on one core (2026-12-05: the
    check ran serially at about 0.7 ns/day with ``threads=6``)."""
    import datetime

    from ..engine import lammps as engine
    from ..ff.lammps_params import write_params
    from ..io.lammps_data import write_data
    say = log or (lambda m: None)
    rec = load_prepared(prepared)
    wd = Path(workdir)
    wd.mkdir(parents=True, exist_ok=True)
    s = bulk(rec, reps, wd / "typing")
    write_data(s, wd / "data.bulk")
    write_params(s, wd / "ff.params")
    (wd / "in.lattice").write_text(lattice_input(s, T, equil_ps, avg_ps), encoding="utf-8", newline="\n")
    say(f"lattice check: {s.n_atoms} atoms ({reps[0]}×{reps[1]}×{reps[2]} cells), {equil_ps:g} + {avg_ps:g} ps at {T:g} K"
        f" ({accel}, {threads} threads)")
    r = engine.run(wd, "in.lattice", accel=accel, threads=threads)
    if r.returncode != 0 or r.errors:
        raise CelluloseError(f"the lattice check's LAMMPS run failed: {r.errors[:3]}")
    out = lattice_result(wd, s, reference_of(rec), reps)
    out.update({"T_K": T, "equil_ps": equil_ps, "avg_ps": avg_ps, "reps": list(reps), "atoms": s.n_atoms,
                "bond_fit": (rec["table"].get("bond_fit") or {}).get("r0"),
                "date": datetime.date.today().isoformat(), "folder": str(wd)})
    rec["lattice_check"] = out
    Path(prepared).write_text(json.dumps(rec, indent=1, default=float), encoding="utf-8")
    say("lattice check " + out["text"])
    return out


# --------------------------------------------------------------------------- the surface step (§3)
SURFACE_REPS = (4, 3, 6)            # chain periods, lateral periods, layers: the window's default slab (load_model)
SURFACE_BULK_REPS = (3, 3, 3)       # the bulk reference
SURFACE_EQUIL_PS, SURFACE_AVG_PS = 200.0, 800.0      # 1 ns NVT of the slab (ADR-0032 §3)
BULK_EQUIL_PS, BULK_AVG_PS = 100.0, 400.0
SURFACE_VACUUM_A = 30.0
KCAL_MOL_A2_TO_MJ_M2 = 4184.0 / 6.02214076e23 / 1e-20 * 1e3       # 694.77


def crystal_at(rec: dict, cellpar) -> System:
    """The prepared crystal with its fractional coordinates kept and its cell set to ``cellpar`` (a, b, c, α, β, γ):
    the lattice check's averages, so a slab and its bulk reference carry no strain the force field does not want.
    The crystal's own cell would put +1.35 % along the chains (cellulose's stiffest direction) into both."""
    from ase.geometry import cellpar_to_cell

    from ..model.system import Cell
    s = crystal_of(rec)
    f = s.cell.to_fractional(s.positions)
    m = np.asarray(cellpar_to_cell([float(x) for x in cellpar]), float)
    s.cell = Cell(m)
    s.atoms["position"] = s.cell.to_cartesian(f)
    s.meta["crystal"] = {**s.meta["crystal"], "cellpar_crystal": s.meta["crystal"]["cellpar"],
                         "cellpar": [float(x) for x in cellpar], "cell_from": "the lattice check's averages"}
    return s


def surface_input(s: System, slab: bool, T: float = 298.15, equil_ps: float = SURFACE_EQUIL_PS,
                  avg_ps: float = SURFACE_AVG_PS, seed: int = 4928461, data: str = "data.in",
                  params: str = "ff.params") -> str:
    """NVT of the slab (``slab``: z not periodic, slab PPPM) or of its bulk reference, with the same pair settings:
    no tail correction in either (a slab is not homogeneous), dispersion cut at the pair cutoff."""
    from ..benchmark import _styles
    ne, na = int(equil_ps * 1000), int(avg_ps * 1000)
    styles = [ln.replace("tail yes", "tail no") for ln in _styles(s)]
    pm = [i for i, ln in enumerate(styles) if ln.split()[0] == "pair_modify"]
    if not pm:
        at = next(i for i, ln in enumerate(styles) if ln.split()[0] == "pair_style")
        styles.insert(at + 1, "pair_modify     tail no")
    elif "tail" not in styles[pm[0]].split():
        styles[pm[0]] += " tail no"
    kspace =[ln for ln in styles if ln.split()[0] in ("kspace_style", "kspace_modify")]
    styles = [ln for ln in styles if ln not in kspace]
    if slab:
        at = next(i for i, ln in enumerate(styles) if ln.split()[0] == "atom_style")
        styles.insert(at + 1, "boundary        p p f")
        kspace = [*kspace, "kspace_modify   slab 3.0"]
    return "\n".join([
        f"# MolForge: cellulose surface step (ADR-0032 §3), {'the slab' if slab else 'the bulk reference'}", *styles,
        f"read_data       {data}", *kspace, f"include         {params}", "neighbor        2.0 bin",
        "neigh_modify    delay 0 every 1 check yes", "thermo_style    custom step temp pe ke etotal press",
        "thermo          1000", "min_style       cg", "minimize        1e-6 1e-8 2000 20000", "reset_timestep  0",
        "write_data      start.data", f"velocity        all create {T!r} {seed} mom yes rot yes dist gaussian",
        "timestep        1.0", f"fix             int all nvt temp {T!r} {T!r} 100.0", f"run             {ne}",
        "reset_timestep  0", "variable        e equal pe",
        "fix             en all ave/time 10 100 1000 v_e file energy.dat", f"run             {na}",
        "write_data      end.data", ""])


def peel_metrics(s0: System, s1: System, d_layer: float) -> dict:
    """Each chain's move along the surface normal (z) between ``s0`` and ``s1``, counted outward from the slab's middle.
    A chain whose centre moved outward by more than half the layer spacing ``d_layer`` has peeled."""
    mol = s0.molecule_ids()
    mid = float(s0.positions[:, 2].mean())
    out = []
    for k in np.unique(mol):
        idx = np.flatnonzero(mol == k)
        z0, z1 = float(s0.positions[idx, 2].mean()), float(s1.positions[idx, 2].mean())
        out.append((z1 - z0) * (1.0 if z0 >= mid else -1.0))
    out = np.array(out)
    return {"chains": int(len(out)), "outward_A": {"max": float(out.max()), "mean": float(out.mean())},
            "limit_A": d_layer / 2.0, "peeled": int((out > d_layer / 2.0).sum())}


def surface_result(slab_dir, bulk_dir, n_slab: int, n_bulk: int, area_A2: float, d_layer: float) -> dict:
    """The surface energy from two finished runs: (⟨E_slab⟩ − N_slab ⟨E_bulk⟩ / N_bulk) / 2A, potential energies at
    one temperature (the kinetic energies cancel), with the block SEs of both means; and the peeling check."""
    from ..io.lammps_data import read_data
    slab_dir, bulk_dir = Path(slab_dir), Path(bulk_dir)
    es = np.loadtxt(slab_dir / "energy.dat", comments="#", ndmin=2)[:, 1]
    eb = np.loadtxt(bulk_dir / "energy.dat", comments="#", ndmin=2)[:, 1]
    r = n_slab / n_bulk
    k = KCAL_MOL_A2_TO_MJ_M2 / (2.0 * area_A2)
    gamma = (es.mean() - r * eb.mean()) * k
    se = float(np.hypot(_block_se(es), r * _block_se(eb))) * k
    out = {"surface_energy_mJ_m2": [float(gamma), se], "area_A2": area_A2, "atoms": {"slab": n_slab, "bulk": n_bulk},
           "E_slab_kcal_mol": [float(es.mean()), _block_se(es)], "E_bulk_kcal_mol": [float(eb.mean()), _block_se(eb)],
           "samples": {"slab": int(len(es)), "bulk": int(len(eb))}}
    if (slab_dir / "start.data").exists() and (slab_dir / "end.data").exists():
        out["peel"] = peel_metrics(read_data(slab_dir / "start.data"), read_data(slab_dir / "end.data"), d_layer)
    p = out.get("peel")
    out["text"] = (f"surface energy {gamma:.1f} ± {se:.1f} mJ/m² (two faces of {area_A2 / 100:.2f} nm²); "
                   + (f"{p['peeled']} of {p['chains']} chains peeled (outward move > {p['limit_A']:.2f} Å; largest "
                      f"{p['outward_A']['max']:.2f} Å)" if p else "no end structure, so peeling not checked"))
    return out


def surface_check(prepared, workdir, reps=SURFACE_REPS, bulk_reps=SURFACE_BULK_REPS, face: str | None = None,
                  T: float = 298.15, equil_ps: float = SURFACE_EQUIL_PS, avg_ps: float = SURFACE_AVG_PS,
                  bulk_equil_ps: float = BULK_EQUIL_PS, bulk_avg_ps: float = BULK_AVG_PS, threads: int = 8,
                  accel: str = "omp", log=None) -> dict:
    """ADR-0032 §3's surface step, here: the slab in vacuum (NVT, 1 ns by default) and its bulk reference, both cut
    from the crystal at the lattice check's cell; the surface energy and any chain that peels, recorded in the
    prepared file. Needs a passing lattice check."""
    import datetime

    from ..engine import lammps as engine
    from ..ff.lammps_params import write_params
    from ..io.lammps_data import write_data
    from ..model.system import supercell
    from .chain_crystal import chain_slab
    say = log or (lambda m: None)
    rec = load_prepared(prepared)
    lc = rec.get("lattice_check") or {}
    if not lc.get("passed"):
        raise CelluloseError("the surface step needs a passing lattice check (ADR-0032 §3)")
    cellpar = [lc["cell"][k][0] for k in ("a", "b", "c", "alpha", "beta", "gamma")]
    fc = face or rec.get("face") or "110"
    wd = Path(workdir)
    n_c, n_lat, layers = (int(x) for x in reps)
    slab = chain_slab(crystal_at(rec, cellpar), fc, layers=layers, n_c=n_c, n_lateral=n_lat,
                      vacuum=SURFACE_VACUUM_A, name=f"cellulose_Ib_{fc}")
    r = parametrize_crystal(slab, rec["table"], wd / "typing_slab")
    if not r.ok:
        raise CelluloseError("; ".join(str(i) for i in r.issues if i.severity == "error")[:600])
    pos = slab.positions.copy()
    pos[:, 2] += SURFACE_VACUUM_A / 2.0                    # the slab in the middle: z is not periodic
    slab.atoms["position"] = pos
    cr = crystal_at(rec, cellpar)
    b = supercell(cr, tuple(bulk_reps))
    b.meta["crystal"] = copy.deepcopy(cr.meta["crystal"])
    rb = parametrize_crystal(b, rec["table"], wd / "typing_bulk")
    if not rb.ok:
        raise CelluloseError("; ".join(str(i) for i in rb.issues if i.severity == "error")[:600])
    meta = slab.meta["slab"]
    area = float(slab.cell.matrix[0, 0] * slab.cell.matrix[1, 1])
    runs = (("bulk", b, False, bulk_equil_ps, bulk_avg_ps), ("slab", slab, True, equil_ps, avg_ps))
    for name, s, is_slab, e_ps, a_ps in runs:
        d = wd / name
        d.mkdir(parents=True, exist_ok=True)
        write_data(s, d / "data.in")
        write_params(s, d / "ff.params")
        (d / "in.surface").write_text(surface_input(s, is_slab, T, e_ps, a_ps), encoding="utf-8", newline="\n")
        say(f"surface step, {name}: {s.n_atoms} atoms, {e_ps:g} + {a_ps:g} ps NVT at {T:g} K ({accel}, {threads} "
            "threads)")
        res = engine.run(d, "in.surface", accel=accel, threads=threads)
        if res.returncode != 0 or res.errors:
            raise CelluloseError(f"the surface step's {name} run failed: {res.errors[:3]}")
    out = surface_result(wd / "slab", wd / "bulk", slab.n_atoms, b.n_atoms, area, float(meta["d_hk0_A"]))
    out.update({"face": meta["face"], "layers": layers, "thickness_A": float(meta["thickness_A"]),
                "vacuum_A": SURFACE_VACUUM_A, "reps": [n_c, n_lat, layers], "bulk_reps": list(bulk_reps), "T_K": T,
                "slab_ps": [equil_ps, avg_ps], "bulk_ps": [bulk_equil_ps, bulk_avg_ps], "cell_from": cellpar,
                "settings": "NVT both; lj/cut/coul/long without tail correction; slab PPPM (boundary p p f, "
                            "slab 3.0) for the slab",
                "date": datetime.date.today().isoformat(), "folder": str(wd)})
    rec["surface_check"] = out
    Path(prepared).write_text(json.dumps(rec, indent=1, default=float), encoding="utf-8")
    say("surface step: " + out["text"])
    return out
