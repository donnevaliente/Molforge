"""PCFF and the published COMPASS subset: class II force fields from ``.frc`` files (ADR-0022 step 3).

**Data** (ADR-0022 §5): ``pcff.frc``, ``compass_published.frc`` and ``pcff_templates.dat`` from LAMMPS
``tools/msi2lmp/frc_files`` at a pinned commit, downloaded on request after the user has seen the statement of that
folder's README: "LAMMPS does not distribute Accelrys (or old BioSym) force field files, since they are proprietary.
All the files in this directory that are part of the LAMMPS distribution are openly available files that are in the
public domain." The files are not attributed individually; MolForge does not bundle them.

**Conventions** (class II): ``bond``/``angle``/``dihedral``/``improper_style class2`` with every cross term
(bond-bond, bond-angle; middle- and end-bond-torsion, angle-torsion, angle-angle-torsion, bond-bond 1-3; angle-angle),
the 9-6 Lennard-Jones ``lj/class2/coul/long`` with ``mix sixthpower``, and no 1-4 scaling (``special_bonds lj/coul 0.0
0.0 1.0``: class II keeps 1-4 interactions whole). Charges: the bond increments of the ``.frc`` file.

**Parameters** come from ``ff/frc.py`` (msi2lmp's lookup rules). A missing valence or cross term is an error, as it is
for msi2lmp unless told to ignore it.

**Topology**, as msi2lmp builds it: every angle and proper dihedral; an out-of-plane term (improper) on every atom with
three neighbours, its outer atoms in type order; an angle-angle term (an improper with K = 0) for every triple of
neighbours of an atom with four or more. Bond-bond 1-3 terms only on dihedrals with the system's first ``cp``-type
atom type, which is where msi2lmp writes them (PCFF lists them for aromatic carbons only).
"""
from __future__ import annotations

from itertools import combinations
from pathlib import Path

import numpy as np

from ...tools import https_context
from .base import Combination, Conventions, ForceFieldError, ForceFieldPlugin, Source

LAMMPS_COMMIT = "098ffdefa525cabc82272925de02e9884f58c657"     # LAMMPS stable, 2026-10-29
FRC_URL = f"https://raw.githubusercontent.com/lammps/lammps/{LAMMPS_COMMIT}/tools/msi2lmp/frc_files"
FRC_README = ("LAMMPS does not distribute Accelrys (or old BioSym) force field files, since they are proprietary. All "
              "the files in this directory that are part of the LAMMPS distribution are openly available files that "
              "are in the public domain. (LAMMPS tools/msi2lmp/frc_files/README)")
FRC_SHA256 = {"pcff.frc": "e9c9da613d663c9613fba7823839c71cd07b8679363f629d8ad83c1b1349fd4c",
              "compass_published.frc": "28156c9c95346a9efde17d0ae0aff8053410e1de86b05f8d284ef781c0bbadfe"}
CLASS2_SOURCE = ("class II conventions (bond/angle/dihedral/improper class2 with cross terms, lj/class2 9-6 with "
                 "sixthpower mixing, 1-4 kept whole) as msi2lmp writes them; parameters from the .frc file by "
                 "msi2lmp's lookup rules; non-bonded cutoff and dispersion correction chosen per box")
CLASS2_CONVENTIONS = Conventions(
    units="real", atom_style="full", bond_style="class2", angle_style="class2", dihedral_style="class2",
    improper_style="class2", pair_style="lj/class2/coul/long 10.0", mix="sixthpower",
    special_bonds="lj/coul 0.0 0.0 1.0", lj_14=1.0, coul_14=1.0, kspace_style="pppm 1.0e-4", tail="bulk",
    source=CLASS2_SOURCE)
HEADER_NOTES = ["# Every line ends with its provenance: <file>:<line> of the .frc file. Class II has no estimated terms",
                "# here: the *_auto sections are not used, and a missing term is an error."]
PCFF_CITATION = ("Sun, Mumby, Maple, Hagler, J. Am. Chem. Soc. 1994, 116, 2978-2987 (PCFF); Hwang, Stockfisch, Hagler, "
                 "J. Am. Chem. Soc. 1994, 116, 2515-2525 (CFF93 functional form)")
COMPASS_CITATION = "Sun, J. Phys. Chem. B 1998, 102, 7338-7364 (COMPASS; the published subset)"


_FRC_CACHE: dict[str, tuple] = {}


def data_dir() -> Path:
    from ... import tools
    return tools.tools_dir() / "frc"


def frc_path(name: str) -> Path:
    return data_dir() / name


def _canon_angle(t, a):
    i, j, k = a
    return (k, j, i) if t[k] < t[i] else (i, j, k)


def _canon_dihedral(t, d):
    i, j, k, l = d
    if t[k] < t[j] or (t[j] == t[k] and t[l] < t[i]):
        return (l, k, j, i)
    return (i, j, k, l)


def _canon_outer(t, center, outer):
    o = sorted(outer, key=lambda x: t[x])                 # stable: equal types keep the neighbour order
    return (o[0], center, o[1], o[2])


def _oop_perms(x):
    a, b, c, d = x
    return [(a, b, c, d), (a, b, d, c), (d, b, a, c), (d, b, c, a), (c, b, a, d), (c, b, d, a)]


MISSING_CROSS = "MISSING from the .frc file: set to zero (user opted in, allow_missing_cross_terms)"
# the opt-in an error offers; the Force Field view's "Set missing cross terms to zero" (ff/choices.py)
CROSS_FIX = "Set missing cross terms to zero (opt-in, labelled)"


def three_ring_angles(system) -> list:
    """A warning for each angle type inside a three-membered ring whose equilibrium angle is that of an open chain.
    PCFF has three-ring types (c3h, c3m, o3e) but no direct valence terms for them: its equivalence table sends them to
    c and o, so an epoxide's 60° ring angles get theta0 = 104.5-112.7° (pcff.frc; its 60° terms are in the *_auto
    sections, which MolForge does not use). Found 2026-12-02 on DGEBA."""
    from ..gaff import Issue
    nb = [set(x) for x in system.neighbors()]
    ang = system.topology.get("angles")
    if ang is None or not len(ang["atoms"]) or "type" not in ang:
        return []
    bad = {}
    for row, t in zip(np.asarray(ang["atoms"]), np.asarray(ang["type"])):
        i, _, k = (int(x) for x in row)
        r = system.types["angle"][int(t)]
        if k in nb[i] and r.params and float(r.params[0]) > 90.0:
            bad[r.label] = float(r.params[0])
    if not bad:
        return []
    labs = ", ".join(f"{lab} (theta0 {th:.1f}°)" for lab, th in sorted(bad.items()))
    return [Issue("warning", f"three-membered ring with open-chain angle terms: {labs}. The .frc file has no direct "
                             "terms for its ring types; its equivalences give the 60° ring angles these values, so the "
                             "ring is strained. Check the ring's geometry after minimisation; GAFF2 has ring angle "
                             "terms for an epoxide (cx-cx-op 59.10°, cx-op-cx 61.76°).")]


def assign_class2(system, frc, labels: list[str], name: str, citation: str, use_increments: bool = True,
                  allow_missing_cross_terms: bool = False, zero_cross_for: frozenset = frozenset(),
                  zero_cross_note: str = ""):
    """Every class II parameter of ``system`` (atom types ``labels``) from ``frc``, as type tables and topology; the
    bond-increment charges when ``use_increments``. Returns a ``TypingResult``-like issue list.

    A missing valence or non-bond term is always an error. A missing **cross term** (bond-bond, bond-angle, the four
    torsion cross terms, angle-angle) is an error too, unless ``allow_missing_cross_terms``: then it is zero, a
    warning, and labelled on its line in the parameter file (msi2lmp's ``-ignore`` sets such terms to zero silently).
    PCFF's tables have such gaps for common groups (a ketone's c_0-c3-hc bond-angle, an ester's hc-c3-c2-o_2 end-bond
    torsion, a secondary amine's angle-angle).

    ``zero_cross_for``: atom types without cross terms or out-of-plane terms by the force field's design (INTERFACE
    FF's types: its authors' data files write those as zero, and their msi2lmp route writes any missing term as zero,
    "Warnings can be ignored"). A missing cross or out-of-plane term with one of these types is zero, noted (``info``)
    and labelled ``zero_cross_note``, whatever ``allow_missing_cross_terms`` says. Bonds, angles, torsions and
    non-bond terms are never zeroed."""
    from ...model.system import Provenance, TypeRow, TypeTable
    from .. import frc as F
    from ..gaff import Issue, TypingResult
    res = TypingResult(system)
    src = f"{Path(frc.path).name}"
    sha = frc.sha256

    def prov(e, note=None):
        return Provenance(src, e.line, sha, citation, False, note)

    def ln(e):
        return f"{src}:{e.line}"
    zeroed: list[str] = []
    by_design: list[str] = []

    def missing(term: str, lab: str, key: tuple = ()) -> str:
        """Report a missing cross term; the provenance comment of its zero when opted in or zero by design."""
        if zero_cross_for and any(x in zero_cross_for for x in key):
            by_design.append(f"{term} {lab}")
            res.issues.append(Issue("info", f"no {term} parameters for {lab}: zero ({zero_cross_note})"))
            return zero_cross_note
        if allow_missing_cross_terms:
            zeroed.append(f"{term} {lab}")
            res.issues.append(Issue("warning", f"no {term} parameters for {lab}: zero (opted in)"))
        else:
            res.issues.append(Issue("error", f"no {term} parameters for {lab}", fix=CROSS_FIX))
        return MISSING_CROSS
    t = [str(x)[:4] for x in labels]
    n = system.n_atoms
    nb = system.neighbors()
    # ---- atoms: mass, 9-6 LJ (r-eps: pair_coeff eps r0)
    at = TypeTable()
    for lab in t:
        if lab in at.labels():
            continue
        m, _ = F.find(frc.item("#atom_types"), (lab,), backwards_ok=False)
        if m is None:
            res.issues.append(Issue("error", f"{name} has no atom type {lab}"))
            at.get_or_add(TypeRow(lab, (0.0, 0.0), "lj", 0.0))
            continue
        e, _, used = F.lookup(frc, "#nonbond", (lab,), "nonbond", backwards_ok=False)
        if e is None:
            res.issues.append(Issue("error", f"no 9-6 non-bond parameters for {lab}"))
            at.get_or_add(TypeRow(lab, (0.0, 0.0), "lj", m.params[0], prov(m)))
            continue
        r0, eps = e.params
        at.get_or_add(TypeRow(lab, (eps, r0), "lj", m.params[0],
                              prov(e, None if used == (lab,) else f"via equivalence {used[0]}")))
    system.types["atom"] = at
    system.set_column("type", np.array([at.index(x) for x in t], np.int32))
    system.set_column("gaff_type", np.array(t, dtype=object))
    system.perceive_topology()
    # ---- bonds
    bt, btypes, r0 = TypeTable(), [], {}
    for i, j in system.topology["bonds"]["atoms"]:
        i, j = int(i), int(j)
        key = tuple(sorted((t[i], t[j])))
        lab = "-".join(key)
        e, _, used = F.lookup(frc, "#quartic_bond", key, "bond")
        if e is None:
            res.issues.append(Issue("error", f"no class II bond parameters for {lab}", f"atoms {i + 1}-{j + 1}"))
            btypes.append(bt.get_or_add(TypeRow(lab, (0.0, 0.0, 0.0, 0.0), "class2")))
            continue
        r0[key] = e.params[0]
        btypes.append(bt.get_or_add(TypeRow(lab, tuple(e.params), "class2",
                                            provenance=prov(e, None if used == key else f"via {'-'.join(used)}"))))
    system.topology["bonds"]["type"] = np.array(btypes, np.int32)
    system.types["bond"] = bt

    def rb(a, b):
        return r0.get(tuple(sorted((t[a], t[b]))), 0.0)
    # ---- angles with bond-bond and bond-angle
    ang = system.topology["angles"]
    rows = [_canon_angle(t, tuple(int(x) for x in a)) for a in ang["atoms"]]
    ang["atoms"] = np.array(rows, np.int64).reshape(-1, 3)
    tt, types, th0 = TypeTable(), [], {}
    for i, j, k in rows:
        key = (t[i], t[j], t[k])
        lab = "-".join(key)
        if lab in tt.labels():
            types.append(tt.index(lab))
            continue
        e, _, used = F.lookup(frc, "#quartic_angle", key, "angle")
        if e is None:
            res.issues.append(Issue("error", f"no class II angle parameters for {lab}"))
            params, p = (0.0, 0.0, 0.0, 0.0), None
        else:
            params, p = tuple(e.params), prov(e)
        th0[key] = params[0]
        th0[key[::-1]] = params[0]
        extra = []
        eq = F.equivalent(frc, key, "angle")
        bb, _ = F.find(frc.item("#bond-bond"), key)
        bb = bb or F.find(frc.item("#bond-bond"), eq)[0]
        ba, back = F.find(frc.item("#bond-angle"), key)
        if ba is None:
            ba, back = F.find(frc.item("#bond-angle"), eq)
        rab, rbc = rb(i, j), rb(j, k)
        if bb is None:
            extra.append(("bb", (0.0, rab, rbc), missing("bond-bond", lab, key)))
        else:
            extra.append(("bb", (bb.params[0], rab, rbc), ln(bb)))
        if ba is None:
            extra.append(("ba", (0.0, 0.0, rab, rbc), missing("bond-angle", lab, key)))
        else:
            n1, n2 = (ba.params[1], ba.params[0]) if back else (ba.params[0], ba.params[1])
            extra.append(("ba", (n1, n2, rab, rbc), ln(ba)))
        types.append(tt.get_or_add(TypeRow(lab, params, "class2", provenance=p, extra=tuple(extra))))
    ang["type"] = np.array(types, np.int32)
    system.types["angle"] = tt

    def th(a, b, c):
        return th0.get((t[a], t[b], t[c]), 0.0)
    # ---- dihedrals with every cross term
    dih = system.topology["dihedrals"]
    rows = [_canon_dihedral(t, tuple(int(x) for x in d)) for d in dih["atoms"]]
    dih["atoms"] = np.array(rows, np.int64).reshape(-1, 4)
    cp_type = next((x for x in at.labels() if x.startswith("cp")), None)
    tt, types = TypeTable(), []
    for i, j, k, l in rows:
        key = (t[i], t[j], t[k], t[l])
        lab = "-".join(key)
        if lab in tt.labels():
            types.append(tt.index(lab))
            continue
        e, _, used = F.lookup(frc, "#torsion_3", key, "torsion")
        if e is None:
            res.issues.append(Issue("error", f"no class II torsion parameters for {lab}"))
            params, p = (0.0,) * 6, None
        else:
            params, p = tuple(e.params), prov(e)
        eq = F.equivalent(frc, key, "torsion")
        rab, rbc, rcd = rb(i, j), rb(j, k), rb(k, l)
        tabc, tbcd = th(i, j, k), th(j, k, l)
        extra = []

        def get(section, _key=key, _eq=eq):
            x, back = F.find(frc.item(section), _key)
            if x is None:
                x, back = F.find(frc.item(section), _eq)
            return x, back
        mbt, _ = get("#middle_bond-torsion_3")
        ebt, eback = get("#end_bond-torsion_3")
        atn, aback = get("#angle-torsion_3")
        aat, _ = get("#angle-angle-torsion_1")
        if mbt is None:
            extra.append(("mbt", (0.0, 0.0, 0.0, rbc), missing("middle-bond-torsion", lab, key)))
        else:
            extra.append(("mbt", (*mbt.params[:3], rbc), ln(mbt)))
        if ebt is None:
            extra.append(("ebt", (0.0,) * 6 + (rab, rcd), missing("end-bond-torsion", lab, key)))
        else:
            v = ebt.params
            v = (*v[3:6], *v[0:3]) if eback else v
            extra.append(("ebt", (*v[:6], rab, rcd), ln(ebt)))
        if atn is None:
            extra.append(("at", (0.0,) * 6 + (tabc, tbcd), missing("angle-torsion", lab, key)))
        else:
            v = atn.params
            v = (*v[3:6], *v[0:3]) if aback else v
            extra.append(("at", (*v[:6], tabc, tbcd), ln(atn)))
        if aat is None:
            extra.append(("aat", (0.0, tabc, tbcd), missing("angle-angle-torsion", lab, key)))
        else:
            extra.append(("aat", (aat.params[0], tabc, tbcd), ln(aat)))
        if cp_type is not None and cp_type in key:
            x, _ = get("#bond-bond_1_3")
            if x is None:
                extra.append(("bb13", (0.0, rab, rcd), missing("bond-bond 1-3", lab, key)))
            else:
                extra.append(("bb13", (x.params[0], rab, rcd), ln(x)))
        if not any(kw == "bb13" for kw, _, _ in extra):
            extra.append(("bb13", (0.0, rab, rcd), "none (msi2lmp writes bond-bond 1-3 for cp dihedrals only)"))
        types.append(tt.get_or_add(TypeRow(lab, params, "class2", provenance=p, extra=tuple(extra))))
    dih["type"] = np.array(types, np.int32)
    system.types["dihedral"] = tt
    # ---- impropers: Wilson out-of-plane (3 neighbours) with angle-angle; angle-angle only (4 or more)
    imp_rows, imp_types, it = [], [], TypeTable()

    def angle_angle(row, lab):
        a, b, c, d = row
        x = [None, None, None]
        item = frc.item("#angle-angle")
        for src_types in ((t[a], t[b], t[c], t[d]), F.equivalent(frc, (t[a], t[b], t[c], t[d]), "oop")):
            ta, tb, tc, td = src_types
            k0, _ = F.find(item, (ta, tb, tc, td), False)
            k0 = k0 or F.find(item, (td, tb, tc, ta), False)[0]
            k1, _ = F.find(item, (td, tb, ta, tc), False)
            k1 = k1 or F.find(item, (tc, tb, ta, td), False)[0]
            k2, _ = F.find(item, (ta, tb, td, tc), False)
            k2 = k2 or F.find(item, (tc, tb, td, ta), False)[0]
            x = [k0, k1, k2]
            if any(v is not None for v in x):
                break
        m = [v.params[0] if v is not None else 0.0 for v in x]
        lines = ", ".join(ln(v) for v in x if v is not None)
        if all(v is None for v in x):
            lines = missing("angle-angle", lab, (t[a], t[b], t[c], t[d]))
        # LAMMPS (improper_class2.cpp at the pinned commit; its manual): theta0_1 is angle I-J-K, theta0_2 I-J-L,
        # theta0_3 K-J-L. msi2lmp writes the K-J-L and I-J-L angles the other way round (an order that matched the
        # LAMMPS code of 2011); MolForge writes what LAMMPS reads now (docs: ADR-0022, "As built: step 3")
        return ("aa", (*m, th(a, b, c), th(a, b, d), th(c, b, d)), lines or "none")
    for center in range(n):
        nbs = sorted(nb[center])
        if len(nbs) == 3:
            row = _canon_outer(t, center, nbs)
            key = tuple(t[x] for x in row)
            lab = "oop " + "-".join(key)
            if lab not in it.labels():
                e = None
                for cand in (key, F.equivalent(frc, key, "oop")):
                    for perm in _oop_perms(cand):
                        e, _ = F.find(frc.item("#wilson_out_of_plane"), perm, backwards_ok=False)
                        if e is not None:
                            break
                    if e is not None:
                        break
                if e is None and zero_cross_for and set(key) & zero_cross_for:
                    by_design.append(f"out-of-plane {lab}")
                    res.issues.append(Issue("info", f"no out-of-plane parameters for {lab}: zero ({zero_cross_note})"))
                    params, p = (0.0, 0.0), Provenance(zero_cross_note, None, sha, citation)
                elif e is None:
                    res.issues.append(Issue("error", f"no out-of-plane parameters for {lab}"))
                    params, p = (0.0, 0.0), None
                else:
                    params, p = tuple(e.params), prov(e)
                it.get_or_add(TypeRow(lab, params, "class2", provenance=p, extra=(angle_angle(row, lab),)))
            imp_rows.append(row)
            imp_types.append(it.index(lab))
        elif len(nbs) > 3:
            for a, c, d in combinations(nbs, 3):
                row = _canon_outer(t, center, (a, c, d))
                key = tuple(t[x] for x in row)
                lab = "aa " + "-".join(key)
                if lab not in it.labels():
                    it.get_or_add(TypeRow(lab, (0.0, 0.0), "class2", extra=(angle_angle(row, lab),)))
                imp_rows.append(row)
                imp_types.append(it.index(lab))
    system.set_impropers(imp_rows)
    system.topology["impropers"]["type"] = np.array(imp_types, np.int32)
    system.types["improper"] = it
    # ---- charges
    if use_increments:
        q, problems = F.bond_increment_charges(frc, t, system.topology["bonds"]["atoms"])
        for pmsg in problems:
            res.issues.append(Issue("error", pmsg))
        system.atoms["charge"] = np.array(q, float)
        system.meta["charges"] = {"method": f"{name} bond increments ({src})",
                                  "note": "the .frc file's #bond_increments; charge of each atom = sum over its bonds"}
    system.meta["class2_zeroed_cross_terms"] = zeroed
    system.meta["class2_cross_terms_zero_by_design"] = by_design
    return res


class _Class2(ForceFieldPlugin):
    family = "class2"
    licence = FRC_README
    combines_with = ()
    frc_name = ""

    def conventions(self) -> Conventions:
        return CLASS2_CONVENTIONS

    def sources(self) -> list[Source]:
        return [Source(self.frc_name, url=f"{FRC_URL}/{self.frc_name}", sha256=FRC_SHA256[self.frc_name],
                       bundled=False, licence=FRC_README)]

    def requires(self) -> dict:
        r = super().requires()
        r["tools"] = []
        return r

    def charge_methods(self) -> dict[str, str]:
        return {"increments": f"{self.name} bond increments from {self.frc_name}"}

    def frc_file(self) -> Path:
        return frc_path(self.frc_name)

    def file_label(self) -> str:
        return f"{self.frc_name} (LAMMPS {LAMMPS_COMMIT[:7]})"

    def installed(self) -> bool:
        return self.frc_file().is_file()

    def install(self, dest=None, accept: bool = False) -> Path:
        """Download the ``.frc`` file from LAMMPS at the pinned commit, after the user has seen ``FRC_README`` and
        accepted (``accept``); its sha256 is checked and the terms recorded next to it."""
        import hashlib
        import json
        import urllib.request
        if not accept:
            raise ForceFieldError(f"{self.frc_name} is downloaded on request: read its terms and accept them first. "
                                  f"{FRC_README}")
        d = Path(dest) if dest else data_dir()
        d.mkdir(parents=True, exist_ok=True)
        url = f"{FRC_URL}/{self.frc_name}"
        with urllib.request.urlopen(url, timeout=60, context=https_context()) as r:          # a pinned https URL
            raw = r.read()
        sha = hashlib.sha256(raw).hexdigest()
        if sha != FRC_SHA256[self.frc_name]:
            raise ForceFieldError(f"{self.frc_name} from {url} has sha256 {sha}, not the pinned "
                                  f"{FRC_SHA256[self.frc_name]}")
        (d / self.frc_name).write_bytes(raw)
        import datetime as _dt
        (d / f"{self.frc_name}.terms.json").write_text(json.dumps(
            {"url": url, "sha256": sha, "terms": FRC_README, "accepted": _dt.date.today().isoformat()}, indent=1),
            encoding="utf-8")
        return d / self.frc_name

    def frc(self):
        from .. import frc as F
        p = self.frc_file()
        if not p.is_file():
            raise ForceFieldError(f"{self.frc_name} is not installed: it is downloaded on request "
                                  f"(plugins.get('{self.id}').install(accept=True) after reading its terms)")
        key = (str(p), p.stat().st_mtime_ns)
        if _FRC_CACHE.get(self.id, (None,))[0] != key:            # a box check re-reads it per molecule
            _FRC_CACHE[self.id] = (key, F.read_frc(p))
        return _FRC_CACHE[self.id][1]

    def zero_cross_types(self) -> tuple[frozenset, str]:
        """Atom types without cross terms by the force field's design, and the label of their zeros (none here)."""
        return frozenset(), ""

    def assign(self, system, labels, use_increments: bool = True, allow_missing_cross_terms: bool = False):
        zt, note = self.zero_cross_types()
        res = assign_class2(system, self.frc(), labels, self.name, self.citation, use_increments,
                            allow_missing_cross_terms, zt, note)
        self._record(system)
        return res

    def _record(self, system):
        f = self.frc()
        system.meta["styles"] = CLASS2_CONVENTIONS.styles()
        system.meta["styles_source"] = CLASS2_SOURCE
        system.meta["forcefield"] = {"name": self.name, "file": self.file_label(),
                                     "sha256": f.sha256, "citation": self.citation, "plugin": self.id,
                                     "plugin_version": f.versions[-1] if f.versions else "",
                                     "header_notes": self.header_notes()}

    def header_notes(self) -> list[str]:
        return HEADER_NOTES

    def type(self, system, allow_analogs: bool = False, workdir=None, allow_equivalents: bool = True):
        """Types from the templates, every class II parameter, bond-increment charges. ``allow_analogs`` is the opt-in
        for non-direct terms, as for GAFF2: here it sets missing cross terms to zero, labelled (never a valence or
        non-bond term)."""
        from .pcff_typing import assign_types
        labels, issues = assign_types(system, self.templates())
        if labels is None:
            from ..gaff import TypingResult
            res = TypingResult(system)
            res.issues += issues
            return res
        res = self.assign(system, labels, allow_missing_cross_terms=allow_analogs)
        res.issues = issues + res.issues + three_ring_angles(system)
        return res

    def templates(self):
        raise ForceFieldError(f"{self.name} has no typing templates in MolForge yet: import a typed .car/.mdf")


class Pcff(_Class2):
    id = "pcff"
    name = "PCFF"
    version = "pcff.frc 4.0 (LAMMPS 098ffde)"
    citation = PCFF_CITATION
    frc_name = "pcff.frc"

    def templates(self):
        from .pcff_typing import load_templates
        p = frc_path("pcff_templates.dat")
        if not p.is_file():
            raise ForceFieldError("pcff_templates.dat is not installed (downloaded with pcff.frc)")
        return load_templates(p)


class CompassPublished(_Class2):
    id = "compass_published"
    name = "COMPASS (published subset)"
    version = "compass_published.frc (LAMMPS 098ffde)"
    citation = COMPASS_CITATION
    frc_name = "compass_published.frc"


IFF_URL = "https://bionanostructures.com/wp-content/uploads/2016/02/interface_ff_1_5.zip"
IFF_SHA256 = "42b26c36ee91254eb83b2e87f8ac4dd8258dd59b4d7aa966c5fd8123410a2086"
IFF_FRC_SHA256 = "3ad5a1be7334c646ed6cb813b769d0e89a1aa03fe695013e940626b7df922693"
IFF_DIR = "iff_1_5"
IFF_TERMS = ("not stated: the INTERFACE FF download page (bionanostructures.com/interface-md/) and the archive give no "
             "licence or redistribution statement (read 2026-11-22 and 2026-11-24). MolForge downloads it on request and "
             "never bundles it; cite Heinz, Lin, Mishra, Emami, Langmuir 2013, 29, 1754-1765 (doi 10.1021/la3038846) "
             "and the papers of the models used")
IFF_CITATION = ("Heinz, Lin, Mishra, Emami, Langmuir 2013, 29, 1754-1765 (INTERFACE FF); INTERFACE FF 1.5, "
                "pcff_interface_v1_5.frc; with PCFF: " + PCFF_CITATION)
# INTERFACE_documentation_v1_5.doc, section 2.1 (in the archive): the statement that defines PCFF-IFF + PCFF
IFF_STATEMENT = ("INTERFACE FF 1.5 documentation, 2.1: 'In the .frc file, all new parameters for inorganic compounds and "
                 "polyethylene oxide are identified at the beginning of each line with version and reference numbers "
                 "... (exception: metal parameters supercede the previous metal parameters at the beginning of the "
                 "nonbond section and some organic parameters are updated). ... The atom types for new compounds and "
                 "the atom types for (bio)organic compounds in the original pcff have no overlap.'")
IFF_ZERO = ("none for INTERFACE FF types: zero by IFF's design (its authors' class II data files write zero; "
            "their msi2lmp route: 'Warnings can be ignored')")


def _pcff_molecules_match_iff(molecules) -> list[str]:
    """The condition of PCFF + PCFF-IFF: a PCFF molecule joins an IFF box only where pcff_interface_v1_5.frc gives it
    the same parameters and charges. IFF re-fits the metals, chloride and PCFF's water (o*/h*: 9-6 r0 and eps, the
    h*-o* bond increment 0.3991 -> 0.41), so a PCFF-typed water beside an IFF mineral is refused: type it with PCFF-IFF."""
    from . import get
    iff = get("pcff_iff")
    f = iff.frc()
    out = []
    for pid, mol in molecules:
        if pid != "pcff":
            continue
        x = mol.copy()
        inc = "bond increments" in str((mol.meta.get("charges") or {}).get("method", ""))
        r = assign_class2(x, f, list(x.atoms["gaff_type"]), iff.name, iff.citation, inc,
                          bool(mol.meta.get("class2_zeroed_cross_terms")))
        if not r.ok:
            err = next(i.message for i in r.issues if i.severity == "error")
            out.append(f"{mol.name} (PCFF): PCFF-IFF cannot parametrise it ({err})")
            continue
        diff = []
        for kind in ("atom", "bond", "angle", "dihedral", "improper"):
            mine = {row.label: row for row in mol.types[kind]}
            for row in x.types[kind]:
                a = mine.get(row.label)
                if a is None:
                    continue
                same = (np.allclose(a.params, row.params, atol=1e-9) and abs((a.mass or 0) - (row.mass or 0)) < 1e-9
                        and [(k, tuple(v)) for k, v, _ in a.extra] == [(k, tuple(v)) for k, v, _ in row.extra])
                if not same:
                    diff.append(f"{kind} {row.label}")
        if inc and not np.allclose(np.asarray(mol.atoms["charge"], float), np.asarray(x.atoms["charge"], float),
                                   atol=1e-6):
            diff.append("bond-increment charges")
        if diff:
            out.append(f"{mol.name} (PCFF): PCFF-IFF gives it other parameters ({', '.join(diff[:6])}"
                       f"{'...' if len(diff) > 6 else ''}); type it with PCFF-IFF (plugins.get('pcff_iff').type)")
    return out


class PcffIff(_Class2):
    """PCFF-IFF: INTERFACE FF 1.5's PCFF file (ADR-0022 step 4). Organic molecules are typed with PCFF's templates
    (IFF ships the same file) and take IFF's parameters, which are PCFF's except where IFF re-fits them (metals,
    chloride, water). Inorganic phases come from IFF's model database, typed and charged by its authors
    (``load_model``); their charges are the model's. IFF's types have no cross terms: zero by design, labelled."""
    id = "pcff_iff"
    name = "PCFF-IFF"
    version = "INTERFACE FF 1.5 (pcff_interface_v1_5.frc, pcff.frc 3.5 of 4-April-14)"
    family = "iff"
    citation = IFF_CITATION
    licence = IFF_TERMS
    frc_name = "pcff_interface_v1_5.frc"
    combines_with = (Combination("pcff", "pcff_iff", IFF_STATEMENT,
                                 "sixthpower mixing of the 9-6 terms, PCFF's own rule (IFF is PCFF's form)",
                                 "a PCFF molecule is allowed only where pcff_interface_v1_5.frc gives it the same "
                                 "parameters and charges (checked when the box is built)",
                                 main="pcff_iff", verify=_pcff_molecules_match_iff),)

    def folder(self) -> Path:
        return data_dir() / IFF_DIR

    def frc_file(self) -> Path:
        return self.folder() / self.frc_name

    def file_label(self) -> str:
        return f"{self.frc_name} (INTERFACE FF 1.5)"

    def sources(self) -> list[Source]:
        return [Source("interface_ff_1_5.zip", url=IFF_URL, sha256=IFF_SHA256, bundled=False, licence=IFF_TERMS)]

    def charge_methods(self) -> dict[str, str]:
        return {"increments": f"PCFF-IFF bond increments from {self.frc_name} (organic molecules)",
                "model": "the charges of the IFF model file (.car), as its authors assigned them (inorganic phases)"}

    def header_notes(self) -> list[str]:
        return [*HEADER_NOTES, "# INTERFACE FF types have no cross terms by design: those are zero, labelled on "
                               "their line (as IFF's own data files write them)."]

    def install(self, dest=None, accept: bool = False, archive=None) -> Path:
        """Download INTERFACE FF 1.5 (or take ``archive``, the same zip already downloaded) after the user has seen
        ``IFF_TERMS`` and accepted; sha256-checked. Extracts the PCFF-IFF .frc, its templates, the documentation and the
        model database into ``tools/frc/iff_1_5``; records the terms beside them."""
        import datetime as _dt
        import hashlib
        import io
        import json
        import urllib.request
        import zipfile
        if not accept:
            raise ForceFieldError(f"INTERFACE FF is downloaded on request: read its terms and accept them first. "
                                  f"Terms: {IFF_TERMS}")
        if archive:
            raw = Path(archive).read_bytes()
        else:
            with urllib.request.urlopen(IFF_URL, timeout=120, context=https_context()) as r:          # a pinned https URL
                raw = r.read()
        sha = hashlib.sha256(raw).hexdigest()
        if sha != IFF_SHA256:
            raise ForceFieldError(f"interface_ff_1_5.zip has sha256 {sha}, not the pinned {IFF_SHA256}")
        d = (Path(dest) if dest else data_dir()) / IFF_DIR
        d.mkdir(parents=True, exist_ok=True)
        root = d.resolve()
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            for i in z.infolist():
                parts = i.filename.split("/")
                if i.is_dir() or len(parts) < 2 or "~$" in parts[-1]:
                    continue
                if parts[1] == "FORCE_FIELDS" and parts[-1].startswith("pcff_interface_v1_5") and len(parts) == 3:
                    rel = Path(parts[-1])
                elif parts[1] == "MODEL_DATABASE":
                    rel = Path(*parts[1:])
                elif parts[-1] == "INTERFACE_documentation_v1_5.doc":
                    rel = Path(parts[-1])
                else:
                    continue
                p = (root / rel).resolve()
                if root not in p.parents:
                    raise ForceFieldError(f"interface_ff_1_5.zip: unsafe path {i.filename}")
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_bytes(z.read(i))
        got = hashlib.sha256((d / self.frc_name).read_bytes()).hexdigest()
        if got != IFF_FRC_SHA256:
            raise ForceFieldError(f"{self.frc_name} has sha256 {got}, not the pinned {IFF_FRC_SHA256}")
        (d / "terms.json").write_text(json.dumps(
            {"url": IFF_URL, "sha256": sha, "terms": IFF_TERMS, "accepted": _dt.date.today().isoformat()}, indent=1),
            encoding="utf-8")
        return d / self.frc_name

    def zero_cross_types(self) -> tuple[frozenset, str]:
        """IFF's own types: the #atom_types entries of versions 3.2 and later, which the documentation names as IFF's
        (2.1: 'identified at the beginning of each line with version and reference numbers'). IFF adds no cross-term
        entries for them, and its authors' class II data files (MODEL_DATABASE/SILICA/*.lammps05) write every cross
        term as zero."""
        return frozenset(e.types[0] for e in self.frc().item("#atom_types").entries if float(e.ver) >= 3.2), IFF_ZERO

    def templates(self):
        from .pcff_typing import load_templates
        p = self.folder() / "pcff_interface_v1_5_templates.dat"
        if not p.is_file():
            raise ForceFieldError("pcff_interface_v1_5_templates.dat is not installed (it comes with INTERFACE FF)")
        return load_templates(p)

    def models(self) -> list[str]:
        """The structures of IFF's model database, as ``FOLDER/name`` (without the extension)."""
        base = self.folder() / "MODEL_DATABASE"
        return sorted(str(p.relative_to(base).with_suffix("")).replace("\\", "/") for p in base.rglob("*.car"))

    def load_model(self, model: str, reps=(1, 1, 1)):
        """An IFF model (``FOLDER/name`` from ``models()``, or a path to any IFF-typed ``.car``) as a System with its
        authors' types and charges and every PCFF-IFF parameter, repeated ``reps`` times along its cell vectors.
        Returns the ``TypingResult``."""
        import hashlib

        from ...io.msi import read_car_mdf
        car = Path(model)
        if not car.suffix:
            car = self.folder() / "MODEL_DATABASE" / f"{model}.car"
        if not car.is_file():
            raise ForceFieldError(f"no IFF model {model} (see plugins.get('pcff_iff').models())")
        s = read_car_mdf(car)
        if tuple(int(x) for x in reps) != (1, 1, 1):
            from ...model.system import supercell
            s = supercell(s, reps)
        q = np.asarray(s.atoms["charge"], float).copy()
        res = self.assign(s, list(s.atoms["gaff_type"]), use_increments=False)
        s.atoms["charge"] = q
        s.meta["charges"] = {"method": "INTERFACE FF model charges (the .car file)",
                             "note": f"{car.name}, sha256 {hashlib.sha256(car.read_bytes()).hexdigest()[:16]}...: "
                                     "the charges IFF's authors assigned"}
        s.meta["iff_model"] = {"file": car.name, "sha256": hashlib.sha256(car.read_bytes()).hexdigest(),
                               "reps": [int(x) for x in reps]}
        from ..gaff import Issue
        if abs(float(q.sum())) > 1e-3:
            res.issues.append(Issue("warning", f"{car.name}: net charge {q.sum():+.4f} e (IFF's documentation: "
                                               "'the net charge should be 0.0000e')"))
        res.system = s
        return res


def energy(folder, data: str, params: str | None, cutoff: float, tag: str) -> dict:
    """Single-point energy per term (kcal/mol) of a class II data file in LAMMPS, with plain cutoff Coulomb."""
    import re

    from ... import tools
    c = CLASS2_CONVENTIONS
    lines = [f"units {c.units}", f"atom_style {c.atom_style}", f"bond_style {c.bond_style}",
             f"angle_style {c.angle_style}", f"dihedral_style {c.dihedral_style}", f"improper_style {c.improper_style}",
             f"pair_style lj/class2/coul/cut {cutoff:.3f}", f"pair_modify mix {c.mix}",
             f"special_bonds {c.special_bonds}", "neigh_modify one 20000 page 400000", f"read_data {data}",
             *([f"include {params}"] if params else []),
             "thermo_style custom step pe ebond eangle edihed eimp evdwl ecoul", "thermo_modify format float %.10f",
             "run 0"]
    folder = Path(folder)
    (folder / f"{tag}.in").write_text("\n".join(lines) + "\n", encoding="utf-8")
    r = tools.run([tools.lammps().require(), "-in", f"{tag}.in", "-log", f"{tag}.log", "-screen", "none"],
                  cwd=folder, timeout=600)
    log = (folder / f"{tag}.log").read_text(encoding="utf-8", errors="replace") if (folder / f"{tag}.log").exists() else ""
    m = re.search(r"Step\s+PotEng\s+E_bond\s+E_angle\s+E_dihed\s+E_impro\s+E_vdwl\s+E_coul\s*\n\s*0\s+(.+)", log)
    if not m:
        err = re.findall(r"ERROR.*", log + r.stdout)
        raise ForceFieldError(f"LAMMPS single point {tag} failed (exit {r.returncode}): {err[:2]}")
    pe, eb, ea, ed, ei, ev, ec = (float(x) for x in m.group(1).split()[:7])
    return {"bond": eb, "angle": ea, "dihedral": ed, "improper": ei, "vdw": ev, "coulomb": ec, "total": pe}


def msi2lmp_check(system, plugin, workdir, tol_kcal: float = 1e-3) -> dict:
    """The reference check of the class II output (ADR-0022 §2): ``system`` (typed and charged by ``plugin``) as
    MolForge writes it, against msi2lmp's data file for the same types, charges and coordinates, both evaluated by
    LAMMPS term by term (bonds, angles with bond-bond and bond-angle, dihedrals with their cross terms, impropers with
    angle-angle, 9-6 LJ, Coulomb). ``ok`` when every term agrees within ``tol_kcal``."""
    import shutil

    from ... import tools
    from ...io.lammps_data import write_data
    from ...io.msi import write_car_mdf
    from ...model.system import Cell
    from ..lammps_params import write_params
    wd = Path(workdir).resolve()
    wd.mkdir(parents=True, exist_ok=True)
    s = system.copy()
    reps = np.ones(3, int)
    if s.cell is None:                                     # a molecule: a box large enough for no image in reach
        centre = np.asarray(s.positions, float).mean(axis=0)
        s.atoms["position"] = np.asarray(s.positions, float) - centre + 50.0
        s.cell = Cell.orthorhombic(100.0, 100.0, 100.0)
        cutoff = 40.0
    else:      # a periodic model; not a round number, which lattice lengths can equal
        cutoff = 9.8765
        # LAMMPS excludes 1-2 and 1-3 pairs only for images within half a box length (minimum_image_check): a cell
        # narrower than twice the cutoff makes that depend on how the atoms are wrapped, so check a supercell
        from ...model.system import perpendicular_widths, supercell
        reps = np.maximum(1, np.ceil((2 * cutoff + 1.0) / perpendicular_widths(s.cell))).astype(int)
        if reps.max() > 1:
            q = np.asarray(s.atoms["charge"], float)
            big = supercell(s, reps)
            r = plugin.assign(big, list(big.atoms["gaff_type"]), use_increments=False,
                              allow_missing_cross_terms=bool(system.meta.get("class2_zeroed_cross_terms")))
            if not r.ok:
                raise ForceFieldError(f"the {tuple(reps)} supercell could not be parametrised: {r.issues[:2]}")
            big.atoms["charge"] = np.tile(q, int(np.prod(reps)))
            s = big
    # both programs read the same coordinates: the data file's 6 decimals (else a pair within 1e-6 A of the plain
    # Coulomb cutoff counts in one file and not the other, a jump of 332 q1 q2 / rc kcal/mol)
    s.atoms["position"] = np.round(np.asarray(s.positions, float), 6)
    write_data(s, wd / "molforge.data", "full")
    write_params(s, wd / "molforge.params")
    ours = energy(wd, "molforge.data", "molforge.params", cutoff, "molforge")
    write_car_mdf(s, wd / "ref")
    frc = plugin.frc()
    crlf = wd / f"{Path(frc.path).stem}_crlf.frc"         # msi2lmp seeks: CRLF on Windows (see io/msi.py)
    crlf.write_bytes(Path(frc.path).read_bytes().replace(b"\r\n", b"\n").replace(b"\n", b"\r\n"))
    exe = tools.msi2lmp().require()
    # -print 3: msi2lmp looks up out-of-plane angle-angle terms with the equivalences only at print level 3 or more
    # (GetParameters.c); -ignore when MolForge zeroed missing cross terms (msi2lmp then zeroes them too)
    args = [exe, "ref", "-class", "2", "-frc", crlf.stem, "-nocenter", "-print", "3"]
    if system.meta.get("class2_zeroed_cross_terms") or system.meta.get("class2_cross_terms_zero_by_design"):
        args.append("-ignore")
    r = tools.run(args, cwd=wd, timeout=600, env={"MSI2LMP_LIBRARY": str(wd)})
    if not (wd / "ref.data").exists():
        raise ForceFieldError(f"msi2lmp did not write a data file: {(r.stdout + r.stderr)[-600:]}")
    raw = energy(wd, "ref.data", None, cutoff, "msi2lmp_raw")
    # msi2lmp's AngleAngle Coeffs carry theta(K-J-L) second and theta(I-J-L) third; LAMMPS reads theta0_2 as I-J-L
    # and theta0_3 as K-J-L. The reference is msi2lmp with those two columns put in the order LAMMPS reads
    swapped = _swap_angleangle_thetas(wd / "ref.data", wd / "ref_fixed.data")
    ref = energy(wd, "ref_fixed.data", None, cutoff, "msi2lmp")
    diff = {k: ours[k] - ref[k] for k in ours}
    shutil.copy2(wd / "ref.data", wd / "msi2lmp_reference.data")
    return {"molforge": ours, "msi2lmp": ref, "msi2lmp_as_written": raw, "difference": diff,
            "angleangle_types_reordered": swapped, "supercell": tuple(int(x) for x in reps),
            "msi2lmp_order_effect_kcal_mol": raw["improper"] - ref["improper"],
            "tolerance_kcal_mol": tol_kcal, "cutoff": cutoff,
            "ok": all(abs(v) <= tol_kcal for v in diff.values()), "msi2lmp_messages": r.stdout[-1500:]}


def _swap_angleangle_thetas(src: Path, dst: Path) -> int:
    """A copy of an msi2lmp data file with columns theta2 and theta3 of its AngleAngle Coeffs exchanged; returns how
    many types had them different."""
    lines = Path(src).read_text(encoding="utf-8", errors="replace").splitlines()
    out, inside, n = [], False, 0
    for ln in lines:
        s = ln.strip()
        if s.startswith("AngleAngle Coeffs"):
            inside = True
            out.append(ln)
            continue
        if inside and s and s[0].isalpha():
            inside = False
        w = ln.split()
        if inside and len(w) >= 7 and w[0].isdigit():
            if w[5] != w[6]:
                n += 1
            w[5], w[6] = w[6], w[5]
            ln = " ".join(w)
        out.append(ln)
    Path(dst).write_text("\n".join(out) + "\n", encoding="utf-8")
    return n
