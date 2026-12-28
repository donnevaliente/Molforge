"""Trigonal boron in GAFF2 (ADR-0053, user decisions 2026-12-22): one MolForge type, ``b3``, whose terms are fitted.

GAFF2 has no boron. A boronic ester (a dioxaborolane, R–B(OR)2) is typed as GAFF2 everywhere else, and the boron
gets the type ``b3``:

* **Typing.** antechamber types the molecule as usual; it calls the boron ``B`` and gives every neighbour its GAFF2
  type (``os`` for the ester oxygens, ``c3``/``ca`` for the carbon on boron), so those atoms keep the parameters
  they have in any other GAFF2 molecule. Only a neutral boron with three neighbours is ``b3``; a tetrahedral
  borate is refused.
* **The other terms.** parmchk2 knows no boron, so it reads the boron as a stand-in type (``STAND_IN``, a
  cyclopropene carbon, which a boron network does not contain; a molecule that does is refused). Every term it gives
  with the stand-in is dropped.
* **The boron terms** come from a boron parameter set (``BoronSet``): the bonds and angles fitted to a QM Hessian
  (Seminario), the torsions to QM scans or a ring check, as the boron Fit Term bundles produce them; the LJ borrowed
  from UFF (Rappé et al. 1992, as RDKit ships it), labelled so. Which sets: the one MolForge ships once the user
  accepts it (``core/ff/fits/gaff2/boron/``), or the project's own (``structures/fits/boron/``), which takes its
  place term by term. A boron term found in neither is an error naming the term and the fit that gives it.
* **Charges** are RESP as for every GAFF2 molecule (HF/6-31G* covers boron).
"""
from __future__ import annotations

import json
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..model.system import Provenance, System
from . import gaff
from .amber import Frcmod, Term

BORON = "b3"
STAND_IN = "cu"                       # parmchk2 must know the type; GAFF2's sp2 carbon of a three-membered ring
Z_BORON = 5
BUILTIN = Path(__file__).resolve().parent / "fits" / "gaff2" / "boron"
FIT_HINT = ("fit the boron terms first: molforge boron-fit-export (two QM bundles on the cluster), then "
            "boron-fit-import and boron-fit-accept")
UFF_CITATION = "Rappé, Casewit, Colwell, Goddard, Skiff, J. Am. Chem. Soc. 114, 10024 (1992) (UFF)"


class BoronError(gaff.TypingError):
    pass


@dataclass
class BoronTerm:
    kind: str                          # bond | angle | dihedral | improper
    types: tuple[str, ...]
    values: tuple                      # AMBER units: bond (k, r0); angle (k, theta0); improper (pk, phase, pn);
    #                                    dihedral ((idivf, pk, phase, pn), ...)
    source: str = ""
    role: str = "fitted"               # fitted (QM) | checked (kept after a QM check) | borrowed (another FF)


@dataclass
class BoronSet:
    """One set of ``b3`` parameters, with where each came from."""
    mass: float = 10.811
    lj: tuple[float, float] | None = None          # (R*, eps): AMBER's NONBON columns
    lj_source: str = ""
    terms: list[BoronTerm] = field(default_factory=list)
    level: str = ""
    origin: str = ""
    notes: list[str] = field(default_factory=list)
    # the fit's checks as accepted (boronfit.accept): passed, what failed; every typing with the set states a failure
    validation: dict = field(default_factory=dict)

    def find(self, kind: str, types: tuple[str, ...]) -> BoronTerm | None:
        for t in self.terms:
            if t.kind == kind and (t.types == types or (kind != "improper" and t.types == types[::-1])):
                return t
        return None


def uff_lj() -> tuple[tuple[float, float], str]:
    """Boron's UFF Lennard-Jones as AMBER (R*, eps): x/2 and D (RDKit's UFF table)."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles("CB(O)O"))
    i = next(a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() == Z_BORON)
    x, d = AllChem.GetUFFVdWParams(m, i, i)
    return (x / 2.0, d), (f"UFF boron, x {x:.3f} Å, D {d:.3f} kcal/mol ({UFF_CITATION}; RDKit's table): borrowed, "
                          "not fitted")


def set_from_dict(d: dict, origin: str = "") -> BoronSet:
    s = BoronSet(mass=float(d.get("mass", 10.811)), lj=tuple(d["lj"]) if d.get("lj") else None,
                 lj_source=d.get("lj_source", ""), level=d.get("level", ""), origin=origin, notes=d.get("notes", []),
                 validation=d.get("validation", {}))
    for t in d.get("terms", []):
        vals = tuple(tuple(v) for v in t["values"]) if t["kind"] == "dihedral" else tuple(t["values"])
        s.terms.append(BoronTerm(t["kind"], tuple(t["types"]), vals, t.get("source", ""), t.get("role", "fitted")))
    return s


def set_to_dict(s: BoronSet) -> dict:
    return {"mass": s.mass, "lj": list(s.lj) if s.lj else None, "lj_source": s.lj_source, "level": s.level,
            "notes": s.notes, "validation": s.validation, "terms": [{"kind": t.kind, "types": list(t.types),
                                         "values": [list(v) for v in t.values] if t.kind == "dihedral"
                                         else list(t.values), "source": t.source, "role": t.role}
                                        for t in s.terms]}


def _read(folder: Path | None, origin: str) -> list[BoronSet]:
    if folder is None or not Path(folder).is_dir():
        return []
    out = []
    for p in sorted(Path(folder).glob("*.json")):
        try:
            out.append(set_from_dict(json.loads(p.read_text(encoding="utf-8")), f"{origin}/{p.name}"))
        except (ValueError, KeyError, TypeError):
            continue                   # not a boron set MolForge wrote
    return out


def boron_sets(project=None) -> BoronSet:
    """The boron terms a typing uses: MolForge's accepted ones, with the project's own in place of a shipped term;
    the UFF LJ unless a set gives its own."""
    merged = BoronSet()
    lj, src = uff_lj()
    merged.lj, merged.lj_source = lj, src
    own = _read(project.path("structures", "fits", "boron"), "structures/fits/boron") if project is not None else []
    for s in _read(BUILTIN, "MolForge built-in core/ff/fits/gaff2/boron") + own:   # later sets win, term by term
        for t in s.terms:
            old = merged.find(t.kind, t.types)
            if old is not None:
                merged.terms.remove(old)
            merged.terms.append(BoronTerm(t.kind, t.types, t.values, f"{t.source} [{s.origin}]", t.role))
        if s.lj:
            merged.lj, merged.lj_source = s.lj, f"{s.lj_source} [{s.origin}]"
        if s.validation:
            merged.validation = {**s.validation, "set": s.origin}
        merged.level = s.level or merged.level
    return merged


def boron_atoms(system: System) -> list[int]:
    return [i for i, z in enumerate(np.asarray(system.atoms["element"], int)) if z == Z_BORON]


def check(system: System) -> list[int]:
    """The boron atoms to type ``b3``; ``BoronError`` for a boron that is not a neutral three-connected one."""
    idx = boron_atoms(system)
    nb = system.neighbors()
    fc = np.asarray(system.atoms.get("formal_charge", np.zeros(system.n_atoms)), int)
    bad = [i for i in idx if len(nb[i]) != 3 or fc[i] != 0]
    if bad:
        i = bad[0]
        raise BoronError(f"atom {i + 1} is a boron with {len(nb[i])} neighbours and charge {fc[i]:+d}: MolForge's "
                         "boron type b3 is a neutral trigonal boron (a boronic ester or acid); tetrahedral borates "
                         "have no parameters here. Use UFF or DREIDING for them.")
    return idx


def _frcmod(fm: Frcmod, bset: BoronSet) -> tuple[Frcmod, dict]:
    """parmchk2's terms without the stand-in, plus the boron set's, renamed. Returns the merged Frcmod and the
    boron set's term behind each key (for the provenance)."""
    def has(types):
        return STAND_IN in types
    out = Frcmod(fm.path)
    for attr in ("masses", "bonds", "angles", "dihedrals", "impropers", "nonbonded"):
        setattr(out, attr, {k: v for k, v in getattr(fm, attr).items() if not has(k if isinstance(k, tuple) else (k,))})
    out.masses[BORON] = Term((BORON,), (bset.mass,), 0, "boron mass")
    if bset.lj:
        out.nonbonded[BORON] = Term((BORON,), tuple(bset.lj), 0, bset.lj_source)
    behind = {}
    for t in bset.terms:
        if t.kind == "dihedral":
            out.dihedrals[t.types] = [Term(t.types, tuple(v), 0, t.source) for v in t.values]
        else:
            store = {"bond": out.bonds, "angle": out.angles, "improper": out.impropers}[t.kind]
            store[t.types] = Term(t.types, tuple(t.values), 0, t.source)
        behind[(t.kind, t.types)] = t
    return out, behind


def type_boron(system: System, project=None, bset: BoronSet | None = None, allow_analogs: bool = False,
               workdir: str | Path | None = None, allow_equivalents: bool = True):
    """GAFF2 typing of a molecule with trigonal boron (module docstring). Returns gaff's ``TypingResult``; a ``b3``
    term missing from the boron set is an error in its issues, with the fit to run."""
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="molforge_boron_"))
    wd.mkdir(parents=True, exist_ok=True)
    idx = check(system)
    gtypes = gaff.run_antechamber(system, wd, "gaff2")
    if STAND_IN in gtypes:
        raise BoronError(f"this molecule has a GAFF2 {STAND_IN} carbon, the stand-in MolForge uses for boron in "
                         "parmchk2; it cannot be typed together with boron")
    for i in idx:
        gtypes[i] = BORON
    return parametrize(system, gtypes, wd, project, bset, allow_analogs, allow_equivalents)


def parametrize(system: System, gtypes: list[str], wd: Path, project=None, bset: BoronSet | None = None,
                allow_analogs: bool = False, allow_equivalents: bool = True, base_types: dict | None = None,
                frcmod: Frcmod | None = None):
    """GAFF2 terms for a system whose types are known and include ``b3`` (``type_boron``, and ``gaff.parametrize_typed``
    for chains typed from oligomers and cured networks). ``frcmod``: one made here before for the same chemistry (it
    already carries the boron terms); parmchk2 is then not run."""
    if bset is None and project is None:
        from ..project import Project
        project = Project.active                  # the window's project, or the command's (project.Project.active)
    bset = bset or boron_sets(project)
    if frcmod is None:
        shown = [STAND_IN if t == BORON else t for t in gtypes]
        gaff.write_typed_mol2(system, shown, wd / "typed.mol2", gaff.parmchk_atoms(system, shown))
        merged, behind = _frcmod(gaff.run_parmchk2(wd, "gaff2"), bset)
    else:
        merged, behind = frcmod, {(t.kind, t.types): t for t in bset.terms}
    # a torsion with the boron only at an end has GAFF2's own term for its central bond (X-ca-ca-X, X-c3-os-X): the
    # AMBER wildcard rule, sourced from gaff2.dat, not a boron fit
    from .. import tools
    from .amber import lookup_dihedral, parse_dat
    ap = parse_dat(tools.gaff_file("gaff2"))
    system.perceive_topology()
    for row in system.topology.get("dihedrals", {}).get("atoms", []):
        key = tuple(gtypes[int(a)] for a in row)
        if BORON in key and BORON not in key[1:3] and key not in merged.dihedrals \
                and key[::-1] not in merged.dihedrals:
            loc = lookup_dihedral(ap, *key)
            if loc:
                merged.dihedrals[key] = list(loc)
    res = gaff._parametrize(system, gtypes, merged, "gaff2", allow_analogs, allow_equivalents, wd, base_types)
    # the boron rows: their own provenance, not GAFF2's; no "not located" notes for them
    seen: set[str] = set()
    res.issues = [i for i in res.issues if not (BORON in i.message and "was not located" in i.message)
                  and not (i.message in seen or seen.add(i.message))]
    for kind in ("atom", "bond", "angle", "dihedral", "improper"):
        tt = system.types.get(kind)
        if tt is None:
            continue
        for row in tt.rows:
            if BORON not in row.label.split("-"):
                continue
            if kind == "atom":
                row.provenance = Provenance(bset.lj_source or "boron LJ", None, None, UFF_CITATION, False,
                                            "borrowed from UFF, labelled", None, "borrowed")
                continue
            key = tuple(row.label.split("-"))
            t = behind.get((kind, key)) or behind.get((kind, key[::-1]))
            if t is not None:
                row.provenance = Provenance(t.source, None, None, "MolForge boron fit (ADR-0053)", t.role != "fitted",
                                            f"{t.role.upper()} boron term", None, t.role)
    if not any(t.kind == "improper" and t.types[2] == BORON for t in bset.terms):
        # tleap's rule (an improper only when a term exists) would leave the boron free to pyramidalise
        res.issues.append(gaff.Issue("error", f"improper centred on {BORON}: no fitted boron parameter (it keeps the "
                                              "boron planar)"))
    if any(i.severity == "error" and BORON in i.message for i in res.issues):
        res.issues.append(gaff.Issue("error", f"GAFF2 has no boron, and MolForge has no fitted {BORON} term for "
                                              f"some of this molecule's: {FIT_HINT}"))
    v = bset.validation or {}
    if v and not v.get("passed", True):
        res.issues.append(gaff.Issue("warning", f"the {BORON} set was accepted although its checks failed: "
                                                + ("; ".join(v.get("failed", [])) or "see its validation record")))
    system.meta.setdefault("forcefield", {})["boron"] = {
        "type": BORON, "lj": bset.lj_source, "level": bset.level, "validation": v,
        "terms": sorted({o.origin for o in [bset]} | {t.source.split("[")[-1].rstrip("]") for t in bset.terms})}
    return res
