"""GAFF / GAFF2 atom typing and parametrisation, fully local (ADR-0006 + amendment).

Pipeline
1. **Typing:** native antechamber (``tools/amber``) ``-at gaff2`` on an explicit-H MDL molfile.
   The element sequence must survive index by index (asserted).
2. **Parameter resolution:** ``parmchk2 -a Y`` lists every needed term, already resolved from the
   AMBER wildcards (``X-c3-c3-X``), and marks analogy-derived terms with a "same as ..." comment.
3. **Provenance:** every term is looked up in the parsed ``gaff2.dat`` with the AMBER matching rules.
   *Direct* terms cite the file line. parmchk2-filled terms come in tiers (user decision, Phase 1.5):

   ======================  ==========  =====================  =======================================
   tier                    penalty     default                validation
   ======================  ==========  =====================  =======================================
   EQUIVALENT              0           accepted (labelled)    info
   ANALOG                  (0, 50]     opt-in                 warning (error until opted in)
   ANALOG, refit advised   > 50        opt-in                 warning + "recommend a QM torsion refit"
   ======================  ==========  =====================  =======================================

   Every non-direct output line is labelled ``EQUIVALENT|ANALOG (penalty p) from <types> via parmchk2``.
4. **LAMMPS conversion:** bonded conventions follow moltemplate's ``gaff2.lt`` (amber2lt.py):
   bond/angle ``harmonic`` with AMBER K unchanged; ``dihedral fourier`` with K = PK/IDIVF;
   ``improper cvff`` K d n with the central atom 3rd and d = -1 for phase 180 (+1 for 0);
   ``special_bonds amber``; sigma = 2 R* / 2^(1/6); ``mix arithmetic`` (Lorentz-Berthelot).
   Non-bonded cutoff and long-range dispersion are chosen per box (``ff/nonbonded.py``).
"""
from __future__ import annotations

import itertools
import re
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .. import tools
from ..build.rdkit_bridge import to_molblock
from ..model.system import Provenance, System, TypeRow, TypeTable
from .amber import (
    Frcmod,
    Term,
    is_analog,
    is_unresolved,
    lookup_angle,
    lookup_bond,
    lookup_dihedral,
    lookup_improper,
    max_penalty,
    parse_dat,
    parse_frcmod,
    penalty_of,
)
from .plugins.amber_family import AMBER_CONVENTIONS

GAFF_CITATION = "Wang, Wolf, Caldwell, Kollman, Case, J. Comput. Chem. 2004, 25, 1157 (GAFF; as requested by the antechamber README)"
# The conventions belong to the GAFF plugin (ff/plugins/amber_family.py, ADR-0022 §2); these names stay for callers.
STYLES = AMBER_CONVENTIONS.styles()
STYLE_SOURCE = AMBER_CONVENTIONS.source
REFIT_PENALTY = 50.0   # above this, recommend a QM torsion refit (user decision, Phase 1.5)


@dataclass
class Issue:
    severity: str            # "error" | "warning" | "info"
    message: str
    where: str = ""
    fix: str | None = None

    def __str__(self) -> str:
        return f"[{self.severity}] {self.message}" + (f" ({self.where})" if self.where else "")


@dataclass
class TypingResult:
    system: System
    issues: list[Issue] = field(default_factory=list)
    analog_terms: list[str] = field(default_factory=list)        # penalty > 0
    equivalent_terms: list[str] = field(default_factory=list)    # penalty 0 (type equivalence)
    refit_terms: list[str] = field(default_factory=list)         # analog with penalty > REFIT_PENALTY
    workdir: Path | None = None
    dropped_terms: list[str] = field(default_factory=list)       # impropers left out (DROP_IMPROPER_CENTRES)

    @property
    def ok(self) -> bool:
        return not any(i.severity == "error" for i in self.issues)


class TypingError(RuntimeError):
    pass


# --------------------------------------------------------------------------- antechamber / parmchk2
def run_antechamber(system: System, workdir: Path, atom_type: str = "gaff2") -> list[str]:
    tools.amberhome().require()
    mol = workdir / "in.mol"
    mol.write_text(to_molblock(system), encoding="utf-8")
    net = int(system.atoms.get("formal_charge", np.zeros(1)).sum())
    cmd = [tools.amber_bin("antechamber"), "-i", "in.mol", "-fi", "mdl", "-o", "typed.mol2", "-fo", "mol2",
           "-at", atom_type, "-an", "no", "-dr", "no", "-nc", str(net)]
    r = tools.run(cmd, cwd=workdir, env=tools.amberhome().env, timeout=600)
    out = workdir / "typed.mol2"
    if r.returncode != 0 or not out.exists():
        raise TypingError(f"antechamber failed (exit {r.returncode}):\n{(r.stdout + r.stderr)[-1500:]}")
    types, xyz = _read_mol2_types(out)
    # Order guard: antechamber keeps coordinates (4 decimals), so positions must match index by index.
    if len(types) != system.n_atoms or not np.allclose(xyz, system.positions, atol=2e-3):
        raise TypingError("antechamber changed the atom order or count; refusing to assign types")
    return types


def _read_mol2_types(path: Path) -> tuple[list[str], np.ndarray]:
    types, xyz, on = [], [], False
    for line in path.read_text().splitlines():
        if line.startswith("@<TRIPOS>"):
            on = line.strip() == "@<TRIPOS>ATOM"
            continue
        if on and line.strip():
            tok = line.split()
            xyz.append([float(tok[2]), float(tok[3]), float(tok[4])])
            types.append(tok[5])
    return types, np.array(xyz, float).reshape(-1, 3)


def run_parmchk2(workdir: Path, version: str = "gaff2") -> Frcmod:
    cmd = [tools.amber_bin("parmchk2"), "-i", "typed.mol2", "-f", "mol2", "-o", "all.frcmod", "-s", version, "-a", "Y"]
    r = tools.run(cmd, cwd=workdir, env=tools.amberhome().env, timeout=600)
    if r.returncode != 0 or not (workdir / "all.frcmod").exists():
        raise TypingError(f"parmchk2 failed (exit {r.returncode}): {(r.stdout + r.stderr)[-800:]}")
    return parse_frcmod(workdir / "all.frcmod")


# --------------------------------------------------------------------------- what GAFF covers
GAFF_ELEMENTS = {1: "H", 6: "C", 7: "N", 8: "O", 9: "F", 15: "P", 16: "S", 17: "Cl", 35: "Br", 53: "I"}


def check_gaff_elements(system: System, version: str = "gaff2") -> None:
    """Refuse what GAFF has no parameters for, before antechamber runs, with what to use instead.

    * an element outside GAFF's ten (Si, B, metals, noble gases): parmchk2 would fill it from a carbon type ("same as
      c3"), which is not an analog but another element;
    * a lone ion (Na+, Cl-, Zn2+): GAFF's types are for atoms in molecules; antechamber gives Cl- the covalent ``cl``
      type, whose Lennard-Jones parameters are not an ion's."""
    from ..model.elements import SYMBOL
    name = version.upper()
    el = np.asarray(system.atoms["element"], int)
    other = sorted({int(z) for z in el if int(z) not in GAFF_ELEMENTS})
    if other:
        syms = ", ".join(SYMBOL.get(z, str(z)) for z in other)
        raise TypingError(f"{name} has no parameters for {syms}: it covers only "
                          f"{', '.join(GAFF_ELEMENTS.values())}. Use UFF or DREIDING (any of their elements), PCFF "
                          "(Si in siloxanes), or a typed .car/.mdf from INTERFACE FF.")
    bonded = np.zeros(system.n_atoms, bool)
    b = system.topology.get("bonds", {}).get("atoms")
    if b is not None and len(b):
        bonded[np.asarray(b, int).ravel()] = True
    fc = np.asarray(system.atoms.get("formal_charge", np.zeros(system.n_atoms)), int)
    lone = [i for i in range(system.n_atoms) if not bonded[i]]
    if lone:
        sy = system.symbols()

        def ion(i: int) -> str:
            q = int(fc[i])
            return sy[i] + ("" if not q else (str(abs(q)) if abs(q) > 1 else "") + ("+" if q > 0 else "-"))
        what = ", ".join(dict.fromkeys(ion(i) for i in lone))
        raise TypingError(f"{name} has no parameters for a lone atom or ion ({what}): its types are for atoms in "
                          "molecules. Give an ion its published parameters (for example Joung-Cheatham for Na+ and "
                          "Cl-) in a parameter file (*.mfparams.toml, Chapter 7, Ionic conductivity) and add it as a "
                          "species from that file.")
    try:                                  # unpaired electrons: GAFF's types are for closed-shell molecules
        from rdkit import Chem

        from ..build.rdkit_bridge import rdkit_from_system
        m = Chem.RWMol(rdkit_from_system(system))
        Chem.Kekulize(m, clearAromaticFlags=True)   # aromatic bonds count 1.5 each: thiophene's S would read as 3-valent
        for a in m.GetAtoms():
            a.SetNoImplicit(True)
            a.SetNumRadicalElectrons(0)
        Chem.rdmolops.AssignRadicals(m)
        rad = [(a.GetIdx(), a.GetNumRadicalElectrons()) for a in m.GetAtoms() if a.GetNumRadicalElectrons()]
    except Exception:                     # a structure RDKit cannot hold is antechamber's to judge
        rad = []
    if rad:
        sy = system.symbols()
        where = ", ".join(f"atom {i + 1} ({sy[i]})" for i, _ in rad[:4])
        raise TypingError(f"{name} has no types for unpaired electrons ({sum(n for _, n in rad)} at {where}): its "
                          "types are for closed-shell molecules. If this is not meant to be a radical, a hydrogen or "
                          "the charge is missing.")


# --------------------------------------------------------------------------- main entry
def assign_gaff(system: System, version: str = "gaff2", allow_analogs: bool = False,
                workdir: str | Path | None = None, allow_equivalents: bool = True) -> TypingResult:
    """Type and parametrise a single molecule (or small cluster) in place.

    parmchk2-filled terms come in two tiers, both labelled: *equivalent* (penalty 0, an atom-type
    equivalence from PARMCHK.DAT such as c6 → c3; accepted by default, reported as info; pass
    ``allow_equivalents=False`` to be strict) and *analog* (penalty > 0, an estimate; opt-in with
    ``allow_analogs``; above ``REFIT_PENALTY`` a QM torsion refit is recommended).
    """
    el = {int(z) for z in system.atoms["element"]}
    if version == "gaff2" and 5 in el and el - {5} <= set(GAFF_ELEMENTS):
        # trigonal boron: GAFF2 elsewhere, MolForge's fitted b3 type on the boron (ADR-0053), with the accepted boron
        # set of the project in use
        from .boron import type_boron
        return type_boron(system, allow_analogs=allow_analogs, workdir=workdir, allow_equivalents=allow_equivalents)
    check_gaff_elements(system, version)
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="molforge_gaff_"))
    wd.mkdir(parents=True, exist_ok=True)
    gtypes = run_antechamber(system, wd, version)
    fm = run_parmchk2(wd, version)
    return _parametrize(system, gtypes, fm, version, allow_analogs, allow_equivalents, wd, None)


PARMCHK_DIRECT = 300      # atoms: a larger structure goes to parmchk2 as one fragment per local environment


def parmchk_atoms(system: System, gtypes: list[str]) -> list[int]:
    """The atoms parmchk2 needs to see: all of a small structure; for a large one (a long chain, a network's type set),
    one fragment per distinct local environment. parmchk2's terms depend only on the types along each bond, angle,
    dihedral and improper, and every such term lies within two bonds of its second (or central) atom; so atoms whose
    type, neighbours' types and next neighbours' types agree carry the same terms, and the two-bond shell of one of
    them covers all. parmchk2's time grows steeply with size (3 s for 257 atoms, over 10 min for 1,269, 2026-12-23)."""
    n = system.n_atoms
    if n <= PARMCHK_DIRECT:
        return list(range(n))
    nb = system.neighbors()

    def key(i):
        return (gtypes[i], tuple(sorted((gtypes[j], tuple(sorted(gtypes[k] for k in nb[j] if k != i))) for j in nb[i])))
    reps: dict = {}
    for i in range(n):
        reps.setdefault(key(i), i)
    keep: set[int] = set()
    for i in reps.values():
        keep.add(i)
        for j in nb[i]:
            keep.add(j)
            keep.update(nb[j])
    return sorted(keep)


def write_typed_mol2(system: System, gtypes: list[str], path: Path, atoms: list[int] | None = None) -> None:
    """A minimal Tripos mol2 (atoms with GAFF types, bonds) for parmchk2. Coordinates are written as
    they are; parmchk2 uses only the types and the connectivity. ``atoms``: only these (``parmchk_atoms``)."""
    b = system.topology["bonds"]
    idx = list(range(system.n_atoms)) if atoms is None else list(atoms)
    pos = {a: k for k, a in enumerate(idx)}
    bonds = [((int(i), int(j)), o) for (i, j), o in zip(b["atoms"], b["order"]) if int(i) in pos and int(j) in pos]
    code = {1.0: "1", 2.0: "2", 3.0: "3", 1.5: "ar"}
    lines = ["@<TRIPOS>MOLECULE", "MOL", f"{len(idx)} {len(bonds)} 1 0 0", "SMALL", "No Charge", "", "",
             "@<TRIPOS>ATOM"]
    sym, xyz = system.symbols(), system.positions
    for k, a in enumerate(idx):
        x, y, z = xyz[a]
        lines.append(f"{k + 1:7d} {sym[a] + str(k + 1):<8s} {x:10.4f} {y:10.4f} {z:10.4f} {gtypes[a]:<4s} 1 MOL 0.000000")
    lines.append("@<TRIPOS>BOND")
    for k, ((i, j), o) in enumerate(bonds):
        lines.append(f"{k + 1:6d} {pos[i] + 1:6d} {pos[j] + 1:6d} {code.get(float(o), '1')}")
    lines += ["@<TRIPOS>SUBSTRUCTURE", "     1 MOL         1 TEMP              0 ****  ****    0 ROOT", ""]
    Path(path).write_text("\n".join(lines), encoding="ascii", newline="\n")


def parametrize_typed(system: System, gtypes: list[str] | None = None, version: str = "gaff2",
                      allow_analogs: bool = False, workdir: str | Path | None = None,
                      allow_equivalents: bool = True, base_types: dict | None = None,
                      frcmod: Frcmod | None = None) -> TypingResult:
    """Parametrise a system whose GAFF atom types are already known (``gtypes``, or its ``gaff_type``
    column): no antechamber run. Used for structures antechamber cannot type as one molecule, such as a
    crosslinked network whose types come from reaction templates, or a polymer chain typed from an
    oligomer. Topology (angles, dihedrals, impropers) is rebuilt from the bonds; every coefficient comes
    from GAFF through parmchk2, with the same penalty tiers and labels as ``assign_gaff``.

    ``base_types``: type tables (``{"atom": TypeTable, ...}``) to extend, so type numbers stay stable
    across calls (needed when several structures must share one set of LAMMPS types).

    ``frcmod``: a parmchk2 result that already covers every term of this system (from an earlier call on
    the same chemistry); parmchk2 is then not run again. A term it lacks is reported as an error."""
    wd = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="molforge_gaff_"))
    wd.mkdir(parents=True, exist_ok=True)
    gtypes = [str(x) for x in (gtypes if gtypes is not None else system.atoms["gaff_type"])]
    if version == "gaff2" and "b3" in gtypes:            # MolForge's trigonal boron (ADR-0053, ff/boron.py)
        from . import boron
        return boron.parametrize(system, gtypes, wd, allow_analogs=allow_analogs, allow_equivalents=allow_equivalents,
                                 base_types=base_types, frcmod=frcmod)
    if frcmod is None:
        write_typed_mol2(system, gtypes, wd / "typed.mol2", parmchk_atoms(system, gtypes))
    fm = frcmod if frcmod is not None else run_parmchk2(wd, version)
    return _parametrize(system, gtypes, fm, version, allow_analogs, allow_equivalents, wd, base_types)


def _parametrize(system: System, gtypes: list[str], fm: Frcmod, version: str, allow_analogs: bool,
                 allow_equivalents: bool, wd: Path, base_types: dict | None) -> TypingResult:
    base = base_types or {}
    ap = parse_dat(tools.gaff_file(version))
    res = TypingResult(system, workdir=wd)
    src = ap.source_label + " (AmberTools 26)"
    seen: set[str] = set()

    def issue(sev: str, msg: str, where: str = "", fix: str | None = None) -> None:
        if msg not in seen:
            seen.add(msg)
            res.issues.append(Issue(sev, msg, where, fix))

    def prov(term: Term | None, fterm: Term, kind: str, key: tuple, penalty: float | None = None) -> Provenance:
        if is_unresolved(fterm):
            # parmchk2's placeholder ("ATTN, need revision"): no parameter at all, not an analog. Refused even with the
            # analog opt-in (an H-H bond in H2 took it as "accepted" before).
            issue("error", f"{kind} {'-'.join(key)}: GAFF has no parameter for it and parmchk2 found no analog "
                           f"(its placeholder: {fterm.comment.strip()})", where=f"{fm.path.name}:{fterm.line}")
            return Provenance(f"{fm.path.name} (parmchk2 placeholder)", fterm.line, None, GAFF_CITATION, True,
                              "UNRESOLVED placeholder", None, "analog")
        if is_analog(fterm):
            pen = penalty if penalty is not None else penalty_of(fterm)
            tier = "equivalent" if pen == 0.0 else "analog"
            allowed = allow_equivalents if tier == "equivalent" else allow_analogs
            label = f"{kind} {'-'.join(key)}"
            bucket = res.equivalent_terms if tier == "equivalent" else res.analog_terms
            if label not in bucket:
                bucket.append(label)
            if tier == "analog" and pen is not None and pen > REFIT_PENALTY and label not in res.refit_terms:
                res.refit_terms.append(label)
            if tier == "equivalent":
                what = "equivalent-type substitution (parmchk2 penalty 0)"
                sev = "info" if allowed else "error"
                fix = None if allowed else "Allow equivalent-type substitutions (penalty 0)"
            else:
                # Some parmchk2 versions write "same as c3" without a penalty (AmberTools 25's nonbonded c6):
                # an analog of unknown penalty, so it needs the opt-in like any other.
                what = (f"no direct GAFF parameter; analog estimate (parmchk2 penalty {pen})" if pen is not None else
                        "no direct GAFF parameter; analog estimate (parmchk2 reported no penalty)")
                if pen is not None and pen > REFIT_PENALTY:
                    what += f"; penalty > {REFIT_PENALTY:g}: recommend a QM torsion refit"
                sev = "warning" if allowed else "error"
                fix = None if allowed else "Allow analog parameters (opt-in, labelled)"
            issue(sev, f"{label}: {what}: {fterm.comment.strip()}", where=f"{fm.path.name}:{fterm.line}", fix=fix)
            # parmchk2 writes "same as c3-c3-c3-oh" for a specific analog and "Same as X -X -c -o" for a general term
            m = re.search(r"same as\s+([^,]+)", fterm.comment, re.IGNORECASE)
            src_types = m.group(1).strip() if m else "?"
            # The line number refers to parmchk2's frcmod (its source is gaff2.dat via the analogy table).
            return Provenance(f"{fm.path.name} (parmchk2 output from {ap.source_label})", fterm.line, None,
                              GAFF_CITATION, True,
                              f"{tier.upper()} (penalty {pen}) from {src_types} via parmchk2, for {'-'.join(key)}",
                              pen, tier)
        if term is None:
            issue("info", f"{kind} {'-'.join(key)} resolved by parmchk2 but its {ap.path.name} line was not located",
                  where=fm.path.name)
            return Provenance(src, None, ap.sha256, GAFF_CITATION, False, "resolved by parmchk2")
        return Provenance(src, term.line, ap.sha256, GAFF_CITATION, False)

    # ---- atom types
    at = base["atom"].copy() if "atom" in base else TypeTable()
    for t in dict.fromkeys(gtypes):
        mass_t = fm.masses.get(t)
        nb_t = fm.nonbonded.get(t)
        if mass_t is None or nb_t is None:
            res.issues.append(Issue("error", f"atom type {t} has no mass or non-bonded parameters"))
            continue
        p = prov(ap.nonbonded.get(t), nb_t, "nonbonded", (t,))
        src_nb = ap.nonbonded.get(t) if not p.analog and ap.nonbonded.get(t) else nb_t
        rstar, eps = src_nb.values
        sigma = 2.0 * rstar / 2 ** (1 / 6)
        mass = ap.masses[t].values[0] if t in ap.masses else mass_t.values[0]
        at.get_or_add(TypeRow(t, (eps, sigma), "lj", mass, p))
    system.types["atom"] = at
    system.set_column("type", np.array([at.index(t) for t in gtypes], np.int32))
    system.set_column("gaff_type", np.array(gtypes, dtype=object))
    system.perceive_topology()

    # ---- bonded terms
    _assign_bonds(system, gtypes, fm, ap, prov, res, base.get("bond"))
    _assign_angles(system, gtypes, fm, ap, prov, res, base.get("angle"))
    _assign_dihedrals(system, gtypes, fm, ap, prov, res, base.get("dihedral"))
    _assign_impropers(system, gtypes, fm, ap, prov, res, base.get("improper"))
    system.meta["styles"] = dict(STYLES)
    system.meta["styles_source"] = STYLE_SOURCE
    system.meta["forcefield"] = {"name": version.upper(), "file": ap.source_label, "sha256": ap.sha256,
                                 "citation": GAFF_CITATION, "allow_analogs": allow_analogs,
                                 "allow_equivalents": allow_equivalents,
                                 "dropped_impropers": list(res.dropped_terms),
                                 # the plugin that typed it (ADR-0022 §4: the mixing guard reads this)
                                 "plugin": version, "plugin_version": ap.version}
    return res


def _canon(key: tuple) -> tuple:
    return min(key, key[::-1])


def _assign_bonds(s, gt, fm, ap, prov, res, base=None):
    b = s.topology["bonds"]
    tt = base.copy() if base is not None else TypeTable()
    types = []
    for i, j in b["atoms"]:
        key = (gt[i], gt[j])
        f = fm.bonds.get(key) or fm.bonds.get(key[::-1])
        lab = "-".join(_canon(key))
        if f is None:
            res.issues.append(Issue("error", f"no bond parameter for {lab}", f"atoms {i + 1}-{j + 1}"))
            types.append(tt.get_or_add(TypeRow(lab, (0.0, 0.0), "harmonic")))
            continue
        loc = lookup_bond(ap, *key)
        p = prov(loc, f, "bond", _canon(key))
        k, r0 = (loc if (loc and not p.analog) else f).values
        types.append(tt.get_or_add(TypeRow(lab, (k, r0), "harmonic", provenance=p)))
    b["type"] = np.array(types, np.int32)
    s.types["bond"] = tt


def _assign_angles(s, gt, fm, ap, prov, res, base=None):
    a = s.topology["angles"]
    tt = base.copy() if base is not None else TypeTable()
    types = []
    for i, j, k in a["atoms"]:
        key = (gt[i], gt[j], gt[k])
        f = fm.angles.get(key) or fm.angles.get(key[::-1])
        lab = "-".join(_canon(key))
        if f is None:
            res.issues.append(Issue("error", f"no angle parameter for {lab}", f"atoms {i + 1}-{j + 1}-{k + 1}"))
            types.append(tt.get_or_add(TypeRow(lab, (0.0, 0.0), "harmonic")))
            continue
        loc = lookup_angle(ap, *key)
        p = prov(loc, f, "angle", _canon(key))
        kth, th0 = (loc if (loc and not p.analog) else f).values
        types.append(tt.get_or_add(TypeRow(lab, (kth, th0), "harmonic", provenance=p)))
    a["type"] = np.array(types, np.int32)
    s.types["angle"] = tt


def _fourier(terms: list[Term]) -> tuple:
    """AMBER (IDIVF PK PHASE PN)* → LAMMPS ``dihedral_style fourier`` m K1 n1 d1 ... (K = PK/IDIVF)."""
    out = []
    for t in terms:
        idivf, pk, phase, pn = t.values
        out += [pk / idivf, int(round(abs(pn))), phase]
    return (len(terms), *out)


def _assign_dihedrals(s, gt, fm, ap, prov, res, base=None):
    d = s.topology["dihedrals"]
    tt = base.copy() if base is not None else TypeTable()
    keep, types = [], []
    for row, (i, j, k, l) in enumerate(d["atoms"]):
        key = (gt[i], gt[j], gt[k], gt[l])
        f = fm.dihedrals.get(key) or fm.dihedrals.get(key[::-1])
        lab = "-".join(_canon(key))
        if f is None:
            res.issues.append(Issue("error", f"no dihedral parameter for {lab}", f"atoms {i + 1}-{j + 1}-{k + 1}-{l + 1}"))
            continue
        loc = lookup_dihedral(ap, *key)
        analog_t = next((t for t in f if is_analog(t)), None)
        p = (prov(None, analog_t, "dihedral", _canon(key), penalty=max_penalty(f)) if analog_t
             else prov(_first(loc), f[0], "dihedral", _canon(key)))
        params = _fourier(loc if (loc and not p.analog) else f)
        if all(abs(params[1 + 3 * n]) < 1e-12 for n in range(params[0])) and lab not in tt._index:
            continue  # all-zero barrier: no dihedral needed (AMBER also omits it from the energy), unless the
            #          type set given already holds this label (a term fitted to a QM scan, ff/torsion_fit.py)
        keep.append(row)
        types.append(tt.get_or_add(TypeRow(lab, params, "fourier", provenance=p)))
    d["atoms"] = d["atoms"][keep]
    d["type"] = np.array(types, np.int32)
    s.types["dihedral"] = tt


def _first(x):
    return x[0] if x else None


# Centre types whose impropers are left out, not estimated, when GAFF lists none (user 2026-12-17, natural
# rubber): tleap with plain GAFF2 omits an improper it has no term for, and a c2=c2 bond stays planar through
# GAFF2's X-c2-c2-X torsion (26.6 kcal/mol). parmchk2's analogs there are X-X-cc-X (10.5 kcal/mol, a conjugated
# ring carbon's term) or c2-c3-c2-hc for a vinyl ha. Labelled in the typing report and the force-field record.
DROP_IMPROPER_CENTRES = frozenset({"c2"})


def _assign_impropers(s, gt, fm, ap, prov, res, base=None):
    """For each atom with exactly 3 neighbours: outer atoms sorted by GAFF type (AMBER convention),
    central atom 3rd; keep the improper only when a parameter exists (as tleap does)."""
    nb = s.neighbors()
    tt = base.copy() if base is not None else TypeTable()
    rows, types = [], []
    for c in range(s.n_atoms):
        if len(nb[c]) != 3:
            continue
        outer = sorted(nb[c], key=lambda a: (gt[a], a))
        chosen = None
        for perm in [outer] + [list(p) for p in itertools.permutations(outer) if list(p) != outer]:
            key = (gt[perm[0]], gt[perm[1]], gt[c], gt[perm[2]])
            f = fm.impropers.get(key)
            if f is not None:
                chosen = (perm, key, f)
                break
        if chosen is None:
            continue
        perm, key, f = chosen
        loc = lookup_improper(ap, *key)
        if loc is None and gt[c] in DROP_IMPROPER_CENTRES and is_analog(f) and (penalty_of(f) or 0.0) > 0.0:
            lab = f"improper {'-'.join(key)}"
            if lab not in res.dropped_terms:
                res.dropped_terms.append(lab)
                res.issues.append(Issue(
                    "info", f"{lab}: left out (GAFF2 lists none for a {gt[c]} centre; as tleap without a frcmod, "
                            f"planarity from the X-{gt[c]}-{gt[c]}-X torsion); parmchk2's estimate not used: "
                            f"{f.comment.strip()}", f"{fm.path.name}:{f.line}"))
            continue
        p = prov(loc, f, "improper", key)
        pk, phase, pn = (loc if (loc and not p.analog) else f).values
        sign = -1 if abs(phase - 180.0) < 1e-6 else 1
        rows.append((perm[0], perm[1], c, perm[2]))
        types.append(tt.get_or_add(TypeRow("-".join(key), (pk, sign, int(round(pn))), "cvff", provenance=p)))
    s.set_impropers(rows)
    s.topology["impropers"]["type"] = np.array(types, np.int32)
    s.types["improper"] = tt
