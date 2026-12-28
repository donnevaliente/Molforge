"""OPLS-AA from LigParGen (ADR-0022 decision 3, as built 2026-12-22): the user's own local LigParGen 3.0 desktop install
(Jorgensen group, Yale), run as a separate program on this computer; nothing is sent anywhere.

**Never bundled.** LigParGen carries BOSS, whose licence (Cemcomco, version 2026-11, clause 4) forbids passing any part of
it to third parties. MolForge finds the user's install, like ORCA (``tools.ligpargen``), and removes the BOSS files
LigParGen copies beside its output (``oplsaa.sb`` and the solvent boxes), so they never reach a project or a bundle.

**What it does.** BOSS assigns the OPLS-AA atom classes, takes bonds and angles from ``oplsaa.sb`` and torsions from
``oplsaa.par``, and computes 1.14*CM1A(-LBCC) charges with AM1. MolForge reads LigParGen's LAMMPS data file (all terms
already in LAMMPS's own forms: ``harmonic``, ``opls``, ``cvff`` impropers) and BOSS's z-matrix (the atom classes), and
looks every bond, angle and torsion up in the same BOSS files. A term BOSS has no entry for, it estimates: those are
labelled ``estimated by BOSS`` and refused unless the user opts in, like GAFF2's analog terms (ADR-0006).
"""
from __future__ import annotations

import json
import re
import tempfile
from pathlib import Path

import numpy as np

from .base import Combination, Conventions, ForceFieldError, ForceFieldPlugin, Source
from .opls import OPLS_CONVENTIONS, OPLS_SOURCE

LPG_CITATION = ("Dodda, Cabeza de Vaca, Tirado-Rives, Jorgensen, Nucleic Acids Res. 2017, 45, W331-W336 (LigParGen); "
                "Dodda, Vilseck, Tirado-Rives, Jorgensen, J. Phys. Chem. B 2017, 121, 3864-3870 (1.14*CM1A-LBCC); "
                "Jorgensen, Tirado-Rives, J. Comput. Chem. 2005, 26, 1689-1700 (BOSS); Jorgensen, Maxwell, "
                "Tirado-Rives, J. Am. Chem. Soc. 1996, 118, 11225-11236 (OPLS-AA)")
LPG_CONVENTIONS = Conventions(
    units="real", atom_style="full", bond_style="harmonic", angle_style="harmonic", dihedral_style="opls",
    improper_style="cvff", pair_style=OPLS_CONVENTIONS.pair_style, mix="geometric",
    special_bonds="lj/coul 0.0 0.0 0.5", lj_14=0.5, coul_14=0.5, kspace_style=OPLS_CONVENTIONS.kspace_style,
    tail="bulk", source=("OPLS-AA conventions as LigParGen's LAMMPS input states them (geometric mixing, 1-4 scaled "
                         "by 0.5, opls torsions, cvff impropers); non-bonded cutoff and dispersion correction chosen "
                         "per box"))
CHARGES = {"cm1a-lbcc": "1.14*CM1A-LBCC (LigParGen; neutral molecules; recommended by its authors)",
           "cm1a": "1.14*CM1A for neutral molecules, unscaled CM1A for ions (LigParGen)"}
CGEN = {"cm1a-lbcc": "CM1A-LBCC", "cm1a": "CM1A"}
BOSS_COPIES = ("oplsaa.sb", "oplsaa.par", "org1box", "org2box", "watbox")   # licence clause 4: never kept
ESTIMATE_FIX = "Allow the terms BOSS estimated (analog-tier opt-in; labelled in every file)"
MATCH_A = 0.05                       # Å: LigParGen's coordinates are ours rounded to 0.001 Å (0 optimisation rounds)


def _sections(text: str) -> dict[str, list[list[str]]]:
    """A LAMMPS data file's sections as rows of fields (header counts under '')."""
    out: dict[str, list[list[str]]] = {"": []}
    cur = ""
    names = {"Masses", "Pair Coeffs", "Bond Coeffs", "Angle Coeffs", "Dihedral Coeffs", "Improper Coeffs", "Atoms",
             "Bonds", "Angles", "Dihedrals", "Impropers"}
    for line in text.splitlines()[1:]:
        s = line.split("#")[0].strip()
        if not s:
            continue
        if s in names:
            cur = s
            out[cur] = []
            continue
        out.setdefault(cur, []).append(s.split())
    return out


def _z_classes(z: Path) -> dict[int, tuple[str, float]]:
    """BOSS's z-matrix tail: per atom (0-based, dummies dropped), its OPLS-AA class and charge."""
    rows: dict[int, tuple[str, float]] = {}
    tail = z.read_text(encoding="utf-8", errors="replace").split("Final Non-Bonded Parameters", 1)
    if len(tail) < 2:
        raise ForceFieldError(f"{z.name} has no atom classes (not a LigParGen 3 z-matrix)")
    for line in tail[1].splitlines()[1:]:
        f = line.split()
        if len(f) >= 4 and f[0].isdigit():
            rows[int(f[0]) - 800] = (f[2], float(f[3]))
    return rows


def _itp_z_index(itp: Path) -> list[int]:
    """Per atom of LigParGen's data file (its order), the atom's place in BOSS's z-matrix: the GROMACS topology names
    each atom's type opls_8NN, NN being that place (the data file itself carries no names)."""
    out, on = [], False
    for line in itp.read_text(encoding="utf-8", errors="replace").splitlines():
        s = line.split(";")[0].strip()
        if s.startswith("["):
            on = s.replace(" ", "") == "[atoms]"
            continue
        if on and s:
            f = s.split()
            m = re.match(r"opls_(\d+)$", f[1])
            if not m:
                raise ForceFieldError(f"{itp.name}: atom {f[0]} has type {f[1]}, not opls_8NN")
            out.append(int(m.group(1)) - 800)
    return out


def _digest(params) -> str:
    import hashlib
    return hashlib.sha1(repr(tuple(round(float(x), 6) for x in params)).encode()).hexdigest()[:5]


def _key(names) -> str:
    return "-".join(n.ljust(2) for n in names)


class BossFiles:
    """The OPLS-AA bond, angle and torsion tables of the user's BOSS (``oplsaa.sb``, ``oplsaa.par``), read in place."""

    def __init__(self, boss_dir: Path):
        sb = (boss_dir / "oplsaa.sb").read_text(encoding="utf-8", errors="replace").splitlines()
        par = (boss_dir / "oplsaa.par").read_text(encoding="utf-8", errors="replace").splitlines()
        self.stretch: dict[str, tuple[int, float, float, str]] = {}
        self.bend: dict[str, tuple[int, float, float, str]] = {}
        for n, line in enumerate(sb, 1):
            # "C -OS 214.  1.327  note" (two-character class names joined by '-'), "O -C -OS 83.  123.4  note"
            if line.startswith("*") or len(line) < 6 or line[2] != "-":
                continue
            angle = len(line) > 8 and line[5] == "-"
            key, rest = (line[:8], line[8:]) if angle else (line[:5], line[5:])
            f = rest.split(None, 2)
            try:
                row = (n, float(f[0]), float(f[1]), f[2].strip() if len(f) > 2 else "")
            except (ValueError, IndexError):
                continue
            book = self.bend if angle else self.stretch
            book.setdefault(key, row)                     # BOSS reads the first entry
        self.torsion: list[tuple[int, tuple[float, ...], str, str]] = []
        # a class's usual LJ (eps, sigma): the most common among its atom types (the table starts with OPLS-UA types)
        from collections import Counter
        seen: dict[str, Counter] = {}
        for line in par:
            m = re.match(r"^\s*\d+\s+\d+\s+(\S+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)", line)
            if m:
                seen.setdefault(m.group(1), Counter())[(float(m.group(4)), float(m.group(3)))] += 1
        self.class_lj = {k: c.most_common(1)[0][0] for k, c in seen.items()}
        for n, line in enumerate(par, 1):
            m = re.match(r"^\s*(\d+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+(\S.{10})\s*(.*)$", line)
            if m:                                         # atom-type lines fail here: their 3rd field is a name
                self.torsion.append((n, tuple(float(m.group(k)) for k in range(2, 6)), m.group(6).strip(),
                                     m.group(7).strip()))

    def lookup(self, names: tuple[str, ...]):
        book = self.stretch if len(names) == 2 else self.bend
        for cand in (names, names[::-1]):
            hit = book.get(_key(cand))
            if hit:
                return hit
        return None

    def torsion_line(self, names: tuple[str, ...], k: tuple[float, ...]):
        """The oplsaa.par line with these values whose class quadruple matches (exact, reversed, or with BOSS's
        ?? / X / Y wildcards and O? one-letter wildcards); None when no line does."""
        def fits(pat: str, cls: str) -> bool:
            p = pat.strip()
            return p in ("??", "X", "Y") or p == cls or (p.endswith("?") and cls.startswith(p[:-1]))
        for n, v, quad, note in self.torsion:
            if any(abs(a - b) > 1e-3 for a, b in zip(v, k)):
                continue
            parts = [x for x in re.split(r"-", quad) if x != ""]
            if len(parts) != 4:
                continue
            for cand in (names, names[::-1]):
                if all(fits(p, c) for p, c in zip(parts, cand)):
                    return n, quad, note
        return None


def read_output(system, out_dir: Path, boss_dir: Path | None, res, allow_analogs: bool, charge_label: str,
                version: str) -> None:
    """Put LigParGen's typing of ``system`` (its ``*.lammps.lmp`` and ``*.z`` in ``out_dir``) on ``system``."""
    from ...model.system import Provenance, TypeRow, TypeTable
    from ..gaff import Issue
    lmp = sorted(out_dir.glob("*.lammps.lmp"))
    zf = sorted(p for p in out_dir.glob("*.z"))
    itp = sorted(out_dir.glob("*.gmx.itp"))
    if not lmp:
        raise ForceFieldError(f"{out_dir} has no LigParGen LAMMPS data file (*.lammps.lmp): download LigParGen's "
                              "LAMMPS output into it")
    sec = _sections(lmp[0].read_text(encoding="utf-8", errors="replace"))
    # the atom classes need BOSS's z-matrix and the GROMACS topology; without them the terms cannot be checked
    zpos, cls = (_itp_z_index(itp[0]), _z_classes(zf[0])) if zf and itp else (None, None)
    atoms = sorted(sec["Atoms"], key=lambda r: int(r[0]))
    if len(atoms) != system.n_atoms:
        raise ForceFieldError(f"LigParGen wrote {len(atoms)} atoms for {system.name}, which has {system.n_atoms}")
    # LigParGen atom j -> our atom i, by position (it keeps the input order; checked, never assumed)
    pos = np.array([[float(x) for x in r[4:7]] for r in atoms])
    ours = np.asarray(system.positions, float)
    to_ours = []
    for j, p in enumerate(pos):
        d = np.linalg.norm(ours - p, axis=1)
        i = int(np.argmin(d))
        if d[i] > MATCH_A:
            raise ForceFieldError(f"LigParGen moved atom {j + 1} of {system.name} by {d[i]:.2f} Å: MolForge runs it "
                                  "with 0 optimisation rounds, so the atoms should match")
        to_ours.append(i)
    if sorted(to_ours) != list(range(system.n_atoms)):
        raise ForceFieldError(f"LigParGen's atoms of {system.name} do not match MolForge's one to one")
    to_ours = np.array(to_ours)
    mass = {int(r[0]): float(r[1]) for r in sec["Masses"]}
    lj = {int(r[0]): (float(r[1]), float(r[2])) for r in sec["Pair Coeffs"]}
    boss = BossFiles(boss_dir) if boss_dir and cls is not None else None
    unchecked = boss is None             # every term then needs the opt-in: nothing here can say where it came from
    why_unchecked = ("not checked against BOSS's tables: LigParGen is not installed on this computer"
                     if not boss_dir else "not checked against BOSS's tables: the folder has no BOSS z-matrix (*.z) "
                                          "and GROMACS topology (*.gmx.itp) to give the atom classes")
    src = f"LigParGen {version} (BOSS 5.1)"

    def prov(line=None, note=None, estimated=False):
        return Provenance(src if not line or not boss else f"{src}: {line[0]}", line[1] if line else None, None,
                          LPG_CITATION, estimated, note, tier="analog" if estimated else "direct")
    # ---- atoms: class, LJ, charge (types shared by class while the LJ agrees, numbered apart when not)
    klass = [""] * system.n_atoms
    charge = np.zeros(system.n_atoms)
    at, labels = TypeTable(), [""] * system.n_atoms
    for j, r in enumerate(atoms):
        i, t = int(to_ours[j]), int(r[2])
        from ...model.elements import SYMBOL
        c = (cls.get(zpos[j]) if j < len(zpos) else None) if cls is not None else \
            (SYMBOL[int(system.atoms["element"][int(to_ours[j])])], 0.0)
        if c is None:
            raise ForceFieldError(f"LigParGen's z-matrix has no class for atom {j + 1} of {system.name}")
        klass[i], charge[i] = c[0], float(r[3])
        eps, sig = lj[t]
        # one label means one set of parameters in any molecule (boxes merge types by label): the class name when the
        # LJ is the class's own in oplsaa.par, else the class with a code of its values
        dflt = boss.class_lj.get(c[0]) if boss else None
        lab = c[0] if dflt and abs(dflt[0] - eps) < 1e-6 and abs(dflt[1] - sig) < 1e-6 else f"{c[0]}~{_digest((eps, sig))}"
        at.get_or_add(TypeRow(lab, (eps, sig), "lj", mass[t], prov(None, f"OPLS-AA class {c[0]}")))
        labels[i] = lab
    system.types["atom"] = at
    system.set_column("type", np.array([at.index(t) for t in labels], np.int32))
    system.set_column("gaff_type", np.array(labels, dtype=object))   # the per-atom type column's historical name
    system.atoms["charge"] = charge

    def name(atoms_):
        n = [klass[a] for a in atoms_]
        return "-".join(n if n <= n[::-1] else n[::-1])
    # ---- bonded terms: LigParGen's values on our topology, each looked up in BOSS's own tables
    system.perceive_topology()
    for kind, coeff_sec, rows_sec, style, width in (("bonds", "Bond Coeffs", "Bonds", "harmonic", 2),
                                                    ("angles", "Angle Coeffs", "Angles", "harmonic", 3),
                                                    ("dihedrals", "Dihedral Coeffs", "Dihedrals", "opls", 4)):
        coeff = {int(r[0]): tuple(float(x) for x in r[1:]) for r in sec.get(coeff_sec, [])}
        theirs: dict[tuple, tuple] = {}
        for r in sec.get(rows_sec, []):
            a = tuple(int(to_ours[int(x) - 1]) for x in r[2:2 + width])
            theirs[a] = coeff[int(r[1])]
            theirs[a[::-1]] = coeff[int(r[1])]
        topo = system.topology[kind]
        tt, types = TypeTable(), []
        for row in topo["atoms"]:
            a = tuple(int(x) for x in row)
            lab = name(a)
            k = theirs.get(a)
            if k is None:
                if kind == "dihedrals":                   # BOSS writes no line for an all-zero torsion
                    k = (0.0, 0.0, 0.0, 0.0)
                else:
                    res.issues.append(Issue("error", f"LigParGen wrote no {kind[:-1]} for {lab}",
                                            f"atoms {'-'.join(str(x + 1) for x in a)}"))
                    types.append(tt.get_or_add(TypeRow(lab, (0.0,) * (2 if kind != 'dihedrals' else 4), style)))
                    continue
            names = tuple(klass[x] for x in a)
            hit = note = None
            estimated = False
            if unchecked:
                estimated, note = True, why_unchecked
            elif boss and kind != "dihedrals":
                hit = boss.lookup(names)
                if hit is None or abs(hit[1] - k[0]) > 1e-3 or abs(hit[2] - k[1]) > 1e-3:
                    estimated = True
                    note = (f"estimated by BOSS: no oplsaa.sb entry for {'-'.join(names)}" if hit is None else
                            f"BOSS's values differ from oplsaa.sb line {hit[0]} ({hit[1]}, {hit[2]})")
                else:
                    note = hit[3] or None
                    hit = ("oplsaa.sb", hit[0])
            elif unchecked:
                estimated, note = True, why_unchecked
            elif boss:
                t = boss.torsion_line(names, k) if any(abs(x) > 1e-9 for x in k) else ("zero", None, None)
                if t is None:
                    estimated = True
                    note = f"estimated by BOSS: no oplsaa.par torsion line for {'-'.join(names)} with these values"
                elif t[0] != "zero":
                    hit, note = ("oplsaa.par", t[0]), f"{t[1]} {t[2]}".strip()
            if estimated:
                res.analog_terms.append(f"{lab} ({note})")
            # the label names the BOSS line the values come from, so it means one set of values in any molecule and
            # never meets foyer's OPLS-AA labels (class names alone) in a mixed box
            lab_k = (f"{lab}:unc{_digest(k)}" if unchecked else f"{lab}:est{_digest(k)}" if estimated else
                     f"{lab}:{'sb' if hit[0] == 'oplsaa.sb' else 'p'}{hit[1]}" if hit else f"{lab}:{_digest(k)}")
            types.append(tt.get_or_add(TypeRow(lab_k, k, style, provenance=prov(hit, note, estimated))))
        topo["type"] = np.array(types, np.int32)
        system.types[kind[:-1]] = tt
    # ---- impropers, as LigParGen wrote them (cvff: K d n)
    coeff = {int(r[0]): tuple(float(x) if "." in x else int(x) for x in r[1:]) for r in sec.get("Improper Coeffs", [])}
    rows, kinds = [], []
    for r in sec.get("Impropers", []):
        rows.append([int(to_ours[int(x) - 1]) for x in r[2:6]])
        kinds.append(coeff[int(r[1])])
    system.set_impropers(rows)
    tt, types = TypeTable(), []
    for a, k in zip(rows, kinds):
        lab = "-".join(klass[x] for x in a) + f":{_digest(k)}"
        types.append(tt.get_or_add(TypeRow(lab, k, "cvff",
                                           provenance=prov(None, "improper as LigParGen writes it (cvff)"))))
    system.topology["impropers"]["type"] = np.array(types, np.int32)
    system.types["improper"] = tt
    if unchecked and not allow_analogs:
        res.issues.append(Issue("error", f"the {len(res.analog_terms)} bonded terms of {system.name} are "
                                         f"{why_unchecked}", "allow them with the analog opt-in (labelled 'unchecked' "
                                                             "in every file), or install LigParGen here",
                                fix=ESTIMATE_FIX))
    elif unchecked:
        res.issues.append(Issue("warning", f"{len(res.analog_terms)} terms {why_unchecked} (opted in, labelled)"))
    elif res.analog_terms and not allow_analogs:
        res.issues.append(Issue("error", f"{len(res.analog_terms)} term(s) of {system.name} were estimated by BOSS "
                                         "(OPLS-AA has no entry for them): " + "; ".join(res.analog_terms[:4])
                                + (" …" if len(res.analog_terms) > 4 else ""),
                                "allow them with the analog opt-in, or use RESP-fitted GAFF2", fix=ESTIMATE_FIX))
    elif res.analog_terms:
        res.issues.append(Issue("warning", f"{len(res.analog_terms)} term(s) estimated by BOSS (opted in, labelled "
                                           "in the files)", "; ".join(res.analog_terms[:6])))
    net = float(charge.sum())
    system.meta["styles"] = LPG_CONVENTIONS.styles()
    system.meta["styles_source"] = OPLS_SOURCE
    system.meta["forcefield"] = {"name": "OPLS-AA (LigParGen)", "file": src, "citation": LPG_CITATION,
                                 "plugin": LigParGen.id, "plugin_version": src,
                                 "header_notes": ["# OPLS-AA typed by the user's local LigParGen (BOSS); terms BOSS "
                                                  "estimated are labelled 'estimated by BOSS'."],
                                 "combining_rule": "geometric", "lj14": 0.5, "coul14": 0.5}
    system.meta["charges"] = {"method": charge_label, "note": f"from LigParGen {version}; net {net:+.4f} e"}



def import_folder(folder, allow_analogs: bool = False, name: str | None = None):
    """LigParGen output made anywhere (its web server, a colleague's install) as a typed molecule: the structure from
    the LAMMPS data file (elements from the masses, bond orders by RDKit from the geometry and the net charge), the
    types and charges as ``read_output`` reads them. With LigParGen installed here every term is checked against its
    BOSS tables; without, every term is labelled unchecked and needs the analog opt-in. Returns the TypingResult."""
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds

    from ... import tools
    from ...build.rdkit_bridge import MAX_ORDER_STEPS, system_from_rdkit
    from ...model.elements import element_from_mass
    from ..gaff import TypingResult
    folder = Path(folder)
    lmp = sorted(folder.glob("*.lammps.lmp"))
    if not lmp:
        raise ForceFieldError(f"{folder} has no LigParGen LAMMPS data file (*.lammps.lmp)")
    text = lmp[0].read_text(encoding="utf-8", errors="replace")
    if "LigParGen" not in text.splitlines()[0]:
        raise ForceFieldError(f"{lmp[0].name} was not written by LigParGen (its first line does not say so)")
    m = re.search(r"LigParGen\s+([\d.]+)", text.splitlines()[0])
    version = m.group(1) if m else "(version not stated)"
    sec = _sections(text)
    mass = {int(r[0]): float(r[1]) for r in sec["Masses"]}
    atoms = sorted(sec["Atoms"], key=lambda r: int(r[0]))
    rw = Chem.RWMol()
    for r in atoms:
        z = element_from_mass(mass[int(r[2])])
        if z == 0:
            raise ForceFieldError(f"atom {r[0]}: no element has the mass {mass[int(r[2])]}")
        a = Chem.Atom(z)
        a.SetNoImplicit(True)
        rw.AddAtom(a)
    for r in sec.get("Bonds", []):
        rw.AddBond(int(r[2]) - 1, int(r[3]) - 1, Chem.BondType.SINGLE)
    conf = Chem.Conformer(len(atoms))
    for k, r in enumerate(atoms):
        conf.SetAtomPosition(k, [float(x) for x in r[4:7]])
    mol = rw.GetMol()
    mol.AddConformer(conf, assignId=True)
    q = int(round(sum(float(r[3]) for r in atoms)))
    try:
        rdDetermineBonds.DetermineBondOrders(mol, charge=q, maxIterations=MAX_ORDER_STEPS)
        Chem.SanitizeMol(mol)
    except Exception as e:
        raise ForceFieldError(f"RDKit could not work out the bond orders of {lmp[0].name} (net charge {q:+d}): "
                              f"{e}") from None
    s = system_from_rdkit(mol, name or lmp[0].name.split(".")[0])
    log = sorted(folder.glob("*.log"))
    cgen = re.search(r"CHARGE ALGORITHM USED:\s*(\S+)", log[0].read_text(encoding="utf-8", errors="replace")) \
        if log else None
    label = {"CM1A-LBCC": CHARGES["cm1a-lbcc"], "CM1A": CHARGES["cm1a"]}.get(cgen.group(1) if cgen else "",
                                                                         "LigParGen's charges (model not stated)")
    res = TypingResult(s, workdir=folder)
    boss = tools.ligpargen_boss_dir()
    read_output(s, folder, boss, res, allow_analogs, label.split(" (")[0] + f" (LigParGen {version} files)", version)
    s.meta["typed_from"] = "ligpargen"
    s.meta["source_file"] = folder.name
    return res

class LigParGen(ForceFieldPlugin):
    id = "oplsaa_lpg"
    name = "OPLS-AA (LigParGen)"
    version = "LigParGen 3.0 (BOSS 5.1), the user's local install"
    family = "opls"
    citation = LPG_CITATION
    licence = ("LigParGen desktop (free; its code licence is not stated) carrying BOSS (Cemcomco licence 2026-11: free, "
               "not redistributable); never bundled with MolForge")
    charges_in_typing = True              # workflow.parametrize passes the charge model to type()
    combines_with = (Combination(
        "oplsaa", "oplsaa_lpg", "the same OPLS-AA (Jorgensen et al. 1996): geometric mixing, 1-4 scaled by 0.5",
        "geometric", main="oplsaa_lpg",
        verify=lambda mols: [f"{m.name}: foyer's OPLS-AA molecule carries impropers" for pid, m in mols
                             if pid == "oplsaa" and len(m.topology.get("impropers", {}).get("atoms", [])) > 0]),)

    def conventions(self) -> Conventions:
        return LPG_CONVENTIONS

    def sources(self) -> list[Source]:
        return [Source("oplsaa.par / oplsaa.sb (BOSS, inside the user's LigParGen)",
                       url="https://jorgensenresearch.com/ligpargen/download", bundled=False, licence=self.licence)]

    def requires(self) -> dict:
        r = super().requires()
        r["tools"] = ["LigParGen 3 (local install; jorgensenresearch.com/ligpargen/download)"]
        r["styles"]["improper"] = ["cvff"]
        return r

    def charge_methods(self) -> dict[str, str]:
        return dict(CHARGES)

    def non_native_charge_methods(self) -> dict[str, str]:
        from ..charges import METHODS
        return {k: v for k, v in METHODS.items() if k != "gasteiger"}

    def type(self, system, allow_analogs: bool = False, workdir=None, allow_equivalents: bool = True,
             charge_method: str = "cm1a-lbcc"):
        from rdkit import Chem

        from ... import tools
        from ...build.rdkit_bridge import rdkit_from_system
        from ..gaff import TypingResult
        exe = tools.ligpargen_cmd()
        cm = charge_method if charge_method in CHARGES else "cm1a-lbcc"
        wd = (Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="molforge_lpg_"))).resolve()
        wd.mkdir(parents=True, exist_ok=True)
        mol = rdkit_from_system(system)
        q = int(Chem.GetFormalCharge(mol))
        if q != 0 and cm == "cm1a-lbcc":
            raise ForceFieldError(f"{system.name} has a net charge of {q:+d}: 1.14*CM1A-LBCC is for neutral molecules "
                                  "only; choose CM1A (unscaled for ions)")
        Chem.MolToMolFile(mol, str(wd / "input.mol"))
        out = wd / "lpg"
        r = tools.run([*exe, "-i", wd / "input.mol", "-n", "MOL", "-r", "MOL", "-c", str(q), "-cgen", CGEN[cm],
                       "-o", "0", "-p", out, "--json"], cwd=wd, timeout=900)
        for f in BOSS_COPIES:                             # BOSS's own files: never kept (licence clause 4)
            (out / f).unlink(missing_ok=True)
        for f in out.glob("*-debug.pdb"):
            f.unlink(missing_ok=True)
        js = None
        for line in (r.stdout or "").splitlines()[::-1]:
            if line.strip().startswith("{"):
                try:
                    js = json.loads(line)
                    break
                except ValueError:
                    pass
        res = TypingResult(system, workdir=wd)
        if not js or not js.get("ok"):
            from ..gaff import Issue
            general = ("LigParGen (BOSS) covers organic molecules up to about 200 atoms; use GAFF2, or UFF or DREIDING "
                       "for elements OPLS-AA lacks")
            found = (js or {}).get("issues") or []
            for it in found:                               # LigParGen's own pre-check: a title and what to do
                res.issues.append(Issue("error", f"LigParGen cannot type {system.name}: {it.get('title', '')}".strip(),
                                        it.get("fix") or general))
            if not found:
                why = (js or {}).get("error") or (js or {}).get("message") or (r.stdout + r.stderr).strip()[-400:]
                res.issues.append(Issue("error", f"LigParGen cannot type {system.name}: {why}", general))
            return res
        ver = tools.ligpargen().version or "3"
        boss = tools.ligpargen_boss_dir()
        read_output(system, out, boss, res, allow_analogs, CHARGES[cm].split(" (")[0] + f" (LigParGen {ver})", ver)
        return res


def energy_check(system, out_dir, workdir, tol_kcal: float = 1e-3) -> dict:
    """The reference check of this plugin: the single-point energy per term of ``system`` (typed by this plugin) from
    MolForge's data and parameter files, against LigParGen's own LAMMPS data file and its stated settings, both on
    LigParGen's coordinates (so only the parameters differ), plain cutoff Coulomb and LJ at 90 Å in a 200 Å box.
    ``ok`` when every term agrees within ``tol_kcal`` (kcal/mol)."""
    from ... import tools
    from ...io.lammps_data import write_data
    from ...model.system import Cell
    from ..lammps_params import write_params
    wd = Path(workdir).resolve()
    wd.mkdir(parents=True, exist_ok=True)
    out_dir = Path(out_dir)
    lmp = sorted(out_dir.glob("*.lammps.lmp"))[0]
    sec = _sections(lmp.read_text(encoding="utf-8", errors="replace"))
    theirs = np.array([[float(x) for x in r[4:7]] for r in sorted(sec["Atoms"], key=lambda r: int(r[0]))])
    s = system.copy()
    ours = np.asarray(s.positions, float)
    for p in theirs:                                  # LigParGen's rounded coordinates on our atoms
        ours[int(np.argmin(np.linalg.norm(np.asarray(system.positions, float) - p, axis=1)))] = p
    shift = 100.0 - theirs.mean(axis=0)
    s.atoms["position"] = ours + shift
    s.cell = Cell.orthorhombic(200.0, 200.0, 200.0)
    write_data(s, wd / "ours.data", "full")
    write_params(s, wd / "ours.params")
    # LigParGen's data file, moved into the same box
    text = lmp.read_text(encoding="utf-8", errors="replace").splitlines()
    lo = [f"{-0.0:.6f} {200.0:.6f} {a}lo {a}hi" for a in "xyz"]
    body, sec_name = [], ""
    for line in text:
        st = line.strip()
        if st.endswith(("xlo xhi", "ylo yhi", "zlo zhi")):
            body.append(lo[{"x": 0, "y": 1, "z": 2}[st.split()[-1][0]]])
            continue
        if st in ("Atoms", "Bonds", "Masses", "Pair Coeffs", "Bond Coeffs", "Angle Coeffs", "Dihedral Coeffs",
                  "Improper Coeffs", "Angles", "Dihedrals", "Impropers"):
            sec_name = st
        elif sec_name == "Atoms" and st:
            f = st.split()
            f[4:7] = [f"{float(f[4 + k]) + shift[k]:.6f}" for k in range(3)]
            line = " ".join(f)
        body.append(line)
    (wd / "theirs.data").write_text("\n".join(body) + "\n", encoding="utf-8")
    c = LPG_CONVENTIONS
    has_imp = len(s.types["improper"]) > 0
    head = [f"units {c.units}", f"atom_style {c.atom_style}", "boundary f f f", f"bond_style {c.bond_style}",
            f"angle_style {c.angle_style}", f"dihedral_style {c.dihedral_style}",
            *([f"improper_style {c.improper_style}"] if has_imp else []),
            "pair_style lj/cut/coul/cut 90.0", f"pair_modify mix {c.mix}", f"special_bonds {c.special_bonds}"]
    tail = ["thermo_style custom step pe ebond eangle edihed eimp evdwl ecoul", "thermo_modify format float %.10f",
            "run 0"]
    (wd / "ours.in").write_text("\n".join(head + ["read_data ours.data", "include ours.params"] + tail) + "\n",
                                encoding="utf-8")
    (wd / "theirs.in").write_text("\n".join(head + ["read_data theirs.data"] + tail) + "\n", encoding="utf-8")
    res = {}
    for who in ("ours", "theirs"):
        r = tools.run([tools.lammps().require(), "-in", f"{who}.in", "-log", f"{who}.log", "-screen", "none"], cwd=wd,
                      timeout=300)
        log = (wd / f"{who}.log").read_text(encoding="utf-8", errors="replace") if (wd / f"{who}.log").exists() else ""
        m = re.search(r"Step\s+PotEng\s+E_bond\s+E_angle\s+E_dihed\s+E_impro\s+E_vdwl\s+E_coul\s*\n\s*0\s+(.+)", log)
        if not m:
            raise ForceFieldError(f"the LAMMPS single point ({who}) did not run (exit {r.returncode}); see "
                                  f"{wd / (who + '.log')}")
        pe, eb, ea, ed, ei, ev, ec = (float(x) for x in m.group(1).split()[:7])
        res[who] = {"bond": eb, "angle": ea, "torsion": ed, "improper": ei, "vdw": ev, "coulomb": ec, "total": pe}
    diff = {k: res["ours"][k] - res["theirs"][k] for k in res["ours"]}
    return {"molforge": res["ours"], "ligpargen": res["theirs"], "difference": diff, "tolerance_kcal_mol": tol_kcal,
            "ok": all(abs(v) <= tol_kcal for v in diff.values())}
