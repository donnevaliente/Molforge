"""Structure files into the Builder (Phase 3a.1): read, perceive what is missing, report.

Formats and who reads them:

======================  ===========================================  ==========================
format                  reader                                       bonds / bond orders
======================  ===========================================  ==========================
MOL, SDF (V2000/V3000)  RDKit                                        from the file
MOL2                    RDKit (Open Babel if RDKit refuses a record) from the file
PDB                     RDKit                                        CONECT (repeated = order);
                                                                     none: perceived
XYZ (one or many)       MolForge                                     perceived
CIF                     ASE (symmetry-expanded unit cell)            perceived across the cell
Chemical JSON (.cjson)  MolForge (MolForge and Avogadro 2 files)     from the file
ORCA, Gaussian output   MolForge (last geometry; charge and          perceived, with the
                        multiplicity from the output)                charge from the output
LAMMPS data             MolForge (elements from the masses)          bonds from the file,
                                                                     orders perceived
CML                     MolForge (CML 2 attributes or array form)    from the file
anything else           Open Babel, in its own process (ADR-0016)    from the file
======================  ===========================================  ==========================

**Bond perception** (formats without bonds or without bond orders) is RDKit's
``rdDetermineBonds``: connectivity from distances, then bond orders and formal charges from the
connectivity and the molecule's total charge (RDKit's C++ implementation of xyz2mol,
https://github.com/jensengroup/xyz2mol, as its module documentation states). The total charge
cannot be read from coordinates, so it is asked for
(``needs_charge``); QM outputs state it. A structure without hydrogens cannot be perceived this way:
**Add hydrogens** (``add_hydrogens=True``) sends the file through Open Babel, which perceives bond
orders from the heavy-atom geometry and places the hydrogens.

**Stereochemistry** is taken from the 3D coordinates (R/S, E/Z, ring cis/trans) and kept: the
molecule's SMILES carries it, and the coordinates are not re-embedded.

Every import returns a report: formula, charge, bond orders, stereocentres and problems, per
molecule.
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .. import tools
from ..build.rdkit_bridge import MAX_ORDER_STEPS, system_from_rdkit
from ..model.elements import SYMBOL, Z_OF, element_from_mass
from ..model.system import Cell, System

FORMATS = {".pdb": "pdb", ".ent": "pdb", ".xyz": "xyz", ".cml": "cml", ".mol": "mol", ".sdf": "sdf", ".sd": "sdf",
           ".mol2": "mol2", ".cif": "cif", ".cjson": "cjson", ".out": "qm", ".log": "qm", ".data": "lammps",
           ".lmp": "lammps", ".lammps": "lammps"}
DESCRIPTION = {"pdb": "PDB", "xyz": "XYZ", "cml": "CML", "mol": "MDL MOL", "sdf": "SDF", "mol2": "Tripos MOL2",
               "cif": "CIF", "cjson": "Chemical JSON", "orca": "ORCA output", "gaussian": "Gaussian output",
               "lammps": "LAMMPS data"}
FILE_FILTER = ("Structure files (*.pdb *.ent *.xyz *.cml *.mol *.sdf *.sd *.mol2 *.cif *.cjson *.out *.log *.data "
               "*.lmp *.lammps data.*);;All files (*)")
_ORDER = {1.0: Chem.BondType.SINGLE, 2.0: Chem.BondType.DOUBLE, 3.0: Chem.BondType.TRIPLE,
          1.5: Chem.BondType.AROMATIC}


class StructureImportError(ValueError):
    pass


def file_filter() -> str:
    """The Import window's file filter: MolForge's formats, then any reader plugins' (plugin API v1)."""
    from ..plugins import load
    from . import formats
    load()
    extra = formats.read_filter_patterns()
    if not extra:
        return FILE_FILTER
    head, rest = FILE_FILTER.split(");;", 1)
    return f"{head} {' '.join(extra)});;{rest}"


@dataclass
class _Raw:
    """One record as read: elements and coordinates, and whatever the file says about bonds and charge."""
    z: np.ndarray
    pos: np.ndarray
    bonds: list | None = None          # [(i, j, order)]; None = the file has no connectivity
    orders_known: bool = False
    formal: np.ndarray | None = None
    charge: int | None = None          # total charge stated by the file (QM outputs)
    multiplicity: int | None = None
    title: str = ""
    cell: Cell | None = None
    mol: Chem.Mol | None = None        # RDKit read it completely (bonds, orders, charges)
    partial: np.ndarray | None = None  # partial charges in the file (LAMMPS data)


@dataclass
class ImportResult:
    path: Path
    format: str
    reader: str
    molecules: list[System]            # one System per molecule (record or bonded fragment), file order
    combined: System                   # everything in the file as one System (the cell, if any)
    needs_charge: bool = False         # bond orders were perceived with an assumed charge: ask the user
    assumed_charge: int | None = None
    missing_h: bool = False            # looks like a structure without hydrogens
    added_h: int = 0
    notes: list[str] = field(default_factory=list)
    problems: list[str] = field(default_factory=list)
    rows: list[dict] = field(default_factory=list)   # per molecule: name, formula, charge, smiles, bonds, stereo

    def species(self) -> list[tuple[str, int]]:
        """(SMILES, count) of the distinct molecules, most frequent first."""
        out: dict[str, int] = {}
        for r in self.rows:
            out[r["smiles"]] = out.get(r["smiles"], 0) + 1
        return sorted(out.items(), key=lambda kv: -kv[1])

    def report(self) -> dict:
        return {"file": str(self.path), "format": DESCRIPTION.get(self.format, self.format), "reader": self.reader,
                "molecules": len(self.molecules), "species": self.species(), "atoms": self.combined.n_atoms,
                "needs_charge": self.needs_charge, "assumed_charge": self.assumed_charge,
                "missing_hydrogens": self.missing_h, "hydrogens_added": self.added_h,
                "cell": None if self.combined.cell is None else self.combined.cell.matrix.tolist(),
                "notes": self.notes, "problems": self.problems, "per_molecule": self.rows[:200]}

    def report_text(self) -> str:
        lines = [f"{self.path.name}: {DESCRIPTION.get(self.format, self.format)}, read by {self.reader}",
                 f"{len(self.molecules)} molecule(s), {self.combined.n_atoms} atoms"
                 + (", periodic cell" if self.combined.cell is not None else "")]
        sp = self.species()
        shown = self.rows if len(sp) == len(self.rows) else []
        for r in shown[:12]:
            lines.append(f"- {r['name']}: {r['formula']}, charge {r['charge']:+d}, {r['bonds_text']}"
                         + (f", stereo {r['stereo']}" if r["stereo"] else "") + f"\n  SMILES {r['smiles']}")
        if not shown:
            for smi, n in sp[:12]:
                r = next(x for x in self.rows if x["smiles"] == smi)
                lines.append(f"- {n} × {r['formula']} (charge {r['charge']:+d}): {smi}")
        if self.added_h:
            lines.append(f"{self.added_h} hydrogens added (Open Babel)")
        lines += [f"Note: {n}" for n in self.notes] + [f"Problem: {p}" for p in self.problems]
        return "\n".join(lines)


# --------------------------------------------------------------------------- entry point
def detect_format(path: Path, text: str | None = None) -> str:
    name = path.name.lower()
    fmt = FORMATS.get(path.suffix.lower())
    if fmt is None:
        from ..plugins import load
        from . import formats
        load()
        if formats.reader_for(path) is not None:
            return "plugin"
    if fmt is None and (name.startswith("data.") or name.endswith(".data")):
        fmt = "lammps"
    if fmt == "qm" or fmt is None:
        head = (text if text is not None else path.read_text(encoding="utf-8", errors="replace"))[:200000]
        if "O   R   C   A" in head or "* O   R   C   A *" in head or "Program Version" in head and "ORCA" in head:
            return "orca"
        if "Entering Gaussian System" in head or "Gaussian, Inc." in head:
            return "gaussian"
        if fmt == "qm":
            raise StructureImportError(f"{path.name}: not an ORCA or Gaussian output file")
    return fmt or "openbabel"


def read_structure(path: str | Path, charge: int | None = None, add_hydrogens: bool = False,
                   fmt: str | None = None, name: str | None = None) -> ImportResult:
    """Read a structure file. ``charge``: the total charge, used where bond orders are perceived (None: the
    file's own, else 0 is assumed and ``needs_charge`` is set). ``add_hydrogens``: let Open Babel perceive
    bond orders from the heavy atoms and add hydrogens."""
    p = Path(path)
    if not p.exists():
        raise StructureImportError(f"{p} does not exist")
    try:
        return _read_structure(p, charge, add_hydrogens, fmt, name)
    except StructureImportError:
        raise
    except (OSError, UnicodeError, ValueError, ArithmeticError, IndexError, KeyError, TypeError, AttributeError,
            np.linalg.LinAlgError, RuntimeError) as e:
        # a damaged or mislabelled file: say so, with what failed, instead of a bare Python error (ADR-0056 C)
        kind = DESCRIPTION.get(FORMATS.get(p.suffix.lower(), ""), p.suffix.lstrip(".").upper() or "structure")
        raise StructureImportError(f"{p.name}: not a readable {kind} file; it may be damaged, cut short or of "
                                   f"another format ({type(e).__name__}: {str(e)[:200]})") from e


def _read_structure(p: Path, charge, add_hydrogens, fmt, name) -> ImportResult:
    fmt = fmt or (detect_format(p) if FORMATS.get(p.suffix.lower()) is None else None)
    text = p.read_text(encoding="utf-8", errors="replace") if fmt not in ("openbabel", "plugin") else None
    fmt = fmt or detect_format(p, text)
    stem = name or p.stem
    notes: list[str] = []
    added = 0
    if add_hydrogens:
        raws, added = _ob_records(p, fmt, addh=True)
        reader = "Open Babel (separate process): bond orders from the heavy-atom geometry, hydrogens added"
    elif fmt in ("mol", "sdf"):
        raws, reader = _read_sdf(p, notes), "RDKit"
    elif fmt == "mol2":
        raws, reader = _read_mol2(p, text, notes)
    elif fmt == "pdb":
        raws, reader = [_read_pdb(text)], "RDKit"
    elif fmt == "xyz":
        raws, reader = _read_xyz(text), "MolForge"
    elif fmt == "cif":
        raws, reader = [_read_cif(p, notes)], "ASE"
    elif fmt == "cjson":
        raws, reader = [_read_cjson(text)], "MolForge"
    elif fmt == "cml":
        raws, reader = _read_cml(text), "MolForge"
    elif fmt == "orca":
        raws, reader = [_read_orca(text)], "MolForge (ORCA output, last geometry)"
    elif fmt == "gaussian":
        raws, reader = [_read_gaussian(text)], "MolForge (Gaussian output, last geometry)"
    elif fmt == "lammps":
        raws, reader = [_read_lammps(p)], "MolForge (LAMMPS data, elements from masses)"
    elif fmt == "plugin":
        raws, reader = _read_plugin(p)
    else:
        ob_fmt = fmt if fmt != "openbabel" else p.suffix.lstrip(".").lower()
        raws, _ = _ob_records(p, ob_fmt, addh=False)
        reader = "Open Babel (separate process)"
    if not raws:
        raise StructureImportError(f"{p.name}: no structure found")
    return _finish(p, fmt, reader, raws, charge, stem, notes, added)


# --------------------------------------------------------------------------- readers
def _read_plugin(p: Path) -> tuple[list[_Raw], str]:
    """A reader plugin's records, as MolForge's own readers give theirs."""
    from . import formats
    cls = formats.reader_for(p)
    try:
        records = cls().read(p)
    except Exception as e:
        raise StructureImportError(f"{p.name}: the {cls.name or cls.__name__} reader plugin failed: "
                                   f"{type(e).__name__}: {e}") from e
    pt = Chem.GetPeriodicTable()
    raws = []
    for r in records:
        z = np.array([int(e) if not isinstance(e, str) else pt.GetAtomicNumber(e.strip().capitalize()) for e in r.elements])
        pos = np.asarray(r.positions, float).reshape(-1, 3)
        if len(z) != len(pos):
            raise StructureImportError(f"{p.name}: the reader plugin gave {len(z)} elements and {len(pos)} positions")
        bonds, known = None, False
        if r.bonds is not None:
            known = all(b[2] is not None for b in r.bonds) if r.bonds else False
            bonds = [(int(i), int(j), float(o) if o is not None else 1.0) for i, j, o in r.bonds]
        raws.append(_Raw(z, pos, bonds, known, None, r.charge, r.multiplicity, r.title, r.cell, None,
                         None if r.partial_charges is None else np.asarray(r.partial_charges, float)))
    return raws, f"{cls.name or cls.__name__} (reader plugin: {cls.description or cls.__module__})"


def _read_sdf(p: Path, notes: list[str] | None = None) -> list[_Raw]:
    out = []
    sup = Chem.SDMolSupplier(str(p), removeHs=False, sanitize=True)
    for k, m in enumerate(sup):
        if m is None:
            raise StructureImportError(f"{p.name}: RDKit could not read record {k + 1} (a valence or format problem)")
        title = m.GetProp("_Name") if m.HasProp("_Name") else ""
        if m.GetNumConformers() and not m.GetConformer().Is3D():
            # a drawing (2D molfile from a sketcher): built in 3D as the window's sketcher does
            from ..build.rdkit_bridge import embed_drawing
            n0 = m.GetNumAtoms()
            try:
                m = embed_drawing(m)
            except (ValueError, RuntimeError) as e:
                raise StructureImportError(f"{p.name}: record {k + 1} is a 2D drawing and could not be built "
                                           f"in 3D ({e})") from e
            if notes is not None:
                notes.append(f"{title or (p.stem if k == 0 else f'record {k + 1}')}: a 2D drawing: {m.GetNumAtoms() - n0} hydrogens added "
                             "from the valences, embedded in 3D (ETKDGv3, MMFF94 where it has parameters), the "
                             "drawn stereochemistry kept")
        out.append(_raw_from_mol(m, title))
    return out


def _raw_from_mol(m: Chem.Mol, title: str = "") -> _Raw:
    if m.GetNumConformers() == 0:
        raise StructureImportError("the record has no coordinates")
    z = np.array([a.GetAtomicNum() for a in m.GetAtoms()])
    pos = np.array(m.GetConformer().GetPositions(), float)
    return _Raw(z, pos, title=title, mol=m, orders_known=True)


def _read_mol2(p: Path, text: str, notes: list[str]) -> tuple[list[_Raw], str]:
    blocks = ["@<TRIPOS>MOLECULE" + b for b in text.split("@<TRIPOS>MOLECULE")[1:]]
    out, used_ob = [], False
    for k, b in enumerate(blocks):
        m = Chem.MolFromMol2Block(b, removeHs=False, sanitize=True)
        if m is None:
            used_ob = True
            break
        out.append(_raw_from_mol(m, b.splitlines()[1].strip() if len(b.splitlines()) > 1 else ""))
    if used_ob or not out:
        notes.append("RDKit could not read the MOL2 atom types; Open Babel read the file")
        return _ob_records(p, "mol2", addh=False)[0], "Open Babel (separate process)"
    return out, "RDKit"


def _read_pdb(text: str) -> _Raw:
    has_conect = bool(re.search(r"^CONECT", text, re.M))
    m = Chem.MolFromPDBBlock(text, removeHs=False, sanitize=False, proximityBonding=not has_conect)
    if m is None or m.GetNumAtoms() == 0:
        raise StructureImportError("RDKit could not read the PDB file")
    raw = _raw_from_mol(m, "")
    raw.mol = None
    raw.formal = np.array([a.GetFormalCharge() for a in m.GetAtoms()])
    if has_conect:
        raw.bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()) for b in m.GetBonds()]
        # CONECT repeats a pair for a double bond; RDKit turns that into the order. Only all-single CONECT
        # (no repeats anywhere) is ambiguous: then the orders are perceived.
        raw.orders_known = any(o > 1 for _, _, o in raw.bonds) or _saturated(m)
    else:
        raw.bonds = None                       # proximity bonds of RDKit are dropped: MolForge perceives them
        raw.orders_known = False
    title = re.search(r"^(?:COMPND|HEADER)\s+(.+)$", text, re.M)
    raw.title = title.group(1).strip() if title else ""
    return raw


def _saturated(m: Chem.Mol) -> bool:
    """True if every atom's valence is satisfied with single bonds (so all-single CONECT is the truth)."""
    try:
        mm = Chem.Mol(m)
        for a in mm.GetAtoms():
            a.SetNoImplicit(True)
        Chem.SanitizeMol(mm)
        return all(a.GetNumRadicalElectrons() == 0 for a in mm.GetAtoms())
    except Exception:
        return False


def _read_xyz(text: str) -> list[_Raw]:
    lines = text.splitlines()
    out, i = [], 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        try:
            n = int(lines[i].split()[0])
        except ValueError as e:
            raise StructureImportError(f"XYZ: line {i + 1} should hold the atom count") from e
        title = lines[i + 1] if i + 1 < len(lines) else ""
        z, pos = [], []
        for ln in lines[i + 2:i + 2 + n]:
            t = ln.split()
            if len(t) < 4:
                raise StructureImportError(f"XYZ: too few atom lines after line {i + 1}")
            sym = t[0]
            zz = int(sym) if sym.isdigit() else Z_OF.get(sym.capitalize(), Z_OF.get(sym, 0))
            if not zz:
                raise StructureImportError(f"XYZ: unknown element {sym!r}")
            z.append(zz)
            pos.append([float(t[1]), float(t[2]), float(t[3])])
        if len(z) != n:
            raise StructureImportError("XYZ: the file ends inside a record")
        q = re.search(r"\bcharge\s*=\s*(-?\d+)", title, re.I)
        mult = re.search(r"\bmult(?:iplicity)?\s*=\s*(\d+)", title, re.I)
        out.append(_Raw(np.array(z), np.array(pos, float), title=title.strip(),
                        charge=int(q.group(1)) if q else None, multiplicity=int(mult.group(1)) if mult else None))
        i += 2 + n
    return out


def _read_cjson(text: str) -> _Raw:
    from .cjson import from_dict
    try:
        d = json.loads(text)
    except json.JSONDecodeError as e:
        raise StructureImportError(f"the .cjson file is not valid JSON (cut off or edited by hand?): {e}") from None
    try:
        s = from_dict(d)
    except (KeyError, TypeError, ValueError, IndexError) as e:
        raise StructureImportError(f"the .cjson file is not a MolForge/Chemical JSON structure: "
                                   f"{type(e).__name__}: {e}") from None
    raw = _Raw(s.atoms["element"].astype(int), s.positions.copy(), title=s.name if s.name != "system" else "",
               cell=s.cell)
    b = s.topology["bonds"]
    if len(b["atoms"]):
        orders = [float(o) for o in b["order"]]
        raw.bonds = [(int(i), int(j), o) for (i, j), o in zip(b["atoms"], orders)]
        raw.orders_known = "order" in d.get("bonds", {}) or "molforge" in d
    if "formal_charge" in s.atoms:
        raw.formal = np.asarray(s.atoms["formal_charge"], int)
    return raw


_CML_ORDER = {"1": 1.0, "S": 1.0, "2": 2.0, "D": 2.0, "3": 3.0, "T": 3.0, "A": 1.5, "1.5": 1.5}


def _local(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def _read_cml(text: str) -> list[_Raw]:
    """CML molecules: ``atomArray`` of ``atom`` elements (attributes ``id``, ``elementType``, ``x3 y3 z3``
    or ``x2 y2``, ``formalCharge``), or the array form (``atomID``, ``elementType``, ``x3``... as
    space-separated lists); ``bondArray`` of ``bond`` (``atomRefs2``, ``order`` 1/2/3/S/D/T/A) or arrays."""
    import xml.etree.ElementTree as ET
    try:
        root = ET.fromstring(text)
    except ET.ParseError as e:
        raise StructureImportError(f"CML: not well-formed XML ({e})") from e
    mols = [el for el in root.iter() if _local(el.tag) == "molecule"]
    # nested molecules (a molecule of molecules): keep the innermost ones that hold atoms
    mols = [m for m in mols if any(_local(c.tag) == "atomArray" for c in m)] or mols
    out = []
    for m in mols:
        arr = next((c for c in m if _local(c.tag) == "atomArray"), None)
        if arr is None:
            continue
        atoms = [a for a in arr if _local(a.tag) == "atom"]
        if atoms:
            ids = [a.get("id", f"a{k + 1}") for k, a in enumerate(atoms)]
            els = [a.get("elementType", "") for a in atoms]
            if all(a.get("x3") is not None for a in atoms):
                xyz = [[float(a.get("x3")), float(a.get("y3")), float(a.get("z3"))] for a in atoms]
            elif all(a.get("x2") is not None for a in atoms):
                xyz = [[float(a.get("x2")), float(a.get("y2")), 0.0] for a in atoms]
            else:
                raise StructureImportError("CML: atoms without coordinates")
            fc = [int(a.get("formalCharge", "0")) for a in atoms]
        else:                                                   # array form
            ids = arr.get("atomID", "").split()
            els = arr.get("elementType", "").split()
            cols = [arr.get(k, "").split() for k in ("x3", "y3", "z3")]
            if not all(len(c) == len(ids) for c in cols):
                cols = [arr.get(k, "").split() for k in ("x2", "y2")] + [["0"] * len(ids)]
            xyz = [[float(cols[0][k]), float(cols[1][k]), float(cols[2][k])] for k in range(len(ids))]
            fc = [int(x) for x in arr.get("formalCharge", " ".join(["0"] * len(ids))).split()]
        z = []
        for e in els:
            zz = Z_OF.get(e.capitalize(), Z_OF.get(e, 0))
            if not zz:
                raise StructureImportError(f"CML: unknown element {e!r}")
            z.append(zz)
        where = {i: k for k, i in enumerate(ids)}
        bonds = []
        barr = next((c for c in m if _local(c.tag) == "bondArray"), None)
        if barr is not None:
            bl = [b for b in barr if _local(b.tag) == "bond"]
            if bl:
                for b in bl:
                    a1, a2 = b.get("atomRefs2", "").split()
                    bonds.append((where[a1], where[a2], _CML_ORDER.get(b.get("order", "1").upper(), 1.0)))
            else:
                r1, r2 = barr.get("atomRef1", "").split(), barr.get("atomRef2", "").split()
                orders = barr.get("order", " ".join(["1"] * len(r1))).split()
                bonds = [(where[x], where[y], _CML_ORDER.get(o.upper(), 1.0)) for x, y, o in zip(r1, r2, orders)]
        raw = _Raw(np.array(z), np.array(xyz, float), bonds=bonds or None, orders_known=bool(bonds),
                   formal=np.array(fc), title=m.get("title", m.get("id", "")))
        if any(o == 1.5 for *_, o in bonds):                  # aromatic flags: let RDKit kekulise from the graph
            raw.orders_known = True
        out.append(raw)
    if not out:
        raise StructureImportError("CML: no molecule with an atomArray")
    return out


def cml_text(s: System) -> str:
    """CML 2 (atom attributes x3/y3/z3, bond atomRefs2 and order), the form Avogadro 2 and Open Babel write."""
    from xml.sax.saxutils import quoteattr
    fc = s.atoms.get("formal_charge", np.zeros(s.n_atoms, int))
    lines = ['<?xml version="1.0"?>', f'<molecule xmlns="http://www.xml-cml.org/schema" id={quoteattr(s.name)}>',
             " <atomArray>"]
    for k, (zz, p) in enumerate(zip(s.atoms["element"], s.positions)):
        q = f' formalCharge="{int(fc[k])}"' if int(fc[k]) else ""
        lines.append(f'  <atom id="a{k + 1}" elementType="{SYMBOL[int(zz)]}" x3="{p[0]:.6f}" y3="{p[1]:.6f}" '
                     f'z3="{p[2]:.6f}"{q}/>')
    lines += [" </atomArray>", " <bondArray>"]
    b = s.topology["bonds"]
    for (i, j), o in zip(b["atoms"], b["order"]):
        code = {1.0: "1", 2.0: "2", 3.0: "3", 1.5: "A"}.get(float(o), "1")
        lines.append(f'  <bond atomRefs2="a{int(i) + 1} a{int(j) + 1}" order="{code}"/>')
    lines += [" </bondArray>", "</molecule>", ""]
    return "\n".join(lines)


_ORCA_GEOM = re.compile(r"CARTESIAN COORDINATES \(ANGSTROEM\)\s*\n-+\s*\n(.*?)\n\s*\n", re.S)


def _read_orca(text: str) -> _Raw:
    blocks = _ORCA_GEOM.findall(text)
    if not blocks:
        raise StructureImportError("ORCA output: no 'CARTESIAN COORDINATES (ANGSTROEM)' block")
    z, pos = [], []
    for ln in blocks[-1].splitlines():
        t = ln.split()
        if len(t) != 4:
            continue
        z.append(Z_OF.get(t[0].capitalize(), Z_OF.get(t[0], 0)))
        pos.append([float(x) for x in t[1:]])
    q = re.findall(r"Total Charge\s+Charge\s+\.+\s+(-?\d+)", text)
    m = re.findall(r"Multiplicity\s+Mult\s+\.+\s+(\d+)", text)
    raw = _Raw(np.array(z), np.array(pos, float), charge=int(q[-1]) if q else None,
               multiplicity=int(m[-1]) if m else None, title="ORCA")
    if 0 in raw.z:
        raise StructureImportError("ORCA output: an element in the geometry block is not known")
    return raw


def _read_gaussian(text: str) -> _Raw:
    lines = text.splitlines()
    starts = [i for i, ln in enumerate(lines) if "Standard orientation:" in ln]
    starts = starts or [i for i, ln in enumerate(lines) if "Input orientation:" in ln or "Z-Matrix orientation:" in ln]
    if not starts:
        raise StructureImportError("Gaussian output: no 'Standard orientation' or 'Input orientation' block")
    i = starts[-1] + 5                      # title, dashes, two header lines, dashes
    z, pos = [], []
    while i < len(lines) and not lines[i].strip().startswith("---"):
        t = lines[i].split()
        z.append(int(t[1]))
        pos.append([float(t[-3]), float(t[-2]), float(t[-1])])
        i += 1
    cm = re.findall(r"Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)", text)
    return _Raw(np.array(z), np.array(pos, float), charge=int(cm[-1][0]) if cm else None,
                multiplicity=int(cm[-1][1]) if cm else None, title="Gaussian")


def _read_lammps(p: Path) -> _Raw:
    from .lammps_data import read_data
    s = read_data(p)
    z = np.array([element_from_mass(s.types["atom"][int(t)].mass or 0.0) for t in s.atoms["type"]])
    if (z == 0).any():
        bad = sorted({int(t) + 1 for t, zz in zip(s.atoms["type"], z) if not zz})
        raise StructureImportError(f"LAMMPS data: the masses of atom types {bad} match no element")
    b = s.topology["bonds"]["atoms"]
    pos = s.positions.copy()
    if s.cell is not None and len(b):
        # whole molecules: image flags if the file has them, then the minimum image along every bond
        if "image" in s.atoms:
            pos = pos + np.asarray(s.atoms["image"], float) @ s.cell.matrix
        pos = _unwrap_bonds(pos, b, s.cell)
    raw = _Raw(z, pos, bonds=[(int(i), int(j), 1.0) for i, j in b], cell=s.cell,
               title=p.name, partial=np.asarray(s.atoms.get("charge"), float) if "charge" in s.atoms else None)
    if not len(b):
        raw.bonds = None
    return raw


def _unwrap_bonds(pos: np.ndarray, bonds, cell: Cell) -> np.ndarray:
    """Move atoms so that no bond is longer than half the cell (BFS over each molecule's bonds)."""
    n = len(pos)
    nb: list[list[int]] = [[] for _ in range(n)]
    for i, j in bonds:
        nb[int(i)].append(int(j))
        nb[int(j)].append(int(i))
    out = pos.copy()
    seen = np.zeros(n, bool)
    for start in range(n):
        if seen[start]:
            continue
        seen[start] = True
        stack = [start]
        while stack:
            a = stack.pop()
            for c in nb[a]:
                if not seen[c]:
                    out[c] = out[a] + cell.minimum_image(out[c] - out[a])
                    seen[c] = True
                    stack.append(c)
    return out


def _p1_cif(p: Path):
    """The atoms of a CIF with no symmetry but the identity (an MD box), as listed; None for any other, and for one
    that lists an atom twice or part-occupied sites, which ASE sorts out. ASE compares every pair of sites in Python:
    minutes for a few thousand atoms."""
    from ase.io.cif import parse_cif
    from scipy.spatial import cKDTree
    blocks = [b for b in parse_cif(str(p)) if b.has_structure()]
    if not blocks or blocks[-1].get_cell().rank != 3:
        return None
    occ = blocks[-1].get("_atom_site_occupancy")
    if occ is not None and any(x != 1 for x in occ):
        return None
    if len(blocks[-1].get_spacegroup(True).get_symop()) != 1:
        return None
    a = blocks[-1].get_unsymmetrized_structure()
    if len(cKDTree(a.get_scaled_positions(wrap=True) % 1.0, boxsize=1.0).query_pairs(2e-3)):
        return None
    a.pbc = True
    return a


def _read_cif(p: Path, notes: list[str]) -> _Raw:
    try:
        from ase.io import read as ase_read
        atoms = _p1_cif(p)
        if atoms is None:
            atoms = ase_read(str(p), format="cif")
    except Exception as e:
        raise StructureImportError(f"ASE could not read the CIF file: {e}") from e
    z = atoms.get_atomic_numbers()
    cell = Cell(np.asarray(atoms.cell.array, float))
    pos, bonds = _unwrap_periodic(z, atoms.get_positions(), atoms.cell.array)
    notes.append(f"CIF: {len(z)} atoms in the unit cell after the symmetry operations; molecules cut by the cell "
                 "boundary were made whole")
    return _Raw(z, pos, bonds=bonds, cell=cell, title=p.stem)


def _unwrap_periodic(z, pos, cellm) -> tuple[np.ndarray, list]:
    """Bonds by covalent radii under periodic boundaries, and positions moved so each molecule is whole."""
    from scipy.spatial import cKDTree
    pt = Chem.GetPeriodicTable()
    inv = np.linalg.inv(cellm)
    frac = (pos @ inv) % 1.0
    rc = np.array([pt.GetRcovalent(int(x)) for x in z])
    cut = 2 * rc.max() * 1.3
    # replicate the 27 neighbouring images to find bonds across the boundary
    shifts = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
    cart = frac @ cellm
    imgs = np.concatenate([cart + s @ cellm for s in shifts])
    tree = cKDTree(imgs)
    n = len(z)
    nb: list[list[tuple[int, np.ndarray]]] = [[] for _ in range(n)]
    bonds = set()
    for i in range(n):
        for h in tree.query_ball_point(cart[i], cut):
            j, s = h % n, shifts[h // n]
            if j == i and not s.any():
                continue
            d = np.linalg.norm(imgs[h] - cart[i])
            if d <= 1.3 * (rc[i] + rc[j]) and d > 0.4:
                nb[i].append((j, s))
                if i < j or (i == j):
                    bonds.add((min(i, j), max(i, j)))
    # BFS: give every atom the image that keeps it next to the atom it was reached from
    shift_of = np.zeros((n, 3), int)
    seen = np.zeros(n, bool)
    for start in range(n):
        if seen[start]:
            continue
        seen[start] = True
        stack = [start]
        while stack:
            a = stack.pop()
            for b, s in nb[a]:
                if not seen[b]:
                    shift_of[b] = shift_of[a] + s
                    seen[b] = True
                    stack.append(b)
    out = (frac + shift_of) @ cellm
    return out, [(i, j, 1.0) for i, j in sorted(bonds) if i != j]


def _ob_records(p: Path, fmt: str, addh: bool) -> tuple[list[_Raw], int]:
    """Read through the Open Babel worker (another process), as SDF records."""
    ob_fmt = {"mol": "mdl", "sdf": "sdf", "orca": "orca", "gaussian": "g09", "lammps": "lmpdat",
              "cjson": "cjson"}.get(fmt, fmt)
    req = {"op": "convert", "text": p.read_text(encoding="utf-8", errors="replace"), "in": ob_fmt, "out": "sdf",
           "addh": addh}
    proc = tools.run_helper(tools.ob_worker_cmd(), input=json.dumps(req),
                          capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=600)
    last = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    if not last:
        raise StructureImportError(f"the Open Babel worker gave no answer: {proc.stderr[-400:]}")
    msg = json.loads(last[-1])
    if "error" in msg:
        raise StructureImportError(msg["error"])
    out, added = [], 0
    for rec in msg["molecules"]:
        m = Chem.MolFromMolBlock(rec["text"], removeHs=False, sanitize=True)
        if m is None:
            raise StructureImportError("RDKit could not read Open Babel's result (valence problem)")
        added += int(rec.get("added_h", 0))
        out.append(_raw_from_mol(m, rec.get("title", "")))
    return out, added


# --------------------------------------------------------------------------- perception and assembly
def _rdkit_from_raw(raw: _Raw) -> Chem.Mol:
    if raw.mol is not None:
        return Chem.Mol(raw.mol)
    rw = Chem.RWMol()
    for k, zz in enumerate(raw.z):
        a = Chem.Atom(int(zz))
        if raw.formal is not None:
            a.SetFormalCharge(int(raw.formal[k]))
        a.SetNoImplicit(True)
        rw.AddAtom(a)
    for i, j, o in raw.bonds or []:
        if rw.GetBondBetweenAtoms(int(i), int(j)) is None:
            rw.AddBond(int(i), int(j), _ORDER.get(float(o), Chem.BondType.SINGLE))
            if float(o) == 1.5:
                rw.GetAtomWithIdx(int(i)).SetIsAromatic(True)
                rw.GetAtomWithIdx(int(j)).SetIsAromatic(True)
                rw.GetBondBetweenAtoms(int(i), int(j)).SetIsAromatic(True)
    m = rw.GetMol()
    conf = Chem.Conformer(m.GetNumAtoms())
    for k, x in enumerate(raw.pos):
        conf.SetAtomPosition(k, x.tolist())
    conf.Set3D(True)
    m.AddConformer(conf, assignId=True)
    return m


OVERLAP_A = 0.5      # Å: no two atoms of a real structure are this close (the shortest bond, H-H, is 0.74 Å)


def _refuse_overlaps(raw: _Raw, label: str) -> None:
    """Atoms on top of each other (a file with every atom at the origin, or one atom written twice) make bond
    perception and typing produce nonsense (antechamber types them DU); refuse them here, by name."""
    pos = np.asarray(raw.pos, float).reshape(-1, 3)
    if len(pos) < 2:
        return
    from scipy.spatial import cKDTree
    pairs = cKDTree(pos).query_pairs(OVERLAP_A, output_type="ndarray")
    if len(pairs):
        i, j = (int(x) for x in pairs[0])
        d = float(np.linalg.norm(pos[i] - pos[j]))
        raise StructureImportError(
            f"{label}: {len(pairs)} pair(s) of atoms closer than {OVERLAP_A} Å, for example atoms {i + 1} "
            f"({SYMBOL.get(int(raw.z[i]), '?')}) and {j + 1} ({SYMBOL.get(int(raw.z[j]), '?')}) {d:.2f} Å apart: "
            "the coordinates are not a structure (atoms at the same place, or an atom written twice)")


def _perceive_orders(m: Chem.Mol, charge: int, problems: list[str], label: str) -> Chem.Mol:
    """Bond orders and formal charges of one connected molecule from its connectivity and total charge."""
    work = Chem.Mol(m)
    for b in work.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
    for a in work.GetAtoms():
        a.SetFormalCharge(0)
    try:
        rdDetermineBonds.DetermineBondOrders(work, charge=int(charge), allowChargedFragments=True,
                                             embedChiral=False, maxIterations=MAX_ORDER_STEPS)
    except Exception as e:
        problems.append(f"{label}: bond orders could not be found for a total charge of {charge:+d} ({e}); single "
                        "bonds kept")
        m.SetBoolProp("_molforge_perception_failed", True)
        return m
    _neutral_hypervalent(work)
    rad = sum(a.GetNumRadicalElectrons() for a in work.GetAtoms())
    if rad:
        problems.append(f"{label}: {rad} unpaired electron(s) after bond perception with charge {charge:+d}: is the "
                        "charge right, or are hydrogens missing?")
    return work


def _neutral_hypervalent(m: Chem.Mol) -> None:
    """xyz2mol writes sulfoxides, sulfones and phosphoryl groups charge-separated (S+-O-, P+-O-); write
    them as S=O and P=O, the way they are usually drawn (and the way RDKit parses ``CS(C)=O``). Nitro
    groups stay charge-separated: nitrogen has no such valence."""
    changed = True
    while changed:
        changed = False
        for b in m.GetBonds():
            if b.GetBondType() != Chem.BondType.SINGLE:
                continue
            a, c = b.GetBeginAtom(), b.GetEndAtom()
            if a.GetAtomicNum() == 8:
                a, c = c, a
            if (a.GetAtomicNum() in (15, 16) and a.GetFormalCharge() > 0 and c.GetAtomicNum() == 8
                    and c.GetFormalCharge() == -1 and c.GetDegree() == 1):
                b.SetBondType(Chem.BondType.DOUBLE)
                a.SetFormalCharge(a.GetFormalCharge() - 1)
                c.SetFormalCharge(0)
                changed = True
    m.UpdatePropertyCache(strict=False)


def _fragments(m: Chem.Mol) -> list[list[int]]:
    return [list(f) for f in Chem.GetMolFrags(m, asMols=False, sanitizeFrags=False)]


def _submol(m: Chem.Mol, atoms: list[int]) -> Chem.Mol:
    idx = {a: k for k, a in enumerate(atoms)}
    rw = Chem.RWMol()
    for a in atoms:
        at = m.GetAtomWithIdx(a)
        na = Chem.Atom(at.GetAtomicNum())
        na.SetFormalCharge(at.GetFormalCharge())
        na.SetNoImplicit(True)
        rw.AddAtom(na)
    # only these atoms' own bonds, in the file's order: going through all of the box's bonds for every molecule made
    # a box of 9000 atoms take many minutes to import (2026-12-26)
    for k in sorted({b.GetIdx() for a in atoms for b in m.GetAtomWithIdx(a).GetBonds()}):
        b = m.GetBondWithIdx(k)
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in idx and j in idx:
            rw.AddBond(idx[i], idx[j], b.GetBondType())
    sub = rw.GetMol()
    conf = Chem.Conformer(len(atoms))
    src = m.GetConformer()
    for k, a in enumerate(atoms):
        conf.SetAtomPosition(k, src.GetAtomPosition(a))
    conf.Set3D(True)
    sub.AddConformer(conf, assignId=True)
    return sub


def _bond_text(m: Chem.Mol) -> tuple[str, dict]:
    c = {"single": 0, "double": 0, "triple": 0, "aromatic": 0}
    for b in m.GetBonds():
        t = b.GetBondType()
        key = {Chem.BondType.DOUBLE: "double", Chem.BondType.TRIPLE: "triple",
               Chem.BondType.AROMATIC: "aromatic"}.get(t, "single")
        c[key] += 1
    return ", ".join(f"{v} {k}" for k, v in c.items() if v) + " bonds", c


def _stereo_text(m: Chem.Mol) -> str:
    centres = Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False)
    out = [f"{SYMBOL[m.GetAtomWithIdx(i).GetAtomicNum()]}{i + 1} {lab}" for i, lab in centres]
    for b in m.GetBonds():
        st = b.GetStereo()
        if st in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
            out.append(f"bond {b.GetBeginAtomIdx() + 1}-{b.GetEndAtomIdx() + 1} "
                       f"{'E' if st == Chem.BondStereo.STEREOE else 'Z'}")
    return "; ".join(out)


def _finish(p: Path, fmt: str, reader: str, raws: list[_Raw], charge: int | None, stem: str, notes: list[str],
            added: int) -> ImportResult:
    problems: list[str] = []
    needs_charge, assumed = False, None
    mols: list[tuple[Chem.Mol, _Raw]] = []
    for k, raw in enumerate(raws):
        label = raw.title or (f"record {k + 1}" if len(raws) > 1 else stem)
        if not np.all(np.isfinite(np.asarray(raw.pos, float))):
            raise StructureImportError(f"{p.name}: {label} has coordinates that are not numbers (nan or infinite)")
        _refuse_overlaps(raw, label)
        m = _rdkit_from_raw(raw)
        if raw.mol is None and raw.bonds is None:
            rdDetermineBonds.DetermineConnectivity(m, useHueckel=False)
            notes.append(f"{label}: bonds found from interatomic distances (covalent radii)")
        if not (raw.mol is not None or raw.orders_known):
            total = raw.charge if raw.charge is not None else charge
            if total is None and raw.partial is None:
                total, needs_charge, assumed = 0, True, 0
            frags = _fragments(m)
            if raw.partial is not None and charge is None:   # LAMMPS data: each molecule's from its partial charges
                fq = [int(round(float(raw.partial[f].sum()))) for f in frags]
                notes.append(f"{label}: each molecule's charge is the rounded sum of its partial charges")
            else:
                fq = _split_charge(m, frags, int(total))
            rw = Chem.RWMol(m)
            for f, q in zip(frags, fq):
                sub = _perceive_orders(_submol(m, f), q, problems, label if len(frags) == 1 else f"{label} molecule")
                for b in sub.GetBonds():
                    rw.GetBondBetweenAtoms(f[b.GetBeginAtomIdx()], f[b.GetEndAtomIdx()]).SetBondType(b.GetBondType())
                for a in sub.GetAtoms():
                    rw.GetAtomWithIdx(f[a.GetIdx()]).SetFormalCharge(a.GetFormalCharge())
                    rw.GetAtomWithIdx(f[a.GetIdx()]).SetNumRadicalElectrons(a.GetNumRadicalElectrons())
            m = rw.GetMol()
            if raw.charge is not None:
                notes.append(f"{label}: total charge {raw.charge:+d} and multiplicity {raw.multiplicity} from the file")
        try:
            Chem.SanitizeMol(m)
        except Exception as e:
            raise StructureImportError(f"{label}: the structure is not chemically valid ({e})") from e
        if raw.mol is not None and m.GetNumConformers() and m.GetConformer().Is3D():
            # 3D coordinates are the truth: a molfile's "either" double bonds or stale wedges must not hide them
            for b in m.GetBonds():
                if b.GetBondType() == Chem.BondType.DOUBLE:
                    b.SetStereo(Chem.BondStereo.STEREONONE)
                b.SetBondDir(Chem.BondDir.NONE)
        if raw.multiplicity and raw.multiplicity != 1:
            problems.append(f"{label}: multiplicity {raw.multiplicity}; bond orders were perceived for a closed shell")
        Chem.AssignStereochemistryFrom3D(m)
        mols.append((m, raw))
    n_h = sum(a.GetAtomicNum() == 1 for m, _ in mols for a in m.GetAtoms())
    n_c = sum(a.GetAtomicNum() == 6 for m, _ in mols for a in m.GetAtoms())
    radicals = sum(a.GetNumRadicalElectrons() for m, _ in mols for a in m.GetAtoms())
    charge_trouble = any("could not be found" in p or "unpaired" in p for p in problems)
    missing_h = n_c > 0 and (n_h == 0 or (radicals >= 2 and not charge_trouble)) and not added
    if missing_h:
        problems.append("the structure seems to have no (or too few) hydrogens: use Add hydrogens")

    # molecules: records, or the bonded fragments of a single record
    molecules: list[System] = []
    rows: list[dict] = []
    if len(mols) == 1:
        m, raw = mols[0]
        frags = _fragments(m)
        parts = [(_submol_full(m, f), f) for f in frags] if len(frags) > 1 else [(m, list(range(m.GetNumAtoms())))]
        combined = system_from_rdkit(m, stem)
        combined.cell = raw.cell
    else:
        parts = [(m, None) for m, _ in mols]
        combined = None
    for k, (m, _) in enumerate(parts):
        nm = (mols[k][1].title if len(mols) > 1 and mols[k][1].title else
              (stem if len(parts) == 1 else f"{stem}_{k + 1}"))
        nm = re.sub(r"[^\w.-]+", "_", nm).strip("_") or f"{stem}_{k + 1}"
        s = system_from_rdkit(m, nm)
        smi = Chem.MolToSmiles(Chem.RemoveHs(m))
        s.meta["smiles"] = smi
        bt, bc = _bond_text(m)
        q = int(sum(a.GetFormalCharge() for a in m.GetAtoms()))
        rows.append({"name": nm, "formula": CalcMolFormula(m), "charge": q, "smiles": smi, "atoms": m.GetNumAtoms(),
                     "bonds_text": bt, "bonds": bc, "stereo": _stereo_text(m)})
        molecules.append(s)
    if combined is None:
        combined = System(stem)
        for s in molecules:
            combined.replicate_molecule(s, [s.positions])
        combined.meta["smiles"] = ".".join(r["smiles"] for r in rows)
    imp = {"file": p.name, "format": fmt, "reader": reader}
    for s in [*molecules, combined]:
        s.meta["import"] = imp
    if needs_charge:
        notes.append("bond orders were perceived assuming a total charge of 0: confirm the charge")
    return ImportResult(p, fmt, reader, molecules, combined, needs_charge, assumed, missing_h, added, notes, problems,
                        rows)


def _submol_full(m: Chem.Mol, atoms: list[int]) -> Chem.Mol:
    sub = _submol(m, atoms)
    for k, a in enumerate(atoms):
        sub.GetAtomWithIdx(k).SetNumRadicalElectrons(m.GetAtomWithIdx(a).GetNumRadicalElectrons())
    Chem.SanitizeMol(sub)
    Chem.AssignStereochemistryFrom3D(sub)
    return sub


def _split_charge(m: Chem.Mol, frags: list[list[int]], total: int) -> list[int]:
    """Charge of each fragment when only the total is known: 0 for every fragment that perceives cleanly
    with 0, the remainder on the others (tried in order)."""
    if len(frags) == 1:
        return [total]
    out = []
    for f in frags:
        sub = _submol(m, f)
        ok = []
        _perceive_orders(sub, 0, ok, "")
        out.append(0 if not ok else None)
    rest = total - sum(q for q in out if q is not None)
    bad = [k for k, q in enumerate(out) if q is None]
    for k in bad:
        for q in (-1, 1, -2, 2):
            probe: list[str] = []
            _perceive_orders(_submol(m, frags[k]), q, probe, "")
            if not probe:
                out[k] = q
                break
        else:
            out[k] = 0
    if bad and sum(out) != total:
        out[bad[-1]] += total - sum(out)
    elif not bad and rest:
        out[-1] += rest
    return out


# --------------------------------------------------------------------------- writers (export, round trips)
WRITE_FORMATS = ("pdb", "xyz", "mol", "sdf", "mol2", "cml", "cif", "cjson")


def write_structure(s: System, path: str | Path, fmt: str | None = None) -> Path:
    """Write ``s`` as PDB, XYZ, MOL, SDF (RDKit), MOL2 (Open Babel, separate process), CML (MolForge),
    CIF (ASE) or Chemical JSON. LAMMPS data files are written by ``io.lammps_data.write_data`` (they need types)."""
    from ..build.rdkit_bridge import rdkit_from_system
    p = Path(path)
    fmt = fmt or FORMATS.get(p.suffix.lower())
    if fmt is None:
        from ..plugins import load
        from . import formats
        load()
        w = formats.writer_for(p)
        if w is not None:
            p.parent.mkdir(parents=True, exist_ok=True)
            w().write(s, p)
            return p
    if fmt not in WRITE_FORMATS:
        raise StructureImportError(f"cannot write {p.suffix or fmt!r}; formats: {', '.join(WRITE_FORMATS)}")
    if fmt == "cjson":
        from .cjson import write_cjson
        return write_cjson(s, p)
    if fmt == "cml":
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(cml_text(s), encoding="utf-8", newline="\n")
        return p
    m = rdkit_from_system(s)
    m.SetProp("_Name", s.name)
    Chem.AssignStereochemistryFrom3D(m)                # write the stereochemistry the coordinates have
    if fmt == "pdb":
        text = Chem.MolToPDBBlock(m)
    elif fmt == "xyz":
        text = Chem.MolToXYZBlock(m)
    elif fmt in ("mol", "sdf"):
        text = Chem.MolToMolBlock(m) + ("$$$$\n" if fmt == "sdf" else "")
    elif fmt == "cif":
        from ase import Atoms
        from ase.io import write as ase_write
        cell = s.cell.matrix if s.cell is not None else np.diag(np.ptp(s.positions, axis=0) + 12.0)
        origin = s.cell.origin if s.cell is not None else s.positions.min(axis=0) - 6.0
        a = Atoms(numbers=s.atoms["element"].astype(int), positions=s.positions - origin, cell=cell, pbc=True)
        p.parent.mkdir(parents=True, exist_ok=True)
        ase_write(str(p), a, format="cif")
        return p
    else:
        req = {"op": "convert", "text": Chem.MolToMolBlock(m), "in": "mdl", "out": fmt}
        proc = tools.run_helper(tools.ob_worker_cmd(), input=json.dumps(req),
                              capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=300)
        msg = json.loads([ln for ln in proc.stdout.splitlines() if ln.strip()][-1])
        if "error" in msg:
            raise StructureImportError(msg["error"])
        text = msg["molecules"][0]["text"]
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8", newline="\n")
    return p
