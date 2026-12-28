"""LAMMPS data-file writer and reader (atomic / charge / molecular / full).

Format reference: docs.lammps.org/read_data.html (summarised in docs/teardowns/lammps.md).
* Type-label sections are written **before** the sections that use them (read_data requirement),
  numeric types are kept in Atoms/Bonds/... so files also read in tools that ignore labels.
* Coefficients are NOT written here by default; they go to a separate ``*.params`` include file
  with provenance comments (ADR-0005/0006). ``include_coeffs=True`` embeds them instead.
* Every writer has a reader; tests check the round trip (ADR quality bar).
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from ..model.elements import MASS, element_from_mass
from ..model.system import Cell, System, TypeRow

STYLES = ("atomic", "charge", "molecular", "full")
_TOPO = (("bonds", "Bonds", "bond"), ("angles", "Angles", "angle"),
         ("dihedrals", "Dihedrals", "dihedral"), ("impropers", "Impropers", "improper"))
_LABEL_SECTION = {"atom": "Atom Type Labels", "bond": "Bond Type Labels", "angle": "Angle Type Labels",
                  "dihedral": "Dihedral Type Labels", "improper": "Improper Type Labels"}
_LABEL_OK = re.compile(r"^[A-Za-z_][^\s#*]*$")


def _label(s: str) -> str:
    """LAMMPS type labels may not start with a digit or contain whitespace, '#' or '*'."""
    s = re.sub(r"[\s#*]", "_", s)
    return s if _LABEL_OK.match(s) else "t_" + s


def _file_charges(q: np.ndarray, mol: np.ndarray, decimals: int = 8) -> np.ndarray:
    """Charges as written: rounded to ``decimals``, with each molecule's rounding error put on its atom of
    largest |q|, so the file's molecules sum to what they sum to in memory. Without it, many copies of one
    molecule add the same rounding error (the cluster run of 2026-11-18)."""
    out = np.round(q, decimals)
    if not len(q):
        return out
    order = np.argsort(mol, kind="stable")
    bounds = np.flatnonzero(np.diff(mol[order])) + 1
    for idx in np.split(order, bounds):
        d = round(float(q[idx].sum()) - float(out[idx].sum()), decimals)
        if d:
            k = idx[np.argmax(np.abs(q[idx]))]
            out[k] = round(out[k] + d, decimals)
    return out


def write_data(system: System, path: str | Path, atom_style: str = "full", *, type_labels: bool = True,
               include_coeffs: bool = False, comment: str | None = None) -> Path:
    if atom_style not in STYLES:
        raise ValueError(f"atom_style must be one of {STYLES}")
    s = system
    n = s.n_atoms
    if s.cell is None:
        raise ValueError("system has no cell; LAMMPS data files need a box")
    if n and not np.all(np.isfinite(s.positions)):
        raise ValueError(f"{s.name} has coordinates that are not numbers (NaN or infinite); nothing was written")
    if "charge" in s.atoms and not np.all(np.isfinite(np.asarray(s.atoms["charge"], float))):
        raise ValueError(f"{s.name} has charges that are not numbers (NaN or infinite): assign the charges again; "
                         "nothing was written")
    have_types = "type" in s.atoms and len(s.types["atom"]) > 0
    atom_type = s.atoms["type"] + 1 if have_types else _element_types(s)
    n_atom_types = len(s.types["atom"]) if have_types else int(atom_type.max(initial=0))
    mol = s.atoms.get("mol", s.molecule_ids() if n else np.zeros(0, np.int64))
    charge = _file_charges(np.asarray(s.atoms.get("charge", np.zeros(n)), float), mol)
    image = s.atoms.get("image", np.zeros((n, 3), np.int64))
    topo = atom_style in ("molecular", "full")

    out: list[str] = []
    out.append(comment or f"LAMMPS data file written by MolForge for '{s.name}' (atom_style {atom_style})")
    out.append("")
    out.append(f"{n} atoms")
    if topo:
        for kind, _, tk in _TOPO:
            out.append(f"{len(s.topology[kind]['atoms'])} {kind}")
    out.append(f"{n_atom_types} atom types")
    if topo:
        for kind, _, tk in _TOPO:
            nt = len(s.types[tk]) if len(s.types[tk]) else (1 if len(s.topology[kind]["atoms"]) else 0)
            out.append(f"{nt} {tk} types")
    b = s.cell.lammps_bounds()
    out.append("")
    out.append(f"{b['xlo']:.10g} {b['xhi']:.10g} xlo xhi")
    out.append(f"{b['ylo']:.10g} {b['yhi']:.10g} ylo yhi")
    out.append(f"{b['zlo']:.10g} {b['zhi']:.10g} zlo zhi")
    if not s.cell.is_orthogonal:
        out.append(f"{b['xy']:.10g} {b['xz']:.10g} {b['yz']:.10g} xy xz yz")

    if type_labels and have_types:
        for tk in ("atom", "bond", "angle", "dihedral", "improper"):
            if tk != "atom" and not topo:
                continue
            if len(s.types[tk]):
                out += ["", _LABEL_SECTION[tk], ""]
                out += [f"{i + 1} {_label(r.label)}" for i, r in enumerate(s.types[tk])]

    out += ["", "Masses", ""]
    if have_types:
        for i, r in enumerate(s.types["atom"]):
            out.append(f"{i + 1} {r.mass if r.mass else 0.0:.6g}  # {r.label}")
    else:
        zs = _element_order(s)
        for i, z in enumerate(zs):
            out.append(f"{i + 1} {MASS[int(z)]:.6g}  # {z}")

    if include_coeffs and have_types:
        out += _coeff_sections(s, topo)

    out += ["", f"Atoms  # {atom_style}", ""]
    pos = s.positions
    for i in range(n):
        x, y, z = pos[i]
        ix, iy, iz = image[i]
        if atom_style == "full":
            row = f"{i + 1} {int(mol[i])} {int(atom_type[i])} {charge[i]:.8f} {x:.6f} {y:.6f} {z:.6f}"
        elif atom_style == "molecular":
            row = f"{i + 1} {int(mol[i])} {int(atom_type[i])} {x:.6f} {y:.6f} {z:.6f}"
        elif atom_style == "charge":
            row = f"{i + 1} {int(atom_type[i])} {charge[i]:.8f} {x:.6f} {y:.6f} {z:.6f}"
        else:
            row = f"{i + 1} {int(atom_type[i])} {x:.6f} {y:.6f} {z:.6f}"
        out.append(f"{row} {int(ix)} {int(iy)} {int(iz)}")

    if "velocity" in s.atoms:
        out += ["", "Velocities", ""]
        out += [f"{i + 1} {v[0]:.8g} {v[1]:.8g} {v[2]:.8g}" for i, v in enumerate(s.atoms["velocity"])]

    if topo:
        for kind, section, tk in _TOPO:
            t = s.topology[kind]
            if not len(t["atoms"]):
                continue
            out += ["", section, ""]
            types = t["type"] + 1
            for k, (atoms, ty) in enumerate(zip(t["atoms"], types)):
                out.append(f"{k + 1} {int(ty)} " + " ".join(str(int(a) + 1) for a in atoms))
    out.append("")
    p = Path(path)
    p.write_text("\n".join(out), encoding="utf-8", newline="\n")
    write_units(s, p)
    return p


# --------------------------------------------------------------------------- precursor units (the sidecar)
UNITS_SUFFIX = ".units"


def units_path(data: str | Path) -> Path:
    """The units sidecar of a data file: ``<data>.units`` beside it."""
    p = Path(data)
    return p.with_name(p.name + UNITS_SUFFIX)


def write_units(s: System, data: str | Path) -> Path | None:
    """Beside a data file, the precursor molecule (unit) of each atom when the system carries them (the ``unit``
    column, set when a network is cured). ``mol`` keeps its meaning (connected molecules: after a cure, the network's
    pieces); the network analysis reads its units from here (user decision 2026-11-27). Atom IDs are the data file's
    (row + 1). A stale sidecar is removed when the system has no units."""
    q = units_path(data)
    if "unit" not in s.atoms:
        if q.exists():
            q.unlink()
        return None
    u = np.asarray(s.atoms["unit"], np.int64)
    lines = [f"# MolForge units of {Path(data).name}: atom ID, precursor molecule (unit) ID",
             f"# {len(u)} atoms, {len(np.unique(u))} units"]
    lines += [f"{i + 1} {int(v)}" for i, v in enumerate(u)]
    q.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return q


def read_units(path: str | Path) -> tuple[np.ndarray, np.ndarray]:
    """(atom IDs ascending, unit IDs) of a units sidecar."""
    a = np.loadtxt(path, dtype=np.int64, comments="#", ndmin=2)
    if not len(a):
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    o = np.argsort(a[:, 0])
    return a[o, 0], a[o, 1]


def _element_order(s: System) -> list[int]:
    seen: list[int] = []
    for z in s.atoms["element"]:
        if int(z) not in seen:
            seen.append(int(z))
    return seen


def _element_types(s: System) -> np.ndarray:
    order = {z: i + 1 for i, z in enumerate(_element_order(s))}
    return np.array([order[int(z)] for z in s.atoms["element"]], np.int64)


def _fmt(v) -> str:
    return f"{v:.10g}" if isinstance(v, float) else str(v)


def _coeff_sections(s: System, topo: bool) -> list[str]:
    from ..ff.lammps_params import coeff_rows  # local import: ff depends on model, not on io

    out: list[str] = []
    for tk, section in (("atom", "Pair Coeffs"), ("bond", "Bond Coeffs"), ("angle", "Angle Coeffs"),
                        ("dihedral", "Dihedral Coeffs"), ("improper", "Improper Coeffs")):
        if tk != "atom" and not topo:
            continue
        rows = coeff_rows(s, tk)
        if rows:
            out += ["", section, ""]
            out += [f"{i} {' '.join(_fmt(v) for v in vals)}  # {lab}" for i, vals, lab in rows]
    return out


# --------------------------------------------------------------------------- reader
_HEADER = re.compile(r"^\s*(-?[\d.eE+-]+)\s+(-?[\d.eE+-]+)?\s*(-?[\d.eE+-]+)?\s*(.*)$")
_SECTIONS = {"Atoms", "Velocities", "Masses", "Bonds", "Angles", "Dihedrals", "Impropers",
             "Pair Coeffs", "PairIJ Coeffs", "Bond Coeffs", "Angle Coeffs", "Dihedral Coeffs", "Improper Coeffs",
             "BondBond Coeffs", "BondAngle Coeffs", "MiddleBondTorsion Coeffs", "EndBondTorsion Coeffs",
             "AngleTorsion Coeffs", "AngleAngleTorsion Coeffs", "BondBond13 Coeffs", "AngleAngle Coeffs",
             *_LABEL_SECTION.values()}


def read_data(path: str | Path, atom_style: str | None = None) -> System:
    """Read a LAMMPS data file into a System (elements guessed from masses)."""
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    counts: dict[str, int] = {}
    box = dict(xlo=-0.5, xhi=0.5, ylo=-0.5, yhi=0.5, zlo=-0.5, zhi=0.5, xy=0.0, xz=0.0, yz=0.0)
    i = 1
    # header
    while i < len(lines):
        raw = lines[i].split("#", 1)[0].strip()
        if not raw:
            i += 1
            continue
        if raw in _SECTIONS or raw.split("#")[0].strip() in _SECTIONS:
            break
        toks = raw.split()
        if raw.endswith("xlo xhi"):
            box["xlo"], box["xhi"] = float(toks[0]), float(toks[1])
        elif raw.endswith("ylo yhi"):
            box["ylo"], box["yhi"] = float(toks[0]), float(toks[1])
        elif raw.endswith("zlo zhi"):
            box["zlo"], box["zhi"] = float(toks[0]), float(toks[1])
        elif raw.endswith("xy xz yz"):
            box["xy"], box["xz"], box["yz"] = map(float, toks[:3])
        else:
            counts[" ".join(toks[1:])] = int(toks[0])
        i += 1
    # sections
    sections: dict[str, list[list[str]]] = {}
    section_style: dict[str, str] = {}
    while i < len(lines):
        head = lines[i].strip()
        name = head.split("#", 1)[0].strip()
        if name not in _SECTIONS:
            i += 1
            continue
        if "#" in head:
            section_style[name] = head.split("#", 1)[1].strip()
        i += 2  # keyword line + the always-skipped next line
        rows = []
        while i < len(lines):
            t = lines[i].split("#", 1)[0].strip()
            if not t:
                # blank line ends the section only if the next non-blank line is a section keyword
                j = i + 1
                while j < len(lines) and not lines[j].strip():
                    j += 1
                if j >= len(lines) or lines[j].split("#", 1)[0].strip() in _SECTIONS:
                    i = j
                    break
                i += 1
                continue
            rows.append(t.split())
            i += 1
        sections[name] = rows

    style = atom_style
    if style is None and section_style.get("Atoms"):
        style = section_style["Atoms"].split()[0]
    atoms_rows = sorted(sections.get("Atoms", []), key=lambda r: int(r[0]))
    if style is None:
        style = _guess_style(atoms_rows, counts)
    n = len(atoms_rows)
    ids = np.array([int(r[0]) for r in atoms_rows], np.int64)
    idx_of = {int(a): k for k, a in enumerate(ids)}
    # column index of (mol, type, q, first coordinate) per atom style; None = column absent
    layout = {"full": (1, 2, 3, 4), "molecular": (1, 2, None, 3), "charge": (None, 1, 2, 3), "atomic": (None, 1, None, 2)}
    if style not in layout:
        raise ValueError(f"unsupported atom_style {style!r}")
    c_mol, c_typ, c_q, c_x = layout[style]
    mol = [int(r[c_mol]) for r in atoms_rows] if c_mol is not None else [0] * n
    typ = [int(r[c_typ]) for r in atoms_rows]
    q = [float(r[c_q]) for r in atoms_rows] if c_q is not None else [0.0] * n
    xyz = [r[c_x:c_x + 3] for r in atoms_rows]
    rest = [r[c_x + 3:] for r in atoms_rows]

    labels = {tk: {int(r[0]): r[1] for r in sections.get(sec, [])} for tk, sec in _LABEL_SECTION.items()}
    masses = {int(r[0]): float(r[1]) for r in sections.get("Masses", [])}
    n_atom_types = counts.get("atom types", max(masses) if masses else 0)

    s = System(Path(path).stem)
    for t in range(1, n_atom_types + 1):
        s.types["atom"].get_or_add(TypeRow(labels["atom"].get(t, str(t)), mass=masses.get(t)))
    elements = [element_from_mass(masses.get(t, 0.0)) for t in typ]
    s.add_atoms(elements, np.array(xyz, float).reshape(-1, 3),
                type=np.array(typ, np.int32) - 1, charge=np.array(q, float), mol=np.array(mol, np.int64))
    if all(len(r) >= 3 for r in rest) and n:
        s.atoms["image"] = np.array([r[:3] for r in rest], np.int64)
    if "Velocities" in sections:
        v = np.zeros((n, 3))
        for r in sections["Velocities"]:
            v[idx_of[int(r[0])]] = [float(x) for x in r[1:4]]
        s.atoms["velocity"] = v
    for kind, section, tk in _TOPO:
        nt = counts.get(f"{tk} types", 0)
        for t in range(1, nt + 1):
            s.types[tk].get_or_add(TypeRow(labels[tk].get(t, str(t))))
        rows = sorted(sections.get(section, []), key=lambda r: int(r[0]))
        if rows:
            arr = np.array([[idx_of[int(a)] for a in r[2:]] for r in rows], np.int64)
            ty = np.array([_type_index(r[1], labels[tk]) for r in rows], np.int32)
            if kind == "bonds":
                s.add_bonds(arr)
                s.topology["bonds"]["type"] = ty
            else:
                s.topology[kind] = {"atoms": arr, "type": ty}
    s.cell = Cell.from_lammps(**box)
    s.meta["coeff_sections"] = {k: v for k, v in sections.items() if k.endswith("Coeffs")}
    s.meta["atom_style"] = style
    return s


def atom_ids(path: str | Path) -> np.ndarray:
    """The atom IDs of a data file's Atoms section, ascending: ``read_data`` row k is atom ``atom_ids(path)[k]``
    (dumps and bond dumps name atoms by ID; the analysis pipeline maps them onto rows with this)."""
    ids, inside, started = [], False, False
    with open(path, encoding="utf-8") as f:
        for line in f:
            t = line.split("#", 1)[0].strip()
            if not inside:
                inside = t == "Atoms"
                continue
            if not t:
                if started:
                    break
                continue
            if t in _SECTIONS:
                break
            started = True
            ids.append(int(t.split()[0]))
    return np.sort(np.array(ids, np.int64))


def _type_index(tok: str, labels: dict[int, str]) -> int:
    if tok.lstrip("-").isdigit():
        return int(tok) - 1
    inv = {v: k for k, v in labels.items()}
    return inv[tok] - 1


def _guess_style(rows, counts) -> str:
    if not rows:
        return "full"
    ncol = len(rows[0])
    has_topo = any(counts.get(k, 0) for k in ("bonds", "angles", "dihedrals", "impropers"))
    if has_topo:
        return "full" if ncol in (7, 10) else "molecular"
    return "charge" if ncol in (6, 9) else "atomic"
