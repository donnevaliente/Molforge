"""Parsers for AMBER parameter files (``gaff*.dat``) and ``frcmod`` files (parmchk2 output).

Both keep the 1-based source line of every term so each LAMMPS coefficient can cite its origin
(ADR-0006: never invent parameters; every term has provenance).

AMBER parm-file layout (AmberTools manual, "parm.dat" format):
  title / atom masses / hydrophilic list / bonds / angles / dihedrals / impropers / 10-12 H-bond /
  non-bonded equivalences / ``MOD4 RE`` non-bonded block / ``END``. Sections end at blank lines.
Type fields are 2-character columns separated by '-', e.g. ``X -c3-c3-X``.
"""
from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass, field
from pathlib import Path

_NUM = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$")


@dataclass
class Term:
    types: tuple[str, ...]
    values: tuple[float, ...]
    line: int
    comment: str = ""


@dataclass
class AmberParams:
    path: Path
    title: str
    sha256: str
    masses: dict[str, Term] = field(default_factory=dict)
    bonds: dict[tuple, Term] = field(default_factory=dict)
    angles: dict[tuple, Term] = field(default_factory=dict)
    dihedrals: dict[tuple, list[Term]] = field(default_factory=dict)   # multi-term Fourier series
    impropers: dict[tuple, Term] = field(default_factory=dict)
    nonbonded: dict[str, Term] = field(default_factory=dict)         # (R*, epsilon) for MOD4 RE

    @property
    def version(self) -> str:
        m = re.search(r"Version\s+([\w.]+)", self.title)
        return m.group(1) if m else "?"

    @property
    def source_label(self) -> str:
        return f"{self.path.name} v{self.version}"


def _split_types(field_text: str) -> tuple[str, ...]:
    return tuple(t.strip() for t in field_text.split("-"))


def _numbers(tokens: list[str], n: int) -> tuple[tuple[float, ...], str]:
    vals = []
    k = 0
    while k < len(tokens) and len(vals) < n and _NUM.match(tokens[k]):
        vals.append(float(tokens[k]))
        k += 1
    return tuple(vals), " ".join(tokens[k:])


def _parse_typed_line(line: str, width: int, nvals: int, lineno: int) -> Term:
    types = _split_types(line[:width])
    vals, comment = _numbers(line[width:].split(), nvals)
    return Term(types, vals, lineno, comment)


def parse_dat(path: str | Path) -> AmberParams:
    p = Path(path)
    raw = p.read_bytes()
    lines = raw.decode("latin-1").splitlines()
    ap = AmberParams(p, lines[0].strip(), hashlib.sha256(raw).hexdigest())
    i = 1

    def block():
        nonlocal i
        start = i
        while i < len(lines) and lines[i].strip():
            i += 1
        rows = [(k + 1, lines[k]) for k in range(start, i)]  # (1-based line number, text)
        i += 1  # skip blank
        return rows

    for ln, t in block():                       # masses
        tok = t.split()
        ap.masses[tok[0]] = Term((tok[0],), (float(tok[1]), float(tok[2]) if len(tok) > 2 and _NUM.match(tok[2]) else 0.0), ln)
    i += 1                                      # hydrophilic atom list (single line)
    for ln, t in block():                       # bonds
        term = _parse_typed_line(t, 5, 2, ln)
        ap.bonds[term.types] = term
    for ln, t in block():                       # angles
        term = _parse_typed_line(t, 8, 2, ln)
        ap.angles[term.types] = term
    for ln, t in block():                       # dihedrals: IDIVF PK PHASE PN
        term = _parse_typed_line(t, 11, 4, ln)
        ap.dihedrals.setdefault(term.types, []).append(term)
    for ln, t in block():                       # impropers: PK PHASE PN
        term = _parse_typed_line(t, 11, 3, ln)
        ap.impropers[term.types] = term
    # skip 10-12 H-bond and equivalence blocks until MOD4
    while i < len(lines) and not lines[i].startswith("MOD4"):
        i += 1
    i += 1
    for ln, t in block():                       # non-bonded R* epsilon
        tok = t.split()
        if tok and tok[0] != "END":
            ap.nonbonded[tok[0]] = Term((tok[0],), (float(tok[1]), float(tok[2])), ln)
    return ap


# --------------------------------------------------------------------------- frcmod (parmchk2 -a Y)
@dataclass
class Frcmod:
    path: Path
    masses: dict[str, Term] = field(default_factory=dict)
    bonds: dict[tuple, Term] = field(default_factory=dict)
    angles: dict[tuple, Term] = field(default_factory=dict)
    dihedrals: dict[tuple, list[Term]] = field(default_factory=dict)
    impropers: dict[tuple, Term] = field(default_factory=dict)
    nonbonded: dict[str, Term] = field(default_factory=dict)


# frcmod section -> (type-field width, number of values, Frcmod attribute)
_FRCMOD_LAYOUT = {"BOND": (5, 2, "bonds"), "ANGLE": (8, 2, "angles"), "DIHE": (11, 4, "dihedrals"),
                  "IMPROPER": (11, 3, "impropers")}


def parse_frcmod(path: str | Path) -> Frcmod:
    p = Path(path)
    fm = Frcmod(p)
    section = None
    for ln, t in enumerate(p.read_text(encoding="latin-1").splitlines(), start=1):
        head = t.strip()
        if head in ("MASS", "BOND", "ANGLE", "DIHE", "IMPROPER", "NONBON"):
            section = head
            continue
        if not head or ln == 1 or section is None:
            continue
        if section == "MASS":
            tok = t.split()
            fm.masses[tok[0]] = Term((tok[0],), (float(tok[1]),), ln, " ".join(tok[3:]))
        elif section in _FRCMOD_LAYOUT:
            width, nvals, attr = _FRCMOD_LAYOUT[section]
            term = _parse_typed_line(t, width, nvals, ln)
            if section == "DIHE":
                fm.dihedrals.setdefault(term.types, []).append(term)
            else:
                getattr(fm, attr)[term.types] = term
        elif section == "NONBON":
            tok = t.split()
            fm.nonbonded[tok[0]] = Term((tok[0],), (float(tok[1]), float(tok[2])), ln, " ".join(tok[3:]))
    return fm


# --------------------------------------------------------------------------- AMBER matching rules
def lookup_bond(ap, a, b):
    return ap.bonds.get((a, b)) or ap.bonds.get((b, a))


def lookup_angle(ap, a, b, c):
    return ap.angles.get((a, b, c)) or ap.angles.get((c, b, a))


def lookup_dihedral(ap, a, b, c, d):
    """Specific term first (either direction), then the X-b-c-X wildcard (AMBER rule)."""
    for key in ((a, b, c, d), (d, c, b, a), ("X", b, c, "X"), ("X", c, b, "X")):
        if key in ap.dihedrals:
            return ap.dihedrals[key]
    return None


def lookup_improper(ap, a, b, c, d):
    """Central atom is 3rd (AMBER/LAMMPS-cvff convention, see moltemplate gaff2.lt).

    Like tleap, the three outer atoms may match in any order (e.g. ``c3-ca-ca-ca`` is
    gaff2.dat's ``ca-ca-ca-c3``); specific terms win over ``X`` wildcards. All GAFF impropers have
    n = 2, for which E = K[1 - cos 2phi] does not depend on the outer-atom order.
    """
    from itertools import permutations

    perms = list(permutations((a, b, d)))
    for p0, p1, p2 in perms:
        if (p0, p1, c, p2) in ap.impropers:
            return ap.impropers[(p0, p1, c, p2)]
    for p0, p1, p2 in perms:
        if ("X", p1, c, p2) in ap.impropers:
            return ap.impropers[("X", p1, c, p2)]
    for p0, p1, p2 in perms:
        if ("X", "X", c, p2) in ap.impropers:
            return ap.impropers[("X", "X", c, p2)]
    return None


def is_analog(term: Term) -> bool:
    """parmchk2 marks parameters taken by analogy with 'same as …' (and unresolved ones with ATTN)."""
    c = term.comment.lower()
    return "same as" in c or "attn" in c


def penalty_of(term: Term) -> float | None:
    """parmchk2's similarity penalty ("penalty score= 92.0"); 0.0 = an equivalent-type substitution
    defined in PARMCHK.DAT (e.g. GAFF2 ring carbon c6 → c3), >0 = a genuine analog estimate."""
    m = re.search(r"penalty score\s*=\s*([\d.]+)", term.comment)
    return float(m.group(1)) if m else None


def max_penalty(terms: list[Term]) -> float | None:
    """Multi-term dihedrals: only the last row of a series carries the penalty; take the maximum."""
    vals = [p for p in (penalty_of(t) for t in terms) if p is not None]
    return max(vals) if vals else None


def is_unresolved(term: Term) -> bool:
    return "attn" in term.comment.lower() and "need revision" in term.comment.lower()
