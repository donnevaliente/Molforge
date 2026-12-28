"""PCFF atom typing from the force field's own type-assignment templates (``pcff_templates.dat``, MSI's template
language; ADR-0022 step 3, user decision 2026-11-24: MolForge's own typing rules, validated).

The file (LAMMPS ``tools/msi2lmp/frc_files``) holds, per atom type, one or more templates and atom tests, and a
precedence tree that decides between types whose templates all match. MolForge interprets it as follows. These are
MolForge's readings of a format whose manual (the Insight II Reference Guide's template appendix) was not found; each
is checked against the typed reference molecules (``tests/test_pcff.py``):

* **Template:** a tree of atoms written from the atom being typed, which is marked ``>``. A branch is
  ``(bond atom ...)``; the bond is ``-`` single, ``=`` double, ``#`` triple, ``:`` partial (aromatic or resonant) or
  ``~`` any. ``*`` is any atom. Atoms are numbered in the order they are written, the typed atom first; the atom
  tests refer to those numbers. Pattern atoms map to distinct atoms of the molecule.
* **Parentheses and brackets.** In ``( )`` the atom has at least the listed neighbours. In ``[ ]`` the listed ones
  are all its neighbours: ``[~O]`` is a terminal O, ``[>N(~*)(~*)]`` an N with exactly two neighbours.
* **Atom tests:**
  * ``hybridization`` (SP3, SP2, SP) is RDKit's hybridisation, with an aromatic atom SP2;
  * ``aromaticity`` is RDKit's aromaticity;
  * ``ring:PLANAR(n)`` means the atom is in a ring of size n whose atoms are all sp2 or aromatic, ``NON_PLANAR(n)``
    in one that has an sp3 atom; a three-membered ring is always planar (the epoxide's ``o3e``, ``c3h``: SP3 and
    PLANAR(3) in one test);
  * ``allowed_elements`` and ``disallowed_elements`` list elements separated by commas or spaces.
* **Precedence:** a type nested inside another is more specific and wins when its templates match too. The
  same type appears in several trees (``c`` heads three of them, with ``c1``, ``c2`` and ``c3``). So the deepest
  matching type across all the trees wins, and between equally deep ones the first listed.

An atom no template matches, or one only the catch-all ``?`` matches, is an error: nothing is guessed. Two
templates are not used: the lone pair ``lp``, and the deuterium ``dw`` (an isotope label, not a structure).
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

BONDS = {"-": 1.0, "=": 2.0, "#": 3.0, ":": 1.5, "~": None}


@dataclass
class QNode:
    element: str                     # element symbol, "*" (any), or "L" (lone pair)
    closed: bool                     # [ ]: these are all the atom's neighbours
    children: list = field(default_factory=list)   # [(bond symbol, QNode)]


@dataclass
class TypeDef:
    type: str
    template: str
    root: QNode
    tests: dict                      # atom number -> {key: value}
    comment: str
    line: int


@dataclass
class Templates:
    path: Path
    sha256: str
    defs: list[TypeDef]
    precedence: list                 # nested [type, [children...]]


def _parse_template(s: str) -> QNode:
    s = s.strip()
    pos = 0

    def node(close: str) -> QNode:
        nonlocal pos
        # an atom: optional '>' then a symbol (letters, '*', or element with a lower-case second letter)
        while pos < len(s) and s[pos] in " >":
            pos += 1
        m = re.match(r"\*|[A-Z][A-Za-z]?", s[pos:])     # "SI" in some templates: the element Si
        if not m:
            raise ValueError(f"template {s!r}: no atom at {pos}")
        pos += len(m.group(0))
        el = m.group(0) if m.group(0) in ("*", "L") else m.group(0).capitalize()
        n = QNode(el, close == "]")
        while True:
            while pos < len(s) and s[pos] == " ":
                pos += 1
            if pos >= len(s):
                raise ValueError(f"template {s!r}: unclosed")
            c = s[pos]
            if c == close:
                pos += 1
                return n
            if c in "([":
                pos += 1
                while s[pos] == " ":
                    pos += 1
                bond = s[pos]
                if bond not in BONDS:
                    raise ValueError(f"template {s!r}: bond {bond!r}")
                pos += 1
                n.children.append((bond, node(")" if c == "(" else "]")))
                continue
            raise ValueError(f"template {s!r}: unexpected {c!r} at {pos}")
    while s[pos] == " ":
        pos += 1
    if s[pos] not in "([":
        raise ValueError(f"template {s!r} must start with ( or [")
    open_ = s[pos]
    pos += 1
    return node(")" if open_ == "(" else "]")


def _numbered(root: QNode) -> list[QNode]:
    out = [root]
    for _, c in root.children:
        out += _numbered(c)
    return out


def _parse_precedence(text: str) -> list:
    toks = re.findall(r"\(|\)|[^\s()]+", text)
    pos = 0

    def tree():
        nonlocal pos
        assert toks[pos] == "("
        pos += 1
        name = toks[pos]
        pos += 1
        kids = []
        while toks[pos] != ")":
            kids.append(tree())
        pos += 1
        return [name, kids]
    root = tree()
    return root[1] if root[0] == "?" else [root]


def load_templates(path: str | Path) -> Templates:
    import hashlib
    p = Path(path)
    raw = p.read_bytes()
    lines = raw.decode("latin-1").splitlines()
    defs, k = [], 0
    prec_text = None
    while k < len(lines):
        ln = lines[k].strip()
        if ln.startswith("precedence:"):
            j = k + 1
            buf = []
            while j < len(lines) and not lines[j].strip().startswith("end_precedence"):
                buf.append(lines[j].split("!")[0])
                j += 1
            prec_text = " ".join(buf)
            k = j + 1
            continue
        m = re.match(r"type\s*:?\s*(\S+)", ln)          # "type oh" in the file has no colon
        if not m or ln.startswith("type_"):
            k += 1
            continue
        tname, start = m.group(1), k + 1
        template, tests, comment, cur = None, {}, "", None
        k += 1
        while k < len(lines) and not lines[k].strip().startswith("end_type"):
            t = lines[k].strip()
            k += 1
            if t.startswith("!"):
                comment = comment or t.lstrip("! ").strip()
                continue
            mt = re.match(r"template\s*:?\s*(.*)", t)
            if mt:
                template = mt.group(1).split("!")[0].strip()
                continue
            ma = re.match(r"atom_test\s*:\s*(\d+)", t, re.I)
            if ma:
                cur = int(ma.group(1))
                tests[cur] = {}
                continue
            if t.lower().startswith("end_test"):
                cur = None
                continue
            kv = re.match(r"(\w+)\s*:\s*(.+)", t)
            if kv and cur is not None:
                tests[cur][kv.group(1).lower()] = kv.group(2).strip()
        k += 1
        if template is None or tname in ("?", "lp", "dw"):
            continue
        defs.append(TypeDef(tname, template, _parse_template(template), tests, comment, start))
    if prec_text is None:
        raise ValueError(f"{p.name} has no precedence section")
    return Templates(p, hashlib.sha256(raw).hexdigest(), defs, _parse_precedence(prec_text))


# --------------------------------------------------------------------------- matching
class _Mol:
    def __init__(self, system):
        from ...build.rdkit_bridge import rdkit_from_system
        self.m = rdkit_from_system(system)
        self.el = [a.GetSymbol() for a in self.m.GetAtoms()]
        self.nb = [[x.GetIdx() for x in a.GetNeighbors()] for a in self.m.GetAtoms()]
        self.order = {}
        for b in self.m.GetBonds():
            o = 1.5 if b.GetIsAromatic() else float(b.GetBondTypeAsDouble())
            self.order[(b.GetBeginAtomIdx(), b.GetEndAtomIdx())] = o
            self.order[(b.GetEndAtomIdx(), b.GetBeginAtomIdx())] = o
        from rdkit import Chem
        ri = self.m.GetRingInfo()
        self.rings = [list(r) for r in ri.AtomRings()]
        hyb = {Chem.HybridizationType.SP: "SP", Chem.HybridizationType.SP2: "SP2", Chem.HybridizationType.SP3: "SP3"}
        self.hyb = [("SP2" if a.GetIsAromatic() else hyb.get(a.GetHybridization(), "OTHER")) for a in self.m.GetAtoms()]
        self.arom = [a.GetIsAromatic() for a in self.m.GetAtoms()]

    def bond_ok(self, sym, i, j):
        want = BONDS[sym]
        return want is None or abs(self.order.get((i, j), 0.0) - want) < 1e-6


def _elements(v: str) -> set[str]:
    return {x.strip() for x in re.split(r"[,\s]+", v) if x.strip()}


def _test_ok(mol: _Mol, atom: int, tests: dict) -> bool:
    for key, val in tests.items():
        v = val.upper().replace(" ", "")
        if key == "hybridization" and mol.hyb[atom] != v:
            return False
        if key == "aromaticity" and (v == "AROMATIC") != mol.arom[atom]:
            return False
        if key == "allowed_elements" and mol.el[atom] not in _elements(val):
            return False
        if key == "disallowed_elements" and mol.el[atom] in _elements(val):
            return False
        if key == "ring":
            m = re.match(r"(NON_PLANAR|PLANAR)\((\d+)\)", v)
            if not m:
                return False
            planar, size = m.group(1) == "PLANAR", int(m.group(2))
            ok = False
            for r in mol.rings:
                if atom in r and len(r) == size:
                    # three atoms always lie in a plane: the templates pair SP3 with PLANAR(3) (c3m, c3h, o3e, n3m).
                    # 2026-12-02: read as "all sp2", an epoxide was typed as an open-chain ether (oc, c1, c2)
                    is_planar = size == 3 or all(mol.hyb[x] in ("SP2", "SP") for x in r)
                    ok = ok or (is_planar == planar)
            if not ok:
                return False
    return True


def matches(mol: _Mol, atom: int, d: TypeDef) -> bool:
    """Whether ``d``'s template matches with its typed atom on ``atom`` (an injective mapping of the template tree)."""
    nodes = _numbered(d.root)
    num = {id(n): k + 1 for k, n in enumerate(nodes)}

    def atom_ok(q: QNode, a: int, parent_count: int) -> bool:
        if q.element == "L":
            return False
        if q.element != "*" and mol.el[a] != q.element:
            return False
        if q.closed and len(mol.nb[a]) != len(q.children) + parent_count:
            return False
        t = d.tests.get(num[id(q)])
        return not t or _test_ok(mol, a, t)

    def node(q: QNode, a: int, used: frozenset, parent_count: int):
        """Every set of used atoms with ``q`` placed on ``a`` and its whole subtree mapped."""
        if a in used or not atom_ok(q, a, parent_count):
            return
        yield from children(q.children, 0, a, used | {a})

    def children(kids, k: int, a: int, used: frozenset):
        if k == len(kids):
            yield used
            return
        sym, q = kids[k]
        for b in mol.nb[a]:
            if b in used or not mol.bond_ok(sym, a, b):
                continue
            for sub in node(q, b, used, 1):
                yield from children(kids, k + 1, a, sub)

    return next(node(d.root, atom, frozenset(), 0), None) is not None


def _depths(prec: list) -> dict[str, list[tuple[int, int]]]:
    """type -> [(depth, order of appearance)] over every place it appears in the precedence trees."""
    out: dict[str, list] = {}
    counter = [0]

    def walk(node, depth):
        name, kids = node
        counter[0] += 1
        out.setdefault(name, []).append((depth, counter[0]))
        for k in kids:
            walk(k, depth + 1)
    for n in prec:
        walk(n, 1)
    return out


def _resolve(prec: list, matched: set[str]) -> str | None:
    """The winner by precedence: walk every tree from its root while the types match; the deepest type reached wins,
    the first listed among equally deep ones."""
    best = None                                   # (depth, -order, type)
    counter = [0]

    def walk(node, depth):
        nonlocal best
        name, kids = node
        counter[0] += 1
        order = counter[0]
        if name not in matched:
            return
        if best is None or (depth, -order) > (best[0], best[1]):
            best = (depth, -order, name)
        for k in kids:
            walk(k, depth + 1)
    for n in prec:
        walk(n, 1)
    return best[2] if best else None


def assign_types(system, templates: Templates) -> tuple[list[str] | None, list]:
    """PCFF atom types of every atom (``None`` and the issues when an atom cannot be typed)."""
    from ..gaff import Issue
    mol = _Mol(system)
    labels, issues, notes = [], [], {}
    in_prec = set(_depths(templates.precedence))
    for a in range(system.n_atoms):
        matched = {d.type for d in templates.defs if matches(mol, a, d)}
        win = _resolve(templates.precedence, matched)
        if win is None:
            loose = sorted(matched - in_prec)
            msg = (f"atom {a + 1} ({mol.el[a]}): no PCFF template matches" if not matched else
                   f"atom {a + 1} ({mol.el[a]}): templates {sorted(matched)} match but none is in the precedence tree")
            issues.append(Issue("error", msg + (f" ({loose})" if loose else ""),
                                "PCFF has no type for this atom in this bonding. Use UFF or DREIDING for elements PCFF "
                                "lacks, GAFF2 for organic molecules, or import a .car/.mdf already typed for PCFF."))
            labels.append("?")
            continue
        labels.append(win)
        notes[win] = notes.get(win, 0) + 1
    if any(i.severity == "error" for i in issues):
        return None, issues
    issues.append(Issue("info", "PCFF types from pcff_templates.dat: " + ", ".join(f"{t} x{n}" for t, n in
                                                                              sorted(notes.items()))))
    return labels, issues
