"""Reader of MSI/BIOSYM ``.frc`` force-field files and class II parameter assignment (ADR-0022 step 3: PCFF and the
published COMPASS subset).

MolForge's own code (no GPL code linked or copied, ADR-0016). The lookup follows the rules msi2lmp documents and
implements (LAMMPS ``tools/msi2lmp``, the reference MolForge's output is checked against, ``ff/plugins/pcff.py``):

* each parameter section is read from the **first** section with its keyword (``#quartic_bond`` ...; a later
  ``cff91_auto`` section of the same name is not used); type names are cut to 4 characters;
* an entry repeated with the same types in the same order is replaced when its version is higher;
* an entry with fewer numbers than the section needs repeats the ones given (``#bond-angle`` with one value: both
  bonds the same; ``#end_bond-torsion_3`` with three: both ends the same);
* a term is looked up with its own types first, exact before wildcard (``*``), forwards before backwards, and then
  with the ``#equivalence`` types for that kind of term;
* class II cross terms take their reference bond lengths and angles from the bond and angle types of the same system.

What MolForge adds, and msi2lmp does not do: provenance (file line) for every value; bond-increment charges
(``#bond_increments``, with the ``#auto_equivalence`` bond-increment types as the fallback); and refusing a missing term
(msi2lmp stops too, unless told to ignore it). The ``*_auto`` sections (quadratic bonds and angles, torsion_1) are
estimates and are not used.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

WS = re.compile(r"[ \t\r\n]+")
# section keyword -> (members, parameters), as msi2lmp reads them for class II
CLASS2 = {
    "#atom_types": (1, 1), "#equivalence": (6, 0), "#auto_equivalence": (10, 0), "#bond_increments": (2, 2),
    "#nonbond": (1, 2), "#quartic_bond": (2, 4), "#quartic_angle": (3, 4), "#torsion_3": (4, 6),
    "#wilson_out_of_plane": (4, 2), "#bond-bond": (3, 1), "#bond-angle": (3, 2), "#angle-torsion_3": (4, 6),
    "#angle-angle-torsion_1": (4, 1), "#end_bond-torsion_3": (4, 6), "#middle_bond-torsion_3": (4, 3),
    "#angle-angle": (4, 1), "#bond-bond_1_3": (4, 1),
}


class FrcError(ValueError):
    pass


@dataclass
class Entry:
    ver: float
    ref: int
    types: tuple[str, ...]
    params: tuple[float, ...]
    line: int                       # 1-based line in the file
    extra: tuple[str, ...] = ()     # the rest of the line (atom_types: element, connections, comment)


@dataclass
class Item:
    keyword: str
    members: int
    nparams: int
    entries: list[Entry] = field(default_factory=list)
    header_line: int | None = None


@dataclass
class Frc:
    path: Path
    sha256: str
    items: dict[str, Item]
    versions: list[str]
    lj_type: str                    # "r-eps" for class II

    def item(self, key: str) -> Item:
        return self.items[key]


def read_frc(path: str | Path) -> Frc:
    import hashlib
    p = Path(path)
    raw = p.read_bytes()
    lines = raw.decode("latin-1").splitlines()
    versions = [ln.strip() for ln in lines if ln.startswith("#version")]
    items = {}
    lj = ""
    for key, (nm, npar) in CLASS2.items():
        it = Item(key, nm, npar)
        start = next((k for k, ln in enumerate(lines)
                      if ln.startswith("#") and re.split(r"[ '\t\r\n(]", ln, maxsplit=1)[0] == key), None)
        if start is None:
            items[key] = it
            continue
        it.header_line = start + 1
        k = start + 1
        while k < len(lines) and not lines[k].startswith("!---"):
            if key == "#nonbond" and lines[k].startswith("@type"):
                lj = lines[k].split()[1]
            k += 1
        k += 1
        index: dict[tuple, int] = {}
        while k < len(lines) and not lines[k].startswith("#"):
            ln = lines[k]
            k += 1
            if not ln.strip() or ln.lstrip()[0] in "!>@":
                continue
            w = WS.split(ln.strip())
            if len(w) < 2 + nm:
                continue
            try:
                ver, ref = float(w[0]), int(w[1])
            except ValueError:
                continue
            types = tuple(t[:4] for t in w[2:2 + nm])
            nums, rest = [], []
            for x in w[2 + nm:]:
                if len(nums) < npar:
                    try:
                        nums.append(float(x))
                        continue
                    except ValueError:
                        pass
                rest.append(x)
            got = len(nums)
            if got < npar:                              # repeat the given values (symmetric terms)
                nums += [nums[j - got] if got else 0.0 for j in range(got, npar)]
            e = Entry(ver, ref, types, tuple(nums), k, tuple(rest))
            if types in index:
                if ver > it.entries[index[types]].ver:
                    it.entries[index[types]] = e
            else:
                index[types] = len(it.entries)
                it.entries.append(e)
        items[key] = it
    return Frc(p, hashlib.sha256(raw).hexdigest(), items, versions, lj)


def _match(n: int, want: tuple, have: tuple, wildcard: bool, backwards_ok: bool) -> tuple[bool, bool]:
    """(match, backwards) of one entry, as msi2lmp's match_types."""
    def eq(a, b):
        return a == b or (wildcard and b == "*")
    if all(eq(want[k], have[k]) for k in range(n)):
        return True, False
    if n < 2 or not backwards_ok:
        return False, False
    if all(eq(want[n - k - 1], have[k]) for k in range(n)):
        return True, True
    return False, False


def find(item: Item, types: tuple, backwards_ok: bool = True) -> tuple[Entry | None, bool]:
    """The entry for ``types``: an exact match first, then with wildcards (msi2lmp's find_match)."""
    n = item.members
    for wildcard in (False, True):
        for e in item.entries:
            ok, back = _match(n, types, e.types, wildcard, backwards_ok)
            if ok:
                return e, back
    return None, False


EQ_COLUMN = {"nonbond": 1, "bond": 2, "angle": 3, "torsion": 4, "oop": 5}


def equivalent(frc: Frc, types: tuple, kind: str) -> tuple:
    """The ``#equivalence`` types of ``types`` for a kind of term (a type without an entry stays itself)."""
    col = EQ_COLUMN[kind]
    table = {e.types[0]: e.types for e in frc.item("#equivalence").entries}
    return tuple(table[t][col] if t in table else t for t in types)


def lookup(frc: Frc, key: str, types: tuple, kind: str, backwards_ok: bool = True):
    """(entry, backwards, used types): own types first, then the equivalences of ``kind``."""
    e, b = find(frc.item(key), types, backwards_ok)
    if e is not None:
        return e, b, types
    eq = equivalent(frc, types, kind)
    e, b = find(frc.item(key), eq, backwards_ok)
    return e, b, eq


def bond_increment_charges(frc: Frc, types: list[str], bonds) -> tuple[list[float], list[str]]:
    """Charges from ``#bond_increments``: each bond i-j adds delta_ij to i and delta_ji to j. A pair without an entry is
    looked up with the ``#auto_equivalence`` bond-increment types (its third column). Returns (charges, problems)."""
    q = [0.0] * len(types)
    item = frc.item("#bond_increments")
    auto = {e.types[0]: e.types[2] for e in frc.item("#auto_equivalence").entries}
    problems = []
    for i, j in bonds:
        i, j = int(i), int(j)
        pair = (types[i], types[j])
        e, back = find(item, pair)
        if e is None:
            e, back = find(item, (auto.get(pair[0], pair[0]), auto.get(pair[1], pair[1])))
        if e is None:
            problems.append(f"no bond increment for {pair[0]}-{pair[1]}")
            continue
        dij, dji = e.params
        if back:
            dij, dji = dji, dij
        q[i] += dij
        q[j] += dji
    return q, problems
