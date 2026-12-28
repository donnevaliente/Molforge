"""The ``fix bond/react`` event log and the bonds it implies (ADR-0026 §1).

``fix bond/react ... file <name>`` (LAMMPS 10Dec2025 or later) writes a JSON "dump molecules" file. On each timestep
with a reaction it lists every reaction site still in progress: the reaction's name, and each site atom's ID, type
and coordinates. Read from the LAMMPS source (``fix_bond_react.cpp``, ``output.cpp``, 30 Sep 2026):

* the atoms come in LAMMPS's local order, not template order;
* the types are the **post-reaction** types (the log is written after the site was rewritten);
* a site stays "in progress" while its atoms are held by the reaction (``stabilize_steps``, 60 steps by default),
  so it is listed again on every reaction step inside that window. A repeat of the same reaction on the same atoms
  within that window is the same event (``read``);
* the file is closed (its last brackets written) only when the fix is deleted: a run that stopped early leaves it
  unterminated, and the reader takes every complete timestep.

**The rebuild.** Starting from the data file the run began with, each event's site is matched to its reaction's
pre-reaction template: a typed subgraph match on the current bonds, with the post-reaction types the log gives,
the reaction's distance window and the map file's distance constraints on the logged coordinates. The bonds the
post-reaction template has and the pre-reaction one lacks are added, the others removed, and the atom types updated.
Symmetric templates can leave several matches. When they give different bonds, the one whose new bonds are
shortest (minimum image) is taken, and the event is counted as ambiguous.
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .sources import Topology

DEFAULT_LIMIT = 60           # steps a site stays held when no stabilize_steps is given (fix_bond_react.cpp)
SINCE = 20251210             # the first LAMMPS release with the ``file`` keyword


class EventLogError(ValueError):
    pass


def supports_event_log(version) -> bool:
    """True when a LAMMPS version (``20251210`` or a version string such as ``"30 Sep 2026 - Development"``)
    has bond/react's ``file`` keyword."""
    d = lammps_date(version)
    return d is not None and d >= SINCE


_MONTHS = {m: k for k, m in enumerate(("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov",
                                       "Dec"), 1)}


def lammps_date(version) -> int | None:
    """A LAMMPS version as YYYYMMDD (``29 Aug 2024 - Update 3`` → 20240829)."""
    if isinstance(version, int):
        return version
    m = re.search(r"(\d{1,2})\s*([A-Z][a-z]{2})[a-z]*\s*(\d{4})", str(version or ""))
    if not m or m.group(2) not in _MONTHS:
        return None
    return int(m.group(3)) * 10000 + _MONTHS[m.group(2)] * 100 + int(m.group(1))


# --------------------------------------------------------------------------------------------------------- reading
@dataclass
class Event:
    step: int
    reaction: str
    ids: np.ndarray            # atom IDs, as logged
    types: list[str]           # post-reaction types (labels, or numbers as text)
    coords: np.ndarray         # (n, 3) at the reaction step


@dataclass
class EventLog:
    events: list[Event]
    repeats: int = 0           # listings of a site still in progress, dropped
    complete: bool = True      # False: the run stopped before the fix was deleted
    notes: list[str] = field(default_factory=list)


def _timesteps(text: str) -> tuple[list[dict], bool]:
    """The complete timestep objects of a (possibly unterminated) JSON dump-molecules file."""
    try:
        return json.loads(text).get("timesteps", []), True
    except json.JSONDecodeError:
        pass
    m = re.search(r'"timesteps"\s*:\s*\[', text)
    if not m:
        return [], False
    dec = json.JSONDecoder()
    pos, out = m.end(), []
    while True:
        while pos < len(text) and text[pos] in " \t\r\n,":
            pos += 1
        if pos >= len(text) or text[pos] != "{":
            break
        try:
            obj, pos = dec.raw_decode(text, pos)
        except json.JSONDecodeError:
            # the last timestep's closing brace is written when the next one starts
            try:
                obj, _ = dec.raw_decode(text[pos:].rstrip() + "\n}")
            except json.JSONDecodeError:
                break
            out.append(obj)
            break
        out.append(obj)
    return out, False


def read(path: str | Path, limits: dict[str, int] | None = None) -> EventLog:
    """The events of a bond/react event log, each once. ``limits``: steps each reaction holds its site
    (``stabilize_steps``; from the input script, ``reactions``), which decides what is a repeat listing."""
    path = Path(path)
    if path.suffix == ".gz":
        import gzip
        text = gzip.decompress(path.read_bytes()).decode("utf-8", errors="replace")
    else:
        text = path.read_text(encoding="utf-8", errors="replace")
    steps, complete = _timesteps(text)
    limits = limits or {}
    events: list[Event] = []
    held: dict[tuple, int] = {}            # (reaction, atom set) -> step first listed
    repeats = 0
    for ts in steps:
        step = int(ts["timestep"])
        for mol in ts.get("molecules", []):
            name = str(mol.get("reaction", ""))
            tdata = mol["types"]["data"]
            cdata = mol["coords"]["data"]
            ids = np.array([int(r[0]) for r in tdata], np.int64)
            key = (name, frozenset(ids.tolist()))
            first = held.get(key)
            if first is not None and step - first <= limits.get(name, DEFAULT_LIMIT):
                repeats += 1
                continue
            held[key] = step
            cid = {int(r[0]): r[1:4] for r in cdata}
            events.append(Event(step, name, ids, [str(r[1]) for r in tdata],
                                np.array([cid[int(a)] for a in ids], float)))
    notes = [] if complete else ["the event log is unterminated (the run stopped before the reaction fix was "
                                 "deleted): every complete timestep was read"]
    return EventLog(events, repeats, complete, notes)


# --------------------------------------------------------------------------------------------------------- templates
@dataclass
class MolTemplate:
    types: list[str]                         # per template atom (0-based)
    bonds: dict[tuple[int, int], str]        # (i < j) -> bond type label


def read_molecule(path: str | Path) -> MolTemplate:
    """Types and bonds of a LAMMPS molecule file (the native text format)."""
    lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    n = None
    for ln in lines[1:]:
        w = ln.split("#")[0].split()
        if len(w) >= 2 and w[1] == "atoms":
            n = int(w[0])
            break
    if n is None:
        raise EventLogError(f"{path}: no atom count")
    sections: dict[str, list[list[str]]] = {}
    cur = None
    for ln in lines[1:]:
        s = ln.split("#")[0].strip()
        if not s:
            continue
        w = s.split()
        if len(w) == 1 and w[0][0].isalpha():
            cur = w[0]
            sections[cur] = []
        elif cur is not None and not (len(w) >= 2 and w[1] in ("atoms", "bonds", "angles", "dihedrals", "impropers",
                                                                 "fragments")):
            sections[cur].append(w)
    types = [""] * n
    for w in sections.get("Types", []):
        types[int(w[0]) - 1] = w[1]
    bonds = {}
    for w in sections.get("Bonds", []):
        a, b = int(w[2]) - 1, int(w[3]) - 1
        bonds[(min(a, b), max(a, b))] = w[1]
    return MolTemplate(types, bonds)


@dataclass
class MapFile:
    initiators: tuple[int, int]
    edges: set[int]
    equiv: dict[int, int]                    # pre index -> post index (0-based)
    distance: list[tuple[int, int, float, float]]     # constraints: pre indices, lo, hi


def read_map(path: str | Path) -> MapFile:
    lines = [ln.split("#")[0].strip() for ln in Path(path).read_text(encoding="utf-8", errors="replace").splitlines()]
    sec, data = None, {}
    for s in lines[1:]:
        if not s:
            continue
        w = s.split()
        if len(w) == 1 and w[0][0].isalpha():
            sec = w[0]
            data[sec] = []
        elif sec is not None:
            data[sec].append(w)
    ini = [int(w[0]) - 1 for w in data.get("InitiatorIDs", [])]
    edges = {int(w[0]) - 1 for w in data.get("EdgeIDs", [])}
    equiv = {int(w[0]) - 1: int(w[1]) - 1 for w in data.get("Equivalences", [])}
    dist = [(int(w[1]) - 1, int(w[2]) - 1, float(w[3]), float(w[4])) for w in data.get("Constraints", [])
            if w[0] == "distance"]
    if len(ini) != 2:
        raise EventLogError(f"{path}: expected two initiator atoms")
    return MapFile((ini[0], ini[1]), edges, equiv, dist)


@dataclass
class Reaction:
    name: str
    pre: MolTemplate
    post: MolTemplate
    map: MapFile
    rmin: float
    rmax: float
    limit: int


def reactions(script: str | Path) -> dict[str, Reaction]:
    """The reactions of a bond/react input script, with their templates and map files (paths relative to the
    script's folder)."""
    path = Path(script)
    text = path.read_text(encoding="utf-8", errors="replace").replace("&\n", " ")
    mols = {m.group(1): m.group(2) for m in re.finditer(r"^\s*molecule\s+(\S+)\s+(\S+)", text, re.M)}
    out = {}
    for m in re.finditer(r"(?<![\w/])react\s+(\S+)\s+\S+\s+\S+\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)"
                         r"(.*?)(?=(?<![\w/])react\s|\n|$)", text):
        name, rmin, rmax, pre, post, mp, rest = m.groups()
        lim = re.search(r"stabilize_steps\s+(\d+)", rest)
        folder = path.parent
        out[name] = Reaction(name, read_molecule(folder / mols[pre]), read_molecule(folder / mols[post]),
                             read_map(folder / mp), float(rmin), float(rmax),
                             int(lim.group(1)) if lim else DEFAULT_LIMIT)
    if not out:
        raise EventLogError(f"{path}: no bond/react reactions")
    return out


# --------------------------------------------------------------------------------------------------------- rebuild
@dataclass
class Change:
    step: int
    reaction: str
    removed: list[tuple[int, int]]           # atom rows
    added: list[tuple[int, int, int]]        # atom rows and bond type (1-based)
    retyped: list[tuple[int, int, int]]      # bond retyped: rows and new type
    atom_types: list[tuple[int, int]]        # row, new atom type (1-based)
    ambiguous: bool = False


class Rebuild:
    """The bonds at every timestep from the starting topology and the event log."""

    def __init__(self, topology: Topology, log: EventLog, rxns: dict[str, Reaction]):
        self.topology = topology
        self.log = log
        self.reactions = rxns
        self.atom_label = {lab: k + 1 for k, lab in enumerate(topology.type_labels)}
        self.bond_label = {lab: k + 1 for k, lab in enumerate(topology.bond_type_labels)}
        self.changes: list[Change] = []
        self.unmatched: list[tuple[int, str]] = []
        self.ambiguous = 0
        self.symmetric = 0            # events whose site matched the template more than one way
        self._build()
        self.steps = np.array([c.step for c in self.changes], np.int64)

    # ------------------------------------------------------------------ helpers
    def _type_number(self, t: str) -> int:
        if t in self.atom_label:
            return self.atom_label[t]
        if t.lstrip("-").isdigit():
            return int(t)
        raise EventLogError(f"atom type {t!r} is not a type of the data file")

    def _bond_number(self, label: str) -> int:
        if label in self.bond_label:
            return self.bond_label[label]
        if label.lstrip("-").isdigit():
            return int(label)
        a, b = label.split("-", 1) if "-" in label else (label, "")
        rev = f"{b}-{a}"
        if rev in self.bond_label:
            return self.bond_label[rev]
        raise EventLogError(f"bond type {label!r} is not a type of the data file")

    def _build(self) -> None:
        import networkx as nx
        from networkx.algorithms import isomorphism as iso
        t = self.topology
        cell = t.cell.matrix if t.cell is not None else None
        types = t.type.copy()
        bonds: dict[tuple[int, int], int] = {(int(a), int(b)): int(ty) for (a, b), ty in zip(t.bond_pairs, t.bond_types,
                                                                                            strict=True)}
        nbrs: dict[int, set[int]] = {}
        for a, b in bonds:
            nbrs.setdefault(a, set()).add(b)
            nbrs.setdefault(b, set()).add(a)
        cache: dict[str, tuple] = {}
        for ev in self.log.events:
            rx = self.reactions.get(ev.reaction)
            if rx is None:
                self.unmatched.append((ev.step, ev.reaction))
                continue
            if ev.reaction not in cache:
                g2 = nx.Graph()
                post_of = rx.map.equiv
                for k, ty in enumerate(rx.pre.types):
                    g2.add_node(k, pre=self._type_number(ty), post=self._type_number(rx.post.types[post_of.get(k, k)]))
                g2.add_edges_from(rx.pre.bonds)
                deg = {k: sum(1 for e in rx.pre.bonds if k in e) for k in range(len(rx.pre.types))}
                cache[ev.reaction] = (g2, deg)
            g2, deg = cache[ev.reaction]
            rows = t.rows_of(ev.ids)
            if (rows < 0).any() or len(rows) != len(rx.pre.types):
                self.unmatched.append((ev.step, ev.reaction))
                continue
            post_t = [self._type_number(x) for x in ev.types]
            g1 = nx.Graph()
            for r, pt in zip(rows.tolist(), post_t, strict=True):
                g1.add_node(r, pre=int(types[r]), post=pt)
            rs = set(rows.tolist())
            g1.add_edges_from((a, b) for a in rs for b in nbrs.get(a, ()) if b in rs and a < b)
            gm = iso.GraphMatcher(g1, g2, node_match=lambda x, y: x["pre"] == y["pre"] and x["post"] == y["post"])
            pos = {r: c for r, c in zip(rows.tolist(), ev.coords, strict=True)}
            cands = []
            for m in gm.subgraph_monomorphisms_iter():
                inv = {k: r for r, k in m.items()}
                if any(len(nbrs.get(inv[k], ())) != deg[k] for k in g2 if k not in rx.map.edges):
                    continue
                if not self._geometry_ok(rx, inv, pos, cell):
                    continue
                cands.append(inv)
            if not cands:
                self.unmatched.append((ev.step, ev.reaction))
                continue
            outcomes = {}
            for inv in cands:
                ch = self._change(rx, inv)
                key = (frozenset(ch[0]), frozenset((a, b) for a, b, _ in ch[1]))
                if key not in outcomes:
                    outcomes[key] = (inv, ch)
            self.symmetric += len(cands) > 1
            ambiguous = len(outcomes) > 1
            if ambiguous:
                self.ambiguous += 1
                best = min(outcomes.values(), key=lambda v: self._formed_length(v[1][1], pos, cell))
            else:
                best = next(iter(outcomes.values()))
            inv, (removed, added, retyped) = best
            for a, b in removed:
                bonds.pop((a, b), None)
                nbrs[a].discard(b)
                nbrs[b].discard(a)
            for a, b, ty in added:
                bonds[(a, b)] = ty
                nbrs.setdefault(a, set()).add(b)
                nbrs.setdefault(b, set()).add(a)
            for a, b, ty in retyped:
                bonds[(a, b)] = ty
            newt = []
            for k, r in inv.items():
                nt = g2.nodes[k]["post"]
                if types[r] != nt:
                    types[r] = nt
                    newt.append((r, nt))
            self.changes.append(Change(ev.step, ev.reaction, removed, added, retyped, newt, ambiguous))

    def _geometry_ok(self, rx: Reaction, inv: dict[int, int], pos: dict, cell) -> bool:
        def dist(i, j):
            d = np.asarray(pos[inv[j]]) - np.asarray(pos[inv[i]])
            if cell is not None:
                from .network import minimum_image
                d = minimum_image(d[None, :], cell)[0]
            return float(np.linalg.norm(d))
        i1, i2 = rx.map.initiators
        r = dist(i1, i2)
        if not (rx.rmin - 1e-6 <= r <= rx.rmax + 1e-6):
            return False
        return all(lo - 1e-6 <= dist(a, b) <= hi + 1e-6 for a, b, lo, hi in rx.map.distance)

    def _change(self, rx: Reaction, inv: dict[int, int]):
        post_bonds = {}
        back = {v: k for k, v in rx.map.equiv.items()}
        for (a, b), lab in rx.post.bonds.items():
            pa, pb = back.get(a, a), back.get(b, b)
            post_bonds[(min(pa, pb), max(pa, pb))] = lab
        removed, added, retyped = [], [], []
        for (a, b), lab in rx.pre.bonds.items():
            ra, rb = sorted((inv[a], inv[b]))
            if (a, b) not in post_bonds:
                removed.append((ra, rb))
            elif post_bonds[(a, b)] != lab:
                retyped.append((ra, rb, self._bond_number(post_bonds[(a, b)])))
        for (a, b), lab in post_bonds.items():
            if (a, b) not in rx.pre.bonds:
                ra, rb = sorted((inv[a], inv[b]))
                added.append((ra, rb, self._bond_number(lab)))
        return sorted(removed), sorted(added), sorted(retyped)

    @staticmethod
    def _formed_length(added, pos, cell) -> float:
        tot = 0.0
        for a, b, _ in added:
            d = np.asarray(pos[b]) - np.asarray(pos[a])
            if cell is not None:
                from .network import minimum_image
                d = minimum_image(d[None, :], cell)[0]
            tot += float(np.linalg.norm(d))
        return tot

    # ------------------------------------------------------------------ queries
    def at(self, step: int) -> tuple[np.ndarray, np.ndarray]:
        """Bond pairs (rows, i < j) and bond types after every event up to and including ``step``."""
        t = self.topology
        bonds = {(int(a), int(b)): int(ty) for (a, b), ty in zip(t.bond_pairs, t.bond_types, strict=True)}
        k = int(np.searchsorted(self.steps, step, side="right"))
        for c in self.changes[:k]:
            for a, b in c.removed:
                bonds.pop((a, b), None)
            for a, b, ty in c.added:
                bonds[(a, b)] = ty
            for a, b, ty in c.retyped:
                bonds[(a, b)] = ty
        if not bonds:
            return np.zeros((0, 2), np.int64), np.zeros(0, np.int32)
        keys = sorted(bonds)
        return np.array(keys, np.int64), np.array([bonds[k] for k in keys], np.int32)

    def reacted(self, step: int) -> int:
        """Reactions up to and including ``step``."""
        return int(np.searchsorted(self.steps, step, side="right"))

    def summary(self) -> dict:
        per: dict[str, int] = {}
        for c in self.changes:
            per[c.reaction] = per.get(c.reaction, 0) + 1
        return {"events": len(self.changes), "per_reaction": per, "repeat_listings_dropped": self.log.repeats,
                "symmetric_sites": self.symmetric, "ambiguous": self.ambiguous, "unmatched": len(self.unmatched), "complete": self.log.complete,
                "notes": list(self.log.notes)}
