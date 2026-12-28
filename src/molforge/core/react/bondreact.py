"""Crosslinking with LAMMPS ``fix bond/react`` (ADR-0019, engine "bond/react").

The whole cure is one LAMMPS run. LAMMPS finds initiator pairs within the cutoff, matches the
surrounding topology to a pre-reaction molecule template, and rewrites the site to the
post-reaction template (the REACTER protocol: Gissinger, Jensen & Wise, Polymer 2017, 128,
211-217, doi:10.1016/j.polymer.2017.09.038; Gissinger, Jensen & Wise, Macromolecules 2020, 53(22),
doi:10.1021/acs.macromol.0c02012).

MolForge writes the templates from the same ``Template`` objects the scripted loop uses: it puts
a few real monomers side by side, applies each reaction once with ``Reactor``, and cuts the site
out before and after. So the types, charges and topology that LAMMPS writes are the ones the loop
writes, by construction, and ``tests/test_react.py`` checks that on a single site.

Rules taken from the fix bond/react page of the LAMMPS manual shipped with the local install
(29 Aug 2024, Update 3; the user's cluster runs Update 4 of the same release):

* the pre-reaction template has to contain every atom within three bonds of the reacting atoms
  when the force field has dihedrals (``BR_DEPTH``);
* template atoms with bonds leaving the template are edge atoms, listed in the map file;
  topology involving only atoms within two bonds of an edge atom is not updated;
* every atom type in the pre-reaction template must equal the type at the site, so a template
  describes one state of the neighbourhood. If a neighbouring group within the template can be
  reacted or not, each state needs its own template (checked here: ``check_unambiguous``);
* ``custom_charges <fragment>`` updates the charges of that fragment only, and
  ``rescale_charges yes`` adds one constant to those atoms so the site's total charge is
  unchanged. That is the "template" charge scheme of ``reaction.py``.

One reaction step moves the hydrogen from N to O at once (the LAMMPS example tiny_epoxy uses two
steps with a charged intermediate, for which no closed-shell model compound exists to take types
and charges from). The O-H bond is created stretched, so the map file carries a distance
constraint between that hydrogen and its new parent (``h_max``), and the site is integrated with
the fix's displacement-limited stabilisation.
"""
from __future__ import annotations

import json
import re
import time
from collections import Counter
from collections.abc import Callable
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

from ..engine import lammps as engine
from ..ff.lammps_params import write_params
from ..io.lammps_data import _label, read_data, write_data
from ..model.system import System
from .crosslink import CureError, CureResult, CureSettings
from .network import NetworkFF, header, limiting_sites
from .reaction import Reactor, Template, adjacency, apply_edits, charge_report, concat, replay, shift_notes, site_region

BR_DEPTH = 3
_TOPO = (("bonds", "Bonds", "bond"), ("angles", "Angles", "angle"), ("dihedrals", "Dihedrals", "dihedral"),
         ("impropers", "Impropers", "improper"))
BOND_DUMP_PS = 2.0                 # ps between full bond dumps during a cure (ADR-0026 §1)
BOND_DUMP_RANGE = (1.0, 5.0)
BOND_DUMP_NAME = "bonds.cure.dump"
EVENT_LOG_NAME = "reactions.cure.json"
# room per atom for topology that reactions add (read_data "extra" keywords); generous on purpose
EXTRA = ("extra/bond/per/atom 4 extra/angle/per/atom 20 extra/dihedral/per/atom 50 extra/improper/per/atom 6 "
         "extra/special/per/atom 40")


@dataclass
class BondReactSettings:
    nevery: int = 10                 # search every this many steps (docs/phase3a.md: 10 costs half of 1, converts as fast)
    stabilize_steps: int = 100       # steps a reacted site stays on the displacement-limited integrator
    xmax: float = 0.03               # Å per step for that integrator (the value used in LAMMPS's examples)
    h_max: float | None = 3.0        # Å: the moving hydrogen must be this close to its new parent; None = no constraint
    prob: float = 1.0
    # topology over time (ADR-0026 §1): a full bond dump (with each bond's vector) every this many ps of the cure,
    # 1 to 5; None turns it off. And bond/react's event log (``file``), which needs LAMMPS 10Dec2025 or later:
    # None = where the LAMMPS that runs the cure supports it (``with_event_log``), True/False to force it.
    bond_dump_ps: float | None = BOND_DUMP_PS
    event_log: bool | None = None


@dataclass
class SiteTemplate:
    name: str
    template: Template
    pre: System                      # the site before the reaction (template atoms only)
    post: System                     # the same atoms after it
    initiators: tuple[int, int]      # local indices
    edges: list[int]
    fragment: list[int]              # atoms whose charges the reaction updates
    h_pairs: list[tuple[int, int]]   # (hydrogen, new parent), local indices
    mapped: dict | None = None       # map number -> local index (for the reaction's distance constraints)

    @property
    def n_atoms(self) -> int:
        return self.pre.n_atoms

    @property
    def ident(self) -> str:
        """The name as a LAMMPS ID (letters, digits and underscores only)."""
        return re.sub(r"\W", "_", self.name)


def _cut(s: System, atoms: list[int], name: str) -> System:
    sub = s.copy()
    sub.name = name
    keep = set(atoms)
    sub.delete_atoms([i for i in range(s.n_atoms) if i not in keep])
    return sub


def site_templates(templates: list[Template], seed_molecules: list[System], ff: NetworkFF,
                   depth: int = BR_DEPTH) -> list[SiteTemplate]:
    """Pre- and post-reaction sites for ``fix bond/react``, cut out of real molecules.

    ``seed_molecules``: enough monomers for every template to react once, in order (for an amine
    hardener and an epoxy: one amine and two epoxy molecules, so the second reaction finds the
    secondary amine that the first one made). Or, one list per template: each template's site is cut from its own
    seeds (many exchange templates between different unit states, as transesterification's 16)."""
    if seed_molecules and isinstance(seed_molecules[0], (list, tuple)):
        if len(seed_molecules) != len(templates):
            raise CureError(f"{len(templates)} templates but {len(seed_molecules)} seed lists")
        return [st for t, seeds in zip(templates, seed_molecules) for st in site_templates([t], list(seeds), ff, depth)]
    s = concat([m.copy() for m in seed_molecules], "bond-react-seed", gap=8.0)
    ff.retype(s)
    reactor = Reactor(s, templates, "template")
    out = []
    for t in templates:
        m1, m2 = t.rdef.initiators
        found = reactor.first_site(t, strict_types=True)
        mapping = found[2] if found else None
        if mapping is None:
            raise CureError(f"{t.rdef.name}: the seed molecules have no site for this reaction")
        nb_pre = adjacency(s)
        # a reaction may need more: a wider depth, or a deeper reach from one of its atoms
        atoms = sorted(site_region(nb_pre, t.rdef, {m: mapping[q] for m, q in t.maps.items()}, depth))
        local = {a: k for k, a in enumerate(atoms)}
        edges = [local[a] for a in atoms if any(b not in local for b in nb_pre[a])]
        pre = _cut(s, atoms, f"{t.rdef.name}-pre")
        reactor.react(t, mapping)
        ff.retype(s)
        post = _cut(s, atoms, f"{t.rdef.name}-post")
        frag = sorted(local[mapping[q]] for q in t.charge_region if q in mapping and mapping[q] in local)
        hp = [(local[mapping[t.maps[h]]], local[mapping[t.maps[p]]]) for h, p, _ in t.rdef.h_moves]
        out.append(SiteTemplate(t.rdef.name, t, pre, post, (local[mapping[t.maps[m1]]], local[mapping[t.maps[m2]]]),
                                edges, frag, hp, {m: local[mapping[q]] for m, q in t.maps.items()}))
    return out


def check_unambiguous(sites: list[SiteTemplate]) -> list[str]:
    """Warnings for templates that fix the state of a neighbouring reactive group. If an atom that some
    reaction can change (an initiator type of any template) sits inside another template without being
    one of its reacting atoms, that template only matches sites where the neighbour is in the same state. An atom is
    compared by its type and its neighbours' types: GAFF2 gives a furan's ring carbons the same types (cc, cd) as a
    maleimide's C=C, and a furan is not a maleimide."""
    def sig(types, nbrs, i):
        return (types[i], tuple(sorted(types[n] for n in nbrs[i])))

    # heavy atoms that a reaction consumes (amine N, epoxide ring atoms): an atom like them can still react
    reactive = set()
    for st in sites:
        t = st.template
        tn = adjacency(t.pre)
        reactive |= {sig(t.pre_types, tn, i) for i in t.maps.values() if t.pre.atoms["element"][i] != 1}
    notes = []
    for st in sites:
        own = set(st.initiators) | {h for h, _ in st.h_pairs} | {p for _, p in st.h_pairs}
        own |= set((st.mapped or {}).values())                    # every atom the reaction maps belongs to the site
        gt = [str(x) for x in st.pre.atoms["gaff_type"]]
        nbrs = adjacency(st.pre)
        edges = set(st.edges)
        site = set(own)
        for a in own:                                    # the reacting atoms and the ring they belong to
            site |= {b for b in nbrs[a] if sig(gt, nbrs, b) in reactive}
        # an edge atom's neighbour list is cut short, so its signature is not comparable: judged by type only
        extra = sorted({gt[i] for i in range(st.n_atoms) if i not in site and
                        (sig(gt, nbrs, i) in reactive or (i in edges and gt[i] in {r[0] for r in reactive}))})
        # a reaction with one template per state of the neighbour (the dioxaborolane cure's two ends) is covered
        siblings = sum(1 for o in sites if o.template.rdef.smarts == st.template.rdef.smarts)
        if extra and siblings < 2:
            notes.append(f"{st.name}: the template contains another reactive group ({', '.join(extra)}) in its "
                         "unreacted state; it matches only sites whose neighbour has not reacted. Each state of "
                         "the neighbour needs its own template")
    return notes


def molecule_file(s: System, title: str, fragment: list[int] | None = None) -> str:
    lines = [title, "", f"{s.n_atoms} atoms"]
    for kind, _, _ in _TOPO:
        if len(s.topology[kind]["atoms"]):
            lines.append(f"{len(s.topology[kind]['atoms'])} {kind}")
    if fragment:
        lines.append("1 fragments")
    lines += ["", "Coords", ""]
    lines += [f"{i + 1} {x:.6f} {y:.6f} {z:.6f}" for i, (x, y, z) in enumerate(s.positions)]
    lines += ["", "Types", ""]
    lines += [f"{i + 1} {_label(s.types['atom'][int(t)].label)}" for i, t in enumerate(s.atoms["type"])]
    lines += ["", "Charges", ""]
    lines += [f"{i + 1} {q:.8f}" for i, q in enumerate(s.atoms["charge"])]
    for kind, section, tk in _TOPO:
        t = s.topology[kind]
        if not len(t["atoms"]):
            continue
        lines += ["", section, ""]
        for k, (atoms, ty) in enumerate(zip(t["atoms"], t["type"])):
            lines.append(f"{k + 1} {_label(s.types[tk][int(ty)].label)} " + " ".join(str(int(a) + 1) for a in atoms))
    if fragment:
        lines += ["", "Fragments", "", "charged " + " ".join(str(a + 1) for a in fragment)]
    return "\n".join(lines) + "\n"


def constraint_lines(groups: list[list[str]]) -> list[str]:
    """The map file's Constraints lines: every group must hold, and a group of several holds when any of them does.
    Plain groups give the plain list (LAMMPS ANDs it by default); with alternatives the logic is written out, one
    constraint per line, "(" before and ")" after a constraint, the operator last (fix bond/react docs, 29Aug2024)."""
    if all(len(g) == 1 for g in groups):
        return [g[0] for g in groups]
    out = []
    for k, g in enumerate(groups):
        for m, c in enumerate(g):
            line = ("(" if len(g) > 1 and m == 0 else "") + c + (")" if len(g) > 1 and m == len(g) - 1 else "")
            if m < len(g) - 1:
                line += " ||"
            elif k < len(groups) - 1:
                line += " &&"
            out.append(line)
    return out


def map_file(st: SiteTemplate, h_max: float | None) -> str:
    cons = [f"distance {h + 1} {p + 1} 0.0 {h_max!r}" for h, p in st.h_pairs] if h_max else []
    groups: list[list[str]] = [[c] for c in cons]
    if st.mapped:
        dist = lambda a, b, lo, hi: f"distance {st.mapped[a] + 1} {st.mapped[b] + 1} {lo!r} {hi!r}"
        groups += [[dist(*c)] for c in st.template.rdef.constraints]
        groups += [[dist(*c) for c in g] for g in st.template.rdef.contact_any]
    cons = constraint_lines(groups)
    lines = [f"MolForge map file for {st.name}", ""]
    if st.edges:
        lines.append(f"{len(st.edges)} edgeIDs")
    lines.append(f"{st.n_atoms} equivalences")
    if cons:
        lines.append(f"{len(cons)} constraints")
    lines += ["", "InitiatorIDs", "", str(st.initiators[0] + 1), str(st.initiators[1] + 1)]
    if st.edges:
        lines += ["", "EdgeIDs", ""] + [str(e + 1) for e in st.edges]
    lines += ["", "Equivalences", ""] + [f"{i + 1} {i + 1}" for i in range(st.n_atoms)]
    if cons:
        lines += ["", "Constraints", ""] + cons
    return "\n".join(lines) + "\n"


def write_templates(sites: list[SiteTemplate], folder: Path, h_max: float | None) -> None:
    for st in sites:
        (folder / f"{st.ident}_pre.mol").write_text(molecule_file(st.pre, f"{st.name}: before", st.fragment),
                                                   encoding="utf-8", newline="\n")
        (folder / f"{st.ident}_post.mol").write_text(molecule_file(st.post, f"{st.name}: after"), encoding="utf-8",
                                                    newline="\n")
        (folder / f"{st.ident}.map").write_text(map_file(st, h_max), encoding="utf-8", newline="\n")


def wall_lines(lines: list[str], cs: CureSettings) -> list[str]:
    """A cure's header made wall-bounded (ADR-0025): ``boundary p p f`` before the data file, the PPPM slab
    correction (an empty region of twice the box height between the periodic images along z), and repulsive
    wall/lj93 at both z faces, counted in the energy so the minimiser sees them."""
    out = []
    for ln in lines:
        if ln.startswith("read_data"):
            out.append("boundary        p p f")
        out.append(ln)
        if ln.startswith("kspace_style"):
            out.append("kspace_modify   slab 3.0")
    w = f"{cs.wall_eps!r} {cs.wall_sigma!r} {cs.wall_cut!r}"
    return out + [f"fix             walls all wall/lj93 zlo EDGE {w} zhi EDGE {w}",
                  "fix_modify      walls energy yes"]


def with_event_log(br: BondReactSettings, lammps_version) -> BondReactSettings:
    """``br`` with ``event_log`` decided for the LAMMPS that runs the cure (a version string or YYYYMMDD) when it is
    left to MolForge (None): on where bond/react has the ``file`` keyword (LAMMPS 10Dec2025 or later)."""
    from dataclasses import replace

    from ..analysis.pipeline.eventlog import supports_event_log
    if br.event_log is not None:
        return br
    return replace(br, event_log=supports_event_log(lammps_version))


def bond_dump_every(cs: CureSettings, br: BondReactSettings) -> int | None:
    """Steps between the cure's full bond dumps, or None when they are off."""
    if br.bond_dump_ps is None:
        return None
    lo, hi = BOND_DUMP_RANGE
    if not lo <= float(br.bond_dump_ps) <= hi:
        raise CureError(f"bond dump interval {br.bond_dump_ps} ps: choose {lo:g} to {hi:g} ps, or turn it off")
    return max(1, int(round(float(br.bond_dump_ps) * 1000.0 / cs.timestep)))


def topology_lines(cs: CureSettings, br: BondReactSettings) -> tuple[list[str], list[str]]:
    """The cure's full bond dump: every bond (atom IDs, type) with its minimum-image vector (``bond/local dx dy
    dz``, x(atom 1) − x(atom 2)), at ``bond_dump_ps``. Every column of a local dump is written as a double, so IDs
    are formatted ``%.0f`` (``%g`` would round IDs from 1,000,000 up). Returns the lines that start it and stop it."""
    every = bond_dump_every(cs, br)
    if every is None:
        return [], []
    start = ["compute         mfbond all property/local batom1 batom2 btype",
             "compute         mfbvec all bond/local dx dy dz",
             f"dump            mfbonds all local {every} {BOND_DUMP_NAME} c_mfbond[1] c_mfbond[2] c_mfbond[3] "
             "c_mfbvec[1] c_mfbvec[2] c_mfbvec[3]",
             'dump_modify     mfbonds format line "%.0f %.0f %.0f %.2f %.2f %.2f"']
    return start, ["undump          mfbonds", "uncompute       mfbvec", "uncompute       mfbond"]


def bond_dump_storage(s: System, cs: CureSettings, br: BondReactSettings) -> dict | None:
    """The projected size of the cure's bond dumps (ADR-0026 §1, stated in the README): bytes per bond line from
    the widths of the IDs and types, frames from the longest cure the settings allow."""
    every = bond_dump_every(cs, br)
    if every is None:
        return None
    n_bonds = len(s.topology["bonds"]["atoms"])
    width = 2 * (len(str(s.n_atoms)) + 1) + len(str(max(len(s.types["bond"]), 1))) + 1 + 3 * 6
    frame = n_bonds * width + 300
    frames = cs.max_steps // every + 1
    return {"every_ps": float(br.bond_dump_ps), "every_steps": every, "bonds": n_bonds,
            "mb_per_frame": frame / 1e6, "frames_max": frames, "mb_max": frame * frames / 1e6}


def cure_script(s: System, sites: list[SiteTemplate], cs: CureSettings, br: BondReactSettings, n_sites: int,
                minimise: bool = True) -> str:
    lines = header(s, "data.in", "ff.params", EXTRA)
    if cs.walls:
        lines = wall_lines(lines, cs)
    for st in sites:
        lines += [f"molecule        {st.ident}_pre {st.ident}_pre.mol", f"molecule        {st.ident}_post {st.ident}_post.mol"]
    lines += ["thermo_style    custom step temp press pe ke etotal density", "thermo_modify   flush yes",
              "thermo          1000"]
    if minimise:
        lines += ["min_style       cg", f"minimize        1e-6 1e-8 {cs.min_iter} {cs.min_iter * 10}", "reset_timestep  0"]
    lines += [f"velocity        all create {cs.T!r} {cs.seed} mom yes rot yes dist gaussian",
              f"timestep        {cs.timestep!r}"]
    if cs.equil_steps:
        # against a surface (ADR-0030 ⚑ b) the uncured resin is equilibrated at P with z coupled only, so the
        # crystal keeps its in-plane cell and the resin settles against it; the cure then runs at that volume
        ens = (f"npt temp {cs.T!r} {cs.T!r} 100.0 z {cs.equil_P!r} {cs.equil_P!r} 1000.0" if cs.equil_z_npt
               else f"npt temp {cs.T!r} {cs.T!r} 100.0 iso {cs.equil_P!r} {cs.equil_P!r} 1000.0" if cs.equil_npt
               else f"nvt temp {cs.T!r} {cs.T!r} 100.0")
        lines += [f"fix             int all {ens}", f"run             {cs.equil_steps}",
                  "unfix           int", "reset_timestep  0"]
    dump_on, dump_off = topology_lines(cs, br)
    lines += dump_on
    log_kw = f" file {EVENT_LOG_NAME}" if br.event_log else ""
    lines.append(f"fix             rxn all bond/react stabilization yes statted {br.xmax!r}{log_kw} &")
    for k, st in enumerate(sites):
        cut = cs.cutoff if cs.cutoff is not None else st.template.rdef.cutoff
        cont = " &" if k < len(sites) - 1 else ""
        lines.append(f"                react {st.ident} all {br.nevery} {st.template.rdef.rmin!r} {cut!r} {st.ident}_pre {st.ident}_post {st.ident}.map "
                     f"prob {br.prob!r} {cs.seed + 7 * (k + 1)} stabilize_steps {br.stabilize_steps} "
                     f"custom_charges charged rescale_charges yes{cont}")
    total = "+".join(f"f_rxn[{k + 1}]" for k in range(len(sites)))
    lines += [f"fix             int statted_REACT nvt temp {cs.T!r} {cs.T!r} 100.0",
              f"variable        reacted equal {total}",
              f"variable        conversion equal v_reacted/{n_sites}",
              "thermo_style    custom step temp press pe density "
              + " ".join(f"f_rxn[{k + 1}]" for k in range(len(sites))) + " v_conversion",
              "thermo_modify   flush yes", "thermo          500",
              f"fix             stop all halt 100 v_conversion >= {cs.target!r} error continue",
              f"run             {cs.max_steps}",
              *dump_off,
              # The cure is over. Sites that reacted in its last steps may still be on the displacement-limited
              # integrator with a stretched new bond: release the reaction fix (the integrator that uses its
              # group first), minimise, and give everything a short NVT before the structure is written.
              "unfix           stop",
              "unfix           int",
              "unfix           rxn",
              "thermo_style    custom step temp press pe ke etotal density",   # f_rxn is gone
              "thermo_modify   flush yes",
              "min_style       cg",
              f"minimize        1e-6 1e-8 {cs.min_iter} {cs.min_iter * 10}",
              f"fix             int all nvt temp {cs.T!r} {cs.T!r} 100.0",
              f"run             {max(br.stabilize_steps * 2, 200)}",
              "write_data      out.data nocoeff nofix", ""]
    return "\n".join(lines)


def _order_entries(templates: list[Template]):
    """(type pair, extended key, order) of every bond a template forms or whose order it changes. The extended key adds
    each atom's other neighbours' types after the reaction, for type pairs that are ambiguous on their own (GAFF2's cc/cd
    are both a furan's aromatic C-C and a maleimide's C=C)."""
    for tp in templates:
        _, forms = tp.rdef.edits()
        pre_o, post_o = tp.rdef.orders()
        changed = [k for k, o in post_o.items() if k in pre_o and pre_o[k] != o and k not in forms]
        if not forms and not changed:
            continue
        g = tp.pre.copy()
        apply_edits(g, tp.rdef, tp.maps)
        nb = adjacency(g)
        pt = tp.post_types
        for key in [*forms, *changed]:
            i, j = tp.maps[key[0]], tp.maps[key[1]]
            yield (tuple(sorted((pt[i], pt[j]))), _ext_key(pt, nb, i, j), float(post_o.get(key, 1.0)))


def _ext_key(types, nb, i: int, j: int) -> tuple:
    side = [(str(types[a]), tuple(sorted(str(types[n]) for n in nb[a] if n != b))) for a, b in ((i, j), (j, i))]
    return tuple(sorted(side))


def _unique(entries) -> dict:
    rules: dict = {}
    clash = set()
    for k, o in entries:
        if k in rules and rules[k] != o:
            clash.add(k)
        rules[k] = o
    return {k: v for k, v in rules.items() if k not in clash}


def order_rules(templates: list[Template]) -> dict[tuple[str, str], float]:
    """{(GAFF type, GAFF type) after the reaction: bond order} for every bond a template forms or whose order it
    changes, from the reaction's SMARTS (``ReactionDef.orders``): an imine's C=N (ce, n2) is 2, the C-C a thiol-ene
    or a Diels-Alder leaves from a C=C is 1. A type pair two templates give different orders is left out here and
    decided by ``order_rules_extended``."""
    return _unique((pair, o) for pair, _, o in _order_entries(templates))


def order_rules_extended(templates: list[Template]) -> dict[tuple, float]:
    """The same keyed by both atoms' types and their other neighbours' types (``_ext_key``): what decides a type pair
    that is ambiguous alone, such as the cc-cd of a retro-Diels-Alder's furan (1.5) and maleimide (2)."""
    return _unique((ext, o) for _, ext, o in _order_entries(templates))


def restore_orders(net: System, box: System, templates: list[Template]) -> int:
    """Bond orders for a network read back from LAMMPS (its data file has none). A bond the box had, between atoms
    whose types did not change, keeps the box's order; a new bond, or one whose atoms changed type, takes the order
    its reaction states for the new type pair (``order_rules``), or for the pair and the atoms' neighbours when the
    pair alone is ambiguous (``order_rules_extended``), else 1. Atoms are in the box's order. Returns the number of
    bonds that took a reaction's order."""
    box_o = {frozenset((int(i), int(j))): float(o)
             for (i, j), o in zip(box.topology["bonds"]["atoms"], box.topology["bonds"]["order"])}
    t0 = [str(x) for x in box.atoms["gaff_type"]] if "gaff_type" in box.atoms else None
    t1 = [str(x) for x in net.atoms["gaff_type"]]
    rules = order_rules(templates)
    ext = order_rules_extended(templates)
    nb = adjacency(net) if ext else None
    b = net.topology["bonds"]
    orders = np.ones(len(b["atoms"]), np.float32)
    took = 0
    for k, (i, j) in enumerate(b["atoms"]):
        i, j = int(i), int(j)
        o = box_o.get(frozenset((i, j)))
        changed = o is None or t0 is None or t0[i] != t1[i] or t0[j] != t1[j]
        if changed:
            r = rules.get(tuple(sorted((t1[i], t1[j]))))
            if r is None and ext:
                r = ext.get(_ext_key(t1, nb, i, j))
            if r is not None:
                o = r
                took += 1
        orders[k] = 1.0 if o is None else o
    b["order"] = orders
    return took


def precursor_units(box: System) -> np.ndarray:
    """The precursor molecule of each atom of the system a cure (or an exchange) started from: its ``unit`` column
    when it already has one (a cured network), else its molecule IDs (a packed mixture)."""
    if "unit" in box.atoms:
        return np.asarray(box.atoms["unit"], np.int64).copy()
    return np.asarray(box.atoms["mol"] if "mol" in box.atoms else box.molecule_ids(), np.int64).copy()


def read_network(box: System, data_file: Path, ff: NetworkFF,
                 templates: list[Template] | None = None) -> tuple[System, dict]:
    """The cured network from the data file LAMMPS wrote: atom types (by label), charges, bonds and
    positions. Angles, dihedrals and impropers are rebuilt here from the bonds with the fixed type set,
    and compared with what ``fix bond/react`` wrote (the returned report). Bond orders, which the data file does not
    carry, come from the box and, with ``templates``, from the reactions (``restore_orders``)."""
    r = read_data(data_file)
    if r.n_atoms != box.n_atoms:
        raise CureError(f"{data_file.name} has {r.n_atoms} atoms, the mixture had {box.n_atoms}")
    labels = [ff.types["atom"][int(t)].label for t in r.atoms["type"]]
    s = System(box.name)
    s.add_atoms(box.atoms["element"], r.atoms["position"], gaff_type=np.array(labels, dtype=object),
                charge=r.atoms["charge"])
    for col in ("image", "velocity"):
        if col in r.atoms:
            s.atoms[col] = r.atoms[col]
    s.add_bonds(r.topology["bonds"]["atoms"])
    n_orders = restore_orders(s, box, templates or [])
    s.cell = r.cell
    s.meta.update({k: v for k, v in box.meta.items() if k in ("styles", "styles_source", "forcefield", "units",
                                                              "mixture", "charges", "interface", "nonbonded",
                                                              "silanols", "forcefields", "surface")})
    s.meta["bond_orders_from_reactions"] = n_orders
    ff.retype(s)
    s.atoms["mol"] = s.molecule_ids()
    s.atoms["unit"] = precursor_units(box)
    report = {}
    for kind, _, tk in _TOPO:
        def keyset(sysm):
            t = sysm.topology[kind]
            lab = [sysm.types[tk][int(x)].label for x in t["type"]]
            if kind == "impropers":       # centre atom first, the other three in any order
                return sorted((lb, int(a[0]), *sorted(int(x) for x in a[1:])) for lb, a in zip(lab, t["atoms"]))
            return sorted((lb, *min(tuple(int(x) for x in a), tuple(int(x) for x in a[::-1])))
                          for lb, a in zip(lab, t["atoms"]))
        a, b = keyset(r), keyset(s)
        report[kind] = {"lammps": len(a), "rebuilt": len(b), "identical": a == b, "ok": a == b}
        if kind == "impropers" and a != b:
            # GAFF impropers (cvff, central atom 3rd) order their outer atoms by type, then by atom index when
            # two outer atoms have the same type (as tleap does). A template has its own local numbering, so at
            # such a site LAMMPS can write the two tied outer atoms the other way round. The central atom stays in
            # position 3, the atoms and parameters are the same, but it is not the same term: cvff's angle is
            # between the planes (1,2,3) and (2,3,4), so swapping atoms 1 and 2 measures another angle when the
            # centre is not flat (0.049 kcal/mol over 22 such terms in a cured DGEBA + aminophenyl disulfide box,
            # computed term by term and by LAMMPS; docs/phase3b.md). MolForge keeps the rebuilt order.
            def loose(sysm):
                t = sysm.topology["impropers"]
                lab = [sysm.types["improper"][int(x)].label for x in t["type"]]
                return sorted((lb, int(x[2]), *sorted((int(x[0]), int(x[1]), int(x[3])))) for lb, x in zip(lab, t["atoms"]))
            same = loose(r) == loose(s)
            report[kind].update({"ok": same, "same_up_to_outer_order": same,
                                 "order_differences": sum((Counter(a) - Counter(b)).values()) if same else None})
    return s, report


def cure_bond_react(box: System, templates: list[Template], seed_molecules: list[System], ff: NetworkFF,
                    workdir: str | Path, settings: CureSettings | None = None,
                    br: BondReactSettings | None = None, log: Callable[[str], None] | None = None) -> CureResult:
    cs, br = settings or CureSettings(), br or BondReactSettings()
    br = with_event_log(br, engine.version_string())
    wd = Path(workdir)
    say = log or (lambda m: None)
    _, sites, notes = write_cure_job(box, templates, seed_molecules, ff, wd, cs, br)
    t0 = time.time()
    r = engine.run(wd, "in.cure", accel=cs.accel, threads=cs.threads)
    if r.returncode != 0 or r.errors or not (wd / "out.data").exists():
        raise CureError(f"LAMMPS failed in {wd}: {r.errors[:3] or 'exit ' + str(r.returncode)}")
    out = read_cure(box, templates, ff, wd, r.parser, cs, [st.name for st in sites], notes)
    out.lammps_wall_s = r.wall_s
    out.wall_s = time.time() - t0
    say(f"bond/react: {out.md_steps * cs.timestep / 1000:.0f} ps, conversion {out.conversion:.3f}, "
        f"{out.wall_s:.0f} s")
    (wd / "cure.json").write_text(json.dumps({"settings": asdict(cs), "bond_react": asdict(br),
                                              "topology_check": out.topology_check, **out.to_dict()}, indent=1),
                                  encoding="utf-8")
    return out


def write_cure_job(box: System, templates: list[Template], seed_molecules: list[System], ff: NetworkFF,
                   folder: str | Path, settings: CureSettings | None = None, br: BondReactSettings | None = None,
                   input_name: str = "in.cure") -> tuple[dict[str, Path], list[SiteTemplate], list[str]]:
    """Write every input of a bond/react cure into ``folder``: data file, parameters, molecule templates,
    map files and the input script. Returns ({file name: path}, the site templates, notes). The same files
    run here (``cure_bond_react``) or on a cluster as a job bundle."""
    cs, br = settings or CureSettings(), br or BondReactSettings()
    wd = Path(folder)
    wd.mkdir(parents=True, exist_ok=True)
    n_sites = limiting_sites(box, templates)
    sites = site_templates(templates, seed_molecules, ff)
    notes = check_unambiguous(sites)
    write_data(box, wd / "data.in", "full")
    write_params(box, wd / "ff.params")
    write_templates(sites, wd, br.h_max)
    (wd / input_name).write_text(cure_script(box, sites, cs, br, n_sites), encoding="utf-8", newline="\n")
    names = ["data.in", "ff.params", input_name]
    for st in sites:
        names += [f"{st.ident}_pre.mol", f"{st.ident}_post.mol", f"{st.ident}.map"]
    return {n: wd / n for n in names}, sites, notes


def read_cure(box: System, templates: list[Template], ff: NetworkFF, folder: str | Path, parser,
              settings: CureSettings | None = None, names: list[str] | None = None,
              notes: list[str] | None = None) -> CureResult:
    """The result of a bond/react cure from its folder (``out.data``) and its parsed log: the network, the
    conversion history and the topology check. ``folder`` may be a job's results copied back from a cluster."""
    cs = settings or CureSettings()
    wd = Path(folder)
    if not (wd / "out.data").exists():
        status = (wd / ".molforge_status").read_text(encoding="utf-8", errors="replace").strip() \
            if (wd / ".molforge_status").exists() else ""
        if status == "running":
            raise CureError(f"{wd} has no out.data yet: the job was still running when it was fetched. Fetch it "
                            "again once it has ended, then import it")
        raise CureError(f"{wd} has no out.data: the cure did not finish"
                        + (f" (job status: {status})" if status else "") + "; see log.lammps there")
    n_sites = limiting_sites(box, templates)
    names = names or [t.rdef.name for t in templates]
    sites = names
    s, report = read_network(box, wd / "out.data", ff, templates)
    out = CureResult(s, engine="bond/react", workdir=wd, lammps_runs=1, notes=list(notes or []))
    out.topology_check = report
    blocks = [b for b in parser.blocks if "v_conversion" in b.columns]
    if blocks:
        cols = blocks[0].columns
        arr = np.vstack([b.array() for b in blocks])       # the cure run and the short run after it
        step = arr[:, cols.index("Step")]
        counts = np.column_stack([arr[:, cols.index(f"f_rxn[{k + 1}]")] for k in range(len(sites))])
        for st_, row in zip(step, counts):
            out.history.append({"step": int(st_), "time_ps": float(st_) * cs.timestep / 1000.0,
                                "reactions": int(row.sum()), "conversion": round(float(row.sum()) / n_sites, 4)})
        out.reactions = {n: int(c) for n, c in zip(names, counts[-1])}
        out.md_steps = int(step[-1]) + cs.equil_steps
        out.conversion = float(counts[-1].sum()) / n_sites
    dq = s.net_charge() - box.net_charge()
    if abs(dq) > 1e-4:
        out.notes.append(f"net charge changed by {dq:+.2e} e")
    kept: dict = {}
    out.charge_check = check_charges(box, s, templates, keep=kept)
    lammps_total = sum(out.reactions.values()) if out.reactions else None
    # the reactions in the network itself: the thermo line before fix halt can be up to one print interval old
    if out.charge_check["reactions"]:
        out.reactions = {n: int(out.charge_check["reactions"].get(n, 0)) for n in names}
        out.conversion = sum(out.reactions.values()) / n_sites
    dev = out.charge_check["replay_max_dev"]
    rp = kept.get("replay")
    replayed_all = (rp is not None and not any("did not match" in n for n in rp.notes)
                    and (lammps_total is None or sum(out.charge_check["reactions"].values()) >= lammps_total))
    if dev > CHARGE_TOL and replayed_all and abs(rp.system.net_charge() - s.net_charge()) < 1e-6:
        # a template fired on a site in another state than its own (bond/react sees only the template): the topology
        # is right, but the charges came from the wrong product model. The network takes the re-applied ones
        n_off = int(np.sum(np.abs(rp.system.atoms["charge"] - s.atoms["charge"]) > CHARGE_TOL))
        s.atoms["charge"] = np.asarray(rp.system.atoms["charge"], float).copy()
        out.charge_check = charge_report(box, s, rp.events) | {
            "replay_max_dev": 0.0, "replay_notes": rp.notes, "reactions": out.charge_check["reactions"],
            "lammps_max_dev": dev, "recharged_atoms": n_off}
        out.notes.append(f"LAMMPS's charges differed from the template scheme at {n_off} atoms (up to {dev:.2e} e: a "
                         "template matched a site in another state than its own); the network takes the charges of "
                         "the reactions re-applied here, which reproduce every reaction")
    elif dev > CHARGE_TOL:
        out.notes.append(f"LAMMPS's charges differ from the template scheme by up to {dev:.2e} e")
    out.notes += shift_notes(out.charge_check)
    return out


CHARGE_TOL = 1e-4      # e: LAMMPS's charges vs the scheme re-applied here (data files keep about 6 digits)


def check_charges(box: System, net: System, templates: list[Template], keep: dict | None = None) -> dict:
    """The charge offsets ``fix bond/react`` applied (LAMMPS does not report them): the reactions of the
    network are re-applied to the box with the loop's ``Reactor`` (``reaction.replay``), and its charges are
    compared with LAMMPS's atom by atom."""
    rp = replay(box, net, templates, reference=net.atoms["charge"])
    if keep is not None:
        keep["replay"] = rp
    rep = charge_report(box, net, rp.events)
    rep["replay_max_dev"] = float(rp.max_dev or 0.0)
    rep["replay_notes"] = rp.notes
    counts: dict[str, int] = {}
    for e in rp.events:
        counts[e.reaction] = counts.get(e.reaction, 0) + 1
    rep["reactions"] = counts
    return rep
