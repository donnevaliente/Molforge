"""Backmapping (ADR-0054 §4): the extended chain's topology, and fragments placed back on their own beads."""
from __future__ import annotations

import numpy as np
import pytest

from molforge.core.cg import backmap as bm
from molforge.core.cg.mapping import BUILT_IN, map_atoms
from molforge.core.model.system import Cell, System

# -CH2-C(CH3)=CH-CH2- : C0 C1 C2(methyl) C3 C4, then H: 2 on C0, 3 on C2, 1 on C3, 2 on C4
UNIT_EL = [6, 6, 6, 6, 6] + [1] * 8
UNIT_B = [(0, 1), (1, 2), (1, 3), (3, 4), (0, 5), (0, 6), (2, 7), (2, 8), (2, 9), (3, 10), (4, 11), (4, 12)]
UNIT_T = [1, 2, 1, 2, 1, 3, 3, 3, 3, 3, 4, 3, 3]          # atom types by role (c3 c2 c3 c2 c3, hc …, ha)


def _system(units: int, mols: int = 1, charges=None, seed: int = 0) -> System:
    """``mols`` capped polyisoprene chains (an extra H on each end carbon), typed by role, with angles and
    dihedrals perceived and typed by their atom-type tuples."""
    rng = np.random.default_rng(seed)
    s = System("pi")
    el, ty, bonds, mol, q = [], [], [], [], []
    for m in range(mols):
        base = len(el)
        n0 = 13
        for k in range(units):
            off = base + sum(14 if (u == 0 or u == units - 1) else 13 for u in range(k))
            el += UNIT_EL
            ty += UNIT_T
            q += list(charges if charges is not None else [0.0] * 13)
            bonds += [(i + off, j + off) for i, j in UNIT_B]
            if k:
                prev = off - (14 if k - 1 == 0 else 13)
                bonds.append((prev + 4, off + 0))
            if k == 0 or k == units - 1:            # the cap H, last atom of an end unit
                el.append(1)
                ty.append(3)
                q.append(0.0)
                bonds.append((off + (0 if k == 0 else 4), off + n0))
        mol += [m + 1] * (len(el) - base)
    pos = np.cumsum(rng.normal(0, 0.6, (len(el), 3)), axis=0)
    s.add_atoms(el, pos, type=np.array(ty) - 1, charge=np.array(q, float), mol=np.array(mol))
    s.add_bonds(np.array(bonds))
    s.perceive_topology()
    t = s.atoms["type"]
    keys: dict = {}
    for kind in ("bonds", "angles", "dihedrals"):
        rows = s.topology[kind]["atoms"]
        lab = []
        for r in rows:
            tt = tuple(int(v) for v in t[r])
            tt = min(tt, tt[::-1])
            lab.append(keys.setdefault((kind, tt), len([k for k in keys if k[0] == kind])))
        s.topology[kind]["type"] = np.array(lab, np.int32)
    s.meta["term_keys"] = keys
    s.cell = Cell.orthorhombic(200.0, 200.0, 200.0)
    return s


def _labelled(kind, rows, types, keys):
    inv = {v: k[1] for k, v in keys.items() if k[0] == kind}
    out = set()
    for r, t in zip(rows, types):
        r = tuple(int(v) for v in r)
        out.add((min(r, r[::-1]), inv[int(t)]))
    return out


def _beads(s):
    return map_atoms(BUILT_IN["polyisoprene-1"], s.elements, s.topology["bonds"]["atoms"], s.atoms["mol"])


def test_extended_chain_has_the_topology_of_a_chain_built_at_that_length():
    src = _system(8)
    tpl = bm.chain_template(src, _beads(src))
    assert tpl.n_units == 8 and tpl.interior == 4
    for units in (8, 5, 23):
        ch = bm.extend(tpl, units)
        ref = _system(units)
        assert (ch.element == ref.elements).all()
        assert (ch.type == ref.atoms["type"]).all()
        keys = src.meta["term_keys"]
        for kind in ("bonds", "angles", "dihedrals"):
            got = _labelled(kind, *ch.topology[kind], keys)
            want = _labelled(kind, ref.topology[kind]["atoms"], ref.topology[kind]["type"], ref.meta["term_keys"])
            assert got == want, kind
        assert abs(ch.charge.sum()) < 1e-9


def test_a_charged_interior_unit_keeps_the_chain_charge():
    q = np.linspace(-0.2, 0.25, 13)                          # interior unit charge +0.175
    src = _system(8, charges=q)
    tpl = bm.chain_template(src, _beads(src))
    ch = bm.extend(tpl, 30)
    assert ch.charge.sum() == pytest.approx(src.atoms["charge"].sum(), abs=1e-9)
    assert ch.charge_shift != 0


def test_unlike_interior_units_are_refused():
    src = _system(8)
    t = src.atoms["type"].copy()
    t[13 * 3 + 1 + 5] = 0                                    # one H of unit 3 retyped
    src.atoms["type"] = t
    with pytest.raises(bm.BackmapError, match="interior units differ"):
        bm.chain_template(src, _beads(src))


class _Frame:
    def __init__(self, x, L):
        self.positions = x
        self.cell = Cell.orthorhombic(*L)


class _Src:
    def __init__(self, frames):
        self.frames = frames

    def __len__(self):
        return len(self.frames)

    def frame(self, i):
        return self.frames[i]


def test_fragments_placed_on_their_own_beads_give_back_the_atoms():
    s = _system(12, mols=2, seed=3)
    b = _beads(s)
    m = s.masses()
    L = np.array([30.0, 30.0, 30.0])
    x = s.positions.copy()
    src = _Src([_Frame(np.mod(x, L), L)])                     # wrapped, as a dump is
    lib = bm.library(src, s, b, m, "mass", [0], say=lambda *_: None)
    assert lib.count == 24
    from molforge.core.cg.mapping import bead_positions
    xb = bead_positions(b, x, m)                              # unwrapped beads of the same frame
    rng = np.random.default_rng(0)
    for mol in (1, 2):
        cb = [k for k in range(b.n) if b.mol[k] == mol]
        order = bm._chain_order(b, cb)
        placed = bm.place(lib, xb[order], rng, nearest=1)
        for u, k in enumerate(order):
            np.testing.assert_allclose(placed[u], x[np.sort(b.atoms[k])], atol=1e-8)


def test_relax_input_switches_from_bonded_only_to_soft_core_to_the_production_force_field(tmp_path):
    import json
    (tmp_path / "backmap.json").write_text(json.dumps({"settings": {
        "bond_style": "harmonic", "angle_style": "harmonic", "dihedral_style": "fourier",
        "pair_style": "lj/cut/coul/long 10.0", "pair_modify": "mix arithmetic tail yes",
        "special_bonds": "amber", "kspace_style": "pppm 1.0e-4", "params": "nr.params"}}), encoding="utf-8")
    (tmp_path / "ff.params").write_text("pair_coeff 1 1 0.02 2.6  # hc\nbond_coeff 1 300 1.5\n", encoding="utf-8")
    txt = bm.write_relax(tmp_path).read_text(encoding="utf-8")
    keys = ("pair_style      zero", "include         ff_bonded.params", "minimize",
                                    "lj/cut/coul/cut/soft 2 0.5 10.0 10", "include         ff_soft.params",
                                    "fix             lam", "pair_style      lj/cut/coul/long 10",
                                    "pair_modify     mix arithmetic tail yes", "include         ff.params",
                                    "minimize", "unfix           hold", "spring/self 1\n", "spring/self 0.1\n",
                                    "fix             int all npt")
    at = 0
    for k in keys:                                  # each in turn, after the one before
        at = txt.index(k, at) + 1
    assert "pair_coeff 1 1 0.02 2.6 0.0" in (tmp_path / "ff_soft.params").read_text(encoding="utf-8")
    assert "pair_coeff" not in (tmp_path / "ff_bonded.params").read_text(encoding="utf-8")
    (tmp_path / "ff.params").write_text("pair_coeff 1 1 0.02 2.6 9.0\n", encoding="utf-8")
    with pytest.raises(bm.BackmapError, match="eps sigma"):
        bm.write_relax(tmp_path)


# polystyrene, two beads per unit (backbone CH2–CH, phenyl): C0 C1, ring C2..C7, then H: 2 on C0, 1 on C1, 1 on C3..C7
PS_EL = [6] * 8 + [1] * 8
PS_B = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 2),
        (0, 8), (0, 9), (1, 10), (3, 11), (4, 12), (5, 13), (6, 14), (7, 15)]
PS_T = [1, 2, 3, 4, 4, 4, 4, 4, 5, 5, 5, 6, 6, 6, 6, 6]


def _ps_system(units: int, mols: int = 1, seed: int = 0) -> System:
    """``mols`` polystyrene chains (CH3 head, CH2–phenyl tail: one extra H on each end unit), typed by role."""
    rng = np.random.default_rng(seed)
    s = System("ps")
    el, ty, bonds, mol = [], [], [], []
    for m in range(mols):
        base = len(el)
        offs = []
        for k in range(units):
            off = len(el)
            offs.append(off)
            el += PS_EL
            ty += PS_T
            bonds += [(i + off, j + off) for i, j in PS_B]
            if k:
                bonds.append((offs[k - 1] + 1, off + 0))
            if k == 0 or k == units - 1:
                el.append(1)
                ty.append(5)
                bonds.append((off + (0 if k == 0 else 1), len(el) - 1))
        mol += [m + 1] * (len(el) - base)
    pos = np.cumsum(rng.normal(0, 0.6, (len(el), 3)), axis=0)
    s.add_atoms(el, pos, type=np.array(ty) - 1, charge=np.zeros(len(el)), mol=np.array(mol))
    s.add_bonds(np.array(bonds))
    s.perceive_topology()
    t = s.atoms["type"]
    keys: dict = {}
    for kind in ("bonds", "angles", "dihedrals"):
        lab = []
        for r in s.topology[kind]["atoms"]:
            tt = tuple(int(v) for v in t[r])
            tt = min(tt, tt[::-1])
            lab.append(keys.setdefault((kind, tt), len([k for k in keys if k[0] == kind])))
        s.topology[kind]["type"] = np.array(lab, np.int32)
    s.meta["term_keys"] = keys
    s.cell = Cell.orthorhombic(200.0, 200.0, 200.0)
    return s


def _ps_beads(s):
    return map_atoms(BUILT_IN["polystyrene-2"], s.elements, s.topology["bonds"]["atoms"], s.atoms["mol"])


def test_two_bead_units_extend_to_the_topology_of_a_chain_built_at_that_length():
    src = _ps_system(8)
    b = _ps_beads(src)
    assert b.n == 16 and b.types[:2] == ["A", "B"]
    with pytest.raises(bm.BackmapError, match="same beads"):
        bm.chain_template(src, b)                            # one bead per unit: A and B alternate
    tpl = bm.chain_template(src, b, per=2)
    assert tpl.n_units == 8
    for units in (8, 5, 17):
        ch = bm.extend(tpl, units)
        ref = _ps_system(units)
        assert (ch.element == ref.elements).all() and (ch.type == ref.atoms["type"]).all()
        for kind in ("bonds", "angles", "dihedrals"):
            got = _labelled(kind, *ch.topology[kind], src.meta["term_keys"])
            want = _labelled(kind, ref.topology[kind]["atoms"], ref.topology[kind]["type"], ref.meta["term_keys"])
            assert got == want, kind


def test_two_bead_fragments_placed_on_their_own_beads_give_back_the_atoms():
    s = _ps_system(10, mols=2, seed=5)
    b = _ps_beads(s)
    m = s.masses()
    L = np.array([30.0, 30.0, 30.0])
    x = s.positions.copy()
    lib = bm.library(_Src([_Frame(np.mod(x, L), L)]), s, b, m, "mass", [0], per=2, bb=0, say=lambda *_: None)
    assert lib.count == 20 and lib.feats["mid"].shape[1] == 6          # 3 backbone + 3 for the phenyl bead
    from molforge.core.cg.mapping import bead_positions
    xb = bead_positions(b, x, m)
    rng = np.random.default_rng(0)
    for mol in (1, 2):
        cb = [k for k in range(b.n) if b.mol[k] == mol]
        order = bm._chain_order(b, cb, 2)
        rows = (np.asarray(order)[:, None] * 2 + np.arange(2)).ravel()
        placed = bm.place(lib, xb[rows], rng, nearest=1, per=2, bb=0)
        for r, u in enumerate(order):
            np.testing.assert_allclose(placed[r], x[bm._unit_atoms(b, u, 2)], atol=1e-8)
