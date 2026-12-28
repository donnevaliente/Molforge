"""Tangled structures (build.tangles): a bond through a ring, a stretched bond, and the builders' retry."""
from __future__ import annotations

import numpy as np
import pytest

from molforge.core.build import tangles
from molforge.core.model.system import Cell


def _benzene_and_bond(offset):
    """A flat C6 ring (1.40 Å) in the xy plane and a C-C bond along z at ``offset`` from the ring's centre."""
    ang = np.arange(6) * np.pi / 3
    ring = np.c_[1.4 * np.cos(ang), 1.4 * np.sin(ang), np.zeros(6)]
    bond = np.array([[offset, 0.0, -0.77], [offset, 0.0, 0.77]])
    x = np.vstack([ring, bond])
    bonds = [(k, (k + 1) % 6) for k in range(6)] + [(6, 7)]
    return x, bonds, [6] * 8


def test_a_bond_through_a_ring_is_found():
    x, b, z = _benzene_and_bond(0.2)
    t = tangles.find(x, b, z)
    assert t and len(t.pierced) == 1 and not t.stretched
    assert t.pierced[0][1] == (6, 7)
    assert "through the ring" in t.describe()


def test_a_bond_beside_a_ring_is_not():
    x, b, z = _benzene_and_bond(3.0)
    assert not tangles.find(x, b, z)


def test_a_stretched_bond_is_found_and_a_normal_one_is_not():
    x = np.array([[0, 0, 0], [1.54, 0, 0], [5, 0, 0], [7.2, 0, 0]], float)
    t = tangles.find(x, [(0, 1), (2, 3)], [6, 6, 6, 6])
    assert [(i, j) for i, j, _ in t.stretched] == [(2, 3)]


def test_a_bond_across_the_periodic_boundary_is_not_stretched():
    x = np.array([[0.3, 5, 5], [9.2, 5, 5]], float)           # 1.1 Å apart through the x face of a 10 Å box
    assert not tangles.find(x, [(0, 1)], [6, 1], box=[10.0, 10.0, 10.0])
    assert not tangles.find(x, [(0, 1)], [6, 1], box=Cell.orthorhombic(10, 10, 10))
    assert tangles.find(x, [(0, 1)], [6, 1]).stretched           # without the box it is 8.9 Å


def test_a_non_orthogonal_cell_and_a_slab_use_their_own_image():
    m = np.array([[10.0, 0, 0], [3.0, 10.0, 0], [0, 0, 10.0]])
    x = np.array([[0.3, 5, 5], [9.2, 5, 5]], float)
    assert not tangles.find(x, [(0, 1)], [6, 1], box=Cell(m, np.zeros(3)))
    slab = Cell(np.diag([10.0, 10.0, 30.0]), np.zeros(3), (True, True, False))
    assert not tangles.find(x, [(0, 1)], [6, 1], box=slab)
    xz = np.array([[5, 5, 0.3], [5, 5, 29.2]], float)          # the open direction: no image
    assert tangles.find(xz, [(0, 1)], [6, 1], box=slab).stretched


def test_a_threaded_ring_in_a_periodic_box_is_found_across_the_boundary():
    x, b, z = _benzene_and_bond(0.2)
    x = (x + np.array([9.5, 5.0, 5.0])) % 10.0                 # the ring straddles the x face
    assert len(tangles.find(x, b, z, box=[10.0, 10.0, 10.0]).pierced) == 1


def _ps(n):
    from molforge.core.build import copolymer as cp
    return cp.CopolymerSpec.from_dict({"monomers": {"S": "[*:1]CC([*:2])c1ccccc1"},
                                       "backbone": {"architecture": "pattern", "monomers": ["S"], "n": n,
                                                    "pattern": ["S"]},
                                       "chains": 10, "head_cap": "[*][H]", "tail_cap": "[*][H]",
                                       "tacticity": "atactic", "seed": 61453, "name": "ps", "graft": None})


def test_the_copolymer_builder_embeds_a_tangled_chain_again(monkeypatch):
    """The first embedding is tangled here on purpose (its last atom pulled 8 Å away): no seed is sure to tangle, and
    the one that did (2026-12-24) stopped doing so when long chains came to be embedded in segments."""
    from molforge.core.build import copolymer as cp
    once, calls = cp._build_chain_once, []

    def first_tangled(spec, seq, sides, seed, name, optimise=True, embed_seed=None):
        ch = once(spec, seq, sides, seed, name, optimise, embed_seed=embed_seed)
        calls.append((seed, embed_seed))
        if len(calls) == 1:
            ch.system.positions[-1] += 8.0
            assert tangles.find_in_system(ch.system).stretched
        return ch

    monkeypatch.setattr(cp, "_build_chain_once", first_tangled)
    ch = cp.build_chain(_ps(3), ["S"] * 3, [], 70534, "ps_010")
    assert not tangles.find_in_system(ch.system)
    assert [s for s, _ in calls] == [70534, 70534]                       # the tacticity keeps the seed given
    assert calls[0][1] == 70534 != calls[1][1]                           # the embedding does not
    assert ch.system.meta["copolymer"]["embedding_seed"] == calls[1][1]
    assert ch.system.meta["copolymer"]["seed"] == 70534
    assert any("embedded again" in n for n in ch.notes)


def test_the_copolymer_builder_gives_up_when_every_embedding_is_tangled(monkeypatch):
    from molforge.core.build import copolymer as cp
    monkeypatch.setattr(tangles, "find_in_system", lambda s: tangles.Tangles([], [(0, 1, 9.0)]))
    with pytest.raises(cp.CopolymerError, match="came out tangled"):
        cp.build_chain(_ps(2), ["S"] * 2, [], 1, "ps_001")


@pytest.mark.slow
def test_the_chain_that_used_to_tangle_comes_out_clean():
    """PS chain 10 of the χ example: its seed threaded two phenyl rings (found 2026-12-24)."""
    from molforge.core.build import copolymer as cp
    ch = cp.build_chain(_ps(30), ["S"] * 30, [], 70534, "ps_010")
    assert not tangles.find_in_system(ch.system)
    assert ch.system.meta["copolymer"]["seed"] == 70534
