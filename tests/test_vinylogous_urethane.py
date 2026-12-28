"""Phase 3b.3: vinylogous urethane transamination as a software check (user, 2026-11-24). The acetoacetate-amine
condensation (water removed; the C-C between the carbonyls becomes the C=C; a hydrogen that moves from an atom that is
not an initiator), transamination, the model recipe, and the whole chain on a small network
(scripts/vinylogous_urethane_check.py)."""
from __future__ import annotations

import pytest

from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.react import reaction as rx
from molforge.core.react import recipes as rc
from molforge.core.react.reaction import concat


def test_vu_reactions_their_bond_orders_and_sources():
    c, x = rx.ACETOACETATE_AMINE, rx.VU_TRANSAMINATION
    assert c.kind == "cure" and x.kind == "exchange" and c.initiators == (1, 3) and x.initiators == (1, 2)
    assert c.edits() == ([(1, 2), (3, 4), (5, 6)], [(1, 3), (2, 4), (4, 6)])
    assert c.orders() == ({(3, 4): 2.0, (3, 5): 1.0}, {(1, 3): 1.0, (3, 5): 2.0})        # C-C -> C=C
    assert [h[:2] for h in c.h_moves] == [(2, 4), (6, 4)]          # one H from the N, one from the CH2
    assert x.edits() == ([(1, 4), (2, 3)], [(1, 2), (3, 4)]) and x.h_moves[0][:2] == (4, 3)
    for r in (c, x):
        assert "Adv. Funct. Mater. 2015, 25, 2451-2457" in r.citation
        assert rc.rdef_from_dict(rc.rdef_to_dict(r)) == r and rx.REACTIONS[r.name] is r
    assert sorted(rc.exchange_products(c, ["CN", "CC(=O)CC(=O)OC"])) == ["CNC(C)=CC(=O)OC", "O"]
    with pytest.raises(rc.RecipeError, match="does not apply"):               # a plain ketone is not an acetoacetate
        rc.exchange_products(c, ["CN", "CC(=O)CC"])


def test_the_condensation_makes_the_c_c_double():
    s = concat([from_smiles("CN", "methylamine"), from_smiles("CC(=O)CC(=O)OC", "aa")], "pair")
    at = rx.match_reactants(rx.ACETOACETATE_AMINE, [from_smiles("CN", "a"), from_smiles("CC(=O)CC(=O)OC", "b")])
    rx.apply_edits(s, rx.ACETOACETATE_AMINE, at)
    b = s.topology["bonds"]
    order = {frozenset((int(i), int(j))): float(o) for (i, j), o in zip(b["atoms"], b["order"])}
    assert order[frozenset((at[3], at[5]))] == 2.0 and order[frozenset((at[1], at[3]))] == 1.0
    assert frozenset((at[3], at[4])) not in order and frozenset((at[4], at[6])) in order     # O left with two H


def test_the_recipe():
    r = rc.acetoacetate_amine_vu()
    assert r.monomers == {"acetoacetate": rc.HD_BISACETOACETATE, "amine": rc.TRIAMINE} and r.byproducts == ["O"]
    assert r.steps[0][2] == ["adduct1", "water"] and r.molecules["water"] == "O"
    assert r.exchanges[0][0] is rx.VU_TRANSAMINATION and r.exchanges[0][2] == ["amine", "adduct1"]   # degenerate
    assert rc.recipe_from_dict(rc.recipe_to_dict(r)).byproducts == ["O"]
    with pytest.raises(rc.RecipeError, match="no acetoacetate"):
        rc.acetoacetate_amine_vu(acetoacetate="CCC(=O)OCC")
    with pytest.raises(rc.RecipeError, match="no primary amine"):
        rc.acetoacetate_amine_vu(amine="CN(C)C")


@pytest.mark.amber
def test_the_templates_types_and_order_rules():
    from molforge.core.react import bondreact as br
    prep = rc.prepare(rc.acetoacetate_amine_vu(), "gasteiger")
    tp = prep.templates[0]
    assert [(tp.pre_types[tp.maps[k]], tp.post_types[tp.maps[k]]) for k in (1, 3, 4, 5)] == \
        [("n8", "nu"), ("c", "c2"), ("o", "oh"), ("c3", "ce")]
    assert br.order_rules(prep.templates + prep.exchange_templates) == \
        {("c2", "nu"): 1.0, ("ho", "oh"): 1.0, ("c2", "ce"): 2.0, ("hn", "n8"): 1.0}
    xt = prep.exchange_templates[0]
    assert [(xt.pre_types[xt.maps[k]], xt.post_types[xt.maps[k]]) for k in (1, 3)] == [("n8", "nu"), ("nu", "n8")]
    assert not prep.ff.refit_terms


@pytest.mark.bond_react
@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
@pytest.mark.slow
def test_cure_exchange_conservation_and_the_rate_protocol_on_a_small_network(tmp_path, monkeypatch):
    from molforge.core.react import exchange as xc
    # a bookkeeping check, not a physical hold: probability 1 with the re-fire limit lifted for this test only
    monkeypatch.setattr(xc, "REFIRE_FACTOR", 0.01)
    from scripts.vinylogous_urethane_check import run
    out = run(tmp_path, exchange_steps=10000, cure_steps=40000, threads=2, log=lambda m: None, prob=1.0)
    cu = out["cure"]
    n = cu["reactions"]["acetoacetate-amine"]
    assert cu["conversion"] > 0.5 and cu["free_amine_N"] > 0 and cu["water_left"] == 0
    assert cu["byproducts_removed"]["O"] == n == cu["vu_C=C_bonds"] == cu["vu_N"]     # one water and one C=C each
    assert cu["C=O_bonds"] == 12 + (12 - n)                    # 12 ester C=O kept, the unreacted ketones' C=O too
    x = out["exchange"]
    assert x["events"] > 0 and x["topology_check_ok"] and x["checks_agree"]
    assert x["engine_conservation"]["conserved"] and x["file_conservation"]["conserved"]
    assert out["rate_protocol"]["smoke"]["passed"] and out["passed"]
