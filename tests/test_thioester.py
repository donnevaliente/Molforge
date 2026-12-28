"""Phase 3b.3: thiol-thioester exchange as a software check (user, 2026-11-24). The thiol-ene cure (a kept C=C becomes
single), thiol-thioester exchange, the model recipe, a template built at the right site of a monomer with two different
vinyl ends, and the whole chain on a small network (scripts/thioester_check.py)."""
from __future__ import annotations

import pytest

from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.react import reaction as rx
from molforge.core.react import recipes as rc
from molforge.core.react.reaction import concat


def test_thioester_reactions_their_bond_orders_and_sources():
    ene, x = rx.THIOL_ENE, rx.THIOL_THIOESTER
    assert ene.kind == "cure" and x.kind == "exchange" and ene.initiators == (1, 3) and x.initiators == (1, 2)
    assert ene.edits() == ([(1, 2)], [(1, 3), (2, 4)])
    assert ene.orders() == ({(3, 4): 2.0}, {(1, 3): 1.0, (3, 4): 1.0, (2, 4): 1.0})     # C=C -> C-C
    assert ene.h_moves == ((2, 4, pytest.approx(1.0962)),)
    assert x.edits() == ([(1, 5), (2, 3)], [(1, 2), (3, 5)]) and x.h_moves[0][:2] == (5, 3) and x.rmin == 2.0
    for r in (ene, x):
        assert "Mater. Horiz. 2018, 5, 1042-1046" in r.citation and "Nat. Commun. 2018, 9, 2804" in r.citation
        assert rc.rdef_from_dict(rc.rdef_to_dict(r)) == r and rx.REACTIONS[r.name] is r
    assert sorted(rc.exchange_products(x, ["CS", "CC(=O)SCC"])) == ["CCS", "CSC(C)=O"]


def test_thiol_ene_makes_the_double_bond_single():
    s = concat([from_smiles("CS", "thiol"), from_smiles("C=CC", "ene")], "pair")
    at = rx.match_reactants(rx.THIOL_ENE, [from_smiles("CS", "a"), from_smiles("C=CC", "b")])
    rx.apply_edits(s, rx.THIOL_ENE, at)
    b = s.topology["bonds"]
    order = {frozenset((int(i), int(j))): float(o) for (i, j), o in zip(b["atoms"], b["order"])}
    assert order[frozenset((at[3], at[4]))] == 1.0 and order[frozenset((at[1], at[3]))] == 1.0
    assert frozenset((at[2], at[4])) in order and frozenset((at[1], at[2])) not in order    # H moved S -> C


def test_the_recipe():
    r = rc.thiol_ene_thioester()
    assert r.monomers == {"ene": rc.THIOESTER_DIENE, "thiol": rc.TRITHIOL}
    assert r.steps[0][0] is rx.THIOL_ENE and r.exchanges[0][0] is rx.THIOL_THIOESTER
    assert r.molecules["exchange_p2"] == "C=CCCCCS"                       # the ene's S side leaves as a thiol
    assert r.exchange_seed == ["thiol", "ene"] and rc.recipe_from_dict(rc.recipe_to_dict(r)).exchanges[0][2] == \
        ["exchange_p1", "exchange_p2"]
    with pytest.raises(rc.RecipeError, match="no thioester"):
        rc.thiol_ene_thioester(ene="C=CCCCC")
    with pytest.raises(rc.RecipeError, match="no terminal vinyl"):
        rc.thiol_ene_thioester(ene="CCCC(=O)SCC")
    with pytest.raises(rc.RecipeError, match="no thiol"):
        rc.thiol_ene_thioester(thiol="CSC")


def test_a_template_is_built_at_the_site_that_gives_the_product_model():
    """The diene has two different vinyl ends. The first match reacts the acyl side, the adduct model the S side: the
    template must use the site whose product is the model (reaction.reactant_matches), not fail."""
    th, en = from_smiles(rc.TRITHIOL, "t"), from_smiles(rc.THIOESTER_DIENE, "e")
    sites = list(rx.reactant_matches(rx.THIOL_ENE, [th, en]))
    assert len(sites) == 6 and sites[0] == rx.match_reactants(rx.THIOL_ENE, [th, en])  # 3 thiols x 2 vinyl ends


@pytest.mark.amber
def test_the_cure_template_types_and_orders():
    from molforge.core.react import bondreact as br
    prep = rc.prepare(rc.thiol_ene_thioester(), "gasteiger")
    tp = prep.templates[0]
    s, c3, c4 = tp.maps[1], tp.maps[3], tp.maps[4]
    assert [(tp.pre_types[a], tp.post_types[a]) for a in (s, c3, c4)] == [("sh", "ss"), ("c2", "c3"), ("c2", "c3")]
    assert br.order_rules(prep.templates) == {("c3", "c3"): 1.0, ("c3", "ss"): 1.0, ("c3", "hc"): 1.0}
    xt = prep.exchange_templates[0]
    assert [(xt.pre_types[xt.maps[k]], xt.post_types[xt.maps[k]]) for k in (1, 3)] == [("sh", "ss"), ("ss", "sh")]


@pytest.mark.bond_react
@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
@pytest.mark.slow
def test_cure_exchange_conservation_and_the_rate_protocol_on_a_small_network(tmp_path, monkeypatch):
    from molforge.core.react import exchange as xc
    # a bookkeeping check, not a physical hold: probability 1 with the re-fire limit lifted for this test only
    monkeypatch.setattr(xc, "REFIRE_FACTOR", 0.01)
    from scripts.thioester_check import run
    out = run(tmp_path, thiols=5, enes=6, exchange_steps=10000, cure_steps=40000, threads=2, log=lambda m: None, prob=1.0)
    cu = out["cure"]
    assert cu["conversion"] > 0.5 and cu["free_thiol_S"] > 0
    assert cu["C=C_bonds_left"] * 2 == cu["vinyl_C_left"]                  # reacted C=C read back as single
    assert cu["C=O_bonds"] == 6                                            # one thioester per ene monomer, kept double
    x = out["exchange"]
    assert x["events"] > 0 and x["topology_check_ok"] and x["checks_agree"]
    assert x["engine_conservation"]["conserved"] and x["file_conservation"]["conserved"]
    assert out["rate_protocol"]["smoke"]["passed"] and out["passed"]
