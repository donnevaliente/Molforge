"""Phase 3b.4: the dissociative Diels-Alder furan/maleimide mechanism as a software check (user, 2026-11-24). Forward
and retro reactions with their bond orders, template variants for GAFF2's cc/cd labellings, per-event count changes and
their balance, the retro probability, the model recipe, and the whole chain on a small network
(scripts/diels_alder_check.py)."""
from __future__ import annotations

import json

import pytest

from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.react import reaction as rx
from molforge.core.react import recipes as rc
from molforge.core.react.reaction import concat


def test_diels_alder_reactions_their_bond_orders_and_sources():
    f, d, r = rx.DIELS_ALDER, rx.DA_FORWARD, rx.RETRO_DIELS_ALDER
    assert f.kind == "cure" and d.kind == r.kind == "dissociative" and r.retro and not d.retro
    assert f.edits() == ([], [(1, 6), (4, 7)]) and r.edits() == ([(1, 6), (4, 7)], [])
    pre, post = f.orders()
    assert all(pre[k] == 1.5 for k in ((1, 2), (2, 3), (3, 4), (4, 5), (1, 5))) and pre[(6, 7)] == 2.0
    assert post[(2, 3)] == 2.0 and post[(1, 2)] == post[(6, 7)] == post[(1, 6)] == 1.0      # oxanorbornene
    assert r.orders() == (post, pre) and f.constraints == ((4, 7, 0.0, 3.5),) and r.cutoff == 2.0
    for x in (f, d, r):
        assert "Prog. Polym. Sci. 2013, 38, 1-29" in x.citation and "Science 2002, 295, 1698-1702" in x.citation
        assert rc.rdef_from_dict(rc.rdef_to_dict(x)) == x and rx.REACTIONS[x.name] is x
    ad = rc.adduct_smiles(f, ["Cc1ccco1", "CN1C(=O)C=CC1=O"])
    assert sorted(rc.exchange_products(r, [ad])) == sorted(["Cc1ccco1", "CN1C(=O)C=CC1=O"])   # aromatic furan back


def test_the_retro_reaction_restores_the_aromatic_orders():
    ad = rc.adduct_smiles(rx.DIELS_ALDER, ["Cc1ccco1", "CN1C(=O)C=CC1=O"])
    s = from_smiles(ad, "adduct")
    at = rx.match_reactants(rx.RETRO_DIELS_ALDER, [from_smiles(ad, "a")])
    rx.apply_edits(s, rx.RETRO_DIELS_ALDER, at)
    b = s.topology["bonds"]
    order = {frozenset((int(i), int(j))): float(o) for (i, j), o in zip(b["atoms"], b["order"])}
    assert [order[frozenset((at[i], at[j]))] for i, j in ((1, 2), (2, 3), (3, 4), (4, 5), (1, 5))] == [1.5] * 5
    assert order[frozenset((at[6], at[7]))] == 2.0 and frozenset((at[1], at[6])) not in order


def test_the_recipe():
    r = rc.furan_maleimide_da()
    assert r.monomers == {"furan": rc.TRIFURAN, "maleimide": rc.BISMALEIMIDE}
    assert r.steps[0][0] is rx.DIELS_ALDER
    assert [x[0] for x in r.exchanges] == [rx.DA_FORWARD, rx.RETRO_DIELS_ALDER]
    assert r.exchanges[1][1:] == (["adduct1"], ["furan", "maleimide"]) or r.exchanges[1][1:] == [["adduct1"],
                                                                                                    ["furan", "maleimide"]]
    assert r.exchange_seed == [["furan", "maleimide"], ["adduct1"]]
    assert rc.recipe_from_dict(rc.recipe_to_dict(r)).exchanges[1][0].retro
    with pytest.raises(rc.RecipeError, match="no furan"):
        rc.furan_maleimide_da(furan="c1ccccc1CC")
    with pytest.raises(rc.RecipeError, match="no maleimide"):
        rc.furan_maleimide_da(maleimide="CN1C(=O)CCC1=O")


def test_balance_by_events_and_by_whole_net_events():
    fwd = {"types": {"a": -1, "b": 1}, "bonds": {"a-x": -1, "b-x": 1}}
    rev = {"types": {"a": 1, "b": -1}, "bonds": {"a-x": 1, "b-x": -1}}
    deltas = {"fwd": fwd, "rev": rev}
    two_net = {"types": {"a": -2, "b": 2}, "bonds": {"a-x": -2, "b-x": 2}}
    assert rx.balance(two_net, deltas, {"fwd": 5, "rev": 3})["balanced"]
    assert not rx.balance(two_net, deltas, {"fwd": 5, "rev": 4})["balanced"]
    b = rx.balance(two_net, deltas)
    assert b["balanced"] and b["net_events"] == [2]
    half = {"types": {"a": -1, "b": 1}, "bonds": {"a-x": -2, "b-x": 2}}          # types and bonds disagree
    assert not rx.balance(half, deltas)["balanced"]
    assert rx.balance({"types": {}, "bonds": {}}, {"swap": {"types": {}, "bonds": {}}})["balanced"]   # associative
    assert not rx.balance(two_net, {"swap": {"types": {}, "bonds": {}}})["balanced"]


@pytest.mark.amber
def test_templates_variants_deltas_and_order_rules():
    from molforge.core.react import bondreact as br
    from molforge.core.react import network as nw
    prep = rc.prepare(rc.furan_maleimide_da(), "gasteiger")
    # GAFF2 labelled one ring of the trifuran with cd alpha carbons and two with cc: one forward template per labelling
    assert [t.rdef.name for t in prep.templates] == ["diels-alder", "diels-alder~2"]
    assert [t.rdef.name for t in prep.exchange_templates] == ["da-forward", "da-forward~2", "retro-diels-alder"]
    v1, v2 = prep.templates
    assert v1.pre_types[v1.maps[1]] != v2.pre_types[v2.maps[1]] and v2.models["variant_of"] == "diels-alder"
    assert rx.base_name("da-forward~2") == "da-forward"
    fwd, _, rev = prep.exchange_templates
    df, dr = rx.event_delta(fwd), rx.event_delta(rev)
    assert dr["types"] == {k: -v for k, v in df["types"].items()} and df["types"]["c5"] == 4       # four sp3 ring C
    assert df["bonds"]["c5-c5"] == 3                                    # the two new C-C and the old maleimide C=C
    # cc-cd is a furan's aromatic bond (1.5) and a maleimide's C=C (2): told apart by the atoms' neighbours
    assert ("cc", "cd") not in br.order_rules(prep.templates + prep.exchange_templates)
    ext = br.order_rules_extended(prep.templates + prep.exchange_templates)
    assert ext[(("cc", ("c", "ha")), ("cd", ("c", "ha")))] == 2.0 and 1.5 in ext.values()
    # the conversion counts maleimide carbons, not the furan carbons that share their type
    box = concat([prep.mol["furan"].copy(), prep.mol["maleimide"].copy()], "box")
    assert nw.limiting_sites(box, prep.templates) == 2
    seeds = rc.exchange_seed_molecules(prep)
    assert [len(x) for x in seeds] == [2, 2, 1]
    assert not br.check_unambiguous(br.site_templates(prep.exchange_templates, seeds, prep.ff))


@pytest.mark.amber
def test_the_exchange_context_writes_the_retro_probability_and_the_balance(tmp_path):
    from molforge.core.protocol import networks as nets
    from molforge.core.protocol.properties import ExchangeRate, with_retro_probability
    prep = rc.prepare(rc.furan_maleimide_da(), "gasteiger")
    box = concat([prep.mol["furan"].copy(), prep.mol["adduct1"].copy()], "box")
    prep.ff.retype(box)
    ctx, files = nets.exchange_context_for(prep, box, tmp_path)
    assert ctx["dissociative"] and nets.BALANCE_FILE in files
    bal = json.loads((tmp_path / nets.BALANCE_FILE).read_text(encoding="utf-8"))
    assert set(bal["reactions"]) == {"da-forward", "da-forward~2", "retro-diels-alder"}
    retro = [ln for ln in ctx["fix"] if "retro" in ln]
    assert len(retro) == 1 and "{prob_retro}" in retro[0] and "{prob}" not in retro[0]
    set_ = with_retro_probability({"exchange": ctx}, {"prob_retro": 0.001})
    assert " prob 0.001 " in next(ln for ln in set_["exchange"]["fix"] if "retro" in ln)
    assert with_retro_probability({"exchange": ctx}, {"prob_retro": -1.0})["exchange"] is ctx
    with pytest.raises(ValueError, match="between 0 and 1"):
        with_retro_probability({"exchange": ctx}, {"prob_retro": 2.0})
    assert ExchangeRate.schema["prob_retro"][0] == -1.0


def test_the_retro_probability_in_the_engine():
    from molforge.core.react import exchange as xc
    xs = xc.ExchangeSettings(T=450.0, prob=0.2, prob_retro=0.01, Ea_kJ_mol=40.0, Ea_retro_kJ_mol=100.0, T_ref=400.0)
    assert xs.probability() == pytest.approx(0.2 * xs.arrhenius_factor()) and xs.probability() < 1.0
    assert xs.probability(retro=True) == pytest.approx(0.01 * xs.arrhenius_factor(retro=True))
    assert xs.arrhenius_factor(retro=True) > xs.arrhenius_factor() > 1.0         # the higher Ea rises faster with T
    assert xc.ExchangeSettings(prob=0.3).probability(retro=True) == 0.3          # unset: the same as prob
    with pytest.raises(xc.ExchangeError, match="prob_retro"):
        xc.ExchangeSettings(prob_retro=1.5).check()


@pytest.mark.bond_react
@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
@pytest.mark.slow
def test_cure_dissociative_hold_balance_and_the_rate_protocol_on_a_small_network(tmp_path):
    from scripts.diels_alder_check import run
    out = run(tmp_path, exchange_steps=10000, cure_steps=150000, prob_retro=0.001, threads=2, log=lambda m: None)
    cu = out["cure"]
    assert cu["conversion"] > 0.4 and cu["adducts"] == sum(cu["reactions"].values())
    assert len(cu["reactions"]) == 2                                  # both furan labellings reacted
    x = out["exchange"]
    assert x["exchanges"].get("retro-diels-alder", 0) > 0 and x["topology_check_ok"] and x["checks_agree"]
    assert x["engine_conservation"]["conserved"] and x["file_conservation"]["conserved"]
    assert x["engine_conservation"]["balance"]["basis"] == "event counts"
    assert out["rate_protocol"]["smoke"]["passed"] and out["rate_protocol"]["conservation"]["conserved"]
    assert out["passed"]
