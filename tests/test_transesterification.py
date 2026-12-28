"""Phase 3b.3: transesterification as a software check (user, 2026-11-23). The epoxy-acid cure, the 16 templates (one per
neighbour state, user 2026-11-20) built from the four unit states, per-template seed molecules, and the whole chain
on a small network (scripts/transesterification_check.py)."""
from __future__ import annotations

import pytest
from rdkit import Chem

from molforge.core.protocol.property_stages import _Seeds
from molforge.core.react import reaction as rx
from molforge.core.react import recipes as rc


def test_epoxy_acid_definition_and_its_sources():
    t = rx.EPOXY_ACID
    assert t.kind == "cure" and t.cutoff == 3.5 and t.h_moves[0][:2] == (5, 3)
    assert "Montarnal, Capelot, Tournilhac & Leibler, Science 2011, 334, 965-968" in t.citation and "tiny_epoxy" in t.citation
    assert rx.REACTIONS["epoxy-acid"] is t and rc.rdef_from_dict(rc.rdef_to_dict(t)) == t
    assert rc.adduct_smiles(t, ["CC(=O)O", "CC1CO1"]) == "CC(=O)OCC(C)O"         # the primary ester, secondary OH
    with pytest.raises(rc.RecipeError):
        rc.adduct_smiles(t, ["CCO", "CC1CO1"])                                    # an alcohol is not an acid


def test_positions_are_pinned_in_each_template():
    pat = rx.transesterification_at("p", "s", "x").patterns()
    diol = Chem.AddHs(Chem.MolFromSmiles(rc.TRANSESTER_UNITS["diol"]))
    hits = diol.GetSubstructMatches(pat[0])
    assert len(hits) == 1 and hits[0][0] == 0             # only the primary OH (atom 0 of OCC(O)COc1ccccc1)
    de = Chem.AddHs(Chem.MolFromSmiles(rc.TRANSESTER_UNITS["diester"].format(a="CCC")))
    assert len(de.GetSubstructMatches(pat[1])) == 1                                     # only the secondary ester


def test_sixteen_templates_close_on_the_four_unit_states():
    r = rc.epoxy_acid_transester()
    assert len(r.exchanges) == 16 and len({x[0].name for x in r.exchanges}) == 16
    units = set(rc.TRANSESTER_UNITS)
    for rdef, reac, prods in r.exchanges:
        assert set(reac) <= units and set(prods) <= units and rdef.kind == "exchange"
    named = {x[0].name: x for x in r.exchanges}
    assert named["tx-hes-hep"][2] == ["diester", "diol"]                 # sec OH takes the ester: diester; donor: diol
    assert named["tx-dlp-dep"][2] == ["hydroxy_ester_2", "hydroxy_ester"]
    assert r.exchange_seed == [x[1] for x in r.exchanges]                 # one seed pair per template
    assert r.molecules["hydroxy_ester"] == "CCCC(=O)OCC(O)COc1ccccc1"     # butanoyl: matches an adipate out to 3 bonds
    acetyl = rc.epoxy_acid_transester(acyl="C")
    assert acetyl.molecules["hydroxy_ester"] == "CC(=O)OCC(O)COc1ccccc1"  # the RESP models of 2026-11-22
    with pytest.raises(rc.RecipeError, match="carboxylic acid"):
        rc.epoxy_acid_transester(acid="OCCCCO")


def test_any_number_of_exchange_seeds():
    f = _Seeds(prob="1.0", seed=9308)
    assert "{seed} {seed1} {seed15}".format_map(f) == "9308 9315 9413"
    with pytest.raises(KeyError):
        "{nothing}".format_map(f)


@pytest.mark.bond_react
@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
@pytest.mark.slow
def test_cure_exchange_conservation_and_the_rate_protocol_on_a_small_network(tmp_path, monkeypatch):
    from molforge.core.react import exchange as xc
    from scripts.transesterification_check import run
    # a bookkeeping check (conservation, both engines agree), not a physical hold: it needs events in 10 ps, so it runs
    # at probability 1 with the re-fire limit lifted for this test only (at the 0.01 limit, 50,000 steps gave none)
    monkeypatch.setattr(xc, "REFIRE_FACTOR", 0.01)
    out = run(tmp_path, acids=5, epoxies=5, exchange_steps=10000, cure_steps=40000, threads=2, log=lambda m: None,
              prob=1.0)
    assert out["templates"] == {"cure": 1, "exchange": 16} and out["cure"]["conversion"] > 0.5
    x = out["exchange"]
    assert x["events"] > 0 and x["topology_check_ok"] and x["checks_agree"]
    assert x["engine_conservation"]["conserved"] and x["file_conservation"]["conserved"]
    assert out["rate_protocol"]["reactions_in_fix"] == 16 and out["rate_protocol"]["smoke"]["passed"]
    assert out["passed"]
