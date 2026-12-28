"""Phase 3b.3: transcarbamoylation as a software check (user, 2026-11-24). The isocyanate-alcohol cure (the N=C
becomes single, the C=O stays double), associative transcarbamoylation, the model recipe, and the whole chain on a small
network (scripts/transcarbamoylation_check.py)."""
from __future__ import annotations

import pytest

from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.react import reaction as rx
from molforge.core.react import recipes as rc
from molforge.core.react.reaction import concat


def test_urethane_reactions_their_bond_orders_and_sources():
    c, x = rx.ISOCYANATE_ALCOHOL, rx.TRANSCARBAMOYLATION
    assert c.kind == "cure" and x.kind == "exchange" and c.initiators == (1, 4) and x.initiators == (1, 2)
    assert c.edits() == ([(1, 2)], [(1, 4), (2, 3)])
    assert c.orders() == ({(3, 4): 2.0, (4, 5): 2.0}, {(1, 4): 1.0, (4, 5): 2.0, (3, 4): 1.0, (2, 3): 1.0})
    assert c.h_moves == ((2, 3, pytest.approx(1.0132)),) and x.h_moves[0][:2] == (5, 3)
    assert x.edits() == ([(1, 5), (2, 3)], [(1, 2), (3, 5)]) and x.rmin == 1.6
    for r in (c, x):
        assert "doi:10.1002/anie.201602847" in r.citation and "J. Am. Chem. Soc. 2015, 137, 14019" in r.citation
        assert rc.rdef_from_dict(rc.rdef_to_dict(r)) == r and rx.REACTIONS[r.name] is r
    # an ester is not a urethane: transcarbamoylation needs the carbonyl C on an N
    with pytest.raises(rc.RecipeError, match="does not apply"):
        rc.exchange_products(x, ["CO", "CC(=O)OCC"])


def test_the_cure_makes_the_isocyanate_n_c_single_and_keeps_c_o():
    s = concat([from_smiles("CO", "methanol"), from_smiles("CN=C=O", "mic")], "pair")
    at = rx.match_reactants(rx.ISOCYANATE_ALCOHOL, [from_smiles("CO", "a"), from_smiles("CN=C=O", "b")])
    rx.apply_edits(s, rx.ISOCYANATE_ALCOHOL, at)
    b = s.topology["bonds"]
    order = {frozenset((int(i), int(j))): float(o) for (i, j), o in zip(b["atoms"], b["order"])}
    assert order[frozenset((at[3], at[4]))] == 1.0 and order[frozenset((at[4], at[5]))] == 2.0
    assert frozenset((at[2], at[3])) in order and frozenset((at[1], at[2])) not in order     # H moved O -> N


def test_the_recipe():
    r = rc.isocyanate_alcohol_urethane()
    assert r.monomers == {"isocyanate": rc.HDI, "alcohol": rc.TRIOL}
    assert r.steps[0][0] is rx.ISOCYANATE_ALCOHOL and r.exchanges[0][0] is rx.TRANSCARBAMOYLATION
    assert r.molecules["adduct1"] == "O=C=NCCCCCCNC(=O)OCCCCC(CCCCO)CCCCO"
    assert sorted([r.molecules["exchange_p1"], r.molecules["exchange_p2"]]) == sorted([r.molecules["adduct1"], rc.TRIOL])
    assert r.exchange_seed == ["alcohol", "adduct1"]
    with pytest.raises(rc.RecipeError, match="no isocyanate"):
        rc.isocyanate_alcohol_urethane(isocyanate="CCCCN")
    with pytest.raises(rc.RecipeError, match="no hydroxyl"):
        rc.isocyanate_alcohol_urethane(alcohol="CC(=O)O")


@pytest.mark.amber
def test_the_templates_types_and_order_rules():
    from molforge.core.react import bondreact as br
    prep = rc.prepare(rc.isocyanate_alcohol_urethane(), "gasteiger")
    tp = prep.templates[0]
    assert [(tp.pre_types[tp.maps[k]], tp.post_types[tp.maps[k]]) for k in (1, 3, 4)] == \
        [("oh", "os"), ("n2", "ns"), ("c1", "c")]
    assert br.order_rules(prep.templates) == {("c", "os"): 1.0, ("hn", "ns"): 1.0, ("c", "ns"): 1.0}
    xt = prep.exchange_templates[0]
    assert [(xt.pre_types[xt.maps[k]], xt.post_types[xt.maps[k]]) for k in (1, 3)] == [("oh", "os"), ("os", "oh")]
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
    from scripts.transcarbamoylation_check import run
    out = run(tmp_path, exchange_steps=10000, cure_steps=40000, threads=2, log=lambda m: None, prob=1.0)
    cu = out["cure"]
    assert cu["conversion"] > 0.5 and cu["free_OH"] > 0
    assert cu["N=C_bonds_left"] == cu["isocyanate_C_left"]                 # reacted N=C read back as single
    assert cu["urethane_C=O_bonds"] == cu["urethane_N"]                    # every urethane keeps its C=O double
    x = out["exchange"]
    assert x["events"] > 0 and x["topology_check_ok"] and x["checks_agree"]
    assert x["engine_conservation"]["conserved"] and x["file_conservation"]["conserved"]
    assert out["rate_protocol"]["smoke"]["passed"] and out["passed"]
