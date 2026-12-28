"""Phase 3b.3: imine exchange as a software check (user, 2026-11-23). The condensation (water a separate product,
removed after the cure), transimination and imine metathesis, bond orders carried by the reactions, the model recipe,
and the whole chain on a small network (scripts/imine_check.py)."""
from __future__ import annotations

import numpy as np
import pytest

from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.react import reaction as rx
from molforge.core.react import recipes as rc
from molforge.core.react.reaction import concat


def test_imine_reactions_their_bond_orders_and_sources():
    c, t, m = rx.IMINE_CONDENSATION, rx.TRANSIMINATION, rx.IMINE_METATHESIS
    assert c.kind == "cure" and t.kind == m.kind == "exchange"
    assert c.edits() == ([(1, 2), (3, 4), (3, 5)], [(1, 3), (2, 4), (2, 5)])
    assert c.orders()[1][(1, 3)] == 2.0                                     # the formed C=N is a double bond
    assert t.edits() == ([(1, 2), (3, 4), (3, 5)], [(1, 3), (2, 4), (2, 5)]) and t.orders()[1][(1, 3)] == 2.0
    assert [h[:2] for h in t.h_moves] == [(4, 2), (5, 2)] and t.h_moves[0][2] == pytest.approx(1.0192)
    assert m.orders() == ({(1, 2): 2.0, (3, 4): 2.0}, {(1, 4): 2.0, (2, 3): 2.0})
    for r in (c, t, m):
        assert "Adv. Mater. 2014, 26, 3938-3942" in r.citation and rc.rdef_from_dict(rc.rdef_to_dict(r)) == r
    assert rc.exchange_products(c, ["CC=O", "CN"]) == ["CC=NC", "O"]                # N-methyl ethanimine + water


def test_apply_edits_gives_formed_bonds_their_order():
    s = concat([from_smiles("CC=O", "ald"), from_smiles("CN", "am")], "pair")
    at = rx.match_reactants(rx.IMINE_CONDENSATION, [from_smiles("CC=O", "a"), from_smiles("CN", "b")])
    rx.apply_edits(s, rx.IMINE_CONDENSATION, at)
    b = s.topology["bonds"]
    cn = [o for (i, j), o in zip(b["atoms"], b["order"]) if {int(i), int(j)} == {at[1], at[3]}]
    assert cn == [2.0]


def test_the_recipe_and_its_byproduct():
    r = rc.aldehyde_amine_imine()
    assert r.monomers == {"aldehyde": rc.TPA, "amine": rc.TREN} and r.byproducts == ["O"]
    assert r.steps[0][2] == ["adduct1", "water"] and r.molecules["water"] == "O"
    assert r.exchanges[0][0] is rx.TRANSIMINATION and r.exchanges[0][2] == ["adduct1", "amine"]   # degenerate pair
    assert len(rc.aldehyde_amine_imine(metathesis=True).exchanges) == 2
    assert rc.recipe_from_dict(rc.recipe_to_dict(r)).byproducts == ["O"]
    with pytest.raises(rc.RecipeError, match="no aldehyde"):
        rc.aldehyde_amine_imine(aldehyde="CC(C)=O")
    with pytest.raises(rc.RecipeError, match="no primary amine"):
        rc.aldehyde_amine_imine(amine="CN(C)C")


def test_free_water_is_removed_and_nothing_else():
    s = concat([from_smiles("O", "w1"), from_smiles("CN=Cc1ccccc1", "imine"), from_smiles("O", "w2"),
                from_smiles("CO", "methanol")], "box")
    n = s.n_atoms
    assert rc.remove_byproducts(s, ["O"]) == {"O": 2}
    assert s.n_atoms == n - 6 and sorted(set(s.atoms["element"].tolist())) == [1, 6, 7, 8]   # methanol's O stays
    assert rc.remove_byproducts(s, ["O"]) == {} and rc.remove_byproducts(s, []) == {}



def test_a_charged_byproduct_leaves_the_network_neutral():
    # bond/react rescales a reaction's whole charge region, so a released molecule can leave with a net charge
    # (the PMMA V1 cure: +0.017 e per released dioxaborolane); its charge is spread back over the network
    s = concat([from_smiles("O", "w1"), from_smiles("CN=Cc1ccccc1", "imine"), from_smiles("O", "w2")], "box")
    q = np.zeros(s.n_atoms)
    q[0], q[3] = 0.03, -0.03                          # water 1 carries +0.03 e, the imine -0.03 e: the box is neutral
    s.atoms["charge"] = q
    assert rc.remove_byproducts(s, ["O"]) == {"O": 2}
    assert abs(float(np.sum(s.atoms["charge"]))) < 1e-12
    assert s.meta["byproduct_charge"]["removed_e"] == pytest.approx(0.03)
    s2 = concat([from_smiles("O", "w"), from_smiles("CO", "m")], "box")      # neutral water: no charge moves
    assert rc.remove_byproducts(s2, ["O"]) == {"O": 1} and "byproduct_charge" not in s2.meta

@pytest.mark.bond_react
@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
@pytest.mark.slow
def test_cure_exchange_conservation_and_the_rate_protocol_on_a_small_network(tmp_path, monkeypatch):
    from molforge.core.react import exchange as xc
    # a bookkeeping check, not a physical hold: probability 1 with the re-fire limit lifted for this test only
    monkeypatch.setattr(xc, "REFIRE_FACTOR", 0.01)
    from scripts.imine_check import run
    out = run(tmp_path, aldehydes=6, amines=5, metathesis=True, exchange_steps=10000, cure_steps=40000, threads=2,
              log=lambda m: None, prob=1.0)
    cu = out["cure"]
    assert cu["conversion"] > 0.5 and cu["free_amine_N"] > 0 and cu["water_left"] == 0
    assert cu["byproducts_removed"]["O"] == cu["reactions"]["imine-condensation"]    # one water per imine
    x = out["exchange"]
    assert x["events"] > 0 and x["topology_check_ok"] and x["checks_agree"]
    assert x["engine_conservation"]["conserved"] and x["file_conservation"]["conserved"]
    assert out["rate_protocol"]["smoke"]["passed"] and out["passed"]


def test_the_cure_conversion_counts_the_aldehydes():
    """A cure's conversion is of the second initiator role (network.limiting_sites): the electrophile, as the epoxide
    of an epoxy cure. With amine in excess, every aldehyde reacted is 100 %, not reactions / amine groups."""
    for r in (rx.IMINE_CONDENSATION, rx.EPOXY_AMINE_PRIMARY, rx.THIOL_EPOXY, rx.EPOXY_ACID):
        second = r.initiators[1]
        rxn_pat = r.patterns()[1] if second in {a.GetAtomMapNum() for a in r.patterns()[1].GetAtoms()} else r.patterns()[0]
        el = next(a.GetAtomicNum() for a in rxn_pat.GetAtoms() if a.GetAtomMapNum() == second)
        assert el == 6, r.name                                              # the carbon that is attacked


def test_kept_bonds_change_order_as_in_a_diels_alder():
    """The order code applies to Diels-Alder (user, 2026-11-24; the 3b.4 reaction itself is not defined yet): in
    butadiene + ethene -> cyclohexene the two C=C of the diene become single, its middle C-C double, the dienophile's
    C=C single, and the two new C-C single."""
    da = rx.ReactionDef("diels-alder-test", "[C:1]=[C:2]-[C:3]=[C:4].[C:5]=[C:6]>>[C:1]1-[C:2]=[C:3]-[C:4]-[C:6]-[C:5]-1",
                        (1, 5), 3.5, "test only")
    pre_o, post_o = da.orders()
    assert pre_o == {(1, 2): 2.0, (2, 3): 1.0, (3, 4): 2.0, (5, 6): 2.0}
    assert da.edits() == ([], [(1, 5), (4, 6)])
    s = concat([from_smiles("C=CC=C", "diene"), from_smiles("C=C", "ene")], "pair")
    at = rx.match_reactants(da, [from_smiles("C=CC=C", "a"), from_smiles("C=C", "b")])
    rx.apply_edits(s, da, at)
    b = s.topology["bonds"]
    order = {frozenset((int(i), int(j))): float(o) for (i, j), o in zip(b["atoms"], b["order"])}
    want = {(1, 2): 1.0, (2, 3): 2.0, (3, 4): 1.0, (5, 6): 1.0, (1, 5): 1.0, (4, 6): 1.0}
    assert {k: order[frozenset((at[k[0]], at[k[1]]))] for k in want} == want


@pytest.mark.amber
def test_the_reacted_imine_takes_its_types_and_charges_from_the_adduct_model(monkeypatch):
    """User question 2026-11-24: the reacted imine's GAFF2 types and charges come from a reacted model compound (the
    adduct, one amine arm condensed with one aldehyde) through the same parametrisation as every molecule, RESP by
    default; the software check passed Gasteiger. And a network read back from LAMMPS (no orders in a data file) gets
    its C=N back as a double bond."""
    from molforge.core import workflow as wf
    from molforge.core.react import bondreact as br
    calls = []
    real = wf.parametrize

    def spy(s, charge_method="resp", **kw):
        calls.append((s.name, charge_method))
        return real(s, "gasteiger", **kw)                 # Gasteiger stands in for the hours of RESP here
    monkeypatch.setattr(wf, "parametrize", spy)
    prep = rc.prepare(rc.aldehyde_amine_imine())          # the default charge method
    assert sorted(calls) == [("adduct1", "resp"), ("aldehyde", "resp"), ("amine", "resp"), ("water", "resp")]
    tp = prep.templates[0]
    c, n = tp.maps[1], tp.maps[3]
    assert (tp.pre_types[c], tp.post_types[c]) == ("c", "ce") and (tp.pre_types[n], tp.post_types[n]) == ("n8", "n2")
    ad = prep.mol["adduct1"]
    ce = [k for k, x in enumerate(ad.atoms["gaff_type"]) if x == "ce"]
    n2 = [k for k, x in enumerate(ad.atoms["gaff_type"]) if x == "n2"]
    assert len(ce) == len(n2) == 1                         # one imine in the adduct
    assert tp.post_q[c] == pytest.approx(float(ad.atoms["charge"][ce[0]]))
    assert tp.post_q[n] == pytest.approx(float(ad.atoms["charge"][n2[0]]))
    # a network as LAMMPS writes it back: post types, every order lost
    net = tp.pre.copy()
    rx.apply_edits(net, tp.rdef, tp.maps)
    net.atoms["gaff_type"] = np.array(tp.post_types, dtype=object)
    net.topology["bonds"]["order"][:] = 1.0
    assert br.order_rules(prep.templates) == {("ce", "n2"): 2.0, ("ho", "oh"): 1.0}
    assert br.restore_orders(net, tp.pre, prep.templates) == 3       # C=N and the two water O-H
    b = net.topology["bonds"]
    order = {frozenset((int(i), int(j))): float(o) for (i, j), o in zip(b["atoms"], b["order"])}
    assert order[frozenset((c, n))] == 2.0
    pre_b = tp.pre.topology["bonds"]
    ring = [frozenset((int(i), int(j))) for (i, j), o in zip(pre_b["atoms"], pre_b["order"]) if o == 1.5]
    assert ring and all(order[k] == 1.5 for k in ring)              # the aromatic ring keeps the box's orders
