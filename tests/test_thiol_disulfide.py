"""Phase 3b.3: thiol-disulfide exchange as a software check (user, 2026-11-23). The thiol-epoxy cure that makes the
network, the model recipe, and the whole chain on a small box: cure, exchange, conservation by both checks, and the
exchange-rate protocol's job smoke-tested (scripts/thiol_disulfide_check.py)."""
from __future__ import annotations

import pytest
from rdkit import Chem

from molforge.core.react import reaction as rx
from molforge.core.react import recipes as rc


def test_thiol_epoxy_definition_and_its_sources():
    t = rx.THIOL_EPOXY
    assert t.kind == "cure" and t.initiators == (1, 2) and t.cutoff == 3.5
    assert t.edits() == ([(1, 5), (2, 3)], [(1, 2), (3, 5)]) and t.h_moves[0][:2] == (5, 3)
    assert "Stuparu & Khan, J. Polym. Sci. A: Polym. Chem. 2016, 54, 3057-3070" in t.citation
    assert "tiny_epoxy" in t.citation                                       # the cutoff is by analogy, and says so
    assert rx.REACTIONS["thiol-epoxy"] is t and rc.rdef_from_dict(rc.rdef_to_dict(t)) == t
    # regioselective: the thiol S bonds the epoxide's CH2 (the less substituted carbon)
    assert rc.adduct_smiles(t, ["CS", "CC1CO1"]) == "CSCC(C)O"


def test_the_recipe_leaves_free_thiols_to_exchange_with_the_disulfides():
    r = rc.epoxy_thiol_disulfide()
    assert r.monomers == {"epoxy": rc.BDDGE, "thiol": rc.DITHIOL_SS} and r.seed == ["thiol", "epoxy"]
    assert [(s[0].name, s[1], s[2]) for s in r.steps] == [("thiol-epoxy", ["thiol", "epoxy"], "adduct1")]
    (x,) = r.exchanges
    assert x[0] is rx.THIOL_DISULFIDE and x[1] == ["thiol", "thiol"] and x[2] == ["exchange_p1", "exchange_p2"]
    # a thiol monomer attacking another's S-S: a hexanedithiol and the longer chain (not the reactants back)
    assert {r.molecules["exchange_p1"], r.molecules["exchange_p2"]} == {"SCCCCCCS", "SCCCCCCSSCCCCCCSSCCCCCCS"}
    assert "catalyst is not modelled" in r.notes[0] and "excess" in r.notes[1]
    # each thiol end is beyond the template neighbourhood of the S-S (reaction.REGION_DEPTH)
    m = Chem.MolFromSmiles(rc.DITHIOL_SS)
    dm = Chem.GetDistanceMatrix(m)
    sh = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "S" and a.GetDegree() == 1]
    ss = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "S" and a.GetDegree() == 2]
    assert min(dm[i][j] for i in sh for j in ss) > rx.REGION_DEPTH
    with pytest.raises(rc.RecipeError, match="no disulfide"):
        rc.epoxy_thiol_disulfide(thiol="SCCCCCCS")
    with pytest.raises(rc.RecipeError, match="no thiol"):
        rc.epoxy_thiol_disulfide(thiol="CSSC")


@pytest.mark.bond_react
@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
@pytest.mark.slow
def test_cure_exchange_conservation_and_the_rate_protocol_on_a_small_network(tmp_path, monkeypatch):
    from molforge.core.react import exchange as xc
    # a bookkeeping check, not a physical hold: probability 1 with the re-fire limit lifted for this test only
    monkeypatch.setattr(xc, "REFIRE_FACTOR", 0.01)
    from scripts.thiol_disulfide_check import run
    out = run(tmp_path, thiols=6, epoxies=4, exchange_steps=10000, cure_steps=40000, threads=2, log=lambda m: None, prob=1.0)
    assert out["cure"]["free_thiols"] > 0 and out["cure"]["conversion"] > 0.5
    x = out["exchange"]
    assert sum(x["exchanges"].values()) > 0 and x["topology_check_ok"]
    assert x["engine_conservation"]["conserved"] and x["file_conservation"]["conserved"] and x["checks_agree"]
    assert x["file_conservation"]["atoms_retyped"] > 0               # thiol-disulfide swaps the two S atoms' types
    assert out["rate_protocol"]["smoke"]["passed"] and out["rate_protocol"]["conservation"]["conserved"]
    assert out["passed"]
