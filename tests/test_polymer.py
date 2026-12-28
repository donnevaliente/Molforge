"""Polymer chain builder (Phase 3a): chain graph, tacticity, types and charges from an oligomer."""
import numpy as np
import pytest
from rdkit import Chem

from molforge.core.build import polymer as pm

PS = "[*:1]CC([*:2])c1ccccc1"
PEO = "[*:1]OCC[*:2]"


def test_chain_graph_and_atom_order():
    c = pm.build_chain(pm.PolymerSpec(PEO, 6, head_cap="[*]C", tail_cap="[*]OC"))
    assert c.system.meta["polymer"]["smiles"] == Chem.CanonSmiles("C" + "OCC" * 6 + "OC")
    assert [len(u) for u in c.units] == [7] * 6                       # O, 2 C, 4 H in every unit
    el = c.system.atoms["element"]
    assert all(list(el[u]) == list(el[c.units[0]]) for u in c.units)  # the same atom order in every unit
    assert len(c.head) == 4 and len(c.tail) == 5
    flat = c.head + [a for u in c.units for a in u] + c.tail
    assert sorted(flat) == list(range(c.system.n_atoms))
    assert sum(len(b) for b in c.blocks()) == c.system.n_atoms and len(c.blocks()) == 6
    # hydrogen caps by default: polyethylene decamer is C20H42
    pe = pm.build_chain(pm.PolymerSpec("[*:1]CC[*:2]", 10))
    assert pe.system.n_atoms == 62 and len(pe.head) == len(pe.tail) == 1


def test_bad_input_is_refused():
    for bad in ("CC", "[*:1]CC", "[*]CC[*]", "[*:1]CC([*:2])[*:1]"):
        with pytest.raises(pm.PolymerError):
            pm.build_chain(pm.PolymerSpec(bad, 3))
    with pytest.raises(pm.PolymerError):
        pm.build_chain(pm.PolymerSpec(PEO, 3, head_cap="CC"))
    with pytest.raises(pm.PolymerError):
        pm.build_chain(pm.PolymerSpec(PEO, 0))
    with pytest.raises(pm.PolymerError):                              # no backbone stereocentre in PEO
        pm.build_chain(pm.PolymerSpec(PEO, 5, tacticity="isotactic"))
    with pytest.raises(pm.PolymerError):
        pm.build_chain(pm.PolymerSpec(PS, 5, tacticity="helical"))


def test_tacticity_measured_from_the_coordinates():
    iso = pm.build_chain(pm.PolymerSpec(PS, 8, tacticity="isotactic"))
    syn = pm.build_chain(pm.PolymerSpec(PS, 8, tacticity="syndiotactic"))
    assert iso.stereo == [1]
    assert pm.tacticity_of(iso) == ["m"] * 7
    assert pm.tacticity_of(syn) == ["r"] * 7
    a1 = pm.tacticity_of(pm.build_chain(pm.PolymerSpec(PS, 10, tacticity="atactic", seed=3)))
    a2 = pm.tacticity_of(pm.build_chain(pm.PolymerSpec(PS, 10, tacticity="atactic", seed=3)))
    assert a1 == a2 and {"m", "r"} == set(a1)                         # seeded, and mixed


@pytest.mark.amber
@pytest.mark.parametrize("repeat,caps", [(PEO, ("[*]C", "[*]OC")), (PS, ("[*][H]", "[*][H]")), ("[*:1]CC(C)(C(=O)OC)[*:2]",
                                                                                                    ("[*][H]", "[*][H]"))])
def test_three_units_give_the_types_of_a_longer_chain(repeat, caps, tmp_path):
    assert pm.check_oligomer(pm.PolymerSpec(repeat, 5, *caps), tmp_path) == []


@pytest.mark.amber
def test_parametrize_chain_from_oligomer(tmp_path):
    spec = pm.PolymerSpec(PEO, 10, head_cap="[*]C", tail_cap="[*]O[H]", name="peo")
    chain, res, olig = pm.parametrize_chain(spec, "gasteiger", workdir=tmp_path)
    s = chain.system
    assert res.ok and abs(s.net_charge()) < 1e-9
    for b in chain.blocks():
        assert abs(s.atoms["charge"][b].sum()) < 1e-9                 # every block is neutral
    q = s.atoms["charge"]
    assert all(np.allclose(q[u], q[chain.units[1]]) for u in chain.units[1:-1])   # interior units are identical
    gt = s.atoms["gaff_type"]
    assert all(list(gt[u]) == list(gt[chain.units[1]]) for u in chain.units[1:-1])
    assert gt[chain.tail[0]] == "oh" and "polymer/shift" in s.meta["charges"]["method"]
    assert len(s.topology["dihedrals"]["atoms"]) > 0 and len(s.types["dihedral"]) > 0
    # the same types as typing the whole chain directly
    from molforge.core.ff.gaff import assign_gaff
    whole = pm.build_chain(spec)
    assign_gaff(whole.system, workdir=tmp_path / "whole")
    assert list(whole.system.atoms["gaff_type"]) == list(gt)
    with pytest.raises(pm.PolymerError):
        pm.parametrize_chain(pm.PolymerSpec(PEO, 2), "gasteiger")


@pytest.mark.amber
def test_unit_scheme_copies_middle_and_end_units(tmp_path, monkeypatch):
    """With the "unit" scheme, every interior unit of the chain carries exactly the oligomer's middle-unit
    charges, and the two end blocks (unit + cap) carry the oligomer's end blocks' charges, atom by atom.
    The fit is replaced by distinct, unit-neutral charges so a mix-up of blocks cannot go unnoticed."""
    from molforge.core import workflow as wf
    real = wf.parametrize
    seen = {}

    def fake(s, method, **kw):
        res = real(s, "gasteiger", **{k: v for k, v in kw.items() if k not in ("charge_groups", "qm_results")})
        rng = np.random.default_rng(3)
        q = rng.normal(0, 0.3, s.n_atoms)
        for atoms, total in kw["charge_groups"]:
            q[atoms] -= q[atoms].mean() - total / len(atoms)
        rest = np.setdiff1d(np.arange(s.n_atoms), np.concatenate([a for a, _ in kw["charge_groups"]]))
        q[rest] -= q[rest].mean()
        s.set_column("charge", q)
        seen["groups"] = kw["charge_groups"]
        return res

    monkeypatch.setattr(wf, "parametrize", fake)
    spec = pm.PolymerSpec(PEO, 7, head_cap="[*]C", tail_cap="[*]O[H]", name="peo")
    chain, _, olig = pm.parametrize_chain(spec, "resp", workdir=tmp_path)
    assert len(seen["groups"]) == 2 and "polymer/unit" in chain.system.meta["charges"]["method"]
    q, qo = chain.system.atoms["charge"], olig.system.atoms["charge"]
    cb, ob = chain.blocks(), olig.blocks()
    assert len(cb) == 7 and len(ob) == 3
    assert np.allclose(q[cb[0]], qo[ob[0]], atol=1e-12)                  # head cap + first unit
    assert np.allclose(q[cb[-1]], qo[ob[-1]], atol=1e-12)                # last unit + tail cap
    for b in cb[1:-1]:                                                   # every interior unit
        assert np.allclose(q[b], qo[ob[1]], atol=1e-12)
    el, elo = chain.system.atoms["element"], olig.system.atoms["element"]
    assert list(el[cb[0]]) == list(elo[ob[0]]) and list(el[cb[-1]]) == list(elo[ob[-1]])
    assert abs(chain.system.net_charge()) < 1e-9


def test_unit_groups_for_resp():
    olig = pm.build_chain(pm.PolymerSpec(PEO, 3, head_cap="[*]C", tail_cap="[*]OC"))
    g = pm.unit_groups(olig)
    assert [len(a) for a, _ in g] == [4 + 7, 7] and all(q == 0.0 for _, q in g)
    assert not set(g[0][0]) & set(g[1][0])


@pytest.mark.amber
@pytest.mark.packmol
def test_cli_polymer_writes_a_project(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    r = CliRunner().invoke(app, ["polymer", str(tmp_path / "p"), "--repeat", PEO, "--units", "6", "--chains", "4",
                                 "--head-cap", "[*]C", "--tail-cap", "[*]OC", "--charges", "gasteiger", "--name", "peo"])
    assert r.exit_code == 0, r.output
    for f in ("structures/peo.mol", "system/data.peo", "forcefield/peo.params", "protocol/in.peo"):
        assert (tmp_path / "p" / f).exists()
    assert "204 atoms" in (tmp_path / "p" / "system" / "data.peo").read_text()      # 4 chains of 4 + 6 x 7 + 5 atoms


@pytest.mark.orca
@pytest.mark.amber
@pytest.mark.slow
def test_resp_group_constraints_make_each_unit_neutral(tmp_path):
    """The ``unit`` scheme's constraint really reaches the fit: in the final (stage 2) RESP charges of a
    PEO 3-mer, head cap + first unit and the middle unit each sum to zero."""
    from molforge.core.ff import resp
    olig = pm.build_chain(pm.PolymerSpec(PEO, 3, head_cap="[*]C", tail_cap="[*]O[H]"))
    groups = pm.unit_groups(olig)
    r = resp.resp_orca(olig.system, optimize=False, workdir=tmp_path / "con", groups=groups)
    q = r.charges
    assert abs(q.sum()) < 1e-4
    for atoms, total in groups:
        assert abs(q[atoms].sum() - total) < 2e-3, (atoms, q[atoms].sum())
    text = (tmp_path / "con" / "groups.in").read_text()
    assert text.count("GROUP") == 2 and text.count("ATOM") == sum(len(a) for a, _ in groups)
    # without the constraint the end blocks carry charge: the constraint is doing something
    free = resp.resp_orca(olig.system, optimize=False, workdir=tmp_path / "free").charges
    assert max(abs(free[a].sum()) for a, _ in groups) > 5 * max(abs(q[a].sum()) for a, _ in groups)


def test_a_chain_sends_its_oligomer_to_qm(tmp_path):
    """QM job bundles (and Finish from QM Results) work on the 3-unit oligomer, never the whole chain."""
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.io.cjson import read_cjson, write_cjson
    spec = pm.PolymerSpec(PS, 12, name="ps")
    chain = pm.build_chain(spec)
    write_cjson(chain.system, tmp_path / "ps.cjson")
    s = read_cjson(tmp_path / "ps.cjson")                        # as reopened from a project
    again = pm.chain_of(s)
    assert again is not None and again.units == chain.units and again.stereo == chain.stereo
    q = pm.qm_molecule(s)
    olig = pm.build_chain(spec, pm.OLIGOMER_UNITS).system
    assert q.n_atoms == olig.n_atoms == 2 + 3 * 16 and np.allclose(q.positions, olig.positions)   # deterministic
    s.delete_atoms([0])                                           # edited: no longer the chain it says it is
    assert pm.chain_of(s) is None and pm.qm_molecule(s) is s
    m = from_smiles("CCO", "ethanol")
    assert pm.qm_molecule(m) is m
