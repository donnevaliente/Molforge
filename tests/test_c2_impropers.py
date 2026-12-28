"""GAFF2 c2 centres without a listed improper (user 2026-12-17, natural rubber): left out and labelled, as tleap
does with plain GAFF2, instead of parmchk2's analog (X-X-cc-X 10.5 kcal/mol, c2-c3-c2-hc for a vinyl ha)."""
import pytest

from molforge.core import workflow as wf
from molforge.core.ff.gaff import DROP_IMPROPER_CENTRES
from molforge.core.session import typing_from_dict, typing_to_dict

pytestmark = pytest.mark.amber


def _mol(smiles, name):
    from molforge.core.build.optimize import optimize
    from molforge.core.build.rdkit_bridge import from_smiles
    s = from_smiles(smiles, name)
    optimize(s, "mmff94", steps=500)
    return s


def test_trisubstituted_alkene_impropers_are_left_out_and_labelled(tmp_path):
    s = _mol("CC=C(C)C", "2-methyl-2-butene")          # the isoprene unit's C=C: c2(c3,c3,c2) and c2(c2,c3,ha)
    res = wf.parametrize(s, "gasteiger", version="gaff2", workdir=tmp_path)
    assert res.ok, [str(i) for i in res.issues if i.severity == "error"]
    assert not any(t.startswith("improper") for t in res.analog_terms)
    assert len(res.dropped_terms) == 2 and all(t.startswith("improper") for t in res.dropped_terms)
    gt = list(s.atoms["gaff_type"])
    centres = {gt[row[2]] for row in s.topology["impropers"]["atoms"]}
    assert not centres & DROP_IMPROPER_CENTRES
    assert s.meta["forcefield"]["dropped_impropers"] == res.dropped_terms
    assert any(i.severity == "info" and "left out" in i.message for i in res.issues)
    back = typing_from_dict(s, typing_to_dict(res))
    assert back.dropped_terms == res.dropped_terms


def test_a_vinyl_group_needs_no_analog_opt_in(tmp_path):
    """Propene: =CH2 is c2(c2,ha,ha) and =CH- is c2(c2,c3,ha); GAFF2 lists neither (its c2-c3-c2-hc is for hc),
    so both impropers are left out and the molecule types without --allow-analogs."""
    s = _mol("C=CC", "propene")
    res = wf.parametrize(s, "gasteiger", version="gaff2", workdir=tmp_path)
    assert res.ok and not res.analog_terms
    assert sorted(res.dropped_terms) == ["improper c2-c3-c2-ha", "improper c2-ha-c2-ha"]
