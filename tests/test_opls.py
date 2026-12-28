"""ADR-0022 step 2: OPLS-AA through foyer. The RB -> opls torsion conversion, the conventions, typing with provenance,
refusals (an untypeable molecule, a charge method the force field was not parametrised with, an undocumented
mixture), and the reference check: LAMMPS on MolForge's files against OpenMM on foyer's own typed structure."""
from __future__ import annotations

import math

import numpy as np
import pytest

from molforge.core.ff import plugins
from molforge.core.ff.plugins.opls import OPLS_CONVENTIONS, rb_to_opls


def _rb(c, phi):
    psi = phi - math.pi
    return sum(cn * math.cos(psi) ** n for n, cn in enumerate(c))


def _opls(k, phi):
    k1, k2, k3, k4 = k
    return 0.5 * (k1 * (1 + math.cos(phi)) + k2 * (1 - math.cos(2 * phi)) + k3 * (1 + math.cos(3 * phi))
                  + k4 * (1 - math.cos(4 * phi)))


def test_rb_to_opls_is_exact_and_refuses_what_it_cannot_represent():
    # H-C-C-H with V3 = 0.3 kcal/mol: RB C0 = 0.15, C1 = 0.45, C3 = -0.6
    assert rb_to_opls([0.15, 0.45, 0.0, -0.6, 0.0, 0.0]) == pytest.approx((0.0, 0.0, 0.3, 0.0))
    c = [-0.106, 0.916, 0.174, -0.984, 0.0, 0.0]                    # an RB torsion foyer gives for ethanol
    k = rb_to_opls(c)
    for phi in np.linspace(-math.pi, math.pi, 37):
        assert _opls(k, phi) == pytest.approx(_rb(c, phi), abs=1e-12)
    with pytest.raises(ValueError, match="no OPLS Fourier form"):
        rb_to_opls([0.1, 0.0, 0.0, 0.0, 0.0, 0.0])                    # a constant offset
    with pytest.raises(ValueError, match="no OPLS Fourier form"):
        rb_to_opls([0.0, 0.0, 0.0, 0.0, 0.0, 0.2])                    # C5


def test_the_opls_plugin_and_its_conventions():
    p = plugins.get("oplsaa")
    c = p.conventions()
    assert c is OPLS_CONVENTIONS and p.family == "opls" and p.name == "OPLS-AA"
    assert (c.mix, c.special_bonds, c.lj_14, c.coul_14, c.dihedral_style) == \
        ("geometric", "lj/coul 0.0 0.0 0.5", 0.5, 0.5, "opls")
    assert list(p.charge_methods()) == ["opls"] and "resp" in p.non_native_charge_methods()
    assert "gasteiger" not in p.non_native_charge_methods()
    assert not p.combines_with and "LGPL-2.1-or-later" in p.licence
    with pytest.raises(plugins.MixingError, match="GAFF2 and OPLS-AA in one box"):
        plugins.check_mixture(["gaff2", "oplsaa"])
    with pytest.raises(plugins.MixingError, match="OPLS-AA and TIP3P"):
        plugins.check_mixture(["oplsaa", "tip3p"])                  # needs a citation that defines it


def test_the_box_header_takes_the_mixing_rule_from_the_force_field():
    from molforge.core.ff import nonbonded as nb
    from molforge.core.ff.lammps_params import style_block
    from molforge.core.model.system import System
    s = System("x")
    s.add_atoms(["C"], np.zeros((1, 3)))
    s.meta["forcefield"] = {"name": "OPLS-AA", "plugin": "oplsaa"}
    s.meta["styles"] = OPLS_CONVENTIONS.styles()
    lines = nb.apply_to_styles(style_block(s), nb.choose(s, "tail"))
    assert "pair_modify     mix geometric tail yes" in lines and "special_bonds   lj/coul 0.0 0.0 0.5" in lines
    assert "dihedral_style  opls" in lines


@pytest.mark.foyer
def test_typing_with_provenance_and_the_refusals():
    from molforge.core import workflow as wf
    from molforge.core.build.rdkit_bridge import from_smiles
    s = from_smiles("CC(=O)OCC", "ethyl_acetate")
    res = wf.parametrize(s, "opls", version="oplsaa")
    assert res.ok and s.meta["forcefield"]["plugin"] == "oplsaa" and s.meta["forcefield"]["sha256"]
    assert abs(s.net_charge()) < 1e-6 and s.meta["charges"]["method"].startswith("OPLS-AA atom-type charges")
    assert set(s.atoms["gaff_type"]) >= {"opls_465", "opls_466", "opls_467"}             # the ester C, =O, -O-
    assert all(r.provenance and r.provenance.line for kind in ("atom", "bond", "angle", "dihedral")
               for r in s.types[kind])
    assert len(s.types["improper"]) == 0 and any("without an improper" in i.message for i in res.issues)
    assert {r.style for r in s.types["dihedral"]} == {"opls"}
    with pytest.raises(plugins.ForceFieldError, match="explicit non-native option"):
        wf.parametrize(from_smiles("CO", "m"), "resp", version="oplsaa")
    bad = from_smiles("N=C(c1ccccc1)c1ccccc1", "benzophenone_imine")
    r = wf.parametrize(bad, "opls", version="oplsaa")
    assert not r.ok and "has no OPLS-AA type" in r.issues[0].message and "GAFF2" in r.issues[0].where                    # nothing invented


@pytest.mark.foyer
@pytest.mark.lammps
@pytest.mark.parametrize("smiles", ["CO", "CC(C)=O", "CCOC(C)=O", "CSSC", "CCNCC"])
def test_lammps_reproduces_openmm_on_foyers_own_parametrisation(smiles, tmp_path):
    """ADR-0022 §2: every convention row checked against the force field's own reference. Bonds, angles, torsions and
    the non-bonded energy (geometric mixing, 1-4 at 0.5/0.5) agree within 1e-3 kcal/mol."""
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff.plugins.opls import energy_check
    s = from_smiles(smiles, "m")
    assert plugins.get("oplsaa").type(s, workdir=tmp_path / "type").ok
    c = energy_check(s, tmp_path / "check")
    assert c["ok"], c["difference"]
    assert abs(c["openmm"]["nonbonded"]) > 0.1 or smiles == "CO"          # a real check, not zeros
