"""QEq as published (Rappé & Goddard, J. Phys. Chem. 1991, 95, 3358; ADR-0043, user decision 2026-12-13): the Slater
Coulomb integrals, and the charges against the paper's own Tables II, III and IV. Two of the paper's values are not
reproduced and are pinned here as known gaps: LiH (the paper's −0.767 lies where it says eqs 20–21 turn unphysical;
MolForge holds H at its eq 5′ limit of −1) and SiH4 (its Table I Si parameters give H −0.05, not its +0.13)."""
from __future__ import annotations

import math
import re

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.ff import charges as ch
from molforge.core.ff import plugins, qeq


@pytest.mark.parametrize("rb", [0.0, 0.5, 1.5, 3.0, 8.0])
def test_1s_integral_matches_the_analytic_form(rb):
    z = 1.2
    ref = 5 * z / 8 if rb == 0 else (1 / rb - math.exp(-2 * z * rb) * (1 / rb + 11 * z / 8 + 3 * z * z * rb / 4
                                                                         + z ** 3 * rb ** 2 / 6))
    assert qeq.coulomb_integral(1, z, 1, z, rb * qeq.BOHR_A)[0] / qeq.HARTREE_EV == pytest.approx(ref, abs=1e-9)


def test_long_range_limit_is_14_4_over_r():
    assert qeq.coulomb_integral(6, 0.5663, 6, 0.5663, 30.0)[0] == pytest.approx(qeq.COULOMB_EV_A / 30, rel=1e-6)
    assert qeq.zeta0("C", 0.4913) == pytest.approx(qeq.TABLE_I["C"][3], abs=1e-4)     # Table I ζ is the 0.4913 value
    assert qeq.zeta0("H") == pytest.approx(qeq.ZETA_H0, abs=1e-4)                     # ζ°_H is the λ = ½ value


# Table II, Q_QEq (λ = 0.4913) and Q_λ=0.5 columns; bond lengths r_e (Huber & Herzberg 1979)
R_E = {"NaCl": 2.36080, "NaBr": 2.50201, "NaI": 2.71146, "KCl": 2.66665, "KBr": 2.82078, "KI": 3.04784,
       "RbCl": 2.78674, "RbBr": 2.94471, "RbI": 3.17689, "CsCl": 2.90627, "CsBr": 3.07225, "CsI": 3.31519,
       "LiF": 1.56386, "LiCl": 2.02067, "LiBr": 2.17043, "LiI": 2.39192, "NaF": 1.92595, "KF": 2.17146,
       "RbF": 2.27033, "CsF": 2.34535}
Q_QEQ = {"NaCl": 0.766, "NaBr": 0.745, "NaI": 0.709, "KCl": 0.775, "KBr": 0.768, "KI": 0.754, "RbCl": 0.763,
         "RbBr": 0.757, "RbI": 0.747, "CsCl": 0.769, "CsBr": 0.767, "CsI": 0.763, "LiF": 0.791, "LiCl": 0.939,
         "LiBr": 0.902, "LiI": 0.841, "NaF": 0.665, "KF": 0.662, "RbF": 0.653, "CsF": 0.655}
Q_HALF = {"NaCl": 0.776, "NaBr": 0.756, "NaI": 0.720, "KCl": 0.784, "KBr": 0.777, "KI": 0.764, "RbCl": 0.771,
          "RbBr": 0.766, "RbI": 0.757, "CsCl": 0.777, "CsBr": 0.776, "CsI": 0.773, "LiF": 0.803, "LiCl": 0.958,
          "LiBr": 0.921, "LiI": 0.860, "NaF": 0.671, "KF": 0.667, "RbF": 0.657, "CsF": 0.660}


def _diatomic(name, lam):
    m, x = re.findall("[A-Z][a-z]?", name)
    q, _ = qeq.qeq_charges([m, x], np.array([[0, 0, 0], [R_E[name], 0, 0.0]]), lam=lam)
    return q[0]


@pytest.mark.parametrize("name", sorted(R_E))
def test_table_ii_alkali_halides(name):
    assert _diatomic(name, 0.4913) == pytest.approx(Q_QEQ[name], abs=0.0011)
    assert _diatomic(name, 0.5) == pytest.approx(Q_HALF[name], abs=0.0011)


def _bent(r, ang):
    a = math.radians(ang) / 2
    return np.array([[0, 0, 0], [r * math.sin(a), r * math.cos(a), 0], [-r * math.sin(a), r * math.cos(a), 0]])


def _pyramid(r, ang):
    ct = math.sqrt((math.cos(math.radians(ang)) + 0.5) / 1.5)
    st = math.sqrt(1 - ct * ct)
    return np.vstack([[0, 0, 0], r * np.array([[st * math.cos(p), st * math.sin(p), ct]
                                               for p in (0, 2 * math.pi / 3, 4 * math.pi / 3)])])


def _tetra(r):
    return np.vstack([[0, 0, 0], r * np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / math.sqrt(3)])


@pytest.mark.parametrize("els,x,paper", [
    (["F", "H"], np.array([[0, 0, 0], [0.9168, 0, 0]]), 0.462),
    (["O", "H", "H"], _bent(0.9572, 104.52), 0.353),
    (["N", "H", "H", "H"], _pyramid(1.0124, 106.67), 0.243),
    (["C", "H", "H", "H", "H"], _tetra(1.0870), 0.149)])
def test_table_iii_hydrogen_charges(els, x, paper):
    q, info = qeq.qeq_charges(els, x)
    assert q[-1] == pytest.approx(paper, abs=0.003) and q.sum() == pytest.approx(0.0, abs=1e-9)
    assert info["iterations"] > 1                                     # hydrogen iterated to self-consistency


def test_known_gap_lih_held_at_the_range_limit():
    q, info = qeq.qeq_charges(["Li", "H"], np.array([[0, 0, 0], [1.5949, 0, 0.0]]))
    assert q[1] == pytest.approx(-1.0) and 1 in info["fixed_at_range_limit"]       # paper: −0.767 (eq 13 applied)


# Table IV, QEq column; MMFF geometries (the paper's are experimental), so 0.015 e
T4 = {"CC": {"H": [0.16]}, "C#C": {"H": [0.13]}, "C=C": {"H": [0.15]}, "c1ccccc1": {"H": [0.10]},
      "C=O": {"O": [-0.43], "C": [0.19], "H": [0.12]},
      "CO": {"O": [-0.66], "C": [-0.15], "H(O)": [0.36], "H(C)": [0.14, 0.18]},
      "NC=O": {"O": [-0.42], "C": [0.39], "N": [-0.63], "H(N)": [0.23, 0.29]},
      "OC=O": {"C": [0.56], "H(C)": [0.16], "H(O)": [0.38], "O": [-0.65, -0.44]},
      "CC#N": {"N": [-0.24], "C": [-0.37, 0.22], "H": [0.13]}, "C=C=O": {"O": [-0.45], "C": [-0.23, 0.42]},
      "P": {"H": [0.08]}, "S": {"H": [0.19]}, "Cl": {"H": [0.32]}}


@pytest.mark.parametrize("smiles", list(T4))
def test_table_iv_molecules(smiles):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(m, randomSeed=7)
    AllChem.MMFFOptimizeMolecule(m)
    q, _ = qeq.qeq_charges([a.GetSymbol() for a in m.GetAtoms()], m.GetConformer().GetPositions())
    ref = T4[smiles]
    got: dict[str, list[float]] = {}
    for a in m.GetAtoms():
        key = a.GetSymbol()
        if key == "H" and any(k.startswith("H(") for k in ref):
            key = f"H({a.GetNeighbors()[0].GetSymbol()})"
        got.setdefault(key, []).append(float(q[a.GetIdx()]))
    for k, want in ref.items():
        have = sorted({round(v, 3) for v in got[k]})
        assert len(have) == len(want), (k, have)
        assert np.allclose(have, sorted(want), atol=0.015), (k, have, want)


def test_table_iv_co2_at_its_experimental_geometry():
    q, _ = qeq.qeq_charges(["O", "C", "O"], np.array([[-1.16, 0, 0], [0, 0, 0], [1.16, 0, 0.0]]))
    assert q[0] == pytest.approx(-0.45, abs=0.006)


def test_known_gap_sih4_and_its_warning():
    q, _ = qeq.qeq_charges(["Si"] + ["H"] * 4, _tetra(1.4798))
    assert q[1] == pytest.approx(-0.045, abs=0.01)                    # paper: +0.13
    s = from_smiles("[SiH4]", "silane")
    assert "not validated" in qeq.compute(s).note


def test_refuses_elements_outside_table_i():
    with pytest.raises(qeq.QEqError, match="Table I"):
        qeq.qeq_charges(["B", "H", "H", "H"], _pyramid(1.19, 119.9))
    with pytest.raises(ch.ChargeError, match="RESP"):
        ch.compute(from_smiles("COB(OC)OC", "tmb"), "qeq")


def test_offered_by_uff_and_dreiding_only():
    assert "qeq" in plugins.get("uff").charge_methods() and "qeq" in plugins.get("dreiding").charge_methods()
    assert "qeq" not in plugins.get("gaff2").charge_methods()
    assert plugins.get("uff").default_charge_method() == "resp"


def test_parametrize_ethanol_with_dreiding_and_qeq(tmp_path):
    from molforge.core import workflow as wf
    s = from_smiles("CCO", "ethanol")
    res = wf.parametrize(s, "qeq", version="dreiding", workdir=tmp_path)
    assert res.ok
    q = np.asarray(s.atoms["charge"], float)
    assert q.sum() == pytest.approx(0.0, abs=1e-9)
    assert s.meta["charges"]["model"] == "qeq" and s.meta["charges"]["method"] == qeq.LABEL
    sym = s.symbols()
    assert q[sym.index("O")] < -0.5 and ch.charge_set_of(s.meta["charges"])["model"] == "qeq"
    c_methyl = next(i for i, nb in enumerate(s.neighbors()) if sym[i] == "C" and sum(sym[j] == "H" for j in nb) == 3)
    methyl_h = [q[j] for j in s.neighbors()[c_methyl] if sym[j] == "H"]
    assert len(methyl_h) == 3 and max(methyl_h) - min(methyl_h) < 1e-12          # symmetry-equivalent H averaged
