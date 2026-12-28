"""A published intermolecular potential on typed molecules (``core/ff/intermolecular``, 2026-12-22): Lifson,
Hagler & Dauber's amide 12-6-1 set on urea reproduces Docherty et al.'s pair energies (Faraday Discuss. 1993, 95,
11, Table 3), which HABIT lists halved (each bond's energy split between its two molecules)."""

from pathlib import Path

import numpy as np
import pytest

from molforge.core.build import crystal as cx
from molforge.core.ff import intermolecular as im
from molforge.core.model.system import System, TypeRow, TypeTable

FIX = Path(__file__).parent / "fixtures"
LIFSON = FIX / "intermolecular" / "lifson_amide_12-6-1_urea.mfinter.toml"


def test_a_and_c_become_lennard_jones_with_geometric_mixing():
    d = im.read(LIFSON)
    o = next(r for r in d["atoms"] if r["key"] == ("element", "O"))
    # A = 4 eps sigma^12, C = 4 eps sigma^6
    assert 4 * o["epsilon"] * o["sigma"] ** 12 == pytest.approx(275000.0)
    assert 4 * o["epsilon"] * o["sigma"] ** 6 == pytest.approx(502.0)
    h = next(r for r in d["atoms"] if r["key"] == ("element", "H"))
    assert h["epsilon"] == 0.0


def _urea_pairs():
    d = {r["key"][1]: r for r in im.read(LIFSON)["atoms"]}
    cr = cx.read_crystal(FIX / "crystals" / "urea_cod9017316.cif")
    cell, un, z = np.asarray(cr.cell, float), cr.unwrapped(), np.asarray(cr.z)
    mols = [idx for plist in cr.species().placements for idx in plist]
    sym = {1: "H", 6: "C", 7: "N", 8: "O"}

    def pair(m2, t):
        a, b = un[mols[0]], un[mols[m2]] + np.asarray(t) @ cell
        e = np.zeros(3)
        for i in mols[0]:
            for j in mols[m2]:
                pi, pj = d[sym[int(z[i])]], d[sym[int(z[j])]]
                r = np.linalg.norm(un[i] - (un[j] + np.asarray(t) @ cell))
                eps, sig = np.sqrt(pi["epsilon"] * pj["epsilon"]), np.sqrt(pi["sigma"] * pj["sigma"])
                e += [-4 * eps * sig ** 6 / r ** 6, 4 * eps * sig ** 12 / r ** 12,
                      332.0637 * pi["charge"] * pj["charge"] / r]
        del a, b
        return e
    return pair


@pytest.mark.parametrize("m2,t,want", [
    (0, (0, 0, 1), (-2.02, 2.10, -3.73)),      # bond a
    (1, (0, 0, 0), (-1.74, 1.26, -2.53)),      # bond b
    (1, (0, 0, -1), (-1.35, 1.11, -0.41)),     # bond c
])
def test_the_lifson_potential_gives_dochertys_bond_energies(m2, t, want):
    """Docherty's Table 3 (attractive, repulsive, Coulombic, kcal/mol) is half of each pair's energy. Within 10 %:
    Docherty used Swaminathan et al.'s coordinates, this test the COD neutron structure (2–8 % apart here)."""
    e = _urea_pairs()(m2, t)
    assert e / 2 == pytest.approx(want, rel=0.10)


def _toy():
    s = System("toy")
    s.add_atoms(["O", "H"], np.array([[0.0, 0, 0], [0.96, 0, 0]]), charge=np.array([-0.5, 0.5]))
    at = TypeTable()
    at.get_or_add(TypeRow("o", (0.2, 3.0), "lj", 15.999))
    at.get_or_add(TypeRow("h", (0.0, 1.0), "lj", 1.008))
    s.types["atom"] = at
    s.set_column("type", np.array([0, 1], np.int32))
    s.meta["styles"] = {"pair_style": "lj/cut/coul/long 10.0", "pair_modify": "mix arithmetic"}
    return s


def test_apply_sets_types_charges_and_geometric_mixing(tmp_path):
    p = tmp_path / "x.mfinter.toml"
    p.write_text('form = "sigma-epsilon"\nenergy_unit = "kJ/mol"\n[source]\ncitation = "X"\n'
                 '[[atom]]\ntype = "o"\nsigma = 3.1\nepsilon = 0.4184\ncharge = -0.4\n'
                 '[[atom]]\nelement = "H"\nsigma = 1.0\nepsilon = 0.0\ncharge = 0.4\n', encoding="utf-8")
    s = im.apply(_toy(), im.read(p))
    assert s.atoms["charge"].tolist() == [-0.4, 0.4]
    assert s.types["atom"][0].params == pytest.approx((0.1, 3.1))
    assert s.meta["styles"]["pair_modify"] == "mix geometric"
    assert s.meta["intermolecular"]["citation"] == "X"


def test_refusals(tmp_path):
    p = tmp_path / "x.mfinter.toml"
    p.write_text('form = "sigma-epsilon"\nenergy_unit = "kcal/mol"\n[source]\ncitation = "X"\n'
                 '[[atom]]\nelement = "O"\nsigma = 3\nepsilon = 0.1\ncharge = -0.4\n', encoding="utf-8")
    with pytest.raises(im.IntermolecularError, match="no entry for atom 2"):
        im.apply(_toy(), im.read(p))
    p.write_text('form = "sigma-epsilon"\nenergy_unit = "kcal/mol"\n[source]\ncitation = "X"\n'
                 '[[atom]]\nelement = "O"\nsigma = 3\nepsilon = 0.1\ncharge = -0.4\n'
                 '[[atom]]\nelement = "H"\nsigma = 1\nepsilon = 0\ncharge = 0.3\n', encoding="utf-8")
    with pytest.raises(im.IntermolecularError, match="add up to"):
        im.apply(_toy(), im.read(p))
    p.write_text('form = "Buckingham"\nenergy_unit = "kcal/mol"\n[source]\ncitation = "X"\n', encoding="utf-8")
    with pytest.raises(im.IntermolecularError, match="form"):
        im.read(p)
