"""Deterministic xtb conformer search (RESP's lowest-energy conformer, docs/phase2_1.md)."""
from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem

from molforge.core import tools
from molforge.core.build.rdkit_bridge import from_smiles, rdkit_from_system
from molforge.core.ff import conformers as cf

needs_xtb = pytest.mark.skipif(not tools.xtb().ok, reason="xtb not installed (bootstrap_tools.py xtb)")


def atom_map(a, b) -> list[int]:
    """index in b of each atom of a (same molecule, any atom order)."""
    ma, mb = rdkit_from_system(a), rdkit_from_system(b)
    m = mb.GetSubstructMatch(ma)
    assert len(m) == a.n_atoms
    return list(m)


def test_matcher_tells_mirror_images_apart_and_ignores_equivalent_labels():
    s = from_smiles("CCO")
    m = cf.Matcher(s)
    x = s.positions
    rot = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1.0]])
    assert m.rms(x, x @ rot.T + 3.0) < 1e-6                     # rigid motion
    perm = np.arange(s.n_atoms)
    hs = [i for i in range(s.n_atoms) if s.elements[i] == 1 and s.neighbors()[i][0] == 0]   # methyl H
    perm[hs] = perm[hs][[1, 2, 0]]
    assert m.rms(x, x[perm]) < 1e-6                             # equivalent atoms relabelled
    tors = cf.torsions_of(x, cf.rotor_quads(s))
    chiral = any(abs(t) > 15 and abs(abs(t) - 180) > 15 for t in tors.values())
    assert cf.is_chiral_conformer(x, m) == chiral


def test_wtmol_convention():
    from molforge.core.ff.resp import set_weights, wtmol_for
    assert np.allclose(wtmol_for([0.5, 0.5]), 1.0)              # equal populations = respgen's 1.0
    w = wtmol_for([0.2, 0.3, 0.5])
    assert (w ** 2).sum() == pytest.approx(3.0)
    text = " &cntrl\n nmol = 2,\n &end\n    1.0\nT\n    0    1\n    1    0\n\n    1.0\nT\n    0    1\n    1    0\n"
    out = set_weights(text, [0.8, 1.16])
    assert "  0.800000" in out and "  1.160000" in out and "    1.0\n" not in out


@needs_xtb
@pytest.mark.xtb
def test_ethanol_search_is_deterministic_and_atom_order_invariant(tmp_path):
    a = cf.search(from_smiles("CCO"), workdir=tmp_path / "a")
    b = cf.search(from_smiles("OCC"), workdir=tmp_path / "b")
    sa, sb = from_smiles("CCO"), from_smiles("OCC")
    assert len(a.conformers) == len(b.conformers) == 3               # g+, g-, anti
    assert np.allclose([c.energy for c in a.conformers], [c.energy for c in b.conformers], atol=1e-6)
    mp = atom_map(sa, sb)
    m = cf.Matcher(sa)
    for ca, cb in zip(a.conformers, b.conformers):
        assert m.rms(ca.xyz, cb.xyz[mp]) < 0.01
    # GFN2-xTB puts the gauche pair below anti (HF/6-31G* and experiment do not: see test_resp)
    rel = a.relative_kcal()
    oh = [k for k in a.conformers[2].torsions if k.endswith("-9")][0]
    assert rel[1] == pytest.approx(0.0, abs=1e-3) and rel[2] > 1.0
    assert abs(abs(a.conformers[2].torsions[oh]) - 180) < 10
    assert cf.mirror_partner(a.conformers[0], a.conformers, m) is a.conformers[1]
    c = cf.search(from_smiles("CCO"), workdir=tmp_path / "c")        # rerun: bit-identical
    assert all(np.array_equal(x.xyz, y.xyz) and x.energy == y.energy for x, y in zip(a.conformers, c.conformers))


def test_n_embed_grows_with_rotors():
    assert cf.n_embed_for(0) < cf.n_embed_for(2) < cf.n_embed_for(20) == 300
    s = from_smiles("CCO")
    assert len(cf.rotor_quads(s)) == 2                               # C-C and C-O (hydroxyl rotor counts)
    assert Chem.MolToSmiles(rdkit_from_system(s)) == "[H]OC([H])([H])C([H])([H])[H]"


@needs_xtb
@pytest.mark.xtb
@pytest.mark.parametrize("pair", [("C/C=C/C", r"C/C=C\C"),                                 # E / Z
                                  ("C[C@@H]1CCCC[C@@H]1C", "C[C@@H]1CCCC[C@H]1C")])           # ring trans / cis
def test_search_keeps_the_built_stereoisomer(pair, tmp_path):
    """Graph-only embedding could return the other diastereomer (e.g. the lower-energy trans ring);
    the stereo of the built geometry must be kept by every conformer."""
    sigs = []
    for k, smi in enumerate(pair):
        s = from_smiles(smi)
        ref = cf.stereo_signature(s, s.positions)
        assert ref != ((), ())
        r = cf.search(s, workdir=tmp_path / str(k))
        assert r.conformers and all(cf.stereo_signature(s, c.xyz) == ref for c in r.conformers)
        sigs.append(ref)
    assert sigs[0] != sigs[1]


@pytest.mark.xtb
def test_a_search_repeated_in_the_same_folder_gives_the_same_minima(tmp_path):
    """xtb runs with --norestart: a second search in the folder of the first (a rerun after a stopped RESP fit)
    reproduces its minima exactly, so RESP's finished ORCA runs can be reused."""
    s = from_smiles("CCCCOC(C)=O", "butyl_acetate")
    a = cf.search(s, workdir=tmp_path)
    b = cf.search(s, workdir=tmp_path)
    assert [c.energy for c in a.conformers] == [c.energy for c in b.conformers]
    assert all(np.array_equal(x.xyz, y.xyz) for x, y in zip(a.conformers, b.conformers))
