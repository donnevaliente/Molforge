"""The chain walk (build.chainwalk): long chains get unfolded, self-avoiding shapes with stereo and double-bond
geometry kept."""
import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from molforge.core.build import chainwalk as W
from molforge.core.build import polymer as P

NR = "[*:1]C/C(C)=C\\C[*:2]"
PS = "[*:1]CC([*:2])c1ccccc1"


def _embedded(spec, n, seed=5):
    mol, head, _, tail = P._graph(spec, n)
    p = AllChem.ETKDGv3()
    p.randomSeed = seed
    p.useRandomCoords = True
    assert AllChem.EmbedMolecule(mol, p) == 0
    return mol, *P.chain_ends(mol, head, tail)


def test_scan_is_smooth_and_has_a_minimum_at_zero():
    mol, s0, e0 = _embedded(P.PolymerSpec(NR, 6), 6)
    path = W.backbone(mol, s0, e0)
    p = W.rotatable(mol, path)[3]
    frag, dih = W.fragment(mol, path[p], path[p + 1])
    t = W.scan(frag, dih)
    assert t.method == "MMFF94" and t.energy.min() == 0.0
    # sequential scans: neighbouring points within a few kcal/mol (a fixed-start scan jumped by 30+)
    assert np.abs(np.diff(np.r_[t.energy, t.energy[0]])).max() < 6.0


def test_walk_unfolds_and_keeps_geometry():
    mol, s0, e0 = _embedded(P.PolymerSpec(NR, 20), 20)
    r = W.walk(mol, s0, e0, seed=3)
    x0 = np.asarray(mol.GetConformer().GetPositions())
    x1 = np.asarray(r.mol.GetConformer().GetPositions())
    for b in mol.GetBonds():                                   # bond lengths untouched (rigid rotations only)
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        assert abs(np.linalg.norm(x0[i] - x0[j]) - np.linalg.norm(x1[i] - x1[j])) < 1e-6
    def stereo(m):                                             # each double bond's E/Z, read from the 3D shape
        m = Chem.Mol(m)
        Chem.AssignStereochemistryFrom3D(m)
        return [b.GetStereo() for b in m.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE]
    assert stereo(r.mol) == stereo(mol)
    ree, rg = W.size(r.mol, s0, e0)
    assert ree > 15.0 and rg > 7.0


def test_walk_is_reproducible_and_self_avoiding():
    mol, s0, e0 = _embedded(P.PolymerSpec(PS, 12, tacticity="atactic"), 12)
    a = W.walk(mol, s0, e0, seed=11)
    b = W.walk(mol, s0, e0, seed=11, tables=a.tables)
    xa, xb = (np.asarray(m.mol.GetConformer().GetPositions()) for m in (a, b))
    assert np.allclose(xa, xb)
    near = W.near_bonds(a.mol, 3)
    heavy = np.array([at.GetAtomicNum() > 1 for at in a.mol.GetAtoms()])
    d = np.linalg.norm(xa[:, None] - xa[None], axis=-1)
    for i in range(len(xa)):
        for j in range(i + 1, len(xa)):
            if j not in near[i]:
                assert d[i, j] >= W._limit(heavy, i, j) - 1e-6


def test_chirality_survives_the_walk():
    spec = P.PolymerSpec(PS, 8, tacticity="isotactic")
    ch = P.build_chain(P.PolymerSpec(PS, 8, tacticity="isotactic", conformation="etkdg"))
    walked = P.build_chain(P.PolymerSpec(PS, 8, tacticity="isotactic", conformation="walk"))
    assert walked.system.meta["polymer"]["conformation"] == "walk"
    assert P.tacticity_of(walked) == P.tacticity_of(ch)
    assert spec.conformation == "auto" and not P.use_walk("auto", 150) and P.use_walk("auto", 250)


def test_conformers_differ():
    ch = P.build_chain(P.PolymerSpec(NR, 16, conformation="walk"))
    shapes = P.conformers(ch, 3, optimise=False)
    assert len(shapes) == 3 and shapes[0] is ch.system
    assert not np.allclose(shapes[1].positions, shapes[2].positions)
    assert all(s.n_atoms == ch.system.n_atoms for s in shapes)


@pytest.mark.slow
def test_nr_40mer_size_is_unfolded():
    """40-unit cis-polyisoprene: Ree²/Rg² near the Gaussian 6 (ETKDG alone gave 1.75)."""
    mol, s0, e0 = _embedded(P.PolymerSpec(NR, 40), 40)
    R, tables = [], None
    for seed in range(1, 13):
        r = W.walk(mol, s0, e0, seed=seed, tables=tables)
        tables = r.tables
        R.append(W.size(r.mol, s0, e0))
    R = np.array(R)
    ratio = (R[:, 0] ** 2).mean() / (R[:, 1] ** 2).mean()
    assert 4.0 < ratio < 9.0
