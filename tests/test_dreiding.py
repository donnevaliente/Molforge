"""DREIDING (ADR-0043, Mayo, Olafson, Goddard 1990): typing rules, the LAMMPS terms against the paper's formulas, and
the paper's own Table XI rotational barriers."""
import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from molforge.core import tools
from molforge.core.build.rdkit_bridge import system_from_rdkit
from molforge.core.ff import plugins
from molforge.core.ff.plugins import dreiding as dr

needs_lammps = pytest.mark.skipif(tools.lammps().path is None, reason="LAMMPS not available")


def _system(smiles, seed=7, jiggle=0.0):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(m, randomSeed=seed)
    AllChem.MMFFOptimizeMolecule(m)
    if jiggle:
        rng = np.random.default_rng(3)
        conf = m.GetConformer()
        for k in range(m.GetNumAtoms()):
            p, d = conf.GetAtomPosition(k), rng.normal(0.0, jiggle, 3)
            conf.SetAtomPosition(k, (p.x + d[0], p.y + d[1], p.z + d[2]))
    return m, system_from_rdkit(m, name="x")


def _labels(smiles):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    return [dr.type_atom(a) for a in m.GetAtoms()]


def test_the_plugin_and_its_conventions():
    p = plugins.get("dreiding")
    c = p.conventions()
    assert (c.bond_style, c.angle_style, c.dihedral_style, c.improper_style) == ("harmonic", "harmonic", "harmonic",
                                                                                   "umbrella")
    assert c.mix == "arithmetic" and c.special_bonds == "lj/coul 0.0 0.0 1.0"
    assert next(iter(p.charge_methods())) == "resp"


def test_typing_rules_follow_the_papers_labels():
    assert set(_labels("CC")) == {"C_3", "H_"}
    assert set(_labels("c1ccccc1O")) == {"C_R", "O_R", "H_", "H___HB"}         # footnote 8, polar H
    assert set(_labels("CC(=O)NC")) == {"C_3", "C_R", "O_2", "N_R", "H_", "H___HB"}   # amide resonance
    assert set(_labels("CC=CC#N")) == {"C_3", "C_2", "C_1", "N_1", "H_"}
    assert set(_labels("COB(OC)OC")) == {"B_2", "O_3", "C_3", "H_"}
    assert set(_labels("C[Si](C)(C)O[Si](C)(C)C")) == {"Si3", "O_3", "C_3", "H_"}
    assert set(_labels("c1ccncc1")) == {"C_R", "N_R", "H_"}
    assert set(_labels("CS(=O)(=O)C")) == {"C_3", "S_3", "O_2", "H_"}


def test_torsion_rules():
    assert dr.torsion_rule("C_3", "C_3", "H_", 1.0, False, False, False)[:3] == (2.0, 3, 180.0)        # (a)
    assert dr.torsion_rule("O_3", "O_3", "H_", 1.0, False, False, False)[:3] == (2.0, 2, 90.0)         # (h)
    assert dr.torsion_rule("C_2", "C_2", "H_", 2.0, False, False, False)[:3] == (45.0, 2, 180.0)       # (c)
    assert dr.torsion_rule("C_R", "C_R", "H_", 1.5, True, True, True)[:3] == (25.0, 2, 180.0)          # (d)
    assert dr.torsion_rule("C_R", "C_R", "C_R", 1.0, False, True, True)[:3] == (10.0, 2, 180.0)        # (f)
    assert dr.torsion_rule("C_R", "N_R", "C_R", 1.0, False, True, False)[:3] == (5.0, 2, 180.0)        # (e), fn 8
    assert dr.torsion_rule("C_2", "C_3", "O_2", 1.0, False, False, False)[:3] == (1.0, 6, 0.0)         # (b)
    assert dr.torsion_rule("C_2", "C_3", "H_", 1.0, False, False, False)[:3] == (2.0, 3, 180.0)        # (j)
    assert dr.torsion_rule("C_2", "O_3", "O_2", 1.0, False, False, False)[:3] == (2.0, 2, 180.0)       # (i)
    assert dr.torsion_rule("C_1", "C_3", "H_", 1.0, False, False, False)[0] == 0.0                     # (g)


def test_refusals():
    p = plugins.get("dreiding")
    _, s = _system("CC(=O)[O-]")
    assert not p.type(s).ok                       # a charged resonance group
    _, s = _system("C[Ti](C)(C)C")
    assert not p.type(s).ok                       # an element the paper does not parametrise
    _, s = _system("CC")
    assert not p.type(s, hbond=True).ok           # the hydrogen-bond term is not available yet


@needs_lammps
@pytest.mark.parametrize("smiles", ["CC(=O)NC", "c1ccc(cc1)-c1ccccc1", "COB(OC)OC", "C[Si](C)(C)O[Si](C)(C)C",
                                    "CSC(=O)OC", "c1ccsc1"])
def test_lammps_reproduces_the_papers_formulas(smiles, tmp_path):
    """Distorted geometries, so every term (torsions and inversions included) is far from zero."""
    _, s = _system(smiles, jiggle=0.15)
    assert plugins.get("dreiding").type(s).ok
    c = dr.energy_check(s, tmp_path)
    assert c["ok"], c["difference"]
    assert c["reference"]["torsion"] > 0.5 and c["reference"]["angle"] > 10


@needs_lammps
@pytest.mark.parametrize("smiles,j,k,paper", [("CC", 0, 1, 2.896), ("CO", 0, 1, 2.117), ("NC=O", 0, 1, 24.506),
                                              ("CC=C", 0, 1, 0.753), ("C[Si](C)(C)C", 0, 1, 3.191)])
def test_the_papers_table_xi_barriers(smiles, j, k, paper, tmp_path):
    """Mayo et al. 1990 Table XI, its DREIDING column: relaxed scans about the marked bond."""
    m, s = _system(smiles, seed=11)
    assert plugins.get("dreiding").type(s).ok

    def pick(c, other):
        nb = sorted((a for a in m.GetAtomWithIdx(c).GetNeighbors() if a.GetIdx() != other),
                    key=lambda a: -a.GetAtomicNum())
        return nb[0].GetIdx()
    sc = dr.barrier_scan(s, (pick(j, k), j, k, pick(k, j)), tmp_path, step_deg=15.0)
    assert sc["barrier"] == pytest.approx(paper, abs=0.08)
