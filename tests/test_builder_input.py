"""One molecule, five ways in (Phase 3a.1): ethanol drawn in 3D, imported from XYZ, PDB and MOL files, and built
from SMILES must give the same canonical SMILES, the same GAFF2 types and the same RESP charges.

Atom order differs between the routes (the drawing adds atoms as they are clicked; files keep their own
order), so atoms are compared by symmetry class (RDKit canonical ranks without tie breaking): every
class must hold the same types, and the same charges within ``CHARGE_TOL``. The imported files start
from a different geometry (another embedding, a gauche C-C-O-H) than the SMILES route; the RESP pipeline
(xtb conformers, HF ranking, HF optimisation of the lowest) must still arrive at the same charges."""
import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from molforge.core import workflow as wf
from molforge.core.build.editor import DrawController, Editor, Hit
from molforge.core.build.rdkit_bridge import from_smiles, rdkit_from_system, stereo_smiles, system_from_rdkit
from molforge.core.io import importers as im
from molforge.core.model.commands import CommandStack
from molforge.core.model.system import System

CHARGE_TOL = 2e-3       # e; RESP charges are fitted to 4 decimals, the HF minima found from different starts agree


def _drawn() -> System:
    s = System("drawn")
    ed = Editor(CommandStack(s))
    dc = DrawController(ed)
    dc.press(Hit("empty", point=np.zeros(3)))
    dc.release(Hit("empty", point=np.zeros(3)))
    c1 = ed.uid(0)
    dc.press(Hit("atom", c1))
    dc.release(Hit("empty", point=np.array([1.5, 0.3, 0.0])))
    c2 = ed.uid([i for i in range(ed.s.n_atoms) if ed.s.atoms["element"][i] == 6][1])
    dc.element = 8
    dc.press(Hit("atom", c2))
    dc.release(Hit("empty", point=np.array([2.4, 1.2, 0.0])))
    ed.clean_up()
    return ed.s


def _file_geometry() -> System:
    m = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(m, randomSeed=2024)
    conf = m.GetConformer()
    h = next(a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() == 1 and a.GetNeighbors()[0].GetAtomicNum() == 8)
    Chem.rdMolTransforms.SetDihedralDeg(conf, 0, 1, 2, h, 65.0)        # gauche, not the anti minimum
    return system_from_rdkit(m, "file")


def _classes(s: System) -> list[tuple[int, str, float]]:
    ranks = list(Chem.CanonicalRankAtoms(rdkit_from_system(s), breakTies=False))
    return sorted((int(r), str(t), float(q)) for r, t, q in zip(ranks, s.atoms["gaff_type"], s.atoms["charge"]))


@pytest.mark.orca
@pytest.mark.amber
@pytest.mark.slow
def test_ethanol_is_the_same_molecule_by_every_route(tmp_path):
    geo = _file_geometry()
    routes = {"smiles": from_smiles("CCO", "ethanol"), "drawn": _drawn()}
    for fmt in ("xyz", "pdb", "mol"):
        f = im.write_structure(geo, tmp_path / f"ethanol.{fmt}")
        routes[fmt] = im.read_structure(f, charge=0).molecules[0]
    out = {}
    for name, s in routes.items():
        s.name = f"ethanol_{name}"
        res = wf.parametrize(s, "resp", workdir=tmp_path / name)
        assert res.ok, (name, res.issues)
        out[name] = (stereo_smiles(s), _classes(s), s.meta["charges"])
    ref_smiles, ref, _ = out["smiles"]
    assert ref_smiles == "CCO"
    for name, (smi, cls, meta) in out.items():
        assert smi == ref_smiles, name
        assert [(r, t) for r, t, _ in cls] == [(r, t) for r, t, _ in ref], name          # same GAFF2 types
        dq = max(abs(q - q0) for (_, _, q), (_, _, q0) in zip(cls, ref))
        print(f"ethanol route {name}: {smi}; types {sorted({t for _, t, _ in cls})}; "
              f"largest RESP charge difference from SMILES {dq:.5f} e")
        assert dq < CHARGE_TOL, f"{name}: RESP charges differ from the SMILES route by up to {dq:.4f} e"
