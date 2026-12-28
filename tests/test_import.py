"""Structure import (Phase 3a.1): every format, bond perception, charges, hydrogens, stereochemistry."""
import json
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from molforge.core.build.rdkit_bridge import from_smiles, stereo_smiles, system_from_rdkit
from molforge.core.io import importers as im

FIX = Path(__file__).parent / "fixtures" / "import"

# Perception set: SMILES and total charge. Includes the user's monomers (DGEBA, IPDA, EGDGE, HMDA, the disulfide),
# hypervalent S and P, charge-separated groups, ions and stereo (R/S, ring cis/trans, E/Z).
PERCEPTION = {
    "ethanol": ("CCO", 0), "benzene": ("c1ccccc1", 0), "styrene": ("C=Cc1ccccc1", 0),
    "DGEBA": ("CC(C)(c1ccc(OC[C@@H]2CO2)cc1)c1ccc(OC[C@H]2CO2)cc1", 0),
    "IPDA": ("C[C@@]1(CN)C[C@H](N)CC(C)(C)C1", 0), "EGDGE": ("C1OC1COCCOCC1CO1", 0), "HMDA": ("NCCCCCCN", 0),
    "MMA": ("C=C(C)C(=O)OC", 0), "aminophenyl_disulfide": ("Nc1ccc(SSc2ccc(N)cc2)cc1", 0),
    "ethyl_acetate": ("CCOC(C)=O", 0), "dimethyl_disulfide": ("CSSC", 0), "imine": ("C/N=C/c1ccccc1", 0),
    "pyridine": ("c1ccncc1", 0), "caffeine": ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", 0), "DMSO": ("CS(C)=O", 0),
    "dimethyl_sulfone": ("CS(C)(=O)=O", 0), "trimethyl_phosphate": ("COP(=O)(OC)OC", 0),
    "nitrobenzene": ("O=[N+]([O-])c1ccccc1", 0), "acetate": ("CC(=O)[O-]", -1), "methylammonium": ("C[NH3+]", 1),
    "glycine_zwitterion": ("[NH3+]CC(=O)[O-]", 0), "E_2_butene": ("C/C=C/C", 0), "acetonitrile": ("CC#N", 0),
}


def _embedded(smiles: str, name: str, seed: int = 11):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(m, randomSeed=seed)
    AllChem.MMFFOptimizeMolecule(m)
    return system_from_rdkit(m, name), m


def _apart(*smiles: str, name: str = "pair"):
    """Several molecules in one System, 6 Å apart (RDKit embeds the fragments of one SMILES on top of each other)."""
    from molforge.core.model.system import System
    out = System(name)
    x = 0.0
    for k, smi in enumerate(smiles):
        s, _ = _embedded(smi, f"m{k}")
        p = s.positions - s.positions.mean(axis=0)
        out.replicate_molecule(s, [p + np.array([x - p[:, 0].min(), 0, 0])])
        x += np.ptp(p[:, 0]) + 6.0
    return out


def _ref(m) -> str:
    """The SMILES of a 3D structure, stereo from its coordinates (what an import must reproduce)."""
    r = Chem.Mol(m)
    Chem.AssignStereochemistryFrom3D(r)
    return Chem.MolToSmiles(Chem.RemoveHs(r))


@pytest.mark.parametrize("name", list(PERCEPTION))
def test_bond_perception_from_coordinates_only(name, tmp_path):
    """XYZ carries elements and coordinates only: bonds, bond orders, formal charges and stereochemistry all
    come back from the geometry and the total charge."""
    smi, q = PERCEPTION[name]
    s, m = _embedded(smi, name)
    f = im.write_structure(s, tmp_path / f"{name}.xyz")
    r = im.read_structure(f, charge=q)
    assert r.rows[0]["smiles"] == _ref(m), r.report_text()
    assert r.rows[0]["charge"] == q and not r.problems and not r.needs_charge


# the writable formats, with a molecule that has a stereocentre, a double bond and a ring
@pytest.mark.parametrize("fmt", im.WRITE_FORMATS)
def test_round_trip_every_format(fmt, tmp_path):
    s, m = _embedded("C[C@H](N)C(=O)Oc1ccccc1", "probe")
    f = im.write_structure(s, tmp_path / f"probe.{fmt}")
    r = im.read_structure(f, charge=0)
    assert len(r.molecules) == 1 and r.rows[0]["smiles"] == _ref(m)
    got = r.molecules[0]
    assert got.n_atoms == s.n_atoms
    c = lambda x: np.sort(x - x.mean(axis=0), axis=0)          # CIF puts the molecule in its cell: compare centred
    assert np.abs(c(got.positions) - c(s.positions)).max() < 2e-3   # coordinates kept
    assert got.meta["import"]["format"] == fmt


@pytest.mark.amber
def test_round_trip_lammps_data(tmp_path):
    """A LAMMPS data file: elements from the masses, molecules whole again, each molecule's charge from its
    partial charges, the cell kept."""
    from molforge.core import workflow as wf
    from molforge.core.io.lammps_data import write_data
    mol = from_smiles("CC(=O)[O-]", "acetate")
    wf.parametrize(mol, "gasteiger", workdir=tmp_path / "ff")
    box = wf.pack_box(mol, 6, 0.6, workdir=tmp_path / "pack").system
    f = write_data(box, tmp_path / "data.acetate", "full")
    r = im.read_structure(f)
    assert r.species() == [("CC(=O)[O-]", 6)] and not r.needs_charge
    assert r.combined.cell is not None and np.allclose(r.combined.cell.matrix, box.cell.matrix)
    for s in r.molecules:                                  # whole: no bond longer than 2 Å after unwrapping
        b = s.topology["bonds"]["atoms"]
        assert np.linalg.norm(s.positions[b[:, 0]] - s.positions[b[:, 1]], axis=1).max() < 2.0


def test_the_charge_is_asked_for(tmp_path):
    s, _ = _embedded("CC(=O)[O-]", "acetate")
    f = im.write_structure(s, tmp_path / "acetate.xyz")
    r = im.read_structure(f)                                   # no charge given: assumed 0, flagged
    assert r.needs_charge and r.assumed_charge == 0
    assert r.problems and ("charge" in r.problems[0] or "unpaired" in r.problems[0])   # an anion read as neutral
    assert not r.missing_h                                     # ... is a charge problem, not missing hydrogens
    ok = im.read_structure(f, charge=-1)
    assert ok.rows[0]["smiles"] == "CC(=O)[O-]" and not ok.problems and not ok.needs_charge
    # the XYZ comment line can state it
    lines = f.read_text().splitlines()
    lines[1] = "acetate charge=-1"
    f.write_text("\n".join(lines) + "\n")
    assert not im.read_structure(f).needs_charge


def test_qm_outputs_give_geometry_and_charge():
    orca = im.read_structure(FIX / "ethanol_orca6.out")        # a real ORCA 6.0.1 output, trimmed
    assert orca.format == "orca" and orca.rows[0]["smiles"] == "CCO" and not orca.needs_charge
    g = im.read_structure(FIX / "acetate_gaussian16.log")      # Gaussian 16 layout, charge -1 in the file
    assert g.format == "gaussian" and g.rows[0]["smiles"] == "CC(=O)[O-]" and g.rows[0]["charge"] == -1
    from ase.io import read as ase_read  # an independent reader agrees on the geometry
    a = ase_read(FIX / "acetate_gaussian16.log", format="gaussian-out")
    assert np.abs(a.get_positions() - g.combined.positions).max() < 1e-6
    with pytest.raises(im.StructureImportError):
        im.read_structure(FIX / "ethanol_orca6.out", fmt="gaussian")


def test_add_hydrogens_to_a_heavy_atom_structure(tmp_path):
    s = _apart("CCO", "c1ccccc1")
    heavy = s.copy()
    heavy.delete_atoms(np.flatnonzero(heavy.atoms["element"] == 1))
    f = im.write_structure(heavy, tmp_path / "heavy.pdb")
    r = im.read_structure(f, charge=0)
    assert r.missing_h and any("hydrogens" in p for p in r.problems)
    h = im.read_structure(f, add_hydrogens=True)
    assert h.added_h == 12 and sorted(x for x, _ in h.species()) == ["CCO", "c1ccccc1"]
    assert "Open Babel" in h.reader


def test_multi_molecule_files_choose_one_or_keep_all(tmp_path):
    f = tmp_path / "three.sdf"
    with Chem.SDWriter(str(f)) as w:
        for smi, name in (("CCO", "ethanol"), ("c1ccccc1", "benzene"), ("CC(=O)O", "acetic_acid")):
            m = Chem.AddHs(Chem.MolFromSmiles(smi))
            AllChem.EmbedMolecule(m, randomSeed=3)
            m.SetProp("_Name", name)
            w.write(m)
    r = im.read_structure(f)
    assert [x.name for x in r.molecules] == ["ethanol", "benzene", "acetic_acid"]
    assert r.combined.n_atoms == sum(x.n_atoms for x in r.molecules)
    assert len(set(r.combined.molecule_ids())) == 3
    # one record holding two molecules (a dimer in an XYZ file) is split into its bonded fragments
    s = _apart("CCO", "O", name="dimer")
    r2 = im.read_structure(im.write_structure(s, tmp_path / "dimer.xyz"), charge=0)
    assert sorted(x for x, _ in r2.species()) == ["CCO", "O"] and len(r2.molecules) == 2


def test_stereochemistry_is_read_from_3d_and_kept(tmp_path):
    for smi in ("C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O", "C/C=C\\C", "C[C@H]1CC[C@@H](C)CC1"):
        s, m = _embedded(smi, "x")
        for fmt in ("xyz", "pdb", "mol"):
            r = im.read_structure(im.write_structure(s, tmp_path / f"x.{fmt}"), charge=0)
            assert r.rows[0]["smiles"] == _ref(m) == stereo_smiles(r.molecules[0]), (smi, fmt)
    r = im.read_structure(im.write_structure(_embedded("C[C@H](N)C(=O)O", "ala")[0], tmp_path / "ala.xyz"), charge=0)
    assert "S" in r.rows[0]["stereo"]


def test_bondless_pdb_is_perceived(tmp_path):
    s, m = _embedded("CC(=O)Nc1ccc(O)cc1", "paracetamol")
    text = Chem.MolToPDBBlock(Chem.Mol(m), flavor=0)
    text = "\n".join(ln for ln in text.splitlines() if not ln.startswith("CONECT")) + "\n"
    f = tmp_path / "nobonds.pdb"
    f.write_text(text)
    r = im.read_structure(f, charge=0)
    assert r.rows[0]["smiles"] == _ref(m) and any("distances" in n for n in r.notes)


def test_cml_both_forms(tmp_path):
    arr = """<?xml version="1.0"?>
<cml><molecule id="water" title="water">
 <atomArray atomID="a1 a2 a3" elementType="O H H" x3="0.0 0.9572 -0.2400" y3="0.0 0.0 0.9266" z3="0 0 0"/>
 <bondArray atomRef1="a1 a1" atomRef2="a2 a3" order="1 1"/>
</molecule></cml>"""
    f = tmp_path / "water.cml"
    f.write_text(arr)
    r = im.read_structure(f)
    assert r.rows[0]["smiles"] == "O" and r.molecules[0].name == "water"
    s, m = _embedded("c1ccncc1", "pyridine")
    text = im.cml_text(s).replace('order="2"', 'order="A"').replace('order="1"', 'order="1"')
    g = tmp_path / "pyridine.cml"
    g.write_text(text)
    assert im.read_structure(g).rows[0]["smiles"] == "c1ccncc1"


def test_cif_molecules_cut_by_the_cell_are_made_whole(tmp_path):
    from ase import Atoms
    from ase.io import write as ase_write
    s, m = _embedded("CC(=O)O", "acetic_acid")
    L = 8.0
    pos = s.positions - s.positions.mean(axis=0) + np.array([0.3, 4.0, 4.0])     # straddles x = 0
    a = Atoms(numbers=s.atoms["element"].astype(int), positions=pos, cell=np.eye(3) * L, pbc=True)
    a.wrap()
    ase_write(tmp_path / "acid.cif", a, format="cif")
    r = im.read_structure(tmp_path / "acid.cif", charge=0)
    assert r.rows[0]["smiles"] == "CC(=O)O" and r.combined.cell is not None
    got = r.molecules[0]
    b = got.topology["bonds"]["atoms"]
    assert np.linalg.norm(got.positions[b[:, 0]] - got.positions[b[:, 1]], axis=1).max() < 1.7


def test_avogadro_cjson(tmp_path):
    """Chemical JSON as Avogadro 2 writes it (no MolForge extension)."""
    s, m = _embedded("CC=O", "acetaldehyde")
    b = s.topology["bonds"]
    d = {"chemicalJson": 1, "name": "acetaldehyde",
         "atoms": {"elements": {"number": s.atoms["element"].astype(int).tolist()},
                   "coords": {"3d": s.positions.ravel().tolist()}},
         "bonds": {"connections": {"index": b["atoms"].ravel().astype(int).tolist()},
                   "order": [int(o) for o in b["order"]]}}
    f = tmp_path / "acetaldehyde.cjson"
    f.write_text(json.dumps(d))
    r = im.read_structure(f)
    assert r.rows[0]["smiles"] == "CC=O" and not r.needs_charge


def test_report_names_what_was_done(tmp_path):
    s, _ = _embedded("CCO", "ethanol")
    r = im.read_structure(im.write_structure(s, tmp_path / "e.xyz"), charge=0)
    text = r.report_text()
    for want in ("XYZ", "C2H6O", "charge +0", "8 single bonds", "SMILES CCO", "interatomic distances"):
        assert want in text, want
    rep = r.report()
    assert rep["molecules"] == 1 and rep["species"] == [("CCO", 1)] and rep["hydrogens_added"] == 0


def test_bad_files_are_refused(tmp_path):
    f = tmp_path / "bad.xyz"
    f.write_text("3\nwater\nO 0 0 0\nH 1 0 0\n")
    with pytest.raises(im.StructureImportError):
        im.read_structure(f)
    g = tmp_path / "x.out"
    g.write_text("not a QM output\n")
    with pytest.raises(im.StructureImportError):
        im.read_structure(g)
    with pytest.raises(im.StructureImportError):
        im.read_structure(tmp_path / "missing.pdb")


@pytest.mark.parametrize("smiles,n_atoms", [("C[C@@H](C(=O)[O-])[NH3+]", 13), ("C/C=C/C", 12), ("C/C=C\C", 12)])
def test_2d_molfile_is_built_in_3d_like_the_sketcher(tmp_path, smiles, n_atoms):
    """A drawing saved as a 2D molfile (Ketcher, ChemDraw, ...): hydrogens from the valences, a 3D embedding and the
    drawn stereochemistry kept, as the window's sketcher does (``molforge import drawing.mol``)."""
    m = Chem.MolFromSmiles(smiles)
    AllChem.Compute2DCoords(m)
    f = tmp_path / "drawing.mol"
    f.write_text(Chem.MolToMolBlock(m))
    r = im.read_structure(f)
    (s,) = r.molecules
    assert len(s.positions) == n_atoms and not r.problems
    assert np.ptp(np.asarray(s.positions)[:, 2]) > 0.5           # not flat
    assert stereo_smiles(s) == Chem.CanonSmiles(smiles)
    assert any("2D drawing" in n for n in r.notes)
