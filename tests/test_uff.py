"""ADR-0043: UFF from RDKit. Typing with RDKit's labels and parameters, the LAMMPS forms (the hybrid angle styles,
torsions shared about a bond, inversions about three axes), refusals, and the reference check: LAMMPS on MolForge's
files against RDKit's own UFF energy, at and away from the embedded geometry."""
from __future__ import annotations

import math

import numpy as np
import pytest

from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.ff import plugins
from molforge.core.ff.lammps_params import style_block, write_params
from molforge.core.ff.plugins import uff


def test_the_plugin_and_its_conventions():
    p = plugins.get("uff")
    c = p.conventions()
    assert (p.family, c.mix, c.special_bonds, c.lj_14, c.coul_14) == ("generic", "geometric", "lj/coul 0.0 0.0 1.0",
                                                                         1.0, 1.0)
    assert p.version.startswith("RDKit ") and p.default_charge_method() == "resp"
    assert set(p.requires()["styles"]["angle"]) == {"fourier", "cosine/periodic"}


def test_torsion_and_inversion_forms_follow_rdkit():
    assert uff.torsion_form("SP3", "SP3", 6, 6, 1.0, False) == (3, -1.0)
    assert uff.torsion_form("SP3", "SP3", 8, 16, 1.0, False) == (2, -1.0)       # group 6 single bond
    assert uff.torsion_form("SP2", "SP2", 6, 6, 1.5, True) == (2, 1.0)
    assert uff.torsion_form("SP2", "SP3", 6, 6, 1.0, False) == (6, 1.0)
    assert uff.torsion_form("SP2", "SP3", 6, 8, 1.0, False) == (2, -1.0)        # sp3 O beside an sp2 C
    assert uff.torsion_form("SP3", "SP2", 6, 6, 1.0, True) == (3, -1.0)         # propene-like
    c0, c1, c2 = uff.inversion_coefficients(15)
    w0 = math.radians(84.4339)
    assert c0 + c1 * math.cos(w0) + c2 * math.cos(2 * w0) == pytest.approx(0.0, abs=1e-12)   # minimum at w0
    assert uff.inversion_coefficients(6) == (1.0, -1.0, 0.0)


def test_typing_writes_hybrid_angles_and_rdkits_labels(tmp_path):
    s = from_smiles("C=Cc1ccccc1", "styrene")
    r = plugins.get("uff").type(s)
    assert r.ok, [str(i) for i in r.issues]
    assert set(s.atoms["gaff_type"]) == {"C_R", "H_"}                          # the vinyl group is conjugated
    assert {t.style for t in s.types["angle"]} == {"cosine/periodic"}          # every centre is sp2
    assert len(s.topology["impropers"]["atoms"]) == 8                           # one per sp2 carbon
    hmdso = from_smiles("C[Si](C)(C)O[Si](C)(C)C", "hmdso")
    assert plugins.get("uff").type(hmdso).ok and {"Si3", "O_3", "C_3"} <= set(hmdso.atoms["gaff_type"])
    nma = from_smiles("CC(=O)NC", "nma")                                         # sp3 and sp2 centres: hybrid
    assert plugins.get("uff").type(nma).ok
    assert "angle_style     hybrid fourier cosine/periodic" in style_block(nma) or \
        "angle_style     hybrid cosine/periodic fourier" in style_block(nma)
    text = write_params(nma, tmp_path / "nma.params").read_text(encoding="utf-8")
    assert "angle_coeff 1 fourier " in text or "angle_coeff 1 cosine/periodic " in text
    assert "improper_coeff 1 " in text and text.count("improper_coeff") == 2   # the C=O carbon and the N


def test_torsions_about_a_triple_bond_are_left_out_and_shares_add_up():
    s = from_smiles("CC#N", "mecn")
    assert plugins.get("uff").type(s).ok and len(s.topology["dihedrals"]["atoms"]) == 0
    e = from_smiles("CC", "ethane")
    assert plugins.get("uff").type(e).ok
    k = [e.types["dihedral"][t].params[0] for t in e.topology["dihedrals"]["type"]]
    assert len(k) == 9 and sum(k) * 2 == pytest.approx(2.119, abs=1e-3)       # V = 2.119 for C_3-C_3, shared by 9


def test_refusals():
    r = plugins.get("uff").type(from_smiles("C1=CC1", "cyclopropene"))
    assert not r.ok and "3- or 4-membered ring" in str(r.issues[0])


@pytest.mark.lammps
@pytest.mark.parametrize("smiles", ["C[Si](C)(C)O[Si](C)(C)C", "COB(OC)OC", "CC(=O)NC", "C=Cc1ccccc1", "CC#N",
                                    "COP(=O)(OC)OC", "CP(C)C", "CS(C)=O"])
def test_lammps_reproduces_rdkits_uff_energy(smiles, tmp_path):
    """ADR-0043 a: MolForge's LAMMPS files give RDKit's UFF energy, at the embedded geometry and distorted by
    0.12 Å per coordinate (every term loaded, the inversions too)."""
    s = from_smiles(smiles, "m")
    assert plugins.get("uff").type(s).ok
    c = uff.energy_check(s, tmp_path / "eq")
    assert c["ok"], c["difference"]
    t = s.copy()
    t.atoms["position"] = s.positions + np.random.default_rng(7).normal(0, 0.12, s.positions.shape)
    c = uff.energy_check(t, tmp_path / "distorted")
    assert c["ok"] and c["rdkit_total"] > 50.0, (c["difference"], c["rdkit_total"])


@pytest.mark.lammps
def test_own_mixing_keeps_uffs_geometric_rule_under_the_boxs_arithmetic_one(tmp_path, monkeypatch):
    """ADR-0043 c: in a box mixed by GAFF2's arithmetic rule, pairs of two UFF atom types keep UFF's geometric rule
    through explicit pair_coeff i j lines, so the UFF molecules' own van der Waals energy is unchanged."""
    import dataclasses

    from molforge.core.ff.lammps_params import own_mixing_pairs
    s = from_smiles("C[Si](C)(C)O[Si](C)(C)C", "hmdso")
    assert plugins.get("uff").type(s).ok
    geometric = uff.energy_check(s, tmp_path / "geo")["lammps"]["vdw"]
    monkeypatch.setattr(uff, "UFF_CONVENTIONS", dataclasses.replace(uff.UFF_CONVENTIONS, mix="arithmetic"))
    arithmetic = uff.energy_check(s, tmp_path / "ari")["lammps"]["vdw"]
    assert abs(arithmetic - geometric) > 1e-3                      # the rules differ for HMDSO's C, O, Si, H
    s.meta["forcefields"] = {"plugins": ["gaff2", "uff"], "own_mixing": {
        "plugin": "uff", "rule": "geometric", "labels": sorted(set(s.atoms["gaff_type"]))}}
    assert len(own_mixing_pairs(s)) == 6                           # 4 labels: C_3, H_, O_3, Si3
    kept = uff.energy_check(s, tmp_path / "own")["lammps"]["vdw"]
    assert kept == pytest.approx(geometric, abs=1e-6)


def test_a_mixed_uff_gaff2_box_packs_labels_and_runs(tmp_path):
    """ADR-0043 c: a UFF molecule beside GAFF2 ones packs under the documented combination: GAFF2's styles and 1-4
    scaling, hybrid bonded styles, UFF's own mixing among its types, the label in the parameter file; LAMMPS runs
    it. Preview charges on one side only are refused."""
    from molforge.core import tools
    from molforge.core.build.packmol import PackSpec, pack
    from molforge.core.ff.charges import ChargeResult, apply, gasteiger
    from molforge.core.ff.plugins.base import MixingError
    from molforge.core.io.lammps_data import write_data
    for t in (tools.amberhome(), tools.packmol(), tools.lammps()):
        if not t.ok:
            pytest.skip(f"{t.name} not installed")
    a = from_smiles("C[Si](C)(C)C", "tms")
    b = from_smiles("CCO", "ethanol")
    assert plugins.get("uff").type(a).ok and plugins.get("gaff2").type(b).ok
    for m in (a, b):
        apply(m, gasteiger(m))
    box = pack([PackSpec(a, 6), PackSpec(b, 6)], density_g_cm3=0.4, workdir=tmp_path / "pk").system
    ff = box.meta["forcefields"]
    assert ff["plugins"] == ["gaff2", "uff"] and ff["own_mixing"]["labels"] == ["C_3", "H_", "Si3"]
    st = {ln.split()[0]: ln.split(None, 1)[1] for ln in style_block(box)}
    assert st["special_bonds"] == "amber" and st["pair_modify"] == "mix arithmetic"
    assert st["angle_style"].startswith("hybrid") and st["dihedral_style"].startswith("hybrid")
    write_data(box, tmp_path / "box.data", "full")
    text = write_params(box, tmp_path / "box.params").read_text(encoding="utf-8")
    assert "# LABEL: mixed force fields (UFF + GAFF2)" in text and text.count("geometric mean (uff)") == 3
    (tmp_path / "box.in").write_text("\n".join(style_block(box) + ["read_data box.data", "include box.params",
                                                                   "run 0"]) + "\n", encoding="utf-8")
    r = tools.run([tools.lammps().require(), "-in", "box.in", "-log", "box.log", "-screen", "none"], cwd=tmp_path,
                  timeout=300)
    assert r.returncode == 0, (tmp_path / "box.log").read_text(encoding="utf-8", errors="replace")[-600:]
    apply(b, ChargeResult(b.atoms["charge"], "RESP HF/6-31G* (test)", ""))
    with pytest.raises(MixingError, match="preview"):
        pack([PackSpec(a, 2), PackSpec(b, 2)], density_g_cm3=0.4, workdir=tmp_path / "pk2")


def test_scaling_check_measures_what_gaff2s_1_4_scaling_does(tmp_path):
    """ADR-0043 c follow-up: conformer energies of a UFF molecule under UFF's full 1-4 pairs and under GAFF2's
    scaling. Trimethyl borate's two minima move against each other (polar 1-4 pairs about the B-O bonds); methane
    has no 1-4 pair and does not move."""
    from molforge.core import tools
    from molforge.core.ff.charges import apply, gasteiger
    if not tools.lammps().ok:
        pytest.skip("LAMMPS not installed")
    b = from_smiles("COB(OC)OC", "tmb")
    assert plugins.get("uff").type(b).ok
    apply(b, gasteiger(b))
    r = uff.scaling_check(b, tmp_path / "b", conformers=20, seed=61453)
    assert r["distinct_minima"] >= 2 and r["spread_uff_kcal"] > 1.0 and r["max_shift_kcal"] > 0.1
    assert all(abs(x["shift"] - (x["dE_gaff2"] - x["dE_uff"])) < 1e-9 for x in r["rows"])
    m = from_smiles("C", "methane")
    assert plugins.get("uff").type(m).ok
    r = uff.scaling_check(m, tmp_path / "m", conformers=3, seed=3)
    assert r["max_shift_kcal"] < 1e-6 and not r["lowest_changes"] and "well below RT" in r["text"]


def test_a_pdms_chain_takes_uff_types_and_the_oligomers_charges():
    """ADR-0043 d/e: the polymer builder with UFF (PDMS, trimethylsilyl ends): the 3-mer is typed and charged, the
    chain is typed by UFF directly and must agree with the 3-mer's types; each repeat unit is neutral."""
    from molforge.core.build import polymer as pm
    spec = pm.PolymerSpec("[*:1][Si](C)(C)O[*:2]", 8, "[*]C", "[*][Si](C)(C)C", "none", 61453, "pdms")
    chain, res, _ = pm.parametrize_chain(spec, "gasteiger", "shift", None, forcefield="uff")
    s = chain.system
    assert res.ok and s.n_atoms == 97 and s.meta["forcefield"]["plugin"] == "uff"
    assert set(s.atoms["gaff_type"]) == {"C_3", "H_", "O_3", "Si3"}
    assert all(abs(float(s.atoms["charge"][b].sum())) < 1e-9 for b in chain.blocks())
