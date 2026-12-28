"""OPLS-AA from the user's local LigParGen (plugin ``oplsaa_lpg``): typing, BOSS-estimated terms as an opt-in, the
licence rule (BOSS's files never kept), labels that mean one set of values, and the reference energy check against
LigParGen's own LAMMPS files. No LigParGen output is stored in the repository (BOSS licence, clause 4): every test runs
the local install and is skipped without it."""

import pytest

from molforge.core import workflow as wf
from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.ff import plugins


def test_plugin_registered_with_opls_conventions_and_cm1a_charges():
    p = plugins.get("oplsaa_lpg")
    c = p.conventions()
    assert (c.mix, c.lj_14, c.coul_14, c.improper_style) == ("geometric", 0.5, 0.5, "cvff")
    assert set(p.charge_methods()) == {"cm1a-lbcc", "cm1a"}
    assert plugins.check_mixture(["oplsaa", "oplsaa_lpg"]) is not None       # the same OPLS-AA


def test_missing_install_is_reported_with_where_to_get_it(monkeypatch, tmp_path):
    from molforge.core import tools
    monkeypatch.setenv("MOLFORGE_LIGPARGEN", str(tmp_path / "nowhere" / "ligpargen.cmd"))
    tools.ligpargen.cache_clear()
    try:
        with pytest.raises(FileNotFoundError, match="MOLFORGE_LIGPARGEN"):
            wf.parametrize(from_smiles("CCO", "eth"), "cm1a-lbcc", version="oplsaa_lpg", workdir=tmp_path / "w")
    finally:
        monkeypatch.delenv("MOLFORGE_LIGPARGEN")
        tools.ligpargen.cache_clear()


@pytest.mark.ligpargen
def test_ethanol_types_cleanly_and_boss_files_are_not_kept(tmp_path):
    s = from_smiles("CCO", "eth")
    r = wf.parametrize(s, "cm1a-lbcc", version="oplsaa_lpg", workdir=tmp_path)
    assert r.ok and not r.analog_terms
    assert {"CT", "HC", "OH", "HO"} <= {x.split("~")[0] for x in s.atoms["gaff_type"]}
    assert abs(s.net_charge()) < 1e-4 and "CM1A-LBCC" in s.meta["charges"]["method"]
    left = {p.name for p in tmp_path.rglob("*")}
    assert not left & {"oplsaa.sb", "oplsaa.par", "org1box", "org2box", "watbox"}


@pytest.mark.ligpargen
@pytest.mark.parametrize("smiles", ["CCOC(=O)OC", "COC(=O)OC"])
def test_carbonate_angle_boss_estimated_is_an_opt_in(smiles, tmp_path):
    s = from_smiles(smiles, "carbonate")
    r = wf.parametrize(s, "cm1a-lbcc", version="oplsaa_lpg", workdir=tmp_path / "a")
    errs = [i for i in r.issues if i.severity == "error"]
    assert not r.ok and errs and "estimated by BOSS" in errs[0].message and "analog" in errs[0].fix.lower()
    s = from_smiles(smiles, "carbonate")
    r = wf.parametrize(s, "cm1a-lbcc", version="oplsaa_lpg", allow_analogs=True, workdir=tmp_path / "b")
    assert r.ok and len(r.analog_terms) == 1 and r.analog_terms[0].startswith("OS-C-OS")
    est = [t for t in s.types["angle"] if t.provenance and t.provenance.analog]
    assert [t.label.split(":")[0] for t in est] == ["OS-C-OS"] and est[0].label.split(":")[1].startswith("est")


@pytest.mark.ligpargen
@pytest.mark.lammps
@pytest.mark.parametrize("smiles", ["CCO", "CCOC(=O)OC"])
def test_lammps_energy_equals_ligpargens_own_files(smiles, tmp_path):
    from molforge.core.ff.plugins.ligpargen import energy_check
    s = from_smiles(smiles, "m")
    wf.parametrize(s, "cm1a-lbcc", version="oplsaa_lpg", allow_analogs=True, workdir=tmp_path / "ff")
    e = energy_check(s, tmp_path / "ff" / "lpg", tmp_path / "check")
    assert e["ok"], e["difference"]


@pytest.mark.ligpargen
@pytest.mark.foyer
@pytest.mark.packmol
def test_box_with_foyer_opls_and_ligpargen_molecules(tmp_path):
    emc, eth = from_smiles("CCOC(=O)OC", "emc"), from_smiles("CCO", "eth")
    wf.parametrize(emc, "cm1a-lbcc", version="oplsaa_lpg", allow_analogs=True, workdir=tmp_path / "a")
    wf.parametrize(eth, "opls", version="oplsaa", workdir=tmp_path / "b")
    box = wf.pack_mixture([(emc, 3), (eth, 3)], density=0.9, seed=1).system
    assert box.meta["forcefields"]["plugins"] == ["oplsaa", "oplsaa_lpg"]
    assert box.meta["styles"]["improper_style"] == "cvff"


@pytest.mark.ligpargen
def test_ion_needs_cm1a_not_lbcc(tmp_path):
    with pytest.raises(plugins.ForceFieldError, match="neutral molecules only"):
        wf.parametrize(from_smiles("CC(=O)[O-]", "acetate"), "cm1a-lbcc", version="oplsaa_lpg", workdir=tmp_path)
    s = from_smiles("CC(=O)[O-]", "acetate")
    r = wf.parametrize(s, "cm1a", version="oplsaa_lpg", allow_analogs=True, workdir=tmp_path / "b")
    assert r.ok and abs(s.net_charge() + 1) < 1e-3


@pytest.mark.ligpargen
def test_siloxane_types_from_boss_tables(tmp_path):
    # BOSS's OPLS-AA has silane/siloxane entries (GAFF2 refuses Si): every term from its tables, none estimated
    s = from_smiles("C[Si](C)(C)O[Si](C)(C)C", "hmds")
    r = wf.parametrize(s, "cm1a-lbcc", version="oplsaa_lpg", workdir=tmp_path)
    assert r.ok and not r.analog_terms and "Si" in set(s.atoms["gaff_type"])


@pytest.mark.ligpargen
@pytest.mark.parametrize("smiles,cm,word", [("[Zn+2]", "cm1a", "Zn"), ("C[CH2]", "cm1a-lbcc", "unpaired")])
def test_boss_precheck_refusal_reads_plainly(smiles, cm, word, tmp_path):
    r = wf.parametrize(from_smiles(smiles, "m"), cm, version="oplsaa_lpg", workdir=tmp_path)
    errs = [i for i in r.issues if i.severity == "error"]
    assert not r.ok and word in errs[0].message and "{" not in errs[0].message and errs[0].where


@pytest.mark.ligpargen
@pytest.mark.parametrize("with_classes", [True, False])
def test_folder_import_rebuilds_the_molecule(with_classes, tmp_path):
    import shutil

    from molforge.core.ff.plugins.ligpargen import import_folder
    wf.parametrize(from_smiles("CCOC(=O)OC", "emc"), "cm1a-lbcc", version="oplsaa_lpg", allow_analogs=True,
                   workdir=tmp_path / "run")
    out = tmp_path / "files"
    out.mkdir()
    for f in (tmp_path / "run" / "lpg").iterdir():
        if f.suffix in (".lmp", ".log") or (with_classes and f.name.endswith((".z", ".gmx.itp"))):
            shutil.copy(f, out / f.name)
    r = import_folder(out)
    assert not r.ok and r.system.meta["smiles"] == "CCOC(=O)OC"
    r = import_folder(out, allow_analogs=True)
    assert r.ok and "CM1A-LBCC" in r.system.meta["charges"]["method"]
    labels = [t.label for t in r.system.types["angle"]]
    if with_classes:                               # the same single estimate as the local run
        assert sum(":est" in x for x in labels) == 1
    else:                                          # nothing to check against: every term labelled unchecked
        assert all(":unc" in x for x in labels)


def test_folder_import_refuses_a_folder_without_ligpargen_files(tmp_path):
    from molforge.core.ff.plugins.ligpargen import import_folder
    with pytest.raises(plugins.ForceFieldError, match="lammps.lmp"):
        import_folder(tmp_path)
