"""ADR-0022 step 4: INTERFACE FF (PCFF-IFF). Download on request with its terms shown; IFF's own types and their cross
terms (none, zero by design, as the IFF authors' data files write them); organic typing with PCFF's templates and IFF's
parameters (IFF's water); the PCFF + PCFF-IFF combination and its condition; non-orthogonal .car cells; IFF model
structures against msi2lmp and against the IFF authors' own LAMMPS data files, term by term."""
from __future__ import annotations

import numpy as np
import pytest

from molforge.core.ff import plugins


def test_the_iff_plugin_states_its_terms_and_downloads_only_on_request():
    p = plugins.get("pcff_iff")
    assert p.family == "iff" and p.conventions() is plugins.get("pcff").conventions()
    assert p.licence.startswith("not stated") and "Langmuir 2013, 29, 1754" in p.licence
    src = p.sources()[0]
    assert not src.bundled and src.sha256.startswith("42b26c36") and src.url.endswith("interface_ff_1_5.zip")
    assert set(p.charge_methods()) == {"increments", "model"}
    with pytest.raises(plugins.ForceFieldError, match="read its terms and accept"):
        p.install(accept=False)
    c = plugins.check_mixture(["pcff", "pcff_iff"])
    assert c.main == "pcff_iff" and "no overlap" in c.citation and c.verify is not None
    with pytest.raises(plugins.MixingError):
        plugins.check_mixture(["pcff_iff", "gaff2"])
    with pytest.raises(plugins.MixingError):
        plugins.check_mixture(["pcff_iff", "compass_published"])


def test_car_cells_follow_msi2lmp_and_round_trip(tmp_path):
    from molforge.core.io.msi import cell_from_parameters, cell_parameters, read_car_mdf, write_car_mdf
    from molforge.core.model.system import System
    c = cell_from_parameters(5.2, 9.0, 7.4, 91.7, 104.9, 89.8)          # kaolinite-like, triclinic
    m = c.matrix
    assert np.allclose([m[0, 1], m[0, 2], m[1, 2]], 0.0)                 # a along x, b in the xy plane
    assert np.allclose(cell_parameters(c), (5.2, 9.0, 7.4, 91.7, 104.9, 89.8))
    assert m[1, 0] == pytest.approx(9.0 * np.cos(np.radians(89.8)))       # xy = b cos(gamma), as ReadCarFile.c
    assert m[2, 0] == pytest.approx(7.4 * np.cos(np.radians(104.9)))      # xz = c cos(beta)
    assert cell_from_parameters(3.0, 4.0, 5.0, 90, 90, 90).is_orthogonal
    s = System("x")
    s.add_atoms([8, 1], np.array([[1.0, 1.0, 1.0], [1.5, 1.8, 1.0]]), charge=np.array([-0.4, 0.4]))
    s.add_bonds([(0, 1)])
    s.set_column("gaff_type", np.array(["oc23", "hoy"], dtype=object))
    s.cell = c
    write_car_mdf(s, tmp_path / "t")
    r = read_car_mdf(tmp_path / "t.car")
    assert np.allclose(r.cell.matrix, c.matrix, atol=1e-5) and list(r.atoms["gaff_type"]) == ["oc23", "hoy"]


@pytest.mark.iff
def test_iff_types_are_its_versioned_entries_and_have_no_cross_terms_by_design():
    p = plugins.get("pcff_iff")
    zt, note = p.zero_cross_types()
    assert len(zt) == 89 and {"sc4", "oc23", "oc24", "hoy", "ca++", "Au", "c4o"} <= zt
    assert not ({"c3", "c2", "o*", "hw", "cp", "n2"} & zt)                 # PCFF's own types keep the default refusal
    assert "IFF's design" in note
    f = p.frc()
    for sec in ("#bond-bond", "#bond-angle", "#angle-angle", "#end_bond-torsion_3", "#middle_bond-torsion_3",
                "#angle-torsion_3", "#angle-angle-torsion_1"):
        assert not [e for e in f.item(sec).entries if set(e.types) & zt - {"*"}], sec   # no IFF cross terms at all


@pytest.mark.iff
def test_organic_molecules_get_iffs_parameters_and_the_refusal_stays():
    from molforge.core.build.rdkit_bridge import from_smiles
    p = plugins.get("pcff_iff")
    w = p.type(from_smiles("O", "water"))
    assert w.ok
    q = w.system.atoms["charge"]
    assert q[0] == pytest.approx(-0.82) and q[1] == pytest.approx(0.41)    # IFF's water, not PCFF's 0.3991
    o = next(r for r in w.system.types["atom"] if r.label == "o*")
    assert o.params == pytest.approx((0.26, 3.61))
    pc = plugins.get("pcff").type(from_smiles("O", "water"))
    assert pc.system.atoms["charge"][1] == pytest.approx(0.3991)
    r = p.type(from_smiles("CC(C)=O", "acetone"))                         # PCFF's c_0-c3-hc gap: still refused
    assert not r.ok and any("bond-angle" in i.message for i in r.issues if i.severity == "error")
    assert p.type(from_smiles("CC(C)=O", "acetone"), allow_analogs=True).ok


@pytest.mark.iff
@pytest.mark.packmol
def test_pcff_molecules_join_an_iff_box_only_with_iffs_parameters():
    from molforge.core.build.packmol import PackSpec, pack
    from molforge.core.build.rdkit_bridge import from_smiles

    def typed(pid, smi, name):
        r = plugins.get(pid).type(from_smiles(smi, name))
        assert r.ok
        return r.system
    wi, wp, et = typed("pcff_iff", "O", "w_iff"), typed("pcff", "O", "w_pcff"), typed("pcff", "CCO", "ethanol")
    box = pack([PackSpec(et, 4), PackSpec(wi, 16)], density_g_cm3=0.9).system
    assert box.meta["forcefield"]["plugin"] == "pcff_iff"              # the box takes IFF's record
    assert box.meta["forcefields"]["plugins"] == ["pcff", "pcff_iff"]
    with pytest.raises(plugins.MixingError, match=r"w_pcff \(PCFF\).*o\*.*type it with PCFF-IFF"):
        pack([PackSpec(wi, 16), PackSpec(wp, 4)], density_g_cm3=0.9)


@pytest.mark.iff
def test_inconsistent_or_symmetric_model_files_are_refused():
    from molforge.core.io.msi import MsiError
    p = plugins.get("pcff_iff")
    with pytest.raises(MsiError, match="lists 986 atoms"):               # IFF's own .mdf/.car pair disagree
        p.load_model("CEMENT_MINERALS/c3s_040_surface")
    with pytest.raises(MsiError, match="only P1"):
        p.load_model("METALS/au_cell_Fm3m")
    with pytest.raises(plugins.ForceFieldError, match="no IFF model"):
        p.load_model("SILICA/none")


@pytest.mark.iff
@pytest.mark.lammps
@pytest.mark.msi2lmp
@pytest.mark.parametrize("model", ["SILICA/silica_Q3_4_7OH_0pct_ion", "SILICA/a_quartz_unit_cell"])
def test_iff_models_match_msi2lmp_and_the_iff_authors_data_files(model, tmp_path):
    import shutil

    from molforge.core.ff.lammps_params import write_params
    from molforge.core.ff.plugins.pcff import IFF_ZERO, energy, msi2lmp_check
    p = plugins.get("pcff_iff")
    res = p.load_model(model)
    assert res.ok, [str(i) for i in res.issues if i.severity == "error"]
    s = res.system
    assert s.meta["class2_cross_terms_zero_by_design"] and not s.meta["class2_zeroed_cross_terms"]
    assert s.meta["charges"]["method"].startswith("INTERFACE FF model charges")
    r = msi2lmp_check(s, p, tmp_path, tol_kcal=max(1e-3, 1e-7 * s.n_atoms))
    assert r["ok"], r["difference"]
    write_params(s, tmp_path / "p.params")
    assert IFF_ZERO in (tmp_path / "p.params").read_text(encoding="utf-8")
    if r["supercell"] != (1, 1, 1):           # a cell narrower than twice the cutoff is checked as a supercell
        assert model == "SILICA/a_quartz_unit_cell" and r["supercell"] == (5, 5, 4)
        return
    ref = p.folder() / "MODEL_DATABASE" / f"{model}.lammps05"
    shutil.copy2(ref, tmp_path / "iff.data")
    e = energy(tmp_path, "iff.data", None, r["cutoff"], "iff_authors")
    assert all(abs(r["molforge"][k] - e[k]) <= max(1e-3, 1e-7 * s.n_atoms) for k in e), (r["molforge"], e)
