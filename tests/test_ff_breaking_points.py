"""Force-field breaking points found by scripts/ff_stress.py: each input is refused with a message, never a crash.

Each test is one case the stress harness caught: a NaN Gasteiger charge, GAFF given an element, ion or radical it has no
types for, parmchk2's "ATTN, need revision" placeholder, an all-zero-charge box under PPPM, the RESP conformer search of
a very large molecule running before any cost question, atoms on top of each other in a file, and an empty SMILES.
"""
from __future__ import annotations

import numpy as np
import pytest

from molforge.core import tools
from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.ff import charges
from molforge.core.ff import nonbonded as nb
from molforge.core.model.system import Cell, System

# --- Gasteiger: RDKit gives NaN for elements it has no parameters for (P in PF6-, Hg) --------------------------------

@pytest.mark.parametrize("smi", ["F[P-](F)(F)(F)(F)F", "C[Hg]C"])
def test_gasteiger_nan_is_refused_with_a_message(smi):
    s = from_smiles(smi, "x")
    with pytest.raises(charges.ChargeError, match="Gasteiger charges are not defined"):
        charges.gasteiger(s)


def test_apply_refuses_non_finite_charges_and_leaves_the_system_unchanged(ethanol):
    before = ethanol.atoms.get("charge")
    before = None if before is None else np.array(before, float)
    bad = charges.ChargeResult(np.full(ethanol.n_atoms, np.nan), "test", "")
    with pytest.raises(charges.ChargeError, match="not all finite"):
        charges.apply(ethanol, bad)
    after = ethanol.atoms.get("charge")
    if before is None:
        assert after is None or not np.isnan(np.asarray(after, float)).any()
    else:
        np.testing.assert_array_equal(np.asarray(after, float), before)


# --- GAFF: elements, lone ions and radicals it has no types for ------------------------------------------------------

@pytest.mark.parametrize("smi,match", [
    ("C[Si](C)(C)O[Si](C)(C)C", r"Si"),
    ("OB(O)c1ccccc1", r"\bB\b"),
    ("[Zn+2]", r"Zn"),
    ("[Cl-]", r"Cl-"),
    ("[Na+].[Cl-]", r"\bNa\b"),
    ("[Ar]", r"Ar"),
    ("[CH3]", r"radical|unpaired"),
])
def test_gaff_refuses_what_it_has_no_types_for(smi, match):
    from molforge.core.ff.gaff import TypingError, check_gaff_elements
    s = from_smiles(smi, "x")
    with pytest.raises(TypingError, match=match):
        check_gaff_elements(s, "gaff2")


@pytest.mark.parametrize("smi", ["CCO", "CC(=O)[O-]", "C[NH3+]", "FC(F)(F)S(=O)(=O)O", "ClCCBr", "CCI", "OP(=O)(O)O",
                                 "c1ccsc1", "c1cc[nH]c1", "c1ccoc1", "c1cscn1", "c1ncc[n-]1", "O=c1cc[nH]cc1"])
def test_gaff_check_passes_ordinary_closed_shell_molecules(smi):
    from molforge.core.ff.gaff import check_gaff_elements
    check_gaff_elements(from_smiles(smi, "x"), "gaff2")


@pytest.mark.skipif(not tools.amberhome().ok, reason="AmberTools not installed")
def test_attn_placeholder_is_an_error_even_with_the_analog_opt_in(tmp_path):
    """H2 types as ha-ha; GAFF2 has no ha-ha bond and parmchk2 writes 'ATTN, need revision' (a placeholder of zeros).
    Before the fix the analog opt-in accepted that placeholder as an analog; now it is an error either way."""
    from molforge.core.ff import gaff
    r = gaff.assign_gaff(from_smiles("[H][H]", "h2"), "gaff2", allow_analogs=True, workdir=tmp_path)
    assert not r.ok
    assert any(i.severity == "error" and "placeholder" in i.message for i in r.issues)


# --- Non-bonded: a box with every charge zero gets no k-space (LAMMPS's PPPM refuses it) -----------------------------

def _box(q=0.0, n=200, L=20.0):
    rng = np.random.default_rng(1)
    s = System("x")
    s.add_atoms(["C"] * n, rng.uniform(0, L, (n, 3)))
    s.cell = Cell.orthorhombic(L, L, L)
    s.atoms["charge"] = np.full(n, q)
    return s


@pytest.mark.parametrize("mode", ["auto", "tail", "cut"])
def test_uncharged_box_has_no_coulomb_and_no_kspace(mode):
    c = nb.choose(_box(0.0), mode)
    assert c.uncharged
    assert "coul" not in c.lines["pair_style"] and c.lines["kspace_style"] == "none"
    assert "kspace_modify" not in c.lines


def test_uncharged_box_keeps_dispersion_ewald_under_pppm_disp():
    c = nb.choose(_box(0.0), "pppm/disp")
    assert c.uncharged and "long long off" in c.lines["pair_style"]


def test_charged_box_is_unchanged():
    s = _box(0.0)
    s.atoms["charge"][:2] = [0.4, -0.4]
    c = nb.choose(s, "auto")
    assert not c.uncharged and "coul/long" in c.lines["pair_style"] and c.lines["kspace_style"] != "none"


# --- RESP: a very large molecule is asked about before the conformer search, not after -------------------------------

def test_resp_asks_before_the_conformer_search_of_a_large_molecule(monkeypatch, tmp_path):
    from molforge.core.ff import conformers, resp

    class _OK:
        ok = True

        def require(self):
            return tmp_path

    for name in ("orca", "amberhome", "xtb"):
        monkeypatch.setattr(tools, name, lambda: _OK())

    def _no_search(*a, **k):
        raise AssertionError("the conformer search ran before the cost question")
    monkeypatch.setattr(conformers, "search", _no_search)
    asked = []
    s = from_smiles("C" * 60, "c60")                     # 182 atoms: hours of HF even for the two optimisations
    with pytest.raises(resp.ChargeCancelled, match="no conformer search"):
        resp.resp_orca(s, workdir=tmp_path / "w", confirm=lambda c: asked.append(c) or False)
    assert len(asked) == 1 and asked[0].large


# --- Import: atoms on top of each other are refused, not typed as dummies --------------------------------------------

def test_import_refuses_overlapping_atoms(tmp_path):
    from molforge.core.io.importers import StructureImportError, read_structure
    p = tmp_path / "origin.xyz"
    p.write_text("3\nall at the origin\nC 0 0 0\nO 0 0 0\nH 0 0 0\n")
    with pytest.raises(StructureImportError, match="on top of each other|apart"):
        read_structure(p)


def test_import_keeps_ordinary_geometry(tmp_path):
    from molforge.core.io.importers import read_structure
    p = tmp_path / "w.xyz"
    p.write_text("3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n")
    assert read_structure(p).combined.n_atoms == 3


# --- SMILES: empty input gets a message ------------------------------------------------------------------------------

@pytest.mark.parametrize("smi", ["", "   "])
def test_empty_smiles_says_so(smi):
    with pytest.raises(ValueError, match="SMILES is empty"):
        from_smiles(smi, "x")


def test_truncated_cjson_is_an_import_error(tmp_path, ethanol):
    import json

    from molforge.core.io.cjson import to_dict
    from molforge.core.io.importers import StructureImportError, read_structure
    p = tmp_path / "cut.cjson"
    p.write_text(json.dumps(to_dict(ethanol))[:200])
    with pytest.raises(StructureImportError, match="not valid JSON"):
        read_structure(p)


def test_workdir_that_is_a_file_is_refused_with_a_message(tmp_path, ethanol):
    from molforge.core import workflow as wf
    from molforge.core.ff.plugins import ForceFieldError
    f = tmp_path / "afile"
    f.write_text("x")
    with pytest.raises(ForceFieldError, match="is a file, not a folder"):
        wf.parametrize(ethanol, "gasteiger", workdir=f)


# --- After the force field: packing, data and parameter files, protocol settings -------------------------------------

@pytest.fixture
def typed_ethanol(ethanol, tmp_path):
    from molforge.core import workflow as wf
    if not tools.amberhome().ok:
        pytest.skip("AmberTools not installed")
    assert wf.parametrize(ethanol, "gasteiger", workdir=tmp_path / "ff").ok
    return ethanol


@pytest.mark.parametrize("count,density,match", [(0, 0.8, "count"), (-3, 0.8, "count"), (5, 0.0, "density"),
                                                 (5, -1.0, "density"), (5, float("nan"), "density")])
def test_pack_refuses_bad_counts_and_densities(typed_ethanol, tmp_path, count, density, match):
    from molforge.core import workflow as wf
    from molforge.core.build.packmol import PackError
    with pytest.raises(PackError, match=match):
        wf.pack_mixture([(typed_ethanol, count)], density, workdir=tmp_path / "p")


def test_pack_refuses_an_empty_list_and_nan_coordinates(typed_ethanol, tmp_path):
    from molforge.core import workflow as wf
    from molforge.core.build.packmol import PackError
    with pytest.raises(PackError, match="nothing to pack"):
        wf.pack_mixture([], 0.8, workdir=tmp_path / "a")
    typed_ethanol.positions[:] = np.nan
    with pytest.raises(PackError, match="not numbers"):
        wf.pack_mixture([(typed_ethanol, 3)], 0.8, workdir=tmp_path / "b")


def test_params_of_an_untyped_molecule_are_refused(ethanol, tmp_path):
    from molforge.core.ff.lammps_params import write_params
    with pytest.raises(ValueError, match="no force field"):
        write_params(ethanol, tmp_path / "x.params")


def test_data_file_refuses_nan_charges(typed_ethanol, tmp_path):
    from molforge.core import workflow as wf
    from molforge.core.io.lammps_data import write_data
    box = wf.pack_mixture([(typed_ethanol, 3)], 0.6, workdir=tmp_path / "p").system
    box.atoms["charge"][0] = np.nan
    with pytest.raises(ValueError, match="charges that are not numbers"):
        write_data(box, tmp_path / "x.data", "full")


@pytest.mark.parametrize("kw,match", [({"nvt_steps": -1}, "NVT"), ({"dump_every": -5}, "dump"),
                                      ({"thermo_every": -1}, "thermo"), ({"T": 0.0}, "temperature")])
def test_protocol_refuses_bad_settings(typed_ethanol, tmp_path, kw, match):
    from molforge.core import workflow as wf
    box = wf.pack_mixture([(typed_ethanol, 5)], 0.6, workdir=tmp_path / "p").system
    with pytest.raises(ValueError, match=match):
        wf.default_protocol(box, "d", "p", **kw)


@pytest.mark.parametrize("fn,var", [("lammps", "MOLFORGE_LAMMPS"), ("packmol", "MOLFORGE_PACKMOL"),
                                    ("amberhome", "MOLFORGE_AMBERHOME"), ("xtb", "MOLFORGE_XTB")])
def test_mistyped_tool_path_is_reported_not_replaced(monkeypatch, tmp_path, fn, var):
    from molforge.core import tools
    missing = tmp_path / "nowhere" / "prog.exe"
    monkeypatch.setenv(var, str(missing))
    f = getattr(tools, fn)
    getattr(f, "cache_clear", lambda: None)()
    try:
        t = f()
        assert not t.ok
        with pytest.raises(FileNotFoundError, match=var):
            t.require()
    finally:
        monkeypatch.delenv(var)
        getattr(f, "cache_clear", lambda: None)()


def test_pcff_unknown_element_says_what_to_use_and_offers_no_opt_in():
    from molforge.core import workflow as wf
    from molforge.core.build.rdkit_bridge import from_smiles
    r = wf.parametrize(from_smiles("OB(O)c1ccccc1"), "increments", version="pcff", allow_analogs=True)
    errs = [i for i in r.issues if i.severity == "error"]
    assert not r.ok and errs
    assert any("UFF or DREIDING" in i.where for i in errs)
    assert not any(i.fix for i in errs)          # the view would offer an opt-in that changes nothing
