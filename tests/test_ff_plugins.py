"""ADR-0022 step 1: force fields as plugins. The acceptance test of the refactor (the parameter files of the benchmark
liquids and of the vitrimer network, and the style header, byte-identical to the files the code wrote before it), the
registry and its failure isolation, the conventions, the mixing guard, and the check of edited styles."""
from __future__ import annotations

import os
from pathlib import Path

import pytest

from molforge.core.ff import plugins
from molforge.core.ff.plugins import Combination, Conventions, ForceFieldPlugin
from molforge.core.ff.plugins.amber_family import AMBER_CONVENTIONS
from tests.ff_golden import GOLDEN, write_all


def _text(p: Path) -> str:
    # git may check text files out with CRLF on Windows: compare the content, line by line, exactly
    return p.read_bytes().decode("utf-8").replace("\r\n", "\n")


@pytest.mark.amber
def test_the_refactor_leaves_every_parameter_file_and_the_style_header_identical(tmp_path):
    files = write_all(tmp_path)
    assert len(files) == 9                                  # seven liquids, the vitrimer network, the style header
    for f in files:
        assert _text(f) == _text(GOLDEN / "params" / f.name), f.name


def test_the_builtin_plugins_and_their_conventions():
    ids = {p.id for p in plugins.all_plugins()}
    assert {"gaff2", "gaff", "tip3p"} <= ids and not [p for p in plugins.problems() if p.origin == "built-in"]
    g = plugins.get("gaff2")
    assert (g.name, g.family, g.version) == ("GAFF2", "amber", "2.2.30") and plugins.get("gaff").version == "1.81"
    c = g.conventions()
    assert c is AMBER_CONVENTIONS and c.mix == "arithmetic" and (c.lj_14, c.coul_14) == (0.5, 0.8333)
    assert c.styles()["special_bonds"] == "amber" and c.styles()["pair_modify"] == "mix arithmetic"
    assert list(g.charge_methods())[0] == "resp" and g.default_charge_method() == "resp"
    assert "gasteiger" in g.charge_methods()
    r = g.requires()
    assert r["tools"] == ["antechamber", "parmchk2"] and r["styles"]["dihedral"] == ["fourier"]
    d = g.describe()
    assert d["special_bonds_14"] == {"lj": 0.5, "coul": 0.8333} and "gaff2 + tip3p" in d["combines_with"]
    with pytest.raises(plugins.ForceFieldError, match="no force-field plugin 'opls'"):
        plugins.get("opls")


def test_which_plugin_typed_a_molecule():
    from molforge.core.ff.water import tip3p
    from molforge.core.model.system import System
    s = System("x")
    assert plugins.plugin_id_of(s) == "gaff2"                       # no record: GAFF2, as before ADR-0022
    s.meta["forcefield"] = {"name": "GAFF"}
    assert plugins.plugin_id_of(s) == "gaff"                         # a record from before plugins existed
    s.meta["forcefield"] = {"name": "GAFF2", "plugin": "gaff2", "plugin_version": "2.2.30"}
    assert plugins.plugin_id_of(s) == "gaff2" and plugins.plugin_id_of(tip3p()) == "tip3p"
    assert plugins.conventions_of(tip3p()) is AMBER_CONVENTIONS


@pytest.mark.amber
def test_typing_records_the_plugin_and_refuses_a_charge_method_it_does_not_offer():
    from molforge.core import workflow as wf
    from molforge.core.build.rdkit_bridge import from_smiles
    s = from_smiles("CCO", "ethanol")
    wf.parametrize(s, "gasteiger")
    assert s.meta["forcefield"]["plugin"] == "gaff2" and s.meta["forcefield"]["plugin_version"] == "2.2.30"
    with pytest.raises(plugins.ForceFieldError, match="does not offer the charge method 'cm1a'"):
        wf.parametrize(from_smiles("CO", "m"), "cm1a")


def test_the_mixing_guard():
    assert plugins.check_mixture(["gaff2", "gaff2"]) is None
    c = plugins.check_mixture(["gaff2", "tip3p"])
    assert c.covers("tip3p", "gaff2") and "TIP3P" in c.citation
    with pytest.raises(plugins.MixingError, match="GAFF and GAFF2 in one box"):
        plugins.check_mixture(["gaff2", "gaff"])                    # not a documented combination
    with pytest.raises(plugins.MixingError, match="3 force fields"):
        plugins.check_mixture(["gaff2", "gaff", "tip3p"])


@pytest.mark.packmol
def test_packing_refuses_an_undocumented_mixture_and_records_a_documented_one(tmp_path):
    from molforge.core.build.packmol import PackSpec, pack
    from molforge.core.ff.water import tip3p
    w = tip3p()
    other = tip3p("w2")
    other.meta["forcefield"] = {"name": "GAFF", "plugin": "gaff"}     # pretend: a molecule typed with GAFF
    gaff2 = tip3p("w3")
    gaff2.meta["forcefield"] = {"name": "GAFF2", "plugin": "gaff2"}
    r = pack([PackSpec(gaff2, 5), PackSpec(w, 5)], density_g_cm3=0.5, workdir=tmp_path / "ok")
    assert r.system.meta["forcefields"]["plugins"] == ["gaff2", "tip3p"]
    with pytest.raises(plugins.MixingError, match="GAFF and GAFF2"):
        pack([PackSpec(gaff2, 5), PackSpec(other, 5)], density_g_cm3=0.5, workdir=tmp_path / "bad")


def test_edited_styles_are_checked_against_the_conventions():
    from molforge.core.ff import nonbonded as nb
    script = "\n".join(["units real", "bond_style harmonic", "dihedral_style opls", "pair_style lj/cut/coul/long 12.0",
                        "pair_modify mix geometric tail yes", "special_bonds lj/coul 0.0 0.0 0.5"])
    w = plugins.check_styles(script, AMBER_CONVENTIONS, "GAFF2")
    assert [m.split(":")[0] for _, m in w] == ["line 3", "line 5", "line 6"]
    assert "GAFF2's convention 'dihedral_style fourier'" in w[0][1] and "uses 'mix arithmetic'" in w[1][1]
    assert not plugins.check_styles("pair_style lj/charmm/coul/long 9.0 10.0\npair_modify mix arithmetic",
                                    AMBER_CONVENTIONS)                # the per-box non-bonded choice is MolForge's
    old = nb.lint_script(script)                                     # without conventions: the earlier rule only
    assert len(old) == 1 and "Lorentz-Berthelot" in old[0][1]
    new = nb.lint_script(script, AMBER_CONVENTIONS, "GAFF2")
    assert len(new) == 3 and all(s == "warning" for s, _ in new)


def test_a_broken_plugin_is_disabled_and_reported(tmp_path, monkeypatch):
    class Ok(ForceFieldPlugin):
        id, name, version, family = "test_ff", "Test FF", "0.1", "opls"

        def conventions(self):
            return Conventions("real", "full", "harmonic", "harmonic", "opls", "harmonic", "lj/cut/coul/long 11.0",
                               "geometric", "lj/coul 0.0 0.0 0.5", 0.5, 0.5, "pppm 1.0e-4")

    class NoConventions(ForceFieldPlugin):
        id, name, version, family = "broken", "Broken", "0", "amber"

    class FutureApi(Ok):
        id, molforge_api = "future", "2.0"

    (tmp_path / "bad.py").write_text("raise RuntimeError('cannot import')\n", encoding="utf-8")
    (tmp_path / "good.py").write_text(
        "from molforge.core.ff.plugins import ForceFieldPlugin\n"
        "from molforge.core.ff.plugins.amber_family import AMBER_CONVENTIONS\n"
        "class Dropped(ForceFieldPlugin):\n"
        "    id, name, version, family = 'dropped', 'Dropped', '1', 'amber'\n"
        "    molforge_api = '1.0'\n"
        "    def conventions(self):\n        return AMBER_CONVENTIONS\n"
        "PLUGINS = [Dropped]\n", encoding="utf-8")
    from molforge.core import plugins as registry
    monkeypatch.setenv("MOLFORGE_PLUGIN_DIR", str(tmp_path))
    isolated = os.environ["MOLFORGE_HOME"]
    monkeypatch.setenv("MOLFORGE_HOME", str(tmp_path / "home"))
    try:
        plugins.reload()
        assert "dropped" not in {p.id for p in plugins.all_plugins()}       # a new drop-in file runs only once enabled
        for s in registry.sources():
            registry.set_enabled(s.key, True)
        for cls in (Ok, NoConventions, FutureApi):
            plugins.register(cls, "test")
        ids = {p.id for p in plugins.all_plugins()}
        assert {"gaff2", "test_ff", "dropped"} <= ids and not {"broken", "future"} & ids
        msgs = " | ".join(f"{p.origin}: {p.message}" for p in [*plugins.problems(), *registry.problems()])
        assert "bad: RuntimeError: cannot import" in msgs and "NoConventions" in msgs and "plugin API 2.0" in msgs
        with pytest.raises(plugins.MixingError, match="Test FF and GAFF2|GAFF2 and Test FF"):
            plugins.check_mixture(["gaff2", "test_ff"])
        Ok.combines_with = (Combination("gaff2", "test_ff", "a test citation", "geometric"),)
        assert plugins.check_mixture(["test_ff", "gaff2"]).citation == "a test citation"
    finally:
        monkeypatch.delenv("MOLFORGE_PLUGIN_DIR")
        monkeypatch.setenv("MOLFORGE_HOME", isolated)       # back to the test's own home, never the user's
        plugins.reload()


def test_an_input_is_checked_against_the_force_field_of_the_parameters_it_includes(tmp_path):
    (tmp_path / "ff.params").write_text("# LAMMPS force-field parameters for 'x', written by MolForge\n"
                                        "# Force field: GAFF2 from gaff2.dat v2.2.30 (sha256 2244b58627a85693...)\n",
                                        encoding="utf-8")
    script = "units real\ndihedral_style harmonic\ninclude ff.params\n"
    p = plugins.plugin_of_script(script, tmp_path)
    assert p is not None and p.id == "gaff2"
    assert plugins.plugin_of_script("units real\n", tmp_path) is None
    from molforge.core.ff import nonbonded as nb
    w = nb.lint_script(script, p.conventions(), p.name)
    assert len(w) == 1 and "line 2" in w[0][1] and "dihedral_style fourier" in w[0][1]
