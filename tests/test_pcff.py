"""ADR-0022 step 3: PCFF and the published COMPASS subset. The .frc reader (msi2lmp's rules), bond-increment charges,
typing from pcff_templates.dat, the class II parameters against msi2lmp (term by term in LAMMPS), the typing against
the Materials Studio-typed reference molecules of LAMMPS tools/msi2lmp/test, missing cross terms (refused, or zero
when opted in), the angle-angle theta order LAMMPS reads, and the per-box pair style."""
from __future__ import annotations

import numpy as np
import pytest

from molforge.core import tools
from molforge.core.ff import plugins

LAMMPS_COMMIT = "098ffdefa525cabc82272925de02e9884f58c657"
REF = tools.tools_dir() / "_downloads" / f"lammps-msi2lmp-{LAMMPS_COMMIT}" / "test"


def _frc():
    from molforge.core.ff.frc import read_frc
    return read_frc(tools.tools_dir() / "frc" / "pcff.frc")


def test_the_class2_plugins_and_their_conventions():
    p, c2 = plugins.get("pcff"), plugins.get("compass_published")
    c = p.conventions()
    assert p.family == c2.family == "class2" and c is c2.conventions()
    assert (c.mix, c.special_bonds, c.lj_14, c.coul_14, c.pair_style_name()) == \
        ("sixthpower", "lj/coul 0.0 0.0 1.0", 1.0, 1.0, "lj/class2/coul/long")
    assert {c.bond_style, c.angle_style, c.dihedral_style, c.improper_style} == {"class2"}
    assert "public domain" in p.licence and p.sources()[0].sha256.startswith("e9c9da61")
    with pytest.raises(plugins.ForceFieldError, match="read its terms and accept"):
        p.install(accept=False)
    with pytest.raises(plugins.MixingError):
        plugins.check_mixture(["pcff", "gaff2"])


def test_the_per_box_choice_writes_the_class2_pair_style():
    from molforge.core.ff import nonbonded as nb
    from molforge.core.ff.lammps_params import style_block
    from molforge.core.ff.plugins.pcff import CLASS2_CONVENTIONS
    from molforge.core.model.system import System
    s = System("x")
    s.add_atoms(["C"], np.zeros((1, 3)))
    s.meta["forcefield"] = {"name": "PCFF", "plugin": "pcff"}
    s.meta["styles"] = CLASS2_CONVENTIONS.styles()
    lines = nb.apply_to_styles(style_block(s), nb.choose(s, "tail"))
    assert "pair_style      lj/class2/coul/long 10.0" in lines and "pair_modify     mix sixthpower tail yes" in lines
    with pytest.raises(ValueError, match="no class II"):
        nb.choose(s, "pppm/disp")


def test_class2_cross_terms_survive_the_cjson_round_trip(tmp_path):
    from molforge.core.io.cjson import read_cjson, write_cjson
    from molforge.core.model.system import System, TypeRow, TypeTable
    s = System("x")
    s.add_atoms(["C", "C"], np.array([[0.0, 0, 0], [1.5, 0, 0]]))
    s.types["angle"] = TypeTable([TypeRow("c-c-c", (110.0, 1.0, 2.0, 3.0), "class2",
                                          extra=(("bb", (1.0, 1.53, 1.53), "pcff.frc:10"),))])
    write_cjson(s, tmp_path / "x.cjson")
    assert read_cjson(tmp_path / "x.cjson").types["angle"][0].extra == (("bb", (1.0, 1.53, 1.53), "pcff.frc:10"),)


@pytest.mark.pcff
def test_the_frc_reader_follows_msi2lmps_rules():
    from molforge.core.ff import frc as F
    f = _frc()
    assert f.lj_type == "r-eps" and f.versions[-1].split()[2] == "4.0"
    assert len(f.item("#auto_equivalence").entries) == 108 and len(f.item("#equivalence").entries) > 100
    ba = f.item("#bond-angle").entries
    one = next(e for e in ba if e.params[0] == e.params[1])            # one value given: both bonds the same
    assert one.params[0] == one.params[1]
    e, back = F.find(f.item("#quartic_bond"), ("h", "c"))                # backwards match
    assert e.types == ("c", "h") and back
    assert F.equivalent(f, ("c3", "hc"), "bond") == ("c", "h")
    assert F.lookup(f, "#quartic_bond", ("c3", "hc"), "bond")[2] == ("c", "h")


@pytest.mark.pcff
def test_bond_increment_charges():
    from molforge.core.ff.frc import bond_increment_charges
    f = _frc()
    q, bad = bond_increment_charges(f, ["c3", "c3", *["hc"] * 6], [(0, 1), (0, 2), (0, 3), (0, 4), (1, 5), (1, 6), (1, 7)])
    assert not bad and q[0] == pytest.approx(-0.159) and q[2] == pytest.approx(0.053) and sum(q) == pytest.approx(0)
    q, _ = bond_increment_charges(f, ["o*", "hw", "hw"], [(0, 1), (0, 2)])           # via the auto-equivalence
    assert q == pytest.approx([-0.7982, 0.3991, 0.3991])


@pytest.mark.pcff
@pytest.mark.parametrize("smiles, expect", [
    ("CC", {"C": {"c3"}, "H": {"hc"}}), ("c1ccccc1", {"C": {"cp"}, "H": {"hc"}}), ("O", {"O": {"o*"}, "H": {"hw"}}),
    ("CO", {"O": {"oh"}, "H": {"hc", "ho"}}), ("CC(C)=O", {"C": {"c3", "c_0"}, "O": {"o_1"}}),
    ("CCOC(C)=O", {"C": {"c3", "c2", "c_1"}, "O": {"o_1", "o_2"}}), ("CSSC", {"S": {"s1"}}),
    ("CCNCC", {"N": {"na"}, "H": {"hc", "hn"}}), ("c1ccncc1", {"N": {"np"}}), ("CCS", {"S": {"sh"}, "H": {"hc", "hs"}}),
    ("COC", {"O": {"oc"}}), ("CC#N", {"C": {"c3", "ct"}, "N": {"nt"}})])
def test_typing_from_the_templates(smiles, expect):
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff.plugins.pcff_typing import assign_types
    s = from_smiles(smiles, "m")
    lab, issues = assign_types(s, plugins.get("pcff").templates())
    assert lab is not None, [str(i) for i in issues]
    for el, types in expect.items():
        assert {t for e, t in zip(s.symbols(), lab) if e == el} == types


@pytest.mark.pcff
def test_an_atom_no_template_matches_is_refused():
    from molforge.core.ff.plugins.pcff_typing import assign_types
    from molforge.core.model.system import System
    s = System("x")
    s.add_atoms(["U"], np.zeros((1, 3)))
    lab, issues = assign_types(s, plugins.get("pcff").templates())
    assert lab is None and "no PCFF template matches" in issues[0].message


@pytest.mark.pcff
@pytest.mark.lammps
@pytest.mark.parametrize("name, aromatic", [("ethane", False), ("benzene", True), ("naphthalene", True),
                                            ("water", False), ("h2-h2o", False)])
def test_molforge_types_give_the_materials_studio_energies(name, aromatic, tmp_path):
    """The reference molecules typed by Materials Studio (LAMMPS tools/msi2lmp/test, class2b = PCFF): with the same
    geometry and charges, MolForge's types give the same energy in every term. The names may differ (c3/hc against
    c/h, hw against h*): pcff.frc makes them equivalent for every term."""
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.ff.plugins.pcff import energy
    from molforge.core.ff.plugins.pcff_typing import assign_types
    from molforge.core.io.lammps_data import write_data
    from molforge.core.io.msi import read_car_mdf
    car = REF / f"{name}-class2b.car"
    if not car.exists():
        pytest.skip("the msi2lmp test molecules are not downloaded (bootstrap_tools.py pcff)")
    p = plugins.get("pcff")
    s = read_car_mdf(car)
    ms, q = list(s.atoms["gaff_type"]), s.atoms["charge"].copy()
    if aromatic:                                     # the .mdf has no bond orders: every C-C here is aromatic
        el, b = s.atoms["element"], s.topology["bonds"]
        b["order"] = np.array([1.5 if el[i] == 6 and el[j] == 6 else 1.0 for i, j in b["atoms"]], np.float32)
    ours, issues = assign_types(s, p.templates())
    assert ours is not None, [str(i) for i in issues]
    e = {}
    for tag, lab in (("ms", ms), ("molforge", ours)):
        x = s.copy()
        assert p.assign(x, lab, use_increments=False).ok
        x.atoms["charge"] = q
        write_data(x, tmp_path / f"{tag}.data", "full")
        write_params(x, tmp_path / f"{tag}.params")
        e[tag] = energy(tmp_path, f"{tag}.data", f"{tag}.params", 4.5, tag)
    assert all(abs(e["ms"][k] - e["molforge"][k]) < 1e-6 for k in e["ms"]), e


@pytest.mark.pcff
@pytest.mark.msi2lmp
@pytest.mark.lammps
@pytest.mark.parametrize("smiles, opt_in", [("CC", False), ("CO", False), ("CCNCC", False), ("Cc1ccccc1", False),
                                            ("Nc1ccccc1", False), ("C=CC", False), ("CCS", False),
                                            ("CC(C)=O", True), ("CCOC(C)=O", True), ("CNC(C)=O", True)])
def test_class2_parameters_agree_with_msi2lmp_term_by_term(smiles, opt_in, tmp_path):
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff.plugins.pcff import msi2lmp_check
    p = plugins.get("pcff")
    s = from_smiles(smiles, "m")
    res = p.type(s, allow_analogs=opt_in)
    assert res.ok, [str(i) for i in res.issues if i.severity == "error"]
    c = msi2lmp_check(s, p, tmp_path)
    assert c["ok"], c["difference"]
    assert bool(s.meta["class2_zeroed_cross_terms"]) == opt_in


@pytest.mark.pcff
@pytest.mark.msi2lmp
@pytest.mark.lammps
@pytest.mark.parametrize("name", ["ethane", "benzene", "naphthalene", "hydrogen"])
def test_compass_parameters_agree_with_msi2lmp(name, tmp_path):
    from molforge.core.ff.plugins.pcff import msi2lmp_check
    from molforge.core.io.msi import read_car_mdf
    car = REF / f"{name}-class2a.car"
    if not car.exists():
        pytest.skip("the msi2lmp test molecules are not downloaded (bootstrap_tools.py pcff)")
    p = plugins.get("compass_published")
    s = read_car_mdf(car)
    q = s.atoms["charge"].copy()
    assert p.assign(s, list(s.atoms["gaff_type"]), use_increments=False).ok
    s.atoms["charge"] = q
    assert msi2lmp_check(s, p, tmp_path)["ok"]


@pytest.mark.pcff
def test_missing_cross_terms_are_refused_unless_opted_in_and_then_labelled(tmp_path):
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff.lammps_params import write_params
    p = plugins.get("pcff")
    s = from_smiles("CC(C)=O", "acetone")
    r = p.type(s)
    assert not r.ok and any("no bond-angle parameters for c_0-c3-hc" in i.message for i in r.issues)
    s = from_smiles("CC(C)=O", "acetone")
    r = p.type(s, allow_analogs=True)
    assert r.ok and s.meta["class2_zeroed_cross_terms"] == ["bond-angle c_0-c3-hc"]
    text = write_params(s, tmp_path / "a.params").read_text(encoding="utf-8")
    assert "MISSING from the .frc file: set to zero" in text
    s = from_smiles("CC#N", "acetonitrile")
    assert not p.type(s, allow_analogs=True).ok                    # a missing bond is never zeroed


@pytest.mark.pcff
def test_the_angle_angle_thetas_are_in_the_order_lammps_reads():
    """LAMMPS improper class2: theta0_1 = I-J-K, theta0_2 = I-J-L, theta0_3 = K-J-L. On the ester carbonyl carbon of
    ethyl acetate the three differ; msi2lmp writes the second and third the other way round."""
    from molforge.core.build.rdkit_bridge import from_smiles
    p = plugins.get("pcff")
    s = from_smiles("CCOC(C)=O", "ethyl_acetate")
    assert p.type(s, allow_analogs=True).ok
    t = list(s.atoms["gaff_type"])
    ang = {}
    for row, (i, j, k) in zip(s.topology["angles"]["type"], s.topology["angles"]["atoms"]):
        ang[(t[i], t[j], t[k])] = ang[(t[k], t[j], t[i])] = s.types["angle"][int(row)].params[0]
    imp = s.topology["impropers"]
    for row, (a, b, c, d) in zip(imp["type"], imp["atoms"]):
        if t[b] != "c_1":
            continue
        aa = dict((kw, v) for kw, v, _ in s.types["improper"][int(row)].extra)["aa"]
        assert aa[3:] == pytest.approx((ang[(t[a], t[b], t[c])], ang[(t[a], t[b], t[d])], ang[(t[c], t[b], t[d])]))
        assert len({round(x, 3) for x in aa[3:]}) == 3                 # three different angles: the order matters


@pytest.mark.pcff
@pytest.mark.lammps
@pytest.mark.msi2lmp
@pytest.mark.parametrize(("pid", "suffix"), [("pcff", "2b"), ("compass_published", "2a")])
def test_the_hexagonal_nanotube_cell_agrees_with_msi2lmp(pid, suffix, tmp_path):
    """A non-orthogonal .car cell (gamma = 120), read as msi2lmp builds it and checked as a supercell: the cell is
    narrower than twice the cutoff."""
    from molforge.core.ff.plugins.pcff import msi2lmp_check
    from molforge.core.io.msi import read_car_mdf
    car = REF / f"cnt-hexagonal-class{suffix}.car"
    if not car.exists():
        pytest.skip("the msi2lmp test molecules are not downloaded (bootstrap_tools.py pcff)")
    s = read_car_mdf(car)
    assert not s.cell.is_orthogonal
    q = s.atoms["charge"].copy()
    p = plugins.get(pid)
    assert p.assign(s, list(s.atoms["gaff_type"]), use_increments=False).ok
    s.atoms["charge"] = q
    r = msi2lmp_check(s, p, tmp_path)
    assert r["ok"] and r["supercell"] == (2, 2, 1), r["difference"]
