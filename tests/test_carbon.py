"""Carbon nanostructures (ADR-0037, user 2026-12-09): graphene, AB graphite and nanotubes, periodic, every carbon
threefold, typed GAFF2 ``ca`` with charge 0 and parmchk2's ``ca-ca-ca-ca`` improper as the one accepted analog."""
from __future__ import annotations

import math

import numpy as np
import pytest

from molforge.core.build import carbon as c


def _bond_lengths(s):
    b = np.asarray(s.topology["bonds"]["atoms"]).reshape(-1, 2)
    d = s.cell.minimum_image(s.positions[b[:, 1]] - s.positions[b[:, 0]])
    return np.linalg.norm(d, axis=1)


def test_graphene_is_periodic_threefold_at_the_bond_length():
    g = c.graphene(6, 10)
    assert g.n_atoms == 240 and len(_bond_lengths(g)) == 360          # 3 bonds per atom, each counted once
    assert np.allclose(_bond_lengths(g), c.CC, atol=1e-9)
    assert g.meta["carbon"]["area_nm2"] == pytest.approx(6 * 3 * 1.42 * 10 * math.sqrt(3) * 1.42 / 100)
    with pytest.raises(c.CarbonError):
        c.graphene(1, 1)


def test_graphite_is_ab_stacked_at_its_density_and_bulk_needs_even_layers():
    g = c.graphite(6, 10, 4)
    rho = g.total_mass_amu() / (g.cell.volume * 0.602214076)
    assert rho == pytest.approx(12.011 * 4 / (3 * 1.42 * math.sqrt(3) * 1.42 * 3.35 * 0.602214076), rel=1e-3)
    z = np.round(g.positions[:, 2], 6)
    assert len(set(z)) == 4
    a, b = (g.positions[z == zz][:, :2] for zz in sorted(set(z))[:2])
    on_top = sum(np.min(np.linalg.norm(g.cell.minimum_image(np.c_[a - p, np.zeros(len(a))]), axis=1)) < 1e-6
                 for p in b)
    assert on_top == len(b) // 2                                       # AB: half of B above A's atoms
    with pytest.raises(c.CarbonError, match="even number"):
        c.graphite(2, 2, 3)
    slab = c.graphite(4, 6, 3, vacuum=30.0)
    assert slab.meta["carbon"]["kind"] == "graphite (001) slab" and slab.cell.matrix[2, 2] == pytest.approx(36.7)


def test_nanotube_geometry_and_multiwall_rules():
    t = c.nanotube(10, 10, cells=4)
    geo = t.meta["carbon"]["tubes"][0]
    assert geo["kind"] == "armchair" and geo["chiral_angle_deg"] == pytest.approx(30.0)
    assert geo["diameter_A"] == pytest.approx(math.sqrt(3) * 1.42 * math.sqrt(300) / math.pi)
    assert geo["period_A"] == pytest.approx(math.sqrt(3) * 1.42) and t.n_atoms == 160
    assert np.allclose(_bond_lengths(t), 1.42, atol=0.02)
    r = np.linalg.norm(t.positions[:, :2] - t.positions[:, :2].mean(axis=0), axis=1)
    assert np.allclose(r, geo["diameter_A"] / 2, atol=1e-6)
    z = c.nanotube(17, 0, cells=2)
    assert z.meta["carbon"]["tubes"][0]["kind"] == "zigzag" and z.meta["carbon"]["tubes"][0]["chiral_angle_deg"] == 0
    mw = c.armchair_mwcnt(5, 3)
    assert mw.meta["carbon"]["wall_spacing_A"] == pytest.approx([3.39, 3.39], abs=0.01)
    with pytest.raises(c.CarbonError, match="periods differ"):
        c.multiwall([(10, 10), (17, 0)])
    with pytest.raises(c.CarbonError, match="innermost"):
        c.multiwall([(10, 10), (5, 5)])


@pytest.mark.amber
def test_carbon_is_typed_ca_with_only_the_accepted_improper_analog():
    s = c.graphite(4, 6, 2)
    r = c.type_carbon(s)
    assert r.ok and set(s.atoms["gaff_type"]) == {"ca"} and not s.atoms["charge"].any()
    assert r.analog_terms == [c.IMPROPER_ANALOG] and s.meta["forcefield"]["analogs"] == [c.IMPROPER_ANALOG]
    imp = s.types["improper"].rows
    assert len(imp) == 1 and imp[0].label == "ca-ca-ca-ca" and imp[0].params == (1.1, -1, 2)
    assert imp[0].provenance.analog and "c2-ca-ca-ca" in imp[0].provenance.note
    assert len(s.topology["impropers"]["type"]) == s.n_atoms
    assert {r.label for r in s.types["bond"].rows} == {"ca-ca"} and s.types["bond"].rows[0].params[1] == 1.3986


@pytest.mark.amber
@pytest.mark.lammps
def test_typed_graphite_runs_in_lammps(tmp_path):
    from molforge.core.engine import lammps as engine
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.lammps_data import write_data
    s = c.graphite(2, 3, 2)
    assert c.type_carbon(s, workdir=tmp_path / "typing").ok
    write_data(s, tmp_path / "data.c")
    write_params(s, tmp_path / "c.params")
    (tmp_path / "in.c").write_text("\n".join([
        "units real", "atom_style full", "bond_style harmonic", "angle_style harmonic", "dihedral_style fourier",
        "improper_style cvff", "pair_style lj/cut 10.0", "pair_modify mix arithmetic", "special_bonds amber",
        "read_data data.c", "include c.params", "thermo 10", "velocity all create 300 7", "fix 1 all nve",
        "run 50", ""]), encoding="utf-8")
    out = engine.run(tmp_path, "in.c", accel="cpu", threads=1)
    assert out.returncode == 0 and not out.errors, out.errors[:2]


def test_carbon_command_builds_each_kind_and_names_its_refusals():
    from typer.testing import CliRunner

    from molforge.cli import app
    run = CliRunner()
    r = run.invoke(app, ["carbon", "slab", "--repeats", "4,6", "--layers", "2"])
    assert r.exit_code == 0 and "graphite (001) slab, 192 carbon atoms" in r.output and "30 Å vacuum" in r.output
    r = run.invoke(app, ["carbon", "mwcnt", "--chirality", "5,5", "--walls", "2"])
    assert r.exit_code == 0 and "(10,10) armchair" in r.output and "wall spacings 3.390" in r.output
    for args, why in ((["graphite", "--layers", "3"], "even number"), (["graphite", "--vacuum", "10"], "use 'slab'"),
                      (["mwcnt", "--chirality", "10,0"], "armchair"), (["mwcnt", "--tubes", "10,10/17,0"], "differ")):
        r = run.invoke(app, ["carbon", *args])
        assert r.exit_code == 2 and why in r.output, (args, r.output)


@pytest.mark.amber
def test_carbon_command_types_it_as_the_projects_molecule(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    from molforge.core import session
    from molforge.core.project import Project
    r = CliRunner().invoke(app, ["carbon", "nanotube", "--chirality", "6,6", "--cells", "2",
                                 "--directory", str(tmp_path / "p")])
    assert r.exit_code == 0 and "improper ca-ca-ca-ca (parmchk2, labelled)" in r.output, r.output
    m = session.load(Project.open(tmp_path / "p")).molecule
    assert m.n_atoms == 48 and set(m.atoms["gaff_type"]) == {"ca"} and not m.atoms["charge"].any()
    assert m.cell is not None and m.meta["forcefield"]["analogs"] == [c.IMPROPER_ANALOG]


@pytest.mark.gui
def test_carbon_dialog_previews_without_building_and_refuses_what_the_builder_refuses(qtbot):
    pytest.importorskip("PySide6")
    from molforge.gui.views.carbon import CarbonDialog, build
    d = CarbonDialog()
    qtbot.addWidget(d)
    assert d.vacuum.value() == 20.0 and "240 atoms, one sheet" in d.preview.text() and d.ok.isEnabled()
    d.kind.setCurrentIndex(d.kind.findData("graphite"))
    d.layers.setValue(3)
    assert not d.ok.isEnabled() and "even number" in d.preview.text()
    d.layers.setValue(4)
    assert d.ok.isEnabled() and "960 atoms" in d.preview.text()
    d.kind.setCurrentIndex(d.kind.findData("nanotube"))
    d.chi[0].setValue(6)                                           # (6,10): m > n is refused before Build
    assert not d.ok.isEnabled() and "m ≤ n" in d.preview.text()
    d.chi[1].setValue(6)
    for kind, values in (("nanotube", {}), ("mwcnt", {"walls": 2})):
        d.kind.setCurrentIndex(d.kind.findData(kind))
        if "walls" in values:
            d.walls.setValue(values["walls"])
        s = build(d.values())                                      # the preview's count is the builder's
        assert f"{s.n_atoms} atoms" in d.preview.text(), (kind, d.preview.text())
    assert d.chi[1].value() == 6 and not d.chi[1].isEnabled()      # armchair walls: m follows n
    d.kind.setCurrentIndex(d.kind.findData("slab"))
    s = build(d.values())
    assert s.meta["carbon"]["kind"] == "graphite (001) slab" and f"{s.n_atoms} atoms" in d.preview.text()


@pytest.mark.gui
@pytest.mark.amber
def test_carbon_nanostructure_becomes_the_typed_molecule(qtbot):
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    # 480 atoms: showing it once froze the window (RDKit's ring perception on a structure with no ends)
    w.views[0].carbon_nanostructure(values={"kind": "mwcnt", "chirality": (5, 5), "walls": 3, "cells": 4})
    s = w.state.molecule
    assert s.n_atoms == 480 and set(s.atoms["gaff_type"]) == {"ca"} and w.state.typing.ok
    assert w.state.typing.analog_terms == [c.IMPROPER_ANALOG] and "C480" in w.views[0].props.text()


def test_hill_formula_matches_rdkit_without_sanitizing():
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula

    from molforge.core.build.rdkit_bridge import from_smiles, rdkit_from_system
    from molforge.core.model.elements import hill_formula
    for smi in ("CCOC(C)=O", "O", "[Na+].[Cl-]", "[NH4+]", "OS(=O)(=O)[O-]", "[O-][Si]([O-])([O-])[O-]", "FB(F)F",
                "ClCCl", "CC[O-].[Ca+2]"):
        s = from_smiles(smi)
        assert hill_formula(s.atoms["element"], s.atoms.get("formal_charge")) == CalcMolFormula(rdkit_from_system(s))
    assert hill_formula(c.armchair_mwcnt(5, 3).atoms["element"]) == "C480"


def test_graphite_check_reads_spacing_density_and_flatness_against_the_crystal(tmp_path):
    from molforge.core.io.lammps_data import write_data
    ref = c.GRAPHITE_REF
    assert ref["spacing_A"] == pytest.approx(3.3555) and ref["density_g_cm3"] == pytest.approx(2.261, abs=1e-3)
    reps = (2, 3, 2)
    s = c.graphite(*reps)
    write_data(s, tmp_path / "end.data")                          # the built sheets: perfectly flat
    a, sp = ref["a_A"], ref["spacing_A"] * 0.97                    # spacing 3 % short: fails the 2 % gate
    lx, ly, lz = reps[0] * math.sqrt(3) * a, reps[1] * a, reps[2] * sp
    rho = s.total_mass_amu() / (lx * ly * lz * 0.602214076)
    rows = [f"{k} {lx} {ly} {lz} {rho}" for k in range(20)]
    (tmp_path / "box.dat").write_text("# t bx by bz rho\n" + "\n".join(rows) + "\n")
    r = c.graphite_result(tmp_path, s, reps)
    assert r["relative_deviation"]["a_from_x_A"] == pytest.approx(0, abs=1e-9)
    assert r["relative_deviation"]["spacing_A"] == pytest.approx(-0.03)
    assert r["flatness"]["max_rms_A"] < 1e-3 and r["bonds"]["broken"] == 0
    assert not r["passed"] and "spacing -3.00 %" in r["text"] and "density +3.09 %" in r["text"]


def test_tube_check_measures_the_diameter_and_counts_broken_bonds(tmp_path):
    from molforge.core.io.lammps_data import write_data
    t = c.nanotube(6, 6, cells=3)
    write_data(t, tmp_path / "end.data")
    (tmp_path / "box.dat").write_text("# t bx by bz rho\n" + "\n".join(
        f"{k} 1 1 {t.cell.matrix[2, 2]} 1" for k in range(20)) + "\n")
    r = c.tube_result(tmp_path, t)
    assert r["passed"] and r["relative_deviation"] == pytest.approx(0, abs=1e-6) and r["radius_spread_A"] < 1e-6
    assert r["period_A"][0] == pytest.approx(t.meta["carbon"]["tubes"][0]["period_A"])


def _check_file(path, passed=True, lj="gaff"):
    import json
    path.write_text(json.dumps({"passed": passed, "date": "2026-12-09", "lj": lj,
                                "graphite": {"passed": passed, "text": "passed: spacing 3.36 Å" if passed else
                                             "failed: spacing -3.00 %"}}), encoding="utf-8")
    return path


@pytest.mark.amber
def test_the_graphite_surface_is_refused_without_a_passing_check(tmp_path):
    from molforge.core.ff import plugins
    from molforge.core.ff.plugins.base import ForceFieldError
    pl = plugins.get("gaff2_carbon")
    with pytest.raises(ForceFieldError, match="did not pass"):
        pl.load_model(str(_check_file(tmp_path / "bad.json", passed=False)), (2, 3, 2))
    with pytest.raises(ForceFieldError, match="tested GAFF2's ca Lennard-Jones"):
        pl.load_model(str(_check_file(tmp_path / "g2.json", lj="gaff2")), (2, 3, 2))
    s = pl.load_model(str(_check_file(tmp_path / "ok.json")), (2, 3, 2)).system
    row = s.types["atom"].rows[0]
    assert row.params == pytest.approx((0.0860, 2 * 1.9080 / 2 ** (1 / 6)))          # GAFF1's ca, gaff.dat
    assert "gaff.dat" in row.provenance.source and "GAFF1" in row.provenance.note
    assert "GAFF1's ca (gaff.dat) Lennard-Jones" in s.meta["carbon"]["label"]
    assert set(s.atoms["gaff_type"]) == {"ca_gr"} and [r.label for r in s.types["improper"]] == ["ca_gr-ca_gr-ca_gr-ca_gr"]
    assert s.meta["carbon"]["check"]["passed"] and "pristine (untreated surface)" in s.meta["carbon"]["label"]
    assert s.cell.matrix[2, 2] > s.positions[:, 2].max() - s.positions[:, 2].min() + 25     # vacuum for the resin


@pytest.mark.amber
@pytest.mark.packmol
def test_a_network_packed_against_graphite_keeps_its_own_types(tmp_path):
    from molforge.core.react import recipes
    from molforge.core.react.network import NotClosed
    recipe = recipes.epoxy_amine("NCCCCCCN", "C1OC1COCCOCC1CO1", "CCCCN", "COCC1CO1")
    prep = recipes.prepare(recipe, "gasteiger", tmp_path / "w", cache=tmp_path / "cache")
    surf = {"forcefield": "gaff2_carbon", "model": str(_check_file(tmp_path / "check.json")), "reps": [4, 6, 2],
            "gap": 2.5}
    box, ff = recipes.surface_box(prep, {"epoxy": 8, "amine": 4}, 1.0, surf, workdir=tmp_path / "pack")
    n = box.meta["interface"]["slab_atoms"]
    assert n == 192 and ff.surface.n_atoms == n
    t = np.asarray(box.atoms["gaff_type"]).astype(str)
    assert set(t[:n]) == {"ca_gr"} and "ca_gr" not in set(t[n:])
    assert box.meta["surface"]["carbon"]["check"]["passed"]
    bad = box.copy()
    bad.add_bonds([(0, n + 1)])
    with pytest.raises(NotClosed, match="does not react"):
        ff.retype(bad)


def test_a_flat_bottom_sheet_stays_in_the_slab():
    """2026-12-09: the bottom sheet's mean height was a rounding error below the slab's lowest point, and the
    interface builder moved it a whole period up, so a graphite slab measured as a bulk cell."""
    from molforge.core.build.interface import unwrap_slab
    s = c.graphite(4, 6, 2, vacuum=30.0)
    _u, lo, hi = unwrap_slab(s)
    assert (hi - lo) * s.cell.matrix[2, 2] == pytest.approx(c.SPACING, abs=1e-6)


@pytest.mark.gui
def test_the_interface_dialog_offers_graphite_from_a_carbon_check(qtbot, tmp_path):
    from molforge.core.project import Project
    from molforge.gui.views.interface import InterfaceDialog, prepared_carbon
    proj = Project.create(tmp_path / "p", "p")
    assert prepared_carbon(proj) == [] and prepared_carbon(None) == []
    d = proj.path("system", "surfaces")
    d.mkdir(parents=True, exist_ok=True)
    f = _check_file(d / "carbon_check.json")
    (d / "cellulose_ib.json").write_text("{}", encoding="utf-8")
    assert prepared_carbon(proj) == [f]
    dlg = InterfaceDialog(None, "", carbon=[f])
    qtbot.addWidget(dlg)
    assert dlg.gr_nx.isHidden()
    dlg.use_graphite.setChecked(True)
    assert not dlg.gr_nx.isHidden() and dlg.cel_face.isHidden() and not dlg.cleave.isEnabled()
    assert "graphite (001)" in dlg.intro.text() and "typed with GAFF2" in dlg.intro.text()
    dlg.gr_layers.setValue(3)
    v = dlg.values()
    assert v["surface"] == "graphite" and v["graphite"] == {"model": str(f), "reps": [6, 10, 3]}
    assert "cellulose" not in v and v["allow_cleave"] is False


@pytest.mark.gui
@pytest.mark.amber
@pytest.mark.packmol
@pytest.mark.orca                               # the water's RESP charges
def test_build_interface_refuses_a_failed_check_and_builds_against_graphite(qtbot, tmp_path):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    build = w.views[0]
    values = {"smiles": "O", "name": "water", "count": 30, "density": 1.0, "thickness": None, "gap": 2.5,
              "allow_cleave": False, "surface": "graphite",
              "graphite": {"model": str(_check_file(tmp_path / "bad.json", passed=False)), "reps": [3, 5, 2]}}
    build.build_interface(values)
    qtbot.waitUntil(lambda: not w.tasks.running, timeout=300000)
    assert "did not pass" in build.pack_status.text() and w.state.box is None
    values["graphite"]["model"] = str(_check_file(tmp_path / "ok.json"))
    build.build_interface(values)
    qtbot.waitUntil(lambda: not w.tasks.running, timeout=300000)
    box = w.state.box
    assert box is not None, build.pack_status.text()
    n = box.meta["interface"]["slab_atoms"]
    assert n == 3 * 5 * 4 * 2 and box.n_atoms == n + 30 * 3 and "against graphite (001), 2 sheets" in \
        build.pack_status.text()
    gt = np.asarray(box.atoms["gaff_type"]).astype(str)
    assert set(gt[:n]) == {"ca_gr"} and not any(x.endswith("_gr") for x in gt[n:])


def test_oxidised_group_model_compounds_are_closed_shell_with_their_roles(tmp_path):
    from molforge.core.build import carbon_ox as ox
    for group, n_atoms in (("OH", 39), ("COOH", 41), ("epoxide", 37)):
        s, r = ox.model_compound(group)
        assert s.n_atoms == n_atoms
        assert int(np.asarray(s.atoms["element"]).sum()) % 2 == 0  # even electron count: closed shell
        assert set(r) == set(ox.ROLES[group])
        el = np.asarray(s.atoms["element"])
        nb = s.neighbors()
        assert el[r["C*"]] == 6 and sum(el[j] == 6 for j in nb[r["C*"]]) >= 3
        if group == "epoxide":
            assert el[r["O"]] == 8 and set(nb[r["O"]]) == {r["C*"], r["C*2"]}
        else:
            assert el[r["HO"]] == 1
    rec = {"charges": {"C*": 0.1}, "sum": 0.0}
    p = tmp_path / "ch.json"
    ox.save_charges(p, "OH", rec)
    ox.save_charges(p, "COOH", rec)
    assert set(ox.load_charges(p)) == {"OH", "COOH"}
    with pytest.raises(ox.CarbonError):
        ox.model_compound("NH2")


def _group_carbons(s, groups):
    return [i for rec in groups for k, i in rec["atoms"].items() if k.startswith("C*")]


def test_oxidised_groups_sit_on_both_outer_sheets_apart_and_clear_of_each_other():
    from molforge.core.build import carbon_ox as ox
    slab = c.graphite(6, 10, 4, vacuum=30.0)
    per_face = ox.counts_for(slab, {"OH": 1.0, "COOH": 1.0, "epoxide": 1.0})
    assert per_face == {"OH": 6, "COOH": 6, "epoxide": 6}                          # 6.29 nm² per face
    s, groups = ox.oxidise(slab, per_face, seed=2)
    assert len(groups) == 36 and sum(rec["face"] == "top" for rec in groups) == 18
    z = slab.positions[:, 2]
    for rec in groups:                                     # on an outer sheet, the group outward of it
        cz = z[rec["atoms"]["C*"]]
        assert cz == pytest.approx(z.max()) if rec["face"] == "top" else cz == pytest.approx(z.min())
        oz = s.positions[rec["atoms"]["O"], 2]
        assert (oz > cz + 1.0) if rec["face"] == "top" else (oz < cz - 1.0)
    nb = s.neighbors()
    sites = {}
    for rec in groups:
        for k, i in rec["atoms"].items():
            if k.startswith("C*"):
                sites[i] = id(rec)
    for i, owner in sites.items():                         # no two groups one or two sheet bonds apart
        near = {int(m) for m in nb[i]} | {int(k) for m in nb[i] for k in nb[m]}
        assert all(sites[j] == owner for j in near if j in sites)
    gt = np.asarray(s.atoms["gaff_type"]).astype(str)
    assert sorted(set(gt)) == ["c", "c3", "ca", "cx", "ho", "o", "oh", "op"]
    assert (gt == "cx").sum() == 24 and (gt == "op").sum() == 12
    el = np.asarray(s.atoms["element"])
    owner = np.full(s.n_atoms, -1)
    for k, rec in enumerate(groups):
        for i in rec["atoms"].values():
            owner[i] = k
    g = np.flatnonzero(owner >= 0)
    d = s.cell.minimum_image((s.positions[g][:, None] - s.positions[g][None]).reshape(-1, 3))
    r = np.sqrt((d * d).sum(1)).reshape(len(g), len(g))
    other = owner[g][:, None] != owner[g][None, :]
    heavy = (el[g][:, None] > 1) & (el[g][None, :] > 1)
    assert (r[other & heavy] >= ox.CLASH_HEAVY_A - 1e-6).all() and (r[other] >= ox.CLASH_H_A - 1e-6).all()
    assert ox.oxygen_ratio(s)["O_per_C_outer"] == pytest.approx((12 + 24 + 12) / 480)
    s2, _ = ox.oxidise(slab, per_face, seed=2)
    assert np.allclose(s2.positions, s.positions)            # the seed fixes the surface


def test_oxidation_refuses_what_does_not_fit():
    from molforge.core.build import carbon_ox as ox
    with pytest.raises(ox.OxidationError, match="at least 2 sheets"):
        ox.oxidise(c.graphite(4, 6, 1, vacuum=30.0), {"OH": 1})
    slab = c.graphite(4, 6, 2, vacuum=30.0)
    with pytest.raises(ox.OxidationError, match="no room for another"):
        ox.oxidise(slab, {"epoxide": 40})
    with pytest.raises(ox.OxidationError, match="not among"):
        ox.counts_for(slab, {"NH2": 1})
    with pytest.raises(ox.OxidationError, match="no fitted charges"):
        s, groups = ox.oxidise(slab, {"OH": 1})
        ox.set_charges(s, groups, {})


@pytest.mark.amber
def test_an_oxidised_surface_comes_from_its_spec_neutral_with_only_the_accepted_analogs(tmp_path):
    from molforge.core.build import carbon_ox as ox
    from molforge.core.ff import plugins
    from molforge.core.ff.plugins.base import ForceFieldError
    from molforge.core.ff.plugins.carbon import oxidation_spec
    q = {"OH": {"C*": 0.15, "O": -0.65, "HO": 0.42}, "epoxide": {"C*": 0.2, "C*2": 0.2, "O": -0.41}}
    chf = tmp_path / "ch.json"
    for g, ch in q.items():
        ox.save_charges(chf, g, {"charges": ch, "rrms": 0.1, "method": "test"})
    with pytest.raises(ForceFieldError, match="no fitted charges for \\['COOH'\\]"):
        oxidation_spec({"OH": 1, "COOH": 1}, 3, chf)
    spec = oxidation_spec({"OH": 1.0, "epoxide": 0.5, "COOH": 0}, 3, chf)
    assert set(spec["densities"]) == {"OH", "epoxide"} and spec["charges"]["OH"]["charges"] == q["OH"]
    s = plugins.get("gaff2_carbon").load_model(str(_check_file(tmp_path / "ok.json")), (4, 6, 2),
                                                oxidation=spec).system
    rec = s.meta["carbon"]["oxidation"]
    assert rec["per_face"] == {"OH": 3, "COOH": 0, "epoxide": 1} and rec["groups"] == 8      # 2.52 nm² a face
    assert set(rec["analogs"]) == {c.IMPROPER_ANALOG, *ox.EPOXIDE_ANALOGS}
    assert float(np.sum(s.atoms["charge"])) == pytest.approx(0.0, abs=1e-9)
    gt = np.asarray(s.atoms["gaff_type"]).astype(str)
    assert all(t.endswith("_gr") for t in gt) and "oh_gr" in gt
    lj = {r.label: r.params for r in s.types["atom"].rows}
    assert lj["ca_gr"] == pytest.approx((0.0860, 2 * 1.9080 / 2 ** (1 / 6)))      # the sheet: GAFF1's ca
    assert lj["c3_gr"][0] == pytest.approx(0.1078)                                # the groups: GAFF2's
    lab = s.meta["carbon"]["label"]
    assert "oxidised both faces" in lab and "do not react" in lab and "parmchk2 analogs (5" in lab


def test_the_interface_dialog_offers_oxidation_only_for_fitted_groups(qtbot, tmp_path):
    from molforge.core.build import carbon_ox as ox
    from molforge.gui.views.interface import InterfaceDialog
    d = InterfaceDialog(None, "", carbon=[_check_file(tmp_path / "ok.json")])
    qtbot.addWidget(d)
    d.use_graphite.setChecked(True)
    assert not d.gr_ox.isEnabled() and "No fitted charges yet" in d.gr_ox_note.text()
    chf = tmp_path / "ch.json"
    ox.save_charges(chf, "OH", {"charges": {"C*": 0.15, "O": -0.65, "HO": 0.42}})
    d = InterfaceDialog(None, "", carbon=[_check_file(tmp_path / "ok.json")], ox_charges=chf)
    qtbot.addWidget(d)
    d.use_graphite.setChecked(True)
    assert d.gr_ox.isEnabled() and "Fitted charges: OH" in d.gr_ox_note.text()
    assert "oxidation" not in d.values()["graphite"]
    d.gr_ox.setChecked(True)
    assert d.gr_dens["OH"].isEnabled() and not d.gr_dens["COOH"].isEnabled()
    d.gr_dens["OH"].setValue(1.5)
    d.gr_seed.setValue(7)
    assert d.values()["graphite"]["oxidation"] == {"densities": {"OH": 1.5}, "seed": 7, "charges_file": str(chf)}


@pytest.mark.amber
@pytest.mark.packmol
@pytest.mark.orca                               # the water's RESP charges
def test_build_interface_packs_water_against_oxidised_graphite(qtbot, tmp_path):
    from PySide6.QtWidgets import QApplication

    from molforge.core.build import carbon_ox as ox
    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    chf = tmp_path / "ch.json"
    ox.save_charges(chf, "OH", {"charges": {"C*": 0.15, "O": -0.65, "HO": 0.42}})
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    build = w.views[0]
    values = {"smiles": "O", "name": "water", "count": 30, "density": 1.0, "thickness": None, "gap": 2.5,
              "allow_cleave": False, "surface": "graphite",
              "graphite": {"model": str(_check_file(tmp_path / "ok.json")), "reps": [4, 6, 2],
                           "oxidation": {"densities": {"OH": 1.0}, "seed": 3, "charges_file": str(chf)}}}
    build.build_interface(values)
    qtbot.waitUntil(lambda: not w.tasks.running, timeout=300000)
    box = w.state.box
    assert box is not None, build.pack_status.text()
    n = box.meta["interface"]["slab_atoms"]
    assert n == 192 + 2 * 3 * 2                              # three OH (O and H) on each face
    gt = np.asarray(box.atoms["gaff_type"]).astype(str)
    assert {"oh_gr", "ho_gr", "c3_gr"} <= set(gt[:n]) and not any(x.endswith("_gr") for x in gt[n:])
    assert float(np.sum(box.atoms["charge"][:n])) == pytest.approx(0.0, abs=1e-9)


def test_a_large_graphite_slab_is_written_as_a_molblock_with_aromatic_bonds():
    import re

    from rdkit import Chem

    from molforge.core.build.rdkit_bridge import to_molblock
    s = c.graphite(9, 16, 4, vacuum=30.0)          # the cures' slab: RDKit cannot kekulize it
    block = to_molblock(s)
    assert len(re.findall(r"^M  V30 \d+ 4 \d+ \d+$", block, re.M)) == s.n_bonds          # every bond aromatic
    back = Chem.MolFromMolBlock(block, removeHs=False, sanitize=False)
    assert (back.GetNumAtoms(), back.GetNumBonds()) == (s.n_atoms, s.n_bonds)
    piece = to_molblock(c.graphite(1, 2, 2, vacuum=30.0))                 # a small piece: RDKit, Kekulé, as before
    assert "V2000" in piece and not re.search(r"^M  V30 \d+ 4 ", piece, re.M)
