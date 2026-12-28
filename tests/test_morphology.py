"""BFDH morphology (ADR-0048): reflection conditions, equivalent faces, the Wulff shape."""

import json
from pathlib import Path

import pytest

from molforge.core.build import crystal as cx
from molforge.core.build import morphology as mo

FIX = Path(__file__).parent / "fixtures" / "crystals"


def _faces(name, **kw):
    m = mo.bfdh(cx.read_crystal(FIX / name), **kw)
    return m, {f.hkl: f for f in m.faces}


def test_nacl_face_centring_doubles_100_and_110():
    m, F = _faces("nacl.cif")
    assert F[(1, 0, 0)].order == 2 and F[(1, 1, 0)].order == 2 and F[(1, 1, 1)].order == 1
    assert m.faces[0].hkl == (1, 1, 1)                      # BFDH's well-known octahedral NaCl
    assert F[(1, 0, 0)].multiplicity == 6 and F[(1, 1, 1)].multiplicity == 8


def test_urea_screw_axes_double_100_only():
    m, F = _faces("urea_cod9017316.cif")
    assert m.space_group.startswith("P-42_1m")
    assert F[(1, 0, 0)].order == 2                          # 2_1 along a: h00, h odd, absent
    assert F[(0, 0, 1)].order == 1 and F[(1, 1, 0)].order == 1
    assert F[(0, 0, 1)].d_eff == pytest.approx(4.689, abs=1e-3)
    shown = {f.hkl for f in m.faces if f.area_pct > 0.05}
    assert shown == {(0, 0, 1), (1, 1, 0), (1, 0, 1)}


def test_graphite_63_screw_doubles_001():
    _, F = _faces("graphite.cif")
    assert F[(0, 0, 1)].order == 2 and F[(0, 0, 1)].d_eff == pytest.approx(3.356, abs=2e-3)


def test_quartz_prism_and_two_rhombohedra():
    m, F = _faces("quartz_alpha.cif")
    shown = {f.hkl for f in m.faces if f.area_pct > 0.05}
    assert shown == {(1, 0, 0), (1, 0, 1), (0, 1, 1)}       # m{10-10}, r and z rhombohedra
    assert F[(0, 0, 1)].order == 3                          # 3_2 along c
    assert sum(f.area_pct for f in m.faces) == pytest.approx(100.0, abs=1e-6)
    assert m.habit.aspect_ratio > 1.5                       # elongated along c


def test_cli_writes_report_obj_png(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    r = CliRunner().invoke(app, ["morphology", str(FIX / "urea_cod9017316.cif"), "--out", str(tmp_path)])
    assert r.exit_code == 0, r.output
    rep = json.loads((tmp_path / "urea_cod9017316_morphology_bfdh.json").read_text(encoding="utf-8"))
    assert rep["faces"][0]["hkl"] == [0, 0, 1] and rep["citations"]
    obj = (tmp_path / "urea_cod9017316_morphology_bfdh.obj").read_text(encoding="utf-8")
    assert obj.count("\ng ") == 3 and "\nf " in obj
    assert (tmp_path / "urea_cod9017316_morphology_bfdh.png").stat().st_size > 1000


def test_yeh_berkowitz_term_of_two_charges():
    import math

    import numpy as np

    from molforge.core.model.system import Cell, System
    s = System("pair")
    s.add_atoms(np.array([1, 1]), np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 2.0]]))
    s.atoms["charge"] = np.array([0.5, -0.5])
    s.cell = Cell(np.diag([10.0, 12.0, 1.0]))
    t, e, mz = mo.slice_system(s, vacuum=40.0)
    lz = mo.SLAB_FACTOR * 42.0
    assert mz == pytest.approx(-1.0)                       # q z summed: +0.5 at the bottom, −0.5 two Å up
    assert e == pytest.approx(2 * math.pi * mo.QQR2E / (10.0 * 12.0 * lz))
    assert t.positions[:, 2].mean() == pytest.approx(lz / 2)


from molforge.core import tools  # noqa: E402

needs_lammps = pytest.mark.skipif(tools.lammps().path is None, reason="LAMMPS not available")


@needs_lammps
def test_urea_attachment_energies_gasteiger(tmp_path):
    """The whole route on urea with quick charges: E_att = E_latt − E_slice for each cut, a habit of three forms."""
    from molforge.core import workflow as wf
    cr = cx.read_crystal(FIX / "urea_cod9017316.cif")
    t = cr.species().molecules[0].copy()
    assert wf.parametrize(t, "gasteiger", allow_analogs=True, workdir=tmp_path / "ff").ok
    m = mo.attachment(cr, [t], tmp_path / "lmp", max_families=5, threads=2)
    e = m.extra["e_latt_kcal_mol"]
    assert -12 < e < -4                                   # Gasteiger charges: a weakly bound crystal
    for cuts in m.extra["cuts"].values():
        for c in cuts:
            assert c["e_att"] == pytest.approx(e - c["e_slice"])
    F = {f.hkl: f for f in m.faces}
    assert F[(0, 0, 1)].rate == pytest.approx(3.68, abs=0.15) and F[(1, 1, 0)].rate == pytest.approx(3.25, abs=0.15)
    assert sum(f.area_pct for f in m.faces) == pytest.approx(100.0, abs=1e-6)


def test_the_measured_lattice_keeps_the_cif_cell_and_reports_its_pressure(tmp_path):
    """lattice="measured" (as HABIT): the CIF's cell is held, only positions are minimised, and the pressure the force
    field leaves in that cell is reported instead of a strain."""
    from molforge.core import workflow as wf
    cr = cx.read_crystal(FIX / "urea_cod9017316.cif")
    t = cr.species().molecules[0].copy()
    assert wf.parametrize(t, "gasteiger", allow_analogs=True, workdir=tmp_path / "ff").ok
    m = mo.attachment(cr, [t], tmp_path / "lmp", max_families=3, threads=2, lattice="measured")
    assert m.extra["lattice"] == "measured"
    assert all(abs(v) < 1e-9 for v in m.extra["strain"].values())
    assert m.extra["pressure_norm_atm"] > 0
    assert any("measured" in n for n in m.notes)
    with pytest.raises(mo.MorphologyError):
        mo.relax_crystal(cr, cr.species(), [t], tmp_path / "x", lattice="experimental")


def test_urea_slices_carry_no_net_dipole(tmp_path):
    """Urea (−42m) is not a polar crystal: its molecules point up and down c in equal numbers, so no whole-molecule
    slice has a dipole along its normal (the depolarisation term reported for polar crystals is zero)."""
    from molforge.core import workflow as wf
    cr = cx.read_crystal(FIX / "urea_cod9017316.cif")
    t = cr.species().molecules[0].copy()
    assert wf.parametrize(t, "gasteiger", allow_analogs=True, workdir=tmp_path / "ff").ok
    m = mo.attachment(cr, [t], tmp_path / "lmp", max_families=3, threads=2, lattice="measured")
    assert all(c["dipole_term"] < 1e-3 for cuts in m.extra["cuts"].values() for c in cuts)


def test_repeats_make_every_periodic_width_at_least_twice_the_cutoff():
    import numpy as np
    assert mo.repeats_for(np.diag([5.584, 5.584, 4.689])) == (5, 5, 6)        # urea: 27.9, 27.9, 28.1 Å
    hexa = np.array([[2.464, 0, 0], [-1.232, 2.134, 0], [0, 0, 6.711]])       # graphite: width 2.134 Å, not 2.464
    assert mo.repeats_for(hexa)[:2] == (12, 12)
