"""Powder patterns with instrument physics and measured-pattern tools (ADR-0055)."""
from __future__ import annotations

import numpy as np
import pytest
from pymatgen.core import Lattice, Structure

from molforge.core.analysis import powder as pw
from molforge.core.analysis import scattering as sc
from molforge.core.analysis.scattering import ScatteringError


def _nacl(a=5.64):
    return Structure.from_spacegroup("Fm-3m", Lattice.cubic(a), ["Na", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.5]])


def test_plain_pattern_matches_pymatgen_peak_for_peak():
    p0 = sc.powder_pattern(_nacl(), two_theta=(20, 90), fwhm=0.1)
    p1 = pw.pattern(_nacl(), pw.PowderSettings(two_theta=(20, 90)))
    assert len(p0.two_theta) == len(p1.two_theta) == 9
    assert np.allclose(p0.two_theta, p1.two_theta)
    assert np.allclose(p0.intensity, p1.intensity, rtol=1e-9)
    assert p1.hkl[1] == "(2 0 0) ×6" and p1.meta["multiplicity"][1] == 6
    # the profile's area is the integrated intensity
    assert np.trapezoid(p1.profile, p1.grid) == pytest.approx(p1.intensity.sum(), rel=0.01)


def test_debye_waller_weakens_high_angles_most():
    p = pw.pattern(_nacl(), pw.PowderSettings(two_theta=(20, 90)))
    b = pw.pattern(_nacl(), pw.PowderSettings(two_theta=(20, 90), b_iso={"Na": 1.5, "Cl": 1.5}))
    ratio = b.intensity / p.intensity
    assert np.all(np.diff(ratio) < 0)
    # one element's B: exactly exp(−2 B s²), s = 1/(2d)
    assert ratio == pytest.approx(np.exp(-2 * 1.5 / (4 * p.d ** 2)), rel=1e-9)


def test_ka2_adds_half_the_area():
    p = pw.pattern(_nacl(), pw.PowderSettings(two_theta=(20, 90)))
    k = pw.pattern(_nacl(), pw.PowderSettings(two_theta=(20, 90), ka2=True))
    assert np.trapezoid(k.profile, k.grid) / np.trapezoid(p.profile, p.grid) == pytest.approx(1.5, abs=0.01)
    with pytest.raises(ScatteringError, match="Kα1"):
        pw.pattern(_nacl(), pw.PowderSettings(wavelength=1.5, ka2=True))


def test_neutron_pattern_has_no_polarisation_and_uses_lengths():
    n = pw.pattern(_nacl(), pw.PowderSettings(two_theta=(20, 90), radiation="neutron"))
    # (111) of NaCl: |4(b_Na − b_Cl)|², (200): |4(b_Na + b_Cl)|²; Lorentz factor only
    bna, bcl = sc.NEUTRON_B_FM["Na"], sc.NEUTRON_B_FM["Cl"]
    th = np.radians(n.two_theta[:2] / 2)
    lor = 1 / (np.sin(th) ** 2 * np.cos(th))
    expect = np.array([8 * (4 * (bna - bcl)) ** 2, 6 * (4 * (bna + bcl)) ** 2]) * lor
    assert n.intensity[:2] == pytest.approx(expect, rel=1e-9)


def test_march_dollase_is_neutral_at_r_one_and_boosts_the_chosen_planes():
    p = pw.pattern(_nacl(), pw.PowderSettings(two_theta=(20, 90)))
    one = pw.pattern(_nacl(), pw.PowderSettings(two_theta=(20, 90), preferred=((1, 1, 1), 1.0)))
    assert np.allclose(one.intensity, p.intensity)
    o = pw.pattern(_nacl(), pw.PowderSettings(two_theta=(20, 90), preferred=((1, 1, 1), 0.7)))
    assert o.intensity[0] / o.intensity[1] > p.intensity[0] / p.intensity[1]


def test_caglioti_widths_and_size_strain_in_quadrature():
    s = pw.PowderSettings(caglioti=(0.01, -0.005, 0.004))
    th = np.radians(np.array([30.0, 60.0]) / 2)
    w = pw.widths([30.0, 60.0], 1.54056, s)
    assert w == pytest.approx(np.sqrt(0.01 * np.tan(th) ** 2 - 0.005 * np.tan(th) + 0.004))
    s = pw.PowderSettings(fwhm=0.0, size_nm=50, strain=0.002)
    w = pw.widths([40.0], 1.54056, s)[0]
    th = np.radians(20.0)
    size = np.degrees(0.9 * 1.54056 / (500 * np.cos(th)))
    strain = np.degrees(4 * 0.002 * np.tan(th))
    assert w == pytest.approx(np.hypot(size, strain))


def test_williamson_hall_recovers_size_and_strain():
    s = pw.PowderSettings(two_theta=(20, 120), fwhm=0.05, size_nm=50, strain=0.002, eta=0.0)
    m = pw.pattern(_nacl(), s)
    fits = pw.fit_peaks(m.grid, m.profile, m.two_theta[m.intensity > 0.05 * m.intensity.max()], eta=0.0)
    tt = np.array([f.centre for f in fits if f.ok])
    w = np.array([f.fwhm for f in fits if f.ok])
    r = pw.williamson_hall(tt, w, 1.54056, instrumental=0.05, form="quadratic")
    assert r["size_nm"] == pytest.approx(50, rel=0.01)
    assert r["strain"] == pytest.approx(0.002, rel=0.01)


def test_cell_refinement_recovers_the_lattice_and_zero_shift():
    meas = pw.pattern(_nacl(5.66), pw.PowderSettings(two_theta=(20, 90), zero_shift=0.03))
    y = meas.profile + np.random.default_rng(0).normal(0, meas.profile.max() * 0.002, len(meas.grid))
    r = pw.refine_cell(_nacl(5.64), meas.grid, y, pw.PowderSettings(two_theta=(20, 90)))
    assert r["crystal_system"] == "cubic"
    assert r["refined"]["a"] == pytest.approx(5.66, abs=1e-3)
    assert r["zero_shift"] == pytest.approx(0.03, abs=3e-3)
    assert r["change_pct"]["a"] == pytest.approx(100 * 0.02 / 5.64, rel=0.05)


def test_crystallinity_recovers_a_known_mixture():
    pc = pw.pattern(_nacl(), pw.PowderSettings(two_theta=(5, 40), step=0.02))
    x, cr = pc.grid, pc.profile
    am = np.exp(-0.5 * ((x - 20) / 4) ** 2)
    a_true, b_true = 1.0, 0.8 * cr.max()
    y = a_true * cr + b_true * am + 5.0
    r = pw.crystallinity(x, y, cr, am, background_degree=0)
    ic = np.trapezoid(a_true * cr, x)
    ia = np.trapezoid(b_true * am, x)
    assert r["crystallinity"] == pytest.approx(ic / (ic + ia), abs=0.005)


def test_segal_index():
    x = np.arange(10, 30, 0.02)
    y = 20 + 100 * np.exp(-0.5 * ((x - 22.7) / 0.5) ** 2)
    r = pw.segal_index(x, y)
    assert r["CrI"] == pytest.approx((y.max() - 20) / y.max(), rel=1e-3)
    assert r["two_theta_200"] == pytest.approx(22.7, abs=0.02)


def test_lab_curve_of_an_ideal_gas_is_the_mean_square_form_factor():
    q = np.linspace(0.1, 10, 200)
    tt = np.linspace(10, 100, 50)
    one = pw.lab_curve(q, np.ones_like(q), {"C": 0.5, "O": 0.5}, tt, 1.54056, polarisation=False)
    qq = sc.q_from_two_theta(tt, 1.54056)
    expect = 0.5 * sc.form_factor("C", qq) ** 2 + 0.5 * sc.form_factor("O", qq) ** 2
    assert one == pytest.approx(expect)


def test_shifts_between_two_cells():
    a = pw.pattern(_nacl(5.64), pw.PowderSettings(two_theta=(20, 90)))
    b = pw.pattern(_nacl(5.70), pw.PowderSettings(two_theta=(20, 90)))
    rows = pw.shifts(a, b)
    assert rows and all(r["shift"] < 0 for r in rows)
    assert rows[0]["d_b"] / rows[0]["d_a"] == pytest.approx(5.70 / 5.64)
