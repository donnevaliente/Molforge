"""The Debye equation for finite objects (ADR-0055 C3)."""
from __future__ import annotations

import numpy as np
import pytest

from molforge.core.analysis import debye as db
from molforge.core.analysis import scattering as sc


def test_one_atom_and_a_pair():
    q = np.array([0.5, 2.0, 6.0])
    one = db.intensity([[0, 0, 0]], ["O"], q)
    assert one.intensity == pytest.approx(sc.form_factor("O", q) ** 2)
    two = db.intensity([[0, 0, 0], [0, 0, 1.5]], ["C", "C"], q, bin_width=1e-4)
    f = sc.form_factor("C", q)
    assert two.intensity == pytest.approx(f ** 2 * (1 + np.sin(1.5 * q) / (1.5 * q)), rel=1e-4)   # half a bin off the exact distance


def test_debye_equals_the_orientation_average():
    """The Debye sum is the exact orientational average of |Σ w exp(iq·r)|²."""
    rng = np.random.default_rng(3)
    x = rng.normal(size=(40, 3)) * 3
    el = ["C"] * 25 + ["O"] * 15
    q = np.array([0.3, 1.0, 2.5, 5.0])
    a = db.intensity(x, el, q, bin_width=0.001).intensity
    b = db.orientation_average(x, el, q, n_dir=20000)
    assert a == pytest.approx(b, rel=0.02)


def test_a_silicon_sphere_peaks_at_the_bragg_angles():
    from pymatgen.core import Lattice, Structure
    from scipy.signal import find_peaks
    si = Structure.from_spacegroup("Fd-3m", Lattice.cubic(5.431), ["Si"], [[0, 0, 0]])
    pos, el = db.cluster_from_crystal(si, 50.0)
    assert len(pos) == pytest.approx(4 / 3 * np.pi * 25 ** 3 * 8 / 5.431 ** 3, rel=0.03)
    tt = np.arange(20, 60, 0.02)
    y = db.lab_curve(db.intensity(pos, el, sc.q_from_two_theta(tt, 1.54056)), tt, 1.54056)
    pk, _ = find_peaks(y, prominence=0.05 * y.max())
    assert tt[pk] == pytest.approx([28.44, 47.30, 56.12], abs=0.1)     # (111), (220), (311)


def test_limits_and_refusals():
    with pytest.raises(db.DebyeError, match="q must"):
        db.intensity([[0, 0, 0]], ["C"], [0.0])
    with pytest.raises(db.DebyeError, match="not finite"):
        db.histograms(np.array([[0, 0, 0], [np.nan, 0, 0]]), ["C", "C"])
    b = db.intensity([[0, 0, 0], [0, 0, 2]], ["C", "C"], np.array([3.0]), b_iso=5.0)
    a = db.intensity([[0, 0, 0], [0, 0, 2]], ["C", "C"], np.array([3.0]))
    assert abs(b.intensity[0] - sc.form_factor("C", 3.0) ** 2) < abs(a.intensity[0] - sc.form_factor("C", 3.0) ** 2)


def test_debye_command(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    (tmp_path / "w.xyz").write_text("3\nwater\nO 0 0 0\nH 0.757 0.586 0\nH -0.757 0.586 0\n")
    res = CliRunner().invoke(app, ["debye", str(tmp_path / "w.xyz"), "--q-range", "0.1,8", "--points", "200"])
    assert res.exit_code == 0, res.output
    assert (tmp_path / "w_debye.csv").exists() and "3 atoms" in res.output
