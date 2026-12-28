"""Fibre (2D) diffraction (ADR-0055 C4)."""
from __future__ import annotations

import numpy as np
import pytest

from molforge.core.analysis import fibre as fb
from molforge.core.analysis import powder as pw


def _tetragonal():
    from pymatgen.core import Lattice, Structure
    return Structure.from_spacegroup("P4/mmm", Lattice.tetragonal(4.0, 6.0), ["C"], [[0, 0, 0]])


@pytest.mark.parametrize("sigma", [3.0, 20.0, 70.0])
def test_pole_density_averages_to_one(sigma):
    a = np.linspace(0, np.pi, 4001)
    for psi in (0.05, 0.7, 1.55):
        f = fb.pole_density(a, psi, sigma)
        assert np.trapezoid(f * np.sin(a), a) / 2 == pytest.approx(1.0, abs=2e-3)


def test_herman_limits():
    assert fb.herman(0.5) == pytest.approx(1.0, abs=1e-3)
    assert fb.herman(1e5) == pytest.approx(0.0, abs=1e-3)


def test_random_spread_gives_the_powder_ring_and_alignment_sorts_the_reflections():
    st = _tetragonal()
    s = pw.PowderSettings(two_theta=(10, 60), fwhm=0.2)
    rnd = fb.pattern(st, (0, 0, 1), 1e4, s)
    p = pw.pattern(st, s)
    prof = np.interp(rnd.two_theta, p.grid, p.profile)
    m = prof > 0.05 * prof.max()
    assert np.max(np.abs(rnd.image[m] / prof[m, None] - 1)) < 0.02
    f = fb.pattern(st, (0, 0, 1), 3.0, s)
    i100 = np.argmin(abs(f.two_theta - 22.21))                    # (100): ψ 90°, on the equator only
    i001 = np.argmin(abs(f.two_theta - 14.75))                    # (001): ψ 0°, towards the meridian
    assert f.cut(90)[i100] > 1e3 * max(f.cut(0)[i100], 1e-12)
    assert f.cut(0)[i001] > 1e3 * max(f.cut(90)[i001], 1e-12)
    psi = {r["hkl"]: r["psi"] for r in f.reflections}
    assert psi[(1, 0, 0)] == pytest.approx(90.0) and psi[(0, 0, 1)] == pytest.approx(0.0, abs=1e-6)


def test_refusals():
    with pytest.raises(fb.FibreError, match="spread"):
        fb.pattern(_tetragonal(), (0, 0, 1), 0.0)
    with pytest.raises(fb.FibreError, match="not all zero"):
        fb.pattern(_tetragonal(), (0, 0, 0), 5.0)


def test_fibre_command(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    _tetragonal().to(filename=str(tmp_path / "t.cif"))
    res = CliRunner().invoke(app, ["fibre", str(tmp_path / "t.cif"), "--spread", "5", "--two-theta", "10,40"])
    assert res.exit_code == 0, res.output
    assert "Herman f" in res.output and (tmp_path / "t_fibre.png").exists()
    assert (tmp_path / "t_fibre_cuts.csv").exists() and (tmp_path / "t_fibre_reflections.csv").exists()


def _frame(pos, L):
    from molforge.core.analysis.pipeline.frame import Cell, Frame
    return Frame({"position": np.asarray(pos) % L, "element": np.array(["C"] * len(pos))},
                 cell=Cell(np.eye(3) * L, np.zeros(3)))


def test_box_route_aligned_rods_and_a_fluid():
    """Rods along z (2.5 Å spacing, 6 Å lateral lattice): the lateral reflection sits on the equator; a random fluid
    scatters the same at every angle."""
    L = 30.0
    rng = np.random.default_rng(0)
    xy = np.stack(np.meshgrid(np.arange(0, L, 6.0), np.arange(0, L, 6.0)), -1).reshape(-1, 2)
    frames = []
    for _ in range(2):
        p = xy + rng.normal(0, 0.3, xy.shape)
        z0 = rng.random(len(p)) * 2.5
        frames.append(_frame(np.concatenate([np.column_stack([np.full(12, x), np.full(12, y), z + np.arange(12) * 2.5])
                                             for (x, y), z in zip(p, z0)]), L))
    bf = fb.box_intensity(frames, q_max=3.0, q_bins=30)
    assert fb.anisotropy(bf, (0.95, 1.15))["P2"] < -0.45                       # (10) of the lateral lattice
    i = np.argmin(abs(bf.q - 2 * np.pi / 2.5))
    assert bf.intensity[i, -1] > 2 * np.nanmax(bf.intensity[i, 1:-1])          # the rod period: on the meridian
    fluid = [_frame(rng.random((1200, 3)) * L, L) for _ in range(3)]
    assert abs(fb.anisotropy(fb.box_intensity(fluid, q_max=3.0, q_bins=30), (1.5, 2.9))["P2"]) < 0.05
    with pytest.raises(fb.FibreError, match="not all zero"):
        fb.box_intensity(fluid, axis=(0, 0, 0))


def test_fibre_command_on_a_graphite_data_file(tmp_path):
    """Graphite with c along z: (002) on the meridian near 26.5°, (100) on the equator near 42.4°."""
    import csv

    from scipy.signal import find_peaks
    from typer.testing import CliRunner

    from molforge.cli import app
    from molforge.core.build import carbon as c
    from molforge.core.io.lammps_data import write_data
    write_data(c.graphite(6, 4, 4), tmp_path / "g.data")
    res = CliRunner().invoke(app, ["fibre", str(tmp_path / "g.data"), "--two-theta", "20,50", "--q-step", "0.02"])
    assert res.exit_code == 0, res.output
    rows = [r for r in csv.reader(open(tmp_path / "g_fibre_cuts.csv", encoding="utf-8")) if r and r[0][0] != "#"]
    h, d = rows[0], np.array([[float(x) for x in r] for r in rows[1:]])
    tt = d[:, h.index("two_theta")]

    def peaks(col):
        y = d[:, h.index(col)]
        return tt[find_peaks(y, prominence=0.2 * y.max())[0]]
    assert np.min(np.abs(peaks("meridian") - 26.5)) < 0.6
    assert np.min(np.abs(peaks("equator") - 42.4)) < 0.8
    assert "halo peak" in res.output


def test_fibre_frames_are_a_python_slice(tmp_path):
    """--frames -1: is the last frame; a slice that picks nothing, or isn't one, is refused."""
    from typer.testing import CliRunner

    from molforge.cli import app
    from molforge.core.build import carbon as c
    from molforge.core.io.lammps_data import write_data
    write_data(c.graphite(4, 3, 2), tmp_path / "g.data")
    run = lambda f: CliRunner().invoke(app, ["fibre", str(tmp_path / "g.data"), "--frames", f,
                                             "--two-theta", "20,50"])
    assert run("-1:").exit_code == 0
    r = run("5:")
    assert r.exit_code == 2 and "picks none" in r.output
    assert run("x").exit_code == 2
