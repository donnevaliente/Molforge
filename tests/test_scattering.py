"""Simulated scattering (ADR-0038): crystal powder patterns against an independent sum, S(q) against known limits,
the measured-pattern comparison, the Scattering modifier and the two commands."""
from __future__ import annotations

import numpy as np
import pytest
from pymatgen.core import Lattice, Structure

from molforge.core.analysis import scattering as sc
from molforge.core.analysis.pipeline.frame import Cell, Frame
from molforge.core.analysis.pipeline.pipeline import Pipeline
from molforge.core.analysis.pipeline.sources import Source


def nacl():
    return Structure.from_spacegroup("Fm-3m", Lattice.cubic(5.64), ["Na", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.5]])


def silicon():
    return Structure.from_spacegroup("Fd-3m", Lattice.cubic(5.431), ["Si"], [[0, 0, 0]])


def gas(n=1500, L=25.0, seed=1, elements=("C", "O", "H")):
    rng = np.random.default_rng(seed)
    el = np.array([elements[i % len(elements)] for i in range(n)])
    return Frame({"position": rng.random((n, 3)) * L, "element": el}, cell=Cell(np.eye(3) * L, np.zeros(3)))


class Frames(Source):
    def __init__(self, frames):
        self._f = frames

    def __len__(self):
        return len(self._f)

    def frame(self, i):
        return self._f[i].copy()


# ------------------------------------------------------------------------------------------------ crystals
@pytest.mark.parametrize("make", [nacl, silicon])
def test_pymatgen_intensities_match_molforges_own_sum(make):
    """The check on pymatgen (⚑ a): its peaks equal MolForge's direct structure-factor sum, and every reflection it
    leaves out is (near) extinct."""
    st = make()
    p = sc.powder_pattern(st, two_theta=(10, 90))
    t, i = sc.direct_peaks(st, two_theta=(10, 90))
    match = [int(np.argmin(abs(t - x))) for x in p.two_theta]
    assert np.allclose(t[match], p.two_theta, atol=1e-6)
    assert np.allclose(i[match], p.intensity, rtol=1e-9)
    others = np.delete(i, match)
    assert (others < 1e-6 * p.intensity.max()).all()


def test_bragg_positions_and_hkl():
    """Si (111) at d = a/√3 by Bragg's law with Cu Kα1; the strongest NaCl line is (200)."""
    p = sc.powder_pattern(silicon(), two_theta=(10, 90))
    d111 = 5.431 / np.sqrt(3)
    assert p.two_theta[0] == pytest.approx(2 * np.degrees(np.arcsin(1.54056 / (2 * d111))), abs=1e-4)
    assert "(1 1 1)" in p.hkl[0]
    q = sc.powder_pattern(nacl(), two_theta=(10, 90))
    assert "(2 0 0)" in q.hkl[int(np.argmax(q.intensity))]


def test_peak_shapes_keep_the_integrated_intensity():
    """Pseudo-Voigt peaks: the profile's area is the sum of the peak intensities (to the Lorentzian tails cut by
    the range), with a constant FWHM or Scherrer widths, which broaden with 2θ and narrow with size."""
    p = sc.powder_pattern(silicon(), two_theta=(10, 90), fwhm=0.1, step=0.005)
    assert np.trapezoid(p.profile, p.grid) == pytest.approx(p.intensity.sum(), rel=5e-3)
    w = sc.peak_widths([20, 60], 1.54056, size_nm=20)
    assert w[1] > w[0]
    assert sc.peak_widths([30], 1.54056, size_nm=40)[0] == pytest.approx(sc.peak_widths([30], 1.54056, size_nm=20)[0]
                                                                         / 2)
    with pytest.raises(sc.ScatteringError):
        sc.powder_pattern(silicon(), two_theta=(60, 10))


def test_wavelengths_and_q():
    assert sc.wavelength_of("MoKa")[0] == pytest.approx(0.71073)
    assert sc.wavelength_of("1.2")[0] == 1.2
    with pytest.raises(sc.ScatteringError):
        sc.wavelength_of("XKa")
    tt = np.array([10.0, 45.0, 120.0])
    assert np.allclose(sc.two_theta_from_q(sc.q_from_two_theta(tt, 1.5406), 1.5406), tt)


# ------------------------------------------------------------------------------------------------ S(q)
def test_form_factors_and_lengths():
    """f(0) = Z for X-rays and falls with q; neutron lengths are Sears's, H negative, D positive."""
    assert sc.form_factor("C", np.array([0.0]))[0] == pytest.approx(6, abs=1e-6)
    f = sc.form_factor("O", np.array([0.0, 4.0, 10.0]))
    assert f[0] == pytest.approx(8, abs=1e-6) and f[0] > f[1] > f[2]
    w = sc.weights(["H", "C"], np.array([1.0]), "neutron")
    assert w["H"][0] == -3.7390 and w["C"][0] == 6.6460
    assert sc.weights(["H"], np.array([1.0]), "neutron", deuterate=True)["H"][0] == 6.671
    with pytest.raises(sc.ScatteringError):
        sc.weights(["Xe"], np.array([1.0]), "neutron")


def test_partials_add_up_to_the_total_on_the_same_k():
    """Every element pair uses one set of k-vectors, so Σ_ab S'_ab is the brute-force (1/N)|Σ_i exp(ik·r_i)|²."""
    fr = gas(600, 18.0)
    k, shell = sc.k_vectors(fr.cell.matrix, 6.0, 30, 40)
    q, P = sc.partials_direct(fr, 6.0, 30, kset=(k, shell))
    total = sum((1 if a == b else 2) * s for (a, b), s in P.items())
    rho = np.exp(1j * fr.positions @ k.T).sum(axis=0)
    brute = np.bincount(shell, weights=np.abs(rho) ** 2 / fr.n_atoms, minlength=30) / np.bincount(shell, minlength=30)
    ok = np.isfinite(brute)
    assert np.allclose(total[ok], brute[ok], rtol=1e-4, atol=1e-4)


def test_perfect_lattice_gives_bragg_peaks_of_height_n():
    """A simple cubic lattice: on its Bragg vectors S = N, elsewhere 0; a shell holds their powder average."""
    a, n = 3.0, 6
    g = np.stack(np.meshgrid(*[np.arange(n)] * 3, indexing="ij"), -1).reshape(-1, 3) * a + 0.01
    fr = Frame({"position": g, "element": np.array(["C"] * len(g))}, cell=Cell(np.eye(3) * a * n, np.zeros(3)))
    qmax, bins = 2 * np.pi / a * 1.05, 40
    k, shell = sc.k_vectors(fr.cell.matrix, qmax, bins, 10**6)
    q, P = sc.partials_direct(fr, qmax, bins, kset=(k, shell))
    s = P[("C", "C")]
    nvec = np.rint(k @ fr.cell.matrix.T / (2 * np.pi)).astype(int)
    bragg = (nvec % n == 0).all(axis=1) & np.isclose(np.linalg.norm(k, axis=1), 2 * np.pi / a)
    b = int(shell[bragg][0])                     # (6,0,0) and its kind; (4,4,2) shares the shell but is no Bragg peak
    assert s[b] == pytest.approx(len(g) * bragg.sum() / (shell == b).sum(), rel=1e-6)
    assert np.nanmax(np.delete(s, b)) < 1e-6


@pytest.mark.parametrize("radiation", ["xray", "neutron"])
def test_ideal_gas_has_s_of_one(radiation):
    """Uncorrelated atoms: S(q) = 1 by either route, with X-ray or neutron weights (Faber–Ziman)."""
    fr = gas(3000, 30.0)
    conc = {e: float((fr.particles["element"] == e).mean()) for e in ("C", "H", "O")}
    q, P = sc.partials_direct(fr, 12.0, 60, per_bin=300)
    s = sc.combine(q, P, conc, radiation, deuterate=True)["S"]
    m = q > 1.5
    assert np.nanmean(s[m]) == pytest.approx(1.0, abs=0.05)
    r, g, rho = sc.partial_rdfs(fr, 14.0, 140)
    s2 = sc.sq_from_rdf(r, g, rho, conc, q[m], radiation, deuterate=True)["S"]
    assert np.mean(s2) == pytest.approx(1.0, abs=0.03)


def test_shares_add_up_to_s_minus_one():
    fr = gas(900, 20.0)
    conc = {e: float((fr.particles["element"] == e).mean()) for e in ("C", "H", "O")}
    q, P = sc.partials_direct(fr, 8.0, 40, per_bin=200)
    res = sc.combine(q, P, conc, "xray")
    ok = np.isfinite(res["S"])
    assert np.allclose(sum(res["shares"].values())[ok], res["S"][ok] - 1, atol=1e-9)


def test_pdf_of_a_single_peak():
    """G(r) of S(q) − 1 = A sin(q d)/(q d) (one pair distance d) peaks at d."""
    q = np.linspace(0.05, 30, 3000)
    d = 1.5
    r = np.linspace(0.5, 4, 351)
    G = sc.pdf_from_sq(q, 1 + 0.5 * np.sinc(q * d / np.pi), r)
    assert r[int(np.argmax(G))] == pytest.approx(d, abs=0.02)


# ------------------------------------------------------------------------------------------------ measured
def test_compare_recovers_the_scale_and_r_wp(tmp_path):
    x = np.linspace(10, 50, 400)
    y = 1 + np.exp(-((x - 23) / 0.3) ** 2) * 50
    f = tmp_path / "meas.xy"
    f.write_text("# 2theta intensity\n" + "\n".join(f"{float(a)!r}, {float(3 * b)!r}" for a, b in zip(x, y, strict=True)))
    xo, yo = sc.read_measured(f)
    c = sc.compare(xo, yo, x, y)
    assert c["scale"] == pytest.approx(3, rel=1e-9) and c["R_wp"] == pytest.approx(0, abs=1e-9)
    assert "not a Rietveld fit" in c["note"]
    c2 = sc.compare(xo, yo * (1 + 0.1 * np.sin(xo)), x, y)
    assert 0.01 < c2["R_wp"] < 0.2


# ------------------------------------------------------------------------------------------------ modifier
def test_the_modifier_reports_s_q_from_its_box_q_min_up(tmp_path):
    from molforge.core.analysis.pipeline.modifiers.scattering import Scattering
    frames = [gas(800, 20.0, seed=s) for s in range(8)]
    pl = Pipeline(Frames(frames), [Scattering(q_max=8.0, bins=40, k_per_shell=100)])
    t = pl.results(0)
    sq = t["sq"]
    assert sq.columns["q"].min() >= 2 * np.pi / 20.0 * 0.999
    assert np.isfinite(sq.columns["S_se"]).all()
    assert any(c.startswith("share_") for c in sq.columns)
    assert "G" in t["gr"].columns
    assert "Faber–Ziman" in sq.meta["definition"]


def test_the_modifier_draws_a_powder_pattern_of_a_crystal_frame():
    from molforge.core.analysis.pipeline.modifiers.scattering import Scattering
    st = silicon()
    fr = Frame({"position": st.cart_coords, "element": np.array([s.specie.symbol for s in st])},
               cell=Cell(st.lattice.matrix, np.zeros(3)))
    t = Pipeline(Frames([fr]), [Scattering(mode="powder", two_theta_from=20, two_theta_to=60)]).results(0)
    assert t["peaks"].columns["two_theta"][0] == pytest.approx(28.44, abs=0.01)
    assert t["pattern"].columns["relative"].max() == pytest.approx(100)


def test_commands(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    cif = tmp_path / "si.cif"
    silicon().to(filename=str(cif))
    out = CliRunner().invoke(app, ["xrd", str(cif), "--two-theta", "20,60", "--out", str(tmp_path / "o")])
    assert out.exit_code == 0, out.output
    assert "(1 1 1)" in out.output and (tmp_path / "o" / "si_xrd_peaks.csv").exists()
    bad = CliRunner().invoke(app, ["xrd", str(cif), "--wavelength", "XKa"])
    assert bad.exit_code == 2 and "wavelength" in bad.output


def test_pattern_marks_skip_crowded_reflections():
    """Peak labels go on the strongest reflections and skip one that sits too close to a stronger one."""
    grid = np.linspace(10, 40, 3001)
    two_theta = np.array([15.0, 15.3, 23.0, 34.0])
    intensity = np.array([30.0, 20.0, 100.0, 10.0])
    profile = sum(i * np.exp(-((grid - t) / 0.3) ** 2) for t, i in zip(two_theta, intensity))
    marks = sc.pattern_marks(two_theta, intensity, ["(1 -1 0)", "(1 1 0)", "(2 0 0)", "(0 0 4)"], grid, profile)
    assert [m[2] for m in marks] == ["(1 -1 0)", "(2 0 0)", "(0 0 4)"]  # (1 1 0) is 0.3° from a stronger one
    assert marks[1][1] == pytest.approx(profile.max(), rel=1e-3)
