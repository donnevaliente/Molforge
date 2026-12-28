"""Phase 3b.2: the rate model (probability, Arrhenius, time-scale labels, temperature limits), the step strain and
the stress summary of a stress-relaxation hold."""
import numpy as np
import pytest

from molforge.core.model.system import Cell, System
from molforge.core.react import exchange as xc


def test_production_temperatures_and_the_accelerated_test_flag():
    assert xc.ExchangeSettings().T == 450.0                                   # inside 400-480 K
    xc.ExchangeSettings(T=480.0).check()
    with pytest.raises(xc.ExchangeError, match="accelerated_test"):
        xc.ExchangeSettings(T=600.0).check()
    xc.ExchangeSettings(T=600.0, accelerated_test=True).check()
    with pytest.raises(xc.ExchangeError):
        xc.ExchangeSettings(prob=1.5).check()


def test_arrhenius_probability_and_the_timescale_label():
    x = xc.ExchangeSettings(T=470.0, prob=0.1, T_ref=450.0, Ea_kJ_mol=126.0, Ea_source="user's rheology")
    f = np.exp(-126.0 / 8.314462618e-3 * (1 / 470.0 - 1 / 450.0))
    assert x.arrhenius_factor() == pytest.approx(f, rel=1e-4) and x.probability() == pytest.approx(0.1 * f, rel=1e-4)
    assert xc.ExchangeSettings(T=470.0, prob=0.9, T_ref=450.0, Ea_kJ_mol=126.0).probability() == 1.0   # capped
    ts = xc.timescale(x, 12.0)
    assert ts["label"].startswith("accelerated simulation rate") and "unknown" in ts["mapping"]
    ts = xc.timescale(xc.ExchangeSettings(T=470.0, prob=0.1, Ea_kJ_mol=126.0, tau_ref_s=100.0, tau_T=470.0), 10.0)
    assert ts["acceleration_factor"] == pytest.approx(100.0 / 1e-10) and ts["mapping_assumption"]
    with pytest.raises(xc.ExchangeError):
        xc.ExchangeSettings(tau_ref_s=10.0).check()                          # a relaxation time needs its T


def test_step_strain_conserves_volume_and_scales_affinely():
    s = System("box")
    s.add_atoms([6, 6], np.array([[1.0, 2.0, 3.0], [9.0, 8.0, 7.0]]))
    s.cell = Cell.orthorhombic(10.0, 10.0, 10.0)
    t = xc.step_strain(s, 0.10, axis=0)
    assert t.cell.volume == pytest.approx(1000.0)
    assert np.diag(t.cell.matrix) == pytest.approx([11.0, 10.0 / np.sqrt(1.1), 10.0 / np.sqrt(1.1)])
    frac0, frac1 = s.cell.to_fractional(s.positions), t.cell.to_fractional(t.positions)
    assert np.allclose(frac0, frac1)                                          # affine: fractional coordinates kept
    assert t.meta["step_strain"]["axis"] == "x"


def test_deviatoric_stress_and_relaxation_summary():
    rows = [{"pxx": -100.0, "pyy": 20.0, "pzz": 0.0}] * 3
    assert xc.deviatoric_stress_mpa(rows)[0] == pytest.approx(110.0 * 0.101325)
    t = np.linspace(0, 100, 401)
    y = 50.0 * np.exp(-t / 30.0) + np.random.default_rng(1).normal(0, 0.5, t.size)
    r = xc.relaxation_summary(t, y, windows=5)
    assert r["first_mpa"] > r["last_mpa"] > 0 and 0.8 < r["relaxed_fraction"] < 1.0


def test_fitted_terms_reach_the_network_type_set():
    """A dihedral GAFF2 leaves out (generic zero barrier) and an improper, both fitted: the network's type set holds
    the fitted rows and retyping keeps the dihedral with the fitted terms (ff/torsion_fit.py, network.build_ff)."""
    import importlib.util
    if importlib.util.find_spec("rdkit") is None:
        pytest.skip("rdkit")
    from molforge.core import tools
    if not tools.amberhome().ok:
        pytest.skip("AmberTools")
    from molforge.core import workflow as wf
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff import torsion_fit as tf
    from molforge.core.react import network as nw
    m = from_smiles("Nc1ccc(SSc2ccc(N)cc2)cc1", "afd")
    wf.parametrize(m, "gasteiger", allow_analogs=True)
    assert not tf.instances(m, "ca-ss-ss-ca")                                # GAFF2: X -ss-ss-X, zero barrier, omitted
    d = tf.FitResult("ca-ss-ss-ca", "test", [0.0, 90.0], [0, 1], [0, 0], [0, 1], [(4.0, 2, 0.0)], 0.1, 0.2)
    i = tf.FitResult("ca-ca-ca-nv", "test", [170.0, 190.0], [0, 0], [0, 0], [0, 0], [(2.5, 2, 180.0)], 0.1, 0.2,
                     kind="improper")
    ff = nw.build_ff([m], None, [d, i])
    assert ff.fitted_terms == ["dihedral ca-ss-ss-ca", "improper ca-ca-ca-nv"]
    b = m.copy()
    ff.retype(b)
    assert len(tf.instances(b, "ca-ss-ss-ca")) == 1
    assert [r.params for r in b.types["dihedral"] if r.label == "ca-ss-ss-ca"] == [(1, 4.0, 2, 0.0)]
    assert [r.params for r in b.types["improper"] if r.label == "ca-ca-ca-nv"] == [(2.5, -1, 2)]
    x = tf.set_improper(b, b.positions, tf.instances(b, "ca-ca-ca-nv", "improper")[0], 165.0)
    assert tf.dihedral(x, *tf.instances(b, "ca-ca-ca-nv", "improper")[0]) == pytest.approx(165.0, abs=0.05)
