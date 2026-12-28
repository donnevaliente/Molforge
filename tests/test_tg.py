"""Tg from a cooling scan (core/analysis/tg.py): both fits recover a known transition."""
import numpy as np
import pytest

from molforge.core.analysis import tg


def _scan(tg0=420.0, width=8.0, noise=0.0, seed=1):
    T = np.arange(300.0, 601.0, 10.0)
    a, b = 4.5e-4, 2.0e-4            # cm3/g/K: (melt + glass)/2 and (melt - glass)/2
    v = 0.90 + a * (T - tg0) + b * np.sqrt((T - tg0) ** 2 + width ** 2)
    return T, v + np.random.default_rng(seed).normal(0, noise, len(T))


def test_hyperbola_and_bilinear_recover_tg():
    T, v = _scan()
    hy = tg.hyperbola(T, v)
    assert hy["Tg"] == pytest.approx(420.0, abs=0.01) and hy["slope_glass"] == pytest.approx(2.5e-4, rel=1e-3)
    bl = tg.bilinear(T, v)
    assert bl["Tg"] == pytest.approx(420.0, abs=3.0) and bl["Tg_lo"] <= bl["Tg"] <= bl["Tg_hi"]


def test_noise_and_range_sensitivity_are_reported():
    T, v = _scan(noise=4e-4, seed=7)
    s = tg.sensitivity(T, v, [300, 320, 340], [560, 580, 600])
    assert len(s["ranges"]) == 9 and s["bilinear"]["min"] <= s["bilinear"]["max"]
    assert abs(np.mean([r["hyperbola"] for r in s["ranges"]]) - 420.0) < 15.0
    m, se = tg.replicas([418.0, 425.0, 421.0])
    assert m == pytest.approx(421.333, abs=1e-3) and se == pytest.approx(2.0276, abs=1e-3)


def test_hyperbola_on_the_range_edge_is_not_reported():
    T, v = _scan(tg0=640.0)                                  # the transition lies above the scanned range
    assert tg.hyperbola(T, v)["Tg_at_edge"]
    r = tg.sensitivity(T, v, [300], [600])["ranges"][0]
    assert r["hyperbola"] is None and "edge" in r["hyperbola_note"]
    assert r["bilinear"] is not None                         # the bilinear fit always finds a break: read it with care
