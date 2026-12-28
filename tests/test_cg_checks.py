"""CG time scaling (ADR-0054): the factor from shared MSD levels, and what is reported when there is none."""
import numpy as np

from molforge.core.cg import checks


def test_time_scaling_factor_from_shared_levels():
    t = np.linspace(0, 1000, 201)
    aa = (t, 0.02 * t)        # 5 Å² at 250 ps
    cg = (t / 100, 0.02 * t)  # the same curve 100 times faster
    ts = checks.time_scaling(aa, cg)
    assert abs(ts["factor"] - 100) < 1e-6
    assert [lv["msd_A2"] for lv in ts["levels"]] == [5.0, 10.0, 15.0]


def test_time_scaling_reports_how_far_each_run_got():
    t = np.linspace(0, 2000, 101)
    aa = (t, 0.6 + 0.001 * t)  # reaches 2.6 Å², short of 5
    cg = (t, 0.5 + 0.05 * t)
    ts = checks.time_scaling(aa, cg)
    assert ts["factor"] is None and ts["levels"] == []
    assert abs(ts["aa_max_A2"] - 2.6) < 1e-9 and ts["cg_max_A2"] > 5
    assert "run longer" in ts["note"]
