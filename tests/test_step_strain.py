"""Step-strain analysis (core/analysis/step_strain.py): the two-strain check (pass / fail / inconclusive, user rule
2026-11-24), exchange on against off by the same rule, and the paired zero-strain baseline."""
import numpy as np
import pytest

from molforge.core.analysis import step_strain as ss


def _pl(mean, se):
    return {"mean": mean, "se": se}


def _true(G, strain):
    lam = 1 + strain
    return G * lam * ss.neo_hookean_factor(lam)          # = G (lambda^2 - 1/lambda)


def test_factors_match_the_true_and_nominal_forms():
    assert ss.neo_hookean_factor(1.3) == pytest.approx(1.3 - 1 / 1.69)
    assert _true(1.0, 0.3) == pytest.approx(1.69 - 1 / 1.3)
    assert ss.modulus(_true(10.0, 0.2), 1.2) == pytest.approx(10.0)


def test_neo_hookean_networks_pass():
    G = [10.0, 12.0, 9.0]
    r = ss.two_strain_check((0.2, 0.3), [(_pl(_true(g, 0.2), 1.0), _pl(_true(g, 0.3), 1.0)) for g in G])
    assert r["outcome"] == "pass" and abs(r["difference_MPa"]) < 1e-9 and r["significant"] and r["ratio_matches"]
    assert r["stress_difference_MPa"] > 2 * r["stress_difference_se"] and r["text"].startswith("pass")
    assert r["ratio"] == pytest.approx(r["expected_ratio"]) and r["expected_ratio"] == pytest.approx(1.517, abs=1e-3)


def test_stress_that_does_not_scale_with_strain_is_inconclusive_and_flagged():
    # a yield-like plateau (the same stress at both strains): no significant difference, so inconclusive under the
    # 2026-11-24 rule; the neo-Hookean difference (+5 MPa) is far outside the error, which the result flags
    r = ss.two_strain_check((0.2, 0.3), [(_pl(s, 0.5), _pl(s, 0.5)) for s in (10.0, 11.0, 9.5)])
    assert r["outcome"] == "inconclusive" and not r["significant"] and r["rejects_neo_hookean"]
    assert r["expected_difference_MPa"] == pytest.approx(0.517 * 10.1667, abs=0.01) and "does not scale" in r["text"]


def test_a_significant_difference_at_the_wrong_ratio_fails():
    r = ss.two_strain_check((0.2, 0.3), [(_pl(s, 0.5), _pl(3 * s, 0.5)) for s in (10.0, 11.0, 9.5)])
    assert r["outcome"] == "fail" and r["significant"] and not r["ratio_matches"] and r["ratio"] == pytest.approx(3.0)


def test_linear_and_neo_hookean_are_indistinguishable_at_these_strains():
    # sigma = 3 G e (linear) against neo-Hookean: ratio 1.500 against 1.517, so the check passes both
    G = [50.0, 52.0, 48.0]
    r = ss.two_strain_check((0.2, 0.3), [(_pl(3 * g * 0.2, 0.3), _pl(3 * g * 0.3, 0.3)) for g in G])
    assert r["outcome"] == "pass" and r["ratio"] == pytest.approx(1.5)


def test_unresolved_plateau_is_inconclusive():
    r = ss.two_strain_check((0.2, 0.3), [(_pl(1.0, 2.0), _pl(1.5, 2.0))] * 3)
    assert r["outcome"] == "inconclusive" and not r["rejects_neo_hookean"]


def test_the_2026_11_23_plateaus_are_inconclusive():
    """The three exchange-off networks at 600 K (docs/phase3b.md §19): G(20 %) 11.9 and G(30 %) 8.6 MPa passed the
    old rule; the stress difference (+0.7 MPa) is within 2 SE (4.4 MPa, the spread over networks)."""
    low = [(6.746, 1.86), (3.177, 2.02), (11.820, 2.55)]
    high = [(15.375, 2.01), (-3.217, 2.42), (11.662, 2.48)]
    r = ss.two_strain_check((0.2, 0.3), [(_pl(*a), _pl(*b)) for a, b in zip(low, high)])
    assert r["outcome"] == "inconclusive"
    assert r["stress_difference_MPa"] == pytest.approx(0.69, abs=0.01)
    assert r["stress_difference_se"] == pytest.approx(4.36, abs=0.01) == r["stress_difference_se_spread"]


def test_exchange_on_against_off_by_the_same_rule():
    off = [_pl(10.0, 0.5), _pl(12.0, 0.5), _pl(9.0, 0.5)]
    relaxed = ss.exchange_contrast(off, [_pl(2.0, 0.5), _pl(3.0, 0.5), _pl(1.5, 0.5)], 0.3)
    assert relaxed["outcome"] == "relaxed" and relaxed["off_minus_on_MPa"] == pytest.approx(24.5 / 3)
    same = ss.exchange_contrast(off, [_pl(9.0, 3.0), _pl(13.0, 3.0), _pl(8.0, 3.0)], 0.3)
    assert same["outcome"] == "inconclusive" and "not distinguishable at this size" in same["text"]
    up = ss.exchange_contrast(off, [_pl(20.0, 0.5), _pl(22.0, 0.5), _pl(19.0, 0.5)], 0.3)
    assert up["outcome"] == "fail"


def test_paired_plateau_cancels_the_residual_stress_of_the_starting_state():
    rng = np.random.default_rng(5)
    steps = np.arange(1000, 10_011_000, 1000)
    t = steps / 1e6 - 0.01                                        # ns after a 10 ps ramp
    shared = np.full(len(steps), 9.0)                             # a residual stress both runs carry
    strained = shared + 4.0 + rng.normal(0, 20.0, len(steps))
    base = shared + rng.normal(0, 20.0, len(steps))
    hold = t >= 0
    p = ss.paired_plateau(steps[hold], strained[hold], steps, base, t[hold], 5.0, 0.5)
    assert abs(p["mean"] - 4.0) < 3 * p["se"] and p["n_blocks"] == 10
    short = steps[:200]                                           # a 200 ps reference hold does not cover the window
    assert ss.paired_plateau(steps[hold], strained[hold], short, base[:200], t[hold], 5.0, 0.5) is None


def test_plateau_block_error_and_merged_continuation(tmp_path):
    rng = np.random.default_rng(3)
    t = np.arange(1, 10001) / 1000.0                       # ns, 1 ps samples
    s = 8.0 + rng.normal(0, 30.0, len(t))
    p = ss.plateau(t, s)
    assert p["n_blocks"] == 10 and abs(p["mean"] - 8.0) < 3 * p["se"] and 0.2 < p["se"] < 0.8
    a, b = tmp_path / "stress_off30.dat", tmp_path / "stress_off30.c3000.dat"
    a.write_text("# x\n# TimeStep a b c\n1000 -10 0 0\n2000 -10 0 0\n3000 -10 0 0\n4000 -10 0 0\n")
    b.write_text("# x\n# TimeStep a b c\n4000 -20 0 0\n5000 -20 0 0\n")
    steps, sig = ss.read_stress([a, b])
    assert steps.tolist() == [1000, 2000, 3000, 4000, 5000]
    assert sig.tolist() == pytest.approx([1.01325, 1.01325, 1.01325, 2.0265, 2.0265])


def test_false_fail_rate_on_neo_hookean_networks_is_about_one_in_twenty():
    # pass if |d| <= 2 SE: a network that IS neo-Hookean fails about 5 % of the time (one in twenty exports)
    rng = np.random.default_rng(11)
    outcomes = []
    for _ in range(400):
        pl = [(_pl(_true(g, 0.2) + rng.normal(0, 0.3), 0.3), _pl(_true(g, 0.3) + rng.normal(0, 0.3), 0.3))
              for g in (10.0, 11.0, 9.5)]
        outcomes.append(ss.two_strain_check((0.2, 0.3), pl)["outcome"])
    fails = outcomes.count("fail") / len(outcomes)
    assert 0.0 < fails < 0.10 and "inconclusive" not in outcomes
