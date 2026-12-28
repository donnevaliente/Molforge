"""Step-strain stress relaxation above Tg (Phase 3b, plan B fallback; user rules of 2026-11-22 and 2026-11-23).

The stress is the deviatoric normal stress of a volume-conserving extension along x,
sigma = -(Pxx - (Pyy + Pzz)/2) (LAMMPS pressure is minus the stress), read from the 1 ps averages that
``fix ave/time`` writes (``stress_<stage>.dat``; continuation files ``stress_<stage>.c<step>.dat`` are merged by
timestep). It is the true (Cauchy) stress in the deformed box.

**Plateau:** the mean over the last ``window_ns`` (default 5 ns) of an exchange-off hold. Its standard error comes from
block averages (``block_ns``, default 0.5 ns: ten blocks in 5 ns, each longer than the stress correlation time).

**Paired zero-strain baseline (user decision, 2026-11-24; the protocol default).** A zero-strain hold from the same
starting state (the same data file, so the same velocities) over the same time window as each strained hold. The
stress reported for a hold is the strained minus the unstrained stress, timestep by timestep, averaged over the window:
the residual stress a 4,000-atom box carries at zero strain (+10 to -8 MPa in the 2026-11-23 runs, as large as the
signal) cancels. Jobs with a shorter baseline (the 200 ps reference hold before 2026-11-24) report the raw plateau.

**Two-strain check (user rule, 2026-11-24): pass, fail or inconclusive, decided before the exchange-on run is
interpreted.** Neo-Hookean (incompressible) uniaxial extension: nominal stress = G (lambda - 1/lambda^2); the true
stress is lambda times that, G (lambda^2 - 1/lambda). Per network, the stress difference D = sigma(high) - sigma(low)
and the modulus difference d = G(high) - G(low), with G(lambda) = (sigma_true / lambda) / (lambda - 1/lambda^2). Each
standard error is the larger of the block-error propagation and the spread over the networks (with three networks the
spread alone is a poor error estimate). The outcome:

* ``inconclusive`` if |mean D| <= 2 SE(D): the two strains are not told apart at this precision;
* ``pass`` if the difference is significant and the ratio matches neo-Hookean within error, |mean d| <= 2 SE(d)
  (d = 0 is sigma(high) / sigma(low) at the neo-Hookean ratio, tested network by network);
* ``fail`` if the difference is significant and the ratio does not match.

A pass means the two strains are consistent with neo-Hookean scaling at this precision, not that the network is
proven neo-Hookean. At 20 and 30 % it cannot tell neo-Hookean from linear elasticity (stress ratio 1.517 against
1.500). A stress that does not grow with strain (a yield-like or glassy residual stress, ratio near 1) is
inconclusive under this rule even when well resolved; ``rejects_neo_hookean`` flags that case (the neo-Hookean
difference lies more than 2 SE from the measured one).

**Exchange on against off (the same rule):** per network, the paired difference off - on at the same strain.
``relaxed`` if it is more than 2 SE above zero, ``inconclusive`` ("not distinguishable at this size") within 2 SE,
``fail`` if exchange raised the stress by more than 2 SE.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

ATM_TO_MPA = 0.101325


def read_stress(paths: list[str | Path]) -> tuple[np.ndarray, np.ndarray]:
    """(timestep, deviatoric stress in MPa) from one or more ``fix ave/time`` files of Pxx Pyy Pzz, merged by timestep
    (a later file replaces the rows of an earlier one from its first timestep on: a continuation)."""
    rows: dict[int, float] = {}
    for p in paths:
        d = np.loadtxt(p, comments="#", ndmin=2)
        if not len(d):
            continue
        first = int(d[0, 0])
        for k in [k for k in rows if k >= first]:
            del rows[k]
        for step, pxx, pyy, pzz in d[:, :4]:
            rows[int(step)] = -(pxx - 0.5 * (pyy + pzz)) * ATM_TO_MPA
    steps = np.array(sorted(rows))
    return steps, np.array([rows[s] for s in steps])


def plateau(t_ns: np.ndarray, sigma: np.ndarray, window_ns: float = 5.0, block_ns: float = 0.5) -> dict:
    """Mean of ``sigma`` over the last ``window_ns`` and its block-average standard error."""
    t, s = np.asarray(t_ns, float), np.asarray(sigma, float)
    m = t > t.max() - window_ns
    tw, sw = t[m], s[m]
    edges = np.arange(tw.min(), tw.max() + 1e-12, block_ns)
    blocks = [sw[(tw >= a) & (tw < a + block_ns)] for a in edges]
    means = np.array([b.mean() for b in blocks if len(b) >= 2])
    se = float(means.std(ddof=1) / np.sqrt(len(means))) if len(means) > 1 else float("nan")
    return {"mean": float(sw.mean()), "se": se, "n_blocks": int(len(means)), "window_ns": window_ns,
            "from_ns": float(tw.min()), "to_ns": float(tw.max())}


def neo_hookean_factor(lam: float) -> float:
    """lambda - 1/lambda^2: nominal stress / G in incompressible uniaxial extension."""
    return lam - lam ** -2


def modulus(sigma_true: float, lam: float) -> float:
    return sigma_true / lam / neo_hookean_factor(lam)


def _paired_se(per_network_se, values) -> tuple[float, float, float]:
    """(SE used, SE propagated from the blocks, SE from the spread over networks) of the mean of ``values``."""
    values = np.asarray(values, float)
    n = len(values)
    prop = float(np.sqrt(np.sum(np.asarray(per_network_se, float) ** 2)) / n)
    spread = float(np.std(values, ddof=1) / np.sqrt(n)) if n > 1 else float("nan")
    return float(np.nanmax([prop, spread])), prop, spread


def paired_plateau(steps_a: np.ndarray, sig_a: np.ndarray, steps_b: np.ndarray, sig_b: np.ndarray, t_ns: np.ndarray,
                   window_ns: float, block_ns: float) -> dict | None:
    """Plateau of sigma_a - sigma_b at the timesteps both runs wrote (``t_ns`` the time of each of ``steps_a``), over
    the last ``window_ns`` of run a. None if b does not cover that window."""
    rows_b = dict(zip(np.asarray(steps_b).tolist(), np.asarray(sig_b).tolist()))
    sa = np.asarray(steps_a).tolist()
    keep = np.array([s in rows_b for s in sa])
    if not len(keep) or not keep.any():
        return None
    t = np.asarray(t_ns)[keep]
    d = np.asarray(sig_a)[keep] - np.array([rows_b[s] for s, k in zip(sa, keep) if k])
    tmax = float(np.max(t_ns))
    if t.max() < tmax - 1e-6 or t.min() > tmax - window_ns + block_ns:
        return None
    return plateau(t, d, window_ns, block_ns)


def two_strain_check(strains: tuple[float, float], plateaus: list[tuple[dict, dict]]) -> dict:
    """Pass / fail / inconclusive of neo-Hookean scaling between two strains. ``plateaus``: per network, (plateau at
    strains[0], plateau at strains[1]), each a ``plateau`` dict (mean, se) of the true stress in MPa (paired with the
    zero-strain baseline where the job has one)."""
    l1, l2 = 1.0 + strains[0], 1.0 + strains[1]
    f1, f2 = l1 * neo_hookean_factor(l1), l2 * neo_hookean_factor(l2)
    expected_ratio = f2 / f1
    sig1 = np.array([a["mean"] for a, _ in plateaus], float)
    sig2 = np.array([b["mean"] for _, b in plateaus], float)
    e1 = np.array([a["se"] for a, _ in plateaus], float)
    e2 = np.array([b["se"] for _, b in plateaus], float)
    n = len(plateaus)
    D = sig2 - sig1
    se_D, se_D_prop, se_D_spread = _paired_se(np.hypot(e1, e2), D)
    g1, g2 = sig1 / f1, sig2 / f2
    d = g2 - g1
    se_d, se_prop, se_spread = _paired_se(np.hypot(e1 / f1, e2 / f2), d)
    significant = bool(abs(D.mean()) > 2 * se_D)
    matches = bool(abs(d.mean()) <= 2 * se_d)
    outcome = "inconclusive" if not significant else "pass" if matches else "fail"
    m1, m2 = float(sig1.mean()), float(sig2.mean())
    se1 = _paired_se(e1, sig1)[0]
    se2 = _paired_se(e2, sig2)[0]
    if m1 and m2:
        cov = float(np.cov(sig1, sig2, ddof=1)[0, 1] / n) if n > 1 else 0.0
        ratio = m2 / m1
        var = ratio ** 2 * (se1 ** 2 / m1 ** 2 + se2 ** 2 / m2 ** 2 - 2 * cov / (m1 * m2))
        ratio_se = float(np.sqrt(max(var, 0.0)))
    else:
        ratio, ratio_se = float("nan"), float("nan")
    expected_D = (expected_ratio - 1.0) * m1                  # the neo-Hookean difference at the measured sigma(low)
    rejects = bool(not significant and abs(D.mean() - expected_D) > 2 * se_D)
    text = {"inconclusive": "inconclusive: the stresses at the two strains are not told apart at this size "
                            f"(difference {D.mean():+.2f} ± {se_D:.2f} MPa, within 2 SE)",
            "pass": f"pass: the stress grows with strain ({D.mean():+.2f} ± {se_D:.2f} MPa) at the neo-Hookean ratio "
                    f"within error ({ratio:.2f} ± {ratio_se:.2f} against {expected_ratio:.3f})",
            "fail": f"fail: the stress changes with strain ({D.mean():+.2f} ± {se_D:.2f} MPa) but not at the "
                    f"neo-Hookean ratio ({ratio:.2f} ± {ratio_se:.2f} against {expected_ratio:.3f})"}[outcome]
    if rejects:
        text += (f"; the neo-Hookean difference ({expected_D:+.2f} MPa) is more than 2 SE from the measured one: the "
                 "stress does not scale with strain as a rubber's would")
    return {"outcome": outcome, "text": text, "strains": list(strains), "n_networks": n,
            "sigma_MPa": {"low": [m1, se1], "high": [m2, se2], "per_network_low": sig1.tolist(),
                          "per_network_high": sig2.tolist()},
            "stress_difference_MPa": float(D.mean()), "stress_difference_se": se_D,
            "stress_difference_se_propagated": se_D_prop, "stress_difference_se_spread": se_D_spread,
            "significant": significant, "ratio_matches": matches,
            "rejects_neo_hookean": rejects, "expected_difference_MPa": float(expected_D),
            "G_MPa": {"low": [float(g1.mean()), float(np.sqrt(np.sum((e1 / f1) ** 2)) / n)],
                      "high": [float(g2.mean()), float(np.sqrt(np.sum((e2 / f2) ** 2)) / n)],
                      "per_network_low": g1.tolist(), "per_network_high": g2.tolist()},
            "difference_MPa": float(d.mean()), "difference_se": se_d, "se_propagated": se_prop,
            "se_spread": se_spread, "ratio": float(ratio), "ratio_se": float(ratio_se),
            "expected_ratio": float(expected_ratio),
            "rule": "inconclusive if |sigma(high) - sigma(low)| <= 2 SE; else pass if |G(high) - G(low)| <= 2 SE "
                    "(the neo-Hookean ratio within error), fail otherwise; each SE the larger of block propagation "
                    "and network spread (user rule, 2026-11-24)"}


def exchange_contrast(off: list[dict], on: list[dict], strain: float) -> dict:
    """Exchange on against off at the same strain, paired by network (``off[k]`` and ``on[k]`` the same network):
    relaxed / inconclusive ("not distinguishable at this size") / fail, by the two-strain check's 2 SE rule."""
    a = np.array([x["mean"] for x in off], float)
    b = np.array([x["mean"] for x in on], float)
    ea = np.array([x["se"] for x in off], float)
    eb = np.array([x["se"] for x in on], float)
    D = a - b
    se, prop, spread = _paired_se(np.hypot(ea, eb), D)
    m = float(D.mean())
    outcome = "relaxed" if m > 2 * se else "fail" if m < -2 * se else "inconclusive"
    text = {"relaxed": f"relaxed: exchange lowered the stress by {m:.2f} ± {se:.2f} MPa at {strain:.0%}",
            "inconclusive": f"inconclusive: exchange on and off are not distinguishable at this size "
                            f"(off - on = {m:+.2f} ± {se:.2f} MPa at {strain:.0%}, within 2 SE)",
            "fail": f"fail: exchange raised the stress by {-m:.2f} ± {se:.2f} MPa at {strain:.0%}"}[outcome]
    return {"outcome": outcome, "text": text, "strain": strain, "n_networks": int(len(D)),
            "off_minus_on_MPa": m, "se": se, "se_propagated": prop, "se_spread": spread,
            "per_network_off_minus_on": D.tolist(),
            "sigma_off_MPa": [float(a.mean()), _paired_se(ea, a)[0]],
            "sigma_on_MPa": [float(b.mean()), _paired_se(eb, b)[0]],
            "rule": "relaxed if off - on > 2 SE, fail if < -2 SE, else inconclusive (paired by network; SE the larger "
                    "of block propagation and network spread; user rule, 2026-11-24)"}
