"""Big CG melts (ADR-0054 §4): chain pattern, walk statistics, PPA estimators."""
from __future__ import annotations

import json

import numpy as np
import pytest

from molforge.core.cg import distributions as D
from molforge.core.cg import melt
from molforge.core.cg.mapping import Beads, Mapping, Rule


def _beads(units_per_chain=6, chains=2, per=2):
    """Chains of units (A backbone, B side bead): A_k–B_k inside a unit, A_k–A_k+1 between units."""
    types, bonds, mol = [], [], []
    for c in range(chains):
        base = len(types)
        for u in range(units_per_chain):
            types += ["A", "B"][:per]
            mol += [c + 1] * per
            a = base + u * per
            if per == 2:
                bonds.append((a, a + 1))
            if u:
                bonds.append((a - per, a))
    n = len(types)
    return Beads(np.arange(n), types, [np.array([i]) for i in range(n)], np.array(sorted(bonds)), np.array(mol))


def _mapping(per=2):
    return Mapping("t", [Rule("[#6]", {"A": [0], "B": [1]} if per == 2 else {"A": [0]})])


def test_pattern_reads_the_repeat_and_builds_longer_chains():
    b = _beads()
    pat = melt.pattern(b, np.where(np.array(b.types) == "A", 27.0, 77.0), _mapping())
    assert pat.types == ["A", "B"] and pat.intra == [(0, 1)] and pat.inter == [(0, 0)]
    assert pat.unit_mass == pytest.approx(104.0)
    types, masses, bonds = melt.chain(pat, 50)
    assert len(types) == 100 and len(bonds) == 50 + 49
    assert masses.sum() == pytest.approx(50 * 104.0)


def test_pattern_refuses_branched_and_multi_rule_systems():
    b = _beads()
    m2 = Mapping("t", [Rule("[#6]", {"A": [0]}), Rule("[#7]", {"B": [0]})])
    with pytest.raises(melt.MeltError, match="rules"):
        melt.pattern(b, np.ones(b.n), m2)
    star = Beads(np.arange(4), ["A"] * 4, [np.array([i]) for i in range(4)], np.array([[0, 1], [0, 2], [0, 3]]),
                 np.ones(4, int))
    with pytest.raises(melt.MeltError):
        melt.pattern(star, np.ones(4), _mapping(1))


def _gauss(x, m, s):
    p = np.exp(-0.5 * ((x - m) / s) ** 2)
    return x, p / p.sum()


def test_walk_follows_the_target_bond_and_angle_distributions():
    rng = np.random.default_rng(1)
    rb = np.arange(3.0, 6.0, 0.02)
    ra = np.arange(0.5, 180.0, 1.0)
    rd = np.arange(-179.0, 180.0, 2.0)
    tgt = D.Dist(bonds={"A-A": _gauss(rb, 4.5, 0.2)}, angles={"A-A-A": _gauss(ra, 120.0, 8.0)},
                 dihedrals={"A-A-A-A": (rd, np.ones_like(rd))}, rdf={"A-A": (np.arange(0, 15, 0.05),
                                                                             np.ones(300))})
    n = 400
    types = ["A"] * n
    bonds = np.array([(i, i + 1) for i in range(n - 1)])
    x, _miss = melt.walk(types, bonds, tgt, rng, {"A-A": 0.0})
    d = np.linalg.norm(np.diff(x, axis=0), axis=1)
    assert d.mean() == pytest.approx(4.5, abs=0.05)
    u, v = x[:-2] - x[1:-1], x[2:] - x[1:-1]
    th = np.degrees(np.arccos((u * v).sum(1) / np.linalg.norm(u, axis=1) / np.linalg.norm(v, axis=1)))
    assert th.mean() == pytest.approx(120.0, abs=1.5)
    # freely rotating chain: <R²>/(n b²) → (1 + cos(180−θ)) / (1 − cos(180−θ)) = 3 for θ = 120°
    r2 = []
    for s in range(20):
        xs, _ = melt.walk(types, bonds, tgt, np.random.default_rng(s), {"A-A": 0.0})
        r2.append(((xs[-1] - xs[0]) ** 2).sum())
    c = np.mean(r2) / ((n - 1) * 4.5 ** 2)
    assert 2.2 < c < 3.6


def test_walk_hard_core_keeps_the_chain_off_itself():
    rb = np.arange(3.0, 6.0, 0.02)
    ra = np.arange(0.5, 180.0, 1.0)
    rd = np.arange(-179.0, 180.0, 2.0)
    tgt = D.Dist(bonds={"A-A": _gauss(rb, 4.5, 0.2)}, angles={"A-A-A": _gauss(ra, 100.0, 10.0)},
                 dihedrals={"A-A-A-A": (rd, np.ones_like(rd))}, rdf={})
    n = 300
    x, miss = melt.walk(["A"] * n, np.array([(i, i + 1) for i in range(n - 1)]), tgt, np.random.default_rng(3),
                        {"A-A": 4.0})
    dd = np.linalg.norm(x[:, None] - x[None], axis=-1)
    far = np.abs(np.arange(n)[:, None] - np.arange(n)[None]) > 2
    assert (dd[far] < 4.0).sum() // 2 <= miss


def test_ppa_estimators(tmp_path):
    """Straight primitive paths of length L between ends R apart: L_pp = R gives the coil limit."""
    out = tmp_path / "m"
    (out / "ppa").mkdir(parents=True)
    (out / "melt.json").write_text(json.dumps({"chains": 2, "units": 11, "unit_mass": 68.0}))
    # two chains, each 3 beads in a bent line: ends (types 2) and a middle bead
    pts = [(0, 0, 0), (3, 4, 0), (6, 0, 0), (0, 0, 10), (3, 4, 10), (6, 0, 10)]
    rows = [f"{i + 1} {1 if i < 3 else 2} {2 if i % 3 != 1 else 1} {x} {y} {z}" for i, (x, y, z) in enumerate(pts)]
    (out / "ppa" / "ppa.dump").write_text("\n" * 9 + "\n".join(rows) + "\n")
    (out / "ppa" / "ppa.data").write_text("x\nBonds\n\n1 1 1 2\n2 1 2 3\n3 1 4 5\n4 1 5 6\n")
    r = melt.ppa_analyse(out)
    assert r["lpp_A"] == pytest.approx(10.0) and r["ree2_A2"] == pytest.approx(36.0)
    assert r["Ne_classical"] == pytest.approx(10 * 36 / 100)
    assert r["Ne_mcoil"] == pytest.approx(10 / (100 / 36 - 1))


def test_backbone_leaves_side_beads_out():
    b = _beads()
    pat = melt.pattern(b, np.ones(b.n), _mapping())
    assert melt.backbone(pat) == [0]
    # a unit A–C–B with A entering and B leaving: the backbone is A, C, B
    pat2 = melt.Pattern(["A", "C", "B", "S"], [1.0] * 4, [(0, 1), (1, 2), (1, 3)], [(2, 0)])
    assert melt.backbone(pat2) == [0, 1, 2]
