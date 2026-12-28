"""Held minimisations and the bond rest-length fit (2026-12-05; ADR-0032: GAFF2's ring bonds in cellulose).

The two traps found in the cellulose investigation: this PC's LAMMPS holds ``fix restrain dihedral`` 180° from the
value given, and a minimisation's stopping criterion says little about whether it reached a minimum."""
from __future__ import annotations

import numpy as np
import pytest

from molforge.core.engine import held as H

LOG = """
Minimization stats:
  Stopping criterion = linesearch alpha is zero
  Energy initial, next-to-last, final =
  Iterations, force evaluations = 210 455
  Force two-norm initial, final = 351.2 4.8
  Force max component initial, final = 90.1 0.62
Loop time of 0.1
Minimization stats:
  Stopping criterion = force tolerance
  Iterations, force evaluations = 12 30
  Force two-norm initial, final = 4.8 2.0e-09
  Force max component initial, final = 0.62 7.0e-10
"""


def test_every_minimisation_is_read_and_judged_by_its_force():
    st = H.min_stats(LOG)
    assert [s.criterion for s in st] == ["linesearch alpha is zero", "force tolerance"]
    assert st[0].fmax == pytest.approx(0.62) and st[0].iterations == 210 and not st[0].converged
    assert H.require_minimum(LOG, 1e-3).fmax == pytest.approx(7e-10)
    with pytest.raises(H.HeldError, match="linesearch alpha is zero"):
        H.require_minimum(LOG.split("Loop time")[0], 1e-3)
    # "linesearch alpha is zero" at a tiny force is a minimum (the probe itself stops that way)
    tiny = LOG.split("Loop time")[0].replace("90.1 0.62", "90.1 2e-7")
    assert H.require_minimum(tiny, 1e-3).criterion == "linesearch alpha is zero"


def test_restrain_lines_turn_the_target_by_the_measured_offset():
    lines = H.restrain_lines([((0, 1, 2, 3), 50.0), ((4, 5, 6, 7), -170.0)], -180.0, k=500.0)
    assert lines[0].split()[4:] == ["dihedral", "1", "2", "3", "4", "500.0", "500.0", "-130.0000",
                                    "dihedral", "5", "6", "7", "8", "500.0", "500.0", "10.0000"]
    assert lines[1].split()[1:] == ["hold", "energy", "yes"]
    assert H.restrain_lines([], 0.0) == []
    x = H._probe_geometry(-60.0)
    assert H.dihedral(x, 0, 1, 2, 3) == pytest.approx(-60.0)


@pytest.mark.lammps
def test_the_local_lammps_holds_a_dihedral_at_the_value_asked_for(tmp_path):
    """The probe measures the local convention; four atoms held through restrain_lines then end at the target."""
    from molforge.core.engine import lammps as engine
    off = H.dihedral_offset(tmp_path / "probe")
    assert off in (0.0, -180.0)
    x = H._probe_geometry(100.0)
    (tmp_path / "data.four").write_text(
        "four\n\n4 atoms\n1 atom types\n\n0 40 xlo xhi\n0 40 ylo yhi\n0 40 zlo zhi\n\nMasses\n\n1 12.011\n\n"
        "Atoms # atomic\n\n" + "".join(f"{k + 1} 1 {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}\n" for k, p in enumerate(x)),
        encoding="ascii", newline="\n")
    (tmp_path / "in.four").write_text("\n".join([
        "units real", "atom_style atomic", "atom_modify map array", "boundary f f f", "read_data data.four",
        "pair_style zero 3.0", "pair_coeff * *", *H.restrain_lines([((0, 1, 2, 3), -35.0)], off, 500.0),
        "minimize 0.0 1.0e-10 10000 100000", "write_dump all custom four.dump id x y z modify sort id", ""]),
        encoding="ascii", newline="\n")
    r = engine.run(tmp_path, "in.four", accel="cpu", threads=1)
    assert r.returncode == 0 and not r.errors, r.errors[:2]
    got = H.dihedral(H.read_dump(tmp_path / "four.dump", 4), 0, 1, 2, 3)
    assert abs(H.wrap(got + 35.0)) < 0.5
    assert H.held_error(H.read_dump(tmp_path / "four.dump", 4), [((0, 1, 2, 3), -35.0)])[0] < 0.5


@pytest.mark.amber
def test_a_bond_fit_finds_the_rest_lengths_its_target_was_made_with(tmp_path):
    """The 'QM' geometry is GAFF2's own held minimum with c3-c3 shortened by 0.03 Å and c3-oh lengthened by 0.02 Å;
    fitting from GAFF2's values recovers them, and the bonds that were not fitted keep their rest lengths."""
    from molforge.core import workflow as wf
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff import bond_fit as bf
    s = from_smiles("CCO", "ethanol")
    assert wf.parametrize(s, "gasteiger", workdir=tmp_path / "types").ok
    r0 = {row.label: row.params[1] for row in s.types["bond"]}
    h = [i for i in range(s.n_atoms) if s.elements[i] == 1 and s.elements[s.neighbors()[i][0]] == 8][0]
    o = s.neighbors()[h][0]
    c1 = [j for j in s.neighbors()[o] if s.elements[j] == 6][0]
    c2 = [j for j in s.neighbors()[c1] if s.elements[j] == 6][0]
    holds = [((h, o, c1, c2), 65.0)]
    truth = {"c3-c3": r0["c3-c3"] - 0.03, "c3-oh": r0["c3-oh"] + 0.02}
    x_qm = bf.held_minimum(bf.with_r0(s, truth), s.positions, holds, tmp_path / "target")
    fit = bf.fit_r0(s, x_qm, holds, ["c3-c3", "oh-c3"], tmp_path / "fit", level="test", charges="Gasteiger")
    assert fit.converged and fit.labels == ["c3-c3", "c3-oh"]
    for lb, v in truth.items():
        assert fit.r0[lb] == pytest.approx(v, abs=1.5e-3)
    sm = fit.summary()
    assert sm["c3-c3"]["mean_before"] == pytest.approx(0.03, abs=0.01) and abs(sm["c3-c3"]["mean_after"]) < 5e-4
    m = s.copy()
    assert bf.apply(m, fit.to_dict()) == ["c3-c3", "c3-oh"]
    rows = {row.label: row for row in m.types["bond"]}
    assert rows["c3-c3"].params == (s.types["bond"][s.types["bond"].index("c3-c3")].params[0], fit.r0["c3-c3"])
    assert rows["c3-c3"].provenance.tier == "fitted" and "bond fit" in rows["c3-c3"].provenance.source
    assert rows["c3-h1"].params[1] == r0["c3-h1"]
    with pytest.raises(bf.BondFitError, match="no bond of type"):
        bf.fit_r0(s, x_qm, holds, ["c6-c6"], tmp_path / "none")


def test_the_ring_bond_bundle_holds_every_dihedral_and_projects_from_the_local_measurement():
    from molforge.core.build import cellulose_qm as cq
    holds = [((0, 1, 2, 3), -93.6, "phi 1-2"), ((4, 5, 6, 7), 60.0, "omega 1")]
    inp = cq._inputs("B3LYP D3BJ def2-TZVP", 16, holds)
    assert "{ D 0 1 2 3 -93.6000 C }" in inp["tetra_held.inp"] and "! B3LYP D3BJ def2-TZVP Opt" in inp["tetra_held.inp"]
    assert "TightOpt Freq" in inp["bio_freq.inp"] and "Constraints" not in inp["bio_freq.inp"]
    assert "%pal nprocs 16 end" in inp["bio_freq.inp"]
    nb = cq.n_tzvp([6] * 12 + [8] * 11 + [1] * 22)
    assert nb == 845 == cq.LOCAL_NBF                       # the measured cellobiose
    t, lo, hi = cq.estimate(nb, cq.n_tzvp([6] * 24 + [8] * 21 + [1] * 42))
    # the cellobiose steps alone: (40 + 30) cycles x 35.5 core-minutes
    assert cq.estimate(nb, 0)[0] == pytest.approx(70 * 26.6 * 12 / 9 / 60)
    assert lo == pytest.approx(0.6 * t) and hi == pytest.approx(2.0 * t) and 60 < t < 120


def test_held_minimum_refuses_a_dihedral_that_was_not_held(monkeypatch):
    """held_error is what held_minimum checks: a dihedral 180° off is reported, not passed."""
    x = H._probe_geometry(50.0)
    err, k = H.held_error(x, [((0, 1, 2, 3), -130.0)])
    assert err == pytest.approx(180.0) and k == 0
    assert np.isclose(H.held_error(x, [((0, 1, 2, 3), 50.0)])[0], 0.0, atol=1e-6)
