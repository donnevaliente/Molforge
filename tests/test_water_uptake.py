"""Water uptake of a flexible host by hybrid GCMC/MD (ADR-0039 §6, roadmap 7.4): inputs, analysis, humidity."""
from __future__ import annotations

import json
import math

import numpy as np
import pytest

from molforge.core.sorption import bundle as sb
from molforge.core.sorption import uptake as up

DATA = """LAMMPS data file for a test host

3 atoms
2 bonds
1 angles
2 atom types
1 bond types
1 angle types
0 dihedral types
0 improper types

0 20 xlo xhi
0 20 ylo yhi
0 20 zlo zhi

Masses

1 12.011 # c3
2 1.008 # hc

Atoms # full

1 1 1 -0.1 1 1 1
2 1 2 0.05 2 1 1
3 1 2 0.05 1 2 1

Bonds

1 1 1 2
2 1 1 3

Angles

1 1 2 1 3
"""
PARAMS = "pair_coeff 1 1 0.1 3.4\npair_coeff 2 2 0.02 2.6\nbond_coeff 1 330 1.09\nangle_coeff 1 35 109.5\n"


def _host(tmp_path):
    (tmp_path / "h.data").write_text(DATA)
    (tmp_path / "h.params").write_text(PARAMS)
    return tmp_path / "h.data", tmp_path / "h.params"


def test_the_input_adds_tip3p_after_the_host_types_and_orders_shake_before_the_barostat(tmp_path):
    data, params = _host(tmp_path)
    d = tmp_path / "run"
    meta = up.prepare(d, data, params, 0.035, 11, up.UptakeSettings(), host="net")
    text = (d / "in.gcmc").read_text()
    lines = text.splitlines()
    assert "extra/atom/types 2 extra/bond/types 1 extra/angle/types 1" in text
    assert "pair_coeff 3 3 0.1521 3.1507" in text and "pair_coeff 4 4 0.0 1.0" in text
    assert "bond_coeff 2 450.0 0.9572" in text and "angle_coeff 2 55.0 104.52" in text
    assert "dihedral_style" not in text and "improper_style" not in text       # the host has none
    shk = next(i for i, ln in enumerate(lines) if ln.startswith("fix shk"))
    npts = [i for i, ln in enumerate(lines) if ln.startswith("fix md all npt")]
    assert len(npts) == 1 and shk < npts[0]                                 # LAMMPS: shake before box-changing fixes
    # the anchor: one non-interacting, never-exchanged water keeps a SHAKE angle cluster in the box at every setup
    anchor = next(i for i, ln in enumerate(lines) if ln.startswith("create_atoms 0 single"))
    assert "mol h2o" in lines[anchor] and anchor < shk
    assert "set group anchor charge 0.0" in text and "neigh_modify exclude group anchor all" in text
    assert "group water empty" in lines and lines[shk].startswith("fix shk all shake")
    gc = next(ln for ln in lines if ln.startswith("fix mc"))
    w = gc.split()
    assert w[3:7] == ["gcmc", "100", "5", "0"] and w[7] == "0" and "mol h2o shake shk" in gc and "full_energy" in gc
    assert float(w[w.index("pressure") + 1]) == pytest.approx(0.035 / 1.01325)   # bar -> atm, ideal vapour
    assert "dynamic/dof yes" in text and "fix_modify md temp mdtemp" in text
    assert "file dry.txt" in text and "unfix dry" in text
    assert meta["kind"] == "uptake" and meta["host_mass"] == pytest.approx(12.011 + 2 * 1.008)
    mol = (d / "water.mol").read_text()
    assert "Shake Flags" in mol and "Shake Bond Types" in mol and "1 2 2 2" in mol and "Masses" not in mol
    xyz = np.array([[float(v) for v in ln.split()[1:]] for ln in mol.split("Coords")[1].split("Types")[0].strip().splitlines()])
    assert np.linalg.norm(xyz[1] - xyz[0]) == pytest.approx(0.9572, abs=1e-5)


def _run(d, f, host, n_mean, host_mass=1000.0, V=15000.0, n=400, seed=0, rising=False):
    rng = np.random.default_rng(seed)
    d.mkdir(parents=True)
    N = rng.poisson(n_mean, n).astype(float)
    if rising:
        N[: n // 2] = np.linspace(0, n_mean, n // 2).round()
    vol = V * (1 + 0.002 * N / max(n_mean, 1)) + rng.normal(0, 5, n)
    np.savetxt(d / "samples.txt", np.column_stack([np.arange(n) * 1000, N, vol, np.full(n, 1.1), np.zeros(n)]),
               header="step N_water V density U")
    np.savetxt(d / "dry.txt", np.column_stack([np.arange(100) * 1000, V + rng.normal(0, 5, 100), np.full(100, 1.1)]))
    (d / "acceptance.txt").write_text("1000 12 900 10\n")
    (d / ".exit").write_text("0\n")
    (d / "meta.json").write_text(json.dumps({"kind": "uptake", "T": 298.0, "fugacity_bar": f, "P_bar": f,
                                             "framework": host, "replica": 1, "host_mass": host_mass,
                                             "steps": n * 1000, "sample": 1000}))


def test_a_point_gives_the_uptake_in_weight_percent_and_the_swelling(tmp_path):
    _run(tmp_path / "a", 0.03, "n1", 10.0)
    p = up.point(tmp_path / "a")
    assert p["N_water"] == pytest.approx(10.0, abs=0.6)
    assert p["wt_percent"] == pytest.approx(p["N_water"] * up.WATER_MASS / 1000.0 * 100)
    assert p["swelling_percent"] == pytest.approx(0.2, abs=0.1)
    assert p["acceptance"]["insertion"] == pytest.approx(0.012) and p["drift"]["equilibrated"]
    assert sb.interpret(tmp_path / "a", json.loads((tmp_path / "a" / "meta.json").read_text()))["N_water"] == p["N_water"]


def test_a_rising_uptake_starts_its_production_later(tmp_path):
    _run(tmp_path / "a", 0.03, "n1", 20.0, rising=True)
    assert up.point(tmp_path / "a")["production_from"] >= 0.35         # past the 25 % floor, into the rise's end


def _points(tmp_path):
    k = 0
    for h in ("n1", "n2", "n3"):
        for f, m in ((0.01, 4.0), (0.03, 12.0), (0.05, 20.0)):
            _run(tmp_path / "runs" / f"{h}_{f}", f, h, m, seed=k)
            k += 1
    return [up.point(d) for d in sorted((tmp_path / "runs").iterdir())]


def test_the_uptake_at_a_humidity_interpolates_and_carries_f_sat_s_error(tmp_path):
    pts = _points(tmp_path)
    rows = up.summary(pts)
    assert [r["hosts"] for r in rows] == [3, 3, 3]
    v, e = up.at_humidity(pts, 0.5, 0.04)                                   # f = 20 mbar: between 10 and 30
    assert v == pytest.approx((rows[0]["wt_percent"] + rows[1]["wt_percent"]) / 2)
    v2, e2 = up.at_humidity(pts, 0.5, 0.04, 0.004)                          # f_sat 10 % uncertain
    slope = (rows[1]["wt_percent"] - rows[0]["wt_percent"]) / 0.02
    assert v2 == v and e2 == pytest.approx(math.hypot(e, slope * 0.002), rel=1e-6)
    with pytest.raises(up.UptakeError, match="outside"):
        up.at_humidity(pts, 0.9, 0.08)                                      # 72 mbar: beyond the runs


def test_analyse_writes_humidities_once_f_sat_is_known(tmp_path):
    _points(tmp_path)
    mu = tmp_path / "water_mu_298K.json"
    mu.write_text(json.dumps({"T": 298.0, "f_sat_bar": 0.05, "f_sat_se_bar": 0.003}))
    r = up.analyse(tmp_path, mu)
    assert [round(x["humidity"], 3) for x in r["summary"]] == [0.2, 0.6, 1.0]
    assert set(r["at_humidity"]) == {"0.30", "0.60", "0.90"} and "wt_percent" in r["at_humidity"]["0.60"]
    assert (tmp_path / "uptake_results.json").exists()
    figs = up.plot(r, tmp_path / "iso")
    assert all(q.exists() for q in figs)
    mu.write_text(json.dumps({"T": 310.0, "f_sat_bar": 0.05, "f_sat_se_bar": 0.003}))
    with pytest.raises(up.UptakeError, match="310"):
        up.analyse(tmp_path, mu)


def test_plan_makes_one_run_per_host_and_fugacity_and_times_them(tmp_path):
    data, params = _host(tmp_path)
    runs = up.plan(tmp_path / "plan", [("a", data, params), ("b", data, params)], (8, 70))
    assert [r.name for r in runs] == ["a_f8mbar", "a_f70mbar", "b_f8mbar", "b_f70mbar"]
    seeds = {json.loads((r / "meta.json").read_text())["seed"] for r in runs}
    assert len(seeds) == 4
    cfg = up.UptakeSettings()
    h = up.hours_per_run(10.0, cfg)
    assert h == pytest.approx(10.0 * (200_000 + 2_000_000 * (1 + 16.0 * 5 / 100)) / 3.6e6)


def _returned(tmp_path):
    """A returned uptake run: the prepared folder plus final.data holding the host, the zero-charge anchor (molecule
    2) and one exchanged water (molecule 3), and 2 ns of rising samples."""
    data, params = _host(tmp_path)
    d = tmp_path / "run"
    up.prepare(d, data, params, 0.035, 11, up.UptakeSettings(), host="net")
    final = DATA.replace("3 atoms", "9 atoms").replace("2 atom types", "4 atom types").replace(
        "2 bonds", "6 bonds").replace("1 angles", "3 angles").replace("1 bond types", "2 bond types").replace(
        "1 angle types", "2 angle types")
    final = final.replace("3 1 2 0.05 1 2 1\n", "3 1 2 0.05 1 2 1\n4 2 3 0.0 5 5 5\n5 2 4 0.0 5.9 5 5\n"
                          "6 2 4 0.0 4.8 5.5 5\n7 3 3 -0.834 9 9 9\n8 3 4 0.417 9.9 9 9\n9 3 4 0.417 8.8 9.5 9\n")
    (d / "final.data").write_text(final)
    rng = np.random.default_rng(3)
    n = 400
    N = np.minimum(np.arange(n) / 20.0, 12) + rng.normal(0, 0.5, n).round()
    np.savetxt(d / "samples.txt", np.column_stack([np.arange(n) * 1000, N, np.full(n, 8000.0), np.full(n, 1.1),
                                                   np.zeros(n)]), header="step N_water V density U")
    np.savetxt(d / "dry.txt", np.column_stack([np.arange(100) * 1000, np.full(100, 8000.0), np.full(100, 1.1)]))
    return d


def test_a_continuation_starts_from_the_final_configuration_without_a_second_dry_run(tmp_path):
    src = _returned(tmp_path)
    meta = up.continue_run(src, tmp_path / "cont", 4000.0, 77)
    text = (tmp_path / "cont" / "in.gcmc").read_text()
    lines = text.splitlines()
    assert meta["anchor_molecule"] == 2 and meta["steps"] == 4_000_000 and meta["production_ps_total"] == 6000.0
    assert "read_data start.data" in lines and "extra/atom/types" not in text      # the water types are there now
    assert "create_atoms" not in text and "group anchor molecule 2" in lines       # the anchor already exists
    assert "group wtypes type 3 4" in lines and "group water subtract wtypes anchor" in lines
    assert "velocity all create" not in text                                       # the returned velocities
    assert "file dry.txt" not in text and "unfix dry" not in text                  # no second dry NPT
    assert next(ln for ln in lines if ln.startswith("fix mc water gcmc")).split()[8] == "90"   # the new seed
    shk = next(i for i, ln in enumerate(lines) if ln.startswith("fix shk"))
    assert shk < next(i for i, ln in enumerate(lines) if ln.startswith("fix md all npt"))
    for f in ("start.data", "dry.txt", "host.params", "water.mol", "samples_before.txt"):
        assert (tmp_path / "cont" / f).exists()


def test_a_continuation_s_point_counts_the_earlier_samples(tmp_path):
    src = _returned(tmp_path)
    up.continue_run(src, tmp_path / "cont", 4000.0, 77)
    d = tmp_path / "cont"
    n = 400
    np.savetxt(d / "samples.txt", np.column_stack([np.arange(n) * 1000, np.full(n, 12.0), np.full(n, 8000.0),
                                                   np.full(n, 1.1), np.zeros(n)]), header="step N_water V density U")
    p = up.point(d)
    assert p["samples"] == 800 and p["N_water"] == pytest.approx(12.0, abs=0.3)
    assert p["swelling_percent"] == pytest.approx(0.0, abs=1e-9)                  # against the first run's dry volume


def test_a_continuation_needs_one_anchor(tmp_path):
    src = _returned(tmp_path)
    (src / "final.data").write_text((src / "final.data").read_text().replace("7 3 3 -0.834", "7 3 3 0.0")
                                    .replace("8 3 4 0.417", "8 3 4 0.0").replace("9 3 4 0.417", "9 3 4 0.0"))
    with pytest.raises(up.UptakeError, match="one zero-charge anchor"):
        up.continue_run(src, tmp_path / "cont", 100.0, 1)


def _relaxing_run(d, f, host, n_mean, V0, v_w, seed):
    """A run whose host is still densifying: its volume is V0 + v_w·N, its dry NPT reference 2 % above V0 and
    still falling (as in the epoxy-network continuation returned 2026-12-18)."""
    rng = np.random.default_rng(seed)
    d.mkdir(parents=True)
    n = 400
    N = rng.poisson(n_mean, n).astype(float)
    vol = V0 + v_w * N + rng.normal(0, 3, n)
    np.savetxt(d / "samples.txt", np.column_stack([np.arange(n) * 1000, N, vol, np.full(n, 1.1), np.zeros(n)]),
               header="step N_water V density U")
    dry = V0 * 1.02 + np.linspace(300, 0, 200) + rng.normal(0, 3, 200)
    np.savetxt(d / "dry.txt", np.column_stack([np.arange(200) * 1000, dry, np.full(200, 1.1)]))
    (d / "meta.json").write_text(json.dumps({"kind": "uptake", "T": 298.0, "fugacity_bar": f, "P_bar": f,
                                             "framework": host, "replica": 1, "host_mass": 9000.0,
                                             "steps": n * 1000, "sample": 1000}))


def test_the_swelling_comes_from_each_host_s_volume_against_water_not_a_drifting_dry_run(tmp_path):
    k = 0
    for h, V0, v_w in (("n1", 13600.0, 25.0), ("n2", 13700.0, 20.0)):
        for f, m in ((0.006, 2.0), (0.015, 6.0), (0.028, 10.0), (0.038, 14.0)):
            _relaxing_run(tmp_path / "runs" / f"{h}_{f}", f, h, m, V0, v_w, seed=k)
            k += 1
    r = up.analyse(tmp_path)
    fits = r["host_fits"]
    assert fits["n1"]["v_water_A3"] == pytest.approx(25.0, abs=1.5) and fits["n1"]["V0_A3"] == pytest.approx(13600, abs=20)
    assert fits["n2"]["v_water_A3"] == pytest.approx(20.0, abs=1.5)
    assert fits["n1"]["v_water_cm3_mol"] == pytest.approx(fits["n1"]["v_water_A3"] * 0.602214076)
    low = r["summary"][0]
    assert low["swelling_percent"] < 0                         # against the drifting dry run: shrinks, wrongly
    assert set(low["dry_reference_drifting"]) == {"n1", "n2"}
    assert low["swelling_fit_percent"] > 0                     # from the fit: water adds volume
    p = next(p for p in r["points"] if p["framework"] == "n1" and p["fugacity_bar"] == 0.038)
    assert p["swelling_fit_percent"] == pytest.approx(100 * fits["n1"]["v_water_A3"] * p["N_water"] / fits["n1"]["V0_A3"])


def test_a_host_with_too_few_runs_or_too_little_water_gets_no_fit(tmp_path):
    for i, (f, m) in enumerate(((0.01, 3.0), (0.02, 3.0), (0.03, 3.0))):
        _relaxing_run(tmp_path / "runs" / f"n1_{f}", f, "n1", m, 13600.0, 25.0, seed=i)
    _relaxing_run(tmp_path / "runs" / "n2_0.01", 0.01, "n2", 5.0, 13600.0, 25.0, seed=9)
    pts = [up.point(d) for d in sorted((tmp_path / "runs").iterdir())]
    assert up.host_fits(pts) == {}


def test_fugacities_above_the_model_s_saturation_are_labelled_and_not_interpolated_through(tmp_path):
    _points(tmp_path)                                                   # 10, 30, 50 mbar
    mu = tmp_path / "water_mu_298K.json"
    mu.write_text(json.dumps({"T": 298.0, "f_sat_bar": 0.04, "f_sat_se_bar": 0.002}))
    r = up.analyse(tmp_path, mu, humidities=(0.5, 0.9))
    assert [x["supersaturated"] for x in r["summary"]] == [False, False, True]
    assert "wt_percent" in r["at_humidity"]["0.50"]                     # 20 mbar: between 10 and 30
    assert "outside" in r["at_humidity"]["0.90"]["error"]               # 36 mbar: only the 50 mbar run lies above
    assert all(q.exists() for q in up.plot(r, tmp_path / "iso"))
