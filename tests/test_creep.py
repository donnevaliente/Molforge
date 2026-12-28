"""Creep (ADR-0040; user 2026-12-10): the protocol's holds and their barostat targets, the yield gate, the analysis on
synthetic strain series with a known power law and ageing drift (paired subtraction, recovery, Findley, Burgers),
the group's checks, and the protocol through LAMMPS on a small box (a tensile stress lengthens x)."""
from __future__ import annotations

import math

import numpy as np
import pytest

from molforge.core import properties as props
from molforge.core.protocol import export as ex
from molforge.core.protocol import smoke as sm
from molforge.core.protocol.checkpoint import split_ns, stage_ns
from molforge.core.protocol.properties import Creep
from molforge.core.protocol.property_stages import MPA_TO_ATM
from molforge.core.protocol.script import Settings

ST = Settings(styles=["units           real", "atom_style      full", "pair_style      lj/cut 8.0"],
              data_file="d.data", params_file="p.params")


def test_the_jobs_hold_a_reference_then_load_and_recover_each_stress():
    (j,) = Creep().jobs(ST, {}, stresses_MPa="40,80")
    holds = [s for s in j.protocol.stages() if s.kind == "creep_hold"]
    assert [s.name for s in holds] == ["ref", "load1", "rec1", "load2", "rec2"]
    ref, l1, r1 = holds[0], holds[1], holds[2]
    assert ref.params["sigma_MPa"] == 0 and not ref.has_ramp()
    assert stage_ns(ref) == pytest.approx(5.0 + 2.5 + 0.02)            # a loaded hold, its recovery, both ramps
    assert stage_ns(l1) + stage_ns(r1) == pytest.approx(stage_ns(ref))
    assert (l1.params["sigma_start_MPa"], l1.params["sigma_MPa"]) == (0.0, 40.0)
    assert (r1.params["sigma_start_MPa"], r1.params["sigma_MPa"]) == (40.0, 0.0)
    assert split_ns(j.protocol)["md"] == pytest.approx(0.35 + 3 * 7.52)
    t = j.script()
    assert "x ${s5_Ps} ${s5_Pe} ${s5_Pdamp} y ${s5_P} ${s5_P} ${s5_Pdamp} z ${s5_P} ${s5_P}" in t   # load1's ramp
    assert f"v_s5_P-v_s5_sigma_MPa*{MPA_TO_ATM}" in t          # a tension is a negative pressure target
    assert "file creep_load1.box0" in t and "file creep_load1.dat" in t


def test_stresses_are_fractions_of_a_yield_with_its_source():
    p = Creep()
    with pytest.raises(KeyError, match="yield stress"):
        p.jobs(ST, {})
    v = ex.with_yield(p, p.values(), (100.0, "tensile test G1"))
    assert Creep.stresses(v) == pytest.approx([30.0, 60.0])
    rec = ex.check_stresses(p, v)
    assert not rec["above_yield"] and "0.30, 0.60 of the yield 100 MPa (tensile test G1)" in rec["text"]
    with pytest.raises(ex.ExportRefused, match="its source"):
        ex.check_stresses(p, p.values(yield_MPa=100.0))
    assert ex.check_stresses(p, p.values(stresses_MPa="120", yield_MPa=100.0, yield_source="x"))["above_yield"]
    assert ex.with_yield(p, p.values(yield_MPa=80.0, yield_source="paper"), (100.0, "t"))["yield_MPa"] == 80.0


def test_an_exchange_hold_uses_the_berendsen_barostat_in_both_jobs():
    ctx = {"exchange": {"molecules": ["molecule m1 a.mol"], "fix": ["fix rxn all bond/react react r1 all 1 0 3 m1 "
                                                                    "m1 map.txt prob {prob} {seed}"],
                        "dyn_atom_types": "3"}}
    jobs = Creep().jobs(ST, ctx, stresses_MPa="50", exchange=1)
    assert [j.name for j in jobs] == ["off", "on"]
    for j in jobs:
        t = j.script()
        assert "press/berendsen x" in t and "s5_int all npt" not in t and "s3_int all npt" not in t
    assert "statted_REACT nvt" in jobs[1].script()


def _write(folder, tag, steps, lx, box0):
    folder.mkdir(parents=True, exist_ok=True)
    z = np.zeros_like(lx)
    np.savetxt(folder / f"creep_{tag}.dat", np.column_stack([steps, z - 1, z, z, lx, lx * 0 + 30, lx * 0 + 30]))
    np.savetxt(folder / f"creep_{tag}.box0", [box0, 30.0, 30.0])


def _synthetic(folder, sigma=50.0, E=4.0, A=2e-3, n=0.4, drift=-1e-3, recover=0.7, noise=2e-4, seed=3):
    """Strain every ps: the reference drifts linearly by ``drift`` over its hold (ageing); a loaded hold has
    σ/E + A tⁿ + the same drift; its recovery keeps (1 − recover) of the strain at the end of the hold."""
    rng = np.random.default_rng(seed)
    v = Creep().values(stresses_MPa=str(sigma), hold_ns=2.0, recover_ns=1.0, ramp_ps=10.0)
    L0, out = 30.0, 1000
    ref_ns = Creep().ref_ns(v)
    s_ref = np.arange(1, int(ref_ns * 1e6 / out) + 1) * out
    dr = drift * s_ref / s_ref[-1]
    _write(folder, "ref", s_ref, L0 * (1 + dr + rng.normal(0, noise, len(s_ref))), L0)
    s_ld = np.arange(1, int((0.01 + 2.0) * 1e6 / out) + 1) * out
    th = np.maximum(s_ld / 1e6 - 0.01, 0)
    e = sigma / (E * 1000) * np.minimum(s_ld / 1e4, 1) + A * th ** n + drift * s_ld / s_ref[-1]
    _write(folder, "load1", s_ld, L0 * (1 + e + rng.normal(0, noise, len(s_ld))), L0)
    end = sigma / (E * 1000) + A * 2.0 ** n
    s_rc = np.arange(1, int((0.01 + 1.0) * 1e6 / out) + 1) * out
    off = s_ld[-1]
    e2 = end * (1 - recover) + drift * (s_rc + off) / s_ref[-1]
    _write(folder, "rec1", s_rc, L0 * (1 + e2 + rng.normal(0, noise, len(s_rc))), L0 * (1 + 0.0))
    return v, end


def test_the_analysis_takes_off_the_drift_and_gives_the_power_law_back(tmp_path):
    m = props.module("creep")
    v, end = _synthetic(tmp_path)
    r = m.analyse(tmp_path, {"settings": v, "job": "off"})
    s = r["stresses"][0]
    assert s["elastic_strain"][0] == pytest.approx(50 / 4000 + 2e-3 * 0.015 ** 0.4, abs=3e-4)
    assert s["strain_end"][0] == pytest.approx(end, abs=3e-4)              # the ageing drift is taken off
    assert s["elastic_modulus_GPa"] == pytest.approx(4.0, rel=0.1)
    assert s["findley"]["n"] == pytest.approx(0.4, abs=0.1)
    assert s["recovered_fraction"] == pytest.approx(0.7, abs=0.03)
    b = s["burgers"]
    assert b is not None and b["E1_GPa"] > 0
    g = m.summary(None, [r, {**r, "replica": 2}])
    names = [c["name"] for c in g["checks"]]
    assert "creep resolved, σ 50 MPa" in names and "time scale" in names and "ageing" in names
    assert any(x["name"].startswith("Findley n") for x in g["values"])
    assert "creep strain" in g["text"]
    assert m.series(r)["curves"][0]["name"] == "reference (unloaded)"


def test_no_creep_is_reported_as_not_resolved(tmp_path):
    m = props.module("creep")
    v, _ = _synthetic(tmp_path, A=0.0, noise=2e-3)
    r = m.analyse(tmp_path, {"settings": v, "job": "off"})
    r2 = m.analyse(tmp_path, {"settings": v, "job": "off"})
    g = m.summary(None, [r, {**r2, "replica": 2}])
    c = next(c for c in g["checks"] if c["name"].startswith("creep resolved"))
    assert c["outcome"] == "fail" and "no creep resolved" in c["text"]


def test_the_feasibility_reads_the_box_length_noise():
    from molforge.core.properties import feasibility as fz
    m = props.module("creep")
    run = Creep().values(stresses_MPa="50")
    assert m.noise_run(run) == (300.0, 1)
    sx = fz.Noise("strain along x", "", 1e-3, 1.0, 100.0, 1000, 300.0, "test")
    (v,) = m.feasibility(None, run, 3, 1000, {"strain_x": sx})
    assert v["se_thermal_per_replica"] == pytest.approx(
        math.sqrt(2 * sx.se(500.0, 1000) ** 2 + 2 * sx.se(20.0, 1000) ** 2), rel=1e-6)


def test_the_smoke_test_expects_each_holds_files():
    (j,) = Creep().jobs(ST, {}, stresses_MPa="50")
    exp = sm.expected_outputs(sm.scaled(j.protocol))
    assert {"creep_load1.dat", "creep_rec1.box0", "creep_ref.dat", "load1.data"} <= set(exp)


@pytest.mark.slow
@pytest.mark.lammps
def test_a_tensile_stress_lengthens_x_in_lammps(tmp_path):
    """125 argon-like atoms at 20 K, 20 MPa along x for 5 ps: x longer than in the reference hold."""
    lines = ["LAMMPS data (argon, test)", "", "125 atoms", "1 atom types", "",
             "0.0 19.0 xlo xhi", "0.0 19.0 ylo yhi", "0.0 19.0 zlo zhi", "", "Masses", "", "1 39.948", "",
             "Atoms # full", ""]
    k = 0
    for m in range(5):
        for i in range(5):
            for j in range(5):
                k += 1
                lines.append(f"{k} {k} 1 0.0 {3.8 * i + 1.9} {3.8 * j + 1.9} {3.8 * m + 1.9}")
    (tmp_path / "ar.data").write_text("\n".join(lines) + "\n")
    (tmp_path / "ar.params").write_text("pair_coeff 1 1 0.238 3.405\n")
    st = Settings(styles=["units           real", "atom_style      full", "pair_style      lj/cut 8.5"],
                  data_file="ar.data", params_file="ar.params")
    files = {"ar.data": tmp_path / "ar.data", "ar.params": tmp_path / "ar.params"}
    (j,) = Creep().jobs(st, {}, T=20.0, T_start=20.0, stresses_MPa="20", hold_ns=0.005, recover_ns=0.003,
                        ramp_ps=1.0, heat_ps=1.0, eq_hold_ps=5.0, ckpt_ns=0.0)
    out = tmp_path / "run"
    assert sm.run_smoke(j.name, j.protocol, files, out, threads=2, f=1.0)["passed"]
    from molforge.core.properties.creep import read_creep
    ld, ref = read_creep(out, "load1"), read_creep(out, "ref")
    assert ld["eps"][-200:].mean() > ref["eps"][-200:].mean() + 1e-3


def test_each_networks_stress_is_checked_and_recovery_and_linearity_need_their_errors(tmp_path):
    """2026-12-11 example: one network held 92.8 MPa for 78.6 while the mean passed; a recovered fraction of
    0.50 ± 0.36 was called "mostly permanent"; compliances ±0.4 on about 1 1/GPa were called "linear"."""
    import copy
    m = props.module("creep")
    v, _ = _synthetic(tmp_path)
    r = m.analyse(tmp_path, {"settings": v, "job": "off"})
    rs = []
    for k, (held, rec, dd) in enumerate([(50.2, 0.04, 0.6), (50.1, 1.21, 1.6), (58.0, 0.24, 0.9)]):
        x = copy.deepcopy(r)
        x["replica"] = k + 1
        s0 = x["stresses"][0]
        s0["applied_stress_MPa"] = [held, 0.3]
        s0["recovered_fraction"] = rec
        s1 = copy.deepcopy(s0)
        s1.update(k=1, sigma_MPa=100.0, applied_stress_MPa=[100.3, 0.3])
        s1["creep_compliance_end_per_GPa"] = [dd, 0.05]
        s0["creep_compliance_end_per_GPa"] = [[0.9, 0.4, 1.8][k], 0.05]
        x["stresses"].append(s1)
        rs.append(x)
    g = m.summary(None, rs)
    c = {x["name"]: x for x in g["checks"]}
    held = c["stress held"]
    assert held["outcome"] == "warning" and "network 3 (58 MPa against 50)" in held["text"]
    rec = c["recovery, σ 50 MPa"]
    assert rec["outcome"] == "not determined" and "1.21" in rec["text"] and "above 1" in rec["text"]
    assert c["linearity"]["outcome"] == "not determined"
