"""ADR-0023 step 3: analysis of property-protocol results on Import Results. Reference case: the three Tg scans that
ran on the cluster (docs/phase3b.md §9, docs/phase3b_tg.json); the step-strain analysis on synthetic data with known
answers until the real runs come back."""
import json
import math
import shutil
from pathlib import Path

import numpy as np
import pytest

from molforge.core.project import Project
from molforge.core.protocol import analysis as an
from molforge.core.protocol import export as ex
from molforge.core.protocol import references as refs
from molforge.core.protocol.properties import StepStrain, TgScan
from molforge.core.remote import allocations
from molforge.core.remote import bundle as rb
from tests.test_bundle import _profile
from tests.test_protocol_export import PILOT, _inputs, _seed, _vitrimer

RES = Path(__file__).parent / "fixtures" / "results"


def test_tg_analysis_reproduces_the_reference_scans():
    s = TgScan().values()
    res = [an.tg_job(RES / "tg" / f"r{k}", s) for k in (1, 2, 3)]
    g = an.tg_group(res)
    assert g["bilinear"]["Tg_mean"] == pytest.approx(514.34, abs=0.01)
    assert g["bilinear"]["Tg_se"] == pytest.approx(7.49, abs=0.01)
    assert g["hyperbola"]["Tg_mean"] == pytest.approx(525.70, abs=0.01)
    assert g["hyperbola"]["range_max"] == pytest.approx(558.49, abs=0.01)
    assert g["cooling_rate_K_per_ns"] == 50.0 and "514 ± 7 K (bilinear)" in g["text"]


# --------------------------------------------------------------------------- synthetic step strain
def _stress_file(path: Path, sigma_mpa, ramp_ps=10.0, hold_ns=10.0, noise=20.0, seed=1):
    """1 ps averages of Pxx Pyy Pzz with deviatoric stress sigma(t) (MPa) after the ramp."""
    rng = np.random.default_rng(seed)
    steps = np.arange(1000, int((ramp_ps / 1000 + hold_ns) * 1e6) + 1, 1000)
    t = steps / 1e6 - ramp_ps / 1000
    sig = np.array([sigma_mpa(x) for x in t]) + rng.normal(0, noise, len(t))
    pxx = -sig / 0.101325
    lines = ["# Time-averaged data for fix sav", "# TimeStep c_thermo_press[1] c_thermo_press[2] c_thermo_press[3]"]
    lines += [f"{s} {p:.3f} 0 0" for s, p in zip(steps, pxx)]
    path.write_text("\n".join(lines) + "\n")


def _neo(G, strain):
    lam = 1 + strain
    return G * (lam ** 2 - 1 / lam)


def _bond_dump(path: Path, frames: list[list[tuple[int, int]]], every=10000):
    out = []
    for k, pairs in enumerate(frames):
        out += ["ITEM: TIMESTEP", str(k * every), "ITEM: NUMBER OF ENTRIES", str(len(pairs)),
                "ITEM: BOX BOUNDS pp pp pp", "0 1", "0 1", "0 1", "ITEM: ENTRIES c_dynb[1] c_dynb[2] c_dynb[3]"]
        out += [f"{a} {b} 4" for a, b in pairs]
    path.write_text("\n".join(out) + "\n")


def _off_folder(d: Path, G: float, seed: int):
    d.mkdir(parents=True)
    _stress_file(d / "stress_base.dat", lambda t: 0.0, ramp_ps=0.0, hold_ns=0.2, seed=seed)
    for s in (0.2, 0.3):
        _stress_file(d / f"stress_off{round(s * 100)}.dat", lambda t, s=s: _neo(G, s) * (1 + 4 * math.exp(-t / 0.05)),
                     noise=20.0, seed=seed + int(s * 10) + 7)     # one fixed draw; the 2 SE rule fails 1 in 20 by design


def test_step_strain_group_reports_the_two_strain_check_first(tmp_path):
    proj = Project.create(tmp_path / "p", "x")
    refs.set(proj, "rubbery_modulus", {"E_prime_MPa": 24.0, "T_K": 437.15,
                                       "source": "Ruiz de Luzuriaga et al., Polymer 239 (2022) 124457, V1"})
    s = StepStrain().values()
    res = []
    for k, G in enumerate((10.0, 11.0, 9.5)):
        _off_folder(tmp_path / f"off{k}", G, 10 * k)
        res.append(an.strain_job(tmp_path / f"off{k}", s, "off"))
    r0 = res[0]["holds"]["off30"]
    assert r0["plateau"]["mean"] == pytest.approx(_neo(10.0, 0.3), abs=1.0) and r0["hold_ns"] == pytest.approx(10.0)
    assert res[0]["baseline"]["plateau"]["mean"] == pytest.approx(0.0, abs=5.0)
    g = an.strain_group(proj, res)
    assert g["two_strain_check"]["outcome"] == "pass" and g["report_first"] == "two-strain check: pass"
    assert g["interpret_exchange"] is True
    im = g["independent_modulus"]
    assert im["G_ref_MPa"] == pytest.approx(8.0 * 600 / 437.15) and im["ratio"] == pytest.approx(10.17 / 10.98, abs=0.03)


def test_a_stress_that_does_not_scale_with_strain_blocks_the_exchange_reading(tmp_path):
    proj = Project.create(tmp_path / "p", "x")
    s = StepStrain().values()
    res = []
    for k in range(3):
        d = tmp_path / f"off{k}"
        d.mkdir()
        _stress_file(d / "stress_base.dat", lambda t: 0.0, ramp_ps=0.0, hold_ns=0.2, seed=k)
        for st in (0.2, 0.3):                                       # a glassy, yield-like residual stress
            _stress_file(d / f"stress_off{round(st * 100)}.dat", lambda t: 30.0, seed=k + 5)
        res.append(an.strain_job(d, s, "off"))
    g = an.strain_group(proj, res)
    chk = g["two_strain_check"]
    assert chk["outcome"] == "inconclusive" and chk["rejects_neo_hookean"] and g["interpret_exchange"] is False


def test_a_paired_baseline_cancels_the_residual_stress_and_pairs_on_with_off(tmp_path):
    """User decision 2026-11-24: each network carries its own residual stress at zero strain (+10, -1, -8 MPa in the
    2026-11-23 runs); a zero-strain hold over the same window removes it, and on is compared with off network by
    network."""
    proj = Project.create(tmp_path / "p", "x")
    s = StepStrain().values()
    res = []
    for k, (G, resid) in enumerate(((10.0, 10.0), (11.0, -1.0), (9.5, -8.0))):
        d = tmp_path / f"off{k}"
        d.mkdir()
        _stress_file(d / "stress_base.dat", lambda t, r=resid: r, ramp_ps=0.0, hold_ns=10.01, seed=k)
        for st in (0.2, 0.3):
            _stress_file(d / f"stress_off{round(st * 100)}.dat", lambda t, st=st, G=G, r=resid: _neo(G, st) + r,
                         seed=k + 50 + int(st * 10))
        res.append(an.strain_job(d, s, "off") | {"replica": k + 1})
        d = tmp_path / f"on{k}"
        d.mkdir()
        _stress_file(d / "stress_base.dat", lambda t, r=resid: r, ramp_ps=0.0, hold_ns=10.01, seed=k + 90)
        _stress_file(d / "stress_on30.dat", lambda t, G=G, r=resid: _neo(G, 0.3) * math.exp(-t / 1.0) + r,
                     seed=k + 99)
        res.append(an.strain_job(d, s, "on") | {"replica": k + 1})
    h = res[0]["holds"]["off30"]
    assert h["paired"]["mean"] == pytest.approx(_neo(10.0, 0.3), abs=1.5)
    assert h["plateau"]["mean"] == pytest.approx(_neo(10.0, 0.3) + 10.0, abs=1.5)       # raw: offset included
    g = an.strain_group(proj, res[::-1])                                               # order does not matter
    assert g["stress_basis"].startswith("paired") and g["two_strain_check"]["outcome"] == "pass"
    x = g["exchange"]["on_vs_off"]
    assert x["outcome"] == "relaxed" and x["n_networks"] == 3
    assert x["per_network_off_minus_on"][0] == pytest.approx(_neo(10.0, 0.3), abs=2.0)


def test_exchange_hold_topology_and_the_extension_it_needs(tmp_path):
    d = tmp_path / "on"
    d.mkdir()
    _stress_file(d / "stress_base.dat", lambda t: 0.0, ramp_ps=0.0, hold_ns=0.2)
    _stress_file(d / "stress_on30.dat", lambda t: 9.0 * math.exp(-t / 3.0))
    # 4 S atoms, 2 bonds; partners change (1-2,3-4) -> (1-3,2-4) -> (1-4,2-3) -> ... every 1 ns, over 10 ns
    cycle = [[(1, 2), (3, 4)], [(1, 3), (2, 4)], [(1, 4), (2, 3)]]
    frames = [cycle[(k // 100) % 3] for k in range(1001)]           # 10 ps frames
    _bond_dump(d / "bonds.on30.dump", frames)
    r = an.strain_job(d, StepStrain().values(), "on")
    top = r["holds"]["on30"]["topology"]
    assert top["n_bonds"] == 2 and top["partner_changes_per_bond_mean"] == pytest.approx(10.0, abs=0.5)
    assert top["reached"] is True and top["more_ns_needed"] is None
    _bond_dump(d / "bonds.on30.dump", [cycle[(k // 400) % 3] for k in range(1001)])     # every 4 ns: 2 changes
    top = an.strain_job(d, StepStrain().values(), "on")["holds"]["on30"]["topology"]
    assert top["reached"] is False and top["more_ns_needed"] == pytest.approx(3 / 0.2, rel=0.1)


def test_arrhenius_mapping_with_the_v1_reference():
    ref = {"tau_ref_s": 42.0, "T_ref_K": 473.15, "Ea_kJ_mol": 200.0, "range_K": [433.15, 488.15],
           "source": "Ruiz de Luzuriaga et al. 2022, V1"}
    m = an.arrhenius_mapping(600.0, 2.0, ref)
    expect = 42.0 * math.exp(200000 / an.R_J * (1 / 600.0 - 1 / 473.15))
    assert m["tau_real_s"] == pytest.approx(expect) and m["acceleration"] == pytest.approx(expect / 2e-9)
    assert m["extrapolated"] is True and len(m["caveats"]) == 3


def test_references_need_a_source(tmp_path):
    proj = Project.create(tmp_path / "p", "x")
    with pytest.raises(ValueError, match="source"):
        refs.set(proj, "arrhenius", {"tau_ref_s": 42.0, "T_ref_K": 473.15, "Ea_kJ_mol": 200.0})
    with pytest.raises(KeyError):
        refs.set(proj, "density", {"source": "x"})


# --------------------------------------------------------------------------- end to end through Import Results
def test_import_results_analyses_harvests_and_summarises_the_group(tmp_path):
    proj = Project.create(tmp_path / "p", "x")
    st, ctx = _vitrimer()
    _seed(tmp_path, PILOT)
    allocations.set_balance("hpc_test_2026", 1000.0, "2026-11-01")
    s = ex.export_property(proj, TgScan(), {}, st, ctx, _inputs(tmp_path / "in"), _profile(), "hpc_test_2026",
                           skip_smoke="unit test", skip_noise_pilot="stub data files: nothing to sample")
    for k, j in enumerate(s["jobs"], start=1):
        dest = proj.path("results", j["job"])
        dest.mkdir(parents=True)
        shutil.copy2(RES / "tg" / f"r{k}" / "tg_density.dat", dest / "tg_density.dat")
        (dest / ".molforge_exit").write_text("0")
        (dest / ".molforge_status").write_text("completed")
        (dest / "log.lammps").write_text("run 200000\nLoop time of 330.0 on 16 procs for 200000 steps with 4032 "
                                         "atoms\n\nPerformance: 52.0 ns/day, 0.46 hours/ns\nTotal wall time: 3:12:00\n")
        r = rb.import_results(proj, j["job"])
        assert r["status"] == "completed" and "protocol_result" in r["summary"], r["summary"].get("protocol_error")
        assert r["summary"]["su_actual"] == pytest.approx(3.2 * 16)
    g = proj.group(s["group"])["summary"]
    assert g["bilinear"]["Tg_mean"] == pytest.approx(514.34, abs=0.01) and g["jobs_completed"] == 3
    assert len([e for e in json.loads((Path(allocations._path()).parent / "speeds.json").read_text())["entries"]
                if e["job"] in {j["job"] for j in s["jobs"]}]) == 3
    assert allocations.summary("hpc_test_2026")["projected_only"] == 0
