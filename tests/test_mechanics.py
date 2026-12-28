"""Network mechanics (ADR-0029): the tensile test, the elastic constants and the shape-memory cycle. Each analysis on
synthetic output with a known answer, each protocol's jobs and its guards, and every stage through LAMMPS (the
argon smoke test, test_protocol_export)."""
from __future__ import annotations

import numpy as np
import pytest

from molforge.core import properties as props
from molforge.core.protocol import export as ex
from molforge.core.protocol.properties import ELASTIC_STATES, ElasticConstants, ShapeMemory, Tensile, elastic_tag

ATM = 0.101325          # MPa


def _tensile_file(path, E=3.0, nu=0.40, yield_strain=0.06, rate=1.0, noise=2.0, seed=1):
    """σ = E ε up to the yield, then a drop and a plateau; the sides contract with ν."""
    rng = np.random.default_rng(seed)
    e = np.arange(1, 1501) * rate * 1e-4                       # 1 ps steps at `rate` /ns
    s = np.where(e < yield_strain, E * 1000 * e, E * 1000 * yield_strain - 400 * (e - yield_strain))
    s = s + rng.normal(0, noise, len(e))
    lx = 40.0 * (1 + e)
    lat = 40.0 * (1 + e) ** (-nu)
    rows = np.column_stack([np.arange(len(e)) * 1000, e, -s / ATM, np.zeros_like(e), np.zeros_like(e), lx, lat, lat])
    np.savetxt(path, rows)


def test_the_tensile_analysis_finds_the_modulus_poissons_ratio_and_the_yield(tmp_path):
    m = props.module("tensile")
    _tensile_file(tmp_path / "tensile_x.dat")
    run = {**Tensile().values(), "rate": 1.0}
    r = m.analyse(tmp_path, {"id": "tensile", "job": "tensile", "settings": run})
    assert r["E_GPa"][0] == pytest.approx(3.0, rel=0.02) and r["poisson"] == pytest.approx(0.40, abs=0.005)
    assert r["yield"]["strain"] == pytest.approx(0.06, abs=0.006) and r["yield"]["stress_MPa"] == pytest.approx(180, rel=0.05)
    assert r["rate_per_s"] == pytest.approx(1e9)
    rubber = tmp_path / "rubber"
    rubber.mkdir()
    _tensile_file(rubber / "tensile_x.dat", yield_strain=10.0)        # only rises: no yield
    r2 = m.analyse(rubber, {"id": "tensile", "job": "tensile", "settings": run})
    assert r2["yield"] is None and r2["peak"]["at_end"]
    g = m.summary(None, [r | {"replica": 1}, r2 | {"replica": 2}])
    assert g["labels"]["strain_rate_per_s"] == pytest.approx(1e9) and "sides at P" in g["labels"]["axis"]
    assert next(c for c in g["checks"] if c["name"] == "yield")["text"].startswith("a first stress maximum in 1 of 2")
    lines = m.report(g)
    assert any(ln.startswith("Young's modulus E: ") and ln.endswith("GPa") for ln in lines)
    assert len(m.series(r)["curves"]) == 3


def _elastic_files(folder, C, strain=0.01, noise=0.0, seed=2, minimise=False, offset=0.0):
    """``offset``: each state's stress shifted at random (GPa), as slow fluctuations a block SE does not see."""
    rng = np.random.default_rng(seed)
    for comp, sign in ELASTIC_STATES:
        eps = np.zeros(6)
        eps[comp - 1] = sign * strain
        sig = C @ eps + rng.normal(0, offset, 6)                            # GPa, Voigt order
        lmp = -np.array([sig[0], sig[1], sig[2], sig[5], sig[4], sig[3]]) / 1.01325e-4   # pxx pyy pzz pxy pxz pyz
        if minimise:
            rows = lmp[None, :]
        else:
            rows = lmp[None, :] + rng.normal(0, noise, (200, 6))
        steps = np.arange(len(rows))[:, None] * 100
        np.savetxt(folder / f"elastic_{elastic_tag(comp, sign)}.dat", np.hstack([steps, rows]))


def _isotropic(K, G):
    lam = K - 2 * G / 3
    C = np.zeros((6, 6))
    C[:3, :3] = lam
    C[np.arange(3), np.arange(3)] = lam + 2 * G
    C[np.arange(3, 6), np.arange(3, 6)] = G
    return C


def test_the_elastic_constants_of_an_isotropic_solid_come_back(tmp_path):
    m = props.module("elastic_constants")
    C = _isotropic(5.0, 1.5)
    _elastic_files(tmp_path, C, noise=50.0)
    run = {**ElasticConstants().values()}
    r = m.analyse(tmp_path, {"id": "elastic_constants", "job": "elastic", "settings": run})
    assert np.allclose(r["C_GPa"], C, atol=0.05)
    assert r["K_hill"] == pytest.approx(5.0, abs=0.03) and r["G_hill"] == pytest.approx(1.5, abs=0.03)
    assert r["K_voigt"] == pytest.approx(r["K_reuss"], abs=0.03)                  # isotropic: the bounds meet
    assert r["E_hill"] == pytest.approx(9 * 5 * 1.5 / (15 + 1.5), abs=0.05)
    assert r["conditions"] == "300 K, stress time-averaged" and not r["zero_K"]
    g = m.summary(None, [r | {"replica": 1}])
    assert [c["name"] for c in g["checks"]] == ["mechanical stability", "symmetry", "isotropy null test", "conditions"]
    assert all(c["outcome"] == "pass" for c in g["checks"][:3])
    zero = tmp_path / "zero"
    zero.mkdir()
    _elastic_files(zero, C, minimise=True)
    z = m.analyse(zero, {"id": "elastic_constants", "job": "elastic", "settings": {**run, "minimise": 1}})
    assert z["conditions"] == "0 K, minimised"                                     # user rule: labelled
    gz = m.summary(None, [z | {"replica": 1}])
    assert gz["labels"]["conditions"] == "0 K, minimised" and gz["labels"]["T_K"] is None
    assert "labelled so" in gz["checks"][3]["text"]
    assert m.noise_run({**run, "minimise": 1}) is None
    bad = _isotropic(5.0, 1.5)
    bad[0, 1] += 2.0                                                               # not symmetric
    asym = tmp_path / "asym"
    asym.mkdir()
    _elastic_files(asym, bad, noise=10.0)
    a = m.summary(None, [m.analyse(asym, {"id": "elastic_constants", "job": "elastic", "settings": run})
                         | {"replica": 1}])
    assert a["checks"][1]["outcome"] == "warning" and "C12/C21" in a["checks"][1]["text"]
    slow = tmp_path / "slow"
    slow.mkdir()
    _elastic_files(slow, C, noise=50.0, offset=0.03)                    # 30 MPa between states: 2 GPa in C
    s_ = m.summary(None, [m.analyse(slow, {"id": "elastic_constants", "job": "elastic", "settings": run})
                          | {"replica": 1}])
    null = next(c for c in s_["checks"] if c["name"] == "isotropy null test")
    assert null["outcome"] == "warning" and "the block SEs are too small" in null["text"]


def _cycle_file(path, eps_m=0.3, eps_u=0.27, eps_p=0.03, seed=3):
    rng = np.random.default_rng(seed)
    rows, step = [], 0
    for ph, n, target in ((2, 300, None), (3, 200, eps_m), (4, 300, eps_m), (5, 200, eps_u), (6, 300, None),
                          (7, 500, eps_p)):
        for k in range(n):
            step += 1000
            eps = eps_m * (k + 1) / n if ph == 2 else (target if target is not None else eps_u + (eps_p - eps_u) * k / n)
            rows.append([step, ph, eps + (rng.normal(0, 0.002) if ph in (5, 7) else 0.0), 600.0,
                         -50.0 / ATM * (1 - 0.5 * (k / n)) if ph == 3 else 0.0, 0, 0, 40, 38, 38])
    rows.insert(300, [step, 2.5, eps_m, 600, 0, 0, 0, 40, 38, 38])               # a row spanning two phases
    np.savetxt(path, np.array(rows))


def test_the_shape_memory_cycle_gives_fixity_recovery_and_the_exchange_contrast(tmp_path):
    m = props.module("shape_memory")
    run = ShapeMemory().values()
    res = []
    for rep in (1, 2, 3):
        for job, eu, ep in (("off", 0.27, 0.03), ("on", 0.29, 0.12)):
            d = tmp_path / f"{job}{rep}"
            d.mkdir()
            _cycle_file(d / f"sm_{job}.dat", eps_u=eu, eps_p=ep, seed=rep * 10 + len(job))
            res.append(m.analyse(d, {"id": "shape_memory", "job": job, "settings": run}) | {"replica": rep})
    off = res[0]
    assert off["Rf"][0] == pytest.approx(0.9, abs=0.01) and off["Rr"][0] == pytest.approx(0.9, abs=0.01)
    assert off["sigma_hold_MPa"][0] == pytest.approx(50.0, rel=0.1) and off["sigma_hold_MPa"][1] < 30
    g = m.summary(None, res)
    assert g["Rf_on"][0] == pytest.approx(0.967, abs=0.01) and g["Rr_on"][0] == pytest.approx(0.6, abs=0.01)
    c = {x["name"]: x for x in g["checks"]}
    assert c["exchange on against off: R_r"]["outcome"] == "differs"
    assert c["exchange on against off: R_f"]["outcome"] == "differs"
    assert "Berendsen" in c["barostat"]["text"]
    assert g["labels"]["T_high_K"] == 600 and g["labels"]["programmed_strain"] == pytest.approx(0.3)
    assert [cv["name"] for cv in m.series(off)["curves"]][:3] == ["deform", "hold", "cool under load"]


def test_the_shape_memory_cycle_needs_tg_either_side():
    v = ShapeMemory().values()
    with pytest.raises(ex.ExportRefused, match="needs the system's Tg"):
        ex.check_tg(ShapeMemory(), v, None, False)
    assert not ex.check_tg(ShapeMemory(), v, (450.0, "Tg scan"), False)["confirmed_below"]
    with pytest.raises(ex.BelowTg, match="T_low 300 K is more than Tg - 50 K"):
        ex.check_tg(ShapeMemory(), v, (330.0, "Tg scan"), False)
    rec = ex.check_tg(ShapeMemory(), v, (580.0, "Tg scan"), True)
    assert rec["confirmed_below"] and "T_high 600 K is less than Tg + 50 K" in rec["text"]
    assert ex.check_tg(Tensile(), Tensile().values(), None, False) is None          # no gate: any temperature


def test_the_mechanics_protocols_jobs_and_their_cost():
    from molforge.core.protocol.script import Settings
    st = Settings(styles=["units           real", "atom_style      full", "pair_style      lj/cut 8.0"],
                  data_file="d.data", params_file="p.params")
    (t,) = Tensile().jobs(st)
    assert t.ns["md"] == pytest.approx(0.05 + 0.3 + 0.15 / 0.2)
    assert "fix             s2_int all npt temp ${s2_T} ${s2_T} ${s2_Tdamp} y" in t.script()
    (e,) = ElasticConstants().jobs(st)
    assert len([s for s in e.protocol.stages() if s.kind == "strain_state"]) == 12
    assert "change_box      all xy delta $(v_s12_d) remap units box" in e.script()
    pppm = Settings(styles=[*st.styles, "kspace_style    pppm 1.0e-4", "kspace_modify   gewald 0.3"], data_file="d.data",
                    params_file="p.params")
    text = ElasticConstants().jobs(pppm)[0].script()                  # LAMMPS: kspace again after triclinic
    k = text.index("change_box      all triclinic")
    assert text[k:].splitlines()[1:3] == ["kspace_style    pppm 1.0e-4", "kspace_modify   gewald 0.3"]
    (z,) = ElasticConstants().jobs(st, minimise=1)
    assert "minimize        1.0e-10" in z.script() and "0 K, minimised" in z.script()
    jobs = ShapeMemory().jobs(st, {"exchange": {"molecules": ["molecule m1 a.mol"], "fix": ["fix rxn all bond/react x"],
                                                "dyn_atom_types": "3"}})
    assert [j.name for j in jobs] == ["off", "on"]
    assert jobs[0].ns["exchange"] == 0 and jobs[1].ns["exchange"] == pytest.approx(0.3 + 1.5)
    assert "fix             s2_int statted_REACT nvt" in jobs[1].script() and "bond/react" in jobs[1].script()
    assert "statted_REACT" not in jobs[0].script() and "press/berendsen" in jobs[0].script()
