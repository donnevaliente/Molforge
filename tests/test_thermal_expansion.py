"""Thermal expansion (ADR-0031 §2; user 2026-12-03): the equilibrium protocol's jobs and its Tg gate, the analysis on
synthetic output with a known α (isotropic and not), and the protocol through LAMMPS on a small argon box."""
from __future__ import annotations

import math

import numpy as np
import pytest

from molforge.core import properties as props
from molforge.core.protocol import export as ex
from molforge.core.protocol.properties import ThermalExpansion
from molforge.core.protocol.property_stages import EXPANSION_FILE
from molforge.core.protocol.script import Settings

ST = Settings(styles=["units           real", "atom_style      full", "pair_style      lj/cut 8.0"],
              data_file="d.data", params_file="p.params")


def _files(folder, alphas=(60e-6, 60e-6, 60e-6), temps=(250.0, 280.0, 310.0, 340.0, 370.0), noise=2e-5, seed=1):
    """One expansion_<k>.dat per temperature: lengths L0·exp(α_a (T − T0)) with relative noise ``noise`` per
    sample, 500 samples of 1 ps."""
    rng = np.random.default_rng(seed)
    folder.mkdir(parents=True, exist_ok=True)
    L0 = np.array([30.0, 31.0, 32.0])
    for k, T in enumerate(temps):
        L = L0 * np.exp(np.array(alphas) * (T - temps[0]))
        n = 500
        lx, ly, lz = (L[i] * (1 + rng.normal(0, noise, n)) for i in range(3))
        steps = (np.arange(n) + 1) * 1000.0 + k * 1e6
        np.savetxt(folder / EXPANSION_FILE.format(k=k),
                   np.column_stack([steps, np.full(n, T), lx * ly * lz, lx, ly, lz]))
    return {**ThermalExpansion().values(), "Tg": 400.0}


def test_the_analysis_gives_alpha_back_and_checks_isotropy(tmp_path):
    m = props.module("thermal_expansion")
    res = [m.analyse(tmp_path / f"r{s}", {"id": "thermal_expansion", "job": "expansion",
                                         "settings": _files(tmp_path / f"r{s}", seed=s)}) for s in (1, 2, 3)]
    r = res[0]
    assert r["T_range_K"] == [250.0, 370.0]
    assert r["alpha_V_per_K"] == pytest.approx(180e-6, rel=0.02)
    assert r["alpha_L_ppm_K"] == pytest.approx(60.0, rel=0.02)
    g = m.summary(None, res)
    vals = {v["name"]: v for v in m.values(g)}
    assert vals["α_L (α_V / 3)"]["value"] == pytest.approx(60.0, rel=0.02)
    assert {c["name"]: c["outcome"] for c in m.checks(g)}["isotropy"] == "pass"
    assert "equilibrium NPT at 5 temperatures, 250–370 K, heating" in "\n".join(m.report(g))
    # an anisotropic network: z expands twice as fast as x and y
    an = m.analyse(tmp_path / "an", {"id": "thermal_expansion", "job": "expansion",
                                     "settings": _files(tmp_path / "an", alphas=(40e-6, 40e-6, 80e-6))})
    assert an["alpha_axes_ppm_K"]["z"] == pytest.approx(80.0, rel=0.03)
    assert an["alpha_L_ppm_K"] == pytest.approx(an["alpha_V_per_K"] / 3 * 1e6)       # α_V / 3, not the axes' mean
    ga = m.summary(None, [an])
    iso = next(c for c in m.checks(ga) if c["name"] == "isotropy")
    assert iso["outcome"] == "warning" and "anisotropic at this size" in iso["text"]
    assert any(c["name"] == "replicas" and "lower bound" in c["text"] for c in m.checks(ga))


def test_the_protocol_needs_tg_and_stays_below_it():
    te = ThermalExpansion()
    with pytest.raises(KeyError, match="needs the system's Tg"):
        te.jobs(ST)
    v = ex.with_tg(te, te.values(), (420.0, "Tg scan g1"))
    assert v["Tg"] == 420.0 and ex.with_tg(te, {**te.values(), "Tg": 380.0}, (420.0, "x"))["Tg"] == 380.0
    (j,) = te.jobs(ST, **v)
    s = j.script()
    assert "thermal expansion, 270 -> 390 K in 5 temperatures (anisotropic NPT)" in s
    assert s.count("all npt temp") == 5 and "temp 270.0 270.0 ${s1_Tdamp} aniso" in s
    assert "file expansion_4.dat" in s and j.ns["md"] == pytest.approx(5 * 0.7)
    with pytest.raises(KeyError, match="runs on a bulk box"):
        te.jobs(ST, {"barostat": "z"}, **v)
    with pytest.raises(ex.ExportRefused, match="needs the system's Tg"):
        ex.check_tg(te, te.values(), None, False)
    assert not ex.check_tg(te, v, (420.0, "Tg scan g1"), False)["confirmed_below"]
    with pytest.raises(ex.BelowTg, match="T_high 400 K is above Tg − 30 K = 390 K"):
        ex.check_tg(te, {**v, "T_high": 400.0}, (420.0, "Tg scan g1"), False)
    assert ex.check_tg(te, {**v, "T_high": 400.0}, (420.0, "Tg scan g1"), True)["confirmed_below"]


def test_the_feasibility_reads_the_box_length_noise(tmp_path):
    from molforge.core.properties import feasibility as fz
    m = props.module("thermal_expansion")
    run = {**ThermalExpansion().values(), "Tg": 400.0}
    assert m.noise_run(run) == (310.0, 1)
    sx = fz.Noise("strain along x", "", 1e-3, 1.0, 100.0, 1000, 310.0, "test")
    (v,) = m.feasibility(None, run, 3, 1000, {"strain_x": sx})
    se_pt = 1e-3 * math.sqrt(2 * 1.0 / 500.0)
    T = np.linspace(250.0, 370.0, 5)
    assert v["se_thermal_per_replica"] == pytest.approx(se_pt / math.sqrt(((T - T.mean()) ** 2).sum()) / math.sqrt(3) * 1e6,
                                                        rel=1e-6)


@pytest.mark.slow
@pytest.mark.lammps
def test_the_protocol_runs_in_lammps_on_a_small_box(tmp_path):
    """125 argon-like atoms in real units, three temperatures, a few ps each."""
    from molforge.core.protocol import smoke as sm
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
    (j,) = ThermalExpansion().jobs(st, {"barostat": "iso"}, T_low=20.0, T_high=40.0, n_T=3, equil_ps=2.0, avg_ps=4.0)
    out = tmp_path / "run"
    assert sm.run_smoke(j.name, j.protocol, files, out, threads=2, f=1.0)["passed"]
    for k in range(3):
        d = np.loadtxt(out / EXPANSION_FILE.format(k=k), ndmin=2)
        assert d.shape[1] == 6 and np.allclose(d[:, 2], d[:, 3] * d[:, 4] * d[:, 5], rtol=0.05)   # means of a product


def test_the_speed_pilot_runs_at_the_top_of_the_range_not_at_0_K():
    """T_high 0 means Tg − 30 K: the pilot (Property panel, Export Pilot) must not read it as 0 K."""
    te = ThermalExpansion()
    v = ex.with_tg(te, te.values(), (420.0, "Tg scan g1"))
    assert ex.pilot_temperature(te, v) == 390.0
    assert ex.pilot_temperature(te, {**v, "T_high": 350.0}) == 350.0
    assert ex.pilot_temperature(te, te.values()) == 600.0                 # no Tg yet: the default
    from molforge.core.protocol.properties import SelfDiffusion
    assert ex.pilot_temperature(SelfDiffusion(), SelfDiffusion().values()) == 298.15


def test_the_report_rounds_the_floats_of_its_labels():
    """2026-12-05 (Chapter 13 pictures): the labels line showed T_range_K [236.08697829716198, 356.086978297162]."""
    from molforge.core import properties as props
    m = props.module("thermal_expansion")
    lines = m.report({"checks": [], "values": [], "labels": {"T_range_K": [236.08697829716198, 356.086978297162],
                                                              "replicas": 1, "barostat": "isotropic"}})
    assert lines == ["T_range_K [236.087, 356.087]; replicas 1; barostat isotropic"]


def test_the_plotted_line_is_the_fit_not_a_line_through_the_first_point(tmp_path):
    """A first point far off the line (a glass still settling at T_low) must not drag the drawn line with it."""
    m = props.module("thermal_expansion")
    f = tmp_path / "r"
    run = _files(f, noise=2e-5)
    first = np.loadtxt(f / EXPANSION_FILE.format(k=0))
    first[:, 2] *= 1.006                                    # the first temperature's volume 0.6 % high
    np.savetxt(f / EXPANSION_FILE.format(k=0), first)
    r = m.analyse(f, {"id": "thermal_expansion", "job": "expansion", "settings": run})
    line = next(c for c in m.series(r)["curves"] if c["style"] == "fit")
    T = np.array([p["T"] for p in r["points"]])
    v = np.array([p["vol"][0] for p in r["points"]]) / r["points"][0]["vol"][0]
    resid_last = v[-1] - line["y"][1]
    assert line["y"][0] < 0.999                             # below the displaced first point, not through it
    assert abs(resid_last) < 0.004                          # near the points the fit follows
    assert line["x"] == [T[0], T[-1]]
    old = {**r, "fits": {**r["fits"], "vol": {k: v for k, v in r["fits"]["vol"].items() if k != "ln_y0"}}}
    assert next(c for c in m.series(old)["curves"] if c["style"] == "fit")["y"] == pytest.approx(line["y"])


def test_a_volume_still_settling_in_its_window_is_flagged(tmp_path):
    m = props.module("thermal_expansion")
    f = tmp_path / "r"
    run = _files(f, noise=2e-5)
    d = np.loadtxt(f / EXPANSION_FILE.format(k=0))
    d[:, 2] *= np.linspace(1.004, 1.0, len(d))              # the first temperature's volume shrinks through its window
    np.savetxt(f / EXPANSION_FILE.format(k=0), d)
    r = m.analyse(f, {"id": "thermal_expansion", "job": "expansion", "settings": run})
    assert r["points"][0]["vol_halves"][0] < 0
    st = next(c for c in m.checks(m.summary(None, [r])) if c["name"] == "settling")
    assert st["outcome"] == "warning" and "replica 1 at 250 K" in st["text"]
    calm = m.analyse(tmp_path / "c", {"id": "thermal_expansion", "job": "expansion",
                                      "settings": _files(tmp_path / "c", noise=2e-5)})
    assert next(c for c in m.checks(m.summary(None, [calm])) if c["name"] == "settling")["outcome"] == "pass"


def test_the_feasibility_does_not_average_one_length_three_times():
    """With an isotropic barostat lx = ly = lz: the box-length noise is one quantity, not three independent ones."""
    from molforge.core.properties.feasibility import Noise
    m = props.module("thermal_expansion")
    nz = {"strain_x": Noise("strain_x", "", 1e-3, 5.0, 100.0, 1000, 300.0, "test")}
    base = {**ThermalExpansion().values(), "Tg": 400.0, "avg_ps": 500.0}
    se = {a: m.feasibility(None, {**base, "aniso": a}, 3, 1000, nz)[0]["se_thermal_per_replica"] for a in (0, 1)}
    assert se[0] == pytest.approx(se[1] * math.sqrt(3.0))
