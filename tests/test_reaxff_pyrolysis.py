"""ReaxFF thermal degradation (ADR-0052): the protocol, the species analysis, the cost kind."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from molforge.core.properties import module
from molforge.core.properties.reaxff_pyrolysis import atoms_of, hill
from molforge.core.protocol.checkpoint import split_ns
from molforge.core.protocol.properties import PROTOCOLS
from molforge.core.protocol.script import Protocol, Settings

CTX = {"reaxff": True, "units": "real", "atom_style": "charge", "type_elements": "C H O N"}


def _settings():
    return Settings(styles=["units           real", "atom_style      charge", "boundary        p p p"],
                    params_file="system.potential.in")


def test_formulas_parse_in_any_element_order():
    assert atoms_of("C3H6O6N6") == {"C": 3, "H": 6, "O": 6, "N": 6}
    assert hill(atoms_of("OH2")) == "H2O" and hill(atoms_of("OC")) == "CO" and hill(atoms_of("NO2")) == "NO2"
    with pytest.raises(ValueError):
        atoms_of("c3h")


def test_the_protocol_needs_reaxff_and_reads_back():
    P = PROTOCOLS["reaxff_pyrolysis"]()
    with pytest.raises(ValueError, match="ReaxFF"):
        P.jobs(_settings(), {"units": "real"})
    ramp = P.jobs(_settings(), CTX)
    assert [j.name for j in ramp] == ["ramp"] and ramp[0].ns == {"reaxff": pytest.approx(0.38)}
    text = ramp[0].script()
    assert "reaxff/species 5 4 ${s3_species_every} species.out element C H O N" in text
    assert "timestep        ${s3_timestep}" in text and "variable s3_timestep     equal 0.25" in text
    back = Protocol.from_script(text, ctx=dict(CTX))
    assert [b.kind for b in back.blocks] == ["minimize", "npt", "reax_pyrolysis"] and back.to_script() == text
    iso = P.jobs(_settings(), CTX, mode="isothermal", T_iso="2500, 3000")
    assert [j.name for j in iso] == ["T2500", "T3000"]
    assert split_ns(iso[0].protocol) == {"reaxff": pytest.approx(0.61)}
    assert "velocity        all create ${s3_T_end} ${s3_velocity_seed}" in iso[0].script()
    assert iso[0].script() != iso[1].script() and "qtb" not in iso[0].script()
    qtb = P.jobs(_settings(), CTX, mode="isothermal", thermostat="qtb")[0].script()
    assert "fix             s3_qtb all qtb temp ${s3_T_end} damp ${s3_qtb_damp}" in qtb and "all nve" in qtb
    assert Protocol.from_script(qtb, ctx=dict(CTX)).to_script() == qtb
    with pytest.raises(ValueError, match="quantum thermal bath"):
        P.jobs(_settings(), CTX, thermostat="qtb")
    nvt = P.jobs(_settings(), CTX, equil_P=-1.0)[0].script()
    assert "s2_int all nvt" in nvt and "s2_int all npt" not in nvt
    with pytest.raises(ValueError, match="mode"):
        P.jobs(_settings(), CTX, mode="cool")


def test_reaxff_runs_are_their_own_speed_kind():
    from molforge.core.protocol.export import _kind
    from molforge.core.remote.speeds import runs_from_log
    job = PROTOCOLS["reaxff_pyrolysis"]().jobs(_settings(), CTX)[0]
    assert _kind(job) == "reaxff"
    log = ("pair_style      reaxff NULL\nLoop time of 10 on 8 procs for 40000 steps with 5000 atoms\n"
           "Performance: 0.5 ns/day\npair_style lj/cut 10\n"
           "Loop time of 10 on 8 procs for 40000 steps with 5000 atoms\nPerformance: 50 ns/day\n")
    assert [r["kind"] for r in runs_from_log(log)] == ["reaxff", "md"]


def _write_species(path: Path, frames):
    lines = []
    for step, counts in frames:
        names = list(counts)
        lines.append("#  Timestep    No_Moles    No_Specs " + " ".join(names))
        lines.append(f"{step} {sum(counts.values())} {len(names)} " + " ".join(str(counts[n]) for n in names))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _li_frames(k_per_ps: float, steps: list[int], tm_ps: float = 40.0, dt=0.25):
    """Li's two stages, mass conserved: 100 C10H20 (residual: 10 carbons), 60 % of them splitting into two C5H10
    (gas: fewer than 6 carbons) at first order, so β = 0.4 + 0.6 e^{-kt}; after t_m, C5H10 combine three at a time
    into C15H30 (polymerisation), so the C4+ species' mean carbon count has its minimum at t_m."""
    frames = []
    for s in steps:
        t = s * dt / 1000.0
        left = int(round(100 * (0.4 + 0.6 * math.exp(-k_per_ps * min(t, tm_ps)))))
        five = 2 * (100 - left)
        poly = min(five // 3, int(max(0.0, t - tm_ps) * 0.5))
        frames.append((s, {"C10H20": left, **({"C5H10": five - 3 * poly} if five - 3 * poly else {}),
                           **({"C15H30": poly} if poly else {})}))
    return frames


def test_the_ramp_and_li_kinetics_are_analysed(tmp_path):
    m = module("reaxff_pyrolysis")
    steps = list(range(400, 400 * 200 + 1, 400))                 # 0.1 ps outputs, 20 ps
    frames = [(0, {"C6H12": 200})] + [(s, {**({"C6H12": 200 - s // 400} if s < 80000 else {}),
                                           "C3H6": 2 * min(200, s // 400), **({"H2O": 1} if s >= 4000 else {})})
                                      for s in steps]
    (tmp_path / "ramp").mkdir()
    _write_species(tmp_path / "ramp" / "species.out", frames)
    r = m.analyse(tmp_path / "ramp", {"settings": {"T_end": 2300.0, "rate": 100.0}, "job": "ramp"})
    assert r["first_products"][0]["formula"] == "H2O" and r["T_beta50_K"] == pytest.approx(300 + 100 * 10.0, abs=15)
    assert r["classes"]["C3"][-1] == 400 and r["classes"]["inorganic"][-1] == 1

    k = 0.1
    steps = list(range(400, 400 * 1000 + 1, 400))               # 100 ps
    res = []
    for T, kk in ((1800.0, k), (2000.0, 2 * k)):
        for rep in (1, 2):
            d = tmp_path / f"T{T:.0f}_{rep}"
            d.mkdir()
            _write_species(d / "species.out", _li_frames(kk, steps))
            r = m.analyse(d, {"settings": {"iso_ps": 100.0}, "job": f"T{T:.0f}"})
            r["replica"] = rep
            res.append(r)
    assert res[0]["t_m_reached"] and res[0]["t_m_ps"] == pytest.approx(40.0, abs=3.0)
    assert res[0]["k_per_ps"] == pytest.approx(k, rel=0.05)
    g = m.summary(None, [*res])
    rows = {row["T"]: row for row in g["per_T"]}
    assert rows[1800.0]["k_per_ps"] == pytest.approx(k, rel=0.05) and rows[2000.0]["k_per_ps"] == pytest.approx(2 * k, rel=0.05)
    assert rows[1800.0]["beta_t_m"] == pytest.approx(0.4 + 0.6 * math.exp(-4.0), abs=0.01)
    expect = 8.314462618e-3 * math.log(2.0) / (1 / 1800.0 - 1 / 2000.0)
    assert g["arrhenius"]["Ea_kJ_mol"] == pytest.approx(expect, rel=0.05)
    assert any(v["name"].startswith("Ea, first stage") for v in g["values"])
    short = m.summary(None, [m.analyse(tmp_path / "T1800_1", {"settings": {"iso_ps": 100.0}, "job": "T1800"},
                                       {"tm_smooth_points": 1})])
    assert short["per_T"][0]["t_m_reached"]


def test_t_m_not_reached_uses_the_end():
    from molforge.core.properties.reaxff_pyrolysis import first_stage_end
    t = np.linspace(0, 100, 1001)
    tm, reached = first_stage_end(t, 100 - 0.5 * t, 21)
    assert not reached and tm == 100.0


@pytest.mark.lammps
def test_rdx_degrades_in_lammps(tmp_path, monkeypatch):
    """LAMMPS's own RDX example with its ReaxFF set: the protocol runs, and the first products include NO2 (N-NO2
    bond scission, RDX's known first step)."""
    from molforge.core import potentials, tools
    from molforge.core.ff import plugins
    from molforge.core.ff.plugins.mlip import local_build, write_lammps
    from molforge.core.io.lammps_data import read_data
    from molforge.core.workflow import protocol_ctx
    from tests.test_potentials import _lammps_root
    monkeypatch.setenv("MOLFORGE_HOME", str(tmp_path / "home"))
    E = _lammps_root() / "Examples" / "reaxff"
    if not (E / "data.rdx").is_file():
        pytest.skip("this LAMMPS install has no reaxff example")
    pot = potentials.library.add([E / "ffield.reax", E / "control.reax_c.rdx"], "reaxff")
    s = read_data(E / "data.rdx")
    plugins.get("potential").assign(s, pot)
    run = tmp_path / "run"
    f = write_lammps(s, pot, run, build=local_build())
    ctx = protocol_ctx(s)
    st = Settings(styles=f["header"][:3], data_file="data.system", params_file="potential.in")
    job = PROTOCOLS["reaxff_pyrolysis"]().jobs(st, ctx, T_end=3500.0, rate=1000.0, equil_ps=0.25,
                                                species_ps=0.025)[0]
    (run / "in.pyro").write_text(job.script(), encoding="utf-8")
    tools.run([tools.lammps().require(), "-in", "in.pyro", "-log", "log.lammps", "-screen", "none"], cwd=run,
              timeout=1800)
    r = module("reaxff_pyrolysis").analyse(run, {"settings": {"T_end": 3500.0, "rate": 1000.0}, "job": "ramp"})
    assert r["outputs"] == 128 and "NO2" in {p["formula"] for p in r["first_products"]}
    assert "note" in r and np.isnan(r["beta"][0])           # one small molecule: no residual mass


def test_the_speed_pilot_holds_as_the_degradation_runs():
    from molforge.core.protocol.export import pilot_temperature
    from molforge.core.protocol.properties import Pilot
    P = PROTOCOLS["reaxff_pyrolysis"]()
    assert pilot_temperature(P, P.values(mode="isothermal")) == 2100.0
    assert pilot_temperature(P, P.values()) == 3000.0
    (job,) = Pilot().jobs(_settings(), CTX, T=2100.0, qtb=1)
    text = job.script()
    assert [b.kind for b in job.protocol.blocks] == ["minimize", "reax_pyrolysis"]
    assert job.ns == {"reaxff": pytest.approx(0.006)} and "all qtb temp" in text and "heat" not in text
    assert Protocol.from_script(text, ctx=dict(CTX)).to_script() == text
    assert "all qtb" not in Pilot().jobs(_settings(), CTX, T=2100.0)[0].script()


def test_a_bare_run_folder_is_read_from_its_own_stage(tmp_path):
    from molforge.core.properties.reaxff_pyrolysis import first_stage_end, stage_settings
    (tmp_path / "in.protocol").write_text(
        "variable s3_T_start      equal 300.0\nvariable s3_T_end        equal 2100.0\n"
        "variable s3_ramp_ps      equal 0.0\nvariable s3_hold_ps      equal 500.0\n"
        "variable s3_timestep     equal 0.25\nvariable s3_thermostat   equal 1\n"
        "fix             s3_spec all reaxff/species 5 4 ${s3_species_every} species.out element C H O N\n",
        encoding="utf-8")
    assert stage_settings(tmp_path) == {"T_start": 300.0, "T_end": 2100.0, "ramp_ps": 0.0, "hold_ps": 500.0,
                                        "timestep": 0.25, "thermostat": "qtb"}
    t = np.arange(100.0)
    assert first_stage_end(t, 50.0 + t, 5) == (99.0, False)          # rising from the start: no first stage
    assert first_stage_end(t[:8], 50.0 - t[:8], 5) == (7.0, False)   # too few outputs to place it
    assert first_stage_end(t, (t - 40.0) ** 2, 5)[1]


def test_a_bundle_carries_the_files_its_potential_include_names(tmp_path):
    """The ffield beside a potential include goes into the bundle (the 2026-12-23 pilots ran without it on the cluster;
    the smoke test had found LAMMPS's own copy through LAMMPS_POTENTIALS)."""
    from molforge.core.ff.plugins.mlip import with_include_files
    from molforge.core.project import Project
    from molforge.core.remote import bundle as rb
    from molforge.core.remote.scheduler import Resources
    from tests.test_bundle import _profile
    proj = Project.create(tmp_path / "p", git=False)
    ff = proj.path("forcefield")
    (ff / "ffield.reax.rdx").write_text("ffield\n")
    inc = ff / "network.potential.in"
    inc.write_text("# Potential: rdx (ReaxFF), sha256 0\n# File: ffield.reax.rdx sha256 0\n"
                   "pair_style      reaxff NULL\npair_coeff      * * ffield.reax.rdx C H O N\n")
    data = proj.path("system", "data.network")
    data.write_text("data\n")
    proto = proj.path("protocol", "in.network")
    proto.write_text("include network.potential.in\n")
    files = {"data.network": data, "network.potential.in": inc, "in.protocol": proto}
    assert set(with_include_files(files)) == set(files) | {"ffield.reax.rdx"}
    b = rb.export(proj, files, _profile(), Resources(account="hpc_alloc_A", ntasks=8, walltime_min=30), "pilot_8cores")
    assert (b.folder / "ffield.reax.rdx").read_text() == "ffield\n"
