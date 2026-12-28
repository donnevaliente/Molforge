"""Thermal conductivity, dielectric constant and surface tension (ADR-0034; user 2026-12-05)."""
from __future__ import annotations

import math

import numpy as np
import pytest

from molforge.core import properties as props
from molforge.core.properties import dielectric as dl
from molforge.core.properties import surface_tension as sf
from molforge.core.properties import thermal_conductivity as tc
from molforge.core.protocol import smoke
from molforge.core.protocol.properties import DielectricConstant, SurfaceTension, ThermalConductivity
from molforge.core.protocol.script import Protocol, Settings

ST = Settings(styles=["units           real", "atom_style      full", "pair_style      lj/cut/coul/long 10.0",
                      "pair_modify     mix arithmetic tail yes", "kspace_style    pppm 1.0e-4"])
KB = 1.380649e-23


# --------------------------------------------------------------------------- protocols
def test_thermal_conductivity_runs_rnemd_by_default_and_green_kubo_only_for_liquids():
    (j,) = ThermalConductivity().jobs(ST)
    text = j.script()
    assert j.name == "rnemd" and "thermal/conductivity" in text and "replicate       1 1" in text
    assert "rnemd_profile.dat" in text and "rnemd_energy.dat" in text and "MOLFORGE_RNEMD_BOX" in text
    assert Protocol.from_script(text).to_script() == text
    (g,) = ThermalConductivity().jobs(ST, route="green_kubo")
    gt = g.script()
    assert "centroid/stress/atom" in gt and "heat/flux" in gt and "heatflux.dat" in gt and "all nve" in gt
    assert Protocol.from_script(gt).to_script() == gt
    with pytest.raises(KeyError, match="liquids"):
        ThermalConductivity().jobs(ST, {"network": True}, route="green_kubo")
    assert "bond/periodic" not in text                                       # a liquid: plain replicate
    # a network's bonds wrap the box, so its long box is built by minimum-image bonds (epoxy, 2026-12-07)
    (n,) = ThermalConductivity().jobs(ST, {"network": True})
    nt = n.script()
    assert "replicate       1 1 ${s4_n_z} bond/periodic" in nt and Protocol.from_script(nt).to_script() == nt
    with pytest.raises(ValueError, match="route"):
        ThermalConductivity().jobs(ST, route="nemd")


def test_the_dielectric_constant_refuses_a_glass_unless_asked_and_writes_the_dipole():
    (j,) = DielectricConstant().jobs(ST)
    text = j.script()
    assert "compute         s4_dip all dipole" in text and "dipole.dat" in text and "ave/time 10 1 10" in text
    assert "all nve" not in text
    with pytest.raises(KeyError, match="Tg"):
        DielectricConstant().jobs(ST, {"network": True})
    assert DielectricConstant().jobs(ST, {"network": True}, T=450.0, Tg=420.0)
    assert DielectricConstant().jobs(ST, {"network": True}, allow_glass=1)


def test_the_surface_tension_slab_switches_to_pppm_disp_and_refuses_networks():
    (j,) = SurfaceTension().jobs(ST)
    text = j.script()
    assert "pair_style      lj/long/coul/long long long 10.0" in text and "pppm/disp" in text
    # LAMMPS's Howto_dispersion values for real units; disp/auto is "not recommended" (a 2 x 2 x 2 grid, 2026-12-06)
    assert "kspace_modify   force/disp/real 0.0001 force/disp/kspace 0.002" in text and "disp/auto" not in text
    assert "pair_modify     mix arithmetic" in text and "change_box      all z final" in text
    assert text.index("change_box      all z final") < text.index("set             group all z v_s4_z")
    assert Protocol.from_script(text).to_script() == text
    (c,) = SurfaceTension().jobs(ST, pppm_disp=0)
    assert "tail no" in c.script() and "pppm/disp" not in c.script()
    with pytest.raises(KeyError, match="network"):
        SurfaceTension().jobs(ST, {"network": True})
    plain = Settings(styles=["units           real", "atom_style      full", "pair_style      lj/cut 8.0"])
    with pytest.raises(ValueError, match="lj/cut/coul/long"):
        SurfaceTension().jobs(plain)[0].script()


@pytest.mark.parametrize("proto,given", [(ThermalConductivity, {}), (ThermalConductivity, {"route": "green_kubo"}),
                                         (DielectricConstant, {}), (SurfaceTension, {})])
def test_the_smoke_test_shrinks_every_new_stage(proto, given):
    (j,) = proto().jobs(ST, **given)
    q = smoke.scaled(j.protocol)
    text = q.to_script()
    assert text
    outs = smoke.expected_outputs(q)
    assert any(o.endswith(".dat") for o in outs) and any(o.endswith("_end.data") for o in outs)
    last = q.stages()[-1]
    if last.kind == "rnemd_produce":
        assert float(last.params["block_ps"]) == 0.1 and int(last.params["swap_every"]) == 10


# --------------------------------------------------------------------------- rNEMD analysis
def _write_rnemd(folder, rate=1e-3, dT=20.0, lz=90.0, nb=20, steady=1000, n_frames=9, every=1000):
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "log.lammps").write_text(f"MOLFORGE_RNEMD_BOX 30.0 30.0 {lz}\n", encoding="utf-8")
    z = (np.arange(nb) + 0.5) / nb
    k = np.arange(nb)
    T = np.where(k <= nb // 2, 300 - dT / 2 + dT * k / (nb // 2), 300 - dT / 2 + dT * (nb - k) / (nb // 2))
    lines = ["# header", "# header", "# header"]
    elines = ["# header", "# step energy"]
    for f in range(n_frames):
        s = steady + f * every
        lines.append(f"{s} {nb} {nb * 50}")
        lines += [f"  {i + 1} {z[i]:.6f} 50 {T[i]:.6f}" for i in range(nb)]
        elines.append(f"{s} {rate * s:.10g}")
    (folder / tc.RNEMD_PROFILE).write_text("\n".join(lines) + "\n", encoding="utf-8")
    (folder / tc.RNEMD_ENERGY).write_text("\n".join(elines) + "\n", encoding="utf-8")


def test_rnemd_gives_flux_over_gradient_and_checks_the_temperature_difference(tmp_path):
    _write_rnemd(tmp_path / "a")
    m = props.module("thermal_conductivity")
    run = {**ThermalConductivity().values(), "steady_ps": 0.5}
    r = m.analyse(tmp_path / "a", {"id": m.id, "job": "rnemd", "settings": run})
    # independent: J = rate / (2A), gradient 20 K over half the box (45 Å)
    J = 1e-3 * 4184.0 / 6.02214076e23 / 1e-15 / (2 * 30.0 * 30.0 * 1e-20)
    grad = 20.0 / 45.0 * 1e10
    assert r["kappa"] == pytest.approx(J / grad, rel=1e-6)
    assert r["dT_K"] == pytest.approx(20.0) and r["asymmetry"] < 1e-9 and not r["problems"]
    _write_rnemd(tmp_path / "b", dT=3.0)
    rb = m.analyse(tmp_path / "b", {"id": m.id, "job": "rnemd", "settings": run})
    assert any("raise the swap rate" in p for p in rb["problems"])
    g = m.summary(None, [r, rb])
    assert {c["name"]: c["outcome"] for c in g["checks"]}["ΔT"] == "warning"
    assert g["labels"]["classical"] == "yes" and m.series(r)["curves"]
    assert any("classical" in ln for ln in m.report(g))


def test_rnemd_reads_the_swap_energy_only_on_swap_steps(tmp_path):
    """fix thermal/conductivity updates its energy only every swap_every steps and LAMMPS refuses to read it on any other
    step: the default 1500 does not divide the 100 ps block (100000 steps), and the cluster runs of 2026-12-06 stopped
    at the first block. The energy is now written every first multiple of swap_every at or past one block."""
    (j,) = ThermalConductivity().jobs(ST)
    text = j.script()
    i = next(ln.split()[1] for ln in text.splitlines() if "thermal/conductivity" in ln).removesuffix("_swap")
    assert f"variable        {i}_e_n equal ceil(v_{i}_block_ps_n/v_{i}_swap_every)*v_{i}_swap_every" in text
    assert f"fix             {i}_en all ave/time ${{{i}_e_n}} 1 ${{{i}_e_n}} v_{i}_e" in text
    assert "max(" not in text                                    # a vector function in LAMMPS formulas, not a scalar one
    for block_n, swap in ((100000, 1500), (100000, 200), (100, 15), (100, 1000)):
        n = math.ceil(block_n / swap) * swap
        assert n % swap == 0 and block_n <= n < block_n + swap
    # the analysis fits the energy on its own steps: rows every 1005 steps against the profile's 1000 give the same κ
    _write_rnemd(tmp_path / "a")
    _write_rnemd(tmp_path / "b")
    rows = ["# header", "# step energy"] + [f"{s} {1e-3 * s:.10g}" for s in range(1005, 10000, 1005)]
    (tmp_path / "b" / tc.RNEMD_ENERGY).write_text("\n".join(rows) + "\n", encoding="utf-8")
    m = props.module("thermal_conductivity")
    run = {**ThermalConductivity().values(), "steady_ps": 0.5}
    ra, rb = (m.analyse(tmp_path / x, {"id": m.id, "job": "rnemd", "settings": run}) for x in "ab")
    assert rb["kappa"] == pytest.approx(ra["kappa"], rel=1e-9) and not rb["problems"]


# --------------------------------------------------------------------------- Green–Kubo analysis
def test_green_kubo_recovers_the_integral_of_an_exponential_autocorrelation(tmp_path):
    rng = np.random.default_rng(3)
    n, dt, tau, s = 200_000, 2.0, 100.0, 0.05                     # samples, fs, fs, (kcal/mol)·Å/fs
    a = math.exp(-dt / tau)
    J = np.empty((n, 3))
    J[0] = rng.normal(0, s, 3)
    xi = rng.normal(0, s * math.sqrt(1 - a * a), (n, 3))
    for i in range(1, n):
        J[i] = a * J[i - 1] + xi[i]
    steps = np.arange(n) * 2
    np.savetxt(tmp_path / tc.HEATFLUX_FILE, np.column_stack([steps, J]), header="step jx jy jz")
    V, T = 27000.0, 300.0
    (tmp_path / "log.lammps").write_text(f"MOLFORGE_TRANSPORT_VOLUME {V} A3\n", encoding="utf-8")
    m = props.module("thermal_conductivity")
    run = {**ThermalConductivity().values(), "route": "green_kubo", "T": T}
    r = m.analyse(tmp_path, {"id": m.id, "job": "transport", "settings": run}, {"t_max_ps": 3.0, "gk_cut_ps": 2.0})
    # the LAMMPS manual's conversion (compute heat/flux, real units): kcal2J² / fs2s / A2m / kB / T² / V
    k2j = 4184.0 / 6.02214076e23
    expect = k2j ** 2 / 1e-15 / 1e-10 / KB / T ** 2 / V * s * s * tau
    assert r["kappa"] == pytest.approx(expect, rel=0.2)


# --------------------------------------------------------------------------- dielectric analysis
def _write_dipole(folder, sd, n=50_000, V=27000.0, seed=1):
    folder.mkdir(parents=True, exist_ok=True)
    M = np.random.default_rng(seed).normal(0.0, sd, (n, 3))
    np.savetxt(folder / dl.DIPOLE_FILE, np.column_stack([np.arange(n) * 10, M]))
    (folder / "log.lammps").write_text(f"MOLFORGE_TRANSPORT_VOLUME {V} A3\n", encoding="utf-8")


def test_the_dipole_fluctuations_give_epsilon_and_a_correction_only_with_its_source(tmp_path):
    V, T, sd = 27000.0, 300.0, 10.0
    _write_dipole(tmp_path / "a", sd)
    _write_dipole(tmp_path / "b", sd, seed=2)
    m = props.module("dielectric_constant")
    run = {**DielectricConstant().values(), "T": T}
    res = [m.analyse(tmp_path / x, {"id": m.id, "job": "transport", "settings": run}) for x in "ab"]
    expect = 1 + 3 * sd ** 2 * (1.602176634e-29) ** 2 / (3 * 8.8541878128e-12 * V * 1e-30 * KB * T)
    assert res[0]["epsilon"] == pytest.approx(expect, rel=0.03)
    assert res[0]["running"]["epsilon"][-1] == pytest.approx(res[0]["epsilon"])
    assert not res[0]["problems"] and res[0]["neutral_checked"] is False
    g = m.summary(None, res)
    assert {c["name"]: c["outcome"] for c in g["checks"]}["neutral molecules"] == "not checked"
    with pytest.raises(ValueError, match="source"):
        m.summary(None, res, {"n_refractive": 1.36})
    g2 = m.summary(None, res, {"n_refractive": 1.36, "n_source": "a handbook"})
    assert g2["epsilon_corrected"][0] == pytest.approx(g2["epsilon"][0] + 1.36 ** 2 - 1)
    assert "n² − 1 added" in g2["labels"]["electronic"]


def test_a_box_with_ions_is_refused(tmp_path, monkeypatch):
    _write_dipole(tmp_path, 5.0)
    monkeypatch.setattr(dl, "molecule_charges", lambda folder: np.array([0.0, 1.0, -1.0]))
    m = props.module("dielectric_constant")
    with pytest.raises(ValueError, match="net charge"):
        m.analyse(tmp_path, {"id": m.id, "job": "transport", "settings": DielectricConstant().values()})


# --------------------------------------------------------------------------- surface tension analysis
def _npt_log(rho):
    """An NPT thermo block (volume changing) as LAMMPS writes it, settled at ``rho``."""
    rows = "\n".join(f"{k * 1000} {rho + 0.001 * (-1) ** k:.4f} {50000 + 10 * (-1) ** k}" for k in range(10))
    return f"run 10000\n   Step Density Volume\n{rows}\nLoop time of 1.0 on 1 procs for 10000 steps with 9 atoms\n"


def _write_slab(folder, p0=40.0, lz=150.0, thick=50.0, centre0=20.0, drift=3.0, n_blocks=200, seed=4, npt=None):
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "log.lammps").write_text((_npt_log(npt) if npt else "") + f"MOLFORGE_SLAB_BOX 30.0 30.0 {lz}\n",
                                       encoding="utf-8")
    rng = np.random.default_rng(seed)
    pxx = -p0 + rng.normal(0, 5, n_blocks)
    pyy = -p0 + rng.normal(0, 5, n_blocks)
    pzz = rng.normal(0, 5, n_blocks)
    np.savetxt(folder / sf.SLAB_PRESSURE, np.column_stack([np.arange(1, n_blocks + 1) * 10000, pxx, pyy, pzz]))
    nb = int(lz)
    z = np.arange(nb) + 0.5
    lines = ["# a", "# b", "# c"]
    for f in range(5):
        c = centre0 + drift * f
        d = (z - c + lz / 2) % lz - lz / 2                        # periodic distance from the centre
        rho = 0.001 + (0.8 - 0.001) * 0.5 * (np.tanh((thick / 2 - np.abs(d)) / 2.0) + 1)
        lines.append(f"{(f + 1) * 10000} {nb} {nb * 10}")
        lines += [f"  {i + 1} {z[i]:.3f} 10 {rho[i]:.6f}" for i in range(nb)]
    (folder / sf.SLAB_DENSITY).write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_the_slab_gives_kirkwood_buff_gamma_and_its_profile_checks(tmp_path):
    _write_slab(tmp_path / "a")
    m = props.module("surface_tension")
    run = SurfaceTension().values()
    r = m.analyse(tmp_path / "a", {"id": m.id, "job": "slab", "settings": run})
    assert r["gamma"] == pytest.approx(75.0 * 40.0 * 0.0101325, rel=0.03)
    p = r["profile"]
    assert p["thickness_A"] == pytest.approx(50.0, abs=2.0) and p["bulk_g_cm3"] == pytest.approx(0.8, rel=0.01)
    assert p["vapour_g_cm3"] < 0.01 and all(3.0 < w < 6.0 for w in p["widths_10_90_A"])     # 2·2·atanh(0.8) ≈ 4.4 Å
    assert not r["problems"]
    _write_slab(tmp_path / "thin", thick=30.0, seed=5)
    rt = m.analyse(tmp_path / "thin", {"id": m.id, "job": "slab", "settings": run})
    assert any("thick" in x for x in rt["problems"])
    g = m.summary(None, [r, rt])
    out = {c["name"]: c["outcome"] for c in g["checks"]}
    assert out["thickness"] == "warning" and out["vapour"] == "passed"
    assert g["labels"]["dispersion"] == "pppm/disp" and m.report(g) and m.series(r)["curves"]
    assert out["against NPT"] == "reported" and r["npt_g_cm3"] is None          # no NPT stage in this log


def test_the_slab_middle_is_checked_against_the_npt_density_before_it(tmp_path):
    """2026-12-06: pppm/disp with disp/auto yes chose a 2 x 2 x 2 dispersion grid; the ethanol slab swelled to
    0.732 g/cm3 against 0.780 under NPT and gamma came out low, while every profile check passed."""
    m = props.module("surface_tension")
    run = SurfaceTension().values()
    _write_slab(tmp_path / "ok", npt=0.805)
    _write_slab(tmp_path / "swollen", npt=0.86, seed=6)
    assert sf.npt_density(tmp_path / "ok") == pytest.approx(0.805, abs=0.002)
    ok = m.analyse(tmp_path / "ok", {"id": m.id, "job": "slab", "settings": run})
    bad = m.analyse(tmp_path / "swollen", {"id": m.id, "job": "slab", "settings": run})
    assert not ok["problems"] and any("NPT" in x for x in bad["problems"])
    assert {c["name"]: c["outcome"] for c in m.summary(None, [ok, ok])["checks"]}["against NPT"] == "passed"
    assert {c["name"]: c["outcome"] for c in m.summary(None, [ok, bad])["checks"]}["against NPT"] == "warning"


def test_the_reference_keys_need_their_values_and_sources(tmp_path):
    from molforge.core.protocol import references as refs

    class P:
        def path(self, *a):
            return tmp_path.joinpath(*a)
    with pytest.raises(ValueError, match="source"):
        refs.set(P(), "surface_tension", {"gamma_mN_m": 22.0, "T_K": 298.15})
    refs.set(P(), "thermal_conductivity", {"kappa_W_mK": 0.167, "T_K": 298.15, "source": "test value"})
    assert refs.get(P(), "thermal_conductivity")["kappa_W_mK"] == 0.167


# --------------------------------------------------------------------------- LAMMPS
@pytest.mark.slow
@pytest.mark.lammps
def test_the_three_protocols_run_in_lammps_and_are_analysed(tmp_path):
    """Methanol (Gasteiger), lengths shrunk: each stage runs in this LAMMPS, writes its files, and is analysed."""
    from molforge.core import benchmark as bm
    from molforge.core import workflow as wf
    from molforge.core.build.packmol import PackSpec, pack
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.engine import lammps as engine
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.lammps_data import write_data
    mol = from_smiles("CO", "methanol")
    wf.parametrize(mol, "gasteiger", workdir=tmp_path / "ff")
    box = pack([PackSpec(mol, 60)], density_g_cm3=0.7, seed=5, name="meoh", workdir=tmp_path / "pack").system
    short = {"nvt_ps": 2.0, "min_ns": 0.004, "max_ns": 0.008, "block_ps": 2.0, "tol": 0.5}
    cases = [
        ("thermal_conductivity", ThermalConductivity(), {"vol_ps": 2.0, "nvt_long_ps": 2.0, "steady_ps": 2.0,
                                                         "prod_ns": 0.008, "profile_ps": 1.0, "swap_every": 50,
                                                         "n_z": 2}, "rnemd", None),
        ("thermal_conductivity", ThermalConductivity(), {"route": "green_kubo", "vol_ps": 2.0, "prod_ns": 0.006},
         "transport", {"t_max_ps": 1.0, "gk_cut_ps": 0.5}),
        ("dielectric_constant", DielectricConstant(), {"vol_ps": 2.0, "prod_ns": 0.01}, "transport", None),
        ("surface_tension", SurfaceTension(), {"equil_ps": 2.0, "prod_ns": 0.01, "sample_ps": 0.5}, "slab", None),
    ]
    for n, (pid, proto, extra, job_name, an) in enumerate(cases):
        run = tmp_path / f"{pid}_{n}"
        run.mkdir()
        write_data(box, run / "data.liquid", "full")
        write_params(box, run / "ff.params")
        st = Settings(styles=bm._styles(box), data_file="data.liquid", params_file="ff.params")
        given = {**short, **extra, "seed": 100 + n}
        (job,) = proto.jobs(st, **given)
        assert job.name == job_name
        (run / "in.protocol").write_text(job.script(), encoding="utf-8", newline="\n")
        r = engine.run(run, "in.protocol", accel="cpu", threads=2)
        assert r.returncode == 0 and not r.errors, (pid, r.errors[:3])
        m = props.module(pid)
        res = m.analyse(run, {"id": pid, "job": job_name, "replica": 1, "settings": proto.values(**given)}, an)
        assert np.isfinite(res[{"thermal_conductivity": "kappa", "dielectric_constant": "epsilon",
                                "surface_tension": "gamma"}[pid]])
        if pid == "dielectric_constant":
            assert res["neutral_checked"] is True
        g = m.summary(None, [res], an)
        assert m.report(g)


def test_the_cost_counts_the_long_rnemd_box_and_the_repeated_slab():
    from molforge.core.protocol import checkpoint as ck
    (r,) = ThermalConductivity().jobs(ST)
    w = ck.cost_ns(r.protocol)["md"] - ck.split_ns(r.protocol)["md"]
    assert w == pytest.approx(2 * (0.05 + 1.0 + 2.0))                 # n_z 3: the NVT, the steady part, the average
    (s,) = SurfaceTension().jobs(ST)
    st = s.protocol.stages()[-1]
    assert ck.cost_weight(st, 37.8) == pytest.approx(2 * ck.SLAB_PPPM_DISP_FACTOR)      # 37.8 Å -> 2 copies
    assert ck.cost_weight(st, 50.0) == pytest.approx(ck.SLAB_PPPM_DISP_FACTOR)
    assert "replicate       1 1 ${s4_nz}" in s.script() and "ceil(v_s4_min_thickness/lz)" in s.script()
