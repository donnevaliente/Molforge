"""Gas solubility, diffusion and permeability in a polymer (ADR-0047): inputs, S from Widom frames, D from the MSD
with the diffusive-regime check, P in Barrer."""
from __future__ import annotations

import json
import math

import numpy as np
import pytest

from molforge.core.sorption import polymer_gas as pg
from molforge.core.sorption.sorbates import sorbate

from .test_water_uptake import DATA, PARAMS

PROTOCOL = """units real
bond_style      harmonic
angle_style     harmonic
pair_style      lj/cut/coul/long 10.0
pair_modify     mix arithmetic tail yes
special_bonds   amber
kspace_style    pppm 1.0e-4
read_data       data.x
"""


def _host(tmp_path):
    (tmp_path / "h.data").write_text(DATA)
    (tmp_path / "h.params").write_text(PARAMS)
    (tmp_path / "in.protocol").write_text(PROTOCOL)
    return tmp_path / "h.data", tmp_path / "h.params", tmp_path / "in.protocol"


def test_the_md_input_adds_each_gas_after_the_host_and_makes_only_molecules_rigid(tmp_path):
    data, params, proto = _host(tmp_path)
    gases = [sorbate(k) for k in ("co2", "ch4", "n2")]
    meta = pg.prepare_md(tmp_path / "md", data, params, proto, gases, 11, host="h")
    text = (tmp_path / "md" / "in.gasmd").read_text()
    lines = text.splitlines()
    assert meta["types"] == {"co2": {"CO2_O": 3, "CO2_C": 4}, "ch4": {"CH4": 5}, "n2": {"N2_N": 6, "N2_M": 7}}
    assert meta["mixing"] == "arithmetic"
    assert "read_data host.data extra/atom/types 5 extra/special/per/atom 2 extra/bond/types 1 extra/bond/per/atom 2" in lines
    assert "bond_coeff 2 0.0 1.0   # the gases' bonds: exclusions only (rigid molecules)" in lines
    assert sum(ln.startswith("create_atoms 0 random 10 ") and ln.endswith("overlap 2.2 maxtry 100000")
               for ln in lines) == 3
    assert "variable n_co2 equal count(gas_co2)" in lines                  # 10 molecules x 3 sites, or the job stops
    assert any(ln.startswith('if "${n_co2} < 30" then') and ln.endswith('"quit 3"') for ln in lines)
    hold = lines.index("fix hold gas setforce 0.0 0.0 0.0")                # the polymer relaxes around held gases
    assert lines[hold + 1].startswith("minimize ") and lines[hold + 2] == "unfix hold"
    assert lines.index("fix hcom host ave/time 1000 1 1000 c_hcom[1] c_hcom[2] c_hcom[3] file host_com.txt") > \
        lines.index("reset_timestep 0")
    assert "group rigidgas type 3 4 6 7" in lines and "group free subtract all rigidgas" in lines   # CH4: no body
    assert any(ln.startswith("fix rg rigidgas rigid/nvt/small molecule") for ln in lines)
    assert any(ln.startswith("fix md free nvt") for ln in lines) and "npt" not in text
    assert "dump dg gas custom 1000 gas.lammpstrj id mol type xu yu zu" in lines
    # Widom's frames come from the polymer alone, before any gas goes in (2026-12-21: frames with the gases removed
    # held their cavities, and 99 % of CH4's Boltzmann factor came from them)
    dump, undump = lines.index("dump df host custom 50000 frames.lammpstrj id x y z"), lines.index("undump df")
    first_gas = min(i for i, ln in enumerate(lines) if ln.startswith("create_atoms"))
    assert dump < lines.index("run 1000000") < undump < first_gas
    assert lines.index("fix hmd all nvt temp 298 298 100.0") < dump and lines.index("unfix hmd") < first_gas
    mol = (tmp_path / "md" / "gas_n2.mol").read_text()
    charges = mol.split("Charges")[1].split("Masses")[0].split()
    masses = mol.split("Masses")[1].split("Bonds")[0].split()
    assert charges == ["1", "-0.482000", "2", "0.964000", "3", "-0.482000"]
    assert masses == ["1", "14.007", "2", "0.001", "3", "14.007"]           # the massless centre gets 0.001


def test_the_widom_input_reads_each_frame_and_switches_the_host_off(tmp_path):
    data, params, proto = _host(tmp_path)
    md = tmp_path / "md"
    pg.prepare_md(md, data, params, proto, [sorbate("co2")], 11)
    frames = "".join(f"ITEM: TIMESTEP\n{s}\nITEM: NUMBER OF ATOMS\n0\nITEM: BOX BOUNDS pp pp pp\n0 20\n0 20\n0 20\n"
                     "ITEM: ATOMS id x y z\n" for s in (0, 100000, 200000))
    (md / "frames.lammpstrj").write_text(frames)
    meta = pg.prepare_widom(tmp_path / "w_co2", md, sorbate("co2"), 500)
    lines = (tmp_path / "w_co2" / "in.widom").read_text().splitlines()
    assert meta["frames"] == 3 and "read_dump ../md/frames.lammpstrj 100000 x y z box yes" in lines
    assert "bond_style harmonic" in lines and "angle_style zero" in lines and "angle_coeff *" in lines
    assert "bond_coeff * 0.0 1.0   # the host's bonds are off in a frame that never moves" in lines
    assert any(ln.startswith("neigh_modify") and "exclude type 1 1 exclude type 1 2 exclude type 2 2" in ln
               for ln in lines)
    fixes = [ln for ln in lines if ln.startswith("fix w all widom")]
    assert len(fixes) == 3 and len({ln.split()[7] for ln in fixes}) == 3 and all("full_energy" in ln for ln in fixes)
    assert lines.count("unfix w") == 3 and "pair_coeff 1 1 0.1 3.4" in lines and not any(
        ln.startswith("include") for ln in lines)


def test_solubility_converts_the_boltzmann_factor_to_stp_volumes(tmp_path):
    assert pg.solubility_from(1.0, 273.15) == pytest.approx(1 / 1.01325)
    d = tmp_path / "w"
    d.mkdir()
    rng = np.random.default_rng(1)
    T = 298.0
    mu = -0.0019872043 * T * np.log(np.clip(rng.normal(3.0, 0.3, 200), 0.1, None))
    np.savetxt(d / "samples.txt", np.column_stack([np.arange(200) * 1000, mu, np.zeros(200), np.full(200, 6e4)]))
    (d / "meta.json").write_text(json.dumps({"sorbate": "co2", "T": T, "framework": "h", "replica": 1}))
    p = pg.solubility(d)
    assert p["B"] == pytest.approx(3.0, abs=0.1) and p["S"] == pytest.approx(p["B"] * 273.15 / T / 1.01325)
    assert p["halves"]["agree"] and p["mu_ex_kcal"] == pytest.approx(-0.0019872043 * T * math.log(p["B"]))


def _walk_dump(path, D_A2_ps, n_mol=10, frames=3000, dt_ps=1.0, seed=0, ballistic=0, drift=0.0):
    """A dump of one-site molecules (type 5) doing a random walk of diffusion coefficient D."""
    rng = np.random.default_rng(seed)
    steps = rng.normal(0, math.sqrt(2 * D_A2_ps * dt_ps), (frames, n_mol, 3))
    x = np.cumsum(steps, axis=0)
    x[:, :, 0] += drift * dt_ps * np.arange(frames)[:, None]       # the whole box moving along x
    with open(path, "w") as f:
        for k in range(frames):
            f.write(f"ITEM: TIMESTEP\n{k * 1000}\nITEM: NUMBER OF ATOMS\n{n_mol}\nITEM: BOX BOUNDS pp pp pp\n0 40\n0 40\n"
                    "0 40\nITEM: ATOMS id mol type xu yu zu\n")
            for i in range(n_mol):
                f.write(f"{i + 1} {i + 1} 5 {x[k, i, 0]:.4f} {x[k, i, 1]:.4f} {x[k, i, 2]:.4f}\n")


def _md_meta(d):
    d.mkdir(parents=True, exist_ok=True)
    (d / "meta.json").write_text(json.dumps({"T": 298.0, "replica": 1, "types": {"ch4": {"CH4": 5}},
                                             "settings": {"timestep": 1.0}}))


def test_diffusion_recovers_a_random_walk_s_coefficient(tmp_path):
    d = tmp_path / "md"
    _md_meta(d)
    _walk_dump(d / "gas.lammpstrj", 0.1)                         # 0.1 Å²/ps = 1e-5 cm²/s
    g = pg.diffusion(d)["gases"]["ch4"]
    assert g["determined"] and g["D_cm2_s"] == pytest.approx(1e-5, rel=0.3) and abs(g["n"] - 1) <= 0.1


def test_diffusion_is_taken_relative_to_the_polymer_s_centre_of_mass(tmp_path):
    """The 2026-12-20 pilot: the gases moved together by ~50 Å with the box (slope n = 1.6). A drift of the whole box,
    seen in host_com.txt, is taken out; without the file the result says the box frame was used."""
    d = tmp_path / "md"
    _md_meta(d)
    _walk_dump(d / "gas.lammpstrj", 0.1, drift=0.05)              # 0.05 Å/ps: 150 Å over the run
    lab = pg.diffusion(d)
    assert "no host_com.txt" in lab["reference"] and lab["gases"]["ch4"]["n"] > 1.3
    steps = np.arange(3000) * 1000
    np.savetxt(d / "host_com.txt", np.column_stack([steps, 0.05 * np.arange(3000), np.zeros(3000), np.zeros(3000)]),
               header="TimeStep c_hcom[1] c_hcom[2] c_hcom[3]")
    g = pg.diffusion(d)
    assert g["reference"] == "the polymer's centre of mass"
    assert g["gases"]["ch4"]["determined"] and g["gases"]["ch4"]["D_cm2_s"] == pytest.approx(1e-5, rel=0.3)


def test_a_replica_with_too_few_widom_frames_keeps_its_d_and_says_why_s_is_missing(tmp_path):
    src = tmp_path / "res"
    d = src / "runs" / "replica_1"
    d.mkdir(parents=True)
    (d / "meta.json").write_text(json.dumps({"T": 298.0, "replica": 1, "mixing": "arithmetic",
                                             "types": {"ch4": {"CH4": 5}}, "settings": {"timestep": 1.0},
                                             "widom": {"gases": ["ch4"]}}))
    _walk_dump(d / "gas.lammpstrj", 0.2)
    np.savetxt(d / "samples_ch4.txt", np.column_stack([np.arange(11), np.full(11, -0.4), np.zeros(11), np.full(11, 6e4)]))
    row = pg.analyse(src, widom="cluster")["gases"]["ch4"]
    assert row["S"] is None and row["D_determined"] == "1 of 1" and "too few Widom frames (11; need 20)" in row["S_why_not"][0]


def test_diffusion_refuses_a_slope_below_the_polymer_mesh(tmp_path):
    d = tmp_path / "md"
    _md_meta(d)
    _walk_dump(d / "gas.lammpstrj", 0.001)                       # MSD only a few Å² after 3 ns
    g = pg.diffusion(d)["gases"]["ch4"]
    assert not g["determined"] and g["D_cm2_s"] is None and "MSD below" in g["why_not"]


def test_permeability_is_in_barrer():
    p = pg.permeability(1.0, 0.1, 1e-6, 1e-7)
    assert p["P_barrer"] == pytest.approx(1e-6 / 75.00616827 / 1e-10)
    assert p["P_se"] == pytest.approx(p["P_barrer"] * math.hypot(0.1, 0.1))
    assert pg.permeability(1.0, 0.1, None, None)["P_barrer"] is None


def test_a_bundle_runs_each_replica_s_md_on_its_cores_then_its_widom_runs(tmp_path):
    from molforge.core.sorption import bundle as sb
    from tests.test_bundle import _profile
    data, params, proto = _host(tmp_path)
    gases = [sorbate(k) for k in ("co2", "ch4")]
    cfg = pg.GasMDSettings(production_ps=1000.0, frame_every_ps=100.0, molecules={"co2": 3, "ch4": 3})
    runs = []
    for i in range(3):
        d = tmp_path / "prep" / f"replica_{i + 1}"
        pg.prepare_md(d, data, params, proto, gases, 11 + i, cfg, replica=i + 1)
        assert pg.add_widom(d, gases, 500 + i) == ["co2", "ch4"]
        runs.append(d)
    w = (runs[0] / "in.widom_co2").read_text()
    assert w.count("read_dump frames.lammpstrj") == 11 and "molecule g_co2 gas_co2_w.mol" in w     # 0..1000 ps
    assert "file samples_co2.txt" in w and (runs[0] / "gas_co2_w.mol").exists()
    assert pg.hours_per_run(10.0, 20.0, cfg, pg.WidomSettings(), 2) == pytest.approx(
        10.0 * 2.25e6 / 3.6e6 + 20.0 * 11 * 1000 / 3.6e6)          # 50 + 1000 ps alone, 200 + 1000 with gases
    b = sb.export(tmp_path / "proj", runs, _profile(), "hpc_alloc_A", 2.0, "gas test", cores_per_run=8,
                  run_command=pg.run_command(["co2", "ch4"]), kind="gas", importer="gas-transport-import")
    assert [j["cores"] for j in b["jobs"]] == [16, 8] and [len(j["runs"]) for j in b["jobs"]] == [2, 1]
    job = (b["folder"] / "job_1.slurm").read_text()
    assert job.count("--exact -n 8 -c 1") == 2 and job.count("in.widom_co2") == 2 and "echo $s > .exit" in job
    assert ".exit_widom_ch4" in job and "#SBATCH --account=hpc_alloc_A" in job
    with pytest.raises(sb.SorptionBundleError, match="1, 2, 4 or 8"):
        sb.export(tmp_path / "proj", runs, _profile(), "hpc_alloc_A", 2.0, "x", cores_per_run=3)


def _bundle(src, T=298.0):
    for i, Dco2 in enumerate((0.2, 0.25, 0.15)):
        d = src / "runs" / f"replica_{i + 1}"
        d.mkdir(parents=True)
        (d / "meta.json").write_text(json.dumps({"kind": "polymer_gas_md", "T": T, "replica": i + 1,
                                                 "mixing": "arithmetic", "types": {"ch4": {"CH4": 5}},
                                                 "settings": {"timestep": 1.0}, "widom": {"gases": ["ch4"]}}))
        _walk_dump(d / "gas.lammpstrj", Dco2, seed=i)
        mu = np.full(40, -0.0019872043 * T * math.log(2.0 + 0.1 * i))
        np.savetxt(d / "samples_ch4.txt", np.column_stack([np.arange(40), mu, np.zeros(40), np.full(40, 6e4)]))


def test_the_property_module_reads_a_returned_bundle_beside_a_reference(tmp_path):
    from molforge.core import properties as props
    from molforge.core.properties.gas_transport import is_gas_transport_folder
    src = tmp_path / "res"
    _bundle(src)
    assert is_gas_transport_folder(src) and not is_gas_transport_folder(tmp_path)
    (src / "reference_nr.csv").write_text("# label: test rubber\ngas,S,D_cm2_s,P_barrer\nch4,2.0,,\n",
                                          encoding="utf-8")
    m = props.module("gas_transport")
    res = m.analyse(src, {})
    row = res["gases"]["ch4"]
    assert res["references"][0]["label"] == "test rubber"
    assert res["references"][0]["comparison"]["ch4"]["S"] == pytest.approx(100 * (row["S"] - 2.0) / 2.0)
    assert res["references"][0]["comparison"]["ch4"]["D"] is None
    rep = m.run_report(res)
    assert any(ln.startswith("ch4: S ") and "vs test rubber: S" in ln for ln in rep)
    msd = m.series(res)
    assert msd["log_x"] and msd["log_y"] and [c["style"] for c in msd["curves"]] == ["line", "fit"]
    par = m.series(m.analyse(src, {}, {"show": "parity", "quantity": "S"}))
    assert par["curves"][0]["x"] == [2.0] and par["curves"][0]["y"] == [pytest.approx(row["S"])]
    assert {v["name"] for v in m.values(res)} >= {"S ch4", "D ch4", "P ch4"}


def test_analyse_gives_p_only_when_every_replica_s_d_is_determined(tmp_path):
    src = tmp_path / "res"
    T = 298.0
    for i, Dco2 in enumerate((0.2, 0.25, 0.15)):
        d = src / "runs" / f"replica_{i + 1}"
        d.mkdir(parents=True)
        (d / "meta.json").write_text(json.dumps({"T": T, "replica": i + 1, "mixing": "arithmetic",
                                                 "types": {"ch4": {"CH4": 5}}, "settings": {"timestep": 1.0},
                                                 "widom": {"gases": ["ch4"]}}))
        _walk_dump(d / "gas.lammpstrj", Dco2, seed=i)
        mu = np.full(40, -0.0019872043 * T * math.log(2.0 + 0.1 * i))
        np.savetxt(d / "samples_ch4.txt", np.column_stack([np.arange(40), mu, np.zeros(40), np.full(40, 6e4)]))
    r = pg.analyse(src, widom="cluster")
    row = r["gases"]["ch4"]
    assert row["D_determined"] == "3 of 3" and row["S"] == pytest.approx((2.0 + 2.1 + 2.2) / 3 * 273.15 / T / 1.01325)
    assert row["P_barrer"] == pytest.approx(row["S"] * row["D_cm2_s"] / 75.00616827 / 1e-10)
    assert (src / "gas_transport_results.json").exists()


def test_shake_h_holds_the_polymer_s_bonds_to_h_before_the_integrator_at_2_fs(tmp_path):
    from molforge.core.sorption.sorbates import sorbate
    c = {"atom": 3, "bond": 2, "angle": 1, "dihedral": 1, "improper": 0, "host_mass": 100.0, "host_atoms": 10}
    styles = {"bond_style": "harmonic", "pair_style": "lj/cut/coul/long 10.0", "kspace_style": "pppm 1e-4"}
    cfg = pg.GasMDSettings(shake_h=True, timestep=2.0, molecules={"co2": 2})
    text = pg.md_input(c, [sorbate("co2")], 5, cfg, styles)
    lines = text.splitlines()
    i = lines.index("fix hshake host shake 1.0e-4 20 0 m 1.008")
    assert i < next(k for k, ln in enumerate(lines) if ln.startswith("fix md free nvt")) and "timestep 2" in lines
    assert "shake" not in pg.md_input(c, [sorbate("co2")], 5, pg.GasMDSettings(molecules={"co2": 2}), styles)


def test_o2_s_source_reaches_the_inputs_as_ascii(tmp_path):
    """The O2 source cites 'section 3' of its paper; LAMMPS inputs are written as ASCII (2026-12-17 failure)."""
    from molforge.core.sorption.sorbates import sorbate
    c = {"atom": 3, "bond": 2, "angle": 1, "dihedral": 1, "improper": 0, "host_mass": 100.0, "host_atoms": 10}
    styles = {"bond_style": "harmonic", "pair_style": "lj/cut/coul/long 10.0", "kspace_style": "pppm 1e-4"}
    text = pg.md_input(c, [sorbate("o2")], 5, pg.GasMDSettings(molecules={"o2": 2}), styles)
    assert text.isascii() and "section 3" in text
    p = pg.gas_template(tmp_path, sorbate("o2"), {"O2_O": 4, "O2_M": 5}, 3)
    assert p.read_text(encoding="ascii").startswith("# oxygen")


def test_split_widom_runs_give_the_same_s_and_fill_the_job_s_cores(tmp_path):
    """A gas's frames split over several cores (``chunks``): the parts are read back in frame order, so S, its
    blocks and the halves check are those of one run; the run line starts every part and checks every exit."""
    whole, split = tmp_path / "whole", tmp_path / "split"
    _bundle(whole)
    _bundle(split)
    for rep in (split / "runs").iterdir():
        s = np.loadtxt(rep / "samples_ch4.txt")
        (rep / "samples_ch4.txt").unlink()
        for k, part in enumerate(np.array_split(s, 3)[::-1]):           # written out of order on purpose
            np.savetxt(rep / f"samples_ch4_{3 - k}.txt", part)
    a, b = pg.analyse(whole, widom="cluster")["gases"]["ch4"], pg.analyse(split, widom="cluster")["gases"]["ch4"]
    assert b["S"] == pytest.approx(a["S"]) and b["S_se"] == pytest.approx(a["S_se"])
    from molforge.core.sorption import bundle as sb
    from tests.test_bundle import _profile
    data, params, proto = _host(tmp_path)
    gases = [sorbate(k) for k in ("co2", "ch4")]
    d = tmp_path / "prep" / "replica_1"
    pg.prepare_md(d, data, params, proto, gases, 11, pg.GasMDSettings(production_ps=1000.0, frame_every_ps=100.0,
                                                                       molecules={"co2": 3}),
                  replica=1)
    pg.add_widom(d, gases, 500, chunks=4)
    reads = [(d / f"in.widom_co2_{k}").read_text().count("read_dump frames.lammpstrj") for k in range(1, 5)]
    assert reads == [3, 3, 3, 2] and not (d / "in.widom_co2").exists()                 # 11 frames over 4 cores
    b = sb.export(tmp_path / "proj", [d], _profile(), "hpc_alloc_A", 2.0, "gas test", cores_per_run=8,
                  run_command=pg.run_command(["co2", "ch4"], 4), kind="gas", importer="gas-transport-import")
    job = (b["folder"] / "job_1.slurm").read_text()
    assert job.count("in.widom_") == 8 and ".exit_widom_ch4_4" in job
    assert pg.widom_parts("co2", 2) == ["co2_1", "co2_2"] and pg.widom_parts("co2", 1) == ["co2"]
    cfg = pg.GasMDSettings(production_ps=10000.0, host_ps=10000.0, frame_every_ps=100.0)       # 101 frames
    w = pg.WidomSettings(insertions=1000)
    one, four = pg.hours_per_run(2.0, 30.0, cfg, w, 2, 1), pg.hours_per_run(2.0, 30.0, cfg, w, 2, 4)
    md = 2.0 * (cfg.host_settle_ps + cfg.host_ps + cfg.settle_ps + cfg.production_ps) * 1000 / 3.6e6
    assert (four - md) == pytest.approx((one - md) / 4, rel=0.05)


def test_a_widom_frame_whose_insertions_all_failed_weighs_zero_not_one(tmp_path):
    # LAMMPS's fix widom reports mu_ex 0 (not +inf) with a mean Boltzmann factor of 0 when every insertion of a step
    # underflows (seen 2026-12-21 with 20 insertions per polymer frame); exp(-beta*0) = 1 would inflate S
    from molforge.core.sorption import analysis
    mu = np.array([0.0, 0.5, 0.0])
    factor = np.array([0.0, math.exp(-0.5 / (analysis.KB_KCAL * 298.0)), 1.0])     # the last: a true mu_ex of 0
    w = analysis.widom_weights(mu, factor, 298.0)
    assert w[0] == 0.0 and w[1] == pytest.approx(factor[1]) and w[2] == 1.0
    assert analysis.boltzmann_factor(mu, 298.0, factor)[0] == pytest.approx((factor[1] + 1.0) / 3)
    d = tmp_path / "w"
    d.mkdir()
    (d / "meta.json").write_text(json.dumps({"T": 298.0, "sorbate": "ch4"}))
    rows = np.column_stack([np.arange(20), np.r_[np.zeros(10), np.full(10, 0.5)],
                            np.r_[np.zeros(10), np.full(10, factor[1])], np.full(20, 6e4)])
    np.savetxt(d / "samples.txt", rows)
    assert pg.solubility(d)["B"] == pytest.approx(factor[1] / 2)


def test_arrhenius_recovers_d_and_ea_and_propagates_the_se():
    """User 2026-12-22: D at 298 K from 350 and 400 K runs. Exact Arrhenius data give back E_a and D(298 K); with
    two points the SE of ln D(298) is w1²σ1² + w2²σ2² with the extrapolation's weights."""
    import math
    R = 8.314462618e-3
    Ea, A = 36.0, 1e-1

    def D(T):
        return A * math.exp(-Ea / (R * T))
    r = pg.arrhenius([(350.0, D(350), 0.1 * D(350)), (400.0, D(400), 0.05 * D(400))], 298.0)
    assert r["D_cm2_s"] == pytest.approx(D(298), rel=1e-9) and r["Ea_kJ_mol"] == pytest.approx(Ea, rel=1e-9)
    x0, x1, x2 = 1 / 298, 1 / 350, 1 / 400
    f = (x0 - x1) / (x2 - x1)
    assert r["D_se"] / r["D_cm2_s"] == pytest.approx(math.hypot((1 - f) * 0.1, f * 0.05), rel=1e-9)
    assert "extrapolated from 350, 400 K" in r["label"]
    with pytest.raises(pg.PolymerGasError, match="two temperatures"):
        pg.arrhenius([(350.0, D(350), None), (400.0, None, None)], 298.0)
