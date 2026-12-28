"""Welding of two slabs (ADR-0025; user decisions 2026-11-25): wall-cured slabs, the periodic stack, the weld hold and
pull stages, the protocol's jobs, and the analysis (crossing bonds, interdiffusion, pull, the three-outcome rule)."""
from pathlib import Path

import numpy as np
import pytest

from molforge.core.analysis import weld as wa
from molforge.core.model.system import Cell, System
from molforge.core.protocol.properties import PROTOCOLS, Weld
from molforge.core.protocol.script import Protocol
from molforge.core.protocol.stages import RawBlock
from molforge.core.react import weld
from tests.test_property_protocols import FIX, _exchange_ctx, _settings


def _slab(n: int, lateral: float, z0: float, name: str) -> System:
    s = System(name)
    rng = np.random.default_rng(len(name) + n)
    pos = np.column_stack([rng.uniform(0, lateral, n), rng.uniform(0, lateral, n), rng.uniform(z0, z0 + 10.0, n)])
    s.add_atoms(np.array(["C"] * n), pos, charge=np.zeros(n), mol=np.arange(1, n + 1))
    cell = Cell.orthorhombic(lateral, lateral, 20.0)
    cell.pbc = (True, True, False)
    s.cell = cell
    return s


def test_the_stack_puts_slab_b_above_slab_a_with_two_interfaces():
    a, b = _slab(30, 15.0, 4.0, "a"), _slab(20, 15.0, 2.0, "b")
    st = weld.stack(a, b, gap=3.0)
    z = st.positions[:, 2]
    w = st.meta["weld"]
    assert st.n_atoms == 50 and w["n_a"] == 30 and w["n_b"] == 20 and all(st.cell.pbc)
    assert z[:30].max() + 3.0 == pytest.approx(z[30:].min()) and z[:30].min() == pytest.approx(1.5)
    assert float(np.diag(st.cell.matrix)[2]) == pytest.approx(z.max() + 1.5)      # gap/2 at each end of the box
    assert 0 < w["interfaces"][0] < 1 and w["interfaces"][1] == 0.0
    assert weld.crossing_bonds(np.array([[1, 2], [29, 31], [31, 50]]), 30) == 1
    assert "variable        weld_n_a equal 30" in weld.groups_text(w)
    with pytest.raises(weld.WeldError, match="in-plane"):
        weld.stack(a, _slab(20, 16.0, 2.0, "b"))
    from molforge.core.workflow import barostat_for
    assert barostat_for(st) == "z" and barostat_for(a) == "iso"     # the stack keeps its in-plane cell


def _weld_jobs(**given):
    ran = (FIX / "vitrimer_step_on_exported.in").read_text(encoding="utf-8")
    ctx = {"exchange": _exchange_ctx(ran), "weld": {"n_a": 2016}, "barostat": "z"}   # workflow.barostat_for a stack
    return Weld().jobs(_settings(ran), ctx, **given), ctx


def test_the_weld_protocol_has_paired_off_and_on_jobs_that_round_trip():
    jobs, ctx = _weld_jobs()
    assert [j.name for j in jobs] == ["off", "on"] and "weld" in PROTOCOLS
    for job in jobs:
        text = job.script()
        assert "include         weld.groups" in text and "group           s2_a id 1:${weld_n_a}" in text
        assert "n_a" not in text.replace("weld_n_a", "")         # the count travels with each replica's data
        assert "fix             s1_int all npt temp ${s1_T_start} ${s1_T} ${s1_Tdamp} z " in text   # in-plane kept
        assert f"profile_a_weld_{job.name}.dat" in text and f"file pull_{job.name}.dat" in text
        assert "read_data       weld_" + job.name + ".data" in text and "z erate" in text
        assert ("bond/react" in text) == (job.name == "on")
        back = Protocol.from_script(text, ctx)
        assert not any(isinstance(b, RawBlock) for b in back.blocks), job.name
        assert [b.kind for b in back.blocks] == [b.kind for b in job.protocol.blocks] and back.to_script() == text
    off, on = jobs
    assert off.ns["exchange"] == 0 and on.ns["exchange"] == pytest.approx(5.0)
    assert off.ns["md"] == pytest.approx(0.6 + 5.0 + 1.5)                 # equilibration, hold, pull (1.5 / 1 per ns)
    with pytest.raises(KeyError, match="two-slab stack"):
        Weld().jobs(_settings((FIX / "vitrimer_step_on_exported.in").read_text(encoding="utf-8")), {})
    assert [j.name for j in _weld_jobs(exchange=0)[0]] == ["off"]
    assert "pull" not in [b.kind for b in _weld_jobs(pull=0)[0][0].protocol.stages()]


def test_the_smoke_scaling_keeps_the_weld_jobs_runnable():
    from molforge.core.protocol.smoke import expected_outputs, scaled
    jobs, _ = _weld_jobs()
    q = scaled(jobs[1].protocol)
    hold = next(s for s in q.stages() if s.kind == "weld_hold")
    pull = next(s for s in q.stages() if s.kind == "pull")
    assert hold.params["profile_ps"] == 0.1 and hold.params["hold_ns"] < 0.01 and pull.params["strain_max"] < 0.01
    assert q.to_script().count("ckpt.tmp") == jobs[1].script().count("ckpt.tmp")
    assert {"profile_a_weld_on.dat", "pull_on.dat", "pull_on.data", "bonds.weld_on.dump"} <= set(expected_outputs(q))


def _profile_file(path: Path, frames: list[np.ndarray]) -> None:
    lines = ["# Chunk-averaged data for fix s2_pa and group s2_a", "# Timestep Number-of-chunks Total-count",
             "# Chunk Coord1 Ncount density/number"]
    for k, rho in enumerate(frames):
        lines.append(f"{(k + 1) * 1000} {len(rho)} {rho.sum():.3f}")
        lines += [f"  {i + 1} {(i + 0.5) / len(rho):.4f} 1.0 {r:.6g}" for i, r in enumerate(rho)]
    path.write_text("\n".join(lines) + "\n")


def test_the_interdiffusion_and_pull_analysis(tmp_path):
    n = 100
    z = (np.arange(n) + 0.5) / n
    def pair(w):                                    # slab A in the lower half, B above, smoothed edges of width w
        a = 0.08 / (1 + np.exp((np.abs(z - 0.25) - 0.25) / w))
        return a, 0.08 - a
    a0, b0 = pair(0.002)
    a1, b1 = pair(0.02)
    _profile_file(tmp_path / "pa.dat", [a0, a1])
    _profile_file(tmp_path / "pb.dat", [b0, b1])
    ser = wa.profile_series([tmp_path / "pa.dat"], [tmp_path / "pb.dat"], lz=100.0)
    assert ser["frames"] == 2 and ser["width_A"][1] > ser["width_A"][0] and ser["overlap_A"][1] > ser["overlap_A"][0]
    assert ser["void_A"] == [0.0, 0.0]
    # the pull: sigma = -pzz; the work is the area under sigma(strain) times lz0, in mJ/m²
    strain = np.linspace(0.05, 1.0, 20)
    pzz = -np.where(strain < 0.3, 1000 * strain, np.maximum(300 - 600 * (strain - 0.3), 0))
    np.savetxt(tmp_path / "pull_on.dat", np.column_stack([np.arange(20) * 100, strain, pzz]), header="TimeStep s p")
    m = wa.pull_metrics(tmp_path / "pull_on.dat", lz0=80.0)
    assert m["peak_MPa"] == pytest.approx(max(-pzz) * wa.ATM_MPA) and 0.25 <= m["strain_at_peak"] <= 0.35
    e = np.concatenate([[0], strain])
    assert m["work_mJ_m2"] == pytest.approx(np.trapezoid(np.concatenate([[0], -pzz]), e) * 80.0 * wa.ATM_A_TO_MJ_M2)


def test_the_three_outcome_rule_for_welding():
    assert wa.contrast([0, 0, 0], [2.0, 2.2, 1.9], "the crossing bonds", "per nm²")["outcome"] == "welds"
    assert wa.contrast([10, 11, 9], [10.5, 9.8, 10.4], "the work", "mJ/m²")["outcome"] == "inconclusive"
    assert wa.contrast([10, 11, 12], [5, 6, 5.5], "the work", "mJ/m²")["outcome"] == "fail"
    one = wa.contrast([0], [3.0], "the crossing bonds", "per nm²")
    assert one["outcome"] == "inconclusive" and "at least two" in one["text"]


def test_the_weld_group_reports_the_baseline_first():
    from molforge.core.protocol.analysis import weld_group
    def r(job, rep, cross, work):
        return {"kind": "weld", "job": job, "replica": rep, "crossing_end": cross * 10, "crossing_per_nm2": cross,
                "profiles": {"last": {"width_A": 5.0, "overlap_A": 1.0}}, "pull": {"peak_MPa": 50.0, "work_mJ_m2": work},
                "break": {"where": "interface"}}
    res = [r("off", k, 0, 100 + k) for k in (1, 2, 3)] + [r("on", k, 2 + 0.1 * k, 150 + k) for k in (1, 2, 3)]
    g = weld_group(res)
    assert g["baseline_check"]["outcome"] == "pass" and g["interpret_exchange"]
    assert g["on_vs_off"]["crossing_per_nm2"]["outcome"] == "welds" and g["on_vs_off"]["work_mJ_m2"]["outcome"] == "welds"
    assert g["on_vs_off"]["width_A"]["outcome"] == "inconclusive" and g["breaks"]["off 1"] == "interface"
    res[0]["crossing_end"] = 4
    assert weld_group(res)["baseline_check"]["outcome"] == "fail"


@pytest.mark.bond_react
@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
@pytest.mark.slow
def test_two_wall_cured_slabs_weld_and_pull_here(tmp_path):
    """The whole chain on a small epoxy-amine recipe (Gasteiger charges): two slabs cured between walls (no atom past
    a wall, free surfaces), stacked, then the exchange-off job with short times, analysed as on import."""
    from molforge.core import workflow as wf
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.engine import lammps as engine
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.lammps_data import write_data
    from molforge.core.protocol.analysis import weld_job
    from molforge.core.protocol.script import Settings
    from molforge.core.react import bondreact as br
    from molforge.core.react import crosslink as cl
    from molforge.core.react import network as nw
    from molforge.core.react import reaction as rx
    from tests.test_react import SMILES
    from tests.test_react import chem as _chem_fixture  # noqa: F401  (the module fixture's recipe, rebuilt below)
    mol = {}
    for name, smi in SMILES.items():
        s = from_smiles(smi, name)
        wf.parametrize(s, "gasteiger", allow_analogs=True, workdir=tmp_path / name)
        mol[name] = s
    t1 = rx.build_template(rx.EPOXY_AMINE_PRIMARY, [mol["butylamine"], mol["gme"]], mol["adduct1"])
    t2 = rx.build_template(rx.EPOXY_AMINE_SECONDARY, [mol["adduct1"], mol["gme"]], mol["adduct2"])
    ff = nw.build_ff(list(mol.values()), tmp_path / "ff")
    slabs, lateral = [], None
    for k in range(2):
        sl = nw.slab([(mol["egdge"], 12), (mol["hmda"], 6)], 1.0, ff, seed=5 + k, lateral=lateral,
                     workdir=tmp_path / f"pack{k}")
        assert sl.cell.pbc == (True, True, False)
        lateral = lateral or sl.meta["mixture"]["slab"]["lateral"]
        H = float(np.diag(sl.cell.matrix)[2])
        cs = cl.CureSettings(T=500.0, equil_steps=500, max_steps=2000, target=0.3, accel="cpu", threads=2,
                             walls=True, seed=4928459 + 11 * k)
        res = br.cure_bond_react(sl, [t1, t2], [mol["hmda"], mol["egdge"]], ff, tmp_path / f"cure{k}", cs)
        text = (tmp_path / f"cure{k}" / "in.cure").read_text()
        assert "boundary        p p f" in text and "wall/lj93" in text and "kspace_modify   slab 3.0" in text
        z = res.system.positions[:, 2]
        assert res.conversion > 0 and 0 < z.min() and z.max() < H              # nothing past a wall
        slabs.append(res.system)
    st = weld.stack(*slabs, ff)
    run = tmp_path / "run"
    run.mkdir()
    write_data(st, run / "data.weld", "full")
    write_params(st, run / "ff.params")
    weld.write_groups(st.meta["weld"], run)
    assert weld.read_groups(run / weld.GROUPS_FILE) == st.meta["weld"]["n_a"]
    head = nw.header(st, "data.weld", "ff.params", br.EXTRA)
    k = next(i for i, ln in enumerate(head) if ln.startswith("read_data"))
    settings = Settings(styles=head[:k], data_file="data.weld", params_file="ff.params", read_extra=br.EXTRA)
    (job,) = Weld().jobs(settings, {"weld": st.meta["weld"]}, exchange=0, heat_ps=2, hold_ps=5, nvt_ps=2,
                         hold_ns=0.005, profile_ps=1, ckpt_ns=0.0025, pull_rate=100.0, pull_strain=0.5)
    (run / "in.protocol").write_text(job.script(), encoding="utf-8", newline="\n")
    r = engine.run(run, "in.protocol", accel="cpu", threads=2)
    assert r.returncode == 0 and not r.errors, r.errors
    out = weld_job(run, {"T": 600.0}, "off")
    assert out["n_a"] == st.meta["weld"]["n_a"] and out["crossing_end"] == 0      # no exchange: nothing crosses
    assert out["profiles"]["frames"] >= 4 and out["pull"]["peak_MPa"] > 0 and out["pull"]["work_mJ_m2"] > 0
    box0 = np.diag(st.cell.matrix)
    assert out["box"]["lx"] == pytest.approx(box0[0]) and out["box"]["ly"] == pytest.approx(box0[1])  # in-plane kept


@pytest.mark.bond_react
@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
@pytest.mark.slow
def test_replica_stacks_built_here_and_from_two_slab_bundles(tmp_path, monkeypatch):
    """A weld's replica stacks (ADR-0025): network 1 built here from the recipe, replica 2 built here from its rebuild
    spec, replica 3 from two slab cure bundles run as the cluster would and imported one at a time (the stack is
    made when the second is back). Each replica's weld.groups travels with its data file."""
    import shutil
    import socket

    from molforge.core.engine import lammps as engine
    from molforge.core.project import Project
    from molforge.core.protocol import networks as nets
    from molforge.core.react import crosslink as cl
    from molforge.core.react import recipes
    from molforge.core.remote.scheduler import Resources
    from tests.test_bundle import _profile

    def no_network(*a, **k):
        raise AssertionError("a cure bundle must not open a connection")
    monkeypatch.setattr(socket, "create_connection", no_network)
    proj = Project.create(tmp_path / "p")
    recipe = recipes.epoxy_amine("NCCCCCCN", "C1OC1COCCOCC1CO1", "CCCCN", "COCC1CO1")
    prep = recipes.prepare(recipe, "gasteiger", tmp_path / "w", cache=proj.path("structures", "react_models"))
    cs = cl.CureSettings(equil_steps=100, max_steps=300, target=0.1, accel="cpu", threads=1)
    counts = {"epoxy": 8, "amine": 4}
    st, results = recipes.weld_stack(prep, counts, 1.0, tmp_path / "net1", cs)
    w, spec = st.meta["weld"], st.meta["crosslink"]["rebuild"]
    assert w["n_a"] + w["n_b"] == st.n_atoms and spec["weld"]["lateral"] and len(results) == 2
    assert all(r.system.meta["crosslink"]["walls"] for r in results)
    assert results[0].system.meta["mixture"]["seed"] + recipes.WELD_SEED_STEP == results[1].system.meta["mixture"]["seed"]
    ref = None
    e2 = nets.build_here(proj, spec, 2, "data.network", "network.params", ref)
    assert "weld stack cured here" in e2["source"]
    reps = nets.replicas(proj, 2, "data.network", "network.params", {})
    assert weld.GROUPS_FILE in reps[1]["files"] and nets.weld_meta(proj, 2)["n_a"] == weld.read_groups(
        reps[1]["files"][weld.GROUPS_FILE])
    bundles = nets.export_cure(proj, spec, 3, _profile(), Resources(account="hpc_alloc_A", partition="gpu", gpus=1, walltime_min=30),
                               "data.network", "network.params")
    assert len(bundles) == 2 and all("wall/lj93" in (b.folder / "in.protocol").read_text() for b in bundles)
    assert nets.pending_cures(proj).get(3) in {b.job.id for b in bundles}
    for i, b in enumerate(bundles):
        back = tmp_path / f"back{i}"
        shutil.copytree(b.folder, back)
        run = engine.run(back, "in.protocol", accel="cpu", threads=2)
        assert run.returncode == 0 and not run.errors, run.errors
        (back / ".molforge_exit").write_text("0\n")
        nets.import_cure(proj, b.job.id, back)
        assert (nets.entry(proj, 3) is None) == (i == 0)              # the stack is made with the second slab
    e3 = nets.entry(proj, 3)
    assert "weld stack from cure bundles" in e3["source"] and nets.weld_meta(proj, 3)["n_a"] > 0
    files1 = nets.current_weld_files(st, tmp_path / "sys" / "data.network") if (tmp_path / "sys").mkdir() is None else {}
    assert weld.read_groups(files1[weld.GROUPS_FILE]) == w["n_a"]


def test_the_network_dialog_builds_a_weld_stack_here(qtbot):
    from molforge.gui.views.network import NetworkDialog
    d = NetworkDialog(None)
    qtbot.addWidget(d)
    assert d.values()["form"] == "bulk" and d.where.isEnabled()
    d.form.setCurrentIndex(d.form.findData("weld"))
    v = d.values()
    assert v["form"] == "weld" and v["where"] == "here" and v["engine"] == "bond/react"
    assert not d.where.isEnabled() and not d.engine.isEnabled()
    assert d._form.labelForField(d.n_epoxy).text().endswith("per slab")
    d.form.setCurrentIndex(d.form.findData("bulk"))
    assert d.where.isEnabled() and not d._form.labelForField(d.n_epoxy).text().endswith("per slab")


def test_protocol_ctx_carries_the_stack_record():
    from molforge.core.workflow import protocol_ctx
    st = weld.stack(_slab(10, 12.0, 3.0, "a"), _slab(10, 12.0, 3.0, "bb"))
    st.meta["styles"] = {"units": "real", "atom_style": "full"}
    ctx = protocol_ctx(st)
    assert ctx["barostat"] == "z" and ctx["weld"]["n_a"] == 10
