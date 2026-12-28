"""ADR-0023 step 4 (core): the Preflight checks, edited scripts carried to every replica with its own seeds, the
smoke test reused when the script is unchanged, replica networks (user decision 2026-11-23) and a local run."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from molforge.core.project import Project
from molforge.core.protocol import export as ex
from molforge.core.protocol import networks as nets
from molforge.core.protocol import preflight as pf
from molforge.core.protocol import references as refs
from molforge.core.protocol import smoke as sm
from molforge.core.protocol.properties import StepStrain, TgScan
from molforge.core.remote import allocations
from tests.test_bundle import _profile
from tests.test_protocol_export import PILOT, _argon, _inputs, _seed, _vitrimer

V1 = "Ruiz de Luzuriaga et al., Polymer 239 (2022) 124457"


def _reps(files: list[dict]) -> list[dict]:
    return [{"k": k + 1, "files": f} for k, f in enumerate(files)]


def _levels(rep: dict) -> dict:
    return {c["name"]: c["level"] for c in rep["checks"]}


# --------------------------------------------------------------------------- edited scripts
def test_an_edited_script_runs_in_every_replica_with_its_own_seeds():
    st, ctx = _vitrimer()
    (off, on) = StepStrain().jobs(st, ctx, seed=9201)
    edited = {"on": on.script().replace("variable s5_Tdamp        equal 100.0", "variable s5_Tdamp        equal 250.0")}
    assert edited["on"] != on.script()
    r2 = ex.replica_jobs(StepStrain(), st, ctx, StepStrain().values(), 9202, edited)
    on2 = next(j for j in r2 if j.name == "on")
    text = on2.script()
    assert "equal 250.0" in text and "create ${T_init} 9202 " in text            # the edit, and this replica's seed
    hold = next(s for s in on2.protocol.stages() if s.kind == "strain_hold" and s.params["strain"] > 0)
    assert hold.params["seed"] == 9202 + 7 and " 9209 " in text                     # its own exchange seed
    assert next(j for j in r2 if j.name == "off").script() == StepStrain().jobs(st, ctx, seed=9202)[0].script()


def test_further_reactions_get_their_own_exchange_seed():
    st, ctx = _vitrimer()
    x = dict(ctx["exchange"])
    x["fix"] = [*x["fix"][:-1], x["fix"][-1] + " &", x["fix"][-1].replace("{seed}", "{seed1}")]
    (_, on) = StepStrain().jobs(st, {"exchange": x}, seed=9201)
    assert " 9208 " in on.script() and " 9215 " in on.script()


# --------------------------------------------------------------------------- preflight
def test_preflight_reports_each_guard_and_the_cost(tmp_path):
    proj = Project.create(tmp_path / "p", "x")
    st, ctx = _vitrimer()
    files = _inputs(tmp_path / "in")
    rep = pf.preflight(proj, StepStrain(), {}, st, ctx, _reps(files))
    assert _levels(rep)["Temperature"] == "error" and not rep["ready"]             # no Tg anywhere yet
    refs.set(proj, "tg", {"Tg_K": 514.3, "source": "MolForge Tg scan, docs/phase3b.md §9"})
    rep = pf.preflight(proj, StepStrain(), {}, st, ctx, _reps(files))
    lv = _levels(rep)
    assert lv["Charges"] == "ok" and lv["Exchange"] == "ok" and lv["Temperature"] == "ok"
    assert lv["Replica networks"] == "ok" and lv["Smoke test"] == "info" and rep["ready"] and rep["jobs"] == ["off", "on"]
    low = pf.preflight(proj, StepStrain(), {"T": 550.0}, st, ctx, _reps(files))
    assert _levels(low)["Temperature"] == "warning" and low["ready"]               # a warning to confirm, not a block
    missing = pf.preflight(proj, StepStrain(), {}, st, ctx, [{"k": 1, "files": files[0]}, {"k": 2, "files": None},
                                                             {"k": 3, "files": None, "pending": "J1"}])
    m = next(c for c in missing["checks"] if c["name"] == "Replica networks")
    assert m["level"] == "error" and "1 of 3 ready" in m["text"] and "3 (cure bundle J1 exported)" in m["text"]
    # cost: no speed measured -> the pilot; with speeds and an account -> SUs and what is left
    assert _levels(pf.preflight(proj, StepStrain(), {}, st, ctx, _reps(files), profile=_profile()))["Cost"] == "warning"
    _seed(tmp_path, PILOT)
    allocations.set_balance("hpc_test_2026", 2000.0, "2026-11-01")
    c = pf.preflight(proj, StepStrain(), {}, st, ctx, _reps(files), profile=_profile(), account="hpc_test_2026")
    cost = next(x for x in c["checks"] if x["name"] == "Cost")
    assert cost["level"] == "ok" and "off" in cost["text"] and "16 cores" in cost["text"] and "8 cores" in cost["text"]
    assert c["cost"]["SU_total"] == pytest.approx(3 * sum(j["su"] for j in c["cost"]["jobs"]))
    over = pf.preflight(proj, StepStrain(), {"hold_on_ns": 400.0}, st, ctx, _reps(files), profile=_profile(),
                        account="hpc_test_2026")
    assert _levels(over)["Cost"] == "error"                                         # more than the allocation has


def test_preflight_without_exchange_templates_or_a_network(tmp_path):
    proj = Project.create(tmp_path / "p", "x")
    st, _ = _vitrimer()
    files = _inputs(tmp_path / "in")
    rep = pf.preflight(proj, StepStrain(), {}, st, {}, _reps(files), exchange_error="no exchange reactions here")
    assert _levels(rep)["Exchange"] == "error" and "no exchange reactions here" in str(rep["checks"])
    tg = pf.preflight(proj, TgScan(), {}, st, {}, _reps(files[:1] * 3), networked=False)
    assert "Temperature" not in _levels(tg) and _levels(tg)["Replicas"] == "ok" and tg["jobs"] == ["scan"]
    gas = _inputs(tmp_path / "g", "Gasteiger")
    assert _levels(pf.preflight(proj, TgScan(), {}, st, {}, _reps(gas)))["Charges"] == "error"


def test_tg_comes_from_the_projects_tg_scan_before_a_reference(tmp_path):
    proj = Project.create(tmp_path / "p", "x")
    assert pf.tg_source(proj) is None
    refs.set(proj, "tg", {"Tg_K": 407.15, "source": V1 + " (DSC)"})
    assert pf.tg_source(proj) == (407.15, V1 + " (DSC)")
    gid = proj.create_group("tg", "tg_scan", [1, 2, 3])
    proj.set_group_summary(gid, {"bilinear": {"Tg_mean": 514.34}, "jobs_completed": 3, "cooling_rate_K_per_ns": 50.0})
    tg, src = pf.tg_source(proj)
    assert tg == pytest.approx(514.34) and gid in src and "50.0 K/ns" in src


# --------------------------------------------------------------------------- smoke test reuse, replicas not ready
def test_export_reuses_a_passed_smoke_test_of_the_same_script(tmp_path, monkeypatch):
    proj = Project.create(tmp_path / "p", "x")
    st, ctx = _vitrimer()
    _seed(tmp_path, PILOT)
    allocations.set_balance("hpc_test_2026", 2000.0, "2026-11-01")
    jobs = ex.replica_jobs(StepStrain(), st, ctx, StepStrain().values(), 9201)
    recs = [{"job": j.name, "sha": ex.script_sha(j.script()), "passed": True, "wall_s": 12.0, "factor": 1 / 2000,
             "lammps": "29 Aug 2024", "date": "2026-11-23T12:00:00"} for j in jobs]

    def no_rerun(*a, **k):
        raise AssertionError("an unchanged script must not be smoke-tested again")
    monkeypatch.setattr(sm, "run_smoke", no_rerun)
    kw = dict(profile=_profile(), account="hpc_test_2026", tg=(514.3, "Tg scan"), skip_noise_pilot="stub data files: nothing to sample")
    with pytest.raises(ex.ExportRefused, match="replica 2"):
        ex.export_property(proj, StepStrain(), {}, st, ctx, [_inputs(tmp_path / "a", n=1)[0], None, None],
                           smoke_records=recs, **kw)
    s = ex.export_property(proj, StepStrain(), {}, st, ctx, _inputs(tmp_path / "b"), smoke_records=recs, **kw)
    assert len(s["jobs"]) == 6 and s["smoke"][0]["wall_s"] == 12.0
    edited = {"off": jobs[0].script().replace("equal 100.0", "equal 101.0", 1)}
    with pytest.raises(AssertionError, match="smoke-tested again"):               # an edit reruns it
        ex.export_property(proj, StepStrain(), {}, st, ctx, _inputs(tmp_path / "c"), smoke_records=recs,
                           edited=edited, **kw)


# --------------------------------------------------------------------------- replica networks
class _FF:
    def retype(self, s):
        return None


def _fake_writers(monkeypatch, params_text: str):
    import molforge.core.ff.lammps_params as lp
    import molforge.core.io.lammps_data as ld
    monkeypatch.setattr(lp, "write_params", lambda s, p: Path(p).write_text(params_text))
    monkeypatch.setattr(ld, "write_data", lambda s, p, style: Path(p).write_text("LAMMPS data\n"))
    monkeypatch.setattr(nets, "write_cjson", lambda s, p: Path(p).write_text("{}"))


class _Sys:
    n_atoms = 4032
    meta = {"crosslink": {"conversion": 0.85}}


def test_replica_networks_are_stored_listed_and_must_share_the_parameters(tmp_path, monkeypatch):
    proj = Project.create(tmp_path / "p", "x")
    cur = {"equil.data": tmp_path / "equil.data", "ff.params": tmp_path / "ff.params"}
    reps = nets.replicas(proj, 3, "equil.data", "ff.params", cur)
    assert [r["files"] is not None for r in reps] == [True, False, False]
    _fake_writers(monkeypatch, "# header A\npair_coeff 1 1 0.1 3.4\n")
    e = nets.add(proj, 2, _Sys(), _FF(), "equil.data", "ff.params", "cured here (seeds 1235/2)",
                 params_ref="# header B\npair_coeff 1 1 0.1 3.4\n")               # comments may differ
    assert e["conversion"] == 0.85 and e["atoms"] == 4032
    reps = nets.replicas(proj, 3, "equil.data", "ff.params", cur)
    assert reps[1]["files"] == {"equil.data": nets._dir(proj, 2) / "equil.data", "ff.params": nets._dir(proj, 2) / "ff.params"}
    assert reps[1]["source"].startswith("cured here") and reps[2]["files"] is None
    with pytest.raises(nets.NetworkError, match="parameters"):
        nets.add(proj, 3, _Sys(), _FF(), "equil.data", "ff.params", "x", params_ref="pair_coeff 1 1 0.2 3.4\n")
    assert nets.entry(proj, 3) is None
    with pytest.raises(nets.NetworkError, match="network 1"):
        nets.add(proj, 1, _Sys(), _FF(), "equil.data", "ff.params", "x")
    # an exported cure bundle for replica 3 shows as pending until it is imported
    d = proj.path("system", "cure_jobs", "J3")
    d.mkdir(parents=True)
    (d / "replica_network.json").write_text(json.dumps({"k": 3}))
    assert nets.pending_cures(proj) == {3: "J3"}
    assert nets.replicas(proj, 3, "equil.data", "ff.params", cur)[2]["pending"] == "J3"


def test_replica_seeds_follow_network_one():
    spec = {"pack_seed": 1234, "settings": {"seed": 4928459}}
    assert nets.seeds(spec, 2) == (1235, 4928460) and nets.seeds(spec, 3) == (1236, 4928461)


# --------------------------------------------------------------------------- a local run (LAMMPS)
@pytest.mark.slow
@pytest.mark.lammps
def test_a_property_protocol_runs_here_as_a_group_with_its_record(tmp_path):
    proj = Project.create(tmp_path / "p", "x")
    st, files = _argon(tmp_path)
    vals = dict(T_start=300.0, T_high=300.0, T_low=280.0, step=10.0, ps_per_step=1.0, heat_ps=1.0, hold_ps=1.0)
    out = ex.run_property_local(proj, TgScan(), vals, st, {}, [files, files], threads=2)
    assert [j["status"] for j in out["jobs"]] == ["completed", "completed"]
    rows = {j["id"]: j for j in proj.jobs()}
    for j in out["jobs"]:
        prov = json.loads(rows[j["job"]]["provenance"])
        assert prov["protocol"]["id"] == "tg_scan" and prov["smoke"]["passed"]
        summ = json.loads(rows[j["job"]]["summary"])
        assert "protocol_result" in summ or "protocol_error" in summ             # analysed (3 points may not fit)
    g = proj.group(out["group"])
    assert g["property"] == "tg_scan" and g["seeds"] == [9101, 9102] and len(g["jobs"]) == 2


# --------------------------------------------------------------------------- reference case: the vitrimer
VITRIMER = Path(__file__).parent.parent / ".demo" / "vitrimer"


@pytest.mark.skipif(not (VITRIMER / "structures" / "react_models").is_dir(), reason="needs the local vitrimer project")
def test_the_exchange_context_from_the_recipe_is_what_ran_on_the_cluster(tmp_path):
    import copy

    from molforge.core.react import recipes as rc
    from tests.test_property_protocols import FIX, _exchange_ctx
    proj = Project.open(VITRIMER)
    fits = [json.loads(f.read_text()) for f in sorted(proj.path("structures", "fits").glob("*.json"))]
    recipe = rc.epoxy_disulfide(amine_model="CSSc1ccc(N)cc1", epoxy_model="C1OC1COc1ccccc1")
    spec = {"recipe": rc.recipe_to_dict(recipe), "charge_method": "resp", "fits": fits}
    amine = copy.deepcopy(nets.prepare(proj, spec).mol["amine"])     # holds the S-S bond: the type set is enough
    ctx, files = nets.exchange_context(proj, spec, amine, tmp_path)
    ran = _exchange_ctx((FIX / "vitrimer_step_on_exported.in").read_text(encoding="utf-8"))
    assert {k: ctx[k] for k in ran} == ran
    bundle = VITRIMER / "bundles" / "20261123-142834-cbaa2a"
    for n, f in files.items():
        assert f.read_text() == (bundle / n).read_text(), n


def test_preflight_refuses_exchange_templates_with_no_site_in_the_network(tmp_path):
    """2026-11-24: templates whose model compounds do not look like the network (the acetyl transesterification
    models on an adipate network) match nothing, and the run exchanged nothing while every check passed."""
    proj = Project.create(tmp_path / "p", "x")
    refs.set(proj, "tg", {"Tg_K": 400.0, "source": "test"})
    st, ctx = _vitrimer()
    files = _inputs(tmp_path / "in")
    none = {"exchange": {**ctx["exchange"], "site_check": {"templates": 16, "with_site": [], "without_site": ["a"]}}}
    rep = pf.preflight(proj, StepStrain(), {}, st, none, _reps(files))
    ex_check = next(c for c in rep["checks"] if c["name"] == "Exchange")
    assert ex_check["level"] == "error" and "none of the 16 exchange templates" in ex_check["text"] and not rep["ready"]
    some = {"exchange": {**ctx["exchange"], "site_check": {"templates": 16, "with_site": ["a", "b"], "without_site": []}}}
    ok = next(c for c in pf.preflight(proj, StepStrain(), {}, st, some, _reps(files))["checks"] if c["name"] == "Exchange")
    assert ok["level"] == "ok" and "2 of 16 templates have a site now" in ok["text"]
