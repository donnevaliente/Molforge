"""Property modules (ADR-0028): every protocol has its module, each protocol writes what its module needs, analysis
settings are checked and recorded, a run that lacks a file is refused with the setting that writes it, and the
reference cases come out as before (the Tg scans in test_protocol_analysis; the 2026-11-24 step-strain jobs here,
from the local .demo project, which is not in git: skipped without it)."""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pytest

from molforge.core import properties as props
from molforge.core.protocol import analysis as an
from molforge.core.protocol.properties import (
    PROTOCOLS,
    ElasticConstants,
    ExchangeRate,
    LiquidValidation,
    ShapeMemory,
    StepStrain,
    Tensile,
    TgScan,
    Weld,
)

from .test_property_protocols import FIX, _exchange_ctx, _settings


def _jobs(pid: str):
    ran = (FIX / "vitrimer_step_on_exported.in").read_text(encoding="utf-8")
    st, x = _settings(ran), {"exchange": _exchange_ctx(ran)}
    if pid == "tg_scan":
        return TgScan().jobs(_settings((FIX / "vitrimer_tg_ran.in").read_text(encoding="utf-8")))
    if pid == "step_strain":
        return StepStrain().jobs(st, x)
    if pid == "exchange_rate":
        return ExchangeRate().jobs(st, x)
    if pid == "liquid_validation":
        return LiquidValidation().jobs(st)
    if pid == "tensile":
        return Tensile().jobs(st)
    if pid == "elastic_constants":
        return ElasticConstants().jobs(st)
    if pid == "shape_memory":
        return ShapeMemory().jobs(st, x)
    if pid in ("thermal_expansion", "cohesive_energy"):    # ADR-0031: Tg-relative temperatures; a named liquid
        from molforge.core.protocol.properties import PROTOCOLS
        return PROTOCOLS[pid]().jobs(st, **({"Tg": 420.0} if pid == "thermal_expansion" else {"liquid": "methanol"}))
    if pid in ("self_diffusion", "viscosity", "thermal_conductivity", "dielectric_constant",
               "surface_tension", "ionic_conductivity"):                          # ADR-0033, ADR-0034: a liquid
        from molforge.core.protocol.properties import PROTOCOLS
        return PROTOCOLS[pid]().jobs(st, liquid="methanol")
    if pid in ("adhesion", "interfacial_shear"):           # ADR-0030: a box with a surface
        from molforge.core.protocol.properties import PROTOCOLS
        return PROTOCOLS[pid]().jobs(st, {"interface": {"slab_atoms": 2184}}, **({"pull": 1} if pid == "adhesion" else {}))
    if pid == "reaxff_pyrolysis":                          # ADR-0052: a box assigned to a ReaxFF potential
        from molforge.core.protocol.properties import PROTOCOLS
        return PROTOCOLS[pid]().jobs(st, {"reaxff": True, "type_elements": "C H O N"})
    if pid == "creep":                                     # ADR-0040: stresses need a yield, or MPa
        from molforge.core.protocol.properties import PROTOCOLS
        return PROTOCOLS[pid]().jobs(st, stresses_MPa="40,80")
    return Weld().jobs(st, {**x, "weld": {"n_a": 2016}, "barostat": "z"})


def test_every_property_protocol_has_its_module():
    """Every protocol has its module; a module with no protocol reads folders another command makes (sorption:
    ``molforge sorption``'s runs, ADR-0039; gas transport: a ``gas-transport`` bundle, ADR-0047)."""
    folder_only = {pid for pid, cls in props.PROPERTIES.items() if cls.protocol is None}
    assert folder_only == {"sorption", "gas_transport"}
    assert set(props.PROPERTIES) - folder_only == set(PROTOCOLS)
    for pid, cls in props.PROPERTIES.items():
        if pid in folder_only:
            continue
        assert cls.protocol is PROTOCOLS[pid] and cls.id == pid and cls.name == PROTOCOLS[pid].name


@pytest.mark.parametrize("pid", sorted(PROTOCOLS))
def test_each_protocol_writes_every_file_its_module_needs(pid):
    """ADR-0028 §2: at the protocol's defaults, every file the module reads (not the optional ones) is written by the
    job's own script."""
    m = props.module(pid)
    run = m.protocol().values(**({"stresses_MPa": "40,80"} if pid == "creep" else {}))
    for job in _jobs(pid):
        text = job.script()
        for n in m.needs(run, job.name):
            if n.optional or n.pattern == "log.lammps":          # LAMMPS writes its own log
                continue
            rx = re.escape(n.pattern).replace(r"\*", r"[A-Za-z0-9_]*")
            assert re.search(rx, text), f"{pid} {job.name}: {n.pattern} is never written"


def _tg_folder(folder: Path, seed: int = 1) -> dict:
    """A synthetic cooling scan: a rubber above 450 K, a glass below, 100 noisy samples per 10 K step; its run
    settings."""
    run = {**TgScan().values(), "T_high": 600.0, "T_low": 300.0, "step": 10.0, "ps_per_step": 1.0, "avg_ps": 0.01}
    rng = np.random.default_rng(seed)
    rows, step = [], 0
    for T in [600.0 - 10 * k for k in range(31)]:
        v = 0.9 + (2.0e-4 if T > 450 else 1.0e-4) * (T - 450)
        for _ in range(100):
            step += 10
            rows.append((step, T, 1.0 / (v + rng.normal(0, 2e-4))))
    folder.mkdir(parents=True, exist_ok=True)
    np.savetxt(folder / "tg_density.dat", rows)
    return run


def test_analysis_settings_are_checked_and_a_change_is_recorded(tmp_path):
    m = props.module("tg_scan")
    with pytest.raises(KeyError, match="unknown analysis setting"):
        m.analysis_values({"window": 3})
    assert m.is_default(m.analysis_values()) and not m.is_default(m.analysis_values({"low_shifts": 2}))
    run = _tg_folder(tmp_path)
    rec = {"id": "tg_scan", "job": "scan", "settings": run, "charges": "RESP HF/6-31G*"}
    a = m.analyse(tmp_path, rec)
    assert a["module"] == "tg_scan" and a["analysis_default"] and a["charges"] == "RESP HF/6-31G*"
    assert a["bilinear"]["Tg"] == pytest.approx(450.0, abs=6.0)
    b = m.analyse(tmp_path, rec, {"low_shifts": 2, "high_shifts": 1})
    assert not b["analysis_default"] and len(b["sensitivity"]["ranges"]) < len(a["sensitivity"]["ranges"])
    g = m.summary(None, [b | {"replica": 1}, b | {"replica": 2}], {"low_shifts": 2, "high_shifts": 1})
    lines = m.report(g)
    assert g["labels"]["cooling_rate_K_per_ns"] == pytest.approx(10000.0) and g["labels"]["replicas"] == 2
    assert any(ln.startswith("Tg (bilinear)") for ln in lines)
    assert lines[-1].startswith("analysis settings changed from the defaults: low_shifts 2, high_shifts 1")


def test_a_run_missing_a_file_is_refused_with_the_setting_that_writes_it(tmp_path):
    """A weld job without the stack's end state would have counted no crossing bonds, so its baseline check passed on
    no data; the module refuses it instead."""
    (tmp_path / "eq.data").write_text("x")
    for side in "ab":
        (tmp_path / f"profile_{side}_weld_off.dat").write_text("x")
    rec = {"id": "weld", "job": "off", "settings": {**Weld().values(), "pull": 0}}
    with pytest.raises(props.NeedsMissing, match=r"weld_off\.data"):
        an.analyse_job(tmp_path, rec)
    rec = {"id": "exchange_rate", "job": "T600", "settings": ExchangeRate().values()}
    with pytest.raises(props.NeedsMissing, match=r"bonds\.x600\.dump .*written with bond_dump_ps"):
        an.analyse_job(tmp_path, rec)
    assert an.analyse_job(tmp_path, {"id": "density"}) is None


def test_old_results_are_read_by_their_kind():
    assert isinstance(props.for_result({"kind": "tg"}), props.PROPERTIES["tg_scan"])
    assert isinstance(props.for_result({"kind": "weld"}), props.PROPERTIES["weld"])
    assert props.for_result({"kind": "density"}) is None


def test_a_reanalysis_is_a_new_version_and_the_import_result_stays(tmp_path):
    from molforge.core.project import Project
    from molforge.core.properties import reanalyse as ra
    proj = Project.create(tmp_path / "p", git=False)
    gid = proj.create_group("tg", "tg_scan", [1, 2])
    for k in (1, 2):
        jb = proj.stage_job(f"scan {k}", {}, group_id=gid, replica=k)
        run = _tg_folder(jb.dir, seed=k)
        rec = {"id": "tg_scan", "job": "scan", "settings": run}
        jb.update("completed", "", provenance={"protocol": rec},
                  summary={"protocol_result": an.analyse_job(jb.dir, rec)})
    first = an.group_summary(proj, gid)
    assert first["analysis_default"] and first["jobs_completed"] == 2
    out = ra.reanalyse(proj, gid, {"low_shifts": 2})
    assert out["version"] == 1 and out["file"].exists() and not out["summary"]["analysis_default"]
    assert ra.reanalyse(proj, gid, {"high_shifts": 1})["version"] == 2
    s = proj.group(gid)["summary"]
    assert s["analysis_default"] and s["bilinear"] == first["bilinear"]          # the import-time result is kept
    assert [v["version"] for v in ra.versions(proj, gid)] == [1, 2]
    an.group_summary(proj, gid)                                                   # a later import keeps the list
    assert [v["version"] for v in ra.versions(proj, gid)] == [1, 2]
    row = next(j for j in proj.group(gid)["jobs"] if j["replica"] == 1)
    one = ra.analyse_folder("tg_scan", proj.job_dir(row), run=run)
    assert one["bilinear"]["Tg"] == pytest.approx(first["bilinear"]["per_replica"][[j["replica"] for j in
                                                  proj.group(gid)["jobs"] if j["status"] == "completed"].index(1)])


# --------------------------------------------------------------------------- reference case: 2026-11-24 (§19)
DEMO = Path(__file__).parent.parent / ".demo" / "vitrimer"


@pytest.mark.skipif(not (DEMO / "results" / "20261123-142834-a85698" / "stress_off30.dat").exists(),
                    reason="needs the local vitrimer project's step-strain results")
def test_the_step_strain_acceptance_test_comes_out_as_reported():
    """docs/phase3b.md §19: the two-strain difference +0.7 ± 4.4 MPa and exchange on against off +2.3 ± 8.0 MPa,
    both inconclusive; KWW τ* 1.05 ± 0.39 ns; 9.9 ± 1.2 partner changes per bond."""
    from molforge.core.project import Project
    p = Project.open(DEMO)
    g = next(x for x in p.groups() if x.get("property") == "step_strain")
    m, res = props.module("step_strain"), []
    for j in p.group(g["id"])["jobs"]:
        rec = json.loads(j.get("provenance") or "{}").get("protocol")
        if j["status"] == "completed" and rec:
            folder = p.path(j["results_dir"]) if j.get("results_dir") else p.job_dir(j)
            res.append(m.analyse(folder, rec) | {"replica": j.get("replica")})
    s = m.summary(p, res)
    chk, ov = s["two_strain_check"], s["exchange"]["on_vs_off"]
    assert chk["outcome"] == "inconclusive" and ov["outcome"] == "inconclusive"
    assert "+0.69 ± 4.36 MPa" in chk["text"] and "+2.28 ± 7.95 MPa" in ov["text"]
    assert s["exchange"]["tau_partnerships_ns"] == pytest.approx((1.054, 0.395), abs=1e-3)
    assert s["exchange"]["partner_changes_per_bond"][0] == pytest.approx(9.93, abs=0.01)
    assert s["labels"]["atoms"] == 4032 and s["labels"]["replicas"] == 3
    assert [c["name"] for c in s["checks"]][:2] == ["two-strain check", "exchange on against off"]


def test_the_tg_scan_gives_alpha_away_from_tg_and_warns_when_it_cannot(tmp_path):
    """ADR-0031 §2 (user 2026-12-03): each line's α from its own fit over the steps at least margin_K from Tg, α_L =
    α_V / 3 in ppm/K; with fewer than three such steps, the bilinear slope and a warning."""
    m = props.module("tg_scan")
    res = []
    for s in (1, 2, 3):
        run = _tg_folder(tmp_path / f"r{s}", s)
        res.append(m.analyse(tmp_path / f"r{s}", {"id": "tg_scan", "job": "scan", "settings": run}))
    e = res[0]["expansion"]
    assert e["glass"]["range_K"] == [300.0, 430.0] and e["rubber"]["range_K"][0] >= 470.0
    g = m.summary(None, res)
    vals = {v["name"]: v for v in m.values(g)}
    # the synthetic glass: dv/dT 1e-4 over a mean v of 0.8915 cm³/g; the rubber: 2e-4 over 0.917
    assert vals["α_L glass (α_V / 3, isotropic assumption)"]["value"] == pytest.approx(1e-4 / 0.8915 / 3 * 1e6, rel=0.01)
    assert vals["α_L rubber (α_V / 3, isotropic assumption)"]["value"] == pytest.approx(2e-4 / 0.917 / 3 * 1e6, rel=0.01)
    assert any(c["name"] == "expansion (glass)" and "not an equilibrium one" in c["text"] for c in m.checks(g))
    run = _tg_folder(tmp_path / "r1", 1)
    wide = m.analyse(tmp_path / "r1", {"id": "tg_scan", "job": "scan", "settings": run},
                     {"margin_K": 140.0})                       # 140 K from Tg leaves only 300–310 K of glass
    assert not wide["expansion"]["glass"]["own_fit"]
    gw = m.summary(None, [wide])
    assert any(c["outcome"] == "warning" and "fewer than three steps" in c["text"] for c in m.checks(gw))


def test_tg_feasibility_without_tg_groups_does_not_blame_the_noise_pilot(monkeypatch):
    """Tg's SE comes from the scatter of earlier Tg groups, not from the noise pilot: with the pilot run and no group
    in the registry, the text says so (2026-12-12: it said "no noise pilot" beside the pilot's own result)."""
    from molforge.core.properties import feasibility as fz
    from molforge.core.properties import tg

    monkeypatch.setattr(fz, "replica_scatter", lambda *a, **k: None)
    mod = next(c for c in vars(tg).values() if isinstance(c, type) and getattr(c, "id", None) == "tg_scan"
               and c.__module__ == tg.__name__)()

    class Noise:
        def se(self, ps, atoms):
            return 0.0012

    v = mod.feasibility(None, {"T_high": 540, "ps_per_step": 200, "step": 10}, 3, 4820, {"density": Noise()})[0]
    assert v["se"] is None
    assert "no noise pilot" not in v["text"] and "no Tg scan group" in v["text"] and "± 0.0012" in v["text"]


def test_a_hyperbola_on_the_scans_edge_is_left_out_and_the_check_says_which_end_to_extend(tmp_path):
    """A hyperbola whose T0 sits on the edge of the data is not identified (analysis/tg.py): the group lists it per
    replica but leaves it out of the mean, and warns which end of the scan to extend (P(S-co-nBA), 2026-12-13)."""
    m = props.module("tg_scan")
    res = []
    for s in (1, 2, 3):
        run = _tg_folder(tmp_path / f"r{s}", s)
        res.append(m.analyse(tmp_path / f"r{s}", {"id": "tg_scan", "job": "scan", "settings": run}))
    clean = m.summary(None, res)
    assert clean["hyperbola"]["n_used"] == 3 and not any(c["name"] == "transition inside the scan"
                                                         for c in m.checks(clean))
    for r in res[:2]:
        r["hyperbola"] = {**r["hyperbola"], "Tg": 600.0, "Tg_at_edge": True}
    g = m.summary(None, res)
    h = g["hyperbola"]
    assert h["n_used"] == 1 and h["at_edge"] == 2 and h["edge_side"] == ["top"]
    assert h["Tg_mean"] == pytest.approx(res[2]["hyperbola"]["Tg"]) and h["per_replica"][:2] == [600.0, 600.0]
    w = [c for c in m.checks(g) if c["name"] == "transition inside the scan"]
    assert w and w[0]["outcome"] == "warning" and "top end" in w[0]["text"] and "upward" in w[0]["text"]
    assert "(one replica)" in g["text"]


def test_a_hyperbola_with_no_transition_is_not_blamed_on_the_scans_end(tmp_path):
    """T0 on the edge with the width at its 500 K bound: no transition the hyperbola can place, said as such."""
    m = props.module("tg_scan")
    res = []
    for s in (1, 2, 3):
        run = _tg_folder(tmp_path / f"r{s}", s)
        res.append(m.analyse(tmp_path / f"r{s}", {"id": "tg_scan", "job": "scan", "settings": run}))
    res[0]["hyperbola"] = {**res[0]["hyperbola"], "Tg": 300.0, "Tg_at_edge": True, "width_c": 500.0}
    g = m.summary(None, res)
    names = {c["name"]: c for c in m.checks(g)}
    assert g["hyperbola"]["n_used"] == 2 and "transition inside the scan" not in names
    assert names["hyperbola fit"]["outcome"] == "warning" and "no transition" in names["hyperbola fit"]["text"]


def test_a_drifting_box_does_not_add_to_every_species_d():
    """LP57 (2026-12-24): the whole box drifted 146 Å in 10 ns and every species had the same D; the analysis takes
    the box's centre of mass out first."""
    import numpy as np

    from molforge.core.properties.transport import without_drift
    rng = np.random.default_rng(1)
    f, m = 200, 40
    walk = np.cumsum(rng.normal(0, 0.1, (f, m, 3)), axis=0)
    drift = np.linspace(0, 100, f)[:, None, None] * np.array([1.0, 0.0, 0.0])
    masses = rng.uniform(5, 50, m)
    walk -= ((walk * masses[None, :, None]).sum(1) / masses.sum())[:, None, :]     # a walk with its own COM still
    got, moved = without_drift(walk + drift, masses)
    assert moved == pytest.approx(100.0) and np.allclose(got, walk)


def test_labels_take_only_a_charge_method_name():
    """The ionic conductivity's per-species charges (a dict) crashed every module's labels (user, 2026-12-24)."""
    from molforge.core.properties.base import PropertyModule
    lab = PropertyModule.labels(PropertyModule.__new__(PropertyModule),
                                [{"charges": {"Li": 0.8}, "atoms": 7036, "replica": 1},
                                 {"charges": "resp", "atoms": 7036, "replica": 2}], {})
    assert lab == {"replicas": 2, "atoms": 7036, "charges": "resp"}
