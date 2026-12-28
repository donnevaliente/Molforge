"""ADR-0023 step 2: measured speeds, the core rule, the export guards (charges, Tg gate, smoke test with a recorded
skip, cost or pilot) and the bundles they produce."""
import json
from pathlib import Path

import pytest

from molforge.core.project import Project
from molforge.core.protocol import export as ex
from molforge.core.protocol import smoke as sm
from molforge.core.protocol.properties import Pilot, StepStrain, TgScan
from molforge.core.protocol.script import Settings
from molforge.core.protocol.stages import RawBlock
from molforge.core.remote import speeds as sp
from tests.test_bundle import _profile
from tests.test_property_protocols import FIX, _exchange_ctx, _settings

LOGS = Path(__file__).parent / "fixtures" / "logs"


def test_runs_are_read_from_cluster_logs_with_their_kind():
    gk = sp.runs_from_log((LOGS / "pilot16_speed_gk.lammps").read_text(encoding="utf-8"))
    assert [(r["procs"], r["kind"], r["steps"], r["atoms"]) for r in gk if r["steps"] >= 20000] == \
        [(16, "exchange", 50000, 4032)]
    assert gk[-1]["ns_per_day"] == pytest.approx(33.464)
    heat = [r for r in sp.runs_from_log((LOGS / "tg16_heat.lammps").read_text(encoding="utf-8"))]
    assert [(r["kind"], r["steps"]) for r in heat] == [("md", 150000), ("md", 350000)]


def _log(cores: int, atoms: int, nsd: float, exchange: bool = False) -> str:
    fix = "fix rxn all bond/react stabilization yes statted 0.03\n" if exchange else ""
    return (f"{fix}run 100000\nLoop time of 300.0 on {cores} procs for 100000 steps with {atoms} atoms\n\n"
            f"Performance: {nsd} ns/day, 0.5 hours/ns\n")


def _seed(tmp_path, table: dict):
    for (cores, kind), nsd in table.items():
        d = tmp_path / f"job_{cores}_{kind}"
        d.mkdir(parents=True)
        (d / "run.lammps").write_text(_log(cores, 4032, nsd, kind == "exchange"))
        sp.harvest("mock", d, d.name)


PILOT = {(8, "md"): 28.96, (16, "md"): 48.56, (32, "md"): 75.94,
         (8, "exchange"): 22.42, (16, "exchange"): 33.46, (32, "exchange"): 38.92}


def test_the_core_rule_picks_what_the_pilot_picked(tmp_path):
    _seed(tmp_path, PILOT)
    assert sp.choose_cores("mock", "md", 4032)[0] == 16              # +19 % SUs per ns: within 20 %
    assert sp.choose_cores("mock", "exchange", 4032)[0] == 8         # 16 cores would cost +34 %
    s = sp.lookup("mock", 16, "md", 4400)                            # within 30 %: scaled by atom count
    assert s.ns_per_day == pytest.approx(48.56 * 4032 / 4400)
    assert sp.lookup("mock", 16, "md", 8000) is None and sp.lookup("other", 16, "md", 4032) is None
    sp.harvest("mock", tmp_path / "job_8_md", "job_8_md")            # the same logs are not counted twice
    assert len(sp.load()["entries"]) == 6


def test_the_core_rule_has_a_two_percent_tolerance(tmp_path):
    # the registry's md speeds: 16 cores costs +20.8 % SUs per ns over 8; within 20 +- 2 % the faster count wins
    _seed(tmp_path, {(8, "md"): 30.48, (16, "md"): 50.47, (32, "md"): 75.94})
    assert sp.choose_cores("mock", "md", 4032)[0] == 16
    d = tmp_path / "slow16"
    d.mkdir()
    (d / "run.lammps").write_text(_log(16, 4032, 48.0))             # median 16-core speed now +23 %: over the limit
    sp.harvest("mock", d, "slow16")
    assert sp.lookup("mock", 16, "md", 4032).ns_per_day == pytest.approx((50.47 + 48.0) / 2)
    assert sp.choose_cores("mock", "md", 4032)[0] == 8


def test_atoms_from_a_data_file_header(tmp_path):
    (tmp_path / "d.data").write_text("LAMMPS data\n\n4032 atoms\n4256 bonds\n")
    assert sp.atoms_in_data(tmp_path / "d.data") == 4032


# --------------------------------------------------------------------------- export guards
def _inputs(tmp_path, charges="RESP (HF/6-31G*)", n=3) -> list[dict]:
    out = []
    for k in range(n):
        d = tmp_path / f"net{k + 1}"
        d.mkdir(parents=True)
        (d / "equil.data").write_text("LAMMPS data (test)\n\n4032 atoms\n")
        (d / "ff.params").write_text(f"# MolForge parameters\n# Charges: {charges}\n")
        files = {"equil.data": d / "equil.data", "ff.params": d / "ff.params"}
        for f in ("disulfide_metathesis_pre.mol", "disulfide_metathesis_post.mol", "disulfide_metathesis.map"):
            (d / f).write_text("# template (test)\n")
            files[f] = d / f
        out.append(files)
    return out


def _vitrimer():
    on = (FIX / "vitrimer_step_on_exported.in").read_text(encoding="utf-8")
    return _settings(on), {"exchange": _exchange_ctx(on)}


def test_export_refuses_preview_charges_missing_tg_and_an_empty_skip_reason(tmp_path):
    proj = Project.create(tmp_path / "p", "x")
    st, ctx = _vitrimer()
    kw = dict(profile=_profile(), account="hpc_test_2026", skip_smoke="test", skip_noise_pilot="stub data files: nothing to sample")
    with pytest.raises(ex.ExportRefused, match="Gasteiger"):
        ex.export_property(proj, StepStrain(), {}, st, ctx, _inputs(tmp_path / "a", "Gasteiger"), tg=(520.0, "x"), **kw)
    with pytest.raises(ex.ExportRefused, match="needs the system's Tg"):
        ex.export_property(proj, StepStrain(), {}, st, ctx, _inputs(tmp_path / "b"), **kw)
    with pytest.raises(ex.BelowTg, match="Tg \\+ 50 K"):
        ex.export_property(proj, StepStrain(), {"T": 550.0}, st, ctx, _inputs(tmp_path / "c"), tg=(520.0, "Tg scan"),
                           **kw)
    _seed(tmp_path, PILOT)
    with pytest.raises(ex.ExportRefused, match="needs a reason"):
        ex.export_property(proj, StepStrain(), {}, st, ctx, _inputs(tmp_path / "d"), tg=(520.0, "x"),
                           profile=_profile(), account="hpc_test_2026", skip_smoke=" ", skip_noise_pilot="stub data files: nothing to sample")
    with pytest.raises(ex.ExportRefused, match="account"):
        ex.export_property(proj, StepStrain(), {}, st, ctx, _inputs(tmp_path / "e"), tg=(520.0, "x"),
                           profile=_profile(), account="", skip_smoke="test")


def test_no_measured_speed_means_a_pilot(tmp_path):
    proj = Project.create(tmp_path / "p", "x")
    st, ctx = _vitrimer()
    with pytest.raises(ex.NeedPilot, match="pilot"):
        ex.export_property(proj, TgScan(), {}, st, ctx, _inputs(tmp_path / "a"), profile=_profile(),
                           account="hpc_test_2026", skip_smoke="test", skip_noise_pilot="stub data files: nothing to sample")
    pil = ex.export_pilot(proj, st, ctx, _inputs(tmp_path / "b", n=1)[0], _profile(), "hpc_test_2026", 600.0,
                          exchange=True, skip_smoke="test")
    assert [p["cores"] for p in pil] == [8, 16, 32]
    (job,) = Pilot().jobs(st, ctx, T=600.0, exchange=1)
    assert job.ns == pytest.approx({"md": 0.06, "exchange": 0.05})


def test_step_strain_export_writes_everything_the_guards_promise(tmp_path):
    proj = Project.create(tmp_path / "p", "x")
    st, ctx = _vitrimer()
    _seed(tmp_path, PILOT)
    s = ex.export_property(proj, StepStrain(), {}, st, ctx, _inputs(tmp_path / "in"), _profile(), "hpc_test_2026",
                           tg=(514.0, "Tg scan, bilinear, docs/phase3b.md §9"), skip_smoke="unit test: no LAMMPS run",
                           skip_noise_pilot="stub data files: nothing to sample")
    assert [(j["replica"], j["name"], j["cores"]) for j in s["jobs"]] == \
        [(1, "off", 16), (1, "on", 8), (2, "off", 16), (2, "on", 8), (3, "off", 16), (3, "on", 8)]
    # pilot speeds: off 30.63 ns (with the paired 10.01 ns baseline) at 48.56 ns/day x 16 cores; on 0.61 ns md (8 cores)
    # + 20.01 ns exchange (the paired baseline has exchange too) at 22.42
    assert s["jobs"][0]["SU"] == pytest.approx((30.63 / 48.56 * 24 + 0.05) * 16, abs=0.1)
    assert s["jobs"][1]["SU"] == pytest.approx((0.61 / 28.96 * 24 + 20.01 / 22.42 * 24 + 0.05) * 8, abs=0.1)
    on = Path(s["jobs"][1]["folder"])
    names = sorted(p.name for p in on.iterdir())
    assert {"cont_on30.in", "continue.sh", "in.protocol", "equil.data", "disulfide_metathesis.map"} <= set(names)
    readme = (on / "README.txt").read_text(encoding="utf-8")
    assert "Smoke test: SKIPPED by the user (unit test: no LAMMPS run)" in readme
    assert "--extend-ns 10" in readme and f"cd /work/alice/molforge/{s['jobs'][1]['job']}" in readme
    assert "hpc_test_2026" in readme and "Wall time requested" in readme
    off = Path(s["jobs"][0]["folder"])
    assert {"cont_base.in", "cont_off20.in", "cont_off30.in"} <= {p.name for p in off.iterdir()}
    assert "--extend-ns" not in (off / "README.txt").read_text(encoding="utf-8")
    # an exchange hold checkpoints every 0.1 ns and retries in the job after a lost bond (user 2026-12-27)
    assert "retry.sh" in names and "retry.sh" not in {p.name for p in off.iterdir()}
    slurm = (on / "job.slurm").read_text(encoding="utf-8")
    assert 'bash retry.sh "$molforge_try"' in slurm and '-in "in.retry.$molforge_try"' in slurm
    assert "round(0.1*1000000/v_" in (on / "in.protocol").read_text(encoding="utf-8")
    assert "round(0.1*1000000/v_" not in (off / "in.protocol").read_text(encoding="utf-8")
    assert "up to 3 times" in readme
    row = next(j for j in proj.jobs() if j["id"] == s["jobs"][1]["job"])
    prov = json.loads(row["provenance"])
    assert prov["protocol"]["id"] == "step_strain" and prov["smoke"] == {"skipped": "unit test: no LAMMPS run"}
    assert prov["protocol"]["tg_check"]["Tg"] == 514.0 and prov["bundle"] is True
    # the feasibility check (ADR-0028 §4): its verdict and the noise pilot's skip in the README and the run record
    assert "Feasibility check (ADR-0028): two-strain difference" in readme
    assert "Noise pilot: skipped: stub data files: nothing to sample" in readme
    f = prov["protocol"]["feasibility"]
    assert f["pilot"].startswith("skipped") and [q["quantity"] for q in f["quantities"]][0].startswith("two-strain")
    assert s["feasibility"] == f


# --------------------------------------------------------------------------- the smoke test itself (LAMMPS)
def _argon(tmp_path) -> tuple[Settings, dict]:
    """64 Lennard-Jones argon atoms: the smallest system every stage kind runs on."""
    lines = ["LAMMPS data (argon, test)", "", "64 atoms", "1 atom types", "",
             "0.0 16.0 xlo xhi", "0.0 16.0 ylo yhi", "0.0 16.0 zlo zhi", "", "Masses", "", "1 39.948", "",
             "Atoms # full", ""]
    k = 0
    for i in range(4):
        for j in range(4):
            for m in range(4):
                k += 1
                lines.append(f"{k} {k} 1 0.0 {4 * i + 2.0} {4 * j + 2.0} {4 * m + 2.0}")
    (tmp_path / "ar.data").write_text("\n".join(lines) + "\n")
    (tmp_path / "ar.params").write_text("# Charges: none (Lennard-Jones test)\npair_coeff 1 1 0.238 3.405\n")
    st = Settings(styles=["units           real", "atom_style      full", "pair_style      lj/cut 7.5"],
                  data_file="ar.data", params_file="ar.params")
    return st, {"ar.data": tmp_path / "ar.data", "ar.params": tmp_path / "ar.params"}


@pytest.mark.slow
@pytest.mark.lammps
def test_smoke_test_passes_and_catches_a_failure_at_the_end(tmp_path):
    st, files = _argon(tmp_path)
    (off,) = StepStrain().jobs(st, {}, exchange=0, T=300.0, T_start=300.0)
    rec = sm.run_smoke("off", off.protocol, files, tmp_path / "smoke_ok", threads=2)
    assert rec["passed"] and rec["lammps"] and (tmp_path / "smoke_ok" / "ckpt_off30_5010.data").exists()
    (scan,) = TgScan().jobs(st, {}, T_start=300.0, T_high=300.0, T_low=200.0)
    assert sm.run_smoke("scan", scan.protocol, files, tmp_path / "smoke_tg", threads=2)["passed"]
    # ADR-0028: the liquid-validation job (NPT until settled, production) and the noise pilot
    from molforge.core.protocol.properties import LiquidValidation, NoisePilot
    (liq,) = LiquidValidation().jobs(st, {}, T=120.0)
    assert sm.run_smoke("liquid", liq.protocol, files, tmp_path / "smoke_liq", threads=2)["passed"]
    assert "MOLFORGE_PRODUCTION_DONE" in (tmp_path / "smoke_liq" / "log.lammps").read_text(encoding="utf-8")
    (nz,) = NoisePilot().jobs(st, {}, T=120.0, npt=1)
    assert sm.run_smoke("noise", nz.protocol, files, tmp_path / "smoke_noise", threads=2)["passed"]
    # ADR-0029: the tensile test, the elastic constants (at T and minimised) and the shape-memory cycle
    from molforge.core.protocol.properties import ElasticConstants, ShapeMemory, Tensile
    for proto, kw in ((Tensile(), {}), (ElasticConstants(), {}), (ElasticConstants(), {"minimise": 1}),
                      (ShapeMemory(), {"T_high": 150.0, "T_low": 60.0, "T_start": 150.0, "exchange": 0})):
        for j in proto.jobs(st, {}, **({"T": 100.0, "T_start": 100.0} if proto.id != "shape_memory" else {}), **kw):
            d = tmp_path / f"smoke_{proto.id}_{j.name}_{kw.get('minimise', 0)}"
            assert sm.run_smoke(j.name, j.protocol, files, d, threads=2)["passed"], proto.id
    import numpy as np
    phases = np.loadtxt(tmp_path / "smoke_shape_memory_off_0" / "sm_off.dat", ndmin=2)
    assert phases[:, 2].max() > 0 and {2.0, 7.0} <= set(phases[:, 1])            # it deformed; every phase ran
    # a command that fails only after every run (as the f_rxn fault of 2026-11-23 did)
    off.protocol.blocks.append(RawBlock("thermo_style    custom step f_nonexistent\nrun 0"))
    with pytest.raises(sm.SmokeFailed, match="nonexistent|ERROR"):
        sm.run_smoke("off", off.protocol, files, tmp_path / "smoke_bad", threads=2)
