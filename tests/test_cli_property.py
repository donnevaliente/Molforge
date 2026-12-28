"""``molforge property list | analyse | check`` (ADR-0028 §6): the modules, a group's versions and a re-analysis, a
run folder outside a group, a folder that lacks a file, and the feasibility check with its exit code."""
from __future__ import annotations

import pytest
from typer.testing import CliRunner

from molforge.cli import app
from molforge.core import properties as props

run = CliRunner()


def _invoke(args):
    return run.invoke(app, [str(a) for a in args])


def test_property_list_names_every_module_with_its_settings_and_files():
    r = _invoke(["property", "list"])
    assert r.exit_code == 0, r.output
    for pid in props.PROPERTIES:
        assert pid in r.output
    assert "analysis low_shifts = 4" in r.output and "needs (scan) tg_density.dat" in r.output
    assert "needs (liquid) log.lammps" in r.output


def test_property_analyse_reports_versions_and_saves_a_reanalysis(tmp_path):
    from tests.test_gui_property_results import _tg_group
    proj, gid, dirs = _tg_group(tmp_path)
    r = _invoke(["property", "analyse", proj.root, gid])
    assert r.exit_code == 0, r.output
    assert r.output.startswith("Shown: import-time result; why: the default") and "Tg (bilinear):" in r.output
    r = _invoke(["property", "analyse", proj.root, gid, "--set", "low_shifts=2", "--export", tmp_path / "out"])
    assert r.exit_code == 0, r.output
    assert "saved re-analysis 1: analysis/properties/" in r.output and "Shown: re-analysis 1" in r.output
    assert "Versions: 2" in r.output and (tmp_path / "out" / f"tg_scan_{gid}_v1.json").exists()
    r = _invoke(["property", "analyse", proj.root, gid, "--version", "0"])
    assert "Shown: import-time result" in r.output and "Versions: 2" in r.output
    r = _invoke(["property", "analyse", proj.root, dirs[0], "--module", "weld"])
    assert r.exit_code == 3 and "eq.data" in r.output
    r = _invoke(["property", "analyse", proj.root, dirs[0]])
    assert r.exit_code == 2 and "--module" in r.output


def test_property_check_reports_the_verdict(tmp_path):
    from tests.test_gui_property import _argon_project
    proj, _files, _p = _argon_project(tmp_path)
    r = _invoke(["property", "check", proj.root, "liquid_validation", "--skip-pilot", "a unit test"])
    assert r.exit_code == 0, r.output
    assert "64 atoms, 3 replicas; noise pilot skipped: a unit test" in r.output
    assert "density: the SE is not known yet" in r.output and "verdict: info" in r.output
    r = _invoke(["property", "check", proj.root, "nonsense"])
    assert r.exit_code == 2 and "no property protocol" in r.output


def test_property_export_writes_bundles_with_every_guard(tmp_path):
    """``molforge property export``: the window's Export Bundles from a terminal. A job script edited on the Protocol
    page is used; the Tg gate and an empty skip reason are refused with exit codes; the bundles name the account."""
    import json

    from molforge.core.protocol import export as ex
    from molforge.core.protocol.properties import PROTOCOLS
    from molforge.core.remote import allocations
    from tests.test_bundle import _profile
    from tests.test_gui_property import _argon_project, _speeds
    proj, _files, p = _argon_project(tmp_path)
    _profile().save()
    allocations.set_balance("hpc_test_2026", 500.0, "2026-11-01")
    _speeds(tmp_path)
    proto = PROTOCOLS["tg_scan"]()
    job = ex.replica_jobs(proto, p.settings, {}, proto.values(), int(proto.values()["seed"]))[0]
    ed = proj.path("protocol", "property", "tg_scan", f"in.{job.name}")
    ed.parent.mkdir(parents=True, exist_ok=True)
    ed.write_text(job.script().replace("# MolForge", "# MolForge (edited)", 1) + "\n# edited by hand\n",
                  encoding="utf-8")
    base = ["property", "export", proj.root, "tg_scan", "--cluster", "mock", "--account", "hpc_test_2026",
            "--skip-pilot", "a unit test"]
    r = _invoke([*base, "--skip-smoke", " "])
    assert r.exit_code == 3 and "needs a reason" in r.output
    r = _invoke([*base, "--skip-smoke", "a unit test without LAMMPS"])
    assert r.exit_code == 0, r.output
    assert f"job {job.name}: the script edited on the Protocol page is used" in r.output
    assert "3 bundle(s) in bundles/" in r.output and "SUs on hpc_test_2026" in r.output
    rows = [j for j in proj.jobs() if j["name"] == f"tg_scan_{job.name}"]
    assert len(rows) == 3
    prov = json.loads(rows[0]["provenance"])
    assert prov["protocol"]["edited"] is True and prov["smoke"] == {"skipped": "a unit test without LAMMPS"}
    assert "# edited by hand" in proj.path("bundles", rows[0]["id"], "in.protocol").read_text()
    # a relaxation hold needs a Tg; --tg needs its source
    r = _invoke(["property", "export", proj.root, "step_strain", "--cluster", "mock", "--account", "hpc_test_2026",
                 "--set", "exchange=0", "--skip-smoke", "x", "--skip-pilot", "x"])
    assert r.exit_code == 3 and "needs the system's Tg" in r.output
    r = _invoke(["property", "export", proj.root, "step_strain", "--cluster", "mock", "--account", "hpc_test_2026",
                 "--set", "exchange=0", "--tg", "400"])
    assert r.exit_code == 2 and "--tg-source" in r.output
    r = _invoke(["property", "export", proj.root, "tg_scan", "--cluster", "nowhere", "--account", "a"])
    assert r.exit_code == 2 and "no cluster profile" in r.output


def test_property_export_fills_in_the_tg_before_writing_the_scripts(tmp_path):
    """The thermal expansion's temperatures are relative to Tg. The command line wrote the job scripts before it
    filled in the project's Tg (or --tg), so every thermal-expansion export ended in a traceback (2026-12-09, the
    epoxy α bundles); without any Tg it is refused in one line."""
    from molforge.core.remote import allocations
    from tests.test_bundle import _profile
    from tests.test_gui_property import _argon_project, _speeds
    proj, _files, _p = _argon_project(tmp_path)
    _profile().save()
    allocations.set_balance("hpc_test_2026", 500.0, "2026-11-01")
    _speeds(tmp_path)
    base = ["property", "export", proj.root, "thermal_expansion", "--cluster", "mock", "--account", "hpc_test_2026",
            "--set", "aniso=0", "--skip-smoke", "a unit test without LAMMPS", "--skip-pilot", "a unit test"]
    r = _invoke(base)
    assert r.exit_code == 3 and "needs the system's Tg" in r.output and "Traceback" not in r.output
    assert r.exception is None or isinstance(r.exception, SystemExit)
    r = _invoke([*base, "--tg", "300", "--tg-source", "a unit test"])
    assert r.exit_code == 0, r.output
    assert "3 bundle(s) in bundles/" in r.output
    job = next(j for j in proj.jobs() if j["name"].startswith("thermal_expansion_"))
    script = proj.path("bundles", job["id"], "in.protocol").read_text(encoding="utf-8")
    assert "150" in script and "270" in script   # Tg − 150 K and Tg − 30 K


def test_property_export_speed_pilot_writes_the_three_pilot_bundles(tmp_path):
    """With no measured speed for a system's size the export is refused and asks for the pilot; the command line had
    no way to export it (only the window's Export Pilot), so a 10 000-atom box could not be sized from a terminal
    (2026-12-09, the epoxy on cellulose). --speed-pilot writes the 8/16/32-core bundles on the named account."""
    from molforge.core.remote import allocations
    from tests.test_bundle import _profile
    from tests.test_gui_property import _argon_project
    proj, _files, _p = _argon_project(tmp_path)
    _profile().save()
    allocations.set_balance("hpc_test_2026", 500.0, "2026-11-01")
    base = ["property", "export", proj.root, "liquid_validation", "--cluster", "mock", "--account", "hpc_test_2026",
            "--skip-smoke", "a unit test without LAMMPS", "--skip-pilot", "a unit test"]
    r = _invoke(base)
    assert r.exit_code == 3 and "--speed-pilot" in r.output
    r = _invoke([*base, "--speed-pilot"])
    assert r.exit_code == 0, r.output
    assert "3 pilot bundle(s) in bundles/" in r.output and "SUs on hpc_test_2026" in r.output
    rows = [j for j in proj.jobs() if j["name"].startswith("pilot_")]
    assert sorted(j["name"] for j in rows) == ["pilot_16cores", "pilot_32cores", "pilot_8cores"]
    for j in rows:
        assert "hpc_test_2026" in proj.path("bundles", j["id"], "job.slurm").read_text(encoding="utf-8")


@pytest.mark.lammps
def test_property_smoke_runs_replica_one_scaled_down(tmp_path):
    from tests.test_gui_property import _argon_project
    proj, _files, _p = _argon_project(tmp_path)
    r = _invoke(["property", "smoke", proj.root, "tg_scan", "--threads", "2"])
    assert r.exit_code == 0, r.output
    assert "- scan: passed" in r.output


def test_property_analyse_makes_a_result_for_a_group_whose_summary_failed_at_import(tmp_path):
    """A group whose summary step crashed at import has an empty import-time result: analyse re-analyses it with the
    module's defaults and says why, rather than showing an empty report (UFF benzene, 2026-12-13)."""
    import sqlite3

    from tests.test_gui_property_results import _tg_group
    proj, gid, dirs = _tg_group(tmp_path)
    con = sqlite3.connect(proj.root / ".molforge" / "jobs.sqlite")
    con.execute("update job_groups set summary = NULL where id = ?", (gid,))
    con.commit()
    con.close()
    r = _invoke(["property", "analyse", proj.root, gid])
    assert r.exit_code == 0, r.output
    assert "the group had no result (its summary failed at import); saved re-analysis 1" in r.output
    assert "why: the import-time result is empty" in r.output and "Tg (bilinear):" in r.output
    r = _invoke(["property", "analyse", proj.root, gid])                  # now it has one: shown, none made
    assert "saved re-analysis" not in r.output and "Shown: re-analysis 1" in r.output
    assert "why: the import-time result is empty (its summary failed at import); the newest re-analysis" in r.output
    r = _invoke(["property", "analyse", proj.root, gid, "--version", "0"])
    assert "(no result: the summary failed at import" in r.output


def test_property_gas_refuses_a_group_that_is_not_a_liquids(tmp_path):
    """``molforge property gas`` runs only on a liquid group (its gas phase needs the temperature and the liquid
    setting); a Tg group is refused with exit code 2 and nothing is run."""
    from tests.test_gui_property_results import _tg_group
    proj, gid, dirs = _tg_group(tmp_path)
    r = _invoke(["property", "gas", proj.root, gid])
    assert r.exit_code == 2, r.output
    assert "not a liquid group" in r.output or "no packed box" in r.output
    assert not (proj.root / "jobs" / "gas_local").exists()
