"""ADR-0023 step 4 (GUI): the Protocol page's property-protocol picker, settings form, Preflight panel and export, on
a 64-atom argon system (no network). Nothing here connects anywhere: export writes bundles only."""
from __future__ import annotations

import json

import pytest

pytest.importorskip("PySide6")
pytestmark = pytest.mark.gui


@pytest.fixture
def window(qtbot):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    yield w


def _argon_project(tmp_path):
    from molforge.core.project import Project
    from molforge.core.protocol.script import Protocol
    from molforge.core.workflow import ProjectFiles
    from tests.test_protocol_export import _argon
    proj = Project.create(tmp_path / "proj", "argon")
    st, files = _argon(proj.path("system"))
    params = proj.path("forcefield", "ar.params")
    params.parent.mkdir(parents=True, exist_ok=True)
    params.write_text(files["ar.params"].read_text())
    p = Protocol(name="density", settings=st)
    p.add("npt", "NPT", steps=1000)
    pf = proj.path("protocol", "in.ar")
    pf.parent.mkdir(parents=True, exist_ok=True)
    pf.write_text(p.to_script(), encoding="utf-8", newline="\n")
    return proj, ProjectFiles(files["ar.data"], params, pf, proj.path("structures")), p


def _speeds(tmp_path, atoms=64):
    from molforge.core.remote import speeds as sp
    from tests.test_protocol_export import _log
    for cores, nsd in ((8, 400.0), (16, 700.0), (32, 900.0)):
        d = tmp_path / f"speed{cores}"
        d.mkdir()
        (d / "run.lammps").write_text(_log(cores, atoms, nsd))
        sp.harvest("mock", d, d.name)


def _checks(pv) -> str:
    return pv.prop.checks.text()


def test_property_protocol_picker_form_preflight_and_export(window, tmp_path, qtbot, monkeypatch):
    from PySide6.QtGui import QDesktopServices

    from molforge.core.protocol import references as refs
    from molforge.core.remote import allocations
    from tests.test_bundle import _profile
    opened = []
    monkeypatch.setattr(QDesktopServices, "openUrl", lambda url: opened.append(url) or True)
    proj, files, prot = _argon_project(tmp_path)
    window.state.set_project(proj)
    window.state.files, window.state.protocol = files, prot
    pv = window.views[2]
    pv._load_protocol(prot)
    density = files.protocol.read_text()

    # the picker: Tg scan -> one job, shown as stages and script; the form drives it
    pv.prop_combo.setCurrentIndex(pv.prop_combo.findData("tg_scan"))
    assert not pv.prop.isHidden() and not pv.job_combo.isHidden() and pv.job_combo.currentData() == "scan"
    assert "cool_scan" in pv.editor.toPlainText() and [s.kind for s in window.state.protocol.stages()] == \
        ["heat_equilibrate", "cool_scan"]
    assert pv.prop.net_card.isHidden()                                    # argon is not a network
    assert "Charges: none" in _checks(pv) and "3 replica(s) of the same system" in _checks(pv)
    assert "Smoke test: scan not run" in _checks(pv)
    pv.prop.form.fields["T_low"].setValue(280.0)
    assert "280" in pv.editor.toPlainText()

    # an edit in the script is kept for the job, in its own file; the system's protocol file is untouched
    pv.editor.setPlainText(pv.editor.toPlainText().replace("equal 1000.0", "equal 1500.0", 1))
    qtbot.waitUntil(lambda: "scan" in pv.prop.s.edited, timeout=3000)
    assert files.protocol.read_text() == density
    assert "equal 1500.0" in proj.path("protocol", "property", "tg_scan", "in.scan").read_text()

    # cost and export: a cluster, an allocation, measured speeds
    _profile().save()
    allocations.set_balance("hpc_test_2026", 500.0, "2026-11-01")
    _speeds(tmp_path)
    pv.prop._load_clusters()
    pv.prop.account.setCurrentText("hpc_test_2026")
    pv.prop.refresh()
    assert "Cost:" in _checks(pv) and "hpc_test_2026: 500 SUs left" in _checks(pv)
    assert pv.prop.export_btn.isEnabled()
    pv.prop.skip.setChecked(True)
    pv.prop.skip_reason.setText("GUI test without LAMMPS")
    pv.prop.refresh()
    assert "Smoke test: skipped: GUI test without LAMMPS" in _checks(pv)
    # the feasibility check (ADR-0028 §4): its noise pilot not run yet; skipped here, with a reason
    assert "Feasibility: noise pilot not run for this system yet" in _checks(pv)
    assert pv.prop.noise_skip.isVisibleTo(pv.prop) and pv.prop.noise_btn.isVisibleTo(pv.prop)
    pv.prop.noise_skip.setChecked(True)
    pv.prop.noise_reason.setText("GUI test without LAMMPS")
    pv.prop.export_bundles()
    qtbot.waitUntil(lambda: "Exported 3 bundle(s)" in pv.prop.result.text(), timeout=30000)
    rows = [j for j in proj.jobs() if j["name"] == "tg_scan_scan"]
    assert len(rows) == 3 and opened
    prov = json.loads(rows[0]["provenance"])
    assert prov["protocol"]["edited"] is True and prov["smoke"] == {"skipped": "GUI test without LAMMPS"}
    readme = proj.path("bundles", rows[0]["id"], "README.txt").read_text()
    assert "SKIPPED by the user (GUI test without LAMMPS)" in readme and "hpc_test_2026" in readme
    assert "Feasibility check (ADR-0028): Tg (bilinear): SE unknown" in readme
    assert "Noise pilot: skipped: GUI test without LAMMPS" in readme
    assert "equal 1500.0" in proj.path("bundles", rows[0]["id"], "in.protocol").read_text()

    # step strain on a system with no exchange reactions: the off job only, and the Tg gate
    pv.prop_combo.setCurrentIndex(pv.prop_combo.findData("step_strain"))
    assert pv.job_combo.count() == 1 and pv.job_combo.currentData() == "off"
    assert pv.prop.s.values["exchange"] == 0
    assert "Temperature: a relaxation protocol needs the system's Tg" in _checks(pv)
    assert not pv.prop.export_btn.isEnabled() and not pv.prop.local_btn.isEnabled()
    refs.set(proj, "tg", {"Tg_K": 90.0, "source": "test value"})
    pv.prop.refresh()
    assert "Temperature: 600 K is at least Tg + 50 K (Tg 90 K, test value)" in _checks(pv)

    # back to the system's protocol
    pv.prop_combo.setCurrentIndex(0)
    assert pv.prop.isHidden() and pv.job_combo.isHidden()
    assert pv.editor.toPlainText() == density and files.protocol.read_text() == density


def test_without_measured_speeds_the_pilot_is_offered(window, tmp_path, qtbot):
    from molforge.core.remote import allocations
    from tests.test_bundle import _profile
    proj, files, prot = _argon_project(tmp_path)
    window.state.set_project(proj)
    window.state.files, window.state.protocol = files, prot
    pv = window.views[2]
    _profile().save()
    allocations.set_balance("hpc_test_2026", 500.0, "2026-11-01")
    pv.prop_combo.setCurrentIndex(pv.prop_combo.findData("tg_scan"))
    pv.prop._load_clusters()
    pv.prop.account.setCurrentText("hpc_test_2026")
    pv.prop.refresh()
    assert "Export the pilot first" in _checks(pv) and not pv.prop.export_btn.isEnabled()
    assert not pv.prop.pilot_btn.isHidden() and pv.prop.pilot_btn.isEnabled()
    env = pv.prop.lammps_env                     # the cluster LAMMPS: the profile's default first, passed as ""
    assert env.itemText(0).startswith("Profile default") and env.currentData() == ""


def test_exchange_rate_needs_a_network_with_exchange_reactions(window, tmp_path):
    proj, files, prot = _argon_project(tmp_path)
    window.state.set_project(proj)
    window.state.files, window.state.protocol = files, prot
    pv = window.views[2]
    assert pv.prop_combo.findData("exchange_rate") > 0
    pv.prop_combo.setCurrentIndex(pv.prop_combo.findData("exchange_rate"))
    pv.prop.refresh()
    assert "Exchange: the system is not a network built from a recipe here" in _checks(pv)
    assert not pv.prop.local_btn.isEnabled() and not pv.prop.export_btn.isEnabled()
    assert "exchange" not in pv.prop.s.values                         # the protocol has no on/off setting to clear


def test_the_gas_phase_card_runs_each_species_here(window, tmp_path, qtbot, monkeypatch):
    """Liquid validation and cohesive energy show the Gas phase card (user 2026-12-03): it asks for the liquid's name,
    lists each replica's run, and Run Gas Phase Here runs one molecule per species and replica into jobs/gas_local."""
    import numpy as np

    from molforge.core.model.system import System
    from molforge.core.properties import liquid
    proj, files, prot = _argon_project(tmp_path)
    window.state.set_project(proj)
    window.state.files, window.state.protocol = files, prot
    pv = window.views[2]
    pv._load_protocol(prot)
    pv.prop_combo.setCurrentIndex(pv.prop_combo.findData("tg_scan"))
    assert pv.prop.gas_card.isHidden()
    pv.prop_combo.setCurrentIndex(pv.prop_combo.findData("liquid_validation"))
    assert not pv.prop.gas_card.isHidden()
    pv.prop.refresh()
    assert "name the liquid in the settings" in pv.prop.gas_rows.text() and not pv.prop.gas_btn.isEnabled()
    pv.prop.form.fields["liquid"].setText("argon")
    pv.prop.refresh()
    assert pv.prop.gas_rows.text().count("not run") == 3
    assert "Open the packed box" in pv.prop.gas_rows.text() and not pv.prop.gas_btn.isEnabled()
    box = System("ar64")
    box.add_atoms(["Ar"] * 3, np.array([[0, 0, 0], [5, 0, 0], [0, 5, 0]], float))
    box.meta["packing"] = {"counts": {"argon": 3}}
    window.state.box = box
    pv.prop.refresh()
    assert pv.prop.gas_btn.isEnabled()
    calls = []

    def fake_run(mols, root, T=None, replicas=3, threads=1, log=None, **kw):
        calls.append((sorted(mols), [m.n_atoms for m in mols.values()], root, T, replicas))
        for k in range(1, replicas + 1):
            liquid.gas_dir(root, "argon", k).mkdir(parents=True, exist_ok=True)
        return {("argon", k): {} for k in range(1, replicas + 1)}
    monkeypatch.setattr(liquid, "run_gas_here", fake_run)
    monkeypatch.setattr(liquid, "gas_result", lambda p: ({"e_gas": {"mean": -0.5, "se": 0.01}, "sampled_ps": 5000.0}
                                                         if p.parent.exists() else None))
    pv.prop.gas_btn.click()
    qtbot.waitUntil(lambda: not window.tasks.running and not pv.prop.busy, timeout=60000)
    assert calls == [(["argon"], [1], proj.path("jobs", "gas_local"), 298.15, 3)]
    assert "Gas phase: 3 run(s) of argon at 298.15 K" in pv.prop.result.text()
    assert pv.prop.gas_rows.text().count("<E_pot> -0.500 ± 0.010") == 3 and not pv.prop.gas_btn.isEnabled()
    pv.prop_combo.setCurrentIndex(pv.prop_combo.findData("cohesive_energy"))
    assert not pv.prop.gas_card.isHidden()


def test_every_property_form_survives_unusable_values(window, tmp_path, qtbot, monkeypatch):
    """2026-12-26: half-typed stresses, an empty route, a rate of 0 or a scan to 1e9 K were unexpected errors (or
    hung the window). They are said in the preflight, nothing can be run, and a good value brings it back."""
    from molforge.core.protocol.properties import PROTOCOLS
    proj, files, p = _argon_project(tmp_path)
    window.state.set_project(proj)
    window.state.files, window.state.protocol = files, p
    pv = window.views[2]
    refused = 0
    for pid in sorted(PROTOCOLS):
        pv.set_property(pid)
        s = pv.prop.s
        if s is None:
            continue
        for name, val in list(s.values.items()):
            bad = ("", "???", "1e999") if isinstance(val, str) else (0, -1e9, 1e9)
            for x in (*bad, val):
                pv.prop._value_changed(name, type(val)(x))
                if s.problem():
                    refused += 1
                    assert "Settings:" in _checks(pv) and not pv.prop.local_btn.isEnabled()
                    assert not pv.prop.export_btn.isEnabled() and not pv.prop.smoke_btn.isEnabled()
    assert refused > 10
    pv.set_property("tensile")
    rate = pv.prop.s.values["rate"]
    pv.prop._value_changed("rate", 0.0)
    assert "Settings:" in _checks(pv)
    pv.prop._value_changed("rate", rate)
    pv.prop.refresh()
    assert "Settings:" not in _checks(pv)
