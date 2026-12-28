"""Phase 3c (user decisions 2026-11-25): penalty audit, model compounds, several dihedral types on one scan, the ring
check against a Hessian, and Fit Term as a cluster QM bundle."""
from __future__ import annotations

import json
import shutil
import subprocess

import numpy as np
import pytest

from molforge.core.ff import audit as A
from molforge.core.ff import torsion_fit as tf

DGEBA = "CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1"
EPOXIDE = {"cx-cx-c3-os", "op-cx-c3-os", "h1-cx-c3-os", "cx-cx-c3-h1", "h1-c3-cx-op", "h1-c3-cx-h1", "cx-op-cx-h1",
           "c3-cx-op-cx"}
BASH = shutil.which("bash")


@pytest.fixture(scope="module")
def dgeba():
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff.gaff import assign_gaff
    s = from_smiles(DGEBA, "DGEBA")
    assign_gaff(s, allow_analogs=True)
    return s


@pytest.fixture(scope="module")
def gme():
    """Glycidyl methyl ether, typed, Gasteiger-charged (enough for MM-only tests)."""
    from molforge.core.build.rdkit_bridge import from_smiles, gasteiger_charges
    from molforge.core.ff.gaff import assign_gaff
    s = from_smiles("COCC1CO1", "gme")
    assign_gaff(s, allow_analogs=True)
    s.atoms["charge"] = np.asarray(gasteiger_charges(s), float)
    return s


def _label_in(s, label):
    return tf.instances(s, label) or tf.instances(s, "-".join(reversed(label.split("-"))))


@pytest.mark.amber
def test_the_audit_finds_the_epoxide_terms_and_plans_them_as_decided(dgeba):
    rows = A.audit(dgeba)
    analog = {r.label for r in rows if r.kind == "dihedral" and not r.fitted and (r.penalty or 0) > 50}
    assert analog == EPOXIDE
    ring = {r.label for r in rows if r.in_ring}
    assert ring == {"cx-op-cx-h1", "c3-cx-op-cx"} and next(r for r in rows if r.label == "cx-op-cx-h1").count == 6
    plans = {p.kind: p for p in A.plans(rows)}
    scan = plans["scan"]
    assert scan.id == "dihedral c3-cx" and set(scan.carriers) == {"cx-cx-c3-os", "op-cx-c3-os"}
    assert set(scan.fixed) == {"h1-cx-c3-os", "cx-cx-c3-h1", "h1-c3-cx-op", "h1-c3-cx-h1"}
    assert all(v == [(1.4 / 9, 3, 0.0)] for v in scan.fixed.values()) and "line 11317" in scan.fixed_source
    assert set(plans["hessian"].labels) == {"cx-op-cx-h1", "c3-cx-op-cx"}
    assert A._generic_for("c3-os")["label"] == "X -c3-os-X"           # a bond GAFF2 has a generic term for


@pytest.mark.amber
def test_the_model_compound_of_the_glycidyl_group_is_glycidyl_methyl_ether(dgeba):
    from molforge.core.ff.model_compound import model_compound
    mc = model_compound(dgeba, _label_in(dgeba, "op-cx-c3-os")[0], sorted(EPOXIDE))
    assert mc.radius == 2 and mc.system.n_atoms == 14 and mc.smiles == "COCC1CO1"
    assert "os->oh" in mc.notes[0]                       # radius 1 caps the ether O into a hydroxyl: refused
    gt = [str(t) for t in mc.system.atoms["gaff_type"]]
    assert sorted(gt) == sorted(["c3", "os", "c3", "cx", "cx", "op"] + ["h1"] * 8)   # every H is on a C bonded to O


@pytest.mark.amber
@pytest.mark.lammps
def test_several_types_on_one_bond_are_fitted_with_the_others_fixed(gme, tmp_path):
    """A synthetic "QM" scan: GAFF2 with known terms on the two heavy-atom types and X -c3-c3-X on the H types. The
    fit with the H types fixed to that generic term recovers the curve."""
    known = {"cx-cx-c3-os": [(0.8, 1, 0.0), (0.3, 2, 180.0)], "op-cx-c3-os": [(1.1, 1, 180.0), (0.2, 3, 0.0)]}
    fixed = {lb: [(1.4 / 9, 3, 0.0)] for lb in ("h1-cx-c3-os", "cx-cx-c3-h1", "h1-c3-cx-op", "h1-c3-cx-h1")}
    q = _label_in(gme, "op-cx-c3-os")[0]
    atoms = tuple(int(a) for a in q)
    angles = [-180.0 + 15 * k for k in range(24)]
    geoms = [tf.set_dihedral(gme, gme.positions, atoms, a) for a in angles]
    # the "QM" energies: MM with the known and fixed terms
    e = tf.mm_energies(gme, geoms, set(), tmp_path / "truth", "dihedral", {**known, **fixed}) / tf.HARTREE_KCAL
    spec = tf.ScanSpec("op-cx-c3-os", atoms, angles, (1, 2, 3), "dihedral", ("cx-cx-c3-os", "op-cx-c3-os"),
                       fixed, "GAFF2 generic X -c3-c3-X")
    res = tf.fit_scan(gme, spec, angles, list(e), geoms, tmp_path / "fit")
    assert res.rmse < 1e-3 and res.max_error < 2e-3
    assert set(res.group) == {"cx-cx-c3-os", "op-cx-c3-os"} and set(res.fixed) == set(fixed)
    parts = tf.split_fit(res)
    assert {p.label: p.role for p in parts} == {**{k: "fitted" for k in known}, **{k: "generic" for k in fixed}}
    rows = {p.label: tf.fitted_row(p) for p in parts}
    assert rows["h1-c3-cx-h1"].provenance.tier == "generic" and rows["cx-cx-c3-os"].provenance.tier == "fitted"
    assert tf.fit_from_dict(json.loads(json.dumps(__import__("dataclasses").asdict(res)))).group.keys() == res.group.keys()


@pytest.mark.amber
@pytest.mark.lammps
def test_the_ring_check_of_a_model_against_its_own_hessian_passes(gme, tmp_path):
    """The Hessian pipeline end to end on MM data: an ORCA-format .hess written from GAFF2's own Hessian at its
    minimum must give zero differences (geometry and every ring mode, matched with overlap ~1)."""
    from molforge.core.ff import hessian as H
    x = H.mm_minimum(gme, tmp_path / "min")
    h = H.mm_hessian(gme, x, tmp_path / "h")
    f, _ = H.modes(h, np.array([float(r.mass) for r in gme.types["atom"]])[gme.atoms["type"]], x)
    assert len(f) == 3 * gme.n_atoms - 6 and (f > 0).all()
    n3 = 3 * gme.n_atoms
    hb = h / H.HARTREE_KCAL * H.BOHR ** 2
    lines = ["$hessian", f"{n3}"]
    lines[-1] = f"{n3} {n3}"
    for c0 in range(0, n3, 5):
        cols = list(range(c0, min(c0 + 5, n3)))
        lines.append("  " + "  ".join(str(c) for c in cols))
        for r in range(n3):
            lines.append(f"{r} " + " ".join(f"{hb[r, c]:.10e}" for c in cols))
    masses = np.array([float(r.mass) for r in gme.types["atom"]])[gme.atoms["type"]]
    lines += ["", "$atoms", str(gme.n_atoms)]
    lines += [f"{s} {m:.5f} {p[0] / H.BOHR:.10f} {p[1] / H.BOHR:.10f} {p[2] / H.BOHR:.10f}"
              for s, m, p in zip(gme.symbols(), masses, x)]
    (tmp_path / "opt.hess").write_text("\n".join(lines) + "\n")
    chk = H.check(gme, tmp_path / "opt.hess", ["cx-op-cx-h1", "c3-cx-op-cx"], tmp_path / "chk")
    assert chk.passed and chk.ring_atoms == sorted(chk.ring_atoms) and len(chk.ring_atoms) == 3
    assert all(abs(g["diff"]) < 1e-3 for g in chk.geometry) and len(chk.geometry) == 6
    assert chk.modes and all(abs(m["diff"]) < 2e-3 and m["overlap_mm"] > 0.98 for m in chk.modes)


def test_the_scan_grid_never_steps_across_180():
    from molforge.core.ff.fitbundle import _grid
    for phi0 in (-179.9, -60.0, 0.0, 61.0, 179.0):
        up, down = _grid(phi0)
        assert len(up) + len(down) == 24 and len(set(up + down)) == 24
        assert all(b - a == 15 for a, b in zip(up, up[1:])) and all(a - b == 15 for a, b in zip(down, down[1:]))
        assert all(-180 < a <= 180 for a in up + down)


@pytest.mark.amber
def test_the_fit_bundle_names_its_account_chains_its_points_and_projects_its_cost(gme, tmp_path, monkeypatch):
    from molforge.core.ff import fitbundle as fb
    from molforge.core.project import Project
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.remote.scheduler import Resources
    rows = A.audit(gme)
    plan = next(p for p in A.plans(rows) if p.kind == "scan")
    q = _label_in(gme, plan.scan_label)[0]
    up, down = fb._grid(tf.dihedral(gme.positions, *q))
    spec = tf.ScanSpec(plan.scan_label, tuple(int(a) for a in q), up + down, (1, 2, 3), "dihedral",
                       tuple(plan.carriers), plan.fixed, plan.fixed_source)
    prep = fb.Prepared(gme, spec, plan.to_dict(), "COCC1CO1", [])
    proj = Project.create(tmp_path / "p", "p")
    prof = ClusterProfile(alias="mock", host="h.example.edu", user="u", workdir="/work/u/molforge",
                          scheduler="slurm", qm_setup=["module load orca"])
    with pytest.raises(fb.FitBundleError, match="allocation"):
        fb.export(proj, prep, prof, Resources(ntasks=16))
    b = fb.export(proj, prep, prof, Resources(partition="single", ntasks=16, walltime_min=180,
                                             account="hpc_alloc_B"), ring_labels=["cx-op-cx-h1", "c3-cx-op-cx"])
    job = (b["folder"] / "job.slurm").read_text()
    assert "#SBATCH --account=hpc_alloc_B" in job and "module load orca" in job
    assert 'inp opt start.xyz "" "TightOpt Freq"' in job and job.count("prev=opt.xyz") == (2 if down else 1)
    assert job.count("Opt'") == 0 and job.count(" Opt\n") == 24 and tf.LEVEL in job
    assert f'"D {q[0]} {q[1]} {q[2]} {q[3]} {up[0]:.4f}"' in job
    plan_json = json.loads((b["folder"] / "plan.json").read_text())
    assert plan_json["ring_labels"] == ["cx-op-cx-h1", "c3-cx-op-cx"] and plan_json["gaff_types"]
    assert b["su"] == pytest.approx(16.0) and "48 SU" in (b["folder"] / "README.txt").read_text()
    if BASH:
        assert subprocess.run([BASH, "-n", str(b["folder"] / "job.slurm")]).returncode == 0


@pytest.mark.amber
def test_the_penalty_audit_window(qtbot, gme):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.fit_ui import PenaltyAuditDialog
    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    w.state.molecule, w.state.box = gme, None
    d = PenaltyAuditDialog(w, w.state, w.tasks)
    qtbot.addWidget(d)
    assert d.table.rowCount() == 8 and d.plan.count() == 2
    d.plan.setCurrentIndex(next(i for i in range(d.plan.count()) if "scan" in d.plan.itemText(i)))
    text = d.details.toPlainText()
    assert "fitted: cx-cx-c3-os, op-cx-c3-os" in text or "fitted: op-cx-c3-os, cx-cx-c3-os" in text
    assert "X -c3-c3-X" in text and "ring terms" in text and d.export_btn.isEnabled()
    d.export()
    assert "Open a project" in d.status.text() or "allocation" in d.status.text()


def test_a_fit_records_its_charge_set_and_a_different_one_is_warned_about():
    """User decision 2026-11-25: a fit records the charge set it was fitted with (model + version); using it with
    another charge model, or after the model's version changes, is a warning ("refit recommended")."""
    from molforge.core.ff import charges as ch
    resp = ch.charge_set("resp")
    assert resp["version"] == ch.CHARGE_SET_VERSIONS["resp"] and ch.charge_set_label(resp) == f"resp v{resp['version']}"
    assert ch.fit_charge_check(resp, dict(resp)) is None
    lvl, text = ch.fit_charge_check(resp, ch.charge_set("chelpg"))
    assert lvl == "warning" and "refit recommended" in text and "chelpg" in text
    lvl, text = ch.fit_charge_check(resp, {**resp, "version": resp["version"] + 1})
    assert lvl == "warning" and f"resp v{resp['version'] + 1}" in text
    assert ch.fit_charge_check({}, resp)[0] == "note"                        # a fit accepted before charge sets
    old = ch.charge_set_of({"method": "RESP HF/6-31G* (ORCA + AmberTools resp)"})   # a system charged before them
    assert old["version"] is None and ch.fit_charge_check(resp, old)[0] == "note"
    assert ch.fit_charge_check(resp, ch.charge_set_of({"method": "Gasteiger (RDKit) PREVIEW"}))[0] == "warning"


@pytest.mark.amber
def test_fitted_terms_carry_their_charge_set_into_the_parameter_file_and_preflight(gme, tmp_path):
    from molforge.core.ff import charges as ch
    from molforge.core.ff.lammps_params import params_fit_checks, write_params
    s = gme.copy()
    q = _label_in(s, "op-cx-c3-os")[0]
    res = tf.FitResult("op-cx-c3-os", tf.LEVEL, [0.0], [0.0], [0.0], [0.0], [(1.0, 1, 180.0)], 0.1, 0.2,
                       charges=ch.charge_set("resp"))
    tf.apply_fit(s, res)
    row = next(r for r in s.types["dihedral"] if r.label == "op-cx-c3-os")
    assert row.provenance.charges["model"] == "resp" and "fitted with charges resp v" in row.provenance.note
    s.meta["charges"] = {"method": ch.METHODS["resp"], **{k: v for k, v in ch.charge_set("resp").items()
                                                          if k != "description"}}
    assert params_fit_checks(write_params(s, tmp_path / "a.params").read_text()) == []
    s.meta["charges"] = {"method": "Gasteiger (RDKit) PREVIEW"}        # the system recharged with another model
    got = params_fit_checks(write_params(s, tmp_path / "b.params").read_text())
    assert len(got) == 1 and got[0][0] == "warning" and "dihedral op-cx-c3-os" in got[0][1]
    assert "refit recommended" in got[0][1] and q


@pytest.mark.amber
def test_a_checked_ring_term_keeps_its_value_and_is_no_longer_open_in_the_audit(gme):
    from molforge.core.ff import charges as ch
    s = gme.copy()
    row = next(r for r in s.types["dihedral"] if r.label in ("c3-cx-op-cx", "cx-op-cx-c3"))
    before = tuple(row.params)
    chk = tf.FitResult(row.label, tf.LEVEL, [], [], [], [], [before], 0.0, 0.0, role="checked",
                       source="ring check (test)", charges=ch.charge_set("resp"))
    tf.apply_fit(s, chk)
    new = next(r for r in s.types["dihedral"] if r.label == row.label)
    assert tuple(new.params) == before and new.provenance.tier == "checked" and new.provenance.analog
    assert new.provenance.note.startswith("CHECKED: ring check (test)")
    assert next(r for r in A.audit(s) if r.label == row.label).fitted
    other = tf.FitResult(row.label, tf.LEVEL, [], [], [], [], [(1, 9.9, 3, 0.0)], 0.0, 0.0, role="checked")
    assert tf.row_for(other, row) is row                 # a different value from the one checked: left alone
    with pytest.raises(tf.TorsionFitError):
        tf.fitted_row(chk)
    assert tf.fit_from_dict(json.loads(json.dumps(__import__("dataclasses").asdict(chk)))).role == "checked"
