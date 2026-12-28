"""The problem report of 2026-12-02: assigning force fields to DGEBA (GAFF2, OPLS-AA, PCFF, PCFF-IFF), all refused.

The refusals were right (GAFF2: epoxide torsions with parmchk2 penalty 92-266; OPLS-AA: foyer has no type for the epoxide
CH carbon; PCFF: missing cross terms and a missing c3h-c2-oc-cp torsion), but four things around them were wrong:

- PCFF typed the epoxide as an open-chain ether (oc, c1, c2): ``ring:PLANAR(3)`` was read as "all ring atoms sp2";
- "Apply Suggested Opt-in and Reassign" did not tick PCFF's opt-in (missing cross terms), so it reassigned unchanged;
- a failed OPLS-AA typing kept the PCFF-IFF types, charges and record of the attempt before, reported them as OPLS-AA's;
- foyer's "atom numbered 9" counts from 0; the Force Field view counts from 1."""
import numpy as np
import pytest

from molforge.core import workflow as wf
from molforge.core.ff.gaff import Issue, TypingResult


def _mol(smiles, name="m"):
    from molforge.core.build.rdkit_bridge import from_smiles
    return from_smiles(smiles, name=name)


def _pcff_installed():
    from molforge.core.ff.plugins.pcff import frc_path
    return frc_path("pcff.frc").is_file() and frc_path("pcff_templates.dat").is_file()


needs_pcff = pytest.mark.skipif(not _pcff_installed(), reason="pcff.frc and pcff_templates.dat not installed")


# ------------------------------------------------------------------------------------------- PCFF's three-membered rings
@needs_pcff
def test_pcff_types_an_epoxide_with_its_three_ring_types_and_warns_about_its_angles():
    from molforge.core.ff import plugins
    s = _mol("CC1CO1", "propylene_oxide")
    res = plugins.get("pcff").type(s)
    t = list(s.atoms["gaff_type"])
    o = [t[i] for i in range(s.n_atoms) if s.symbols()[i] == "O"]
    ring_c = [t[1], t[2]]
    assert o == ["o3e"] and ring_c == ["c3h", "c3h"] and t[0] == "c3"
    warn = [i.message for i in res.issues if i.severity == "warning" and "three-membered ring" in i.message]
    assert len(warn) == 1 and "c3h-o3e-c3h (theta0 104.5°)" in warn[0]


@needs_pcff
def test_a_six_ring_is_not_planar_unless_its_atoms_are_sp2():
    from molforge.core.ff import plugins
    s = _mol("C1CCCCC1", "cyclohexane")
    res = plugins.get("pcff").type(s)
    assert set(s.atoms["gaff_type"]) == {"c2", "hc"}
    assert not [i for i in res.issues if "three-membered" in i.message]


@needs_pcff
def test_the_cross_term_opt_in_is_named_as_the_view_names_it():
    from molforge.core.ff import plugins
    from molforge.core.ff.choices import choices
    s = _mol("CC(C)(c1ccccc1)c1ccccc1", "diphenylpropane")        # cp-c-cp: no bond-bond, bond-angle in pcff.frc
    res = plugins.get("pcff").type(s)
    fixes = {i.fix for i in res.issues if i.severity == "error" and i.fix}
    assert fixes and all("cross terms to zero" in f for f in fixes)
    label = next(c.analogs for c in choices() if c.id == "pcff")
    assert "missing cross terms to zero" in label.lower()


# ------------------------------------------------------------------------------------------- a failed typing
class _Refuses:
    name, family = "Refuses", "opls"

    def charge_methods(self):
        return {"opls": "own"}

    def type(self, system, **kw):
        r = TypingResult(system)
        r.issues.append(Issue("error", "no type for atom 1"))
        return r


def test_a_failed_typing_does_not_keep_the_previous_force_fields_types(monkeypatch):
    from molforge.core.ff import plugins
    s = _mol("CCO", "ethanol")
    s.set_column("gaff_type", np.array(["c"] * s.n_atoms, dtype=object))
    s.atoms["charge"] = np.zeros(s.n_atoms)
    s.meta["forcefield"] = {"name": "PCFF-IFF", "plugin": "pcff_iff"}
    s.meta["charges"] = {"method": "PCFF-IFF bond increments"}
    monkeypatch.setattr(plugins, "get", lambda pid: _Refuses())
    said = []
    res = wf.parametrize(s, "opls", version="oplsaa", log=said.append)
    assert not res.ok
    assert "gaff_type" not in s.atoms and "charge" not in s.atoms
    assert "forcefield" not in s.meta and "charges" not in s.meta
    assert all(len(t) == 0 for t in s.types.values())
    assert said and "could not type ethanol" in said[0] and "PCFF" not in said[0]


def test_foyers_atom_number_is_given_from_one_with_its_neighbours():
    from molforge.core.ff.plugins.opls import _which_atom
    s = _mol("CC1CO1", "propylene_oxide")
    w = _which_atom(s, "FoyerError: Found no types for atom numbered 1 which is atomic number 6.")
    assert w.startswith("atom 2 (C bonded to C1, C3, O4") and "3-membered ring" in w and "no type" in w
    assert _which_atom(s, "something else") == ""


# ------------------------------------------------------------------------------------------- the view's opt-in button
@pytest.mark.gui
def test_apply_suggested_opt_in_ticks_the_cross_term_opt_in(qtbot):
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication

    from molforge.core.ff.plugins.pcff import CROSS_FIX
    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    try:
        ff = w.views[1]
        ff.select("pcff")
        res = TypingResult(_mol("CCO"))
        res.issues.append(Issue("error", "no bond-bond parameters for cp-c-cp", fix=CROSS_FIX))
        w.state.typing = res
        ff.allow.setChecked(False)
        seen = []
        ff.primary = lambda *a, **k: seen.append(ff.allow.isChecked())
        ff._apply_fix()
        assert seen == [True]
    finally:
        w.terminals.close_all()


# =========================================================================================== the 40-molecule sweep
# 2026-12-02, second report: DGEBA refused again with GAFF2. A sweep of 40 molecules (epoxies, hardeners, anhydrides,
# solvents, aromatics) through GAFF2, GAFF, OPLS-AA, PCFF and PCFF-IFF found what follows.
def _needs_amber():
    from molforge.core import tools
    if not tools.amberhome().ok:
        pytest.skip("AmberTools not available")


def test_the_opls_trigonal_note_counts_only_sp2_centres():
    from molforge.core.ff.plugins.opls import _trigonal_centres
    # IPDA and DETA have sp3 amines only: they were counted (every N with three neighbours was)
    assert _trigonal_centres(_mol("CC1(C)CC(N)CC(C)(CN)C1")) == 0
    assert _trigonal_centres(_mol("NCCNCCN")) == 0
    assert _trigonal_centres(_mol("CC(C)=O")) == 1
    assert _trigonal_centres(_mol("CN(C)C=O")) == 2                     # the carbonyl C and the amide N


class _OplsLike:
    name, family = "OPLS-like", "opls"

    def charge_methods(self):
        return {"opls": "own"}

    def non_native_charge_methods(self):
        return {"resp": "RESP"}

    def type(self, system, **kw):
        from molforge.core.ff.plugins.opls import NON_NATIVE_FIX, TYPE_CHARGE_SUM
        system.set_column("gaff_type", np.array(["x"] * system.n_atoms, dtype=object))
        system.atoms["charge"] = np.full(system.n_atoms, 0.01)
        system.meta["charges"] = {"method": "OPLS-like type charges"}
        r = TypingResult(system)
        r.issues.append(Issue("error", f"{TYPE_CHARGE_SUM} {system.name} sum to +0.0300 e, not an integer: ...",
                              fix=NON_NATIVE_FIX))
        return r


def test_charges_in_place_of_oplss_own_clear_the_type_charge_sum_error(monkeypatch):
    """DDM and bisphenol A: foyer's type charges do not sum to an integer. With RESP chosen in their place (the
    labelled non-native option) the molecule was still refused for the charges RESP replaces."""
    from molforge.core.ff import plugins
    monkeypatch.setattr(plugins, "get", lambda pid: _OplsLike())

    class CR:
        method = "RESP (test)"

    def apply(s, cr, m=None):
        s.atoms["charge"] = np.zeros(s.n_atoms)
        s.meta["charges"] = {"method": cr.method}
    monkeypatch.setattr(wf.ch, "compute", lambda s, *a, **k: CR())
    monkeypatch.setattr(wf.ch, "apply", apply)
    s = _mol("CCO", "ethanol")
    res = wf.parametrize(s, "resp", version="oplsaa", non_native_charges=True)
    assert res.ok
    note = [i for i in res.issues if "atom-type charges" in i.message]
    assert note[0].severity == "info" and "replaced by resp charges" in note[0].message
    assert "NOT NATIVE" in s.meta["charges"]["method"]
    # with OPLS-AA's own charges it stays an error, with the opt-in as its fix
    s = _mol("CCO", "ethanol")
    res = wf.parametrize(s, "opls", version="oplsaa")
    assert not res.ok and any("not native" in (i.fix or "").lower() for i in res.issues)


def test_the_built_in_fits_read_record_resp_and_are_listed():
    """User decision 2026-12-02: the fits accepted on 2026-11-22 (3c-lite) and 2026-11-25 (Phase 3c) ship with
    MolForge and apply to every GAFF2 typing."""
    from molforge.core.ff import torsion_fit as tf
    fits = tf.builtin_fits()
    labels = {f.label for f in fits}
    assert {"cx-cx-c3-os", "op-cx-c3-os", "c3-cx-op-cx", "cx-op-cx-h1", "ca-ca-ca-os", "ca-ca-ca-nv"} <= labels
    assert len(fits) == 14
    assert all(f.charges.get("model") == "resp" and f.charges.get("version") == 1 for f in fits)
    assert all(f.origin.startswith("MolForge built-in fit") for f in fits)
    readme = (tf.BUILTIN_FITS / "README.md").read_text(encoding="utf-8")
    assert all(f"`{lab}`" in readme for lab in labels)
    assert tf.fits_for(None, "gaff") == []                              # fitted against GAFF2: not for GAFF (1)


def test_a_projects_own_fit_takes_the_place_of_the_built_in_one(tmp_path):
    import json

    from molforge.core.ff import torsion_fit as tf
    from molforge.core.project import Project
    proj = Project.create(tmp_path / "p")
    d = proj.path("structures", "fits")
    d.mkdir(parents=True, exist_ok=True)
    own = json.loads((tf.BUILTIN_FITS / "ca-ca-ca-os.json").read_text(encoding="utf-8"))
    own["terms"] = [[3.0, 2, 180.0]]
    (d / "ca-ca-ca-os.json").write_text(json.dumps(own), encoding="utf-8")
    fits = [f for f in tf.fits_for(proj) if f.label == "ca-ca-ca-os"]
    assert len(fits) == 1 and fits[0].terms == [(3.0, 2, 180.0)] and fits[0].origin.startswith("structures/fits")
    assert len(tf.fits_for(proj)) == 14


def test_gaff2_types_dgeba_with_the_built_in_fits_and_no_opt_in(tmp_path):
    """The report: DGEBA refused (eight epoxide torsions at penalty 92-266, improper ca-ca-ca-os at 41.9). Every one
    of those terms has a fit the user accepted."""
    _needs_amber()
    from molforge.core.ff import torsion_fit as tf
    s = _mol("CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1", "dgeba")
    res = wf.parametrize(s, "gasteiger", version="gaff2", workdir=tmp_path, fits=tf.fits_for(None))
    assert res.ok and not res.analog_terms and not res.refit_terms
    notes = [i.message for i in res.issues if i.severity == "info" and "built-in fit" in i.message]
    assert len(notes) == 9
    imp = next(r for r in s.types["improper"] if r.label == "ca-ca-ca-os")
    assert imp.params[0] == pytest.approx(5.415458, abs=1e-5) and "built-in fit" in imp.provenance.source
    # Gasteiger is not the charge set the terms were fitted with: one warning naming the terms
    warn = [i.message for i in res.issues if i.severity == "warning"]
    assert len(warn) == 1 and "fitted with resp v1" in warn[0] and "ca-ca-ca-os" in warn[0]
    # without fits: refused as before (the penalty policy is unchanged)
    s = _mol("CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1", "dgeba")
    assert not wf.parametrize(s, "gasteiger", version="gaff2", workdir=tmp_path / "b").ok


def test_gaff2_keeps_refusing_an_aromatic_improper_without_a_fit(tmp_path):
    """User decision 2026-12-02: phenol's ca-ca-ca-oh (parmchk2's X-X-cc-X, 10.5 at penalty 41.9) stays opt-in."""
    _needs_amber()
    from molforge.core.ff import torsion_fit as tf
    s = _mol("Oc1ccccc1", "phenol")
    res = wf.parametrize(s, "gasteiger", version="gaff2", workdir=tmp_path, fits=tf.fits_for(None))
    assert not res.ok and res.analog_terms == ["improper ca-ca-ca-oh"]


@pytest.mark.gui
def test_apply_suggested_opt_in_offers_resp_in_place_of_oplss_charges(qtbot):
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication

    from molforge.core.ff.plugins.opls import NON_NATIVE_FIX
    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    w.show()
    try:
        ff = w.views[1]
        ff.select("oplsaa")
        if not ff.choice().non_native:
            pytest.skip("OPLS-AA offers no non-native charges here")
        res = TypingResult(_mol("CCO"))
        res.issues.append(Issue("error", "the OPLS-AA atom-type charges of x sum to -0.7050 e", fix=NON_NATIVE_FIX))
        w.state.typing = res
        seen = []
        ff.primary = lambda *a, **k: seen.append((ff.non_native.isChecked(), ff.charge.currentData()))
        ff._apply_fix()
        assert seen == [(True, "resp")]
    finally:
        w.terminals.close_all()


@pytest.mark.gui
def test_a_closed_windows_viewports_draw_nothing(qtbot):
    """2026-12-02, the full test run: an Analyze frame that finished after its window closed rendered into the
    finalized viewport; with a real window VTK failed to get a pixel format and the process crashed (access
    violation). A finalized viewport now draws nothing and refuses a screenshot."""
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    from molforge.gui.widgets.viewport import MoleculeViewport, gl_available
    if not gl_available():                         # offscreen: placeholder viewports, no VTK window to finalize
        pytest.skip("needs a real OpenGL window (QT_QPA_PLATFORM=windows); offscreen viewports are placeholders")
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    w.show()
    vps = w.findChildren(MoleculeViewport)
    assert vps
    w.close()                                      # finalizes every viewport, as on quitting
    for vp in vps:
        vp.render()
        vp.refresh()
        vp.zoom_all()
    with pytest.raises(RuntimeError, match="closed"):
        vps[0].screenshot("never.png")
