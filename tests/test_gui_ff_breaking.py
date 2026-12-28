"""The Force Field page given inputs it cannot parametrize: each ends in a message on the page, the window stays usable,
and a good molecule assigns afterwards. pytest-qt fails a test on any exception raised in a slot, so a crash in a
callback fails here too. The inputs are the breaking points scripts/ff_stress.py found."""
from __future__ import annotations

import pytest

from molforge.core import tools

pytest.importorskip("PySide6")
pytestmark = pytest.mark.gui


@pytest.fixture
def window(qtbot):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    return w


def _idle(window, qtbot, timeout=300000):
    qtbot.waitUntil(lambda: not window.tasks.running, timeout=timeout)


def _assign(window, qtbot, smiles, plugin, charge=None, allow=False):
    from molforge.core.build.rdkit_bridge import from_smiles
    ff = window.views[1]
    window.state.set_molecule(from_smiles(smiles, "m"))
    ff.select(plugin)
    if charge is not None:
        i = ff.charge.findData(charge)
        assert i >= 0, f"{plugin} offers no {charge} charges"
        ff.charge.setCurrentIndex(i)
    if ff.allow.isVisibleTo(ff):
        ff.allow.setChecked(allow)
    ff.primary()
    _idle(window, qtbot)
    return ff.issue_count.text(), window.state.typing


def _refused(text, typing):
    """Refused cleanly: a message on the page and no accepted typing."""
    assert text and text != "Assigning…"
    assert typing is None or not typing.ok, text


needs_amber = pytest.mark.skipif(not tools.amberhome().ok, reason="AmberTools not installed")


@needs_amber
@pytest.mark.parametrize("smiles,allow,words", [
    ("C[Si](C)(C)O[Si](C)(C)C", True, "Si"),     # with the analog opt-in parmchk2 used to call Si a carbon
    ("[Cl-]", False, "Cl-"),                     # was typed as covalent cl
    ("[Zn+2]", True, "Zn"),
    ("[CH3]", False, "radical"),
    ("F[P-](F)(F)(F)(F)F", False, "Gasteiger"),  # NaN charges used to crash in apply()
])
def test_gaff2_refusals_show_on_the_page(window, qtbot, smiles, allow, words):
    text, typing = _assign(window, qtbot, smiles, "gaff2", "gasteiger", allow)
    _refused(text, typing)
    assert words in text, text


@needs_amber
def test_gaff2_placeholder_is_not_accepted_with_the_opt_in(window, qtbot):
    text, typing = _assign(window, qtbot, "[H][H]", "gaff2", "gasteiger", allow=True)
    _refused(text, typing)


def test_opls_and_pcff_refusals_show_on_the_page(window, qtbot):
    ff = window.views[1]
    ran = 0
    for pid, smi in (("oplsaa", "O"), ("oplsaa", "CC(=O)[O-]"), ("pcff", "CC(=O)[O-]")):
        if not ff._choices[pid].installed:
            continue
        text, typing = _assign(window, qtbot, smi, pid)
        if typing is not None and typing.ok:          # a force field may type it; only a crash is a failure here
            continue
        _refused(text, typing)
        ran += 1
    if not ran:
        pytest.skip("neither OPLS-AA nor PCFF is installed")


@pytest.mark.skipif(not (tools.orca().ok and tools.xtb().ok and tools.amberhome().ok), reason="needs ORCA, xtb, AmberTools")
def test_declined_resp_cost_says_so_and_runs_nothing(window, qtbot):
    class Decline:
        choice = "cancel"

        def __call__(self, est):
            self.asked = est
            return False
    ff = window.views[1]
    ff.confirm = Decline()
    text, typing = _assign(window, qtbot, "C" * 60, "gaff2", "resp")
    assert "not started" in text, text
    assert hasattr(ff.confirm, "asked") and ff.confirm.asked.large


@needs_amber
def test_the_page_recovers_after_failures(window, qtbot):
    _assign(window, qtbot, "C[Si](C)(C)O[Si](C)(C)C", "gaff2", "gasteiger", allow=True)
    _assign(window, qtbot, "F[P-](F)(F)(F)(F)F", "gaff2", "gasteiger")
    text, typing = _assign(window, qtbot, "CCO", "gaff2", "gasteiger")
    assert typing is not None and typing.ok, text
    assert window.state.molecule.atoms["charge"] is not None


@pytest.mark.ligpargen
def test_ligpargen_estimated_angle_then_the_suggested_opt_in(window, qtbot):
    ff = window.views[1]
    window.show()                           # the page reads the opt-in only while its box is on screen
    window.set_module(1)
    assert ff._choices["oplsaa_lpg"].installed
    text, typing = _assign(window, qtbot, "CCOC(=O)OC", "oplsaa_lpg", "cm1a-lbcc")
    _refused(text, typing)
    assert ff.fix_btn.isVisibleTo(ff) and any("OS-C-OS" in i.message for i in typing.issues)
    ff._apply_fix()                         # Apply Suggested Opt-in and Reassign: allows the BOSS-estimated term
    _idle(window, qtbot)
    assert window.state.typing.ok and ff.allow.isChecked(), ff.issue_count.text()
    assert "Ready" in ff.issue_count.text()


@pytest.mark.ligpargen
def test_ligpargen_zinc_refusal_shows_on_the_page(window, qtbot):
    text, typing = _assign(window, qtbot, "[Zn+2]", "oplsaa_lpg", "cm1a")
    _refused(text, typing)


@pytest.mark.ligpargen
def test_import_ligpargen_output_from_the_build_menu(window, qtbot, tmp_path):
    from molforge.core import workflow as wf
    from molforge.core.build.rdkit_bridge import from_smiles
    wf.parametrize(from_smiles("CCO", "eth"), "cm1a-lbcc", version="oplsaa_lpg", workdir=tmp_path)
    res = window.views[0].import_ligpargen(str(tmp_path / "lpg"), allow=False)
    assert res is not None and res.ok and window.state.typing is res
    assert window.state.molecule.meta["forcefield"]["plugin"] == "oplsaa_lpg"
