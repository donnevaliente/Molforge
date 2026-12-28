"""Builder input in the GUI (Phase 3a.1): import, drawing, the 2D sketcher, a box of several species, and a
reaction defined by picking atoms. Offscreen: VTK falls back to a placeholder, so the draw tests send the
viewport's signals (what a click under the pointer emits) straight to the Build view."""
import numpy as np
import pytest

pytest.importorskip("PySide6")
pytestmark = pytest.mark.gui

ALANINE_KETCHER = """
  -INDIGO-11182611112D

  6  5  0  0  1  0  0  0  0  0999 V2000
   -0.9816   -1.4785    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.4816   -0.6125    0.0000 C   0  0  2  0  0  0  0  0  0  0  0  0
   -0.9816    0.2535    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    0.5184   -0.6125    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0184   -1.4785    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    1.0184    0.2535    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  2  1  1  6  0  0  0
  2  3  1  0  0  0  0
  2  4  1  0  0  0  0
  4  5  2  0  0  0  0
  4  6  1  0  0  0  0
M  END
"""                                       # what Ketcher 3.18 returned for C[C@H](N)C(=O)O (a recorded probe)


@pytest.fixture
def window(qtbot):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    return w


def test_import_a_file_into_the_builder(window, tmp_path):
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.io import importers as im
    from molforge.gui.views.builder_input import ImportDialog
    build = window.views[0]
    f = im.write_structure(from_smiles("CC(=O)[O-]", "acetate"), tmp_path / "acetate.xyz")
    d = ImportDialog(f, window)
    assert d._form.isRowVisible(d.charge)                       # bond orders from geometry: the charge is asked
    assert d.msg.property("status") == "warning"                # read as neutral, an anion does not fit
    d.charge.setValue(-1)
    assert d.result.rows[0]["smiles"] == "CC(=O)[O-]" and d.msg.property("status") == "ok"
    assert "C2H3O2-" in d.report.toPlainText()
    m = im.write_structure(from_smiles("CCO", "ethanol"), tmp_path / "ethanol.mol")
    build.import_file(str(m), accept=True)
    st = window.state
    assert st.molecule.meta["smiles"] == "CCO" and st.molecule.n_atoms == 9 and st.typing is None
    texts = [a.text() for a in window.actions_registry]
    for want in ("Import Structure…", "New Drawing", "2D Sketcher…", "Add Hydrogens", "Clean Up Geometry"):
        assert want in texts


def test_draw_a_molecule_in_the_build_view(window):
    from molforge.core.build.rdkit_bridge import stereo_smiles
    build = window.views[0]
    build.new_drawing()
    st = window.state
    assert st.molecule.n_atoms == 0 and build.viewport.mode == "draw"
    build._draw_press(("empty", None, np.zeros(3)))
    build._draw_release(("empty", None, np.zeros(3)))           # click: CH4
    build._draw_press(("atom", 0, None))
    build._draw_release(("empty", None, np.array([1.5, 0.2, 0.0])))
    c2 = [i for i in range(st.molecule.n_atoms) if st.molecule.atoms["element"][i] == 6][1]
    build.drawbar.element.setCurrentText("O")
    build._draw_press(("atom", c2, None))
    build._draw_release(("empty", None, np.array([2.5, 1.0, 0.0])))
    assert stereo_smiles(st.molecule) == "CCO" and st.molecule.n_atoms == 9
    build.clean_up()
    assert build.opt_status.property("status") == "ok" and "MMFF94" in build.opt_status.text()
    window.undo()                                                # the clean up
    window.undo()                                                # the O
    assert stereo_smiles(st.molecule) == "CC"
    window.redo()
    assert stereo_smiles(st.molecule) == "CCO"
    build.drawbar.fragment.setCurrentIndex(build.drawbar.fragment.findData("Benzene (phenyl)"))
    assert build._pending_fragment == "Benzene (phenyl)"
    build._draw_release(("atom", 0, None))                       # attach it to the first carbon
    assert stereo_smiles(st.molecule) == "OCCc1ccccc1" and build._pending_fragment is None
    o = [i for i in range(st.molecule.n_atoms) if st.molecule.atoms["element"][i] == 8][0]
    build._draw_delete(("atom", o, None))
    assert stereo_smiles(st.molecule) == "CCc1ccccc1"


def test_sketch_gives_a_3d_molecule_with_the_drawn_stereo(window):
    from rdkit import Chem
    build = window.views[0]
    s = build.sketch(accept_with=ALANINE_KETCHER)
    assert s.meta["smiles"] == Chem.MolToSmiles(Chem.MolFromSmiles("C[C@H](N)C(=O)O"))
    assert window.state.molecule is s and s.n_atoms == 13 and np.ptp(s.positions[:, 2]) > 0.5     # 3D


@pytest.mark.slow
def test_ketcher_sketcher_round_trip(window, qtbot):
    pytest.importorskip("PySide6.QtWebEngineWidgets", exc_type=ImportError)  # also when a system library is missing
    from molforge.core import tools
    if not tools.ketcher().ok:
        pytest.skip("Ketcher is not installed (scripts/bootstrap_tools.py ketcher)")
    from molforge.gui.views.builder_input import SketcherDialog
    d = SketcherDialog(window, name="alanine")
    qtbot.addWidget(d)
    d.show()
    qtbot.waitUntil(lambda: d.ready, timeout=120000)
    d.set_molecule("C[C@H](N)C(=O)O")
    qtbot.wait(2000)
    d.take()
    qtbot.waitUntil(lambda: d.system is not None or d.msg.property("status") == "error", timeout=60000)
    assert d.system is not None, d.msg.text()
    assert d.system.meta["smiles"] == "C[C@H](N)C(=O)O" and d.system.n_atoms == 13


def _epoxy_amine_picks():
    from molforge.core.build.rdkit_bridge import from_smiles
    a, b = from_smiles("NCCCCCCN", "A"), from_smiles("C1OC1COCCOCC1CO1", "B")
    el_a, el_b, nb_b = a.atoms["element"], b.atoms["element"], b.neighbors()
    n = int(np.flatnonzero(el_a == 7)[0])
    h = next(j for j in a.neighbors()[n] if el_a[j] == 1)
    c = next(i for i in range(b.n_atoms) if el_b[i] == 6 and sum(el_b[j] == 1 for j in nb_b[i]) == 2
             and sum(el_b[j] == 8 for j in nb_b[i]) == 1
             and any(el_b[k] == 6 and any(q in nb_b[i] and el_b[q] == 8 for q in nb_b[k]) for k in nb_b[i]))
    o = next(j for j in nb_b[c] if el_b[j] == 8)
    return a, {"a": n, "b": c, "break": o, "h": h, "h_to": o}


def test_pick_reaction_atoms_in_the_network_dialog(window):
    from molforge.gui.views.builder_input import PickReactionDialog
    from molforge.gui.views.network import NetworkDialog
    d = NetworkDialog(window)
    d.kind.setCurrentIndex(d.kind.findData("picked"))
    assert not d._form.isRowVisible(d.epoxy_model) and d._form.isRowVisible(d.pick_btn)
    assert d._form.labelForField(d.amine).text() == "First molecule"
    d.amine.setText("NCCCCCCN")
    d.epoxy.setText("C1OC1COCCOCC1CO1")
    d._accept()
    assert d.result() == 0 and "Pick" in d.msg.text()          # nothing picked yet
    a, picks = _epoxy_amine_picks()
    p = d.pick_atoms(accept_with=picks)
    assert len(d.picked_defs) == 2 and p.ok.isEnabled() and "products" in p.result_text.toPlainText()
    d._accept()
    v = d.values()
    assert d.result() == 1 and len(v["recipe"].steps) == 2 and "adduct2" in v["recipe"].molecules
    assert list(v["recipe"].monomers) == ["second", "first"]
    q = PickReactionDialog("NCCCCCCN", "C1OC1COCCOCC1CO1", window)
    q.pick(a.n_atoms + picks["b"])                               # step 1 wants an atom of the first molecule
    assert q.step == 0 and q.step_label.property("status") == "warning"


@pytest.mark.packmol
def test_a_box_of_several_species(window, qtbot, tmp_path):
    """The Pack Box dialog: the current (typed) molecule plus a species from SMILES that is typed while
    packing; one force field per box; the typed species is kept in the project and the list comes back."""
    from molforge.core import tools
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.gui.views.pack_dialog import is_typed
    if not tools.amberhome().ok:
        pytest.skip("AmberTools not available")
    assert window.open_path(tmp_path / "mix", create=True)
    build, ff = window.views[0], window.views[1]
    build._use("CCO", "ethanol")
    ff.charge.setCurrentIndex(ff.charge.findData("gasteiger"))
    ff.primary()
    qtbot.waitUntil(lambda: window.state.typing is not None, timeout=120000)
    d = build.pack_dialog()
    assert [s.name for s in d._species] == ["ethanol"] and is_typed(d._species[0])   # opens with the molecule
    assert d.charge.currentData() == "gasteiger"                  # new species follow the Force Field page
    assert d.add_species(from_smiles("CO", "methanol"), 20)
    assert not d.add_species(from_smiles("CO", "methanol"), 5)   # the same species twice is refused
    assert d.species_msg.property("status") == "warning"
    assert d.warn.property("status") == "info" and "methanol" in d.warn.text()   # typed when packing
    d.ff_version.setCurrentIndex(d.ff_version.findData("gaff"))  # GAFF methanol + GAFF2 ethanol: refused
    assert d.problems() and not d.pack_btn.isEnabled()
    d.ff_version.setCurrentIndex(d.ff_version.findData("gaff2"))
    assert not d.problems() and d.pack_btn.isEnabled()
    d.set_count("ethanol", 12)
    d.density.setValue(0.5)
    assert "32 molecules, 228 atoms" in d.summary.text()
    req = d.values()
    assert req.untyped == ["methanol"] and req.density == 0.5 and req.edge is None
    build.start_pack(req, d.settings())
    qtbot.waitUntil(lambda: window.state.box is not None, timeout=120000)
    box = window.state.box
    assert box.n_atoms == 12 * 9 + 20 * 6 and window.state.box_info["species"] == [["ethanol", 12], ["methanol", 20]]
    assert len(set(box.molecule_ids())) == 32
    # methanol's GAFF2 types (c3, oh, h1, ho) are all ethanol's too: merged by label, 5 types in all
    assert len(box.types["atom"]) == 5 and abs(box.atoms["charge"][-6:]).sum() > 0.5   # methanol carries charges
    assert build.pack_status.property("status") == "ok" and "12 × ethanol + 20 × methanol" in build.box_summary.text()
    assert (tmp_path / "mix" / "structures" / "methanol.cjson").exists()     # typed methanol kept for the next box
    window.state.flush()
    assert window.open_path(tmp_path / "mix")
    assert [(s.name, n) for s, n in build._species] == [("ethanol", 12), ("methanol", 20)]
    assert all(is_typed(s) for s, _ in build._species) and build.pack_settings["density"] == 0.5
    d2 = build.pack_dialog()
    d2.by_edge.setChecked(True)
    d2.edge.setValue(20.0)
    assert d2.values().density is None and d2.values().edge == 20.0 and "20.00 Å" in d2.summary.text()


def test_pack_dialog_offers_tip3p_water(window):
    """Water (TIP3P) joins a GAFF or GAFF2 box; water from SMILES is flagged as not a water model."""
    from molforge.core.build.rdkit_bridge import from_smiles
    build = window.views[0]
    build._use("CCO", "ethanol")
    d = build.pack_dialog()
    assert d.add_tip3p()
    row = [s.name for s in d._species].index("water")
    assert d.table.item(row, 2).text() == "TIP3P water (rigid)"
    for ff in ("gaff", "gaff2"):                                   # no one-force-field conflict with water
        d.ff_version.setCurrentIndex(d.ff_version.findData(ff))
        assert not d.problems()
    assert d.warn.property("status") != "error" and d.pack_btn.isEnabled()
    d2 = build.pack_dialog()
    assert d2.add_species(from_smiles("O", "h2o"), 10)
    assert d2.warn.property("status") == "warning" and "Water (TIP3P)" in d2.warn.text()
