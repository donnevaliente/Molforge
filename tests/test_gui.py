"""GUI tests (pytest-qt, offscreen). VTK falls back to a placeholder viewport without OpenGL."""
import json
from pathlib import Path

import pytest

pytest.importorskip("PySide6")
pytestmark = pytest.mark.gui

TOKENS = json.loads((Path(__file__).parents[1] / "src/molforge/gui/theme/tokens.json").read_text())


def _lum(h):
    h = h.lstrip("#")
    c = [int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)]
    c = [x / 12.92 if x <= 0.03928 else ((x + 0.055) / 1.055) ** 2.4 for x in c]
    return 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]


def _cr(a, b):
    la, lb = sorted([_lum(a), _lum(b)], reverse=True)
    return (la + 0.05) / (lb + 0.05)


@pytest.mark.parametrize("scheme", ["light", "dark"])
def test_token_contrast(scheme):
    """design-system v0.2 §4.1: text ≥ 4.5:1 on every surface; tertiary/path ≥ 3:1."""
    T = TOKENS[scheme]
    bgs = [T["bg.window"], T["bg.surface"], T["bg.raised"]]
    for key in ("text.primary", "text.secondary", "accent", "success", "warning", "danger", "info"):
        assert min(_cr(T[key], b) for b in bgs) >= 4.5, key
    for key in ("text.tertiary", "path.cold", "path.hot"):
        assert min(_cr(T[key], b) for b in bgs) >= 3.0, key
    assert _cr(T["accent.fg"], T["accent.fill"]) >= 4.5


@pytest.fixture
def window(qtbot):
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    w = MainWindow(ThemeManager(QApplication.instance()))
    qtbot.addWidget(w)
    return w


def test_menu_bar_has_every_command(window):
    menus = [a.text().replace("&", "") for a in window.menuBar().actions()]
    assert menus == ["File", "Edit", "View", "Build", "Force Field", "Protocol", "Run", "Analyze", "Window", "Help"]
    texts = {a.text() for a in window.actions_registry}
    for v in window.views:            # every toolbar primary action is also reachable from a menu
        assert any(v.primary_text.split()[0] in t for t in texts), v.primary_text
    assert any(a.text() == "Add Cluster…" and a.isEnabled() for a in window.actions_registry)  # Phase 2: live


def test_one_prominent_action_follows_module(window):
    window.set_module(2)
    assert window.primary_btn.text() == "Validate Protocol" and not window.primary_btn.isEnabled()
    window.set_module(0)
    assert window.primary_btn.text() == "Optimize Geometry"


def test_view_toggle_titles_reflect_state(window):
    window.show()
    window.toggle_sidebar()
    assert window.hide_sidebar.text() == "Show Sidebar"
    window.toggle_sidebar()
    assert window.hide_sidebar.text() == "Hide Sidebar"


def test_undo_after_typing_invalidates_derived_state(window):
    """Repro (advisor): Optimize → Assign → Ctrl+Z must not leave stale typing/box behind."""
    from types import SimpleNamespace

    import numpy as np

    from molforge.core.build.rdkit_bridge import from_smiles
    st = window.state
    st.set_molecule(from_smiles("CCO", "ethanol"))
    s = st.molecule
    with st.undo.edit("Optimize Geometry (UFF)"):
        s.atoms["position"] = s.positions + 0.01
    # simulate a completed assignment (typing mutates the System outside the undo stack)
    s.set_column("gaff_type", np.array(["c3"] * s.n_atoms, dtype=object))
    st.typing = SimpleNamespace(ok=True, issues=[], analog_terms=[], equivalent_terms=[])
    st.box = object()
    st.typing_changed.emit()
    window.undo()
    assert "gaff_type" not in st.molecule.atoms
    assert st.typing is None and st.box is None
    assert window.views[0].pack_dialog().values().untyped == ["ethanol"]   # Pack Box… types it again


def _protocol():
    from molforge.core.protocol.script import Protocol, Settings
    p = Protocol(name="t", settings=Settings(styles=["units           real"], data_file="data.x", params_file="x.params"))
    p.add("minimize")
    p.add("nvt", T_start=300.0, T_stop=300.0, steps=1000)
    p.add("npt", T_start=300.0, T_stop=500.0, steps=2000, dump_every=0)
    return p


def test_path_strip_segments_and_fixed_colour_scale(window):
    window.path.set_protocol(_protocol())
    segs = window.path.segments
    assert [s["kind"] for s in segs] == ["minimize", "nvt", "npt"]
    assert segs[2]["t1"] == pytest.approx(3.0)
    assert window.path._tcolor_frac(298.15) < 0.3 < window.path._tcolor_frac(500.0)
    assert "3 stages" in window.path.accessibleName()


def test_protocol_two_way_sync(window, tmp_path, qtbot):
    from molforge.core.workflow import ProjectFiles
    st = window.state
    st.protocol = _protocol()
    st.files = ProjectFiles(tmp_path / "data.x", tmp_path / "x.params", tmp_path / "in.t", tmp_path / "m.mol")
    pv = window.views[2]
    pv._load_protocol(st.protocol)
    # GUI → script
    npt = st.protocol.stages()[2]
    pv._param_changed(npt, "steps", 7777)
    assert "variable s3_steps        equal 7777" in pv.editor.toPlainText()
    assert "equal 7777" in (tmp_path / "in.t").read_text()           # the file on disk is the source of truth
    # script → GUI
    pv.editor.setPlainText(pv.editor.toPlainText().replace("equal 7777", "equal 4242"))
    qtbot.waitUntil(lambda: st.protocol.stages()[2].params["steps"] == 4242, timeout=3000)
    # unrecognised edit → raw block, preserved
    pv.editor.setPlainText(pv.editor.toPlainText().replace("unfix           s2_int", "fix z all recenter INIT INIT INIT\nunfix           s2_int"))
    qtbot.waitUntil(lambda: len(st.protocol.stages()) == 2, timeout=3000)
    assert any(b.kind == "raw" and "recenter" in b.text for b in st.protocol.blocks)


def test_a_protocol_saved_elsewhere_is_loaded_not_overwritten(window, tmp_path, qtbot):
    """ADR-0005 (fixed 2026-12-03): the protocol file saved by another editor, or on the Code page, while MolForge is
    open is loaded when the Protocol page is shown or MolForge comes back to the front; an edit on the page made
    before it reloads is not written over it."""
    import os

    from molforge.core.workflow import ProjectFiles
    st = window.state
    st.protocol = _protocol()
    st.files = ProjectFiles(tmp_path / "data.x", tmp_path / "x.params", tmp_path / "in.t", tmp_path / "m.mol")
    pv = window.views[2]
    pv._load_protocol(st.protocol)
    pv._param_changed(st.protocol.stages()[2], "steps", 7777)              # MolForge writes the file
    f = tmp_path / "in.t"

    def save_elsewhere(old, new):
        f.write_text(f.read_text().replace(old, new), encoding="utf-8", newline="\n")
        s = f.stat()
        os.utime(f, ns=(s.st_atime_ns, s.st_mtime_ns + 10**9))            # a later time, as another program's save

    save_elsewhere("equal 7777", "equal 5555")
    assert pv.changed_on_disk() and pv.sync_from_disk()
    assert st.protocol.stages()[2].params["steps"] == 5555 and "equal 5555" in pv.editor.toPlainText()
    assert not pv.changed_on_disk() and not pv.sync_from_disk()             # once only
    save_elsewhere("equal 5555", "equal 3333")
    pv._param_changed(st.protocol.stages()[2], "steps", 1111)              # an edit here before it was noticed
    assert "equal 3333" in f.read_text() and "equal 1111" not in f.read_text()
    assert st.protocol.stages()[2].params["steps"] == 3333 and "not applied" in pv.sync.text()
    pv._param_changed(st.protocol.stages()[2], "steps", 2222)              # now it is written
    assert "equal 2222" in f.read_text()


@pytest.mark.amber
@pytest.mark.packmol
def test_reopening_a_project_restores_everything(window, tmp_path, qtbot):
    """Phase 1.5: molecule, typing, box, protocol and run history come back; Run Locally is enabled."""
    from molforge.core import workflow as wf
    from molforge.core.project import Project
    proj = Project.create(tmp_path / "p", "reopen")
    mol = wf.build_molecule("CCO", "ethanol", steps=200)
    res = wf.parametrize(mol, "gasteiger", workdir=proj.path(".molforge", "cache", "ff"))
    box = wf.pack_box(mol, 10, 0.5, workdir=proj.path(".molforge", "cache", "packmol"))
    prot = wf.default_protocol(box.system, "data.ethanol", "ethanol.params", nvt_steps=100, npt_steps=100)
    wf.write_project_files(proj, mol, box.system, prot, typing=res, box_info={"count": 10, "density": 0.5})
    assert window.open_path(proj.root)
    st = window.state
    assert st.molecule.name == "ethanol" and st.typing.ok and st.box.n_atoms == 90 and st.files is not None
    assert window.views[2].editor.toPlainText() == prot.to_script()
    assert window.path.segments and window.views[1].atoms.rowCount() == 9
    window.set_module(3)
    assert window.primary_btn.text() == "Run Locally" and window.primary_btn.isEnabled()
    assert [(s.name, n) for s, n in window.views[0]._species] == [("ethanol", 10)]   # the box's species list
    # switching to a NEW project must drop everything from the previous one (no stale files to run)
    assert window.open_path(tmp_path / "fresh", create=True)
    assert st.molecule is None and st.box is None and st.protocol is None and st.files is None
    assert not window.path.segments and window.views[2].editor.toPlainText() == ""
    window.set_module(3)
    assert not window.primary_btn.isEnabled()
    assert not (tmp_path / "fresh" / "structures" / "ethanol.cjson").exists()



@pytest.mark.amber
def test_a_restored_box_names_its_species_even_when_their_molecule_is_not_saved(window, tmp_path):
    """2026-12-05 (Chapter 13 pictures): an interface box of 800 waters, its water built from SMILES and never saved,
    reopened with the silica slab as the open molecule, was described as "800 × silica_...". A species whose molecule
    is missing is named from the box's record, never replaced by the open molecule."""
    from molforge.core import workflow as wf
    from molforge.core.project import Project
    proj = Project.create(tmp_path / "p", "unsaved")
    mol = wf.build_molecule("CCO", "ethanol", steps=200)
    res = wf.parametrize(mol, "gasteiger", workdir=proj.path(".molforge", "cache", "ff"))
    box = wf.pack_box(mol, 10, 0.5, workdir=proj.path(".molforge", "cache", "packmol"))
    prot = wf.default_protocol(box.system, "data.ethanol", "ethanol.params", nvt_steps=100, npt_steps=100)
    wf.write_project_files(proj, mol, box.system, prot, typing=res,
                           box_info={"count": 10, "species": [["water", 10]]})
    assert window.open_path(proj.root)
    b = window.views[0]
    assert b._species == [] and b._unsaved == [("water", 10)]
    assert b.box_summary.text() == "10 × water (its molecule is not saved in this project)"

def test_open_path_on_a_plain_folder_asks_first(window, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QMessageBox
    (tmp_path / "notes.txt").write_text("mine")
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: QMessageBox.StandardButton.Cancel)
    assert not window.open_path(tmp_path)
    assert not (tmp_path / "molforge.toml").exists() and not (tmp_path / ".git").exists()


def test_polymer_card_builds_a_chain_and_force_field_types_it_from_an_oligomer(window, qtbot):
    from molforge.core import tools
    if not tools.amberhome().ok:
        pytest.skip("AmberTools not available")
    build, ff = window.views[0], window.views[1]
    card = build.polymer
    card.build()
    assert "repeat unit" in card.status.text()                      # empty field: inline message, no dialog
    card.preset.setCurrentIndex(1)                                  # poly(ethylene oxide)
    card.units.setValue(6)
    card.head.setText("[*]C")
    card.tail.setText("[*]OC")
    card.build()
    assert not card.btn.isEnabled()                                 # it runs in the background
    qtbot.waitUntil(lambda: card.btn.isEnabled(), timeout=60000)
    s = window.state.molecule
    assert s is not None and s.meta["polymer"]["n"] == 6 and s.n_atoms == 4 + 6 * 7 + 5
    assert build.name.text() == "polyethylene_oxide"
    card.tacticity.setCurrentText("isotactic")                      # no backbone stereocentre in this unit
    card.build()
    qtbot.waitUntil(lambda: card.btn.isEnabled(), timeout=60000)
    assert card.status.property("status") == "error" and window.state.molecule is s
    ff.charge.setCurrentIndex(ff.charge.findData("gasteiger"))
    ff.primary()
    qtbot.waitUntil(lambda: window.state.typing is not None, timeout=120000)
    assert window.state.typing.ok
    assert "polymer/shift" in s.meta["charges"]["method"] and abs(s.net_charge()) < 1e-9
    assert build.pack_btn.isEnabled()


def test_network_dialog_validates_and_reports_values(window):
    from molforge.gui.views.network import NetworkDialog
    d = NetworkDialog(window)
    d.amine.setText("CCO")                                          # not an amine
    d._accept()
    assert d.result() == 0 and d.msg.property("status") == "error" and "amine" in d.msg.text()
    d.amine.setText("NCCCCCCN")
    d.engine.setCurrentIndex(1)
    d.charges.setCurrentIndex(1)
    d._accept()
    v = d.values()
    assert d.result() == 1 and v["engine"] == "loop" and v["charges"] == "gasteiger"
    assert v["recipe"].molecules["adduct2"] == "CCCCN(CC(O)COC)CC(O)COC"
    assert window.views[0].inspector.widget() is not None           # the inspector scrolls now


@pytest.mark.slow
def test_build_view_cures_a_network(window, qtbot):
    from molforge.core import tools
    from molforge.core.react import recipes
    if not (tools.amberhome().ok and tools.lammps().ok and tools.packmol().ok):
        pytest.skip("needs AmberTools, Packmol and LAMMPS")
    build = window.views[0]
    recipe = recipes.epoxy_amine("NCCCCCCN", "C1OC1COCCOCC1CO1", "CCCCN", "COCC1CO1")
    build.start_network({"recipe": recipe, "n_epoxy": 20, "n_amine": 10, "density": 1.0, "target": 0.2, "max_ps": 3,
                         "engine": "bond/react", "charges": "gasteiger"})
    qtbot.waitUntil(lambda: build.network_status.property("status") in ("ok", "error"), timeout=600000)
    assert build.network_status.property("status") == "ok", build.network_status.text()
    st = window.state
    assert st.molecule is st.box and st.typing.ok and st.molecule.meta["crosslink"]["engine"] == "bond/react"
    assert "oh" in set(st.molecule.atoms["gaff_type"])
    window.views[1].primary()                                       # Force Field must not re-type a network
    assert "reaction templates" in window.views[1].issue_count.text()


def test_reassigning_after_a_qm_import_reuses_the_cluster_results(window, tmp_path):
    """2026-11-20: opting in to analog parameters after Import QM Results reassigned without the results, so RESP
    started again on this PC. The same molecule with RESP charges now reuses the imported folder."""
    from molforge.core.build.rdkit_bridge import from_smiles
    ff = window.views[1]
    s, other = from_smiles("CCO", "ethanol"), from_smiles("CCO", "ethanol")
    assert ff.qm_results_for(s, "resp") is None
    assert ff.qm_results_for(s, "resp", tmp_path) == tmp_path            # the import itself
    assert ff.qm_results_for(s, "resp") == str(tmp_path)                 # opt-in and reassign: reused
    assert ff.qm_results_for(s, "chelpg") is None                        # another charge method: not reused
    assert ff.qm_results_for(other, "resp") is None                      # another molecule: not reused


def test_a_fetched_qm_job_finishes_resp_only_for_its_molecule(window, monkeypatch):
    """User 2026-12-03: RESP's QM steps submitted from the Force Field page come back through the Jobs page, which
    hands the results folder over; the charges finish only for the molecule the job was run on."""
    import json

    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff import qmbundle
    ff = window.views[1]
    names = {a.text() for a in window.actions_registry}
    assert {"Submit QM to Cluster…", "Export QM Job Bundle…", "Finish from QM Results…"} <= names
    called = []
    monkeypatch.setattr(ff, "primary", lambda qm_results=None: called.append(qm_results))
    eth = from_smiles("CCO", "ethanol")
    row = {"id": "J1", "status": "completed", "provenance": json.dumps({"qm": {"kind": "resp",
                                                                              **qmbundle.molecule_key(eth)}})}
    window.state.molecule = from_smiles("CCCO", "propanol")
    assert "Open that molecule" in ff.finish_qm_job(row, "results/J1") and not called
    window.state.molecule = from_smiles("CCO", "ethanol")
    assert "ended failed" in ff.finish_qm_job({**row, "status": "failed"}, "results/J1") and not called
    ff.version.setCurrentIndex(ff.version.findData("gaff2"))
    assert "finishing the RESP charges" in ff.finish_qm_job(row, "results/J1")
    assert called == ["results/J1"] and ff.charge.currentData() == "resp"


@pytest.mark.amber
def test_typing_errors_stop_before_the_charges(window, qtbot, monkeypatch):
    """2026-11-21: a molecule refused by the analog policy still ran its charge calculation (RESP: up to hours on
    this PC) and then looked ready to pack. Now typing errors stop the assignment before the charges, and old charges
    are dropped; opting in assigns both."""
    from molforge.core import tools
    if not tools.amberhome().ok:          # the typing runs antechamber/parmchk2 (CI without AmberTools: skip)
        pytest.skip("AmberTools not available")
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff import charges as ch
    from molforge.gui.views.pack_dialog import is_typed
    ff = window.views[1]
    # propylene oxide: its methyl-side epoxide torsions are analog terms (penalty > 50) with no fit; a glycidyl
    # ether's are covered by MolForge's built-in fits since 2026-12-02
    s = from_smiles("CC1CO1", "propylene_oxide")
    window.state.set_molecule(s)
    ff.charge.setCurrentIndex(ff.charge.findData("gasteiger"))
    ff.allow.setChecked(False)
    real = ch.compute
    calls = []
    monkeypatch.setattr(ch, "compute", lambda *a, **k: (calls.append(1), real(*a, **k))[1])
    ff.primary()
    qtbot.waitUntil(lambda: window.state.typing is not None and not window.tasks.running, timeout=120000)
    m = window.state.molecule
    assert not window.state.typing.ok and calls == [] and "charge" not in m.atoms and not is_typed(m)
    assert "not computed" in ff.summary.text() and ff.fix_btn.isVisibleTo(ff)
    ff._apply_fix()                                              # reads the fixes from the refused typing
    window.state.typing = None                                   # the task's result lands after this
    qtbot.waitUntil(lambda: window.state.typing is not None and not window.tasks.running, timeout=120000)
    assert window.state.typing.ok and calls == [1] and is_typed(window.state.molecule)


def test_periodic_bonds_are_drawn_to_the_nearest_image():
    """2026-11-21: a cured network's bonds across the box boundary were drawn straight through the box."""
    import numpy as np

    from molforge.render.scene import Scene
    pos = np.array([[0.5, 5.0, 5.0], [9.5, 5.0, 5.0], [4.0, 5.0, 5.0], [5.0, 5.0, 5.0]])
    bonds = np.array([[0, 1], [2, 3]])
    s = Scene([6] * 4, pos, bonds, np.diag([10.0, 10.0, 10.0]))
    ends = s.bond_ends(pos)[4:]
    assert np.allclose(ends[0], [0.0, 5, 5]) and np.allclose(ends[1], [10.0, 5, 5])   # half-bonds to the faces
    assert np.allclose(ends[2], ends[3]) and np.allclose(ends[2], [4.5, 5, 5])         # an inner bond: one midpoint
    s.cell = None
    assert np.allclose(s.bond_ends(pos)[4], [5.0, 5, 5])                               # no cell: plain midpoint


def test_analyze_forgets_the_previous_trajectory(window, tmp_path):
    """2026-11-21: loading a job without a dump (a cure) kept showing the previous job's trajectory and mean line."""
    a = window.views[4]
    (tmp_path / "log.lammps").write_text("")
    a.mean_line.show()
    a.load(tmp_path)
    assert a.stack.currentWidget() is a.empty and not a.mean_line.isVisible() and a.reader is None


def test_help_opens_the_user_manual_in_the_browser(window, monkeypatch, tmp_path):
    """Help › User Manual (2026-12-03): the manual as web pages in the default browser, so it stays open on its own;
    a chapter and heading open through a page that moves there (Windows drops #fragments of file links)."""
    from molforge.gui import manual
    if manual.manual_dir() is None:
        pytest.skip("no docs/manual in this copy")
    monkeypatch.setenv("MOLFORGE_MANUAL_HTML", str(tmp_path / "manual"))
    opened = []
    monkeypatch.setattr(manual, "open_in_browser", lambda p: opened.append(p) or True)
    next(a for a in window.menuBar().actions()[-1].menu().actions() if a.text() == "User Manual").trigger()                  # the real menu item (triggered passes a bool: 2026-11-21 crash)
    assert opened == [tmp_path / "manual" / "index.html"]
    assert "MolForge User Manual" in opened[0].read_text(encoding="utf-8")
    assert window.user_manual("04-force-fields.md#46-what-it-costs-and-where-it-runs").name == "go.html"
    assert "04-force-fields.html#46-what-it-costs-and-where-it-runs" in opened[-1].read_text(encoding="utf-8")
    assert window.user_manual("no-such-chapter.md").name == "index.html"


def test_every_manual_link_reaches_a_file_and_heading():
    """Each relative link in docs/manual points to an existing file, and each #fragment to a heading of that file."""
    import re as _re

    from molforge.core.manual import manual_dir, slug
    root = manual_dir()
    if root is None:
        pytest.skip("no docs/manual in this copy")
    heads = {}
    for md in root.glob("*.md"):
        heads[md.name] = {slug(h) for h in _re.findall(r"^#{1,6}\s+(.+)$", md.read_text(encoding="utf-8"),
                                                                       _re.M)}
    bad = []
    for md in root.glob("*.md"):
        prose = _re.sub(r"`[^`\n]*`", "", _re.sub(r"^```.*?^```", "", md.read_text(encoding="utf-8"),
                                                    flags=_re.M | _re.S))   # program output is not a link
        for target in _re.findall(r"\]\(([^)\s]+)\)", prose):
            if _re.match(r"[a-z]+:", target):
                continue
            path, _, frag = target.partition("#")
            name = path or md.name
            if not (root / name).exists():
                bad.append(f"{md.name}: {target} (no file)")
            elif frag and name.endswith(".md") and frag not in heads.get(name, set()):
                bad.append(f"{md.name}: {target} (no heading)")
    assert not bad, bad


def test_network_dialog_offers_the_exchange_recipes(window):
    """Phase 3b.3: networks whose bonds exchange can be built from the dialog, so the exchange protocols have one."""
    from molforge.core.react import recipes
    from molforge.gui.views.network import NetworkDialog
    d = NetworkDialog(window)
    d.kind.setCurrentIndex(d.kind.findData("epoxy-thiol"))
    assert d.amine.text() == recipes.DITHIOL_SS and d._form.labelForField(d.amine).text() == "Thiol"
    assert d._form.labelForField(d.n_amine).text() == "Thiol count"
    d._accept()
    r = d.values()["recipe"]
    assert d.result() == 1 and r.exchanges[0][0].name == "thiol-disulfide" and list(r.monomers)[0] == "epoxy"
    d = NetworkDialog(window)
    d.kind.setCurrentIndex(d.kind.findData("epoxy-disulfide"))
    assert d.amine.text() == recipes.AFD
    d._accept()
    r = d.values()["recipe"]
    assert r.exchanges[0][0].name == "disulfide-metathesis" and r.monomers["amine"] == recipes.AFD
    d = NetworkDialog(window)
    d.amine.setText("NCCSSCCN")                                     # a typed-in hardener is kept across kinds
    d.kind.setCurrentIndex(d.kind.findData("epoxy-thiol"))
    assert d.amine.text() == "NCCSSCCN"
    d._accept()
    assert d.result() == 0 and "no thiol" in d.msg.text()


def test_network_dialog_builds_the_imine_recipe(window):
    from molforge.core.react import recipes
    from molforge.gui.views.network import NetworkDialog
    d = NetworkDialog(window)
    d.kind.setCurrentIndex(d.kind.findData("aldehyde-imine"))
    f = d._form
    assert d.epoxy.text() == recipes.TPA and d.amine.text() == recipes.TREN
    assert f.labelForField(d.epoxy).text() == "Aldehyde" and f.labelForField(d.n_epoxy).text() == "Aldehyde count"
    assert not f.isRowVisible(d.epoxy_model) and "aldehyde" in d.target.toolTip()
    d._accept()
    r = d.values()["recipe"]
    assert d.result() == 1 and r.byproducts == ["O"] and list(r.monomers) == ["aldehyde", "amine"]
    d.kind.setCurrentIndex(d.kind.findData("epoxy-amine"))                 # back: the epoxy default returns
    assert d.epoxy.text() == "C1OC1COCCOCC1CO1" and f.labelForField(d.epoxy).text() == "Epoxy"


def test_network_dialog_builds_the_thioester_recipe(window):
    from molforge.core.react import recipes
    from molforge.gui.views.network import NetworkDialog
    d = NetworkDialog(window)
    d.kind.setCurrentIndex(d.kind.findData("aldehyde-imine"))
    d.kind.setCurrentIndex(d.kind.findData("thiol-ene"))                    # one default replaces another
    f = d._form
    assert d.epoxy.text() == recipes.THIOESTER_DIENE and d.amine.text() == recipes.TRITHIOL
    assert f.labelForField(d.epoxy).text() == "Ene" and f.labelForField(d.amine).text() == "Thiol"
    assert not f.isRowVisible(d.epoxy_model) and "C=C" in d.target.toolTip()
    d._accept()
    r = d.values()["recipe"]
    assert d.result() == 1 and r.exchanges[0][0].name == "thiol-thioester" and r.steps[0][0].name == "thiol-ene"
    d2 = NetworkDialog(window)
    d2.kind.setCurrentIndex(d2.kind.findData("thiol-ene"))
    d2.epoxy.setText("C=CCCCC")                                              # an ene with no thioester
    d2._accept()
    assert d2.result() == 0 and "no thioester" in d2.msg.text()


def test_network_dialog_builds_the_urethane_recipe(window):
    from molforge.core.react import recipes
    from molforge.gui.views.network import NetworkDialog
    d = NetworkDialog(window)
    d.kind.setCurrentIndex(d.kind.findData("isocyanate-urethane"))
    f = d._form
    assert d.epoxy.text() == recipes.HDI and d.amine.text() == recipes.TRIOL
    assert f.labelForField(d.epoxy).text() == "Isocyanate" and f.labelForField(d.amine).text() == "Alcohol"
    assert not f.isRowVisible(d.epoxy_model) and "isocyanate" in d.target.toolTip()
    d._accept()
    r = d.values()["recipe"]
    assert d.result() == 1 and r.exchanges[0][0].name == "transcarbamoylation"


def test_network_dialog_builds_the_vinylogous_urethane_recipe(window):
    from molforge.core.react import recipes
    from molforge.gui.views.network import NetworkDialog
    d = NetworkDialog(window)
    d.kind.setCurrentIndex(d.kind.findData("acetoacetate-vu"))
    f = d._form
    assert d.epoxy.text() == recipes.HD_BISACETOACETATE and d.amine.text() == recipes.TRIAMINE
    assert f.labelForField(d.epoxy).text() == "Acetoacetate" and "acetoacetate" in d.target.toolTip()
    d._accept()
    r = d.values()["recipe"]
    assert d.result() == 1 and r.byproducts == ["O"] and r.exchanges[0][0].name == "vu-transamination"


def test_network_dialog_builds_the_diels_alder_recipe(window):
    from molforge.core.react import recipes
    from molforge.gui.views.network import NetworkDialog
    d = NetworkDialog(window)
    d.kind.setCurrentIndex(d.kind.findData("furan-maleimide"))
    f = d._form
    assert d.epoxy.text() == recipes.BISMALEIMIDE and d.amine.text() == recipes.TRIFURAN
    assert f.labelForField(d.epoxy).text() == "Maleimide" and f.labelForField(d.amine).text() == "Furan"
    assert "maleimide" in d.target.toolTip()
    d._accept()
    r = d.values()["recipe"]
    assert d.result() == 1 and [x[0].name for x in r.exchanges] == ["da-forward", "retro-diels-alder"]
