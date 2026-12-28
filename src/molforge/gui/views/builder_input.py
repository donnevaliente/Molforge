"""Builder input (Phase 3a.1): file import, the 3D draw bar, the 2D sketcher (Ketcher), and picking the
reacting atoms of a reaction in the 3D view."""
from __future__ import annotations

from pathlib import Path

import numpy as np
from PySide6.QtCore import QTimer, Signal
from PySide6.QtWidgets import (
    QButtonGroup,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QHBoxLayout,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from molforge.core.build.editor import FRAGMENTS, Hit
from molforge.core.io import importers as im
from molforge.core.model.elements import SYMBOL, Z_OF

from ..widgets.common import button, label, run_waiting, set_status
from ..widgets.viewport import MoleculeViewport

ELEMENTS = ["C", "H", "N", "O", "S", "P", "F", "Cl", "Br", "I", "Si", "B"]


# --------------------------------------------------------------------------- file import
class ImportDialog(QDialog):
    """Read a structure file, show the import report, ask what the file cannot say (the total charge for
    bond perception, whether to add hydrogens, which molecule to keep)."""

    def __init__(self, path: str | Path, parent=None):
        super().__init__(parent)
        self.path = Path(path)
        self.setWindowTitle(f"Import {self.path.name}")
        self.setMinimumSize(620, 480)
        v = QVBoxLayout(self)
        v.addWidget(label(self.path.name, "title"))
        f = QFormLayout()
        self.charge = QSpinBox()
        self.charge.setRange(-20, 20)
        self.charge.setAccessibleName("Total charge")
        self.charge.setToolTip("The file has no bond orders; MolForge works them out from the geometry and this total "
                               "charge. The charge cannot be read from coordinates.")
        self.add_h = QCheckBox("Add hydrogens (Open Babel)")
        self.add_h.setToolTip("For structures without hydrogens: Open Babel perceives the bond orders from the heavy "
                              "atoms and places the hydrogens.")
        self.which = QComboBox()
        self.which.setAccessibleName("Molecules to import")
        f.addRow("Total charge", self.charge)
        f.addRow("", self.add_h)
        f.addRow("Import", self.which)
        self._form = f
        v.addLayout(f)
        self.report = QPlainTextEdit()
        self.report.setReadOnly(True)
        self.report.setAccessibleName("Import report")
        v.addWidget(self.report, 1)
        self.msg = label("", "caption")
        self.msg.setWordWrap(True)
        v.addWidget(self.msg)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.go = bb.addButton("Import", QDialogButtonBox.ButtonRole.AcceptRole)
        self.go.setProperty("variant", "prominent")
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self.result: im.ImportResult | None = None
        self._charge_given = False
        self.charge.valueChanged.connect(self._recharge)
        self.add_h.toggled.connect(lambda _: self.read())
        self.read()

    def _recharge(self, *_):
        self._charge_given = True
        self.read()

    def read(self) -> None:
        try:
            q, add = self.charge.value() if self._charge_given else None, self.add_h.isChecked()
            self.result = run_waiting(self, f"Reading {self.path.name}…", lambda: im.read_structure(
                self.path, charge=q, add_hydrogens=add))
        except Exception as e:
            self.result = None
            self.report.setPlainText("")
            set_status(self.msg, "error", str(e).splitlines()[0])
            self.go.setEnabled(False)
            return
        r = self.result
        perceived = any("bonds found" in n for n in r.notes) or r.needs_charge or r.assumed_charge is not None
        self._form.setRowVisible(self.charge, perceived or self._charge_given)
        self.which.blockSignals(True)
        self.which.clear()
        n = len(r.molecules)
        self.which.addItem(f"Everything ({n} molecule{'s' if n > 1 else ''}, {r.combined.n_atoms} atoms)", -1)
        if n > 1:
            for k, (s, row) in enumerate(zip(r.molecules, r.rows)):
                if k >= 500:
                    break
                self.which.addItem(f"{k + 1}: {row['name']} ({row['formula']})", k)
        self.which.blockSignals(False)
        self._form.setRowVisible(self.which, n > 1)
        self.report.setPlainText(r.report_text())
        if r.problems:
            set_status(self.msg, "warning", r.problems[0])
        elif r.needs_charge:
            set_status(self.msg, "info", "Bond orders were worked out for a total charge of 0. Set the charge if "
                                         "the molecule is an ion.")
        else:
            set_status(self.msg, "ok", "Ready to import.")
        self.go.setEnabled(True)

    def system(self):
        r = self.result
        k = self.which.currentData()
        return r.combined if k in (None, -1) or len(r.molecules) == 1 else r.molecules[int(k)]


# --------------------------------------------------------------------------- 2D sketcher
class SketcherDialog(QDialog):
    """Ketcher (Apache-2.0, EPAM), the standalone build in ``tools/ketcher``, in Qt WebEngine. The drawing
    goes to RDKit as a molfile and comes back as a 3D molecule (``rdkit_bridge.from_molblock``)."""

    def __init__(self, parent=None, molblock: str | None = None, name: str = "sketch"):
        super().__init__(parent)
        from PySide6.QtCore import QUrl
        from PySide6.QtWebEngineCore import QWebEngineSettings
        from PySide6.QtWebEngineWidgets import QWebEngineView

        from molforge.core import tools
        self.setWindowTitle("2D Sketcher")
        self.resize(1100, 760)
        self.name = name
        self._initial = molblock
        v = QVBoxLayout(self)
        self.view = QWebEngineView(self)
        self.view.page().settings().setAttribute(QWebEngineSettings.WebAttribute.LocalContentCanAccessFileUrls, True)
        v.addWidget(self.view, 1)
        row = QHBoxLayout()
        self.msg = label("Loading the sketcher…", "caption")
        row.addWidget(self.msg, 1)
        self.use = button("Use Molecule", "prominent", tooltip="Make a 3D molecule from the drawing (RDKit)")
        self.use.setEnabled(False)
        self.use.clicked.connect(self.take)
        cancel = button("Cancel")
        cancel.clicked.connect(self.reject)
        row.addWidget(cancel)
        row.addWidget(self.use)
        v.addLayout(row)
        self.system = None
        self.ready = False
        k = tools.ketcher()
        if not k.ok:
            set_status(self.msg, "error", "The sketcher is not installed. " + k.notes)
            return
        self.view.load(QUrl.fromLocalFile(str(k.path)))
        self._poll = QTimer(self)
        self._poll.timeout.connect(self._check_ready)
        self._poll.start(400)

    def _js(self, code: str, cb=None):
        self.view.page().runJavaScript(code, 0, cb) if cb else self.view.page().runJavaScript(code)

    def _check_ready(self):
        self._js("!!(window.ketcher && window.ketcher.getMolfile)", self._ready)

    def _ready(self, ok):
        if not ok or self.ready:
            return
        self.ready = True
        self._poll.stop()
        self.use.setEnabled(True)
        set_status(self.msg, "info", "Draw the molecule, then Use Molecule. Hydrogens are added in 3D.")
        if self._initial:
            import json
            self._js(f"window.ketcher.setMolecule({json.dumps(self._initial)})")

    def set_molecule(self, text: str) -> None:
        """Load SMILES or a molfile into the sketcher (once it is ready)."""
        import json
        if self.ready:
            self._js(f"window.ketcher.setMolecule({json.dumps(text)})")
        else:
            self._initial = text

    def take(self):
        set_status(self.msg, "info", "Reading the drawing…")
        self._js("window.__molforge_mf=null; window.ketcher.getMolfile('v2000').then(m=>{window.__molforge_mf=m},"
                 "e=>{window.__molforge_mf='ERROR '+e})")
        self._wait = QTimer(self)
        self._wait.timeout.connect(lambda: self._js("window.__molforge_mf", self._got))
        self._wait.start(200)

    def _got(self, mf):
        if not mf:
            return
        self._wait.stop()
        if mf.startswith("ERROR"):
            set_status(self.msg, "error", mf)
            return
        self.molfile = mf
        try:
            from molforge.core.build.rdkit_bridge import from_molblock
            self.system = from_molblock(mf, self.name)
        except Exception as e:
            set_status(self.msg, "error", str(e).splitlines()[0])
            return
        self.accept()


# --------------------------------------------------------------------------- draw bar
class DrawBar(QWidget):
    """Tools above the 3D view: navigate or draw, element, bond order, hydrogens, fragments, clean up."""

    mode_changed = Signal(str)
    fragment_chosen = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        h = QHBoxLayout(self)
        h.setContentsMargins(0, 4, 0, 4)
        self.nav = QToolButton()
        self.nav.setText("Navigate")
        self.draw = QToolButton()
        self.draw.setText("Draw")
        g = QButtonGroup(self)
        for b, tip in ((self.nav, "Rotate, zoom and pan"),
                       (self.draw, "Click to place atoms, drag from an atom to bond a new one, drag between atoms to "
                                   "bond them, click a bond to change its order. Right click deletes; right drag "
                                   "rotates.")):
            b.setCheckable(True)
            b.setToolTip(tip)
            g.addButton(b)
            h.addWidget(b)
        self.nav.setChecked(True)
        g.buttonClicked.connect(lambda b: self.mode_changed.emit("draw" if b is self.draw else "navigate"))
        self.element = QComboBox()
        for e in ELEMENTS:
            self.element.addItem(e, Z_OF[e])
        self.element.setAccessibleName("Element")
        self.element.setToolTip("Element of new atoms; clicking an atom changes it to this element")
        self.order = QComboBox()
        for t, o in (("Single", 1.0), ("Double", 2.0), ("Triple", 3.0)):
            self.order.addItem(t, o)
        self.order.setAccessibleName("Bond order")
        self.auto_h = QCheckBox("Auto H")
        self.auto_h.setChecked(True)
        self.auto_h.setToolTip("Adjust hydrogens on the atoms each edit touches")
        self.fragment = QComboBox()
        self.fragment.setAccessibleName("Fragment")
        self.fragment.addItem("Fragment…", None)
        for group, items in FRAGMENTS.items():
            self.fragment.addItem(f"— {group} —", None)
            self.fragment.model().item(self.fragment.count() - 1).setEnabled(False)
            for name in items:
                self.fragment.addItem(name, name)
        self.fragment.setToolTip("Then click an atom to attach it in place of a hydrogen, or empty space to place it")
        self.fragment.currentIndexChanged.connect(self._fragment)
        self.add_h_btn = QPushButton("Add Hydrogens")
        self.clean_btn = QPushButton("Clean Up")
        self.clean_btn.setToolTip("Relax the drawing (MMFF94, or UFF when MMFF94 has no parameters)")
        for w in (self.element, self.order, self.auto_h, self.fragment, self.add_h_btn, self.clean_btn):
            h.addWidget(w)
        h.addStretch(1)

    def _fragment(self, i):
        name = self.fragment.itemData(i)
        if name:
            self.fragment_chosen.emit(name)

    def reset_fragment(self):
        self.fragment.blockSignals(True)
        self.fragment.setCurrentIndex(0)
        self.fragment.blockSignals(False)

    def z(self) -> int:
        return int(self.element.currentData())


def to_hit(editor, raw) -> Hit:
    """A viewport hit (kind, row index, world point) as an editor ``Hit`` (stable uids)."""
    kind, idx, point = raw
    if kind == "atom":
        return Hit("atom", editor.uid(idx))
    if kind == "bond":
        return Hit("bond", int(editor.s.topology["bonds"]["uid"][idx]))
    return Hit("empty", None, np.asarray(point, float) if point is not None else np.zeros(3))


# --------------------------------------------------------------------------- reaction from picked atoms
PICK_STEPS = [("a", "Click the atom of the first molecule that forms the new bond."),
              ("b", "Click the atom of the second molecule that forms the new bond."),
              ("break", "Click the atom bonded to it whose bond breaks (for an epoxide: the ring oxygen), or Skip."),
              ("h", "Click the hydrogen of the first molecule that moves, or Skip."),
              ("h_to", "Click the atom of the second molecule the hydrogen moves to.")]


class PickReactionDialog(QDialog):
    """Show two monomers side by side; the user clicks the reacting atoms step by step; MolForge writes the
    reaction definition (``react.custom.reaction_from_picks``) and shows its products."""

    def __init__(self, smiles_a: str, smiles_b: str, parent=None, background: str = "#FFFFFF"):
        super().__init__(parent)
        from molforge.core.build.rdkit_bridge import from_smiles
        self.setWindowTitle("Pick the Reacting Atoms")
        self.resize(900, 640)
        self.a, self.b = from_smiles(smiles_a, "A"), from_smiles(smiles_b, "B")
        self.smiles = (smiles_a, smiles_b)
        shift = np.ptp(self.a.positions[:, 0]) / 2 + np.ptp(self.b.positions[:, 0]) / 2 + 4.0
        self.pos_a = self.a.positions - self.a.positions.mean(axis=0)
        self.pos_b = self.b.positions - self.b.positions.mean(axis=0) + np.array([shift, 0, 0])
        v = QVBoxLayout(self)
        self.step_label = label("", "secondary")
        self.step_label.setWordWrap(True)
        v.addWidget(self.step_label)
        self.view = MoleculeViewport(background=background)
        self.view.set_mode("pick")
        self.view.picked.connect(lambda hit: hit[0] == "atom" and self.pick(hit[1]))
        v.addWidget(self.view, 1)
        row = QHBoxLayout()
        self.again = QCheckBox("React again at the same atom (for example a primary amine's second reaction)")
        self.again.setChecked(True)
        row.addWidget(self.again, 1)
        self.skip = button("Skip")
        self.skip.clicked.connect(self.skip_step)
        self.restart = button("Start Over")
        self.restart.clicked.connect(self.reset)
        row.addWidget(self.restart)
        row.addWidget(self.skip)
        v.addLayout(row)
        self.result_text = QPlainTextEdit()
        self.result_text.setReadOnly(True)
        self.result_text.setMaximumHeight(120)
        v.addWidget(self.result_text)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.ok = bb.addButton("Use Reaction", QDialogButtonBox.ButtonRole.AcceptRole)
        self.ok.setProperty("variant", "prominent")
        bb.accepted.connect(self._accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self.defs = []
        self.reset()
        el = np.concatenate([self.a.atoms["element"], self.b.atoms["element"]])
        bonds = np.vstack([self.a.topology["bonds"]["atoms"], self.b.topology["bonds"]["atoms"] + self.a.n_atoms])
        self.view.show_system(el, np.vstack([self.pos_a, self.pos_b]), bonds)

    def reset(self):
        self.picks: dict = {}
        self.step = 0
        self.defs = []
        self.ok.setEnabled(False)
        self.result_text.setPlainText("")
        self._show_step()

    def _show_step(self):
        if self.step < len(PICK_STEPS):
            self.step_label.setText(f"Step {self.step + 1} of {len(PICK_STEPS)}: {PICK_STEPS[self.step][1]}")
            self.skip.setEnabled(PICK_STEPS[self.step][0] in ("break", "h"))
        else:
            self.step_label.setText("Done. Check the reaction below, then Use Reaction.")
            self.skip.setEnabled(False)

    def _which(self, idx: int) -> tuple[str, int]:
        return ("a", idx) if idx < self.a.n_atoms else ("b", idx - self.a.n_atoms)

    def pick(self, idx: int) -> None:
        """An atom was clicked (index in the side-by-side display: A's atoms first, then B's)."""
        if self.step >= len(PICK_STEPS):
            return
        role = PICK_STEPS[self.step][0]
        mol, i = self._which(int(idx))
        sym = SYMBOL[int((self.a if mol == "a" else self.b).atoms["element"][i])]
        need = {"a": "a", "b": "b", "h": "a", "h_to": "b"}.get(role)
        if need and mol != need:
            set_status(self.step_label, "warning", f"That atom is on the {'first' if mol == 'a' else 'second'} "
                                                   f"molecule. {PICK_STEPS[self.step][1]}")
            return
        if role == "break":
            self.picks["break_on"] = mol
        self.picks[role] = i
        self.result_text.appendPlainText(f"{role}: {sym}{i + 1} of molecule {mol.upper()}")
        self.step += 1
        self._advance()

    def skip_step(self):
        role = PICK_STEPS[self.step][0]
        self.step += 1
        if role == "h":
            self.step += 1                              # no hydrogen: no acceptor either
        self._advance()

    def _advance(self):
        self._show_step()
        if self.step >= len(PICK_STEPS):
            self._build()

    def _build(self):
        from molforge.core.react import custom, recipes
        p = self.picks
        try:
            self.defs = custom.reaction_from_picks(self.a, self.b, p["a"], p["b"], p.get("break"),
                                                   p.get("break_on", "b"), p.get("h"), p.get("h_to"),
                                                   name="picked", react_again=self.again.isChecked())
            prods = [recipes.adduct_smiles(self.defs[0], list(self.smiles))]
            if len(self.defs) > 1:
                prods.append(recipes.adduct_smiles(self.defs[1], [prods[0], self.smiles[1]]))
        except Exception as e:
            set_status(self.step_label, "error", str(e).splitlines()[0])
            self.defs = []
            return
        self.result_text.appendPlainText("\n".join(f"{d.name}: {d.smarts}" for d in self.defs))
        self.result_text.appendPlainText("products: " + "; ".join(prods))
        self.ok.setEnabled(True)

    def _accept(self):
        if self.defs:
            self.accept()


__all__ = ["ImportDialog", "SketcherDialog", "DrawBar", "PickReactionDialog", "to_hit"]
