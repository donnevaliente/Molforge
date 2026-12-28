"""Build › Crystal… and Build › Cleave Surface… (ADR-0035 §5).

- **Crystal…**: open a CIF, POSCAR/CONTCAR or extended XYZ file; choose the arrangement of partly occupied sites; see
  the space group, the kind of crystal, its density and its molecules; choose the cell (as read, conventional,
  primitive), a near-orthogonal cell (its strain shown, accepted by choosing it) and the repeats.
- **Cleave Surface…**: Miller indices, the thickness and vacuum, the surface repeats; Find Terminations lists each
  distinct termination with what it cuts, whether the slab is symmetric or polar (its dipole), and the atoms on each
  face; the numbers of the slab to be built are shown before Cleave.

The dialogs only choose; ``BuildView.open_crystal`` and ``BuildView.cleave_surface`` build, and type a molecular
crystal's species with the force field chosen on the Force Field page.
"""
from __future__ import annotations

from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QHeaderView,
    QLineEdit,
    QListWidget,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..widgets.common import label, set_status

FILTER = "Crystal structures (*.cif *.vasp POSCAR* CONTCAR* *.extxyz *.xyz);;All files (*)"
CELLS = (("as-read", "As read"), ("conventional", "Conventional standard cell"),
         ("primitive", "Primitive standard cell"))


def _spin_row(prefixes, lo=1, hi=30, value=1):
    w = QWidget()
    h = QHBoxLayout(w)
    h.setContentsMargins(0, 0, 0, 0)
    spins = []
    for p in prefixes:
        sp = QSpinBox()
        sp.setRange(lo, hi)
        sp.setValue(value)
        sp.setPrefix(p)
        sp.setAccessibleName(p.strip())
        h.addWidget(sp)
        spins.append(sp)
    h.addStretch(1)
    return w, spins


class CrystalDialog(QDialog):
    """Read a crystal and choose its cell. ``crystal()`` gives the result (``core.build.crystal.Crystal``)."""

    def __init__(self, parent=None, path: str | None = None):
        super().__init__(parent)
        self.setWindowTitle("Crystal")
        self.resize(720, 640)
        self._base = None                 # the crystal as read
        self._cands = []
        v = QVBoxLayout(self)
        v.addWidget(label("A crystal from a CIF, a POSCAR/CONTCAR (VASP) or an extended XYZ file. Molecular crystals "
                          "are typed one molecule of each kind at a time (as a packed liquid is) and put back at "
                          "their places; other solids need a force field that covers them (INTERFACE FF, an ML "
                          "potential).", "secondary"))
        f = QFormLayout()
        row = QHBoxLayout()
        self.file = QLineEdit()
        self.file.setReadOnly(True)
        self.file.setPlaceholderText("No file")
        self.file.setAccessibleName("Crystal file")
        self.browse = QPushButton("Open…")
        self.browse.clicked.connect(self._open)
        row.addWidget(self.file, 1)
        row.addWidget(self.browse)
        f.addRow("File", row)
        self.arrangement = QComboBox()
        self.arrangement.setAccessibleName("Arrangement of partly occupied sites")
        self.arrangement.setEnabled(False)
        self.arrangement.currentIndexChanged.connect(self._reload)
        f.addRow("Arrangement", self.arrangement)
        self.cell = QComboBox()
        for k, t in CELLS:
            self.cell.addItem(t, k)
        self.cell.setAccessibleName("Cell")
        self.cell.currentIndexChanged.connect(self._reload)
        f.addRow("Cell", self.cell)
        self.ortho = QCheckBox("Make the cell orthogonal (a supercell, with its strain)")
        self.ortho.toggled.connect(self._update)
        f.addRow("", self.ortho)
        self.strain = QDoubleSpinBox()
        self.strain.setRange(0.0, 10.0)
        self.strain.setDecimals(2)
        self.strain.setValue(2.0)
        self.strain.setSuffix(" % largest strain")
        self.strain.setAccessibleName("Largest strain accepted")
        self.strain.valueChanged.connect(self._update)
        f.addRow("", self.strain)
        self.cands = QListWidget()
        self.cands.setAccessibleName("Near-orthogonal supercells")
        self.cands.setMaximumHeight(110)
        self.cands.currentRowChanged.connect(self._summary)
        f.addRow("Orthogonal cells", self.cands)
        w, self.reps = _spin_row(("a × ", "b × ", "c × "))
        for sp in self.reps:
            sp.valueChanged.connect(self._summary)
        f.addRow("Repeat", w)
        v.addLayout(f)
        from PySide6.QtCore import Qt
        from PySide6.QtGui import QFontDatabase
        self.report = label("")
        self.report.setFont(QFontDatabase.systemFont(QFontDatabase.SystemFont.FixedFont))
        self.report.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.report.setAccessibleName("Crystal report")
        self.report.setAlignment(Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignLeft)
        v.addWidget(self.report, 1)
        self.msg = label("", "caption")
        v.addWidget(self.msg)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.ok = bb.addButton("Use Crystal", QDialogButtonBox.ButtonRole.AcceptRole)
        self.ok.setDefault(True)
        self.ok.setEnabled(False)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self._update()
        if path:
            self.set_file(path)

    # ---- file
    def _open(self):
        p, _ = QFileDialog.getOpenFileName(self, "Open Crystal", "", FILTER)
        if p:
            self.set_file(p)

    def set_file(self, path: str):
        from molforge.core.build import chain_crystal as cc
        self.file.setText(str(path))
        self.arrangement.blockSignals(True)
        self.arrangement.clear()
        groups = []
        if str(path).lower().endswith(".cif"):
            try:
                part = cc.partial_sites(path)
            except Exception:                         # the reader reports it below
                part = []
            groups = sorted({s.group or s.label[-1:] for s in part})
        for g in groups:
            self.arrangement.addItem(f"Arrangement {g}", g)
        self.arrangement.setEnabled(bool(groups))
        if not groups:
            self.arrangement.addItem("No partly occupied sites", None)
        self.arrangement.blockSignals(False)
        self._reload()

    def _reload(self):
        from molforge.core.build import crystal as cx
        path = self.file.text()
        self._base = None
        if not path:
            return self._update()
        try:
            cr = cx.read_crystal(path, keep=self.arrangement.currentData())
            k = self.cell.currentData()
            if k == "conventional":
                cr = cx.conventional(cr)
            elif k == "primitive":
                cr = cx.primitive(cr)
            self._base = cr
            set_status(self.msg, "info", "")
        except Exception as e:                       # shown to the user
            set_status(self.msg, "error", str(e).splitlines()[0])
        self._update()

    # ---- cell
    def _update(self):
        from molforge.core.build import crystal as cx
        self.strain.setEnabled(self.ortho.isChecked())
        self.cands.setEnabled(self.ortho.isChecked())
        self.cands.blockSignals(True)
        self.cands.clear()
        self._cands = []
        if self._base is not None and self.ortho.isChecked():
            self._cands = cx.near_orthogonal(self._base, max_strain=self.strain.value() / 100.0)
            for c in self._cands:
                self.cands.addItem(c.text())
            if self._cands:
                self.cands.setCurrentRow(0)
            else:
                self.cands.addItem(f"None within {self.strain.value():.2f} % (up to 8 cells)")
        self.cands.blockSignals(False)
        self._summary()

    def _summary(self, *_):
        cr = self.crystal()
        self.ok.setEnabled(cr is not None)
        if cr is None:
            self.report.setText("")
            return
        text = cr.report_text()
        if cr.kind in ("molecular", "ionic") and any(len(g) > 1 for g in cr.molecules()):
            try:
                sp = cr.species()
                text += "\nspecies: " + ", ".join(f"{n} × {m.meta.get('smiles', m.name)}" for m, (_, n)
                                                  in zip(sp.molecules, sp.counts()))
                if sp.problems:
                    text += "\nproblems: " + "; ".join(sp.problems)
            except Exception as e:                   # shown to the user
                text += f"\nspecies: {e}"
            note = cr.narrow_note()
            if note:
                text += "\n" + note
        self.report.setText(text)

    def crystal(self):
        """The crystal with the cell chosen (None until a file is read)."""
        from molforge.core.build import crystal as cx
        if self._base is None:
            return None
        cr = self._base
        if self.ortho.isChecked():
            k = self.cands.currentRow()
            if not self._cands or k < 0:
                return None
            cr = cx.orthogonalise(cr, self._cands[k])
        reps = [sp.value() for sp in self.reps]
        if reps != [1, 1, 1]:
            cr = cx.supercell(cr, reps)
        return cr

    def values(self) -> dict:
        return {"path": self.file.text(), "keep": self.arrangement.currentData(), "cell": self.cell.currentData(),
                "orthogonal": self.ortho.isChecked(), "max_strain": self.strain.value() / 100.0,
                "repeats": [sp.value() for sp in self.reps]}


class CleaveDialog(QDialog):
    """Choose a surface of ``crystal``: Miller indices, thickness, vacuum, repeats, and the termination."""

    COLUMNS = ("#", "What it cuts", "Faces", "Polarity", "Top face", "Bottom face")

    def __init__(self, crystal, parent=None):
        super().__init__(parent)
        self.crystal = crystal
        self.terms = None
        self.setWindowTitle(f"Cleave Surface: {crystal.name}")
        self.resize(860, 600)
        v = QVBoxLayout(self)
        v.addWidget(label(f"{crystal.name}: {crystal.formula()}, {crystal.space_group()}, a {crystal.kind} crystal. "
                          + ("Cuts run between whole molecules (MolForge)." if crystal.kind == "molecular" else
                             "Terminations from pymatgen's slab generator; MolForge counts the bonds each cuts."),
                          "secondary"))
        f = QFormLayout()
        w, self.hkl = _spin_row(("h ", "k ", "l "), lo=-9, hi=9, value=0)
        self.hkl[2].setValue(1)
        f.addRow("Miller indices", w)
        self.layers = QSpinBox()
        self.layers.setRange(1, 40)
        self.layers.setValue(3)
        self.layers.setSuffix(" × d(hkl)")
        self.layers.setAccessibleName("Thickness in interplanar periods")
        f.addRow("Thickness", self.layers)
        self.vacuum = QDoubleSpinBox()
        self.vacuum.setRange(0.0, 200.0)
        self.vacuum.setValue(30.0)
        self.vacuum.setSuffix(" Å")
        self.vacuum.setAccessibleName("Vacuum above the slab")
        f.addRow("Vacuum", self.vacuum)
        w, self.reps = _spin_row(("a × ", "b × "))
        f.addRow("Surface repeats", w)
        self.symmetric = QCheckBox("Symmetric slab (both faces the same termination)")
        self.symmetric.setChecked(True)
        f.addRow("", self.symmetric)
        self.rect = QCheckBox("Rectangular surface cell when the lattice is oblique (exact only)")
        self.rect.setChecked(True)
        f.addRow("", self.rect)
        v.addLayout(f)
        row = QHBoxLayout()
        self.find = QPushButton("Find Terminations")
        self.find.clicked.connect(self.find_terminations)
        row.addWidget(self.find)
        row.addStretch(1)
        v.addLayout(row)
        self.table = QTableWidget(0, len(self.COLUMNS))
        self.table.setHorizontalHeaderLabels(self.COLUMNS)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        self.table.setAccessibleName("Terminations")
        self.table.itemSelectionChanged.connect(self._preview)
        v.addWidget(self.table, 1)
        self.preview = label("Find Terminations lists the surfaces of these indices.", "caption")
        self.preview.setWordWrap(True)
        v.addWidget(self.preview)
        for sp in (*self.hkl, self.layers):
            sp.valueChanged.connect(self._stale)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.ok = bb.addButton("Cleave", QDialogButtonBox.ButtonRole.AcceptRole)
        self.ok.setDefault(True)
        self.ok.setEnabled(False)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)

    def hkl_value(self) -> tuple[int, int, int]:
        return tuple(sp.value() for sp in self.hkl)

    def _stale(self, *_):
        self.terms = None
        self.table.setRowCount(0)
        self.ok.setEnabled(False)
        set_status(self.preview, "info", "Indices or thickness changed: Find Terminations again.")

    def find_terminations(self):
        from molforge.core.build import cleave as cl
        try:
            self.terms = cl.terminations(self.crystal, self.hkl_value(), layers=self.layers.value(),
                                         vacuum=self.vacuum.value())
        except Exception as e:                       # shown to the user
            self.terms = None
            set_status(self.preview, "error", str(e).splitlines()[0])
            return None
        self.table.setRowCount(len(self.terms.terms))
        for r, t in enumerate(self.terms.terms):
            cut = (f"{t.hbonds_cut_nm2:.2f} H-bonds, {t.contacts_cut_nm2:.0f} contacts /nm²; gap {t.gap_A:+.2f} Å"
                   if t.route == "molecular" else f"{t.bonds_cut_nm2:.2f} bonds /nm² per face")
            cells = (str(r + 1), cut, ("symmetric" if t.symmetric else "different")
                     + ("" if t.stoichiometric else ", non-stoichiometric"),
                     f"polar, {t.dipole_D_nm2:+.1f} D/nm²" if t.polar else "nonpolar", t.top or "–", t.bottom or "–")
            for c, text in enumerate(cells):
                self.table.setItem(r, c, QTableWidgetItem(text))
        if self.terms.terms:
            self.table.selectRow(0)
        return self.terms

    def _preview(self):
        k = self.termination()
        if self.terms is None or k is None:
            self.ok.setEnabled(False)
            return
        t = self.terms.terms[k]
        from molforge.core.build import cleave as cl
        d = (self.terms.info.get("d") or cl.surface_basis(self.crystal.cell, self.terms.hkl)[1])
        warn = ""
        if self.symmetric.isChecked() and not t.symmetric:
            warn = (" Its faces differ: with Symmetric slab on, pymatgen removes atoms from one face (extended "
                    "solids), or another termination is needed (molecular crystals)." if any(
                        u.symmetric for u in self.terms.terms) or t.route == "pymatgen" else
                    " No termination of these indices is symmetric: the slab is polar, its dipole stated.")
        set_status(self.preview, "warning" if warn else "info",
                   f"Termination {k + 1}: about {self.layers.value() * d:.1f} Å of crystal (d(hkl) = {d:.3f} Å), "
                   f"{self.vacuum.value():g} Å of vacuum, surface cell × {self.reps[0].value()} × "
                   f"{self.reps[1].value()}." + warn)
        self.ok.setEnabled(True)

    def termination(self) -> int | None:
        rows = self.table.selectionModel().selectedRows() if self.table.selectionModel() else []
        return rows[0].row() if rows else None

    def values(self) -> dict:
        return {"hkl": self.hkl_value(), "termination": self.termination() or 0, "layers": self.layers.value(),
                "vacuum": self.vacuum.value(), "repeats": (self.reps[0].value(), self.reps[1].value()),
                "symmetric": self.symmetric.isChecked(), "rectangular": self.rect.isChecked()}


def crystal_file_dialog(parent) -> str | None:
    p, _ = QFileDialog.getOpenFileName(parent, "Open Crystal", "", FILTER)
    return p or None



def project_slabs(project) -> list:
    """The project's saved structures that are slabs (a cell and a slab record), as paths."""
    if project is None:
        return []
    import json
    out = []
    for p in sorted(project.path("structures").glob("*.cjson")):
        try:
            d = json.loads(p.read_text(encoding="utf-8"))
        except Exception:                             # not ours, or unreadable: not listed
            continue
        if (d.get("molforge") or {}).get("meta", {}).get("slab") and d.get("unitCell"):
            out.append(p)
    return out


class StackDialog(QDialog):
    """Choose the slabs (bottom first), the gaps and the strain accepted; Find Matches lists the matched lateral
    cells; Stack builds the one chosen."""

    def __init__(self, slabs: list, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Stack Layers")
        self.resize(820, 600)
        self.matches = []
        v = QVBoxLayout(self)
        v.addWidget(label("Slabs stacked along z, bottom first. Their lateral cells are matched by surface supercells; "
                          "the first slab keeps its cell and the others are strained onto it (molecules move "
                          "rigidly). Typed molecular slabs stay typed.", "secondary"))
        row = QHBoxLayout()
        self.list = QListWidget()
        self.list.setAccessibleName("Slabs, bottom first")
        self.list.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        for s in slabs:
            self._add(s)
        row.addWidget(self.list, 1)
        col = QVBoxLayout()
        self.add_file = QPushButton("Add File…")
        self.add_file.clicked.connect(self._add_file)
        self.up = QPushButton("Move Up")
        self.up.clicked.connect(lambda: self._move(-1))
        self.down = QPushButton("Move Down")
        self.down.clicked.connect(lambda: self._move(1))
        self.remove = QPushButton("Remove")
        self.remove.clicked.connect(self._remove)
        for b in (self.add_file, self.up, self.down, self.remove):
            col.addWidget(b)
        col.addStretch(1)
        row.addLayout(col)
        v.addLayout(row, 1)
        f = QFormLayout()
        self.gap = QDoubleSpinBox()
        self.gap.setRange(0.5, 50.0)
        self.gap.setValue(3.0)
        self.gap.setSuffix(" Å")
        self.gap.setAccessibleName("Gap between slabs")
        f.addRow("Gap between slabs", self.gap)
        self.vacuum = QDoubleSpinBox()
        self.vacuum.setRange(0.0, 200.0)
        self.vacuum.setValue(30.0)
        self.vacuum.setSuffix(" Å")
        self.vacuum.setAccessibleName("Vacuum above the stack")
        f.addRow("Vacuum", self.vacuum)
        self.strain = QDoubleSpinBox()
        self.strain.setRange(0.0, 10.0)
        self.strain.setValue(2.0)
        self.strain.setSuffix(" % largest strain")
        self.strain.setAccessibleName("Largest strain accepted")
        f.addRow("Strain", self.strain)
        self.cells = QSpinBox()
        self.cells.setRange(1, 64)
        self.cells.setValue(12)
        self.cells.setSuffix(" cells at most")
        self.cells.setAccessibleName("Largest surface supercell per slab")
        f.addRow("Supercells", self.cells)
        v.addLayout(f)
        self.find = QPushButton("Find Matches")
        self.find.clicked.connect(self.find_matches)
        v.addWidget(self.find)
        self.table = QListWidget()
        self.table.setAccessibleName("Matches")
        self.table.currentRowChanged.connect(lambda r: self.ok.setEnabled(r >= 0 and bool(self.matches)))
        v.addWidget(self.table, 1)
        self.msg = label("", "caption")
        v.addWidget(self.msg)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.ok = bb.addButton("Stack", QDialogButtonBox.ButtonRole.AcceptRole)
        self.ok.setDefault(True)
        self.ok.setEnabled(False)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)

    def _add(self, s):
        from PySide6.QtCore import Qt
        from PySide6.QtWidgets import QListWidgetItem
        it = QListWidgetItem(f"{s.name}: {s.n_atoms} atoms, {abs(float(s.cell.matrix[0, 0] * s.cell.matrix[1, 1])) / 100:.3f} "
                             f"nm²")
        it.setData(Qt.ItemDataRole.UserRole, s)
        self.list.addItem(it)
        self._stale()

    def _add_file(self):
        from molforge.core.io.cjson import read_cjson
        p, _ = QFileDialog.getOpenFileName(self, "Add Slab", "", "MolForge structures (*.cjson)")
        if p:
            try:
                self._add(read_cjson(p))
            except Exception as e:                   # shown to the user
                set_status(self.msg, "error", str(e).splitlines()[0])

    def _move(self, d):
        r = self.list.currentRow()
        if r < 0 or not 0 <= r + d < self.list.count():
            return
        it = self.list.takeItem(r)
        self.list.insertItem(r + d, it)
        self.list.setCurrentRow(r + d)
        self._stale()

    def _remove(self):
        r = self.list.currentRow()
        if r >= 0:
            self.list.takeItem(r)
            self._stale()

    def _stale(self):
        self.matches = []
        if hasattr(self, "table"):
            self.table.clear()
            self.ok.setEnabled(False)

    def slabs(self) -> list:
        from PySide6.QtCore import Qt
        return [self.list.item(k).data(Qt.ItemDataRole.UserRole) for k in range(self.list.count())]

    def find_matches(self):
        from molforge.core.build import layers as ly
        self.table.clear()
        try:
            self.matches = ly.match(self.slabs(), max_strain=self.strain.value() / 100.0, max_cells=self.cells.value())
        except Exception as e:                       # shown to the user
            self.matches = []
            set_status(self.msg, "error", str(e).splitlines()[0])
            return []
        for k, m in enumerate(self.matches):
            self.table.addItem(f"#{k + 1}  {m.text()}")
        if self.matches:
            self.table.setCurrentRow(0)
            set_status(self.msg, "info", "Choose a match: the smallest area is first.")
        else:
            set_status(self.msg, "warning", f"No match within {self.strain.value():.2f} % and {self.cells.value()} "
                                            "cells: raise either.")
        return self.matches

    def values(self) -> dict:
        return {"match": max(self.table.currentRow(), 0), "gap": self.gap.value(), "vacuum": self.vacuum.value()}
