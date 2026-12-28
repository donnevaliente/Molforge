"""Export to QM, the region chooser and the QM result window (Phase 5.3; core in ``molforge.core.qm``)."""
from __future__ import annotations

from pathlib import Path

import numpy as np
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import (
    QButtonGroup,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLineEdit,
    QPlainTextEdit,
    QRadioButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from molforge.core.qm import orca as qo
from molforge.core.qm.result import QMResult

from ..widgets.common import label, set_status


def hill_formula(symbols) -> str:
    from collections import Counter
    c = Counter(symbols)
    order = (["C", "H"] if "C" in c else []) + sorted(k for k in c if k not in (("C", "H") if "C" in c else ()))
    return "".join(f"{k}{c[k] if c[k] > 1 else ''}" for k in order)


def _ids(text: str) -> list[int]:
    out = []
    for part in text.replace(" ", "").split(","):
        if part:
            out.append(int(part))
    return out


class RegionDialog(QDialog):
    """The centre atoms and the radius of a region to cut out of a structure, with a live preview of the result."""

    def __init__(self, system, centre: list[int] | None = None, parent=None, what: str = "the box"):
        super().__init__(parent)
        from molforge.core.qm.region import RegionError, cut_region
        self._cut, self._err = cut_region, RegionError
        self.setWindowTitle("Cut a Region for QM")
        self.setMinimumWidth(560)
        self.system, self.region = system, None
        v = QVBoxLayout(self)
        intro = label(f"Atoms of {what} within the radius of the centre atoms, with their hydrogens. The region is "
                      "cut only at C–C single bonds between sp3 carbons (anything else is pulled in) and each cut "
                      "ends in a hydrogen 1.09 Å from its carbon. The total charge is the one that closes every "
                      "valence.", "secondary")
        intro.setWordWrap(True)
        v.addWidget(intro)
        f = QFormLayout()
        self.centre = QLineEdit(", ".join(str(i + 1) for i in (centre or [])))
        self.centre.setPlaceholderText("atom numbers, as in the data file: e.g. 120, 121")
        self.centre.setAccessibleName("Centre atoms")
        self.radius = QDoubleSpinBox()
        self.radius.setRange(1.5, 15.0)
        self.radius.setValue(5.0)
        self.radius.setSuffix(" Å")
        self.radius.setAccessibleName("Region radius")
        f.addRow("Centre atoms", self.centre)
        f.addRow("Radius", self.radius)
        v.addLayout(f)
        self.preview = label("", "caption")
        self.preview.setWordWrap(True)
        v.addWidget(self.preview)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.ok = bb.addButton("Continue", QDialogButtonBox.ButtonRole.AcceptRole)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(250)
        self._timer.timeout.connect(self.update_preview)
        self.centre.textChanged.connect(lambda _=None: self._timer.start())
        self.radius.valueChanged.connect(lambda _=None: self._timer.start())
        self.update_preview()

    def update_preview(self):
        self.region = None
        try:
            idx = [i - 1 for i in _ids(self.centre.text())]
            if not idx:
                raise self._err("give the centre atoms")
            if any(not 0 <= i < self.system.n_atoms for i in idx):
                raise self._err(f"atom numbers run from 1 to {self.system.n_atoms}")
            self.region = self._cut(self.system, idx, radius=self.radius.value())
            notes = " ".join(self.region.notes)
            set_status(self.preview, "warning" if notes else "ok", self.region.summary() + (f". {notes}" if notes else ""))
        except (ValueError, self._err) as e:
            set_status(self.preview, "warning", str(e))
        self.ok.setEnabled(self.region is not None)


class ExportQMDialog(QDialog):
    """What to compute, at which level, and where: this PC or a cluster job bundle."""

    def __init__(self, system, name: str, charge: int = 0, parent=None, what: str = "", several: int = 0):
        super().__init__(parent)
        from molforge.core.remote.profile import list_profiles
        self.setWindowTitle("Export to QM")
        self.setMinimumWidth(600)
        self.system, self.name = system, name
        self.profiles = list_profiles()
        v = QVBoxLayout(self)
        formula = hill_formula(system.symbols())
        head = label(f"{name} ({formula}): {what}" if what else f"{name}: {system.n_atoms} atoms ({formula})",
                     "secondary")
        head.setWordWrap(True)
        v.addWidget(head)
        f = QFormLayout()
        self.kind = QComboBox()
        for k, (t, _kw) in qo.KINDS.items():
            self.kind.addItem(t, k)
        self.level = QComboBox()
        for k, (t, _kw, why) in qo.LEVELS.items():
            self.level.addItem(t, k)
            self.level.setItemData(self.level.count() - 1, why, 3)          # tooltip
        self.level.addItem("Other (ORCA keywords)", "")
        self.keywords = QLineEdit()
        self.keywords.setPlaceholderText("e.g. PBE0 D4 def2-SVP")
        self.charge = QSpinBox()
        self.charge.setRange(-20, 20)
        self.charge.setValue(int(charge))
        self.mult = QSpinBox()
        self.mult.setRange(1, 9)
        self.mult.setValue(qo.default_multiplicity(system.atoms["element"], int(charge)))
        self.population = QCheckBox("CHELPG and Hirshfeld charges (Mulliken and Löwdin always)")
        self.population.setChecked(True)
        self.scan_atoms = QLineEdit()
        self.scan_atoms.setPlaceholderText("2, 3 or 4 atom numbers: a distance, angle or dihedral")
        self.scan_from, self.scan_to = QDoubleSpinBox(), QDoubleSpinBox()
        for w in (self.scan_from, self.scan_to):
            w.setRange(-360.0, 360.0)
            w.setDecimals(3)
        self.scan_n = QSpinBox()
        self.scan_n.setRange(2, 200)
        self.scan_n.setValue(12)
        scan = QWidget()
        sh = QHBoxLayout(scan)
        sh.setContentsMargins(0, 0, 0, 0)
        for w in (self.scan_atoms, label("from"), self.scan_from, label("to"), self.scan_to, label("points"),
                  self.scan_n):
            sh.addWidget(w)
        self.scan_row = scan
        self.product = QLineEdit()
        self.product.setPlaceholderText("the product geometry: an .xyz file, same atoms in the same order")
        for lab_, w in (("Job", self.kind), ("Level", self.level), ("ORCA keywords", self.keywords),
                        ("Total charge", self.charge), ("Multiplicity", self.mult), ("", self.population),
                        ("Scan", scan), ("Product", self.product)):
            w.setAccessibleName(lab_ or "Population analysis")
            f.addRow(lab_, w)
        v.addLayout(f)
        where = QWidget()
        wh = QHBoxLayout(where)
        wh.setContentsMargins(0, 0, 0, 0)
        self.here = QRadioButton("This PC")
        self.cluster = QRadioButton("A cluster (job bundle)")
        g = QButtonGroup(self)
        g.addButton(self.here)
        g.addButton(self.cluster)
        self.here.setChecked(True)
        self.cores = QSpinBox()
        self.cores.setRange(1, 128)
        self._elements, self._auto_cores = system.elements, 0
        self._suggest_cores()
        self.level.currentIndexChanged.connect(self._suggest_cores)
        wh.addWidget(self.here)
        wh.addWidget(label("cores"))
        wh.addWidget(self.cores)
        wh.addSpacing(16)
        wh.addWidget(self.cluster)
        wh.addStretch(1)
        f2 = QFormLayout()
        f2.addRow("Run on", where)
        self.who = QComboBox()
        for p in self.profiles:
            self.who.addItem(p.alias, p.alias)
        self.cluster.setEnabled(bool(self.profiles))
        self.part = QComboBox()
        self.ntasks = QSpinBox()
        self.ntasks.setRange(1, 1024)
        self.ntasks.setValue(16)
        self.wall = QSpinBox()
        self.wall.setRange(10, 60 * 24 * 7)
        self.wall.setValue(120)
        self.wall.setSuffix(" min")
        self.account = QLineEdit()
        self.account.setPlaceholderText("required: the allocation the job is charged to")
        self.cluster_rows = [("Cluster", self.who), ("Partition", self.part), ("Cores", self.ntasks),
                             ("Wall time", self.wall), ("Account", self.account)]
        for lab_, w in self.cluster_rows:
            w.setAccessibleName(lab_)
            f2.addRow(lab_, w)
        v.addLayout(f2)
        self.msg = label("", "caption")
        self.msg.setWordWrap(True)
        v.addWidget(self.msg)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.go = bb.addButton("Run Here", QDialogButtonBox.ButtonRole.AcceptRole)
        self.go.setProperty("variant", "prominent")
        self.go.setDefault(True)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self.several = several
        if several:                               # labelling: energies and forces, each structure's own charge
            self.setWindowTitle("Label Structures with QM")
            self.kind.setCurrentIndex(self.kind.findData("engrad"))
            for w in (self.kind, self.charge, self.mult, self.scan_row, self.product):
                w.setEnabled(False)
            self.charge.setToolTip("each region's own charge (the one that closes its valences)")
            self.population.setChecked(False)          # training labels need energies and forces only
        self.who.currentIndexChanged.connect(self._fill_partitions)
        self._fill_partitions()
        for sig in (self.kind.currentIndexChanged, self.level.currentIndexChanged, self.here.toggled,
                    self.account.textChanged, self.scan_atoms.textChanged, self.product.textChanged,
                    self.charge.valueChanged, self.mult.valueChanged):
            sig.connect(lambda *_: self._refresh())
        self._refresh()

    def _fill_partitions(self, *_):
        self.part.clear()
        self.part.addItem("Cluster default", "")
        if self.profiles:
            for q in self.profiles[self.who.currentIndex()].partitions:
                self.part.addItem(q["name"], q["name"])

    def _suggest_cores(self, *_):
        """The cores this molecule gains from (few when it is small), until the user sets a number. The larger basis
        sets of the other levels keep more cores busy."""
        from molforge.core.ff.qmcost import default_nprocs, nprocs_for
        if self._auto_cores and self.cores.value() != self._auto_cores:
            return
        self._auto_cores = nprocs_for(self._elements) if self.level.currentData() == "hf" else default_nprocs()
        self.cores.setValue(self._auto_cores)

    def job(self) -> qo.QMJob:
        kind = self.kind.currentData()
        scan = None
        if kind == "scan":
            scan = {"atoms": [i - 1 for i in _ids(self.scan_atoms.text())], "start": self.scan_from.value(),
                    "end": self.scan_to.value(), "points": self.scan_n.value()}
        product = None
        if kind == "nebts" and self.product.text().strip():
            lines = Path(self.product.text().strip()).read_text().splitlines()
            n = int(lines[0])
            product = [[float(v) for v in ln.split()[1:4]] for ln in lines[2:2 + n]]
        return qo.QMJob(kind=kind, level=self.level.currentData() or "", keywords=self.keywords.text().strip()
                        if not self.level.currentData() else "", charge=self.charge.value(),
                        multiplicity=self.mult.value(), nprocs=self.cores.value(),
                        population=self.population.isChecked(), scan=scan, product=product)

    def _refresh(self):
        kind = self.kind.currentData()
        self.keywords.setEnabled(not self.level.currentData())
        self.scan_row.setEnabled(kind == "scan" and not getattr(self, "several", 0))
        self.product.setEnabled(kind == "nebts" and not getattr(self, "several", 0))
        local = self.here.isChecked()
        for _lab, w in self.cluster_rows:
            w.setEnabled(not local)
        self.cores.setEnabled(local)
        self.go.setText("Run Here" if local else "Write Bundle")
        problem = ""
        try:
            self.job().check(self.system.n_atoms)
        except (ValueError, OSError) as e:
            problem = str(e)
        n_el = int(np.sum(self.system.atoms["element"])) - self.charge.value()
        if not problem and (n_el % 2 == 0) == (self.mult.value() % 2 == 0):
            problem = f"{n_el} electrons cannot have multiplicity {self.mult.value()}"
        if not problem and not local and not self.account.text().strip():
            problem = "Name the allocation the job is charged to."
        set_status(self.msg, "warning" if problem else "", problem)
        self.go.setEnabled(not problem)

    def target(self) -> dict:
        if self.here.isChecked():
            return {"where": "here"}
        from molforge.core.remote.scheduler import Resources
        return {"where": "cluster", "profile": self.profiles[self.who.currentIndex()],
                "resources": Resources(partition=self.part.currentData() or "", ntasks=self.ntasks.value(),
                                       walltime_min=self.wall.value(), account=self.account.text().strip())}


class QMResultDialog(QDialog):
    """A QM result read back: its summary, and what can be done with it."""

    def __init__(self, result: QMResult, parent=None, open_molecule=None):
        super().__init__(parent)
        self.setWindowTitle("QM Result")
        self.setMinimumSize(620, 380)
        self.result = result
        v = QVBoxLayout(self)
        text = QPlainTextEdit(result.summary())
        text.setReadOnly(True)
        text.setAccessibleName("QM result summary")
        v.addWidget(text, 1)
        self.msg = label("", "caption")
        v.addWidget(self.msg)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        self.open_btn = bb.addButton("Open Geometry as Molecule", QDialogButtonBox.ButtonRole.ActionRole)
        self.open_btn.setEnabled(open_molecule is not None)
        if open_molecule is not None:
            self.open_btn.clicked.connect(lambda: (open_molecule(result), self.accept()))
        self.train_btn = bb.addButton("Save Training Set…", QDialogButtonBox.ButtonRole.ActionRole)
        self.train_btn.setToolTip("Every geometry with its energy and forces, as extended XYZ (eV, eV/Å) for MACE")
        self.train_btn.clicked.connect(lambda _=False: self.save_training())
        self.train_btn.setEnabled(any(s.gradient is not None for s in result.steps))
        bb.rejected.connect(self.reject)
        v.addWidget(bb)

    def save_training(self, path: str | None = None):
        from molforge.core.qm.result import write_extxyz
        if path is None:
            path, _ = QFileDialog.getSaveFileName(self, "Save Training Set", str(Path(self.result.path).with_suffix(
                ".extxyz")), "Extended XYZ (*.extxyz *.xyz)")
        if path:
            n = write_extxyz([self.result], Path(path))
            set_status(self.msg, "ok", f"{n} frames written to {path}")
