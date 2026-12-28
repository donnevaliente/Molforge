"""Pack Box dialog: the species of an amorphous box, their counts, and the box itself, in one place.

Species come from the current molecule, the molecules saved in the project, a water model (TIP3P,
``core/ff/water.py``), SMILES (or the library) or a structure file. A species without a force field is
typed when the box is packed, with the force field and
charge method chosen here (the Force Field page's settings by default); the packing itself is
``core/build/packmol.py``.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QButtonGroup,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QHeaderView,
    QLineEdit,
    QMenu,
    QPushButton,
    QRadioButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from molforge.core.build.packmol import PackSpec, box_length_for_density
from molforge.core.ff import charges as ch
from molforge.core.model.system import System

from ..widgets.common import button, label, set_status

FF_VERSIONS = (("gaff2", "GAFF2 (gaff2.dat v2.2.30)"), ("gaff", "GAFF (gaff.dat v1.81)"))


def ff_versions() -> list[tuple[str, str]]:
    """The force fields that type a molecule built here (installed ones; ADR-0022): GAFF2, GAFF, OPLS-AA, PCFF,
    PCFF-IFF."""
    try:
        from molforge.core.ff.choices import choices
        out = [(c.id, c.label) for c in choices() if c.route == "smiles" and c.installed]
        from molforge.core.potentials import list_all
        if list_all():                   # a potential types the packed box by its elements
            out.append(("potential", "ML / many-body potential (the box, after packing)"))
        return out
    except Exception:                    # the dialog still opens with GAFF
        return list(FF_VERSIONS)


def charge_items(pid: str) -> list[tuple[str, str]]:
    if pid in ("gaff2", "gaff"):
        return [(k, ch.SHORT_NAMES.get(k, v)) for k, v in ch.METHODS.items()]
    from molforge.core.ff.choices import get
    return get(pid).charges


def is_typed(s: System) -> bool:
    """Atom types and charges are both present (the Force Field step ran on this molecule)."""
    return bool(len(s.types["atom"])) and bool(s.meta.get("forcefield")) and bool(s.meta.get("charges"))


def ff_name(s: System) -> str:
    return (s.meta.get("forcefield") or {}).get("name", "") if is_typed(s) else ""


def is_water_model(s: System) -> bool:
    return bool(s.meta.get("water_model"))


def _is_gaff_water(s: System) -> bool:
    """H2O that is not a water model (built from SMILES or a file)."""
    return not is_water_model(s) and s.n_atoms == 3 and sorted(s.symbols()) == ["H", "H", "O"]


def ff_text(s: System) -> str:
    if not is_typed(s):
        return "Not typed yet"
    if is_water_model(s):
        return f"{s.meta['water_model']} water (rigid)"
    method = (s.meta.get("charges") or {}).get("method", "")
    return f"{ff_name(s)} · {method.split(' (')[0]}"


@dataclass
class PackRequest:
    species: list[tuple[System, int]]
    density: float | None                 # g/cm³, or None when the edge length is given
    edge: float | None                    # Å
    tolerance: float
    seed: int
    ff_version: str                       # for species typed while packing
    charge_method: str
    untyped: list[str] = field(default_factory=list)

    def specs(self) -> list[PackSpec]:
        return [PackSpec(s, n) for s, n in self.species]


class SmilesDialog(QDialog):
    """A species from SMILES or the library."""

    def __init__(self, presets, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Add Species from SMILES")
        f = QFormLayout(self)
        self.preset = QComboBox()
        self.preset.addItem("Library…")
        for n, s in presets:
            self.preset.addItem(n, s)
        self.preset.setAccessibleName("Molecule library")
        self.smiles = QLineEdit()
        self.smiles.setPlaceholderText("e.g. CCO")
        self.smiles.setAccessibleName("SMILES")
        self.name = QLineEdit()
        self.name.setPlaceholderText("name, e.g. water")
        self.name.setAccessibleName("Species name")
        self.preset.currentIndexChanged.connect(self._preset)
        f.addRow("Library", self.preset)
        f.addRow("SMILES", self.smiles)
        f.addRow("Name", self.name)
        self.msg = label("", "caption")
        f.addRow(self.msg)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.ok = bb.addButton("Add Species", QDialogButtonBox.ButtonRole.AcceptRole)
        self.ok.setDefault(True)
        bb.accepted.connect(self._accept)
        bb.rejected.connect(self.reject)
        f.addRow(bb)
        self.system: System | None = None

    def _preset(self, i):
        if i > 0:
            self.smiles.setText(self.preset.itemData(i))
            self.name.setText(self.preset.itemText(i).split(" (")[0].lower().replace(" ", "_"))

    def _accept(self):
        from molforge.core.build.rdkit_bridge import from_smiles
        smi, name = self.smiles.text().strip(), self.name.text().strip()
        if not smi or not name:
            set_status(self.msg, "warning", "Enter a SMILES string and a name.")
            return
        try:
            self.system = from_smiles(smi, name)
        except Exception as e:  # invalid SMILES → inline message
            set_status(self.msg, "error", f"Could not build: {e}")
            return
        self.accept()


class PackBoxDialog(QDialog):
    """The species list, the counts and the box. ``values()`` gives the PackRequest; the Build view packs."""

    def __init__(self, state, species: list[tuple[System, int]], settings: dict, presets=(), parent=None):
        super().__init__(parent)
        self.state, self.presets = state, presets
        self.setWindowTitle("Pack Box")
        self.setMinimumWidth(560)
        v = QVBoxLayout(self)
        intro = label("The molecules in the box and how many of each. Packmol places them without overlaps in a "
                      "cubic, periodic box.", "secondary")
        intro.setWordWrap(True)
        v.addWidget(intro)

        self.table = QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels(["Species", "Atoms", "Force field", "Count"])
        hh = self.table.horizontalHeader()
        hh.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        hh.setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setAccessibleName("Species in the box")
        self.table.setMinimumHeight(150)
        v.addWidget(self.table)
        self._species: list[System] = []
        self._counts: list[QSpinBox] = []

        row = QHBoxLayout()
        self.add_btn = QPushButton("Add Species")
        self.add_btn.setAccessibleName("Add species")
        self.add_menu = QMenu(self)
        self.add_btn.setMenu(self.add_menu)
        self.add_menu.aboutToShow.connect(self._fill_add_menu)
        self.remove_btn = button("Remove")
        self.remove_btn.clicked.connect(self.remove_selected)
        row.addWidget(self.add_btn)
        row.addWidget(self.remove_btn)
        row.addStretch(1)
        v.addLayout(row)
        self.species_msg = label("", "caption")
        self.species_msg.setWordWrap(True)
        v.addWidget(self.species_msg)

        f = QFormLayout()
        size = QWidget()
        sh = QHBoxLayout(size)
        sh.setContentsMargins(0, 0, 0, 0)
        self.by_density = QRadioButton("Density")
        self.by_edge = QRadioButton("Edge length")
        g = QButtonGroup(self)
        g.addButton(self.by_density)
        g.addButton(self.by_edge)
        self.density = QDoubleSpinBox()
        self.density.setRange(0.05, 3.0)
        self.density.setSingleStep(0.05)
        self.density.setDecimals(3)
        self.density.setSuffix(" g/cm³")
        self.density.setAccessibleName("Packing density")
        self.edge = QDoubleSpinBox()
        self.edge.setRange(5.0, 1000.0)
        self.edge.setDecimals(2)
        self.edge.setSuffix(" Å")
        self.edge.setAccessibleName("Box edge length")
        sh.addWidget(self.by_density)
        sh.addWidget(self.density)
        sh.addSpacing(12)
        sh.addWidget(self.by_edge)
        sh.addWidget(self.edge)
        sh.addStretch(1)
        f.addRow("Box size", size)
        self.tolerance = QDoubleSpinBox()
        self.tolerance.setRange(1.0, 5.0)
        self.tolerance.setSingleStep(0.1)
        self.tolerance.setSuffix(" Å")
        self.tolerance.setToolTip("Packmol's minimum distance between atoms of different molecules")
        self.tolerance.setAccessibleName("Packing tolerance")
        f.addRow("Minimum distance", self.tolerance)
        self.seed = QSpinBox()
        self.seed.setRange(1, 2_000_000_000)
        self.seed.setAccessibleName("Packmol seed")
        f.addRow("Seed", self.seed)
        self.ff_version = QComboBox()
        for key, text in ff_versions():
            self.ff_version.addItem(text, key)
        self.ff_version.setAccessibleName("Force field for untyped species")
        self.charge = QComboBox()
        self.charge.setAccessibleName("Charge method for untyped species")
        self._fill_charges()
        self.ff_version.currentIndexChanged.connect(lambda _=0: self._fill_charges())
        f.addRow("Force field, new species", self.ff_version)
        f.addRow("Charges, new species", self.charge)
        v.addLayout(f)
        self.summary = label("", "secondary")
        self.summary.setWordWrap(True)
        v.addWidget(self.summary)
        self.warn = label("", "caption")
        self.warn.setWordWrap(True)
        v.addWidget(self.warn)

        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.pack_btn = bb.addButton("Pack Box", QDialogButtonBox.ButtonRole.AcceptRole)
        self.pack_btn.setProperty("variant", "prominent")
        self.pack_btn.setDefault(True)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)

        # settings, then the species (each change refreshes the summary)
        self.density.setValue(float(settings.get("density", 0.7)))
        self.edge.setValue(float(settings.get("edge") or 30.0))
        (self.by_edge if settings.get("mode") == "edge" else self.by_density).setChecked(True)
        self.tolerance.setValue(float(settings.get("tolerance", 2.0)))
        self.seed.setValue(int(settings.get("seed", 1234)))
        self._set_combo(self.ff_version, settings.get("ff_version", "gaff2"))
        self._set_combo(self.charge, settings.get("charge_method", "resp"))
        for w in (self.density, self.edge, self.tolerance):
            w.valueChanged.connect(self._refresh)
        self.by_density.toggled.connect(self._refresh)
        self.ff_version.currentIndexChanged.connect(self._refresh)
        self.charge.currentIndexChanged.connect(self._refresh)
        for s, n in species:
            self.add_species(s, n)
        self._refresh()

    def _fill_charges(self):
        keep = self.charge.currentData()
        self.charge.blockSignals(True)
        self.charge.clear()
        full = dict(ch.METHODS)
        for key, text in charge_items(self.ff_version.currentData() or "gaff2"):
            self.charge.addItem(text, key)
            self.charge.setItemData(self.charge.count() - 1, full.get(key, text), Qt.ItemDataRole.ToolTipRole)
        i = self.charge.findData(keep)
        self.charge.setCurrentIndex(i if i >= 0 else 0)
        self.charge.blockSignals(False)

    @staticmethod
    def _set_combo(c: QComboBox, key):
        i = c.findData(key)
        if i >= 0:
            c.setCurrentIndex(i)

    # ---- species
    def _fill_add_menu(self):
        m = self.add_menu
        m.clear()
        cur = self.state.molecule
        a = m.addAction(f"Current Molecule ({cur.name})" if cur is not None else "Current Molecule")
        a.setEnabled(cur is not None and cur.n_atoms > 0)
        a.triggered.connect(self.add_current)
        saved = self.saved_molecules()
        sub = m.addMenu("Saved in Project")
        sub.setEnabled(bool(saved))
        for p in saved:
            act = sub.addAction(p.stem)
            act.triggered.connect(lambda _=False, p=p: self.add_file(p, cjson=True))
        w = m.addAction("Water (TIP3P)")
        w.setToolTip("Rigid TIP3P water (Jorgensen et al. 1983), held rigid by SHAKE")
        w.triggered.connect(self.add_tip3p)
        m.addAction("From SMILES or Library…").triggered.connect(self.add_from_smiles)
        m.addAction("From File…").triggered.connect(lambda: self.add_file(None))

    def saved_molecules(self) -> list[Path]:
        proj = self.state.project
        if proj is None:
            return []
        return sorted(proj.path("structures").glob("*.cjson"))

    def add_current(self):
        s = self.state.molecule
        if s is not None:
            self.add_species(s.copy(), None)

    def add_tip3p(self) -> bool:
        from molforge.core.ff.water import tip3p
        return self.add_species(tip3p("water"), None)

    def add_from_smiles(self):
        d = SmilesDialog(self.presets, self)
        if d.exec() == QDialog.DialogCode.Accepted and d.system is not None:
            self.add_species(d.system, None)

    def add_file(self, path: Path | None, cjson: bool = False):
        if cjson and path is not None:
            from molforge.core.io.cjson import read_cjson
            try:
                self.add_species(read_cjson(path), None)
            except Exception as e:
                set_status(self.species_msg, "error", f"Could not read {path.name}: {e}")
            return
        from molforge.core.io import importers as im

        from .builder_input import ImportDialog
        if path is None:
            p, _ = QFileDialog.getOpenFileName(self, "Add Species from File", "", im.file_filter())
            if not p:
                return
            path = Path(p)
        d = ImportDialog(str(path), self)
        if d.exec() == QDialog.DialogCode.Accepted and d.result is not None:
            self.add_species(d.system(), None)

    def add_species(self, s: System, count: int | None) -> bool:
        if s.n_atoms == 0:
            set_status(self.species_msg, "warning", "That molecule has no atoms.")
            return False
        if s.meta.get("crosslink"):
            set_status(self.species_msg, "warning", "A crosslinked network is a box already; it cannot be packed "
                                                    "as a species.")
            return False
        if any(sp.name == s.name for sp in self._species):
            set_status(self.species_msg, "warning", f"{s.name} is in the box already; change its count instead.")
            return False
        k = len(self._species)
        self._species.append(s)
        self.table.insertRow(k)
        for c, text in enumerate((s.name, str(s.n_atoms), ff_text(s))):
            it = QTableWidgetItem(text)
            it.setFlags(it.flags() & ~Qt.ItemFlag.ItemIsEditable)
            if c == 2 and not is_typed(s):
                it.setToolTip("Typed when the box is packed, with the force field and charges chosen below")
            self.table.setItem(k, c, it)
        n = QSpinBox()
        n.setRange(1, 1_000_000)
        n.setValue(int(count) if count else (200 if k == 0 else 50))
        n.setAccessibleName(f"Number of {s.name}")
        n.valueChanged.connect(self._refresh)
        self._counts.append(n)
        self.table.setCellWidget(k, 3, n)
        set_status(self.species_msg, "", "")
        self._refresh()
        return True

    def set_count(self, name: str, n: int):
        self._counts[[s.name for s in self._species].index(name)].setValue(n)

    def remove_selected(self):
        k = self.table.currentRow()
        if 0 <= k < len(self._species):
            self.table.removeRow(k)
            del self._species[k]
            del self._counts[k]
            self._refresh()

    # ---- summary and checks
    def problems(self) -> list[str]:
        """What stops packing."""
        if not self._species:
            return ["Add at least one species."]
        from molforge.core.ff import plugins
        new_ff = self.ff_version.currentData() or "gaff2"
        ids = sorted({plugins.plugin_id_of(s) if is_typed(s) else new_ff for s in self._species})
        try:                                 # the core's guard: one force field, or a documented combination
            plugins.check_mixture(ids)
        except plugins.MixingError as e:
            return [f"{e}. Retype them on the Force Field page, or pick the matching force field for new species."]
        return []

    def _refresh(self, *_):
        self.density.setEnabled(self.by_density.isChecked())
        self.edge.setEnabled(self.by_edge.isChecked())
        specs = [PackSpec(s, c.value()) for s, c in zip(self._species, self._counts)]
        if specs:
            n_mol = sum(sp.count for sp in specs)
            n_at = sum(sp.count * sp.molecule.n_atoms for sp in specs)
            mass = sum(sp.count * sp.molecule.total_mass_amu() for sp in specs)
            if self.by_density.isChecked():
                L = box_length_for_density(specs, self.density.value())
                size = f"edge {L:.2f} Å at {self.density.value():.3f} g/cm³"
            else:
                L = self.edge.value()
                rho = mass / 6.02214076e23 / (L ** 3 * 1e-24)
                size = f"edge {L:.2f} Å, {rho:.3f} g/cm³"
            self.summary.setText(f"{n_mol} molecules, {n_at} atoms; {size}")
        else:
            self.summary.setText("No species yet: Add Species.")
        notes = self.problems()
        status = "error" if notes else ""
        if not notes and specs:
            untyped = [s.name for s in self._species if not is_typed(s)]
            if untyped:
                notes.append(f"Typed when you pack, with {self.ff_version.currentText().split(' ')[0]} and "
                             f"{self.charge.currentText().split(' (')[0]} charges: {', '.join(untyped)}. RESP asks "
                             "first if it takes long.")
                status = "info"
            methods = {(s.meta.get("charges") or {}).get("method", "").split(" (")[0] for s in self._species
                       if is_typed(s) and not is_water_model(s)} | ({self.charge.currentText().split(" (")[0]} if untyped else set())
            if len(methods) > 1:
                notes.append(f"The species use different charge methods ({', '.join(sorted(methods))}).")
                status = "warning"
            if any(_is_gaff_water(s) for s in self._species):
                notes.append("Water from SMILES is typed by GAFF like an alcohol (oh/ho), not as a water model; "
                             "use Add Species, Water (TIP3P) instead.")
                status = "warning"
            q = sum(sp.count * s.net_charge() for sp, s in zip(specs, self._species) if is_typed(s))
            if abs(q) > 1e-3:
                notes.append(f"The box carries a net charge of {q:+.3f} e.")
                status = "warning"
        set_status(self.warn, status, " ".join(notes))
        self.pack_btn.setEnabled(not self.problems())

    def values(self) -> PackRequest:
        return PackRequest(species=[(s, c.value()) for s, c in zip(self._species, self._counts)],
                           density=self.density.value() if self.by_density.isChecked() else None,
                           edge=self.edge.value() if self.by_edge.isChecked() else None,
                           tolerance=self.tolerance.value(), seed=self.seed.value(),
                           ff_version=self.ff_version.currentData(), charge_method=self.charge.currentData(),
                           untyped=[s.name for s in self._species if not is_typed(s)])

    def settings(self) -> dict:
        return {"density": self.density.value(), "edge": self.edge.value(),
                "mode": "edge" if self.by_edge.isChecked() else "density", "tolerance": self.tolerance.value(),
                "seed": self.seed.value(), "ff_version": self.ff_version.currentData(),
                "charge_method": self.charge.currentData()}
