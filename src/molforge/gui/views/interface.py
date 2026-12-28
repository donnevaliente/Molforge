"""Typed structures, INTERFACE FF models and interfaces (ADR-0022 step 4 in the GUI).

- **Import Typed Structure…**: a ``.car``/``.mdf`` pair whose atoms already carry class II types (Materials Studio,
  an IFF model), assigned with PCFF, PCFF-IFF or COMPASS (published) and keeping the file's charges.
- **INTERFACE FF Model…**: a structure from IFF's model database, optionally as a supercell, typed and charged by
  IFF's authors.
- **Build Interface…**: molecules packed against a slab (``build/interface.py``): the open periodic slab, or a
  cellulose Iβ slab cut from a prepared file (``gaff2_cellulose``, ADR-0032), or a graphite (001) slab accepted by a
  carbon check (``gaff2_carbon``, ADR-0037); with either, the new molecules are typed with GAFF2.
"""
from __future__ import annotations

from pathlib import Path

from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLineEdit,
    QListWidget,
    QPushButton,
    QRadioButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from ..widgets.common import label

CLASS2 = (("pcff_iff", "PCFF-IFF (INTERFACE FF 1.5)"), ("pcff", "PCFF"), ("compass_published", "COMPASS (published)"))


def import_typed(path: str | Path, plugin_id: str):
    """A typed ``.car``/``.mdf`` with ``plugin_id``'s parameters for its own types and its own charges. Returns the
    ``TypingResult``."""
    import numpy as np

    from molforge.core.ff import plugins
    from molforge.core.io.msi import read_car_mdf
    p = plugins.get(plugin_id)
    if not p.installed():
        raise RuntimeError(f"{p.name} is not installed: Force Field, choose it and press Install…")
    s = read_car_mdf(path)
    q = np.asarray(s.atoms["charge"], float).copy()
    res = p.assign(s, list(s.atoms["gaff_type"]), use_increments=False)
    s.atoms["charge"] = q
    s.meta["charges"] = {"method": f"the .car file's charges ({Path(path).name})"}
    s.meta["typed_from"] = "car"
    s.meta["source_file"] = Path(path).name
    res.system = s
    return res


class TypedImportDialog(QDialog):
    def __init__(self, path: str, parent=None):
        super().__init__(parent)
        self.path = path
        self.setWindowTitle("Import Typed Structure")
        f = QFormLayout(self)
        f.addRow(label(f"{Path(path).name}: its atoms carry class II types and charges. Which force field are the "
                       "types for?", "secondary"))
        self.ff = QComboBox()
        for k, t in CLASS2:
            self.ff.addItem(t, k)
        self.ff.setAccessibleName("Force field of the types")
        f.addRow("Force field", self.ff)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        ok = bb.addButton("Import", QDialogButtonBox.ButtonRole.AcceptRole)
        ok.setDefault(True)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        f.addRow(bb)


class IffModelDialog(QDialog):
    """IFF's model database: filter, choose, repeat."""

    def __init__(self, parent=None):
        super().__init__(parent)
        from molforge.core.ff import plugins
        self.setWindowTitle("INTERFACE FF Model")
        self.resize(620, 520)
        v = QVBoxLayout(self)
        p = plugins.get("pcff_iff")
        self.models = p.models() if p.installed() else []
        v.addWidget(label("Structures from INTERFACE FF 1.5's model database, typed and charged by its authors "
                          "(Heinz et al.). Surfaces (*_surface, *_layer, silica_Q*) can carry an interface; unit "
                          "cells are bulk crystals.", "secondary"))
        self.filter = QLineEdit()
        self.filter.setPlaceholderText("Filter, for example silica or kaolinite")
        self.filter.setAccessibleName("Filter models")
        v.addWidget(self.filter)
        self.list = QListWidget()
        self.list.setAccessibleName("Models")
        self.list.addItems(self.models)
        v.addWidget(self.list, 1)
        self.filter.textChanged.connect(self._filter)
        row = QHBoxLayout()
        row.addWidget(label("Repeat", "secondary"))
        self.reps = []
        for ax in "abc":
            sp = QSpinBox()
            sp.setRange(1, 20)
            sp.setPrefix(f"{ax} × ")
            sp.setAccessibleName(f"Repeat along {ax}")
            self.reps.append(sp)
            row.addWidget(sp)
        row.addStretch(1)
        v.addLayout(row)
        if not self.models:
            v.addWidget(label("INTERFACE FF is not installed: Force Field, choose PCFF-IFF and press Install….",
                              "caption"))
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.ok = bb.addButton("Open Model", QDialogButtonBox.ButtonRole.AcceptRole)
        self.ok.setDefault(True)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        if self.models:
            self.list.setCurrentRow(0)

    def _filter(self, text):
        for i in range(self.list.count()):
            it = self.list.item(i)
            it.setHidden(text.lower() not in it.text().lower())

    def model(self) -> str | None:
        it = self.list.currentItem()
        return it.text() if it is not None and not it.isHidden() else None

    def repeats(self) -> tuple[int, int, int]:
        return tuple(sp.value() for sp in self.reps)


CELLULOSE_FACES = (("110", "(1 1 0), hydroxyl-rich (default)"), ("1-10", "(1 -1 0), hydroxyl-rich"),
                   ("100", "(1 0 0), the flat ring face"))


def prepared_cellulose(project) -> list[Path]:
    """The prepared cellulose files of a project (``system/surfaces/*.json`` written by
    ``scripts/cellulose_lattice_check.py prepare``)."""
    if project is None:
        return []
    d = Path(project.path("system", "surfaces"))
    return sorted(d.glob("*.json")) if d.is_dir() else []


def prepared_carbon(project) -> list[Path]:
    """The carbon check records of a project (``system/surfaces/carbon_check*.json``, written by ``molforge
    carbon-check``)."""
    if project is None:
        return []
    d = Path(project.path("system", "surfaces"))
    return sorted(d.glob("carbon_check*.json")) if d.is_dir() else []


def ox_charges_file(project) -> Path | None:
    """The project's fitted group charges for oxidised graphite (``molforge carbon-charges``), if any."""
    if project is None:
        return None
    from molforge.core.build import carbon_ox as ox
    p = Path(project.path(*ox.CHARGES_FILE))
    return p if p.is_file() else None


class InterfaceDialog(QDialog):
    """The surface (the open slab, or cellulose Iβ from a prepared file), the molecules to pack against it, and the
    layer."""

    def __init__(self, slab, plugin_name: str, parent=None, prepared: list | None = None,
                 carbon: list | None = None, ox_charges=None):
        super().__init__(parent)
        self.setWindowTitle("Build Interface")
        self.setMinimumWidth(520)
        self.slab, self.plugin_name = slab, plugin_name
        f = QFormLayout(self)
        self.intro = label("", "secondary")
        f.addRow(self.intro)
        self.use_open = QRadioButton(f"The open slab: {slab.name} ({slab.n_atoms} atoms)" if slab is not None else
                                     "The open slab (none: open a typed periodic slab first)")
        self.use_cellulose = QRadioButton("Cellulose Iβ, from a prepared file (ADR-0032)")
        self.use_graphite = QRadioButton("Graphite (001), from a carbon check (ADR-0037)")
        self.use_open.setEnabled(slab is not None)
        (self.use_open if slab is not None else self.use_cellulose).setChecked(True)
        src = QWidget()
        sr = QVBoxLayout(src)
        sr.setContentsMargins(0, 0, 0, 0)
        sr.addWidget(self.use_open)
        sr.addWidget(self.use_cellulose)
        sr.addWidget(self.use_graphite)
        f.addRow("Surface", src)
        # cellulose (rows of this form, shown when cellulose is the surface)
        self.form = f
        self.cel_file = QComboBox()
        self.cel_file.setEditable(True)
        self.cel_file.setAccessibleName("Prepared cellulose file")
        self.cel_file.setToolTip("A prepared cellulose (scripts/cellulose_lattice_check.py prepare, then check). Files "
                                 "in the project's system/surfaces folder are listed.")
        for pth in prepared or []:
            self.cel_file.addItem(Path(pth).name, str(pth))
        browse = QPushButton("Browse…")
        browse.setAccessibleName("Browse for a prepared cellulose file")
        browse.clicked.connect(self._browse)
        fr = QWidget()
        fl = QHBoxLayout(fr)
        fl.setContentsMargins(0, 0, 0, 0)
        fl.addWidget(self.cel_file, 1)
        fl.addWidget(browse)
        self.cel_face = QComboBox()
        self.cel_face.setAccessibleName("Cellulose face")
        for key, text in CELLULOSE_FACES:
            self.cel_face.addItem(text, key)
        self.cel_nc, self.cel_nlat, self.cel_layers = QSpinBox(), QSpinBox(), QSpinBox()
        for sp, (lo, hi, v, name, tip) in zip(
                (self.cel_nc, self.cel_nlat, self.cel_layers),
                ((1, 50, 4, "Chain periods", "periods of 10.38 Å along the chains (x)"),
                 (1, 50, 3, "Lateral periods", "periods of the face's shortest lattice vector (y)"),
                 (2, 40, 6, "Layers", "layers of whole chains (z); about 3 nm at the default"))):
            sp.setRange(lo, hi)
            sp.setValue(v)
            sp.setAccessibleName(name)
            sp.setToolTip(tip)
        self.cel_charges = QComboBox()
        self.cel_charges.setAccessibleName("Cellulose charges")
        self.cel_charges.setToolTip("The residue charges: the prepared file's own (GAFF2's RESP on the "
                                    "cellotetraose), or a labelled set added to it, such as periodic DFT charges "
                                    "(molforge cellulose-charge-set, ADR-0046)")
        self.cel_file.currentIndexChanged.connect(self._charge_sets)
        self.cel_file.editTextChanged.connect(self._charge_sets)
        self._charge_sets()
        self.cel_note = label("Dry crystal, infinite chains, GAFF2 from a capped cellotetraose. A file without a "
                              "passing lattice check is refused (scripts/cellulose_lattice_check.py).", "caption")
        self.cel_rows = [fr, self.cel_face, self.cel_nc, self.cel_nlat, self.cel_layers, self.cel_charges,
                         self.cel_note]
        for lab_, w in zip(("Prepared file", "Face", "Chain periods", "Lateral periods", "Layers", "Charges", ""),
                           self.cel_rows):
            f.addRow(lab_, w)
        # graphite (rows shown when graphite is the surface)
        self.gr_file = QComboBox()
        self.gr_file.setEditable(True)
        self.gr_file.setAccessibleName("Carbon check file")
        self.gr_file.setToolTip("The carbon_check.json of molforge carbon-check. Files named carbon_check*.json in "
                                "the project's system/surfaces folder are listed.")
        for pth in carbon or []:
            self.gr_file.addItem(Path(pth).name, str(pth))
        gbrowse = QPushButton("Browse…")
        gbrowse.setAccessibleName("Browse for a carbon check file")
        gbrowse.clicked.connect(self._browse_carbon)
        gr = QWidget()
        gl = QHBoxLayout(gr)
        gl.setContentsMargins(0, 0, 0, 0)
        gl.addWidget(self.gr_file, 1)
        gl.addWidget(gbrowse)
        self.gr_nx, self.gr_ny, self.gr_layers = QSpinBox(), QSpinBox(), QSpinBox()
        for sp, (lo, hi, v, name, tip) in zip(
                (self.gr_nx, self.gr_ny, self.gr_layers),
                ((1, 60, 6, "Cells along x", "rectangular cells of 4.26 Å along x"),
                 (1, 60, 10, "Cells along y", "rectangular cells of 2.46 Å along y"),
                 (2, 20, 4, "Sheets", "graphene sheets (z), 3.36 Å apart"))):
            sp.setRange(lo, hi)
            sp.setValue(v)
            sp.setAccessibleName(name)
            sp.setToolTip(tip)
        self.gr_note = label("Pristine (untreated) graphite: GAFF2 aromatic carbon with GAFF1's Lennard-Jones, "
                             "charge 0, no π polarisation. A check that did not pass is refused (molforge "
                             "carbon-check).", "caption")
        # oxidised graphite (ADR-0037 ⚑ b option, user 2026-12-09): groups on both outer sheets
        from molforge.core.build import carbon_ox as ox
        self.ox_charges = str(ox_charges) if ox_charges else ""
        fitted = ox.load_charges(self.ox_charges) if self.ox_charges else {}
        self._fitted = set(fitted)
        self.gr_ox = QCheckBox("Oxidise both outer sheets")
        self.gr_ox.setAccessibleName("Oxidise both outer sheets")
        self.gr_ox.setToolTip("Hydroxyl, carboxyl and epoxide groups on both outer sheets, at random sites (the "
                              "seed), never on neighbouring carbons or carbons that share a neighbour")
        self.gr_dens = {}
        dw = QWidget()
        dl = QHBoxLayout(dw)
        dl.setContentsMargins(0, 0, 0, 0)
        for g in ox.GROUPS:
            sp = QDoubleSpinBox()
            sp.setRange(0.0, 5.0)
            sp.setDecimals(2)
            sp.setSingleStep(0.1)
            sp.setAccessibleName(f"{g} groups per nm² of each face")
            sp.setToolTip(f"{g} groups per nm² of each face" + ("" if g in fitted else
                                                                " (no fitted charges yet: molforge carbon-charges)"))
            dl.addWidget(label(g, "secondary"))
            dl.addWidget(sp)
            self.gr_dens[g] = sp
        self.gr_seed = QSpinBox()
        self.gr_seed.setRange(1, 1_000_000)
        self.gr_seed.setValue(1)
        self.gr_seed.setAccessibleName("Placement seed")
        self.gr_seed.setToolTip("The same seed places the groups on the same carbons")
        have = ", ".join(g for g in ox.GROUPS if g in fitted)
        self.gr_ox_note = label(
            (f"Fitted charges: {have} (RESP HF/6-31G* on coronene model compounds). " if have else
             "No fitted charges yet: molforge carbon-qm-bundle, then molforge carbon-charges, for each group. ")
            + "The groups do not react in a cure; the epoxide's five terms are parmchk2 analogs, labelled.",
            "caption")
        self.gr_ox.setEnabled(bool(have))
        self.gr_ox.toggled.connect(self._oxidise)
        self.gr_rows = [gr, self.gr_nx, self.gr_ny, self.gr_layers, self.gr_note, self.gr_ox, dw, self.gr_seed,
                        self.gr_ox_note]
        for lab_, w in zip(("Carbon check", "Cells along x", "Cells along y", "Sheets", "", "Surface groups",
                            "Groups per nm² of each face", "Seed", ""), self.gr_rows):
            f.addRow(lab_, w)
        self.smiles = QLineEdit("O")
        self.smiles.setAccessibleName("Molecule SMILES")
        self.smiles.setToolTip("SMILES of the molecule to pack (O for water)")
        self.name = QLineEdit("water")
        self.name.setAccessibleName("Molecule name")
        self.count = QSpinBox()
        self.count.setRange(1, 1_000_000)
        self.count.setValue(500)
        self.count.setAccessibleName("Number of molecules")
        self.by_density = QRadioButton("Density")
        self.by_thick = QRadioButton("Thickness")
        self.by_density.setChecked(True)
        mode = QWidget()
        mr = QHBoxLayout(mode)
        mr.setContentsMargins(0, 0, 0, 0)
        mr.addWidget(self.by_density)
        mr.addWidget(self.by_thick)
        self.density = QDoubleSpinBox()
        self.density.setRange(0.01, 5.0)
        self.density.setDecimals(3)
        self.density.setValue(1.0)
        self.density.setSuffix(" g/cm³")
        self.density.setAccessibleName("Layer density")
        self.thick = QDoubleSpinBox()
        self.thick.setRange(1.0, 500.0)
        self.thick.setValue(30.0)
        self.thick.setSuffix(" Å")
        self.thick.setAccessibleName("Layer thickness")
        self.gap = QDoubleSpinBox()
        self.gap.setRange(1.0, 10.0)
        self.gap.setValue(2.5)
        self.gap.setSuffix(" Å")
        self.gap.setAccessibleName("Gap to each face")
        self.cleave = QCheckBox("Cut a bulk cell (its surfaces are not a surface model's)")
        self.cleave.setToolTip("A slab that fills its cell along c is a bulk crystal. Cutting it gives a termination "
                               "and ion distribution that are not the model's: use a surface model where there is "
                               "one.")
        for lab_, w in (("Molecule (SMILES)", self.smiles), ("Name", self.name), ("Count", self.count),
                        ("Layer by", mode), ("Density", self.density), ("Thickness", self.thick),
                        ("Gap to each face", self.gap), ("", self.cleave)):
            f.addRow(lab_, w)
        f.addRow(label("Equilibrate the box with NPT on z only (the protocol does this for an interface): the "
                       "packed layer leaves the two gaps empty, and the height relaxes in the first picoseconds.",
                       "caption"))
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        ok = bb.addButton("Build Interface", QDialogButtonBox.ButtonRole.AcceptRole)
        ok.setProperty("variant", "prominent")
        ok.setDefault(True)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        f.addRow(bb)
        self.by_density.toggled.connect(self._mode)
        self.use_cellulose.toggled.connect(self._surface)
        self.use_graphite.toggled.connect(self._surface)
        self._mode()
        self._surface()

    def _mode(self, *_):
        self.density.setEnabled(self.by_density.isChecked())
        self.thick.setEnabled(not self.by_density.isChecked())

    def _surface(self, *_):
        cel, gra = self.use_cellulose.isChecked(), self.use_graphite.isChecked()
        for w in self.cel_rows:
            self.form.setRowVisible(w, cel)
        for w in self.gr_rows:
            self.form.setRowVisible(w, gra)
        self.cleave.setEnabled(not (cel or gra))
        self._oxidise()
        if gra:
            self.intro.setText("A graphite (001) slab, with molecules packed against both of its faces: the layer "
                               "between the slab and its periodic image (a periodic sandwich). New molecules are "
                               "typed with GAFF2.")
        elif cel:
            self.intro.setText("A cellulose Iβ slab cut from the prepared file, with molecules packed against both "
                               "of its faces: the layer between the slab and its periodic image (a periodic "
                               "sandwich). New molecules are typed with GAFF2.")
        else:
            self.intro.setText(f"{self.slab.name} ({self.slab.n_atoms} atoms) with molecules packed against both of "
                               "its faces: the layer between the slab and its periodic image (a periodic sandwich). "
                               f"New molecules are typed with {self.plugin_name}.")
        self.layout().activate()
        self.resize(self.width(), self.layout().totalHeightForWidth(self.width()))

    def _oxidise(self, *_):
        on = self.gr_ox.isChecked()
        self.gr_note.setText(("Oxidised graphite: groups on both outer sheets (below). The sheets are" if on else
                              "Pristine (untreated) graphite:") + " GAFF2 aromatic carbon with GAFF1's Lennard-Jones, "
                             "charge 0, no π polarisation. A check that did not pass is refused (molforge "
                             "carbon-check).")
        self.gr_seed.setEnabled(on)
        for g, sp in self.gr_dens.items():
            sp.setEnabled(on and g in self._fitted)

    def oxidation(self) -> dict | None:
        """{"densities", "seed", "charges_file"} when the sheets are to be oxidised, else None."""
        if not self.gr_ox.isChecked():
            return None
        return {"densities": {g: sp.value() for g, sp in self.gr_dens.items() if sp.value() > 0},
                "seed": self.gr_seed.value(), "charges_file": self.ox_charges}

    def _browse(self):
        path, _ = QFileDialog.getOpenFileName(self, "Prepared cellulose", "", "Prepared cellulose (*.json)")
        if path:
            self.set_prepared(path)

    def _browse_carbon(self):
        path, _ = QFileDialog.getOpenFileName(self, "Carbon check", "", "Carbon check (*.json)")
        if path:
            self.set_carbon(path)

    def set_carbon(self, path) -> None:
        i = self.gr_file.findData(str(path))
        if i < 0:
            self.gr_file.addItem(Path(path).name, str(path))
            i = self.gr_file.count() - 1
        self.gr_file.setCurrentIndex(i)

    def carbon(self) -> str:
        data = self.gr_file.currentData()
        text = self.gr_file.currentText().strip()
        return str(data) if data and Path(str(data)).name == text else text

    def set_prepared(self, path) -> None:
        i = self.cel_file.findData(str(path))
        if i < 0:
            self.cel_file.addItem(Path(path).name, str(path))
            i = self.cel_file.count() - 1
        self.cel_file.setCurrentIndex(i)

    def _charge_sets(self, *_):
        """The Charges list for the chosen prepared file: its own charges first, then its labelled sets."""
        import json
        self.cel_charges.clear()
        self.cel_charges.addItem("The file's own (from the cellotetraose)", "default")
        try:
            rec = json.loads(Path(self.prepared()).read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return
        for name, cs in sorted((rec.get("charge_sets") or {}).items()):
            self.cel_charges.addItem(f"{name}: {cs.get('label', '')}", name)

    def prepared(self) -> str:
        data = self.cel_file.currentData()
        text = self.cel_file.currentText().strip()
        return str(data) if data and Path(str(data)).name == text else text

    def values(self) -> dict:
        surface = ("cellulose" if self.use_cellulose.isChecked() else
                   "graphite" if self.use_graphite.isChecked() else "open")
        return {"smiles": self.smiles.text().strip(), "name": self.name.text().strip() or "molecule",
                "count": self.count.value(),
                "density": self.density.value() if self.by_density.isChecked() else None,
                "thickness": None if self.by_density.isChecked() else self.thick.value(),
                "gap": self.gap.value(), "allow_cleave": self.cleave.isChecked() and surface == "open",
                "surface": surface,
                **({"cellulose": {"model": self.prepared(), "face": self.cel_face.currentData(),
                                  "reps": [self.cel_nc.value(), self.cel_nlat.value(), self.cel_layers.value()],
                                  "charge_set": self.cel_charges.currentData() or "default"}}
                   if surface == "cellulose" else {}),
                **({"graphite": {"model": self.carbon(),
                                 "reps": [self.gr_nx.value(), self.gr_ny.value(), self.gr_layers.value()],
                                 **({"oxidation": self.oxidation()} if self.oxidation() else {})}}
                   if surface == "graphite" else {})}
