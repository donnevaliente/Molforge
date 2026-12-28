"""The Potential Manager (ADR-0017, ADR-0022 step 5) and local ASE runs of ML potentials.

The manager lists the potential library, imports the user's own files (EAM, SNAP, ACE, Tersoff, MEAM, ReaxFF, MACE,
POD, UF3, RANN, HDNNP, ML-IAP, tabulated pair, Stillinger-Weber, Vashishta), asking for what a format does not record
(MEAM's library entries, n2p2's units, an ML-IAP model's type, which element pair a table section is for), and downloads foundation models from the catalogue, each only after its licence has been shown; a restricting
licence (ASL) must be accepted first. A local run (single point, relaxation, short MD) runs through ASE in the MACE
environment, with the GPU memory it needs checked first.
"""
from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from ..widgets.common import button, label, set_status

COLS = ["Name", "Kind", "Elements", "Units", "Cutoff (Å)", "Licence", "sha256"]


class PotentialManagerDialog(QDialog):
    def __init__(self, tasks, parent=None):
        super().__init__(parent)
        self.tasks = tasks
        self.chosen: str | None = None
        self.setWindowTitle("Potential Manager")
        self.resize(900, 460)
        v = QVBoxLayout(self)
        v.addWidget(label("Potentials in your library (~/.molforge/potentials). MolForge copies each file once and "
                          "names it by its sha256; every run records it.", "secondary"))
        self.table = QTableWidget(0, len(COLS))
        self.table.setHorizontalHeaderLabels(COLS)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QTableWidget.SelectionMode.SingleSelection)
        self.table.setAccessibleName("Potentials")
        self.table.doubleClicked.connect(lambda _=None: self._use())
        v.addWidget(self.table, 1)
        self.status = label("", "secondary")
        self.status.setWordWrap(True)
        v.addWidget(self.status)
        row = QHBoxLayout()
        imp = button("Import Files…", tooltip="Your own potential: an EAM file, SNAP's .snapcoeff + .snapparam "
                                               "(+ .snap), an ACE .yace/.ace, a .tersoff, MEAM's library + parameter "
                                               "file, a ReaxFF ffield (+ control), a MACE .model, POD's parameter + "
                                               "coefficient .pod files, a .uf3, a .rann, n2p2's input.nn + "
                                               "scaling.data + weights.*.data, an ML-IAP .model + .descriptor "
                                               "(+ .mliap), a .table, a .sw or a .vashishta file")
        imp.clicked.connect(lambda _=False: self.import_files())
        dl = button("Download Foundation Model…", tooltip="MACE foundation models, downloaded with their licence shown")
        dl.clicked.connect(lambda _=False: self.download_model())
        self.cite_btn = button("Edit Citation…", tooltip="What runs on the selected potential cite: give it as "
                                                         "its source (paper, model card) asks")
        self.cite_btn.clicked.connect(lambda _=False: self.edit_citation())
        row.addWidget(imp)
        row.addWidget(dl)
        row.addWidget(self.cite_btn)
        row.addStretch(1)
        self.use_btn = button("Use for This Structure", "prominent")
        self.use_btn.clicked.connect(self._use)
        close = button("Close")
        close.clicked.connect(self.reject)
        row.addWidget(close)
        row.addWidget(self.use_btn)
        v.addLayout(row)
        self.refresh()

    def refresh(self, select: str | None = None):
        from molforge.core.potentials import list_all
        pots = list_all()
        self.table.setRowCount(len(pots))
        for i, p in enumerate(pots):
            els = ", ".join(p.elements) if len(p.elements) <= 10 else f"{len(p.elements)} elements"
            lic = p.licence + (f" (accepted {p.licence_accepted})" if p.licence_accepted else "")
            vals = [p.name, p.kind_obj.title, els, p.units or "?", f"{p.cutoff:.2f}" if p.cutoff else "?",
                    lic, p.sha256[:12]]
            for k, val in enumerate(vals):
                it = QTableWidgetItem(val)
                it.setData(Qt.ItemDataRole.UserRole, p.sha256)
                it.setToolTip(f"{p.label()}\nSource: {p.source}\nCitation: {p.citation or 'not stated'}\n"
                              + "\n".join(p.notes))
                self.table.setItem(i, k, it)
            if select and p.sha256 == select:
                self.table.selectRow(i)
        self.table.resizeColumnsToContents()
        self.use_btn.setEnabled(bool(pots))
        self.cite_btn.setEnabled(bool(pots))
        if not pots:
            set_status(self.status, "", "No potentials yet: import your own files or download a foundation model.")

    def selected(self) -> str | None:
        r = self.table.currentRow()
        it = self.table.item(r, 0) if r >= 0 else None
        return it.data(Qt.ItemDataRole.UserRole) if it else None

    def edit_citation(self, text: str | None = None):
        from molforge.core.potentials import library
        sha = self.selected()
        if not sha:
            set_status(self.status, "error", "Select a potential first.")
            return None
        pot = library.get(sha)
        if text is None:
            text, ok = QInputDialog.getText(
                self, "Citation", f"{pot.name}: what its runs should cite, as its source asks (structure records "
                "made from now on carry it):", text=pot.citation)
            if not ok:
                return None
        pot = library.set_citation(sha, text)
        set_status(self.status, "ok", f"Citation of {pot.name}: {pot.citation or 'not stated'}")
        self.refresh(sha)
        return pot

    def _use(self):
        self.chosen = self.selected()
        if self.chosen:
            self.accept()

    def import_files(self, paths: list[str] | None = None, options: dict | None = None):
        from molforge.core import potentials as P
        if paths is None:
            paths, _ = QFileDialog.getOpenFileNames(self, "Import Potential Files", "", "All files (*)")
            if not paths:
                return None
        files = [Path(x) for x in paths]
        try:
            kind = P.guess_kind(files)
            if kind.name == "meam" and len(files) == 2 and options is None:
                text, ok = QInputDialog.getText(
                    self, "MEAM Library Entries", "The parameter file is written for particular library entries. "
                    "Give them in the order of its pair_coeff line (for example: Si C):")
                if not ok or not text.strip():
                    return None
                options = {"entries": text.split()}
            if kind.name == "hdnnp" and options is None:
                options = self._ask_hdnnp_units()
                if options is None:
                    return None
            licence = "not stated"
            if kind.name == "fairchem":
                licence = self._ask_fairchem_licence(files[0].name)
                if licence is None:
                    return None
            from molforge.core import trust

            from ..widgets.trust_dialog import ask_trust
            while True:
                try:
                    pot = P.add(files, kind.name, options=options, licence=licence)
                    break
                except trust.Untrusted as u:        # a model file that runs code when loaded: ask first (ADR-0056)
                    if not ask_trust(self, u):
                        set_status(self.status, "warning", f"{u.path.name}: not imported (not trusted)")
                        return None
                except P.PotentialError as e:       # what the format leaves to the user, each asked once
                    more = self._ask_missing(kind.name, str(e), options)
                    if more is None:
                        raise
                    options = {**(options or {}), **more}
        except Exception as e:                      # shown to the user
            set_status(self.status, "error", str(e))
            return None
        set_status(self.status, "ok", f"Added {pot.label()}")
        self.refresh(pot.sha256)
        return pot

    FAIRCHEM_LICENCE = "FAIR Chemistry License v1 (facebook/UMA on Hugging Face)"

    def _ask_fairchem_licence(self, name: str) -> str | None:
        """A fairchem checkpoint does not state its licence: the user gives it, as stated where it was downloaded.
        Loading the file runs code stored in it (fairchem reads it with torch.load), so the dialog says so."""
        text, ok = QInputDialog.getText(
            self, "Checkpoint Licence", f"{name}: give its licence as stated where you downloaded it (UMA's weights: "
            "the FAIR Chemistry License v1). Reading a checkpoint runs code stored in it: import only files from a "
            "source you trust.", text=self.FAIRCHEM_LICENCE)
        return (text.strip() or "not stated") if ok else None

    HDNNP_UNITS = {"Ångström and eV": ("angstrom", "eV"), "Bohr and Hartree": ("bohr", "hartree"),
                   "Bohr and eV": ("bohr", "eV"), "Ångström and Hartree": ("angstrom", "hartree")}

    def _ask_hdnnp_units(self) -> dict | None:
        item, ok = QInputDialog.getItem(
            self, "HDNNP Units", "n2p2's files do not record their units. The network was trained in:",
            list(self.HDNNP_UNITS), 0, False)
        if not ok:
            return None
        lu, eu = self.HDNNP_UNITS[item]
        return {"length_unit": lu, "energy_unit": eu}

    def _ask_missing(self, kind: str, error: str, options: dict | None) -> dict | None:
        """What a format does not record, asked when the import names it: an ML-IAP model's type, which element
        pair each table section is for. None: nothing to ask (the error stands)."""
        if kind == "mliap" and "name its model" in error and not (options or {}).get("model"):
            item, ok = QInputDialog.getItem(self, "ML-IAP Model", f"{error}.\nThe model is:",
                                            ["linear", "quadratic"], 0, False)
            return {"model": item} if ok else None
        if kind == "table" and "not named by an element pair" in error and not (options or {}).get("pairs"):
            text, ok = QInputDialog.getText(
                self, "Table Sections", "Which element pair is each section for? Give pair=section, separated by "
                "commas (for example: Ar-Ar=LJ, Ar-Kr=LJ2):")
            if not ok or "=" not in text:
                return None
            return {"pairs": {k.strip(): v.strip() for k, v in (x.split("=", 1) for x in text.split(",") if "=" in x)}}
        return None

    def download_model(self, entry_id: str | None = None, accept: bool | None = None):
        from molforge.core.potentials import CATALOG, download
        if entry_id is None:
            d = QDialog(self)
            d.setWindowTitle("Download Foundation Model")
            f = QFormLayout(d)
            box = QComboBox()
            for e in CATALOG.values():
                box.addItem(f"{e.name} — {e.size / 1e6:.0f} MB — {'ASL' if e.restricted else e.licence}", e.id)
            box.setAccessibleName("Model")
            info = QLabel()
            info.setWordWrap(True)
            agree = QCheckBox("I accept this licence")
            agree.setAccessibleName("Accept the licence")

            def show(_=0):
                e = CATALOG[box.currentData()]
                info.setText(f"{e.domain}\nSource: {e.url}\nLicence: {e.licence}\nCitation: {e.citation}")
                agree.setVisible(e.restricted)
                agree.setChecked(False)
            box.currentIndexChanged.connect(show)
            show()
            f.addRow("Model", box)
            f.addRow(info)
            f.addRow(agree)
            bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
            ok = bb.addButton("Download", QDialogButtonBox.ButtonRole.AcceptRole)
            ok.setDefault(True)
            bb.accepted.connect(d.accept)
            bb.rejected.connect(d.reject)
            f.addRow(bb)
            if d.exec() != QDialog.DialogCode.Accepted:
                return
            entry_id, accept = box.currentData(), agree.isChecked()
        e = CATALOG[entry_id]
        if e.restricted and not accept:
            set_status(self.status, "warning", f"{e.name} is downloaded only after you accept its licence: "
                                               f"{e.licence}")
            return

        def done(pot):
            set_status(self.status, "ok", f"Downloaded and checked {pot.label()}")
            self.refresh(pot.sha256)

        set_status(self.status, "info", f"Downloading {e.name} ({e.size / 1e6:.0f} MB)…")
        self.tasks.start(lambda report, cancelled: download(entry_id, accept=bool(accept)), f"Download {e.name}",
                         None, done, lambda m: set_status(self.status, "error", m.splitlines()[-1]))


class AseRunDialog(QDialog):
    """A local ASE run of the current structure with its potential: single point, relaxation or short MD."""

    def __init__(self, system, pot, parent=None):
        super().__init__(parent)
        from molforge.core.ff.plugins.mlip import check_system
        self.setWindowTitle(f"Run {pot.name} Here (ASE)")
        f = QFormLayout(self)
        env = "fairchem" if pot.kind_obj.ase_route == "fairchem" else "MACE"
        f.addRow(label(f"{system.name}: {system.n_atoms} atoms with {pot.label()}. Runs on this computer in the {env} "
                       "environment; results go to the project's runs folder.", "secondary"))
        self.pot = pot
        self.task = QComboBox()
        for k, t in (("single", "Single point (energy, forces)"), ("relax", "Relax"), ("md", "Short MD")):
            self.task.addItem(t, k)
        self.device = QComboBox()
        self.device.addItem("GPU (CUDA)", "cuda")
        self.device.addItem("CPU", "cpu")
        if pot.kind not in ("mace", "fairchem"):
            self.device.setCurrentIndex(1)
        self.dtype = QComboBox()
        self.dtype.addItem("Automatic (float32: the model's own precision)" if pot.kind == "fairchem" else
                           "Automatic (float64 single point / relax, float32 MD)", "")
        self.dtype.addItem("float64", "float64")
        self.dtype.addItem("float32", "float32")
        self.cell = QCheckBox("Relax the cell too")
        self.fmax = QDoubleSpinBox()
        self.fmax.setDecimals(3)
        self.fmax.setRange(0.001, 1.0)
        self.fmax.setValue(0.05)
        self.fmax.setSuffix(" eV/Å")
        self.ensemble = QComboBox()
        self.ensemble.addItem("NVT (Langevin)", "nvt")
        self.ensemble.addItem("NPT (Berendsen)", "npt")
        self.T = QDoubleSpinBox()
        self.T.setRange(1, 5000)
        self.T.setValue(300)
        self.T.setSuffix(" K")
        self.steps = QSpinBox()
        self.steps.setRange(1, 10_000_000)
        self.steps.setValue(1000)
        self.dt = QDoubleSpinBox()
        self.dt.setRange(0.1, 5.0)
        self.dt.setValue(1.0)
        self.dt.setSuffix(" fs")
        rows = [("Task", self.task), ("Device", self.device), ("Precision", self.dtype)]
        self.fc_task = self.charge = self.spin = None
        if pot.kind == "fairchem":
            from molforge.core.potentials.kinds import Fairchem
            self.fc_task = QComboBox()
            for t in Fairchem.tasks_of(pot):
                trained = Fairchem.trained(pot, t)
                self.fc_task.addItem(f"{t} ({', '.join(trained) or 'nothing'} trained)", t)
            if "omol" in Fairchem.tasks_of(pot):
                self.fc_task.setCurrentIndex(Fairchem.tasks_of(pot).index("omol"))
            self.charge = QSpinBox()
            self.charge.setRange(-100, 100)
            self.spin = QSpinBox()
            self.spin.setRange(1, 101)
            self.spin.setValue(1)
            self.spin.setToolTip("Spin multiplicity 2S + 1: 1 for a closed-shell molecule, 2 for a radical")
            self.fc_task.currentIndexChanged.connect(self._update)
            rows += [("Model task", self.fc_task), ("Total charge", self.charge), ("Spin multiplicity", self.spin)]
        rows += [("", self.cell), ("Force tolerance", self.fmax), ("Ensemble", self.ensemble),
                 ("Temperature", self.T), ("Steps", self.steps), ("Timestep", self.dt)]
        for lab, w in rows:
            w.setAccessibleName(lab or "Relax the cell too")
            f.addRow(lab, w)
        self.checks = label("", "caption")
        self.checks.setWordWrap(True)
        notes = [m for sev, m in check_system(system, pot) if sev in ("warning", "error")]
        if pot.restricted:
            notes.append(f"{pot.licence}; accepted {pot.licence_accepted}")
        self.checks.setText("\n".join(notes))
        f.addRow(self.checks)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.run_btn = bb.addButton("Run Here", QDialogButtonBox.ButtonRole.AcceptRole)
        self.run_btn.setDefault(True)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        f.addRow(bb)
        self.task.currentIndexChanged.connect(self._update)
        self._update()
        if any(sev == "error" for sev, _ in check_system(system, pot)):
            self.run_btn.setEnabled(False)

    def _update(self, *_):
        t = self.task.currentData()
        for w in (self.cell, self.fmax):
            w.setEnabled(t == "relax")
        for w in (self.ensemble, self.T, self.steps, self.dt):
            w.setEnabled(t == "md")
        if self.fc_task is not None:              # charge and spin are read by the omol task only
            omol = self.fc_task.currentData() == "omol"
            self.charge.setEnabled(omol)
            self.spin.setEnabled(omol)

    def values(self) -> dict:
        t = self.task.currentData()
        params = {}
        if t == "relax":
            params = {"fmax": self.fmax.value(), "cell": self.cell.isChecked(), "steps": 1000}
        elif t == "md":
            params = {"ensemble": self.ensemble.currentData(), "T": self.T.value(), "steps": self.steps.value(),
                      "timestep_fs": self.dt.value(), "every": max(1, self.steps.value() // 100)}
        out = {"task": t, "device": self.device.currentData(), "dtype": self.dtype.currentData() or None,
               "params": params}
        if self.fc_task is not None:
            out["model"] = {"task": self.fc_task.currentData(), "charge": self.charge.value(),
                            "spin": self.spin.value()}
        return out


def run_here(window_parent, state, tasks, status_label, on_status, values: dict | None = None):
    """Open the ASE run dialog for the current structure and run it (``values`` for scripted use)."""
    import datetime as _dt

    from molforge.core.ff.plugins.mlip import is_potential_system, potential_of
    from molforge.core.potentials.ase_run import run
    s = state.box if state.box is not None and is_potential_system(state.box) else state.molecule
    if s is None or not is_potential_system(s):
        set_status(status_label, "warning", "Assign an ML or many-body potential first (Force Field).")
        return None
    pot = potential_of(s)
    if pot.kind_obj.ase_route is None:
        set_status(status_label, "warning", f"{pot.kind_obj.title} runs in LAMMPS only: create a protocol and run it "
                                            "(Protocol, Run).")
        return None
    if values is None:
        d = AseRunDialog(s, pot, window_parent)
        if d.exec() != QDialog.DialogCode.Accepted:
            return None
        values = d.values()
    wd = None
    if state.project is not None:
        wd = state.project.path("runs", f"ase-{_dt.datetime.now():%Y%m%d-%H%M%S}-{values['task']}")

    def done(r):
        msg = (f"{r.task}: E = {r.energy_eV:.6f} eV ({r.energy_eV / s.n_atoms:.6f} eV/atom), max force "
               f"{r.max_force_eV_A:.4f} eV/Å, {r.seconds:.1f} s" +
               (f", GPU peak {r.record['result'].get('gpu_peak_MiB')} MiB" if r.record["result"].get("gpu_peak_MiB")
                else "") + f"; files in {r.folder.name}")
        set_status(status_label, "ok", msg)
        on_status(msg)

    set_status(status_label, "info", f"Running {values['task']} with {pot.name}…")
    return tasks.start(lambda report, cancelled: run(s, pot, values["task"], params=values["params"],
                                                     device=values["device"], dtype=values["dtype"], workdir=wd,
                                                     model=values.get("model")),
                       f"ASE {values['task']} with {pot.name}", None, done,
                       lambda m: set_status(status_label, "error", m.splitlines()[-1]))

