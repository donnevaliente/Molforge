"""Force Field module: local GAFF2 typing (antechamber), charges, validation with provenance (ADR-0006)."""
from __future__ import annotations

import threading
from pathlib import Path

from PySide6.QtCore import QObject, Qt, QUrl, Signal, Slot
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QSpinBox,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from molforge.core.ff import charges as ch
from molforge.core.ff.gaff import REFIT_PENALTY, assign_gaff

from ..widgets.common import button, card, label, set_status

SEV_WORD = {"error": "Error", "warning": "Warning", "info": "Info"}
ASK_ABOVE_S = 300          # estimates longer than this are confirmed before any HF calculation starts


class CostConfirm(QObject):
    """Shows RESP's cost estimate on the UI thread and returns the choice to the worker thread.
    ``choice`` is "run", "cancel" or "bundle" (export the QM as a job bundle instead)."""

    _ask = Signal(object)

    def __init__(self, parent_widget: QWidget):
        super().__init__()
        self.parent_widget = parent_widget
        self.choice = "run"
        self._ask.connect(self._on_ask, Qt.ConnectionType.BlockingQueuedConnection)

    def __call__(self, est) -> bool:
        self.choice = "run"
        if est.seconds <= ASK_ABOVE_S and not est.large:
            return True
        req = {"est": est}
        if threading.current_thread() is threading.main_thread():
            self._on_ask(req)
        else:
            self._ask.emit(req)
        return self.choice == "run"

    @Slot(object)
    def _on_ask(self, req):
        est = req["est"]
        m = QMessageBox(self.parent_widget)
        m.setIcon(QMessageBox.Icon.Question)
        m.setWindowTitle("Run the Charge Calculation?")
        m.setText(f"RESP for this molecule needs about {_human(est.seconds)} of quantum chemistry on this computer.")
        m.setInformativeText(est.text())
        run = m.addButton("Run Here", QMessageBox.ButtonRole.AcceptRole)
        bundle = (m.addButton("Run on a Cluster (Export QM Job Bundle)…", QMessageBox.ButtonRole.ActionRole)
                  if est.offer_bundle else None)
        m.addButton(QMessageBox.StandardButton.Cancel)
        m.setDefaultButton(run)
        m.exec()
        self.choice = "run" if m.clickedButton() is run else "bundle" if bundle is not None and \
            m.clickedButton() is bundle else "cancel"


def _human(seconds: float) -> str:
    from molforge.core.ff.qmcost import human
    return human(seconds)


class ForceFieldView(QWidget):
    title = "Force Field"
    status = Signal(str)
    qm_submitted = Signal(str)          # job id of a QM job sent to a cluster (the Jobs page follows it)
    primary_text = "Assign Force Field"

    def __init__(self, state, tasks, theme):
        super().__init__()
        self.state, self.tasks, self.theme = state, tasks, theme
        # (molecule, folder) of the last Import QM Results: a reassignment of the same molecule with RESP (e.g. after
        # opting in to analog parameters) reuses the cluster's QM instead of starting it again on this PC
        self._qm_for: tuple | None = None
        self._restoring_choice = False
        root = QHBoxLayout(self)
        root.setContentsMargins(16, 12, 16, 12)
        split = QSplitter(Qt.Orientation.Horizontal)
        root.addWidget(split)
        # centre: atom table + type tables
        centre = QWidget()
        cv = QVBoxLayout(centre)
        cv.setContentsMargins(0, 0, 8, 0)
        self.summary = label("Build a molecule, then assign its force field (types and charges) here.", "secondary")
        cv.addWidget(self.summary)
        self.tabs = QTabWidget()
        self.atoms = self._table(["#", "Atom", "Element", "Type", "Charge (e)"])
        self.tabs.addTab(self.atoms, "Atoms")
        self.type_tables = {}
        for kind, title in (("atom", "Atom types"), ("bond", "Bonds"), ("angle", "Angles"),
                            ("dihedral", "Dihedrals"), ("improper", "Impropers")):
            t = self._table(["Type", "Label", "Style", "Parameters", "Source"])
            self.type_tables[kind] = t
            self.tabs.addTab(t, title)
        cv.addWidget(self.tabs, 1)
        split.addWidget(centre)
        # inspector
        self.inspector = insp = QWidget()
        insp.setMinimumWidth(300)
        insp.setMaximumWidth(480)
        iv = QVBoxLayout(insp)
        iv.setContentsMargins(8, 0, 0, 0)
        c, v = card("Assignment")
        f = QFormLayout()
        from molforge.core.ff.choices import choices
        self._choices = {x.id: x for x in choices()}
        self.version = QComboBox()                 # the force field (a plugin id per item; ADR-0022)
        for x in self._choices.values():
            self.version.addItem(x.label, x.id)
        self.version.setAccessibleName("Force field")
        self.potential = QComboBox()
        self.potential.setAccessibleName("Potential")
        self.potential.setToolTip("A potential from the library (Potential Manager…): your own files or a foundation "
                                  "model downloaded with its licence shown.")
        self.charge = QComboBox()
        self.charge.setToolTip("RESP: the lowest-energy conformer (xtb conformer search, then HF/6-31G* "
                               "optimisation in ORCA), Merz-Kollman ESP, two-stage RESP fit with AmberTools resp (all "
                               "local). Multi-conformation is optional. CHELPG is faster; Gasteiger is a preview only.")
        self.charge.setAccessibleName("Charge method")
        f.addRow("Force field", self.version)
        self._potential_row = QWidget()
        pr = QHBoxLayout(self._potential_row)
        pr.setContentsMargins(0, 0, 0, 0)
        pr.addWidget(self.potential, 1)
        f.addRow("Potential", self._potential_row)
        self.manager_btn = button("Potential Manager…", tooltip="Import your own potential files or download a "
                                                                "foundation model, with its licence shown")
        self.manager_btn.clicked.connect(self.potential_manager)
        f.addRow("", self.manager_btn)
        self._potential_label = f.labelForField(self._potential_row)
        f.addRow("Charges", self.charge)
        v.addLayout(f)
        self.ff_note = label("", "caption")
        self.ff_note.setWordWrap(True)
        v.addWidget(self.ff_note)
        self.install_btn = button("Install…", tooltip="Download this force field's data after reading its terms; "
                                                      "MolForge does not bundle it.")
        self.install_btn.clicked.connect(self.install_forcefield)
        v.addWidget(self.install_btn)
        self.non_native = QCheckBox("Offer charges not native to this force field (labelled)")
        self.non_native.setToolTip("OPLS-AA was parametrised with its own atom-type charges. RESP or CHELPG with it is "
                                   "an explicit option, labelled in the parameter file and the run record "
                                   "(ADR-0022 §3).")
        self.non_native.toggled.connect(lambda _=False: self._choice_changed())
        v.addWidget(self.non_native)
        self.allow_eq = QCheckBox("Accept equivalent-type substitutions (penalty 0)")
        self.allow_eq.setChecked(True)
        self.allow_eq.setToolTip("On by default. parmchk2 type equivalences defined in PARMCHK.DAT, e.g. GAFF2 ring "
                                 "carbon c6 → c3. Labelled EQUIVALENT in the GUI and the .params file and listed as "
                                 "Info in Validation. Turn off to reject them (strict).")
        v.addWidget(self.allow_eq)
        self.allow = QCheckBox("Allow analog parameters (penalty > 0, labelled)")
        self.allow.setToolTip("Opt in to parmchk2 analogy for missing terms. Every analog term is labelled in the GUI, "
                              "in the .params file and shown as a warning; above penalty 50 a QM torsion refit "
                              "is recommended.")
        v.addWidget(self.allow)
        self.gaff_note = label("Typing runs locally with antechamber and parmchk2 (AmberTools 26, built on this PC).",
                               "caption")
        v.addWidget(self.gaff_note)
        self.qm_row = QWidget()
        qv = QVBoxLayout(self.qm_row)
        qv.setContentsMargins(0, 0, 0, 0)
        crow = QHBoxLayout()
        crow.addWidget(label("Cores for QM on this computer", "secondary"))
        from molforge.core.ff import qmcost

        from ..settings import window_settings
        self.qm_cores = QSpinBox()
        self.qm_cores.setRange(1, max(1, qmcost.physical_cores() * 2))
        self.qm_cores.setAccessibleName("Cores for QM on this computer")
        self.qm_cores.setToolTip(f"ORCA and xtb use up to this many cores for RESP and CHELPG; ORCA takes fewer for a "
                                 "small molecule (1 for ethanol), which is faster. This computer has "
                                 f"{qmcost.physical_cores()} physical cores; more than that rarely helps. For long "
                                 "calculations, export the QM steps as a job bundle and run them on a cluster.")
        saved = window_settings().value("qm/cores", 0, type=int)
        self.qm_cores.setValue(saved or qmcost.physical_cores())
        qmcost.set_default_nprocs(self.qm_cores.value())

        def _cores(n):
            qmcost.set_default_nprocs(n)
            window_settings().setValue("qm/cores", n)

        self.qm_cores.valueChanged.connect(_cores)
        crow.addWidget(self.qm_cores)
        crow.addStretch(1)
        qv.addLayout(crow)
        qrow = QHBoxLayout()
        self.qm_submit_btn = button("Submit QM to Cluster…", tooltip="For large molecules or long calculations: "
                                    "MolForge sends RESP's HF/6-31G* steps to your cluster, charged to the allocation "
                                    "you name. The Jobs page follows the job; when it is fetched, the ESP and the RESP "
                                    "fit finish on this computer.")
        self.qm_submit_btn.clicked.connect(self.submit_qm)
        srow = QHBoxLayout()                        # its own row: three buttons do not fit the inspector's width
        srow.addWidget(self.qm_submit_btn)
        srow.addStretch(1)
        qv.addLayout(srow)
        self.qm_export_btn = button("Export QM Job Bundle…", tooltip="For large molecules or long calculations: write "
                                    "RESP's HF/6-31G* steps as a folder you run on a cluster yourself, with as many "
                                    "cores as you choose. MolForge does not connect.")
        self.qm_export_btn.clicked.connect(self.export_qm_bundle)
        self.qm_import_btn = button("Finish from QM Results…", tooltip="Choose the QM bundle folder you copied back; "
                                    "the ESP and the RESP fit then run on this computer.")
        self.qm_import_btn.clicked.connect(self.import_qm_results)
        qrow.addWidget(self.qm_export_btn)
        qrow.addWidget(self.qm_import_btn)
        qrow.addStretch(1)
        qv.addLayout(qrow)
        v.addWidget(self.qm_row)
        self.confirm = CostConfirm(self)
        iv.addWidget(c)
        c, v = card("Validation")
        self.issue_count = label("Not assigned yet.", "secondary")
        v.addWidget(self.issue_count)
        self.issues = QListWidget()
        self.issues.setWordWrap(True)
        self.issues.setMinimumHeight(180)
        self.issues.setAccessibleName("Validation issues")
        v.addWidget(self.issues)
        self.fix_btn = button("Apply Suggested Opt-in and Reassign", "plain")
        self.fix_btn.setVisible(False)
        self.fix_btn.clicked.connect(self._apply_fix)
        v.addWidget(self.fix_btn)
        iv.addWidget(c)
        iv.addStretch(1)
        split.addWidget(insp)
        split.setSizes([900, 340])
        self.version.currentIndexChanged.connect(lambda _=0: self._choice_changed())
        self._fill_potentials()
        self._choice_changed()
        state.typing_changed.connect(self.refresh)
        state.molecule_changed.connect(self.refresh)

    # ---- the force-field choice (ADR-0022): what each one offers
    def plugin_id(self) -> str:
        return self.version.currentData()

    def choice(self):
        return self._choices[self.plugin_id()]

    def select(self, plugin_id: str) -> None:
        i = self.version.findData(plugin_id)
        if i >= 0:
            self.version.setCurrentIndex(i)

    def _fill_charges(self):
        c = self.choice()
        keep = self.charge.currentData()
        self.charge.blockSignals(True)
        self.charge.clear()
        full = dict(ch.METHODS)
        for key, lab in c.charges:
            self.charge.addItem(lab, key)
            self.charge.setItemData(self.charge.count() - 1, full.get(key, lab), Qt.ItemDataRole.ToolTipRole)
        if self.non_native.isChecked():
            for key, lab in c.non_native:
                self.charge.addItem(f"{lab} (not native, labelled)", key)
        i = self.charge.findData(keep)
        self.charge.setCurrentIndex(i if i >= 0 else 0)
        self.charge.blockSignals(False)

    def _fill_potentials(self, select: str | None = None):
        from molforge.core.potentials import list_all
        keep = select or self.potential.currentData()
        self.potential.clear()
        for p in list_all():
            self.potential.addItem(p.name, p.sha256)
            self.potential.setItemData(self.potential.count() - 1, f"{p.label()}\n{p.licence}",
                                       Qt.ItemDataRole.ToolTipRole)
        if not self.potential.count():
            self.potential.addItem("No potentials yet: open the Potential Manager", None)
        i = self.potential.findData(keep)
        if i >= 0:
            self.potential.setCurrentIndex(i)

    def _choice_changed(self):
        c = self.choice()
        gaff = c.id in ("gaff2", "gaff")
        pot = c.route == "potential"
        self._potential_row.setVisible(pot)
        self.manager_btn.setVisible(pot)
        if self._potential_label is not None:
            self._potential_label.setVisible(pot)
        self.non_native.setVisible(bool(c.non_native))
        if not c.non_native:
            self.non_native.setChecked(False)
        self.allow_eq.setVisible(c.equivalents)
        self.allow.setVisible(bool(c.analogs))
        if c.analogs:
            self.allow.setText(c.analogs)
        self.gaff_note.setVisible(gaff)
        self.qm_row.setVisible(gaff or bool(c.non_native and self.non_native.isChecked()))
        self.install_btn.setVisible(not c.installed)
        note = c.note
        if not c.installed:
            note = (f"Not installed. {c.install.split(' — ', 1)[-1]}" if c.install.startswith("external ") else
                    f"Not installed. {c.install}" if c.install != "download" else
                    "Not installed: its data is downloaded on request, after you read its terms.") + \
                   (f" {c.note}" if c.note else "")
        self.ff_note.setText(note)
        self.ff_note.setVisible(bool(note))
        self._fill_charges()

    def install_forcefield(self):
        """Show the force field's terms; download its data only if the user accepts them (ADR-0022 §5)."""
        from molforge.core.ff import plugins
        from molforge.core.ff.choices import TOOLS_SETUP, choices
        c = self.choice()
        if c.install.startswith("external "):
            # a program the user installs (LigParGen): find it if it is there now, else open its download page
            from molforge.core import tools
            for f in (tools.ligpargen,):
                f.cache_clear()
            self._choices = {x.id: x for x in choices()}
            if self._choices[c.id].installed:
                self._choice_changed()
                set_status(self.issue_count, "ok", f"{c.label}: found on this computer.")
                return
            from PySide6.QtCore import QUrl
            from PySide6.QtGui import QDesktopServices
            QDesktopServices.openUrl(QUrl(c.install.split()[1]))
            set_status(self.issue_count, "info", c.install.split(" — ", 1)[-1] + "; then press Install… again.")
            return
        if c.install.startswith(TOOLS_SETUP):
            def again():                 # what was installed there is offered at once
                self._choices = {x.id: x for x in choices()}
                self._choice_changed()
            self.window().tools_setup().finished.connect(lambda _r: again())
            return
        if c.install != "download":
            set_status(self.issue_count, "info", f"Install it from a terminal: {c.install}")
            return
        m = QMessageBox(self)
        m.setIcon(QMessageBox.Icon.Question)
        m.setWindowTitle(f"Download {c.label}?")
        m.setText(f"{c.label} is not bundled with MolForge. Its data is downloaded from its source and checked "
                  "against a pinned checksum.")
        m.setInformativeText(f"Terms, as stated by the source:\n\n{c.terms}")
        ok = m.addButton("Accept and Download", QMessageBox.ButtonRole.AcceptRole)
        m.addButton(QMessageBox.StandardButton.Cancel)
        m.exec()
        if m.clickedButton() is not ok:
            return
        p = plugins.get(c.id)

        def done(_):
            self._choices = {x.id: x for x in choices()}
            self._choice_changed()
            set_status(self.issue_count, "ok", f"{c.label} installed; its terms are recorded beside its files.")

        self.tasks.start(lambda report, cancelled: p.install(accept=True), f"Download {c.label}",
                         lambda msg: set_status(self.issue_count, "info", str(msg)), done,
                         lambda msg: set_status(self.issue_count, "error", msg.splitlines()[-1]))

    def potential_manager(self):
        from .potentials import PotentialManagerDialog
        d = PotentialManagerDialog(self.tasks, self)
        d.exec()
        self._fill_potentials(d.chosen)
        if d.chosen:
            self.select("potential")

    @staticmethod
    def _table(cols):
        t = QTableWidget(0, len(cols))
        t.setHorizontalHeaderLabels(cols)
        t.horizontalHeader().setStretchLastSection(True)
        t.verticalHeader().setVisible(False)
        t.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        t.setAlternatingRowColors(False)
        return t

    def _apply_fix(self):
        res = self.state.typing
        fixes = {i.fix for i in (res.issues if res else []) if i.severity == "error" and i.fix}
        if any("equivalent" in f.lower() for f in fixes):
            self.allow_eq.setChecked(True)
        # GAFF/GAFF2: analog parameters; PCFF, PCFF-IFF: missing cross terms (2026-12-02: that opt-in was not ticked,
        # so the button reassigned with the same errors)
        if any("analog" in f.lower() or "cross term" in f.lower() for f in fixes):
            self.allow.setChecked(True)
        if any("not native" in f.lower() for f in fixes) and self.choice().non_native:
            # OPLS-AA's atom-type charges do not fit the molecule: RESP in their place (labelled; its cost is asked)
            self.non_native.setChecked(True)
            self._fill_charges()
            i = self.charge.findData("resp")
            if i >= 0:
                self.charge.setCurrentIndex(i)
        self.primary()

    def qm_results_for(self, s, method: str, qm_results=None):
        """The QM results folder to use: the one given (remembered for ``s``), else the one imported for this same
        molecule when the charges are RESP. 2026-11-20: opting in to analog parameters after a cluster import
        reassigned without it and so started RESP again on this PC."""
        if qm_results is not None:
            self._qm_for = (s, str(qm_results))
            return qm_results
        if method == "resp" and self._qm_for is not None and self._qm_for[0] is s                 and Path(self._qm_for[1]).is_dir():
            return self._qm_for[1]
        return None

    def primary_enabled(self) -> bool:
        return self.state.molecule is not None

    def primary(self, qm_results=None):
        s = self.state.molecule
        if s is None:
            return
        version = self.plugin_id()
        if version not in ("gaff2", "gaff"):
            return self._assign_plugin(s, version)
        method = self.charge.currentData()
        qm_results = self.qm_results_for(s, method, qm_results)
        allow = self.allow.isChecked()
        allow_eq = self.allow_eq.isChecked()
        wd = self.state.project.path(".molforge", "cache", "ff") if self.state.project else None
        if s.meta.get("crosslink"):
            set_status(self.issue_count, "info", "This network already has its force field: types and charges come "
                                                 "from the reaction templates (Build, Crosslinked network).")
            return
        from molforge.core import workflow as wf
        from molforge.core.build import polymer as pm
        from molforge.core.ff.torsion_fit import fits_for
        chain = pm.chain_of(s)

        def work_chain(report, cancelled):
            # a chain: types and charges from a three-unit oligomer, copied unit by unit (core/build/polymer.py)
            problems = pm.check_oligomer(chain.spec, (wd / "oligomer-check") if wd else None)
            if problems:
                raise RuntimeError("A three-unit oligomer does not give this chain's atom types: " + problems[0])
            _, res, _ = pm.parametrize_chain(chain.spec, method, workdir=wd, log=report, allow_analogs=allow,
                                             confirm=self.confirm, chain=chain, qm_results=qm_results)
            return res

        def work(report, cancelled):
            if chain is not None and chain.spec.n >= pm.OLIGOMER_UNITS and version == "gaff2":
                return work_chain(report, cancelled)
            if qm_results:
                report(f"Charges from the imported QM results in {Path(qm_results).name} (no new QM on this PC)")
            report("Typing with antechamber…")
            res = assign_gaff(s, version, allow_analogs=allow, workdir=wd, allow_equivalents=allow_eq)
            # MolForge's built-in fits and the project's own (structures/fits/) in place of the analog terms they
            # cover (2026-12-02: this view used none, so DGEBA stayed refused for terms the user had accepted)
            fits = fits_for(self.state.project, version)
            applied = wf.use_fits(s, res, fits, report)
            if not res.ok:
                # 2026-11-21: charges waited for typing errors no charge can fix (RESP: up to hours here), and the
                # molecule then looked ready to pack. Old charges go too: they belong to a typing that is gone.
                s.atoms.pop("charge", None)
                s.meta.pop("charges", None)
                return res
            report({"resp": "RESP: optimising conformations at HF/6-31G* in ORCA…", "chelpg": "CHELPG charges in ORCA…",
                    "gasteiger": "Gasteiger preview charges…"}[method])
            cr = ch.compute(s, "resp" if qm_results else method, workdir=wd, log=report,
                            confirm=self.confirm, qm_results=qm_results)
            ch.apply(s, cr)
            wf.fits_charge_check(s, res, fits, applied)
            return res

        def done(res):
            self.state.typing = res
            self.state.box = None
            self.state.typing_changed.emit()
            self.state.box_changed.emit()
            self.status.emit("Force field assigned" if res.ok else "Force field has errors")

        def failed(m):
            if "stopped at the cost estimate" in m:
                set_status(self.issue_count, "info", "Not assigned: the charge calculation was not started.")
                if self.confirm.choice == "bundle":
                    self.export_qm_bundle()
                return
            set_status(self.issue_count, "error", m.splitlines()[0])

        set_status(self.issue_count, "info", "Assigning…")
        self.tasks.start(work, f"Assign {version.upper()} to {s.name}", lambda m: set_status(self.issue_count, "info", m),
                         done, failed)

    def run_potential_here(self, values: dict | None = None):
        """A local ASE run (single point, relaxation, short MD) of the structure or box with its potential."""
        from .potentials import run_here
        return run_here(self, self.state, self.tasks, self.issue_count, self.status.emit, values)

    def _assign_plugin(self, s, pid: str):
        """Every force field other than GAFF/GAFF2, through its plugin (ADR-0022): OPLS-AA (foyer), PCFF and
        PCFF-IFF (templates and bond increments), a typed .car/.mdf (its own types; COMPASS, IFF minerals), an ML
        potential (one type per element)."""
        from molforge.core import workflow as wf
        from molforge.core.ff import plugins
        from molforge.core.ff.gaff import Issue, TypingResult
        c = self.choice()
        if not c.installed:
            set_status(self.issue_count, "warning", f"{c.label} is not installed: press Install… first.")
            return
        method = self.charge.currentData()
        allow = self.allow.isChecked() and self.allow.isVisible()
        wd = self.state.project.path(".molforge", "cache", "ff") if self.state.project else None
        from_file = "gaff_type" in s.atoms and s.meta.get("typed_from") == "car"
        if c.route == "car" and not from_file:
            set_status(self.issue_count, "warning", f"{c.label} has no typing rules: open a {c.label}-typed .car/.mdf "
                                                    "(Build, Import Typed Structure…).")
            return
        if c.route == "potential":
            from molforge.core.potentials import get
            sha = self.potential.currentData()
            if not sha:
                set_status(self.issue_count, "warning", "Choose a potential (Potential Manager…) first.")
                return
            pot = get(sha)
            # a packed box (molecules) takes the potential as a whole; otherwise the structure (a crystal, a slab)
            target = self.state.box if self.state.box is not None and self.state.box is not s else s

            def work_pot(report, cancelled):
                res = TypingResult(target)
                for sev, msg in plugins.get("potential").assign(target, pot):
                    res.issues.append(Issue(sev, msg))
                return res
            work = work_pot
            if target is not s:
                def done_box(res):
                    self.state.box_changed.emit()
                    errs = [i.message for i in res.issues if i.severity == "error"]
                    set_status(self.issue_count, "error" if errs else "ok",
                               errs[0] if errs else f"The box ({target.n_atoms} atoms) has {pot.name}")
                    self.status.emit(f"{pot.name} assigned to the box")
                set_status(self.issue_count, "info", "Assigning…")
                self.tasks.start(work, f"Assign {pot.name} to the box", None, done_box,
                                 lambda m: set_status(self.issue_count, "error", m.splitlines()[-1]))
                return
        elif from_file or method == "model":
            # a typed .car/.mdf keeps its types and its charges (IFF's models: their authors'); the plugin adds every
            # parameter for them
            def work_file(report, cancelled):
                import numpy as np
                q = np.asarray(s.atoms["charge"], float).copy()
                res = plugins.get(pid).assign(s, list(s.atoms["gaff_type"]), use_increments=False,
                                              allow_missing_cross_terms=allow)
                s.atoms["charge"] = q
                s.meta["charges"] = {"method": f"the .car file's charges ({s.meta.get('source_file', s.name)})"}
                return res
            work = work_file
        else:
            def work(report, cancelled):
                report(f"Typing {s.name} with {c.label}…")
                return wf.parametrize(s, method, allow_analogs=allow, version=pid, log=report, workdir=wd,
                                      confirm=self.confirm, non_native_charges=self.non_native.isChecked())

        def done(res):
            self.state.typing = res
            self.state.box = None
            self.state.typing_changed.emit()
            self.state.box_changed.emit()
            self.status.emit(f"{c.label} assigned" if res.ok else f"{c.label} has errors")

        set_status(self.issue_count, "info", "Assigning…")
        self.tasks.start(work, f"Assign {c.label} to {s.name}", lambda m: set_status(self.issue_count, "info", str(m)),
                         done, lambda m: set_status(self.issue_count, "error", m.splitlines()[-1]))

    # ---- QM on a cluster: a bundle the user runs, or a job MolForge submits (2026-12-03)
    def _qm_target(self):
        """(the molecule QM is run on, project, cluster profiles), or None after saying what is missing."""
        from molforge.core.build import polymer as pm
        from molforge.core.remote.profile import list_profiles
        s, proj = self.state.molecule, self.state.project
        if s is None or proj is None:
            set_status(self.issue_count, "warning", "Open a project and build a molecule first.")
            return None
        profiles = [p for p in list_profiles() if p.scheduler in ("slurm", "pbs")]
        if not profiles:
            set_status(self.issue_count, "warning", "Add a cluster first (Jobs, Run on, Add Cluster).")
            return None
        return pm.qm_molecule(s), proj, profiles    # a chain sends its three-unit oligomer, never the chain

    def _qm_dialog(self, profiles, title: str, intro: str, ok_text: str):
        """The cluster, ORCA set-up, partition, cores, wall time and account of a QM job: (profile, Resources) or
        None when cancelled. The account is required: every job script names the allocation it charges (user
        2026-12-06, for exported bundles too)."""
        from molforge.core.remote import allocations
        from molforge.core.remote.scheduler import Resources
        d = QDialog(self)
        d.setWindowTitle(title)
        f = QFormLayout(d)
        f.addRow(label(intro, "secondary"))
        who = QComboBox()
        for p in profiles:
            who.addItem(p.label(), p.alias)
        setup = QLineEdit()
        setup.setPlaceholderText("export PATH=/path/to/orca:$PATH ; module load openmpi/...")
        setup.setToolTip("Shell lines that put ORCA (and the OpenMPI it was built with) on PATH inside a job, for "
                         "example 'module load orca', or 'export PATH=/path/to/orca:$PATH' and 'module load "
                         "openmpi/...'. Separate several with ' ; '. A line that is only ORCA's folder is turned into "
                         "the PATH and LD_LIBRARY_PATH exports.")
        part = QComboBox()
        cores = QSpinBox()
        cores.setRange(1, 256)
        cores.setValue(16)
        wall = QSpinBox()
        wall.setRange(10, 60 * 24 * 7)
        wall.setValue(240)
        wall.setSuffix(" min")
        account = QComboBox()
        account.setEditable(True)
        ledger = allocations.load()
        for name in dict.fromkeys([*ledger.get("allocations", {}), *(c["allocation"] for c in ledger.get("charges", []))]):
            account.addItem(name)
        account.setCurrentText("")
        account.lineEdit().setPlaceholderText("required: the allocation to charge")
        account.setToolTip("The allocation (Slurm account, PBS project) the job is charged to. The job script names "
                           "it; the projected SUs go into MolForge's ledger.")

        def fill(_i=0):
            p = profiles[who.currentIndex()]
            setup.setText(" ; ".join(p.qm_setup))
            part.clear()
            part.addItem("Cluster default", "")
            for q in p.partitions:
                part.addItem(q["name"], q["name"])

        who.currentIndexChanged.connect(fill)
        fill()
        for lab_, w in (("Cluster", who), ("ORCA set-up line", setup), ("Partition", part), ("Cores", cores),
                        ("Wall time", wall), ("Account", account)):
            w.setAccessibleName(lab_)
            f.addRow(lab_, w)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        ok = bb.addButton(ok_text, QDialogButtonBox.ButtonRole.AcceptRole)
        ok.setDefault(True)
        ok.setEnabled(False)
        account.editTextChanged.connect(lambda t: ok.setEnabled(bool(t.strip())))
        bb.accepted.connect(d.accept)
        bb.rejected.connect(d.reject)
        f.addRow(bb)
        if d.exec() != QDialog.DialogCode.Accepted:
            return None
        prof = profiles[who.currentIndex()]
        lines = [x.strip() for x in setup.text().split(" ; ") if x.strip()]
        if lines != prof.qm_setup:
            prof.qm_setup = lines
            prof.save()
        return prof, Resources(partition=part.currentData() or "", ntasks=cores.value(), walltime_min=wall.value(),
                               account=account.currentText().strip())

    def export_qm_bundle(self):
        """RESP's QM steps as a folder the user uploads and submits (MolForge does not connect)."""
        from molforge.core.ff import qmbundle
        t = self._qm_target()
        if t is None:
            return
        s, proj, profiles = t
        got = self._qm_dialog(profiles, "Export QM Job Bundle", "MolForge writes a folder with the job script and a "
                              "README with the exact commands. You upload and submit it yourself; MolForge does not "
                              "connect.", "Export")
        if got is None:
            return
        prof, res = got

        def done(b):
            set_status(self.issue_count, "ok", f"QM job bundle written to bundles/{b.id}. Follow its README.txt, "
                                               "then use Finish from QM Results.")
            self.status.emit(f"Exported QM bundle {b.id}")
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(b.folder)))

        self.tasks.start(lambda report, cancelled: qmbundle.export_qm(proj, s, prof, res, log=report),
                         f"Export QM bundle for {s.name}", lambda m: set_status(self.issue_count, "info", m), done,
                         lambda m: set_status(self.issue_count, "error", m.splitlines()[-1]))

    def submit_qm(self):
        """RESP's QM steps sent to the cluster as a project job (user 2026-12-03). The Jobs page follows it; when it
        is fetched, ``qm_fetched`` finishes the charges here (``finish_qm_job``)."""
        from molforge.core.ff import qmbundle
        t = self._qm_target()
        if t is None:
            return
        s, proj, profiles = t
        got = self._qm_dialog(profiles, "Submit QM to Cluster", f"MolForge runs the conformer search here, then "
                              f"sends RESP's HF/6-31G* steps for {s.name} to your cluster and submits them, charged to "
                              "the allocation you name. The Jobs page follows the job; when it is fetched, the ESP and "
                              "the RESP fit finish on this computer.", "Submit")
        if got is None:
            return
        prof, res = got
        if getattr(self, "_prompter", None) is None:
            from ..remote_ui import GuiPrompter
            self._prompter = GuiPrompter(self)      # created here, on the UI thread; the worker only calls it

        def work(report, cancelled):
            from ..remote_ui import shared_session
            sess = shared_session(prof, self._prompter, f"MolForge is submitting the QM steps for {s.name}.")
            return qmbundle.submit_qm(proj, s, prof, sess, res, log=report)

        def done(job):
            set_status(self.issue_count, "ok", f"QM job {job.id} submitted to {prof.alias} (account {res.account}). "
                                               "The Jobs page follows it; when it is fetched, the RESP charges "
                                               "finish here.")
            self.status.emit(f"Submitted QM job {job.id} to {prof.alias}")
            self.state.files_changed.emit()
            self.qm_submitted.emit(job.id)

        self.tasks.start(work, f"Submit QM for {s.name}", lambda m: set_status(self.issue_count, "info", m), done,
                         lambda m: set_status(self.issue_count, "error", m.splitlines()[-1]))

    def finish_qm_job(self, row: dict, dest: str) -> str:
        """A fetched QM job: finish RESP from it when it belongs to the molecule open now; else say what to do.
        Returns what was said (also shown on the page)."""
        from molforge.core.build import polymer as pm
        from molforge.core.ff import qmbundle
        from molforge.core.remote import jobs as rjobs
        qm = rjobs.qm_of(row) or {}
        jid, name = row["id"], qm.get("molecule", "a molecule")
        if row.get("status") != "completed":
            msg = (f"QM job {jid} for {name} ended {row.get('status')}: see results/{jid} (qm_error.txt and the "
                   "scheduler's output). No charges were changed.")
            set_status(self.issue_count, "error", msg)
            return msg
        s = self.state.molecule
        if not qmbundle.belongs_to(qm, pm.qm_molecule(s) if s is not None else None):
            msg = (f"QM job {jid} for {name} is fetched into results/{jid}. Open that molecule, then use Finish "
                   "from QM Results and choose that folder.")
            set_status(self.issue_count, "info", msg)
            return msg
        if self.plugin_id() not in ("gaff2", "gaff"):
            msg = (f"QM job {jid} is fetched into results/{jid}; RESP charges are for GAFF2 or GAFF. Choose one, "
                   "then use Finish from QM Results.")
            set_status(self.issue_count, "info", msg)
            return msg
        i = self.charge.findData("resp")
        if i >= 0:
            self.charge.setCurrentIndex(i)
        msg = f"QM job {jid} fetched: finishing the RESP charges of {s.name} from results/{jid}."
        set_status(self.issue_count, "info", msg)
        self.primary(qm_results=dest)
        return msg

    def import_qm_results(self):
        proj = self.state.project
        if self.state.molecule is None or proj is None:
            set_status(self.issue_count, "warning", "Open the project the QM bundle was exported from first.")
            return
        d = QFileDialog.getExistingDirectory(self, "The QM bundle folder you copied back from the cluster",
                                             str(proj.path("results")))
        if d:
            self.primary(qm_results=d)

    @staticmethod
    def _ff_record(s) -> dict:
        return (s.meta or {}).get("forcefield") or {}

    def _ready_text(self, s, res) -> str:
        ff = self._ff_record(s)
        pid = ff.get("plugin")
        if pid in (None, "gaff2", "gaff"):
            nf = len(s.meta.get("torsion_fits") or {})
            if nf:
                return (f"Ready · {nf} term{'s' * (nf != 1)} from the project's accepted fits (structures/fits/); "
                        "everything else from gaff2.dat with a line reference")
            return "Ready · every parameter from gaff2.dat with a line reference"
        if pid == "potential":
            return f"Ready · {ff.get('name')} for every element ({ff.get('licence', 'licence not stated')})"
        zero = len(s.meta.get("class2_cross_terms_zero_by_design") or [])
        extra = f"; {zero} cross terms zero by INTERFACE FF's design, labelled" if zero else ""
        return f"Ready · every parameter from {ff.get('file', ff.get('name'))} with a line reference{extra}"

    def refresh(self):
        s, res = self.state.molecule, self.state.typing
        self.atoms.setRowCount(0)
        for t in self.type_tables.values():
            t.setRowCount(0)
        self.issues.clear()
        self.fix_btn.setVisible(False)
        if s is None:
            return
        typed = "gaff_type" in s.atoms
        self.atoms.setRowCount(s.n_atoms)
        names = s.atoms.get("name")
        for i in range(s.n_atoms):
            vals = [str(i + 1), names[i] if names is not None else "", s.symbols()[i],
                    s.atoms["gaff_type"][i] if typed else "—",
                    f"{s.atoms['charge'][i]:+.4f}" if "charge" in s.atoms else "—"]
            for k, val in enumerate(vals):
                it = QTableWidgetItem(val)
                if k in (0, 4):
                    it.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                self.atoms.setItem(i, k, it)
        if res and self._ff_record(s).get("plugin") not in (None, self.plugin_id()) and not self._restoring_choice:
            self._restoring_choice = True                # show the force field the structure has
            self.select(self._ff_record(s)["plugin"])
            self._restoring_choice = False
        if not res:
            set_status(self.issue_count, "", "Not assigned yet.")
            self.summary.setText(f"{s.name}: {s.n_atoms} atoms. Choose options and press Assign Force Field.")
            return
        for kind, t in self.type_tables.items():
            rows = s.types[kind]
            t.setRowCount(len(rows))
            for i, r in enumerate(rows):
                prov = r.provenance.comment() if r.provenance else "—"
                vals = [str(i + 1), r.label, r.style, " ".join(f"{p:.6g}" if isinstance(p, float) else str(p) for p in r.params), prov]
                for k, val in enumerate(vals):
                    it = QTableWidgetItem(val)
                    if r.provenance and r.provenance.analog:
                        eq = r.provenance.tier == "equivalent"
                        it.setForeground(self.theme.color("info" if eq else "warning"))
                        policy = "accepted by default" if eq else "opt-in"
                        if not eq and (r.provenance.penalty or 0) > REFIT_PENALTY:
                            policy += "; QM torsion refit recommended"
                        it.setToolTip(f"{r.provenance.tier.upper()} parameter ({policy}, penalty {r.provenance.penalty}): "
                                      + (r.provenance.note or ""))
                    t.setItem(i, k, it)
            t.resizeColumnsToContents()
        errs = [i for i in res.issues if i.severity == "error"]
        warns = [i for i in res.issues if i.severity == "warning"]
        for iss in res.issues:
            it = QListWidgetItem(f"{SEV_WORD[iss.severity]}: {iss.message}" + (f"\n{iss.where}" if iss.where else ""))
            it.setForeground(self.theme.color({"error": "danger", "warning": "warning", "info": "info"}[iss.severity]))
            self.issues.addItem(it)
        if errs:
            hint = (" Press Apply Suggested Opt-in and Reassign to accept them (labelled in every file)."
                    if all(i.fix for i in errs) else "")
            set_status(self.issue_count, "error",
                       f"{len(errs)} errors · {len(warns)} warnings — not ready to simulate.{hint}")
            self.fix_btn.setVisible(any(i.fix for i in errs))
        elif warns:
            refit = f" ({len(res.refit_terms)} with penalty > 50: refit recommended)" if res.refit_terms else ""
            na, ne = len(res.analog_terms), len(res.equivalent_terms)
            set_status(self.issue_count, "warning", f"Ready · {na} analog term{'s' * (na != 1)}{refit} and "
                                                    f"{ne} equivalent-type term{'s' * (ne != 1)}, labelled in the files")
        elif res.equivalent_terms and self._ff_record(s).get("plugin") in (None, "gaff2", "gaff"):
            ne = len(res.equivalent_terms)
            set_status(self.issue_count, "ok", f"Ready · {ne} equivalent-type substitution{'s' * (ne != 1)} "
                                               "(penalty 0, labelled); everything else direct from gaff2.dat")
        else:
            set_status(self.issue_count, "ok", self._ready_text(s, res))
        q = s.meta.get("charges", {})
        if errs and not q:
            self.summary.setText(f"{s.summary()}\nCharges: not computed; they are computed once the errors are "
                                 "resolved, so no charge calculation waits on them.")
        else:
            self.summary.setText(f"{s.summary()}\nCharges: {q.get('method', '—')}. {q.get('note', '')}")
