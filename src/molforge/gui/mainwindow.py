"""Main window shell (design-system v0.2 §2–§3): rail, toolbar with one prominent action, Activity,
thermodynamic path, full menu bar, command palette, bottom panel, ambient status bar."""
from __future__ import annotations

from pathlib import Path

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QFileDialog,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMainWindow,
    QMenu,
    QMessageBox,
    QPlainTextEdit,
    QSplitter,
    QStackedWidget,
    QStatusBar,
    QTabWidget,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from molforge.core import session, tools
from molforge.core.project import Project

from .state import AppState
from .tasks import TaskCenter
from .views.analyze import AnalyzeView
from .views.build import BuildView
from .views.code import CodeView
from .views.forcefield import ForceFieldView
from .views.jobs import JobsView
from .views.protocol import ProtocolView
from .widgets.common import button, label
from .widgets.pathstrip import ThermoPathStrip

# Text-only rail until the Lucide icon set (ISC) is bundled; unicode glyphs rendered inconsistently.
BOTTOM_MIN_HEIGHT = 72         # px: the tab bar and a few terminal rows; never 0 (a 0 px web view, see below)
MODULES = [("Build", ""), ("Force Field", ""), ("Protocol", ""), ("Jobs", ""), ("Analyze", ""), ("Code", "")]


def _show_folder(folder: Path) -> None:
    import os
    if hasattr(os, "startfile"):
        os.startfile(folder)


def _lammps_label(lmp) -> str:
    """The status bar's LAMMPS: its version if ``lmp -h`` was already read this session, else the install folder's
    name (the Windows installer names it after the version); never a subprocess on the UI thread. (Until 2026-11-28
    this said "LAMMPS 29Aug2024 (GPU OpenCL)" whatever LAMMPS was found.)"""
    if not lmp.ok:
        return "LAMMPS not found"
    from molforge.core.engine import lammps as eng
    ver = eng._VERSIONS.get(str(lmp.path), "")
    if ver:
        return f"LAMMPS {ver}"
    folder = Path(lmp.path).parent.parent.name
    return folder if folder.upper().startswith("LAMMPS") else f"LAMMPS ({Path(lmp.path).name})"


class CommandPalette(QDialog):
    """Ctrl/⌘+K: fuzzy search over every registered QAction (the same ones as the menu bar)."""

    def __init__(self, parent, actions: list[QAction]):
        super().__init__(parent)
        self.setWindowTitle("Command Palette")
        self.setModal(True)
        self.resize(560, 380)
        v = QVBoxLayout(self)
        self.q = QLineEdit()
        self.q.setPlaceholderText("Type a command…")
        self.list = QListWidget()
        v.addWidget(self.q)
        v.addWidget(self.list)
        self.actions = [a for a in actions if a.text()]
        self.q.textChanged.connect(self.filter)
        self.q.returnPressed.connect(self.run)
        self.list.itemActivated.connect(lambda *_: self.run())
        self.filter("")

    def filter(self, text):
        self.list.clear()
        t = text.lower()
        for a in self.actions:
            name = a.text().replace("&", "")
            if all(ch in name.lower() for ch in t.split()):
                it = QListWidgetItem(name + (f"    {a.shortcut().toString()}" if not a.shortcut().isEmpty() else ""))
                it.setData(Qt.ItemDataRole.UserRole, a)
                it.setFlags(it.flags() if a.isEnabled() else it.flags() & ~Qt.ItemFlag.ItemIsEnabled)
                self.list.addItem(it)
        self.list.setCurrentRow(0)

    def run(self):
        it = self.list.currentItem()
        if it:
            a = it.data(Qt.ItemDataRole.UserRole)
            self.accept()
            if a.isEnabled():
                a.trigger()


class MainWindow(QMainWindow):
    def __init__(self, theme):
        super().__init__()
        self.theme = theme
        self.state = AppState()
        self.tasks = TaskCenter()
        self.actions_registry: list[QAction] = []
        self.resize(1440, 900)
        self.setMinimumSize(960, 640)
        self._inspector_visible = True

        central = QWidget()
        central.setObjectName("Canvas")
        outer = QHBoxLayout(central)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)
        # module rail
        self.rail = QFrame()
        self.rail.setObjectName("Sidebar")
        self.rail.setFixedWidth(76)
        rv = QVBoxLayout(self.rail)
        rv.setContentsMargins(0, 10, 0, 10)
        self.rail_buttons = []
        for i, (name, glyph) in enumerate(MODULES):
            b = QToolButton()
            b.setObjectName("RailButton")
            b.setText(name.replace(" ", "\n"))
            b.setMinimumHeight(52)
            b.setCheckable(True)
            b.setAutoExclusive(True)
            b.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
            b.setFixedWidth(68)
            b.setToolTip(f"{name} (Ctrl+{i + 1})")
            b.setAccessibleName(name)
            b.clicked.connect(lambda _=False, k=i: self.set_module(k))
            rv.addWidget(b)
            self.rail_buttons.append(b)
        rv.addStretch(1)
        outer.addWidget(self.rail)

        # right side: toolbar, path strip, stack, bottom panel
        right = QWidget()
        rlay = QVBoxLayout(right)
        rlay.setContentsMargins(0, 0, 0, 0)
        rlay.setSpacing(0)
        tb = QFrame()
        tb.setObjectName("Toolbar")
        th = QHBoxLayout(tb)
        th.setContentsMargins(16, 8, 16, 8)
        self.title_lab = QLabel("No project")
        self.title_lab.setObjectName("WindowTitle")
        self.sub_lab = QLabel("")
        self.sub_lab.setObjectName("Subtitle")
        th.addWidget(self.title_lab)
        th.addSpacing(10)
        th.addWidget(self.sub_lab)
        th.addStretch(1)
        self.search = QLineEdit()
        self.search.setPlaceholderText("Search commands…  Ctrl+K")
        self.search.setMinimumWidth(260)
        self.search.setMaximumWidth(360)
        self.search.setAccessibleName("Search commands")
        self.search.mousePressEvent = lambda e: self.palette()
        self.search.setReadOnly(True)
        th.addWidget(self.search)
        th.addStretch(1)
        self.activity = QToolButton()
        self.activity.setText("◔ 0 tasks")
        self.activity.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.activity.setAccessibleName("Activity")
        self.activity_menu = QMenu(self)
        self.activity.setMenu(self.activity_menu)
        th.addWidget(self.activity)
        th.addSpacing(8)
        self.primary_btn = button("", "prominent")
        self.primary_btn.clicked.connect(self.run_primary)
        th.addWidget(self.primary_btn)
        rlay.addWidget(tb)
        self.path = ThermoPathStrip(theme)
        rlay.addWidget(self.path)

        vsplit = QSplitter(Qt.Orientation.Vertical)
        self.stack = QStackedWidget()
        args = (self.state, self.tasks, theme)
        self.views = [BuildView(*args), ForceFieldView(*args), ProtocolView(*args), JobsView(*args),
                      AnalyzeView(*args), CodeView(*args)]
        self.views[0].ff_view = self.views[1]           # new species in a box default to its force-field settings
        for v in self.views:
            self.stack.addWidget(v)
        vsplit.addWidget(self.stack)
        self.bottom = QTabWidget()
        self.applog = QPlainTextEdit()
        self.applog.setReadOnly(True)
        self.applog.setFont(theme.mono_font())
        self.bottom.addTab(self.applog, "Log")
        from .terminal import TerminalPane
        self.terminals = TerminalPane(self.tasks, theme, local_cwd=lambda: (
            self.state.project.root if self.state.project else None))
        self.bottom.addTab(self.terminals, "Terminal")
        vsplit.addWidget(self.bottom)
        # the panel cannot be dragged to nothing: a terminal's web view squeezed to 0 px crashed Chromium on macOS
        # (CI, 2026-11-28). View › Hide Bottom Panel (Ctrl+J) hides it instead.
        self.bottom.setMinimumHeight(BOTTOM_MIN_HEIGHT)
        vsplit.setCollapsible(1, False)
        vsplit.setSizes([700, 150])
        self.vsplit = vsplit
        self._terminal_max = False
        rlay.addWidget(vsplit, 1)
        outer.addWidget(right, 1)
        self.setCentralWidget(central)

        sb = QStatusBar()
        self.setStatusBar(sb)
        self.ambient = QLabel()
        sb.addPermanentWidget(self.ambient)
        for v in self.views:
            v.status.connect(self._log)
            v.status.connect(lambda *_: self._update_primary())

        self._build_menus()
        # wiring
        self.tasks.changed.connect(self._activity_changed)
        self.state.protocol_changed.connect(lambda: self.path.set_protocol(self.state.protocol))
        self.path.stage_clicked.connect(self._path_clicked)
        self.views[3].thermo.connect(self._live_marker)
        self.views[3].primary_changed.connect(self._update_primary)
        self.views[3].add_cluster_requested.connect(self.add_cluster)
        self.views[3].terminal_requested.connect(lambda p, cwd: self.open_terminal(p, cwd))
        self.views[3].cloned.connect(lambda _n: (self.views[2]._load_protocol(self.state.protocol),
                                                  self.set_module(2)))
        self.terminals.add_cluster_requested.connect(self.add_cluster)
        self.terminals.maximize_requested.connect(self.toggle_terminal_max)
        self.tasks.progressed.connect(self._activity_changed)
        self.views[3].job_finished.connect(lambda job: self.set_module(4))
        # RESP's QM steps sent from the Force Field page: the Jobs page follows them, the Force Field page finishes
        self.views[1].qm_submitted.connect(lambda _jid: self.views[3].refresh_table())
        self.views[3].qm_fetched.connect(lambda row, dest: (self.set_module(1), self.views[1].finish_qm_job(row, dest)))
        for sig in (self.state.molecule_changed, self.state.typing_changed, self.state.box_changed,
                    self.state.protocol_changed, self.state.files_changed, self.state.job_changed):
            sig.connect(self._update_primary)
        self.state.project_changed.connect(self._project_changed)
        self.state.saved.connect(lambda m: self.statusBar().showMessage(m, 2000))
        self.state.files_changed.connect(self._ambient)      # git branch appears after the first commit
        self.state.job_changed.connect(self._ambient)
        self.set_module(0)
        self._ambient()
        from PySide6.QtCore import QTimer
        QTimer.singleShot(0, self.ask_new_plugins)     # after the window shows; never blocks start-up
        QTimer.singleShot(0, self._first_run_tools)

    # ---- the Python console (Phase 5.2)
    def python_console(self):
        """Window › Python Console: IPython in this process, sharing the window's objects (gui/console.py).
        Started on first use: loading IPython takes a few seconds."""
        c = getattr(self, "console", None)
        if c is None:
            self.statusBar().showMessage("Starting the Python console…")
            QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
            try:
                from .console import ConsoleWindow
                c = self.console = ConsoleWindow(self)
            finally:
                QApplication.restoreOverrideCursor()
                self.statusBar().clearMessage()
        c.show()
        c.raise_()
        c.activateWindow()
        return c

    # ---- QM hand-off (Phase 5.3)
    def export_molecule_to_qm(self, accept: bool | None = None, configure=None):
        s = self.state.molecule
        if s is None or not s.n_atoms:
            self._log("Export to QM: build or open a molecule first")
            return None
        q = int(s.atoms["formal_charge"].sum()) if "formal_charge" in s.atoms else 0
        return self.export_to_qm(s, s.name, q, "the current molecule", {"what": f"molecule {s.name}"}, accept,
                                 configure)

    def export_box_region_to_qm(self, accept: bool | None = None, centre=None, radius: float | None = None,
                                configure=None):
        """A region of the box (a cured network, say) around chosen atoms."""
        from .views.qm import RegionDialog
        box = self.state.box
        if box is None:
            self._log("Export Box Region to QM: pack or open a box first")
            return None
        d = RegionDialog(box, centre, self, "the box")
        if radius is not None:
            d.radius.setValue(radius)
            d.update_preview()
        if accept is None and d.exec() != QDialog.DialogCode.Accepted:
            return d
        if d.region is None:
            return d
        r = d.region
        return self.export_to_qm(r.system, f"{box.name}_region", r.charge, r.summary(),
                                 {"what": f"region of the box around atoms {', '.join(str(i + 1) for i in r.centre)}, "
                                          f"{d.radius.value():g} Å", **r.system.meta["region"]}, accept, configure)

    def export_frame_region_to_qm(self, accept: bool | None = None, radius: float | None = None, configure=None):
        """A region of the Analyze page's current frame, centred on the selected atoms (a Select modifier)."""
        from molforge.core.qm.region import RegionError, system_from_frame

        from .views.qm import RegionDialog
        A = self.views[4]
        if A.pipeline is None:
            self._log("Export Region to QM: open a job on Analyze first")
            return None
        try:
            fr = A.pipeline.frame(A.frame_index)
            s = system_from_frame(fr, f"frame{A.frame_index + 1}")
        except (RegionError, Exception) as e:
            self._log(f"Export Region to QM: {e}")
            return None
        sel = list(np.flatnonzero(fr.selection())) if "selection" in fr.particles else []
        d = RegionDialog(s, sel[:8], self, f"frame {A.frame_index + 1}")
        if radius is not None:
            d.radius.setValue(radius)
            d.update_preview()
        if accept is None and d.exec() != QDialog.DialogCode.Accepted:
            return d
        if d.region is None:
            return d
        r = d.region
        what = f"region of frame {A.frame_index + 1} of {A.job_dir.name if A.job_dir else 'the trajectory'}"
        return self.export_to_qm(r.system, f"frame{A.frame_index + 1}_region", r.charge, r.summary(),
                                 {"what": what, **r.system.meta["region"]}, accept, configure)

    def export_to_qm(self, system, name: str, charge: int, what: str, origin: dict, accept: bool | None = None,
                     configure=None):
        """The Export to QM dialog for ``system``; runs here or writes a bundle. Scripted use: ``configure(d)`` sets
        the dialog up, then ``accept`` True runs it and False leaves it."""
        from molforge.core.qm import orca as qo

        from .views.qm import ExportQMDialog
        d = ExportQMDialog(system, name, charge, self, what)
        self.qm_dialog = d
        if configure is not None:
            configure(d)
            d._refresh()
        if accept is False or (accept is None and d.exec() != QDialog.DialogCode.Accepted):
            return d
        if not d.go.isEnabled():
            return d
        job, target, proj = d.job(), d.target(), self.state.project
        syms, xyz = system.symbols(), np.array(system.positions)
        if target["where"] == "here":
            import time as _t
            base = proj.path("qm", "runs") if proj is not None else Path.home() / ".molforge" / "qm_runs"
            wd = base / f"{name}-{job.kind}-{_t.strftime('%Y%m%d-%H%M%S')}"

            def work(report, cancelled):
                report(f"ORCA: {job.describe()}")
                return qo.run_here(job, syms, xyz, wd, name)

            def done(res):
                if proj is not None:
                    res.save(qo.results_dir(proj) / f"{wd.name}.json")
                self._log(f"QM: {res.summary().splitlines()[1]}")
                self.show_qm_result(res)
            self.tasks.start(work, f"QM {job.kind} {name}", on_done=done,
                             on_error=lambda m: self._log("QM failed: " + m.splitlines()[0]))
            return d
        if proj is None:
            self._log("Export to QM: open a project first (the bundle goes into its bundles folder)")
            return d

        def wbundle(report, cancelled):
            return qo.export_bundle(proj, job, syms, xyz, name, target["profile"], target["resources"], origin,
                                    log=report)

        def bdone(b):
            self._log(f"QM bundle {b['id']} written: {b['estimate']}. Follow its README.txt.")
            self.last_qm_bundle = b
        self.tasks.start(wbundle, f"QM bundle {name}", on_done=bdone,
                         on_error=lambda m: self._log("QM bundle: " + m.splitlines()[-1]))
        return d

    # ---- MACE fine-tuning (Phase 5.4)
    def label_box_regions(self, n: int | None = None, radius: float = 4.0, accept: bool | None = None,
                          configure=None):
        """Cut ``n`` neutral regions around random atoms of the box and label each with an energy and forces."""
        from PySide6.QtWidgets import QInputDialog

        from molforge.core.qm import labelling, sample_worker

        from .views.qm import ExportQMDialog
        from .widgets.common import run_waiting
        box, proj = self.state.box, self.state.project
        if box is None or proj is None:
            self._log("Sample and Label Box Regions: open a project with a box first")
            return None
        if n is None:
            n, ok = QInputDialog.getInt(self, "Sample and Label Box Regions",
                                        "How many regions (neutral, about 4 Å around a random C, N, O or S atom)?",
                                        50, 1, 5000)
            if not ok:
                return None
        try:
            regs = run_waiting(self, f"Cutting {n} regions out of the box…",
                               lambda: sample_worker.sample(box, n, radius))
        except (labelling.QMJobError, labelling.RegionError) as e:
            self._log(f"Sample and Label Box Regions: {e}")
            return None
        if not regs:
            self._log("Sample and Label Box Regions: no neutral region could be cut")
            return None
        sizes = [r.n_atoms for r in regs]
        d = ExportQMDialog(regs[0], f"{box.name}_samples", 0, self,
                           f"{len(regs)} regions of {min(sizes)}-{max(sizes)} atoms around random atoms of the box",
                           several=len(regs))
        self.qm_dialog = d
        if configure is not None:
            configure(d)
            d._refresh()
        if accept is False or (accept is None and d.exec() != QDialog.DialogCode.Accepted):
            return d
        job, target = d.job(), d.target()
        if target["where"] == "here":
            import time as _t
            tag = f"labels-{_t.strftime('%Y%m%d-%H%M%S')}"

            def work(report, cancelled):
                res = labelling.run_here(regs, job, proj.path("qm", "runs", tag), log=report, cancelled=cancelled)
                for k, r in enumerate(res):
                    r.save(proj.path("qm", tag, f"s{k:03d}.json"))
                return res

            def done(res):
                self.last_labels = res
                self._log(f"QM labels: {len(res)} structures in qm/{tag}; Force Field › Fine-Tune MACE Model… uses them")
            self.tasks.start(work, f"QM labels ({len(regs)})", on_done=done,
                             on_error=lambda m: self._log("QM labels failed: " + m.splitlines()[0]))
            return d

        def wb(report, cancelled):
            return labelling.export_bundle(proj, regs, job, target["profile"], target["resources"], box.name,
                                           log=report)

        def bdone(b):
            self.last_qm_bundle = b
            self._log(f"Labelling bundle {b['id']} written: {b['estimate']}. Follow its README.txt.")
        self.tasks.start(wb, "QM labelling bundle", on_done=bdone,
                         on_error=lambda m: self._log("Labelling bundle: " + m.splitlines()[-1]))
        return d

    def finetune_model(self, accept: bool | None = None, configure=None):
        """Force Field › Fine-Tune MACE Model…: training set from the project's QM results, then the bundle."""
        from .views.finetune import FineTuneDialog
        if self.state.project is None:
            self._log("Fine-Tune MACE Model: open a project first")
            return None
        d = FineTuneDialog(self.state.project, self)
        self.finetune_dialog = d
        if configure is not None:
            configure(d)
            d._refresh()
        if accept is False or (accept is None and d.exec() != QDialog.DialogCode.Accepted):
            return d
        if not d.go.isEnabled():
            return d

        def bdone(b):
            self.last_finetune_bundle = b
            self._log(f"Fine-tune bundle {b['id']} written: {b['estimate']}. Follow its README.txt.")
        self.tasks.start(lambda report, cancelled: d.write(log=report), "MACE fine-tune bundle", on_done=bdone,
                         on_error=lambda m: self._log("Fine-tune bundle: " + m.splitlines()[-1]))
        return d

    def import_finetune(self, bid: str | None = None, device: str = "cuda"):
        """Force Field › Import Fine-Tuned Model…: a fine-tune bundle copied back into results/."""
        from PySide6.QtWidgets import QInputDialog

        from molforge.core.potentials import finetune as ft

        from .views.finetune import FineTuneImportDialog
        proj = self.state.project
        if proj is None:
            self._log("Import Fine-Tuned Model: open the project the bundle came from")
            return None
        if bid is None:
            ids = sorted(p.name for p in proj.path("bundles").glob("ft-*") if p.is_dir())
            if not ids:
                self._log("Import Fine-Tuned Model: the project has no fine-tune bundle")
                return None
            bid, ok = QInputDialog.getItem(self, "Import Fine-Tuned Model", "Bundle (copied back into results/)", ids,
                                           len(ids) - 1, False)
            if not ok:
                return None

        def done(out):
            d = FineTuneImportDialog(out, self)
            self.finetune_import_dialog = d
            d.open()
        self.tasks.start(lambda report, cancelled: ft.import_bundle(proj, bid, device=device, log=report),
                         f"Import fine-tune {bid}", on_done=done,
                         on_error=lambda m: self._log("Import fine-tune: " + m.splitlines()[-1]))
        return bid

    def show_qm_result(self, res, modal: bool = False):
        from .views.qm import QMResultDialog

        def open_mol(r):
            self.state.set_molecule(r.system(Path(r.path).stem.split(".")[0]))
            self.set_module(0)
        d = QMResultDialog(res, self, open_mol)
        self.qm_result_dialog = d
        d.exec() if modal else d.open()
        return d

    def import_qm_result(self, path: str | None = None):
        """File › Import QM Result…: an ORCA output, Gaussian log or formatted checkpoint, or a QM bundle copied back
        into results/ (pick its job.out)."""
        from molforge.core.qm import orca as qo
        if path is None:
            path, _ = QFileDialog.getOpenFileName(self, "Import QM Result", str(self.state.project.path("results"))
                                                  if self.state.project else "",
                                                  "QM output (*.out *.log *.fchk *.fch *.gz);;All files (*)")
        if not path:
            return None
        p, proj = Path(path), self.state.project
        try:
            bid = p.parent.name
            if proj is not None and p.name == "job.out" and (proj.root / "bundles" / bid / "plan.json").exists():
                res = qo.import_bundle(proj, bid)
            else:
                res = qo.import_file(proj, p)
        except Exception as e:
            self._log(f"Import QM Result: {e}")
            return None
        return self.show_qm_result(res)

    # ---- external programs (Phase 5.5)
    def tools_setup(self):
        from .views.toolsetup import ToolsSetupDialog
        d = ToolsSetupDialog(self.tasks, self)
        self.tools_dialog = d
        d.open()
        return d

    def _first_run_tools(self):
        """The installed app opens Tools Setup while a program it needs is missing (a source checkout does not)."""
        from molforge.core import tools, toolsetup
        if tools.frozen() and toolsetup.missing_essentials():
            self.tools_setup()

    # ---- plugins (ADR-0027)
    def plugins_dialog(self):
        from .views.plugins import PluginsDialog
        d = PluginsDialog(self)
        d.changed.connect(self.plugins_changed)
        d.open()
        return d

    def ask_new_plugins(self):
        """Plugins found that the user has not decided on (new, or changed since enabled): ask, ticking none."""
        from molforge.core import plugins as pl
        try:
            pending = pl.pending()
        except Exception as e:                         # plugin discovery must never stop MolForge
            self._log(f"Plugins: {e}")
            return None
        if not pending:
            return None
        from .views.plugins import NewPluginsDialog
        d = NewPluginsDialog(pending, self)
        d.changed.connect(self.plugins_changed)
        d.open()
        self.new_plugins_dialog = d
        return d

    def plugins_changed(self):
        """A plugin was enabled or disabled: what lists plugins' stages and schedulers looks again."""
        from molforge.core import plugins as pl
        self.views[2].refresh_plugin_stages()
        n = sum(1 for s in pl.sources() if s.status == "enabled")
        self._log(f"Plugins: {n} enabled")

    def _fill_modifier_menu(self, add: QMenu):
        from molforge.core.analysis.pipeline import MODIFIERS

        from .views.analyze import modifier_groups
        add.clear()
        for g in modifier_groups():
            sub = add.addMenu(g.replace("&", "&&"))      # a literal &, not a shortcut
            for name, cls in sorted(MODIFIERS.items(), key=lambda kv: kv[1].title):
                if getattr(cls, "group", "General") == g:
                    self._act(sub, f"{cls.title}", lambda n=name: (self.set_module(4), self.views[4].add_modifier(n)))

    # ---- menus / actions (one registry feeds menu bar, palette and shortcuts)
    def _penalty_audit(self):
        from .fit_ui import PenaltyAuditDialog
        PenaltyAuditDialog(self, self.state, self.tasks).exec()

    def _act(self, menu: QMenu, text: str, slot, shortcut=None, role=None) -> QAction:
        a = QAction(text, self)
        if shortcut is not None:
            a.setShortcut(shortcut if isinstance(shortcut, QKeySequence) else QKeySequence(shortcut))
        if role is not None:
            a.setMenuRole(role)
        # Qt's triggered(bool) hands False to a slot's first optional argument: every Property Modules command asked for
        # "module False", and Export to QM read accept=False and did nothing (2026-12-26). A command takes no argument.
        a.triggered.connect(lambda _checked=False: slot())
        menu.addAction(a)
        self.actions_registry.append(a)
        return a

    def _build_menus(self):
        mb = self.menuBar()
        f = mb.addMenu("&File")
        self._act(f, "New Project…", self.new_project, QKeySequence.StandardKey.New)
        self._act(f, "Open Project…", self.open_project, QKeySequence.StandardKey.Open)
        self._act(f, "Import Structure…", lambda: (self.set_module(0), self.views[0].import_file()), "Ctrl+I")
        self._act(f, "Import QM Result…", self.import_qm_result)
        self._act(f, "Save File", lambda: self.views[5].primary(), QKeySequence.StandardKey.Save)
        f.addSeparator()
        self._act(f, "Reveal Project Folder", self.reveal)
        self._act(f, "Export Citations…", lambda: self.export_citations())
        f.addSeparator()
        self._act(f, "Quit", self.close, QKeySequence.StandardKey.Quit, QAction.MenuRole.QuitRole)
        e = mb.addMenu("&Edit")
        self._act(e, "Undo", self.undo, QKeySequence.StandardKey.Undo)
        self._act(e, "Redo", self.redo, QKeySequence.StandardKey.Redo)
        e.addSeparator()
        self._act(e, "Settings…", self.settings, QKeySequence.StandardKey.Preferences, QAction.MenuRole.PreferencesRole)
        v = mb.addMenu("&View")
        self.hide_sidebar = self._act(v, "Hide Sidebar", self.toggle_sidebar, "Ctrl+Alt+S")
        self.hide_bottom = self._act(v, "Hide Bottom Panel", self.toggle_bottom, "Ctrl+J")
        self.hide_path = self._act(v, "Hide Thermodynamic Path", self.toggle_path)
        self.hide_insp = self._act(v, "Hide Inspector", self.toggle_inspector, "Ctrl+Alt+I")
        v.addSeparator()
        self._act(v, "Zoom In", lambda: self.theme.set_zoom(self.theme.zoom + 0.1), QKeySequence.StandardKey.ZoomIn)
        self._act(v, "Zoom Out", lambda: self.theme.set_zoom(self.theme.zoom - 0.1), QKeySequence.StandardKey.ZoomOut)
        self._act(v, "Actual Size", lambda: self.theme.set_zoom(1.0), "Ctrl+0")
        v.addSeparator()
        for i, (name, _) in enumerate(MODULES):
            self._act(v, f"Show {name}", lambda _=False, k=i: self.set_module(k), f"Ctrl+{i + 1}")
        self._act(v, "Command Palette…", self.palette, "Ctrl+K")
        b = mb.addMenu("&Build")
        self._act(b, "Build Molecule from SMILES", lambda: (self.set_module(0), self.views[0].build()))
        self._act(b, "New Drawing", lambda: (self.set_module(0), self.views[0].new_drawing()))
        self._act(b, "2D Sketcher…", lambda: (self.set_module(0), self.views[0].sketch()))
        self._act(b, "Add Hydrogens", lambda: (self.set_module(0), self.views[0].add_hydrogens()))
        self._act(b, "Clean Up Geometry", lambda: (self.set_module(0), self.views[0].clean_up()))
        self._act(b, "Optimize Geometry", lambda: (self.set_module(0), self.views[0].optimize()))
        self._act(b, "Pack Box…", lambda: (self.set_module(0), self.views[0].pack_box()))
        b.addSeparator()
        self._act(b, "Import Typed Structure (.car/.mdf)…", lambda: (self.set_module(0), self.views[0].import_typed()))
        self._act(b, "Import LigParGen Output…", lambda: (self.set_module(0), self.views[0].import_ligpargen()))
        self._act(b, "Crystal…", lambda: (self.set_module(0), self.views[0].open_crystal()))
        self._act(b, "Cleave Surface…", lambda: (self.set_module(0), self.views[0].cleave_surface()))
        self._act(b, "Powder Pattern of a Crystal…", self.powder_pattern)
        self._act(b, "Stack Layers…", lambda: (self.set_module(0), self.views[0].stack_layers()))
        self._act(b, "Copolymer…", lambda: (self.set_module(0), self.views[0].new_copolymer()))
        self._act(b, "Mesoscale (Coarse-Graining)…", self.mesoscale)
        self._act(b, "Carbon Nanostructure…", lambda: (self.set_module(0), self.views[0].carbon_nanostructure()))
        self._act(b, "INTERFACE FF Model…", lambda: (self.set_module(0), self.views[0].open_iff_model()))
        self._act(b, "Build Interface…", lambda: (self.set_module(0), self.views[0].build_interface()))
        self._act(b, "Use Structure as Box", lambda: (self.set_module(0), self.views[0].use_as_box()))
        b.addSeparator()
        self._act(b, "Export to QM…", self.export_molecule_to_qm)
        self._act(b, "Export Box Region to QM…", self.export_box_region_to_qm)
        self._act(b, "Sample and Label Box Regions…", self.label_box_regions)
        ff = mb.addMenu("Force &Field")
        self._act(ff, "Assign Force Field", lambda: (self.set_module(1), self.views[1].primary()))
        self._act(ff, "Allow Analog Parameters", lambda: (self.set_module(1), self.views[1].allow.setChecked(True)))
        ff.addSeparator()
        self._act(ff, "Submit QM to Cluster…", lambda: (self.set_module(1), self.views[1].submit_qm()))
        self._act(ff, "Export QM Job Bundle…", lambda: (self.set_module(1), self.views[1].export_qm_bundle()))
        self._act(ff, "Finish from QM Results…", lambda: (self.set_module(1), self.views[1].import_qm_results()))
        ff.addSeparator()
        self._act(ff, "Install Force Field Data…", lambda: (self.set_module(1), self.views[1].install_forcefield()))
        self._act(ff, "Potential Manager…", lambda: (self.set_module(1), self.views[1].potential_manager()))
        self._act(ff, "Penalty Audit…", self._penalty_audit)
        ff.addSeparator()
        self._act(ff, "Fine-Tune MACE Model…", self.finetune_model)
        self._act(ff, "Import Fine-Tuned Model…", self.import_finetune)
        p = mb.addMenu("&Protocol")
        self._act(p, "Create Density Protocol", lambda: (self.set_module(2), self.views[2].create_protocol()))
        self._act(p, "Add Minimize Stage", lambda: self.views[2].add_stage("minimize"))
        self._act(p, "Add NVT Stage", lambda: self.views[2].add_stage("nvt"))
        self._act(p, "Add NPT Stage", lambda: self.views[2].add_stage("npt"))
        self._act(p, "Add NVE Stage", lambda: self.views[2].add_stage("nve"))
        self._act(p, "Validate (Dry Run)", lambda: (self.set_module(2), self.views[2].validate()))
        self._act(p, "Show Code", lambda: self.set_module(5), "Ctrl+E")
        r = mb.addMenu("&Run")
        self._act(r, "Run Locally", lambda: (self.set_module(3), self.views[3].primary()))
        self._act(r, "Cancel Job", lambda: self.views[3].cancel())
        self._act(r, "Run with ML Potential Here (ASE)…", lambda: (self.set_module(1), self.views[1].run_potential_here()))
        r.addSeparator()
        self._act(r, "Submit to Cluster", self.submit_to_cluster, "Ctrl+Shift+Return")
        self._act(r, "Refresh Cluster Jobs", lambda: (self.set_module(3), self.views[3].check_cluster_jobs(
            reason="Refreshing your cluster jobs.")), "Ctrl+R")
        self._act(r, "Fetch Results", lambda: (self.set_module(3), self.views[3].fetch_selected()))
        self._act(r, "Fetch Finished Jobs", lambda: (self.set_module(3), self.views[3].fetch_finished()))
        self._act(r, "New Terminal…", self.new_terminal, "Ctrl+Shift+T")
        self._act(r, "New Terminal on This PC", lambda: self.open_local_terminal(), "Ctrl+Alt+T")
        self.max_term_act = self._act(r, "Maximize Terminal", self.toggle_terminal_max, "Ctrl+Alt+M")
        r.addSeparator()
        self._act(r, "Add Cluster…", self.add_cluster)
        self._act(r, "Clusters…", self.manage_clusters)
        a = mb.addMenu("&Analyze")
        self._act(a, "Open Job Folder…", lambda: (self.set_module(4), self.views[4].open_dir()))
        add = a.addMenu("Add Modifier")
        from molforge.core.analysis.pipeline import PRESETS
        add.aboutToShow.connect(lambda m=add: self._fill_modifier_menu(m))    # plugins enabled since are included
        self._fill_modifier_menu(add)
        pre = a.addMenu("Presets")
        for name in PRESETS:
            self._act(pre, name, lambda n=name: (self.set_module(4), self.views[4].apply_preset(n)))
        self._act(a, "Compute Selected Modifier", lambda: self.views[4].compute())
        self._act(a, "Compute All", lambda: self.views[4].compute_all())
        self._act(a, "Cancel Computation", lambda: self.views[4].cancel())
        a.addSeparator()
        self._act(a, "Save Pipeline…", lambda: self.views[4].save_pipeline())
        self._act(a, "Export Results", lambda: self.views[4].export())
        a.addSeparator()
        self._act(a, "One View", lambda: (self.set_module(4), self.views[4].set_layout("one")))
        self._act(a, "Four Views", lambda: (self.set_module(4), self.views[4].set_layout("four")))
        self._act(a, "Render Image…", lambda: (self.set_module(4), self.views[4].render_image()))
        self._act(a, "Render Video…", lambda: (self.set_module(4), self.views[4].render_video()))
        self._act(a, "Cancel Rendering", lambda: self.views[4].cancel_render())
        a.addSeparator()
        pm = a.addMenu("Property Modules")                   # ADR-0028 §6: a module on the open folder
        from molforge.core.properties import PROPERTIES
        for pid, cls in PROPERTIES.items():
            self._act(pm, cls.name, lambda p=pid: (self.set_module(4), self.views[4].apply_property_module(p)))
        self._act(a, "Network Conservation Report", self.conservation_report)
        self._act(a, "Powder Pattern…", self.powder_pattern)
        self._act(a, "Export Region to QM…", self.export_frame_region_to_qm)
        w = mb.addMenu("&Window")
        self._act(w, "Minimize", self.showMinimized, "Ctrl+M")
        self._act(w, "Activity", lambda: self.activity.showMenu())
        w.addSeparator()
        self._act(w, "Python Console", self.python_console)
        self._act(w, "Plugins…", self.plugins_dialog)
        self._act(w, "Tools Setup…", self.tools_setup)
        h = mb.addMenu("&Help")
        self.manual_act = self._act(h, "User Manual", lambda: self.user_manual(), "F1")   # triggered(bool) is not a page
        self._act(h, "Report a Problem…", self.report_problem)
        h.addSeparator()
        self._act(h, "About MolForge", self.about, role=QAction.MenuRole.AboutRole)
        self._act(h, "Command Palette…", self.palette)
        self._act(h, "Run Primary Action", self.run_primary, "Ctrl+Return")

    # ---- module switching / primary action
    def set_module(self, k: int):
        if getattr(self, "_terminal_max", False):
            self.toggle_terminal_max()        # choosing a module brings the module view back
        self.rail_buttons[k].setChecked(True)
        self.stack.setCurrentIndex(k)
        self.sub_lab.setText(MODULES[k][0])
        self._update_primary()

    def _update_primary(self):
        v = self.stack.currentWidget()
        self.primary_btn.setText(v.primary_text)
        self.primary_btn.setEnabled(bool(v.primary_enabled()))

    def run_primary(self):
        v = self.stack.currentWidget()
        if v.primary_enabled():
            v.primary()
        self._update_primary()

    # ---- project
    def new_project(self):
        d = QFileDialog.getExistingDirectory(self, "Choose an empty folder for the new project")
        if d:
            self.open_path(Path(d), create=True)

    def open_project(self):
        d = QFileDialog.getExistingDirectory(self, "Open project folder")
        if d:
            self.open_path(Path(d))

    def open_path(self, root: Path, create: bool = False) -> bool:
        """Open a project and restore its state (molecule, box, typing, protocol, run history).

        A folder without ``molforge.toml`` is only turned into a project after confirmation (or
        ``create=True`` from New Project / the command line for a new folder)."""
        self.state.flush()
        root = Path(root)
        if not (root / "molforge.toml").is_file():
            try:
                if not create:
                    empty = not root.exists() or not any(root.iterdir())
                    ans = QMessageBox.question(
                        self, "Not a MolForge Project",
                        f"{root} is not a MolForge project.\n\nCreate a new project in this folder? MolForge adds its "
                        "folders (structures, system, forcefield, protocol, jobs, ...) and starts a git repository."
                        + ("" if empty else "\n\nThe folder is not empty; existing files are left untouched."),
                        QMessageBox.StandardButton.Cancel | QMessageBox.StandardButton.Yes, QMessageBox.StandardButton.Cancel)
                    if ans != QMessageBox.StandardButton.Yes:
                        return False
                self.state.set_project(Project.create(root))
                self.state.restore(session.ProjectState())   # a new project starts empty: drop the previous one's state
                self.views[3].refresh_table()
                self.set_module(0)
                return True
            except Exception as e:                        # a missing or read-only drive, a folder that can't be read
                import logging
                logging.getLogger("molforge.gui").exception("could not create a project in %s", root)
                self._log(f"No project in {root}: {type(e).__name__}: {e}")
                QMessageBox.warning(self, "Project Not Created",
                                    f"MolForge could not create a project in {root}.\n\n{type(e).__name__}: {e}")
                return False
        try:
            proj = Project.open(root)
            st = session.load(proj, damaged_ok=True)      # before set_project: a failure leaves the open project open
        except Exception as e:                            # a damaged jobs database, a protocol file that isn't text, …
            import logging
            logging.getLogger("molforge.gui").exception("could not open %s", root)
            self._log(f"{root} could not be opened: {type(e).__name__}: {e}")
            QMessageBox.warning(self, "Project Not Opened",
                                f"{root} could not be opened.\n\n{type(e).__name__}: {e}\n\nNothing in it was "
                                "changed. Help › Report a Problem… includes the details.")
            return False
        self.state.set_project(proj)
        self.state.restore(st)
        for text in st.damaged:
            self._log("Warning: " + text)
        if st.damaged:
            QMessageBox.warning(self, "Part of the Project Could Not Be Read", "\n\n".join(st.damaged)
                                + "\n\nThe rest of the project was opened. The files were left as they are.")
        for n in st.notes:
            self._log("Restored " + n)
        for jid in st.interrupted:
            self._log(f"Job {jid} was interrupted: the session that ran it ended before it finished")
        for rel in st.modified:
            self._log(f"Warning: {rel} was edited outside MolForge; it will not be overwritten without asking")
        self.views[3].refresh_table()
        pending = proj.pending_cluster_jobs()
        if pending:   # cluster jobs keep running while MolForge is closed: ask their schedulers now
            self._log(f"{len(pending)} cluster job(s) were unfinished when this project was closed; checking them now")
            self.views[3].check_cluster_jobs(reason="MolForge is checking this project's cluster jobs, which kept "
                                                    "running while MolForge was closed.")
        if st.files is not None:
            self.set_module(3 if st.last_job_dir is None else 4)
        elif st.box is not None:
            self.set_module(2)
        elif st.molecule is not None:
            self.set_module(1 if st.typing is None else 0)
        return True

    ask_on_close = False                 # the running app sets it (gui/app.py); scripts and tests close without asking

    def closeEvent(self, e):
        meso = getattr(self, "_mesoscale", None)
        step = meso.proc if meso is not None else None
        if (self.tasks.running or step is not None) and self.ask_on_close:
            # until 2026-12-26 the window closed and MolForge stayed on, unseen, until the last task had ended
            names = sorted({t.name for t in self.tasks.running.values()} | ({"a mesoscale step"} if step else set()))
            ans = QMessageBox.question(
                self, "Work Is Still Running",
                "Still running: " + ", ".join(names[:6]) + (", …" if len(names) > 6 else "")
                + ".\n\nClosing MolForge stops it. Jobs on a cluster keep running.\n\nStop it and close?",
                QMessageBox.StandardButton.Cancel | QMessageBox.StandardButton.Yes, QMessageBox.StandardButton.Cancel)
            if ans != QMessageBox.StandardButton.Yes:
                e.ignore()
                return
            self.statusBar().showMessage("Stopping what is still running…")
            self.stopped_all = self.tasks.stop_all()
        if meso is not None:
            meso.cancel()
        self.state.flush()
        from molforge.core.remote.connection import close_all
        self.terminals.close_all()
        close_all()        # cluster jobs keep running; only the SSH connections close
        from .widgets.viewport import MoleculeViewport
        for vp in self.findChildren(MoleculeViewport):
            vp.finalize()  # 2026-11-27: VTK windows destroyed after their native windows logged wglMakeCurrent errors
        super().closeEvent(e)

    def _project_changed(self):
        p = self.state.project
        self.path.set_measured([], None)          # the live T overlay belonged to the previous project's run
        self.title_lab.setText(p.name if p else "No project")
        self.setWindowTitle(f"{p.name} — MolForge" if p else "MolForge")  # Windows/Linux taskbar convention
        self._ambient()
        self._log(f"Project: {p.root}")

    def mesoscale(self):
        """Build › Mesoscale (Coarse-Graining)… (ADR-0054 §7): the cg-* steps in one window, beside the main one."""
        from .views.mesoscale import MesoscaleDialog
        d, proj = getattr(self, "_mesoscale", None), self.state.project
        folder = str(proj.root) if proj else None
        if d is None:
            d = self._mesoscale = MesoscaleDialog(self.theme, self, folder)
        elif folder and folder != self._mesoscale_for:
            d.set_folder(folder)
        self._mesoscale_for = folder or getattr(self, "_mesoscale_for", None)
        d.show()
        d.raise_()
        d.activateWindow()
        return d

    def powder_pattern(self, crystal: str | None = None):
        """Analyze › Powder Pattern… (ADR-0055): one window, kept open beside the main one."""
        from .views.powder import PowderDialog
        d = getattr(self, "_powder", None)
        if d is None:
            d = self._powder = PowderDialog(self.theme, self, crystal)
        elif crystal:
            d.crystal.setText(crystal)
        d.show()
        d.raise_()
        d.activateWindow()
        return d

    def conservation_report(self):
        """Every analysed exchange hold of the project, per mechanism: did it conserve the network (ADR-0023 §5)."""
        proj = self.state.project
        if proj is None:
            return
        from molforge.core.protocol import analysis

        def done(rep):
            from PySide6.QtWidgets import QMessageBox
            QMessageBox.information(self, "Network Conservation", analysis.conservation_text(rep)
                                    + ("\n\nSaved to analysis/network_conservation.json." if rep["runs"] else ""))

        self.tasks.start(lambda report, cancelled: analysis.conservation_report(proj), "Network conservation report",
                         None, done, lambda m: self.statusBar().showMessage(m.splitlines()[-1], 5000))

    def export_citations(self, path: str | None = None, modal: bool = True):
        """File › Export Citations…: a BibTeX file of what the project used (core.citations), and what is in it."""
        from molforge.core import citations
        proj = self.state.project
        if proj is None:
            self._log("Export Citations: open a project first")
            return None
        if path is None:
            path, _ = QFileDialog.getSaveFileName(self, "Export Citations", str(proj.root / "citations.bib"),
                                                  "BibTeX (*.bib);;All files (*)")
        if not path:
            return None
        try:
            out, c = citations.write_project(proj, Path(path))
        except OSError as e:
            self._log(f"Export Citations: {e}")
            return None
        self._log(f"Export Citations: {len(c)} references written to {out}")
        d = QDialog(self)
        d.setWindowTitle("Citations")
        v = QVBoxLayout(d)
        v.addWidget(label(f"{len(c)} references written to {out.name}", "title"))
        v.addWidget(label("Each is a paper that a program or method this project used asks to be cited. In the file, "
                          "a comment above each entry says what it was used for.", "secondary"))
        text = QPlainTextEdit("\n".join(c.summary()) + (
            "\n\nRecorded as free text only (listed at the top of the file):\n" + "\n".join(f"  {t}" for t in c.notes)
            if c.notes else ""))
        text.setReadOnly(True)
        text.setMinimumSize(640, 320)
        text.setAccessibleName("References in the file")
        v.addWidget(text, 1)
        row = QHBoxLayout()
        row.addStretch(1)
        reveal = button("Show in Folder")
        reveal.clicked.connect(lambda: _show_folder(out.parent))
        close = button("Close", "primary")
        close.clicked.connect(d.accept)
        row.addWidget(reveal)
        row.addWidget(close)
        v.addLayout(row)
        self.citations_dialog = d
        d.exec() if modal else d.show()
        return d

    def reveal(self):
        if self.state.project:
            import os
            os.startfile(self.state.project.root) if hasattr(os, "startfile") else None

    # ---- view toggles (menu titles reflect state)
    def toggle_sidebar(self):
        vis = not self.rail.isVisible()
        self.rail.setVisible(vis)
        self.hide_sidebar.setText("Hide Sidebar" if vis else "Show Sidebar")

    def toggle_bottom(self):
        vis = not self.bottom.isVisible()
        self.bottom.setVisible(vis)
        self.hide_bottom.setText("Hide Bottom Panel" if vis else "Show Bottom Panel")

    def toggle_inspector(self):
        vis = not self._inspector_visible
        self._inspector_visible = vis
        for view in self.views:
            insp = getattr(view, "inspector", None)
            if insp is not None:
                insp.setVisible(vis)
        self.hide_insp.setText("Hide Inspector" if vis else "Show Inspector")

    # ---- terminals (decision 2026-11-16: xterm.js on the existing connection)
    def _show_terminals(self):
        if self.bottom.isHidden():
            self.toggle_bottom()
        self.bottom.setCurrentWidget(self.terminals)
        total = sum(self.vsplit.sizes())
        if not self._terminal_max and self.vsplit.sizes()[1] < 0.45 * total:
            self.vsplit.setSizes([int(0.55 * total), int(0.45 * total)])   # as far as the module view allows

    def open_local_terminal(self, cwd: str | None = None):
        """A shell on this PC (Git Bash or PowerShell) in the project folder: where scp/ssh to a cluster run."""
        self._show_terminals()
        return self.terminals.open_local_terminal(cwd)

    def open_terminal(self, profile, cwd: str | None = None):
        self._show_terminals()
        title = f"{profile.alias}: {cwd.rsplit('/', 1)[-1]}" if cwd else profile.alias
        return self.terminals.open_terminal(profile, cwd=cwd, title=title)

    def toggle_terminal_max(self):
        """Give the bottom panel (terminal) the whole window height, or restore the module view."""
        self._terminal_max = not self._terminal_max
        if self._terminal_max:
            if self.bottom.isHidden():
                self.toggle_bottom()
            self.bottom.setCurrentWidget(self.terminals)
            self._saved_split = self.vsplit.sizes()
            self.stack.hide()
            self.path.hide()
        else:
            self.stack.show()
            self.path.show()
            if getattr(self, "_saved_split", None):
                self.vsplit.setSizes(self._saved_split)
        self.max_term_act.setText("Restore Terminal" if self._terminal_max else "Maximize Terminal")
        self.terminals.max_btn.setChecked(self._terminal_max)
        self.terminals.max_btn.setText("Restore" if self._terminal_max else "Maximize")

    def new_terminal(self):
        from molforge.core.remote.profile import list_profiles
        profs = list_profiles()
        if not profs:
            ans = QMessageBox.question(self, "No Clusters", "Add a cluster first. Add one now?",
                                       QMessageBox.StandardButton.Cancel | QMessageBox.StandardButton.Yes,
                                       QMessageBox.StandardButton.Yes)
            if ans == QMessageBox.StandardButton.Yes:
                self.add_cluster()
            return
        cur = self.views[3]._profile()
        if cur is None and len(profs) > 1:
            from PySide6.QtWidgets import QInputDialog
            names = [p.alias for p in profs]
            name, ok = QInputDialog.getItem(self, "New Terminal", "Cluster:", names, 0, False)
            if not ok:
                return
            cur = next(p for p in profs if p.alias == name)
        self.open_terminal(cur or profs[0])

    # ---- clusters (ADR-0018)
    def add_cluster(self):
        from .remote_ui import AddClusterDialog
        d = AddClusterDialog(self, self.tasks)
        d.finished_profile.connect(lambda p: (self.views[3].reload_targets(select=p.alias),
                                              self._log(f"Cluster {p.alias} saved: {p.label()}")))
        d.exec()

    def manage_clusters(self):
        from .remote_ui import ClustersDialog
        ClustersDialog(self, self.tasks, on_changed=self.views[3].reload_targets).exec()

    def submit_to_cluster(self):
        self.set_module(3)
        jv = self.views[3]
        if jv.target.currentData() in (None, "__add__"):
            idx = next((i for i in range(jv.target.count()) if jv.target.itemData(i) not in (None, "__add__")), None)
            if idx is None:
                self.add_cluster()
                return
            jv.target.setCurrentIndex(idx)
            jv._target_activated(idx)
        if jv.primary_enabled():
            jv.primary()

    def toggle_path(self):
        vis = not self.path.isVisible()
        self.path.setVisible(vis)
        self.hide_path.setText("Hide Thermodynamic Path" if vis else "Show Thermodynamic Path")

    # ---- misc
    def palette(self):
        CommandPalette(self, self.actions_registry).exec()

    def undo(self):
        st = self.state.undo
        if st and st.undo():
            self._after_history_change()

    def redo(self):
        st = self.state.undo
        if st and st.redo():
            self._after_history_change()

    def _after_history_change(self):
        """Undo/redo restore whole-System snapshots: anything derived from the molecule (types,
        charges, the packed box) is no longer guaranteed to match it, so invalidate it explicitly."""
        s = self.state.molecule
        typed = s is not None and "gaff_type" in s.atoms
        if self.state.typing is not None and not typed:
            self.state.typing = None
        self.state.box = None
        self.state.molecule_changed.emit()
        self.state.typing_changed.emit()
        self.state.box_changed.emit()
        self._log("Undo/redo: force-field assignment and packed box invalidated where they no longer match")

    def settings(self):
        d = QDialog(self)
        d.setWindowTitle("Settings — Tools")
        v = QVBoxLayout(d)
        v.addWidget(label("Tools", "title"))
        for t in tools.doctor():
            v.addWidget(label(f"{'✓' if t.ok else '✗'}  {t.name}: {t.path or 'not found'}", status="ok" if t.ok else "error"))
        v.addWidget(label("Appearance follows the system setting. Text size follows the system text size; "
                          "use View › Zoom for MolForge only.", "caption"))
        d.resize(620, 260)
        d.exec()

    def user_manual(self, page: str = "README.md"):
        """Help › User Manual: docs/manual/ as web pages in the default browser (2026-12-03), so the manual stays
        open on its own beside MolForge. Returns the file opened, None when it could not be built."""
        from .manual import open_manual
        if not isinstance(page, str):                      # triggered(bool) is not a page
            page = "README.md"
        try:
            target = open_manual(page)
        except Exception as e:                             # no docs/manual, or the cache folder cannot be written
            from PySide6.QtWidgets import QMessageBox
            QMessageBox.warning(self, "User Manual", f"The manual could not be opened.\n\n{e}\n\nThe manual is in "
                                "the MolForge repository, under docs/manual/.")
            return None
        self.statusBar().showMessage("User manual opened in your browser", 5000)
        return target

    # ---- problem reports (Phase 5.6)
    def report_problem(self, error: tuple[str, str] | None = None):
        from .report import ReportDialog
        if error is None and getattr(self, "error_relay", None) is not None:
            error = self.error_relay.last           # the last uncaught error, if there was one this session
        d = ReportDialog(self, error=error or None)
        self.report_dialog = d
        d.open()
        return d

    def about(self, modal: bool = True):
        from PySide6.QtGui import QPixmap
        from PySide6.QtWidgets import QHBoxLayout, QLabel

        from molforge import __version__
        from molforge.core.plugins import API_LABEL

        from .splash import BRANDING
        d = QDialog(self)
        d.setWindowTitle("About MolForge")
        row = QHBoxLayout(d)
        mark = QLabel()
        mark.setPixmap(QPixmap(str(BRANDING / "mark-512.png")).scaled(
            112, 112, Qt.AspectRatioMode.KeepAspectRatio, Qt.TransformationMode.SmoothTransformation))
        mark.setAccessibleName("MolForge logo")
        row.addWidget(mark, 0, Qt.AlignmentFlag.AlignTop)
        v = QVBoxLayout()
        v.addWidget(label(f"MolForge {__version__}", "title"))
        v.addWidget(label("Build, simulate and watch molecules in one place", "secondary"))
        v.addWidget(label("Build → simulate → submit → visualize. Every step writes files you can read and edit.",
                          "secondary"))
        v.addWidget(label(f"BSD-3-Clause. Plugin API {API_LABEL}. The programs MolForge runs keep their own licences "
                          "(Window › Tools Setup…).", "caption"))
        row.addLayout(v, 1)
        self.about_dialog = d
        d.exec() if modal else d.show()
        return d

    def _path_clicked(self, stage_index: int):
        self.set_module(2)
        self.views[2].select_stage_index(stage_index)

    def _live_marker(self, t_ps: float, T: float):
        if self.path.measured and t_ps < self.path.measured[-1][0]:
            self.path.measured = []          # a new run started
        self.path.measured.append((t_ps, T))
        self.path.set_measured(self.path.measured, t_ps)

    def _activity_changed(self):
        n = len(self.tasks.running)
        self.activity.setText(f"{'◔' if n else '○'} {n} task{'s' if n != 1 else ''}")
        self.activity_menu.clear()
        for tid, t in list(self.tasks.running.items()):
            self.activity_menu.addAction(f"Running: {t.name}" + (f" — {t.message}" if t.message else "")).setEnabled(False)
            self.activity_menu.addAction(f"    Cancel {t.name}", lambda tid=tid: self.tasks.cancel(tid))
        if self.tasks.history:
            self.activity_menu.addSeparator()
        for name, outcome in self.tasks.history[-12:][::-1]:
            self.activity_menu.addAction(f"{name} — {outcome}").setEnabled(False)
        self._update_primary()

    def _ambient(self):
        p = self.state.project
        lmp = tools.lammps()
        branch = ""
        if p:
            branch = p.branch()
        self.ambient.setText(" · ".join(x for x in [str(p.root) if p else "", f"git {branch}" if branch else "",
                                                     _lammps_label(lmp)] if x))

    def _log(self, msg: str):
        import logging
        logging.getLogger("molforge.gui").info(msg)       # the Activity log also goes to ~/.molforge/logs
        self.applog.appendPlainText(msg)
        self.statusBar().showMessage(msg, 6000)
