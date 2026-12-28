"""Protocol module: stage cards ↔ live LAMMPS script, both directions (ADR-0005), dry-run validation, and the property
protocols (ADR-0023 §6): pick one, fill its form, see the Preflight panel, then run it here or export its bundles."""
from __future__ import annotations

import shutil

from PySide6.QtCore import Qt, QTimer, Signal
from PySide6.QtGui import QGuiApplication
from PySide6.QtWidgets import (
    QComboBox,
    QHBoxLayout,
    QListWidget,
    QListWidgetItem,
    QPlainTextEdit,
    QScrollArea,
    QSplitter,
    QVBoxLayout,
    QWidget,
)

from molforge.core import session
from molforge.core import workflow as wf
from molforge.core.engine import lammps as engine
from molforge.core.ff import nonbonded as nb
from molforge.core.fsutil import fresh_dir
from molforge.core.protocol.properties import PROTOCOLS
from molforge.core.protocol.script import Protocol
from molforge.core.protocol.stages import RawBlock, Stage

from ..widgets.common import EmptyState, LammpsHighlighter, SchemaForm, button, card, label, set_status


def _stage_line(b: Stage) -> str:
    """The stage list's second line: kind, temperatures, simulated time."""
    from molforge.core.protocol.checkpoint import stage_ns
    p = b.params
    if "T_start" in p and "T_stop" in p:
        t = f" · {p['T_start']:.0f}→{p['T_stop']:.0f} K"
    elif "T_high" in p and "T_low" in p:
        t = f" · {p['T_high']:.0f}→{p['T_low']:.0f} K"
    elif "T_start" in p and "T" in p:
        t = f" · {p['T_start']:.0f}→{p['T']:.0f} K"
    elif "T" in p:
        t = f" · {p['T']:.0f} K"
    else:
        t = ""
    if b.kind == "strain_hold":
        t += f" · strain {float(p['strain']):g}" + (" · exchange" if int(p.get("exchange", 0)) else "")
    elif b.kind == "creep_hold":
        t += f" · σ {float(p['sigma_MPa']):g} MPa" + (" · exchange" if int(p.get("exchange", 0)) else "")
    ns = stage_ns(b)
    if b.kind == "minimize" or (ns == 0 and "steps" not in p):
        dur = "until converged" if b.kind == "minimize" else "no dynamics"
    else:
        dur = f"{ns:.2f} ns" if ns >= 1.0 else f"{ns * 1000:.1f} ps"
    return f"{b.kind.replace('_', ' ').upper()}{t} · {dur}"


class ProtocolView(QWidget):
    title = "Protocol"
    status = Signal(str)
    primary_text = "Validate Protocol"

    def __init__(self, state, tasks, theme):
        super().__init__()
        self.state, self.tasks, self.theme = state, tasks, theme
        self._updating = False
        self._disk_stamp = None          # (mtime, size) of the system's protocol file when MolForge last read or wrote it
        root = QHBoxLayout(self)
        root.setContentsMargins(16, 12, 16, 12)
        split = QSplitter(Qt.Orientation.Horizontal)
        root.addWidget(split)

        # left: stage list
        left = QWidget()
        lv = QVBoxLayout(left)
        lv.setContentsMargins(0, 0, 8, 0)
        lv.addWidget(label("Stages", "headline"))
        self.stage_list = QListWidget()
        self.stage_list.setAccessibleName("Protocol stages")
        self.stage_list.setDragDropMode(QListWidget.DragDropMode.InternalMove)
        self.stage_list.model().rowsMoved.connect(self._reordered)
        self.stage_list.currentRowChanged.connect(self._select)
        lv.addWidget(self.stage_list, 1)
        addrow = QHBoxLayout()
        for kind, txt in (("minimize", "Minimize"), ("nvt", "NVT"), ("npt", "NPT"), ("nve", "NVE")):
            b = button(f"+ {txt}", tooltip=f"Add a {txt} stage")
            b.clicked.connect(lambda _=False, k=kind: self.add_stage(k))
            addrow.addWidget(b)
        lv.addLayout(addrow)
        from PySide6.QtWidgets import QMenu, QPushButton
        self.plugin_stage_btn = QPushButton("+ Plugin Stage")
        self.plugin_stage_btn.setToolTip("Add a stage from an enabled plugin (Window › Plugins)")
        self.plugin_stage_btn.setAccessibleName("Add a plugin stage")
        self.plugin_stage_menu = QMenu(self)
        self.plugin_stage_btn.setMenu(self.plugin_stage_menu)
        lv.addWidget(self.plugin_stage_btn)
        self.refresh_plugin_stages()
        self.remove_btn = button("Remove Stage", "destructive")
        self.remove_btn.clicked.connect(self.remove_stage)
        lv.addWidget(self.remove_btn)
        lv.addWidget(label("Long-range dispersion", "caption"))
        self.dispersion = QComboBox()
        self.dispersion.setAccessibleName("Long-range dispersion")
        self.dispersion.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.dispersion.setMinimumContentsLength(14)      # its long mode names must not widen the stage column
        self.dispersion.addItem("Automatic (tail correction for bulk)", "auto")
        for key, (lab, *_rest) in nb.MODES.items():
            self.dispersion.addItem(lab, key)
        self.dispersion.setToolTip("Automatic: tail correction for homogeneous bulk; turned off with a warning for "
                                   "slabs, vacuum gaps and non-periodic cells. Liquid-liquid interfaces cannot be "
                                   "detected: choose pppm/disp or no tail correction for them.")
        self.dispersion.currentIndexChanged.connect(self._dispersion_changed)
        lv.addWidget(self.dispersion)
        self.create_btn = button("Create Density Protocol", "prominent",
                                 tooltip="Minimise → NVT warm-up → NPT density equilibration, from the packed box")
        self.create_btn.clicked.connect(self.create_protocol)
        lv.addWidget(self.create_btn)
        # 2026-11-30 report: a protocol could not be removed to make a new one (after a force-field change the box is
        # cleared, so Create was disabled and the old protocol stayed)
        self.delete_btn = button("Delete Protocol…", "destructive",
                                 tooltip="Remove the system's protocol file (it stays in the project's git history); "
                                         "the data file and parameters are kept")
        self.delete_btn.clicked.connect(lambda: self.delete_protocol())
        lv.addWidget(self.delete_btn)
        lv.addWidget(label("Property protocol", "caption"))
        self.prop_combo = QComboBox()
        self.prop_combo.setAccessibleName("Property protocol")
        self.prop_combo.setToolTip("Measure a property of the current system: the protocol's jobs replace the stages "
                                   "shown here until you choose None; the system's protocol file is kept")
        self.prop_combo.addItem("None (the system's protocol)", None)
        for pid, cls in PROTOCOLS.items():
            self.prop_combo.addItem(cls.name, pid)
        self.prop_combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.prop_combo.setMinimumContentsLength(14)      # long protocol names must not widen the stage column
        self.prop_combo.currentIndexChanged.connect(lambda _i: self.set_property(self.prop_combo.currentData()))
        lv.addWidget(self.prop_combo)
        split.addWidget(left)

        # centre: script editor
        centre = QWidget()
        cv = QVBoxLayout(centre)
        cv.setContentsMargins(8, 0, 8, 0)
        head = QHBoxLayout()
        head.addWidget(label("LAMMPS input", "headline"))
        self.job_combo = QComboBox()
        self.job_combo.setAccessibleName("Property protocol job")
        self.job_combo.setToolTip("The job of the property protocol shown in the stages and script")
        self.job_combo.currentIndexChanged.connect(lambda _i: self._show_job())
        self.job_combo.hide()
        head.addWidget(self.job_combo)
        self.file_chip = label("", "caption")
        head.addWidget(self.file_chip, 1, Qt.AlignmentFlag.AlignRight)
        cv.addLayout(head)
        self.editor = QPlainTextEdit()
        self.editor.setFont(theme.mono_font())
        self.editor.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.editor.setAccessibleName("LAMMPS input script")
        self.hl = LammpsHighlighter(self.editor.document(), theme)
        self.editor.textChanged.connect(self._script_edited)
        cv.addWidget(self.editor, 1)
        self.sync = label("", "caption")
        cv.addWidget(self.sync)
        self.empty = EmptyState("No protocol yet", "Pack a box in Build, then create a density protocol here.", [])
        self.center_stack = QWidget()
        split.addWidget(centre)

        # right: inspector
        self.insp = self.inspector = QScrollArea()
        self.insp.setWidgetResizable(True)
        self.insp.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)   # content wraps to the width
        self.insp.setMinimumWidth(280)
        self.insp.setMaximumWidth(460)
        self.insp_body = QWidget()
        body = QVBoxLayout(self.insp_body)
        body.setContentsMargins(8, 0, 0, 0)
        body.setSpacing(12)
        stage_box = QWidget()
        self.insp_lay = QVBoxLayout(stage_box)          # rebuilt for each selected stage
        self.insp_lay.setContentsMargins(0, 0, 0, 0)
        body.addWidget(stage_box)
        from .property_panel import PropertyPanel
        self.prop = PropertyPanel(state, tasks, theme)  # kept while a property protocol is chosen
        self.prop.jobs_changed.connect(self._jobs_changed)
        self.prop.status.connect(self.status)
        body.addWidget(self.prop)
        body.addStretch(1)
        self.insp.setWidget(self.insp_body)
        split.addWidget(self.insp)
        split.setSizes([260, 700, 320])

        self.debounce = QTimer(self)
        self.debounce.setSingleShot(True)
        self.debounce.setInterval(400)
        self.debounce.timeout.connect(self._parse_script)
        self.validation = label("", "caption")
        state.box_changed.connect(self._box_changed)
        state.restored.connect(self._restored)
        state.files_changed.connect(self._mark_disk)
        app = QGuiApplication.instance()
        if app is not None:              # back from another editor: pick up what it saved
            app.applicationStateChanged.connect(self._app_state)
        self._render_inspector(None)

    # ---- toolbar primary
    def primary_enabled(self) -> bool:
        return self.state.protocol is not None and self.state.files is not None

    def primary(self):
        self.validate()

    # ---- create / edit
    def _box_changed(self):
        has_box = self.state.box is not None
        self.create_btn.setEnabled(has_box)
        self.create_btn.setToolTip("Minimise → NVT warm-up → NPT density equilibration, from the packed box" if has_box
                                   else "Pack a box in Build first. Assigning a force field clears the packed box, so "
                                        "pack it again after a force-field change.")
        if not has_box and self.state.protocol is not None and self.prop.s is None and self.state.project is not None:
            set_status(self.sync, "warning", "The box this protocol was written for is gone (a force-field change "
                                             "clears it). Pack a box in Build, then Create Density Protocol writes a "
                                             "new one; Delete Protocol… removes this one.")
        self._update_delete()

    def _update_delete(self):
        self.delete_btn.setEnabled(self.state.protocol is not None and self.state.files is not None
                                   and self.prop.s is None)

    def delete_protocol(self, confirm: bool | None = None) -> bool:
        """Remove the system's protocol file. ``confirm``: for scripted use, the answer to the question."""
        files, proj = self.state.files, self.state.project
        if files is None or proj is None or self.state.protocol is None:
            return False
        rel = f"protocol/{files.protocol.name}"
        if confirm is None:
            from PySide6.QtWidgets import QMessageBox
            ans = QMessageBox.warning(
                self, "Delete Protocol?",
                f"Delete {rel}?\n\nThe system's data file and parameters are kept, and the protocol stays in the "
                "project's git history. Create Density Protocol writes a new one from the packed box.",
                QMessageBox.StandardButton.Cancel | QMessageBox.StandardButton.Discard,
                QMessageBox.StandardButton.Cancel)
            confirm = ans == QMessageBox.StandardButton.Discard
        if not confirm:
            return False
        files.protocol.unlink(missing_ok=True)
        self._disk_stamp = None
        session.clear_protocol(proj)
        self.state.protocol = None
        self.state.files = None
        self.state.files_changed.emit()
        self.state.protocol_changed.emit()
        self._updating = True
        self.editor.setPlainText("")
        self._updating = False
        self.file_chip.setText("")
        self._refresh_list()
        self._render_inspector(None)
        set_status(self.validation, "", "")
        set_status(self.sync, "ok", f"Deleted {rel}. " + ("Create Density Protocol writes a new one."
                                                         if self.state.box is not None else
                                                         "Pack a box in Build, then Create Density Protocol."))
        self.status.emit(f"Deleted {rel}")
        self._update_delete()
        return True

    def _restored(self, st):
        self._leave_property()
        self._update_delete()
        if self.state.protocol is not None:
            self._load_protocol(self.state.protocol)
            self._mark_disk()
            set_status(self.sync, "ok", "Protocol restored from the project's input script")
        else:
            self._updating = True
            self.editor.setPlainText("")
            self._updating = False
            self.file_chip.setText("")
            self._refresh_list()
            self._render_inspector(None)
            set_status(self.sync, "", "")

    def create_protocol(self):
        box, mol, proj = self.state.box, self.state.molecule, self.state.project
        if box is None or proj is None:
            set_status(self.sync, "warning", "Pack a box in Build first (and open a project).")
            return
        name = mol.name
        pname = wf.params_name(box, name)
        edited = [r for r in session.modified_derived(proj)
                  if r in (f"system/data.{name}", f"forcefield/{pname}", f"structures/{name}.mol")]
        if edited:   # ADR-0005: derived files you edited are never overwritten silently
            from PySide6.QtWidgets import QMessageBox
            ans = QMessageBox.warning(
                self, "Overwrite Edited Files?",
                "These files were edited outside MolForge:\n  " + "\n  ".join(edited)
                + "\n\nCreating the protocol regenerates them from the structure and force field, and your edits "
                "are lost (they stay in the project's git history).",
                QMessageBox.StandardButton.Cancel | QMessageBox.StandardButton.Discard, QMessageBox.StandardButton.Cancel)
            if ans != QMessageBox.StandardButton.Discard:
                set_status(self.sync, "warning", "Kept your edited files; protocol not regenerated")
                return
        notes = []
        self._leave_property()
        p = wf.default_protocol(box, f"data.{name}", pname, dispersion=self.dispersion.currentData(),
                                log=notes.append)
        for n in notes:
            self.status.emit(n)
        self.state.protocol = p
        self.state.files = wf.write_project_files(proj, mol, box, p, typing=self.state.typing,
                                                  box_info=self.state.box_info)
        self.state.files_changed.emit()
        self._load_protocol(p)
        self._update_delete()
        self.status.emit(f"Wrote system/data.{name}, forcefield/{pname}, protocol/in.{name}")
        others = sorted(f.name for f in proj.path("protocol").glob("in.*") if f.name != f"in.{name}")
        if others:              # e.g. a protocol of the molecule's earlier name: Run and the CLI then must choose
            set_status(self.sync, "warning", f"protocol/ also holds {', '.join(others)}: this one is the system's "
                                             "protocol now; remove the others if they belong to an earlier box")
        nbc = p.ctx.get("nonbonded", {})
        if nbc.get("warnings"):          # e.g. tail correction turned off for a slab: say so where it happened
            set_status(self.sync, "warning", nbc["warnings"][0])

    def _load_protocol(self, p: Protocol):
        self._updating = True
        self.editor.setPlainText(p.to_script())
        self._updating = False
        self._refresh_list()
        self._sync_dispersion()
        self.state.protocol_changed.emit()

    # ---- long-range dispersion (§7.5): the list and the settings block always agree
    @staticmethod
    def _dispersion_of(styles: list[str]) -> str | None:
        """The mode the settings block's pair and k-space lines are (None: not one of MODES, e.g. a potential)."""
        get = {ln.split()[0]: " ".join(ln.split()[1:]) for ln in styles if ln.split()}
        ps, pm = get.get("pair_style", ""), get.get("pair_modify", "")
        if ps.startswith("lj/long"):
            return "pppm/disp"
        if ps.startswith("lj/charmm"):
            return "switched"
        if ps.startswith(("lj/cut/coul/long", "lj/class2/coul/long")):
            return "tail" if "tail yes" in pm else "cut"
        return None

    def _sync_dispersion(self) -> None:
        """Show the mode the current protocol uses; Automatic stays shown when it resolves to that mode."""
        p, box = self.state.protocol, self.state.box
        styles = getattr(getattr(p, "settings", None), "styles", None)
        mode = self._dispersion_of(styles) if styles else None
        if mode is None:
            return
        cur = self.dispersion.currentData()
        if cur == mode:
            return
        if cur == "auto" and box is not None:
            try:
                if nb.choose(box, "auto").mode == mode:
                    return
            except ValueError:
                pass
        self.dispersion.blockSignals(True)
        self.dispersion.setCurrentIndex(max(self.dispersion.findData(mode), 0))
        self.dispersion.blockSignals(False)

    def _dispersion_changed(self, _i=None) -> None:
        """A new choice rewrites the current protocol's pair_style, pair_modify and kspace lines at once (Create Density
        Protocol uses it too). Not for a property protocol's jobs, which take the system's protocol as it is."""
        p, box = self.state.protocol, self.state.box
        styles = getattr(getattr(p, "settings", None), "styles", None)
        if self._updating or styles is None or box is None or self.prop.s is not None:
            return
        try:
            choice = nb.choose(box, self.dispersion.currentData())
        except ValueError as e:
            set_status(self.sync, "error", str(e).splitlines()[0])
            self._sync_dispersion()
            return
        if choice.potential:
            return
        p.settings.styles = nb.apply_to_styles(styles, choice)
        p.ctx["nonbonded"] = choice.as_dict()
        for m in choice.warnings:
            self.status.emit("WARNING: " + m)
        for m in choice.notes:
            self.status.emit(m)
        self._regenerate()

    def _refresh_list(self, select: int | None = None):
        p = self.state.protocol
        self.stage_list.blockSignals(True)
        self.stage_list.clear()
        if p:
            for b in p.blocks:
                if isinstance(b, Stage):
                    txt = f"{b.name}\n{_stage_line(b)}" + ("" if b.enabled else " · disabled")
                else:
                    first = b.text.strip().splitlines()[0][:48] if b.text.strip() else ""
                    txt = f"Raw LAMMPS\n{first}"
                it = QListWidgetItem(txt)
                it.setData(Qt.ItemDataRole.UserRole, id(b))
                self.stage_list.addItem(it)
        self.stage_list.blockSignals(False)
        if select is not None and 0 <= select < self.stage_list.count():
            self.stage_list.setCurrentRow(select)
        if self.prop.s is not None and self.job_combo.currentData():
            self.file_chip.setText(f"▤ protocol/property/{self.prop.s.proto.id}/in.{self.job_combo.currentData()}")
        elif self.state.files:
            self.file_chip.setText(f"▤ protocol/{self.state.files.protocol.name}")

    def _block(self, row: int):
        p = self.state.protocol
        return p.blocks[row] if p and 0 <= row < len(p.blocks) else None

    def _select(self, row: int):
        self._render_inspector(self._block(row))

    def _render_inspector(self, b):
        while self.insp_lay.count():
            w = self.insp_lay.takeAt(0).widget()
            if w:                       # hidden now: deleteLater waits for the event loop, and the old card would
                w.hide()                # otherwise stay drawn at its old place until then
                w.deleteLater()
        if b is None:
            c, v = card("Inspector")
            v.addWidget(label("Select a stage to edit its settings. Every field is a LAMMPS variable in the script.",
                              "secondary"))
            self.insp_lay.addWidget(c)
        elif isinstance(b, RawBlock):
            c, v = card("Raw LAMMPS block")
            v.addWidget(label("Kept verbatim. Edit it in the script; MolForge never rewrites it.", "secondary"))
            self.insp_lay.addWidget(c)
        else:
            c, v = card(b.title)
            v.addWidget(label(f"id {b.id} · variables {b.id}_*", "caption"))
            form = SchemaForm(type(b).schema, b.params)
            form.changed.connect(lambda name, val, b=b: self._param_changed(b, name, val))
            v.addWidget(form)
            self.insp_lay.addWidget(c)
        c, v = card("Validation")
        v.addWidget(self.validation)
        self.insp_lay.addWidget(c)

    def _param_changed(self, b: Stage, name: str, val):
        b.params[name] = val
        self._regenerate()

    def _regenerate(self) -> bool:
        p = self.state.protocol
        row = self.stage_list.currentRow()
        self._updating = True
        bar = self.editor.verticalScrollBar().value()
        self.editor.setPlainText(p.to_script())
        self.editor.verticalScrollBar().setValue(bar)
        self._updating = False
        if not self._save():
            return False
        self._refresh_list(row)
        self.state.protocol_changed.emit()
        set_status(self.sync, "ok", "GUI → script: updated")
        return True

    def _script_edited(self):
        if not self._updating:
            self.debounce.start()

    def _parse_script(self):
        if self.state.protocol is None:
            return
        text = self.editor.toPlainText()
        old = self.state.protocol
        if "#== settings" not in text:
            # 2026-11-30 report: clearing the script made a protocol with the default settings (read_data
            # data.system, no units), saved over the system's protocol; every validation then failed
            if text.strip():
                set_status(self.sync, "warning", "Not saved: the script has no settings block (#== settings ==), "
                                                 "which reads the system's data file and parameters. Undo the edit, or "
                                                 "use Delete Protocol… and Create Density Protocol for a new one.")
                return
            p = Protocol(name=old.name, settings=old.settings, ctx=old.ctx)     # emptied: no stages, same system
            self.state.protocol = p
            if not self._regenerate():
                return
            set_status(self.sync, "ok", "Script cleared: the stages are removed, the system's settings kept. Add "
                                        "stages, or Create Density Protocol for the default ones.")
            return
        p = Protocol.from_script(text, old.ctx)
        self.state.protocol = p
        if not self._save():
            return
        self._refresh_list(self.stage_list.currentRow())
        self._sync_dispersion()                     # a pair_style typed by hand: the list follows
        self.state.protocol_changed.emit()
        raw = sum(1 for b in p.blocks if isinstance(b, RawBlock))
        set_status(self.sync, "ok" if raw <= 1 else "warning",
                   f"Script → GUI: {len(p.stages())} stages recognised, {raw} raw block(s) kept verbatim")

    def _save(self) -> bool:
        """Write the editor's text to its file; False when the file was saved elsewhere and is loaded instead."""
        job = self.job_combo.currentData() if self.prop.s is not None else None
        if job:                     # a property protocol job: its own file; the system's protocol file is untouched
            f = self.prop.job_file(job)
            f.parent.mkdir(parents=True, exist_ok=True)
            f.write_text(self.editor.toPlainText(), encoding="utf-8", newline="\n")
            self.prop.set_edited(job, self.editor.toPlainText())
        elif self.state.files:
            if self.changed_on_disk():          # saved elsewhere since MolForge read it: load that, never overwrite it
                name = self.state.files.protocol.name
                self.sync_from_disk()
                set_status(self.sync, "warning", f"Your last change here was not applied: protocol/{name} was changed "
                                                 "outside this page, and that version is loaded now")
                return False
            self.state.files.protocol.write_text(self.editor.toPlainText(), encoding="utf-8", newline="\n")
            self._mark_disk()
        return True

    # ---- the protocol file changed outside this page (ADR-0005: an edit is never overwritten)
    def _stamp(self):
        f = self.state.files.protocol if self.state.files is not None else None
        if f is None or not f.exists():
            return None
        s = f.stat()
        return s.st_mtime_ns, s.st_size

    def _mark_disk(self):
        self._disk_stamp = self._stamp()

    def changed_on_disk(self) -> bool:
        """The system's protocol file was written by something else (another editor, the Code page) since MolForge
        last read or wrote it. Never while a property protocol's jobs are shown: those have their own files."""
        if self.prop.s is not None or self._disk_stamp is None:
            return False
        now = self._stamp()
        return now is not None and now != self._disk_stamp

    def sync_from_disk(self) -> bool:
        """Load the system's protocol file again when it was changed outside this page; True when it was."""
        if not self.changed_on_disk():
            if self._disk_stamp is None and self.prop.s is None:
                self._mark_disk()
            return False
        self.debounce.stop()
        f = self.state.files.protocol
        ctx = self.state.protocol.ctx if self.state.protocol is not None else {}
        self.state.protocol = Protocol.from_script(f.read_text(encoding="utf-8"), ctx)
        self._load_protocol(self.state.protocol)
        self._mark_disk()
        set_status(self.sync, "warning", f"Reloaded protocol/{f.name}: it was changed outside this page")
        self.status.emit(f"Reloaded protocol/{f.name}, changed outside MolForge's Protocol page")
        return True

    def showEvent(self, e):
        super().showEvent(e)
        self.sync_from_disk()

    def _app_state(self, s):
        if s == Qt.ApplicationState.ApplicationActive and self.isVisible():
            self.sync_from_disk()

    # ---- property protocols (ADR-0023 §6)
    def set_property(self, pid: str | None):
        if pid is None:
            self._leave_property(reload=True)
            return
        files, proj = self.state.files, self.state.project
        if files is None or proj is None or not files.protocol.exists():
            set_status(self.sync, "warning", "Create the system's protocol first: a property protocol uses its styles, "
                                             "data file and parameters.")
            self.prop_combo.blockSignals(True)
            self.prop_combo.setCurrentIndex(0)
            self.prop_combo.blockSignals(False)
            return
        ctx = self.state.protocol.ctx if self.state.protocol is not None else {}
        base = Protocol.from_script(files.protocol.read_text(encoding="utf-8"), ctx)
        self.prop.start(PROTOCOLS[pid](), base)

    def _leave_property(self, reload: bool = False):
        if self.prop.s is None:
            return
        self.prop.stop()
        self.job_combo.blockSignals(True)
        self.job_combo.clear()
        self.job_combo.hide()
        self.job_combo.blockSignals(False)
        self.prop_combo.blockSignals(True)
        self.prop_combo.setCurrentIndex(0)
        self.prop_combo.blockSignals(False)
        files = self.state.files
        if reload and files is not None and files.protocol.exists():
            ctx = self.state.protocol.ctx if self.state.protocol is not None else {}
            self.state.protocol = Protocol.from_script(files.protocol.read_text(encoding="utf-8"), ctx)
            self._load_protocol(self.state.protocol)
            self._mark_disk()
            set_status(self.sync, "ok", f"Back to protocol/{files.protocol.name}")

    def _jobs_changed(self):
        """The property protocol's jobs were (re)generated: list them and show the selected one."""
        s = self.prop.s
        if why := s.problem():
            set_status(self.sync, "warning", why)
            return
        try:
            names = [j.name for j in s.jobs()]
        except KeyError as e:
            set_status(self.sync, "warning", str(e).strip("'\""))
            return
        cur = self.job_combo.currentData()
        self.job_combo.blockSignals(True)
        self.job_combo.clear()
        for n in names:
            self.job_combo.addItem(f"Job: {n}", n)
        i = self.job_combo.findData(cur)
        self.job_combo.setCurrentIndex(i if i >= 0 else 0)
        self.job_combo.setVisible(len(names) > 0)
        self.job_combo.blockSignals(False)
        self._show_job()

    def _show_job(self):
        s, job = self.prop.s, self.job_combo.currentData()
        if s is None or not job:
            return
        p = next(j.protocol for j in s.jobs() if j.name == job)
        self.state.protocol = p
        self._load_protocol(p)
        self._save()
        self._render_inspector(None)
        edited = " (edited)" if job in s.edited else ""
        set_status(self.sync, "ok", f"{s.proto.name}: job {job}{edited}, {len(p.stages())} stages, "
                                    f"{p.simulated_time_ps() / 1000:.2f} ns of MD")

    def plugin_stages(self) -> list[tuple[str, str]]:
        """(kind, title) of the stages the enabled plugins add."""
        from molforge.core import plugins as pl
        return [(r.id, r.title) for s in pl.sources() if s.status == "enabled" for r in s.registered
                if r.kind == "stages"]

    def refresh_plugin_stages(self):
        self.plugin_stage_menu.clear()
        found = self.plugin_stages()
        for kind, title in found:
            self.plugin_stage_menu.addAction(title, lambda k=kind: self.add_stage(k))
        self.plugin_stage_btn.setVisible(bool(found))

    def add_stage(self, kind: str):
        if self.state.protocol is None:
            set_status(self.sync, "warning", "Create a protocol first.")
            return
        self.state.protocol.add(kind)
        self._regenerate()
        self.stage_list.setCurrentRow(len(self.state.protocol.blocks) - 1)

    def remove_stage(self):
        row = self.stage_list.currentRow()
        if self.state.protocol and 0 <= row < len(self.state.protocol.blocks):
            del self.state.protocol.blocks[row]
            self._regenerate()

    def _reordered(self, *args):
        p = self.state.protocol
        ids = [self.stage_list.item(i).data(Qt.ItemDataRole.UserRole) for i in range(self.stage_list.count())]
        by_id = {id(b): b for b in p.blocks}
        p.blocks = [by_id[i] for i in ids]
        self._regenerate()

    def select_stage_index(self, stage_index: int):
        """From the thermodynamic path: stage_index counts Stage objects only."""
        p = self.state.protocol
        if not p:
            return
        stages = [k for k, b in enumerate(p.blocks) if isinstance(b, Stage)]
        if 0 <= stage_index < len(stages):
            self.stage_list.setCurrentRow(stages[stage_index])

    # ---- validation
    def validate(self):
        files, proj = self.state.files, self.state.project
        if not files:
            return
        try:
            wf.check_local_route(files)
        except wf.NoLocalRoute as e:
            set_status(self.validation, "error", f"Not checked here: {e}")
            self.status.emit("Validation not possible here")
            return
        # 2026-11-30 report: rmtree raised PermissionError in a OneDrive folder; fresh_dir empties and reuses it
        vdir = fresh_dir(proj.path(".molforge", "cache", "validate"))
        for f in (files.data, files.params):
            shutil.copy2(f, vdir / f.name)
        shutil.copy2(files.protocol, vdir / "in.protocol")

        def work(report, cancelled):
            return engine.validate(vdir, "in.protocol")

        def done(v):
            if v.ok:
                set_status(self.validation, "ok", f"Dry run (lmp -skiprun) passed · {len(v.warnings)} warnings · "
                                                  f"{self.state.protocol.simulated_time_ps():.1f} ps of MD")
            else:
                set_status(self.validation, "error", "Dry run failed:\n" + "\n".join(v.errors[:5]))
            self.status.emit("Validation " + ("passed" if v.ok else "failed"))

        set_status(self.validation, "info", "Running lmp -skiprun…")
        self.tasks.start(work, "Validate protocol (-skiprun)", None, done,
                         lambda m: set_status(self.validation, "error", m.splitlines()[0]))
