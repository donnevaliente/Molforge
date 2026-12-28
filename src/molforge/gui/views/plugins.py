"""Window › Plugins and the prompt for new plugins (ADR-0027).

A plugin is Python code that runs with the user's permissions, so a source found for the first time, or changed since
it was enabled, stays disabled until the user enables it here, having seen its name and where its code is.
"""
from __future__ import annotations

from PySide6.QtCore import Qt, QUrl, Signal
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QCheckBox,
    QDialog,
    QDialogButtonBox,
    QHBoxLayout,
    QHeaderView,
    QMessageBox,
    QPlainTextEdit,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from molforge.core import plugins as pl

from ..widgets.common import button, label

STATUS_TEXT = {"new": "New: not enabled", "changed": "Changed since enabled: not enabled", "disabled": "Disabled",
               "enabled": "Enabled", "failed": "Failed to load"}
TRUST_NOTE = "A plugin is Python code that runs with your permissions. Enable only plugins you trust."


def _adds(s: pl.Source) -> str:
    if s.registered:
        return ", ".join(f"{pl.KIND_TITLES.get(r.kind, r.kind)}: {r.title}" for r in s.registered)
    group = next((k for k, g in pl.GROUPS.items() if g == s.group), "")
    return pl.KIND_TITLES.get(group, "Plugins (drop-in file)") + " (not loaded)"


def confirm_enable(parent, s: pl.Source) -> bool:
    """Ask before a source's code runs for the first time (or after it changed)."""
    origin = f"{s.kind} of {s.distribution} {s.version}" if s.distribution else s.kind
    box = QMessageBox(QMessageBox.Icon.Question, "Enable Plugin?",
                      f"Enable the plugin “{s.name}”?", QMessageBox.StandardButton.Cancel, parent)
    box.setInformativeText(f"{origin}\n{s.path}\n\n{TRUST_NOTE}")
    ok = box.addButton("Enable", QMessageBox.ButtonRole.AcceptRole)
    box.setDefaultButton(QMessageBox.StandardButton.Cancel)
    box.exec()
    return box.clickedButton() is ok


class PluginsDialog(QDialog):
    """Every plugin source, its status and what it adds, with a switch each. ``changed`` fires after a decision."""
    changed = Signal()

    def __init__(self, parent=None, confirm=confirm_enable):
        super().__init__(parent)
        self.setWindowTitle("Plugins")
        self.setMinimumSize(760, 420)
        self._confirm = confirm
        v = QVBoxLayout(self)
        intro = label(f"Plugin API {pl.API_LABEL}. Plugins add protocol stages, analysis modifiers, file readers and "
                      "writers, job schedulers and force fields. " + TRUST_NOTE, "secondary")
        intro.setWordWrap(True)
        v.addWidget(intro)
        self.table = QTableWidget(0, 5)
        self.table.setHorizontalHeaderLabels(["On", "Plugin", "Adds", "Status", "Where"])
        hh = self.table.horizontalHeader()
        hh.setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        hh.setSectionResizeMode(4, QHeaderView.ResizeMode.Stretch)
        self.table.verticalHeader().setVisible(False)
        self.table.setWordWrap(False)
        self.table.setTextElideMode(Qt.TextElideMode.ElideMiddle)     # a path's start and its file name both show
        self.table.setAccessibleName("Plugins")
        v.addWidget(self.table, 1)
        self.empty = label("No plugins installed. Install a plugin package with pip, or put a .py file that lists its "
                           "classes in PLUGINS in the drop-in folder.", "caption")
        self.empty.setWordWrap(True)
        v.addWidget(self.empty)
        self.problems = QPlainTextEdit()
        self.problems.setReadOnly(True)
        self.problems.setMaximumHeight(90)
        self.problems.setAccessibleName("Plugin problems")
        v.addWidget(self.problems)
        row = QHBoxLayout()
        self.folder_lbl = label(f"Drop-in folder: {pl.drop_in_folder()}", "caption")
        row.addWidget(self.folder_lbl, 1)
        self.open_btn = button("Open Folder")
        self.open_btn.clicked.connect(self.open_folder)
        row.addWidget(self.open_btn)
        v.addLayout(row)
        self.note = label("Disabling a plugin takes effect the next time MolForge starts.", "caption")
        v.addWidget(self.note)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self.fill()

    def fill(self):
        sources = pl.sources()
        self.table.setRowCount(len(sources))
        self._boxes: list[QCheckBox] = []
        for k, s in enumerate(sources):
            cb = QCheckBox()
            cb.setChecked(s.status in ("enabled", "failed") and not s.needs_decision)
            cb.setAccessibleName(f"Enable {s.name}")
            cb.toggled.connect(lambda on, key=s.key, box=cb: self._toggle(key, on, box))
            holder = QWidget()
            hl = QHBoxLayout(holder)
            hl.setContentsMargins(8, 0, 0, 0)
            hl.addWidget(cb)
            self.table.setCellWidget(k, 0, holder)
            self._boxes.append(cb)
            ver = f" {s.version}" if s.version else ""
            status = STATUS_TEXT.get(s.status, s.status) + ("; uses deprecated API" if s.deprecations else "")
            for c, text in ((1, s.name + ver), (2, _adds(s)), (3, status), (4, s.path)):
                it = QTableWidgetItem(text)
                it.setFlags(it.flags() & ~Qt.ItemFlag.ItemIsEditable)
                tip = "\n".join(([s.error] if s.error else []) + list(s.deprecations.values()))
                it.setToolTip(text if c != 3 or not tip else tip)
                self.table.setItem(k, c, it)
        self.table.resizeColumnToContents(1)
        self.empty.setVisible(not sources)
        probs = [f"{p.origin}: {p.message}" for p in pl.problems()]
        probs += [f"{s.name}: {msg}" for s in sources for msg in s.deprecations.values()]
        self.problems.setPlainText("\n".join(probs) if probs else "No problems.")

    def _toggle(self, key: str, on: bool, box: QCheckBox):
        s = next(x for x in pl.sources() if x.key == key)
        if on and not self._confirm(self, s):
            box.blockSignals(True)
            box.setChecked(False)
            box.blockSignals(False)
            return
        pl.set_enabled(key, on)
        self.fill()
        self.changed.emit()

    def open_folder(self):
        f = pl.drop_in_folder()
        f.mkdir(parents=True, exist_ok=True)
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(f)))


class NewPluginsDialog(QDialog):
    """Shown at start-up when plugins were found that the user has not decided on. Nothing is ticked: each one runs
    only if the user ticks it and presses Enable Selected."""
    changed = Signal()

    def __init__(self, sources: list[pl.Source], parent=None):
        super().__init__(parent)
        self.setWindowTitle("New Plugins Found")
        self.setMinimumWidth(640)
        self.sources = sources
        v = QVBoxLayout(self)
        head = label(f"MolForge found {len(sources)} plugin{'s' if len(sources) != 1 else ''} you have not enabled. "
                     + TRUST_NOTE, "secondary")
        head.setWordWrap(True)
        v.addWidget(head)
        self.boxes: list[QCheckBox] = []
        for s in sources:
            origin = f"{s.kind} of {s.distribution} {s.version}" if s.distribution else s.kind
            cb = QCheckBox(f"{s.name}  ({origin}{', changed since you enabled it' if s.status == 'changed' else ''})")
            cb.setAccessibleName(f"Enable {s.name}")
            v.addWidget(cb)
            where = label(s.path, "caption")
            where.setWordWrap(True)
            where.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            where.setContentsMargins(24, 0, 0, 6)
            v.addWidget(where)
            self.boxes.append(cb)
        bb = QDialogButtonBox()
        self.enable_btn = bb.addButton("Enable Selected", QDialogButtonBox.ButtonRole.AcceptRole)
        self.keep_btn = bb.addButton("Keep All Disabled", QDialogButtonBox.ButtonRole.DestructiveRole)
        self.later_btn = bb.addButton("Decide Later", QDialogButtonBox.ButtonRole.RejectRole)
        self.later_btn.setDefault(True)
        self.enable_btn.clicked.connect(self.enable_selected)
        self.keep_btn.clicked.connect(self.keep_disabled)
        self.later_btn.clicked.connect(self.reject)
        v.addWidget(bb)
        v.addWidget(label("Window › Plugins changes this later.", "caption"))

    def enable_selected(self):
        """The ticked sources are enabled; the others are recorded as disabled (not asked again until they change)."""
        for s, cb in zip(self.sources, self.boxes, strict=True):
            pl.set_enabled(s.key, cb.isChecked())
        self.changed.emit()
        self.accept()

    def keep_disabled(self):
        for s in self.sources:
            pl.set_enabled(s.key, False)
        self.changed.emit()
        self.accept()
