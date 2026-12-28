"""Help › Report a Problem… and the dialog for an uncaught error (Phase 5.6, the beta).

The installed window has no console: an error in a button's handler used to vanish. Now it is logged
(``core.diagnostics``) and this dialog says what happened, with the details and a way to send them. The report
dialog shows every file the report will hold before it is written, so the user sees exactly what they send.
"""
from __future__ import annotations

import time

from PySide6.QtCore import QObject, Qt, QTimer, Signal
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QHBoxLayout,
    QListWidget,
    QPlainTextEdit,
    QPushButton,
    QSplitter,
    QVBoxLayout,
    QWidget,
)

from molforge.core import diagnostics

from .widgets.common import label


class ReportDialog(QDialog):
    """A note from the user, the list of files with a preview of each, and Save Report…"""

    def __init__(self, parent=None, error: tuple[str, str] | None = None):
        super().__init__(parent)
        self.setWindowTitle("Report a Problem")
        self.resize(820, 560)
        self.error = error
        self.saved = None
        v = QVBoxLayout(self)
        v.addWidget(label("Describe what you were doing and what went wrong. MolForge adds its version, your system, "
                          "the programs it found, the plugins and its log. Cluster settings, SSH files and "
                          "allocations are never included, and your home folder and user name are replaced.",
                          "secondary"))
        self.note = QPlainTextEdit()
        self.note.setPlaceholderText("What were you doing? What did you expect, and what happened instead?")
        self.note.setAccessibleName("Your note")
        self.note.setFixedHeight(96)
        v.addWidget(self.note)
        v.addWidget(label("What the report holds (select a file to read it):", "caption"))
        split = QSplitter(Qt.Orientation.Horizontal)
        self.files = QListWidget()
        self.files.setAccessibleName("Files in the report")
        self.preview = QPlainTextEdit()
        self.preview.setReadOnly(True)
        self.preview.setAccessibleName("File preview")
        split.addWidget(self.files)
        split.addWidget(self.preview)
        split.setSizes([220, 600])
        v.addWidget(split, 1)
        self.files.currentTextChanged.connect(self._show)
        bb = QDialogButtonBox()
        self.open_logs = QPushButton("Open Log Folder")
        self.open_logs.clicked.connect(self._open_log_folder)
        bb.addButton(self.open_logs, QDialogButtonBox.ButtonRole.ResetRole)
        self.save_btn = bb.addButton("Save Report…", QDialogButtonBox.ButtonRole.AcceptRole)
        self.save_btn.setDefault(True)
        bb.addButton(QDialogButtonBox.StandardButton.Cancel)
        bb.accepted.connect(self.save)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self.refresh()

    def _extra(self) -> dict[str, str]:
        if not self.error:
            return {}
        return {"error.txt": f"{self.error[0]}\n\n{self.error[1]}"}

    def refresh(self):
        self.entries = diagnostics.report_entries(self.note.toPlainText(), self._extra())
        cur = self.files.currentItem().text() if self.files.currentItem() else "note.txt"
        self.files.clear()
        self.files.addItems(list(self.entries))
        hits = self.files.findItems(cur, Qt.MatchFlag.MatchExactly)
        self.files.setCurrentItem(hits[0] if hits else self.files.item(0))

    def _show(self, name: str):
        if name == "note.txt":
            self.entries[name] = diagnostics.scrub(self.note.toPlainText().strip() or "(no note)") + "\n"
        self.preview.setPlainText(self.entries.get(name, ""))

    def _open_log_folder(self):
        from PySide6.QtCore import QUrl
        from PySide6.QtGui import QDesktopServices
        d = diagnostics.log_dir()
        d.mkdir(parents=True, exist_ok=True)
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(d)))

    def save(self, path: str | None = None):
        if path is None:
            path, _ = QFileDialog.getSaveFileName(self, "Save Report", str(diagnostics.default_report_path()),
                                                  "Zip archives (*.zip)")
            if not path:
                return None
        self.saved = diagnostics.report(path, self.note.toPlainText(), self._extra())
        self.accept()
        return self.saved


class ErrorRelay(QObject):
    """Brings ``diagnostics`` errors (from any thread) to the window's thread, and shows one dialog at a time: errors
    that arrive while it is open are counted, not stacked."""

    error = Signal(str, str)

    def __init__(self, window: QWidget):
        super().__init__(window)
        self.window = window
        self.dialog = None
        self.pending = 0
        self.last: tuple[str, str] | None = None
        self.error.connect(self._show, Qt.ConnectionType.QueuedConnection)

    def __call__(self, summary: str, details: str):
        self.error.emit(summary, details)

    def _show(self, summary: str, details: str):
        self.last = (summary, details)
        if self.dialog is not None and self.dialog.isVisible():
            self.pending += 1
            self.dialog.more.setText(f"{self.pending} more error{'s' if self.pending != 1 else ''} since; all are "
                                     "in the log.")
            self.dialog.more.show()
            return
        self.pending = 0
        self.dialog = ErrorDialog(self.window, summary, details)
        self.dialog.open()
        log = getattr(self.window, "_log", None)
        if callable(log):
            QTimer.singleShot(0, lambda: log(f"Error: {summary} (details in Help › Report a Problem…)"))


class ErrorDialog(QDialog):
    def __init__(self, parent, summary: str, details: str):
        super().__init__(parent)
        self.setWindowTitle("Something Went Wrong")
        self.summary, self.details = summary, details
        self.resize(640, 260)
        v = QVBoxLayout(self)
        v.addWidget(label("MolForge hit an error it did not expect. Your project is not changed by this, but the "
                          "last action may not have finished.", "secondary"))
        v.addWidget(label(summary, "headline"))
        self.more = label("", "caption")
        self.more.hide()
        v.addWidget(self.more)
        self.text = QPlainTextEdit(details)
        self.text.setReadOnly(True)
        self.text.setAccessibleName("Error details")
        self.text.hide()
        v.addWidget(self.text, 1)
        row = QHBoxLayout()
        self.toggle = QPushButton("Show Details")
        self.toggle.clicked.connect(self._toggle)
        row.addWidget(self.toggle)
        row.addStretch(1)
        self.report_btn = QPushButton("Report a Problem…")
        self.report_btn.clicked.connect(self.report)
        close = QPushButton("Close")
        close.setDefault(True)
        close.clicked.connect(self.accept)
        row.addWidget(self.report_btn)
        row.addWidget(close)
        v.addLayout(row)
        self.stamp = time.strftime("%H:%M:%S")

    def _toggle(self):
        show = not self.text.isVisible()
        self.text.setVisible(show)
        self.toggle.setText("Hide Details" if show else "Show Details")
        self.resize(self.width(), 520 if show else 260)

    def report(self):
        self.accept()
        d = ReportDialog(self.parent(), error=(self.summary, self.details))
        self.report_dialog = d
        d.open()
        return d
