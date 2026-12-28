"""Code module: every generated file, editable (files are the source of truth, ADR-0005)."""
from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QDir, Qt, Signal
from PySide6.QtWidgets import QFileSystemModel, QHBoxLayout, QPlainTextEdit, QSplitter, QTreeView, QVBoxLayout, QWidget

from ..widgets.common import LammpsHighlighter, label, set_status


class CodeView(QWidget):
    title = "Code"
    status = Signal(str)
    primary_text = "Save File"

    def __init__(self, state, tasks, theme):
        super().__init__()
        self.state, self.theme = state, theme
        self.current: Path | None = None
        root = QHBoxLayout(self)
        root.setContentsMargins(16, 12, 16, 12)
        split = QSplitter(Qt.Orientation.Horizontal)
        root.addWidget(split)
        self.model = QFileSystemModel()
        self.model.setFilter(QDir.Filter.AllDirs | QDir.Filter.Files | QDir.Filter.NoDotAndDotDot)
        self.tree = QTreeView()
        self.tree.setModel(self.model)
        for c in (1, 2, 3):
            self.tree.hideColumn(c)
        self.tree.setHeaderHidden(True)
        self.tree.setAccessibleName("Project files")
        self.tree.clicked.connect(self.open_index)
        split.addWidget(self.tree)
        right = QWidget()
        rv = QVBoxLayout(right)
        rv.setContentsMargins(8, 0, 0, 0)
        self.chip = label("Open a file from the project.", "caption")
        rv.addWidget(self.chip)
        self.editor = QPlainTextEdit()
        self.editor.setFont(theme.mono_font())
        self.editor.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.editor.setAccessibleName("File editor")
        self.hl = LammpsHighlighter(self.editor.document(), theme)
        self.editor.modificationChanged.connect(self._mod)
        rv.addWidget(self.editor, 1)
        split.addWidget(right)
        split.setSizes([280, 900])
        state.project_changed.connect(self.set_root)
        state.files_changed.connect(self.set_root)

    def set_root(self):
        if self.state.project:
            r = str(self.state.project.root)
            self.model.setRootPath(r)
            self.tree.setRootIndex(self.model.index(r))

    def open_index(self, idx):
        p = Path(self.model.filePath(idx))
        if p.is_file() and p.stat().st_size < 5_000_000:
            self.open(p)

    def open(self, p: Path):
        self.current = p
        try:
            self.editor.setPlainText(p.read_text(encoding="utf-8", errors="replace"))
        except OSError as e:
            set_status(self.chip, "error", str(e))
            return
        self.editor.document().setModified(False)
        self._mod(False)
        self.status.emit(f"Opened {p.name}")

    def _mod(self, modified: bool):
        if self.current and self.state.project:
            rel = self.current.relative_to(self.state.project.root) if self.current.is_relative_to(self.state.project.root) else self.current
            self.chip.setText(f"▤ {rel}" + ("  ● modified" if modified else ""))

    def primary_enabled(self) -> bool:
        return self.current is not None

    def primary(self):
        if self.current:
            self.current.write_text(self.editor.toPlainText(), encoding="utf-8", newline="\n")
            self.editor.document().setModified(False)
            self.status.emit(f"Saved {self.current.name}")
