"""Window › Tools Setup… (Phase 5.5): the programs MolForge runs, their licences, and installing the missing ones.

The installed MolForge carries no GPL or LGPL program (user decision, 2026-11-27): this window gets them, each from a
pinned source checked against its sha256 (``core/toolsetup.py``), into MolForge's tools folder. LAMMPS and ORCA are
installed with their own installers; the window links to them.
"""
from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt, QUrl
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QHBoxLayout,
    QHeaderView,
    QPlainTextEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from molforge.core import tools, toolsetup

from ..widgets.common import button, label, set_status


class ToolsSetupDialog(QDialog):
    def __init__(self, tasks, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Tools Setup")
        self.setMinimumSize(900, 520)
        self.tasks = tasks
        self.running = None
        v = QVBoxLayout(self)
        intro = label("MolForge runs these programs. Those it can fetch are downloaded from pinned sources and "
                      f"checked against their checksums, into {tools.tools_dir()}. LAMMPS and ORCA come with their own "
                      "installers.", "secondary")
        intro.setWordWrap(True)
        v.addWidget(intro)
        self.table = QTableWidget(0, 6)
        self.table.setHorizontalHeaderLabels(["Program", "For", "Licence", "Status", "Download", ""])
        hh = self.table.horizontalHeader()
        hh.setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        hh.setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        self.table.verticalHeader().setVisible(False)
        self.table.setTextElideMode(Qt.TextElideMode.ElideRight)
        self.table.setAccessibleName("Programs MolForge runs")
        v.addWidget(self.table, 1)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumHeight(110)
        self.log.setAccessibleName("Installation progress")
        v.addWidget(self.log)
        self.msg = label("", "caption")
        self.msg.setWordWrap(True)
        v.addWidget(self.msg)
        row = QHBoxLayout()
        self.all_btn = button("Install Missing Essentials", "prominent")
        self.all_btn.clicked.connect(self.install_missing)
        self.file_btn = button("Install from File…", tooltip="The AmberTools pack, from a file you were given")
        self.file_btn.clicked.connect(self.install_pack_dialog)
        row.addWidget(self.all_btn)
        row.addWidget(self.file_btn)
        row.addStretch(1)
        v.addLayout(row)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self.fill()

    def fill(self):
        rows = toolsetup.items()
        self.table.setRowCount(len(rows))
        self.buttons: dict[str, QPushButton] = {}
        for k, it in enumerate(rows):
            t = it.tool()
            status = "Found" if t.ok else ("Missing (needed)" if it.essential else "Not installed (optional)")
            for c, text in enumerate((it.title, it.purpose, it.licence, status, it.size)):
                cell = QTableWidgetItem(text)
                cell.setFlags(cell.flags() & ~Qt.ItemFlag.ItemIsEditable)
                cell.setToolTip(str(t.path) if (c == 3 and t.ok) else text)
                self.table.setItem(k, c, cell)
            if it.how == "external":
                b = QPushButton("Open Website")
                b.clicked.connect(lambda _=False, u=it.link: QDesktopServices.openUrl(QUrl(u)))
            elif it.how == "bundled":
                b = None
            else:
                b = QPushButton(("Rebuild" if t.ok else "Build") if it.how == "build" else
                                ("Reinstall" if t.ok else "Install"))
                b.clicked.connect(lambda _=False, i=it.id: self.install([i]))
            if b is not None:
                b.setAccessibleName(f"{b.text()} {it.title}")
                self.buttons[it.id] = b
                self.table.setCellWidget(k, 5, b)
        self.table.resizeColumnToContents(0)
        self.table.resizeColumnToContents(3)
        missing = toolsetup.missing_essentials()
        set_status(self.msg, "warning" if missing else "ok",
                   ("Needed and missing: " + ", ".join(m.title for m in missing)) if missing
                   else "Everything MolForge needs is here.")
        self.all_btn.setEnabled(any(m.how not in ("external", "bundled") for m in missing) and self.running is None)

    def _say(self, m):
        self.log.appendPlainText(str(m))

    def install(self, ids: list[str]):
        if self.running is not None:
            return None

        def work(report, cancelled):
            for i in ids:
                report(f"{i}: installing…")
                toolsetup.install(i, report=report, cancelled=cancelled)
                report(f"{i}: done")
            return ids

        def finished(_res=None):
            self.running = None
            self.fill()

        def failed(m):
            self._say("failed: " + m.splitlines()[0])
            finished()
        self.running = self.tasks.start(work, "Install tools", self._say, finished, failed)
        self.fill()
        return self.running

    def install_missing(self):
        return self.install([m.id for m in toolsetup.missing_essentials() if m.how not in ("external", "bundled")])

    def install_pack(self, path: Path):
        try:
            dest = toolsetup.install_pack_file(path)
        except toolsetup.SetupError as e:
            set_status(self.msg, "error", str(e))
            return None
        self._say(f"AmberTools pack installed into {dest}")
        for f in (tools.amberhome,):
            if hasattr(f, "cache_clear"):
                f.cache_clear()
        self.fill()
        return dest

    def install_pack_dialog(self):
        p, _ = QFileDialog.getOpenFileName(self, "Install from File", "", "MolForge tool pack (*.zip)")
        if p:
            self.install_pack(Path(p))
