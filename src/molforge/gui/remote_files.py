"""Per-job remote file list (decision 2026-11-16; the full two-pane SFTP browser is Phase 4/5).

It browses a cluster job's run folder and its sub-folders, never above them. Actions:
* **Download** into ``results/<job id>/``, as Fetch does. Chunked, with progress in Activity; it can
  be cancelled there and never leaves a partial file.
* **Open Log**: a read-only viewer of the last 4 MB, refreshed on demand.
* **Open in Editor**: downloads a local copy into ``.molforge/cache/remote/<job id>/`` and opens it
  in the system editor. It is read-only by design: edits are not uploaded, because a submitted
  job's inputs are hash-locked (ADR-0010).
* **Open Terminal Here**: a shell in that folder, on the same connection.
"""
from __future__ import annotations

import os
import time
from pathlib import Path, PurePosixPath

from PySide6.QtCore import Qt, QUrl, Signal
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QDialog,
    QHBoxLayout,
    QPlainTextEdit,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from molforge.core.remote import bundle as rbundle
from molforge.core.remote.profile import ClusterProfile

from .widgets.common import button, label, set_status

EDITOR_MAX = 20 << 20        # bytes: larger files are downloaded, not opened in an editor
LOG_TAIL = 4 << 20


def human(n: int) -> str:
    for unit in ("B", "KB", "MB", "GB"):
        if n < 1024 or unit == "GB":
            return f"{n:.0f} {unit}" if unit == "B" else f"{n:.1f} {unit}"
        n /= 1024
    return str(n)


class LogViewer(QDialog):
    """Read-only, monospace view of a remote file's tail."""

    def __init__(self, parent, title: str, theme):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.resize(900, 600)
        v = QVBoxLayout(self)
        self.text = QPlainTextEdit()
        self.text.setReadOnly(True)
        self.text.setFont(theme.mono_font())
        self.text.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.text.setAccessibleName(title)
        v.addWidget(self.text, 1)
        row = QHBoxLayout()
        self.info = label("", "caption")
        row.addWidget(self.info, 1)
        self.refresh_btn = button("Refresh")
        row.addWidget(self.refresh_btn)
        close = button("Close")
        close.clicked.connect(self.close)
        row.addWidget(close)
        v.addLayout(row)

    def show_text(self, text: str, info: str) -> None:
        sb = self.text.verticalScrollBar()
        at_end = sb.value() >= sb.maximum() - 2
        self.text.setPlainText(text)
        if at_end or not self.isVisible():
            sb.setValue(sb.maximum())
        self.info.setText(info)


class RemoteFilesPanel(QWidget):
    clone_requested = Signal(str)           # job id
    terminal_requested = Signal(object, str)      # (ClusterProfile, remote folder)

    def __init__(self, state, tasks, theme, session_fn):
        super().__init__()
        self.state, self.tasks, self.theme = state, tasks, theme
        self.session_fn = session_fn               # (profile, why) -> RemoteSession; call from workers only
        self.row: dict | None = None
        self.profile: ClusterProfile | None = None
        self.root = self.cwd = ""
        self._busy = False
        self._viewers: list[LogViewer] = []
        v = QVBoxLayout(self)
        v.setContentsMargins(12, 0, 0, 0)
        head = QHBoxLayout()
        head.addWidget(label("Remote Files", "headline"))
        head.addStretch(1)
        self.up_btn = button("Up", tooltip="Parent folder (not above the job folder)")
        self.up_btn.clicked.connect(self.go_up)
        self.refresh_btn = button("Refresh", tooltip="List this folder again")
        self.refresh_btn.clicked.connect(self.refresh)
        head.addWidget(self.up_btn)
        head.addWidget(self.refresh_btn)
        v.addLayout(head)
        self.where = label("Select a cluster job to see its run folder.", "caption")
        self.where.setWordWrap(True)
        self.where.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        v.addWidget(self.where)
        self.tree = QTreeWidget()
        self.tree.setColumnCount(3)
        self.tree.setHeaderLabels(["Name", "Size", "Modified"])
        self.tree.setRootIsDecorated(False)
        self.tree.setSelectionMode(QTreeWidget.SelectionMode.ExtendedSelection)
        self.tree.setAccessibleName("Remote files")
        self.tree.itemDoubleClicked.connect(self._activated)
        self.tree.itemSelectionChanged.connect(self._update_buttons)
        v.addWidget(self.tree, 1)
        row = QHBoxLayout()
        self.dl_btn = button("Download", tooltip="Copy the selected files into results/<job id>/")
        self.dl_btn.clicked.connect(self.download_selected)
        self.log_btn = button("Open Log", tooltip="View the tail of the selected file, or of log.lammps")
        self.log_btn.clicked.connect(lambda _=False: self.open_log())
        self.edit_btn = button("Open in Editor", tooltip="Open a local, read-only copy in your editor; edits are "
                                                         "not uploaded")
        self.edit_btn.clicked.connect(self.open_in_editor)
        self.term_btn = button("Open Terminal Here", tooltip="A shell in this folder, on the same connection")
        self.term_btn.clicked.connect(lambda: self.profile and self.terminal_requested.emit(self.profile, self.cwd))
        self.clone_btn = button("Clone as New Job", tooltip="Copy this job's inputs into the project as a new "
                                                            "protocol you can edit. The job itself is not changed.")
        self.clone_btn.clicked.connect(lambda: self.row and self.clone_requested.emit(self.row["id"]))
        for b in (self.dl_btn, self.log_btn, self.edit_btn, self.term_btn, self.clone_btn):
            row.addWidget(b)
        row.addStretch(1)
        v.addLayout(row)
        self.status = label("", "caption")
        self.status.setWordWrap(True)
        v.addWidget(self.status)
        self._update_buttons()

    # ---- job selection
    def set_job(self, row: dict | None) -> None:
        if row is not None and not (row.get("profile") and row.get("remote_dir")):
            row = None
        same = row is not None and self.row is not None and row["id"] == self.row["id"]
        self.row = row
        if row is None:
            self.profile, self.root, self.cwd = None, "", ""
            self.tree.clear()
            self.where.setText("Select a cluster job to see its run folder.")
            self._update_buttons()
            return
        if same:
            return
        try:
            self.profile = ClusterProfile.load(row["profile"])
        except FileNotFoundError:
            self.profile = None
            set_status(self.status, "warning", f"Cluster profile {row['profile']} no longer exists.")
            return
        self.root = self.cwd = row["remote_dir"]
        self.tree.clear()
        self._update_buttons()
        if rbundle.is_bundle(row):
            # a job bundle: MolForge has not connected for it and must not start to on a mere selection
            self.where.setText(f"{self.profile.alias}: {self.root}")
            set_status(self.status, "info", "You run this job yourself from its bundle. Its folder is listed only "
                                            "when you press Refresh, which signs in to the cluster.")
            return
        self.refresh()

    def _rel(self, path: str) -> str:
        return str(PurePosixPath(path).relative_to(self.root))

    def _update_buttons(self) -> None:
        has = self.profile is not None
        files = [it for it in self.tree.selectedItems() if not it.data(0, Qt.ItemDataRole.UserRole + 1)]
        self.up_btn.setEnabled(has and self.cwd != self.root)
        self.refresh_btn.setEnabled(has)
        self.dl_btn.setEnabled(has and bool(files))
        self.edit_btn.setEnabled(has and len(files) == 1)
        self.log_btn.setEnabled(has)
        self.term_btn.setEnabled(has)
        self.clone_btn.setEnabled(self.row is not None)

    # ---- listing
    def refresh(self) -> None:
        if self.profile is None or self._busy:
            return
        p, path, jid = self.profile, self.cwd, self.row["id"]
        self._busy = True
        self.where.setText(f"{p.alias}:{path}")

        def work(report, cancelled):
            return self.session_fn(p, f"MolForge is listing job {jid}'s folder on {p.alias}.").listdir(path)

        def done(entries):
            self._busy = False
            if self.row is None or self.row["id"] != jid or self.cwd != path:
                return                                   # the selection moved on meanwhile
            self.tree.clear()
            for e in entries:
                it = QTreeWidgetItem([e.name + ("/" if e.is_dir else ""), "" if e.is_dir else human(e.size),
                                      time.strftime("%Y-%m-%d %H:%M", time.localtime(e.mtime)) if e.mtime else ""])
                it.setData(0, Qt.ItemDataRole.UserRole, e.path)
                it.setData(0, Qt.ItemDataRole.UserRole + 1, e.is_dir)
                it.setData(1, Qt.ItemDataRole.UserRole, e.size)
                it.setTextAlignment(1, Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                self.tree.addTopLevelItem(it)
            for c in range(3):
                self.tree.resizeColumnToContents(c)
            set_status(self.status, "info", f"{len(entries)} item(s)")
            self._update_buttons()

        def failed(msg):
            self._busy = False
            set_status(self.status, "error", msg.splitlines()[0])

        self.tasks.start(work, f"List {jid} on {p.alias}", None, done, failed)

    def _activated(self, item: QTreeWidgetItem, _col: int) -> None:
        if item.data(0, Qt.ItemDataRole.UserRole + 1):
            self.cwd = item.data(0, Qt.ItemDataRole.UserRole)
            self.refresh()
        else:
            self.open_log(item.data(0, Qt.ItemDataRole.UserRole))

    def go_up(self) -> None:
        if self.cwd != self.root:
            self.cwd = str(PurePosixPath(self.cwd).parent)
            self.refresh()

    def _selected_files(self) -> list[tuple[str, int]]:
        return [(it.data(0, Qt.ItemDataRole.UserRole), int(it.data(1, Qt.ItemDataRole.UserRole) or 0))
                for it in self.tree.selectedItems() if not it.data(0, Qt.ItemDataRole.UserRole + 1)]

    # ---- actions
    def _download(self, items: list[tuple[str, int]], dest_root: Path, title: str, on_done) -> None:
        p, jid = self.profile, self.row["id"]

        def work(report, cancelled):
            s = self.session_fn(p, f"MolForge is downloading files of job {jid} from {p.alias}.")
            out = []
            total = sum(sz for _, sz in items) or 1
            base = 0
            for path, size in items:
                rel = self._rel(path)
                dest = dest_root.joinpath(*PurePosixPath(rel).parts)
                s.download(path, dest, progress=lambda d, t, b=base, r=rel: report(
                    f"{r}: {human(d)} of {human(t)} ({100 * (b + d) / total:.0f} % of {len(items)} file(s))"),
                    cancelled=cancelled)
                base += size
                out.append(dest)
            return out

        def failed(msg):
            first = msg.splitlines()[0]
            set_status(self.status, "warning" if "DownloadCancelled" in first else "error",
                       "Download cancelled; no partial files were kept." if "DownloadCancelled" in first else first)

        set_status(self.status, "info", f"{title}… (progress and Cancel in Activity)")
        self.tasks.start(work, f"{title} ({jid})", lambda m: set_status(self.status, "info", str(m)), on_done, failed)

    def download_selected(self) -> None:
        items, proj = self._selected_files(), self.state.project
        if not items or proj is None:
            return
        dest = proj.path("results", self.row["id"])
        self._download(items, dest, "Download", lambda out: set_status(
            self.status, "ok", f"Downloaded {len(out)} file(s) into results/{self.row['id']}/"))

    def open_in_editor(self) -> None:
        items, proj = self._selected_files(), self.state.project
        if len(items) != 1 or proj is None:
            return
        path, size = items[0]
        if size > EDITOR_MAX:
            set_status(self.status, "warning", f"{PurePosixPath(path).name} is {human(size)}, too large to open in "
                                               f"an editor (limit {human(EDITOR_MAX)}). Use Download.")
            return
        cache = proj.path(".molforge", "cache", "remote", self.row["id"])

        def opened(out):
            f = out[0]
            try:
                os.chmod(f, 0o444)                      # a copy: make the read-only intent visible
            except OSError:
                pass
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(f)))
            set_status(self.status, "ok", f"Opened a local copy of {f.name}. Edits stay on this PC and are not "
                                          "uploaded (the job's inputs are hash-locked).")

        for f in [cache.joinpath(*PurePosixPath(self._rel(path)).parts)]:
            if f.exists():
                os.chmod(f, 0o644)                      # replace the previous read-only copy
        self._download(items, cache, "Open in Editor", opened)

    def open_log(self, path: str | None = None) -> None:
        if self.profile is None:
            return
        if not path:
            sel = self._selected_files()
            path = sel[0][0] if len(sel) == 1 else str(PurePosixPath(self.root) / "log.lammps")
        p, name = self.profile, PurePosixPath(path).name
        viewer = LogViewer(self, f"{name} — {p.alias}:{PurePosixPath(path).parent}", self.theme)
        self._viewers.append(viewer)
        viewer.finished.connect(lambda *_: self._viewers.remove(viewer) if viewer in self._viewers else None)

        def load():
            def work(report, cancelled):
                s = self.session_fn(p, f"MolForge is reading {name} on {p.alias}.")
                parent = str(PurePosixPath(path).parent)
                size = next((e.size for e in s.listdir(parent) if e.name == name), None)
                if size is None:
                    return None, 0
                start = max(0, size - LOG_TAIL)
                return s.read_from(path, start).decode("utf-8", "replace"), size

            def done(res):
                text, size = res
                if text is None:
                    viewer.show_text("", f"{name} does not exist (yet).")
                    return
                viewer.show_text(text, f"{human(size)}" + (f"; showing the last {human(LOG_TAIL)}"
                                                            if size > LOG_TAIL else "")
                                 + f"; read {time.strftime('%H:%M:%S')}")

            self.tasks.start(work, f"Read {name}", None, done, lambda m: viewer.show_text("", m.splitlines()[0]))

        viewer.refresh_btn.clicked.connect(load)
        viewer.show()
        load()
