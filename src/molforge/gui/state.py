"""Shared application state with change signals (views observe it; the core stays Qt-free)."""
from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QObject, QTimer, Signal

from molforge.core import session
from molforge.core.ff.gaff import TypingResult
from molforge.core.model import CommandStack, System
from molforge.core.project import Project
from molforge.core.protocol.script import Protocol
from molforge.core.workflow import ProjectFiles


class AppState(QObject):
    project_changed = Signal()
    molecule_changed = Signal()      # structure or positions
    typing_changed = Signal()
    box_changed = Signal()
    protocol_changed = Signal()
    job_changed = Signal()
    files_changed = Signal()
    restored = Signal(object)        # session.ProjectState, after a project was reopened
    saved = Signal(str)              # short description, for the log

    def __init__(self):
        super().__init__()
        self.project: Project | None = None
        self.molecule: System | None = None
        self.undo: CommandStack | None = None
        self.typing: TypingResult | None = None
        self.box: System | None = None
        self.box_info: dict = {}
        self.protocol: Protocol | None = None
        self.files: ProjectFiles | None = None
        self.job = None
        self.job_dir: Path | None = None
        self._restoring = False
        # Autosave the working state into the project (structures/*.cjson, system/system.cjson,
        # .molforge/session.json) shortly after each structural change, so reopening restores it.
        self._autosave = QTimer(self)
        self._autosave.setSingleShot(True)
        self._autosave.setInterval(300)
        self._autosave.timeout.connect(self.persist)
        for sig in (self.molecule_changed, self.typing_changed, self.box_changed):
            sig.connect(self._schedule_save)

    def set_project(self, p: Project) -> None:
        self.project = p
        type(p).active = p                       # the project whose accepted parameters typing reads (ff/boron.py)
        self.project_changed.emit()

    def set_molecule(self, s: System) -> None:
        self.molecule = s
        self.undo = CommandStack(s)
        self.typing = None
        self.box = None
        self.box_info = {}
        self.molecule_changed.emit()
        self.typing_changed.emit()
        self.box_changed.emit()

    # ---- persistence
    def _schedule_save(self) -> None:
        if self.project is not None and not self._restoring:
            self._autosave.start()

    def persist(self) -> None:
        if self.project is None or self.molecule is None:
            return
        session.save(self.project, self.molecule, self.box, self.box_info, self.typing)
        self.saved.emit("state saved to structures/ and system/")

    def flush(self) -> None:
        """Write a pending autosave now (on quit or before switching projects)."""
        if self._autosave.isActive():
            self._autosave.stop()
            self.persist()

    def restore(self, st: session.ProjectState) -> None:
        """Adopt a reopened project's state without the resets that ``set_molecule`` performs."""
        self._restoring = True
        try:
            self.molecule = st.molecule
            self.undo = CommandStack(st.molecule) if st.molecule is not None else None
            self.typing = st.typing
            self.box, self.box_info = st.box, dict(st.box_info)
            self.protocol, self.files = st.protocol, st.files
            self.job, self.job_dir = None, st.last_job_dir
            for sig in (self.molecule_changed, self.typing_changed, self.box_changed, self.protocol_changed,
                        self.files_changed):
                sig.emit()
            self.restored.emit(st)
            if st.last_job_dir is not None:
                self.job_changed.emit()
        finally:
            self._restoring = False
