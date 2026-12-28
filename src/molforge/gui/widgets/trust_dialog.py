"""Ask before a file that runs code is used (ADR-0056 A): a raw analysis script or a model file."""
from __future__ import annotations

from PySide6.QtWidgets import QMessageBox, QWidget

from molforge.core import trust

TITLES = {"script": "Run this analysis script?", "model": "Load this model file?"}
YES = {"script": "Run Script", "model": "Load Model"}


def ask_trust(parent: QWidget | None, err: trust.Untrusted) -> bool:
    """Show the file, its hash and what trusting it means. Cancel is the default; Yes adds the file to the
    person's trusted list (a changed file is asked about again)."""
    box = QMessageBox(parent)
    box.setIcon(QMessageBox.Icon.Warning)
    box.setWindowTitle(TITLES[err.kind])
    box.setText(f"{trust.WARN[err.kind]}\n\nOnly continue if you wrote this file or trust where it came from.")
    box.setInformativeText(f"{err.path}\nSHA-256 {err.sha}")
    preview = err.preview()
    if preview:
        box.setDetailedText(preview)
    yes = box.addButton(YES[err.kind], QMessageBox.ButtonRole.AcceptRole)
    cancel = box.addButton(QMessageBox.StandardButton.Cancel)
    box.setDefaultButton(cancel)
    box.setEscapeButton(cancel)
    box.exec()
    if box.clickedButton() is not yes:
        return False
    trust.add(err.kind, err.sha, err.path, "approved by the user")
    return True
