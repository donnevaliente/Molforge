"""The window's own settings (Qt's: the registry on Windows). With ``MOLFORGE_HOME`` set they live in that folder, so
a second home, and every test, has its own: on 2026-12-26 a test sweep moved the user's saved QM cores from 8 to 16."""
from __future__ import annotations

import os

from PySide6.QtCore import QSettings


def window_settings() -> QSettings:
    if os.environ.get("MOLFORGE_HOME"):
        from molforge.core.home import molforge_home
        return QSettings(str(molforge_home() / "window.ini"), QSettings.Format.IniFormat)
    return QSettings("MolForge", "MolForge")
