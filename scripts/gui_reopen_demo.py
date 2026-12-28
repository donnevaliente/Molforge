"""Phase 1.5 GUI demo: reopen a finished project (state restored from its files) and show the
penalty tiers on IPDA. Saves screenshots.

  .venv\\Scripts\\python.exe scripts\\gui_reopen_demo.py <finished_project_dir> <scratch_dir> [--shots docs/screenshots]

``<finished_project_dir>`` is any project with a completed run, e.g. one made by
``scripts/acceptance_density.py`` or ``molforge slice``.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from PySide6.QtWidgets import QApplication

from molforge.core.home import isolate

sys.path.insert(0, str(Path(__file__).parent))
from gui_demo import shot, wait

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)


def main() -> int:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser()
    ap.add_argument("project")
    ap.add_argument("scratch")
    ap.add_argument("--shots", default="docs/screenshots")
    a = ap.parse_args()
    shots = Path(a.shots)
    app = QApplication(sys.argv)
    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager

    w = MainWindow(ThemeManager(app))
    w.resize(1440, 900)
    w.show()
    app.processEvents()
    B, F, P, J, A, C = w.views

    print("1. Reopen the finished project: molecule, typing, box, protocol and runs come back")
    assert w.open_path(Path(a.project))
    wait(app, w)
    w.set_module(0)
    wait(app, w)
    shot(w, shots / "phase1_5_01_reopened_build.png")
    w.set_module(2)
    wait(app, w)
    shot(w, shots / "phase1_5_02_reopened_protocol.png")
    w.set_module(3)
    wait(app, w)
    shot(w, shots / "phase1_5_03_reopened_jobs.png")
    w.set_module(4)
    wait(app, w)
    shot(w, shots / "phase1_5_04_reopened_analyze.png")

    print("2. IPDA in a scratch project: penalty-0 equivalents are accepted by default and listed as Info")
    w.open_path(Path(a.scratch), create=True)
    w.set_module(0)
    B.smiles.setText("CC1(C)CC(N)CC(C)(CN)C1")
    B.name.setText("ipda")
    B.build()
    wait(app, w)
    w.set_module(1)
    F.charge.setCurrentIndex(F.charge.findData("gasteiger"))   # preview charges: this shot is about typing
    F.primary()
    wait(app, w)
    F.tabs.setCurrentIndex(4)            # Dihedrals
    wait(app, w)
    shot(w, shots / "phase1_5_05_ipda_equivalents_info.png")

    print("3. DGEBA with analogs allowed: penalty > 50 terms recommend a QM torsion refit")
    w.set_module(0)
    B.smiles.setText("CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1")
    B.name.setText("dgeba")
    B.build()
    wait(app, w)
    w.set_module(1)
    F.allow.setChecked(True)
    F.primary()
    wait(app, w)
    F.tabs.setCurrentIndex(4)
    wait(app, w)
    shot(w, shots / "phase1_5_06_dgeba_refit_warnings.png")
    w.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
