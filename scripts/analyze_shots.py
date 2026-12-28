"""Screenshots of the Analyze view (docs/screenshots/phase4_analyze_<scheme>.png), light and dark.

  .venv\\Scripts\\python.exe scripts\\analyze_shots.py JOB_FOLDER [--scheme light|dark|both]

Opens the job in the real window, adds a modifier that fits it (bond-exchange events when the job has dynamic-bond
dumps, else an RDF), computes it and grabs the window. Runs with its own settings folder, so no cluster or key of
yours appears.
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "screenshots"


def shoot(job: Path, scheme: str) -> Path:
    os.environ["MOLFORGE_COLOR_SCHEME"] = scheme
    os.environ["MOLFORGE_OFFLINE"] = "1"
    from molforge.core.home import isolate
    isolate(prefix="molforge_shots_")   # its own MolForge home (core.home)
    from PySide6.QtWidgets import QApplication

    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager
    app = QApplication.instance() or QApplication(sys.argv)
    w = MainWindow(ThemeManager(app))
    w.resize(1600, 980)
    w.show()
    v = w.views[4]
    w.set_module(4)
    v.load(job)

    def wait(cond, timeout=300.0):
        t0 = time.time()
        while not cond() and time.time() - t0 < timeout:
            app.processEvents()
            time.sleep(0.02)

    wait(lambda: v.frame_done)
    dyn = getattr(v.pipeline.source, "dynamic_types", None)
    v.add_modifier("BondExchange" if dyn else "RDF")
    j = v.selected
    v.compute(j)
    wait(lambda: j not in v.running)
    v.select(j)
    for _ in range(30):
        app.processEvents()
        time.sleep(0.03)
    sys.path.insert(0, str(ROOT / "scripts"))
    from gui_demo import shot  # the window grab with the VTK viewport composited in
    p = OUT / f"phase4_analyze_{scheme}.png"
    shot(w, p)
    w.close()
    return p


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("job", type=Path)
    ap.add_argument("--scheme", choices=("light", "dark", "both"), default="both")
    a = ap.parse_args()
    if a.scheme == "both":            # one process per scheme: the theme is read when the window is made
        for s in ("light", "dark"):
            subprocess.run([sys.executable, __file__, str(a.job), "--scheme", s], check=True)
        return 0
    print(shoot(a.job.resolve(), a.scheme))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
