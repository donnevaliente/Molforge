"""Screenshots of the Analyze view's four viewports (docs/screenshots/phase4_viewports_<scheme>.png), light and dark.

  .venv\\Scripts\\python.exe scripts\\viewport_shots.py JOB_FOLDER [--scheme light|dark|both] [--render OUT_FOLDER]

Opens the job in the real window, selects the sulfur atoms and colours them orange (so a pipeline edit shows in every
view), and grabs the window with the VTK viewports composited in. With ``--render`` it also renders the active view
as a PNG and a short MP4 through the view's own Render Image and Render Video (the GUI path of the 4.5 gate). Runs
with its own settings folder, so no cluster or key of yours appears.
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


def shoot(job: Path, scheme: str, render: Path | None) -> Path:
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
    v.add_modifier("Select")
    j = v.selected
    from dataclasses import replace
    v.replace_modifier(j, replace(v.pipeline.modifiers[j], expression='element == "S"'))
    v.add_modifier("AssignColor")                     # the default orange
    wait(lambda: v.frame_done)
    v.set_layout("four")
    for _ in range(40):
        app.processEvents()
        time.sleep(0.03)
    sys.path.insert(0, str(ROOT / "scripts"))
    from gui_demo import shot  # the window grab with the VTK viewports composited in
    p = OUT / f"phase4_viewports_{scheme}.png"
    shot(w, p)
    if render is not None:
        render.mkdir(parents=True, exist_ok=True)
        v.render_image({"width": 1920, "height": 1080, "dpi": 300, "background": "White",
                        "path": render / f"gui_{scheme}.png"})
        wait(lambda: v._render_task is None)
        print(" ", v.render_status.text())
        v.render_video({"format": "mp4", "width": 1280, "height": 720, "stop": 50, "fps": 15,
                        "path": render / f"gui_{scheme}.mp4"})
        wait(lambda: v._render_task is None)
        print(" ", v.render_status.text())
    w.close()
    return p


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("job", type=Path)
    ap.add_argument("--scheme", choices=("light", "dark", "both"), default="both")
    ap.add_argument("--render", type=Path, default=None)
    a = ap.parse_args()
    if a.scheme == "both":            # one process per scheme: the theme is read when the window is made
        for s in ("light", "dark"):
            cmd = [sys.executable, __file__, str(a.job), "--scheme", s]
            if a.render is not None:
                cmd += ["--render", str(a.render)]
            subprocess.run(cmd, check=True)
        return 0
    print(shoot(a.job.resolve(), a.scheme, a.render))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
