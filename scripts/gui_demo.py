"""Phase 1 GUI demo: drives the real MolForge window through the vertical slice and saves screenshots.

  .venv\\Scripts\\python.exe scripts\\gui_demo.py <project_dir> [--shots docs/screenshots] [--npt-ps 10]

Every step is a normal GUI action (the same methods the buttons call); long steps run as background
tasks and the script waits on the task center, so the window stays responsive throughout.
"""
from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

from PySide6.QtCore import QPoint
from PySide6.QtGui import QImage, QPainter
from PySide6.QtWidgets import QApplication

from molforge.core.home import ISOLATED_ENV, isolate

# a documentation script: its own MolForge home, never the user's (core.home). A caller that isolated already
# (manual_shots.py, under C:\MolForge\manual) keeps its home: a new temporary one would put the Windows user's
# folder into pictures (the Clusters dialog names the profile folder; rj-02 of 2026-12-06 did).
if os.environ.get(ISOLATED_ENV) != "1":
    isolate()


def wait(app, w, timeout=1800):
    t0 = time.time()
    app.processEvents()
    while w.tasks.running and time.time() - t0 < timeout:
        app.processEvents()
        time.sleep(0.02)
    for _ in range(20):
        app.processEvents()
        time.sleep(0.01)


def shot(w, path: Path):
    """Window grab with the VTK viewport(s) composited in (grab() cannot read OpenGL surfaces)."""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy

    from molforge.gui.widgets.viewport import MoleculeViewport

    pm = w.grab()
    painter = QPainter(pm)
    for vp in w.findChildren(MoleculeViewport):
        if not vp.isVisible():
            continue
        rw = vp.vtkw.GetRenderWindow()
        rw.Render()
        f = vtk.vtkWindowToImageFilter()
        f.SetInput(rw)
        f.ReadFrontBufferOff()
        f.Update()
        img = f.GetOutput()
        wdt, hgt, _ = img.GetDimensions()
        arr = vtk_to_numpy(img.GetPointData().GetScalars()).reshape(hgt, wdt, -1)[::-1].copy()
        qi = QImage(arr.data, wdt, hgt, arr.strides[0],
                    QImage.Format.Format_RGB888 if arr.shape[2] == 3 else QImage.Format.Format_RGBA8888)
        pos = vp.mapTo(w, QPoint(0, 0))
        dpr = pm.devicePixelRatio()
        painter.drawImage(pos, qi.scaled(int(vp.width() * dpr), int(vp.height() * dpr)).copy() if dpr != 1 else qi)
    painter.end()
    path.parent.mkdir(parents=True, exist_ok=True)
    pm.save(str(path))
    print("  screenshot", path)


def main() -> int:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser()
    ap.add_argument("project")
    ap.add_argument("--shots", default="docs/screenshots")
    ap.add_argument("--npt-ps", type=float, default=10.0)
    ap.add_argument("--count", type=int, default=150)
    a = ap.parse_args()
    shots = Path(a.shots)

    app = QApplication(sys.argv)
    from molforge.core.project import Project
    from molforge.gui.mainwindow import MainWindow
    from molforge.gui.theme import ThemeManager

    theme = ThemeManager(app)
    w = MainWindow(theme)
    w.resize(1440, 900)
    w.show()
    w.state.set_project(Project.create(Path(a.project)))
    app.processEvents()
    B, F, P, J, A, C = w.views

    print("1. Build ethanol from SMILES")
    w.set_module(0)
    B.smiles.setText("CCO")
    B.name.setText("ethanol")
    B.build()
    wait(app, w)
    print("2. Optimise (UFF, live)")
    B.optimize()
    wait(app, w)
    shot(w, shots / "phase1_01_build.png")

    print("3. Assign GAFF2 + charges (default since Phase 2: RESP HF/6-31G*, ORCA + AmberTools resp)")
    w.set_module(1)
    F.primary()
    wait(app, w)
    shot(w, shots / "phase1_02_forcefield.png")

    print("4. Pack the box")
    w.set_module(0)
    d = B.pack_dialog()                       # opens with the current molecule
    d.set_count("ethanol", a.count)
    B.start_pack(d.values(), d.settings())
    wait(app, w)
    shot(w, shots / "phase1_03_box.png")

    print("5. Protocol: create, shorten for the demo, validate")
    w.set_module(2)
    P.create_protocol()
    st = w.state.protocol.stages()
    st[1].params["steps"] = 2000
    st[2].params["steps"] = int(a.npt_ps * 1000)
    st[2].params["dump_every"] = 500
    P._regenerate()
    P.stage_list.setCurrentRow(2)
    P.validate()
    wait(app, w)
    shot(w, shots / "phase1_04_protocol.png")

    print("6. Run locally on the GPU")
    w.set_module(3)
    J.primary()
    t0 = time.time()
    while w.tasks.running:
        app.processEvents()
        time.sleep(0.02)
        if time.time() - t0 > 6 and not getattr(main, "_mid", False):
            shot(w, shots / "phase1_05_jobs_running.png")
            main._mid = True
    wait(app, w)
    w.set_module(3)
    shot(w, shots / "phase1_06_jobs_done.png")

    print("7. Analyze: trajectory + density")
    w.set_module(4)
    A.load(w.state.job_dir)
    A.slider.setValue(len(A.reader) - 1 if A.reader else 0)
    A.export()
    app.processEvents()
    shot(w, shots / "phase1_07_analyze.png")

    print("8. Code: the generated protocol, editable")
    w.set_module(5)
    C.set_root()
    C.open(w.state.files.protocol)
    app.processEvents()
    shot(w, shots / "phase1_08_code.png")
    print("done:", w.state.job_dir)
    w.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
