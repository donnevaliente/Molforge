"""VTK molecular viewport (ADR-0003): GPU-instanced spheres, split-colour bonds, cell outline.

What is drawn comes from ``molforge.render.scene`` (the same code renders images and videos headless), so a
viewport, a rendered image and a video frame look alike. A viewport has a camera (``set_view``: Top, Front, Left,
Perspective…; ``camera()`` reads it back after the user moved it) and visual elements (``set_visuals``).
"""
from __future__ import annotations

import numpy as np
import vtk
from PySide6.QtCore import QEvent, Signal
from PySide6.QtWidgets import QVBoxLayout, QWidget
from vtkmodules.qt.QVTKRenderWindowInteractor import QVTKRenderWindowInteractor

from molforge.render.scene import JMOL, Scene, apply_camera, element_rgb, hex_rgb, read_camera  # noqa: F401
from molforge.render.view import Camera, Visuals


def gl_available() -> bool:
    """VTK needs a real OpenGL context; the Qt 'offscreen' platform (headless tests/CI) has none."""
    import os

    from PySide6.QtGui import QGuiApplication
    return not os.environ.get("MOLFORGE_NO_VTK") and QGuiApplication.platformName() != "offscreen"


class _NoGLViewport(QWidget):
    """Stand-in when no OpenGL context exists: the same API, a placeholder message, and the scene, camera and
    visual elements kept (an image or video still renders them off screen)."""

    pressed = Signal(object)            # draw mode: (kind, index, world point) under the pointer
    released = Signal(object, bool)     # ... and whether the pointer moved (a drag)
    deleted = Signal(object)            # right click in draw mode
    picked = Signal(object)             # pick mode: a click
    activated = Signal()                # any press in the view

    def __init__(self, parent=None, background: str = "#FFFFFF", view: str | None = None):
        super().__init__(parent)
        from PySide6.QtWidgets import QLabel
        lay = QVBoxLayout(self)
        self.msg = QLabel("3D view unavailable (no OpenGL context in this session)")
        self.msg.setWordWrap(True)
        lay.addWidget(self.msg)
        self.shown = None
        self.mode = "navigate"
        self.scene = None
        self.visuals = Visuals()
        self.background = background
        self.updates = 0                # frames shown (tests: a pipeline edit reaches every viewport)
        self._view = view
        self._camera = Camera(view) if view else None

    def set_mode(self, mode: str) -> None:
        self.mode = mode

    def set_background(self, hexcolor: str) -> None:
        self.background = hexcolor

    def clear(self):
        self.shown, self.scene = None, None

    def show_system(self, elements, positions, bonds=None, cell=None, cell_origin=None, reset_camera=True,
                    colors=None):
        self.show_scene(Scene(elements, positions, bonds, cell, cell_origin, colors), reset_camera)

    def show_scene(self, scene, reset_camera: bool = True) -> None:
        self.scene = scene
        self.shown = (scene.n, len(scene.positions))
        self.updates += 1
        if reset_camera:
            self.zoom_all()

    def refresh(self) -> None:
        if self.scene is not None:
            self.shown = (self.scene.n, len(self.scene.positions))
            self.updates += 1

    def update_positions(self, positions, *a, **k):
        if self.scene is not None:
            if len(positions) != self.scene.n:      # as MoleculeViewport: a frame that does not fit is dropped
                return
            self.scene.update(positions)
        self.shown = (self.shown[0] if self.shown else 0, len(positions))
        self.updates += 1

    def set_view(self, view: str) -> None:
        self._view = view
        self._camera = Camera(view)

    def zoom_all(self) -> None:
        if self._camera is not None:
            self._camera = self._camera.unfitted()

    def camera(self) -> Camera:
        """Unfitted here (no window to fit it to): a render fits it to the image."""
        return self._camera or Camera()

    def set_camera(self, camera: Camera) -> None:
        self._camera = camera

    def set_visuals(self, visuals: Visuals) -> None:
        self.visuals = visuals
        self.updates += 1

    def render(self): ...
    def screenshot(self, path): ...
    def finalize(self): ...


class _DrawStyle(vtk.vtkInteractorStyleTrackballCamera):
    """Trackball navigation, except in draw and pick modes: there the left button draws or picks, the right
    button drags to rotate and clicks to delete (the way Avogadro's draw tool works)."""

    def __init__(self, view):
        super().__init__()
        self.view = view
        self._down = None
        self._right = None
        for ev, fn in (("LeftButtonPressEvent", self._lp), ("LeftButtonReleaseEvent", self._lr),
                       ("RightButtonPressEvent", self._rp), ("RightButtonReleaseEvent", self._rr),
                       ("MouseMoveEvent", self._mm)):
            self.AddObserver(ev, fn)

    def _pos(self):
        return self.GetInteractor().GetEventPosition()

    def _lp(self, *_):
        if self.view.mode == "navigate":
            self.OnLeftButtonDown()
            return
        self._down = self._pos()
        if self.view.mode == "draw":
            self.view.pressed.emit(self.view.pick(*self._down))

    def _lr(self, *_):
        if self.view.mode == "navigate":
            self.OnLeftButtonUp()
            return
        if self._down is None:
            return
        x, y = self._pos()
        moved = abs(x - self._down[0]) + abs(y - self._down[1]) > 4
        hit = self.view.pick(x, y)
        if self.view.mode == "draw":
            self.view.released.emit(hit, moved)
        elif not moved:
            self.view.picked.emit(hit)
        self._down = None

    def _rp(self, *_):
        if self.view.mode == "navigate":
            self.OnRightButtonDown()
            return
        self._right = self._pos()
        self.OnLeftButtonDown()                       # right drag rotates in draw and pick modes

    def _rr(self, *_):
        if self.view.mode == "navigate":
            self.OnRightButtonUp()
            return
        self.OnLeftButtonUp()
        if self._right is not None:
            x, y = self._pos()
            if abs(x - self._right[0]) + abs(y - self._right[1]) <= 4 and self.view.mode == "draw":
                self.view.deleted.emit(self.view.pick(x, y))
        self._right = None

    def _mm(self, *_):
        self.OnMouseMove()


class MoleculeViewport(QWidget):
    pressed = Signal(object)
    released = Signal(object, bool)
    deleted = Signal(object)
    picked = Signal(object)
    activated = Signal()                # any press in the view (a multi-view panel makes it the active one)

    def __new__(cls, *a, **k):
        if cls is MoleculeViewport and not gl_available():
            return _NoGLViewport(*a, **k)
        return super().__new__(cls)

    def __init__(self, parent=None, background: str = "#FFFFFF", view: str | None = None):
        """``view``: a ``molforge.render.VIEWS`` name, for a camera of that view fitted to the frame; None keeps
        VTK's own reset (the Build view's)."""
        super().__init__(parent)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.vtkw = QVTKRenderWindowInteractor(self)
        lay.addWidget(self.vtkw)
        self.ren = vtk.vtkRenderer()
        self.vtkw.GetRenderWindow().AddRenderer(self.ren)
        self.vtkw.GetRenderWindow().SetMultiSamples(4)
        self.mode = "navigate"                     # navigate | draw | pick
        self._style = _DrawStyle(self)
        self.vtkw.SetInteractorStyle(self._style)
        self._style.AddObserver("StartInteractionEvent", self._user_moved)
        self.vtkw.installEventFilter(self)
        self.scene: Scene | None = None
        self.visuals = Visuals()
        self.background = background
        self.updates = 0
        self._view = view
        self._auto_fit = False                     # refit on resize until the user moves the camera
        self._pos = np.zeros((0, 3))
        self._bond_list = np.zeros((0, 2), int)
        self._cell = None
        self._actors: list = []
        self.set_background(background)
        self.setAccessibleName("3D molecule viewport")
        self.vtkw.Initialize()

    def _user_moved(self, *_):
        self._auto_fit = False

    def eventFilter(self, obj, e):
        if obj is self.vtkw and e.type() in (QEvent.Type.MouseButtonPress, QEvent.Type.Wheel):
            self.activated.emit()
        return False

    def resizeEvent(self, e):
        super().resizeEvent(e)
        if self._auto_fit and self.scene is not None:
            self.zoom_all()

    def set_background(self, hexcolor: str) -> None:
        self.background = hexcolor
        self.ren.SetBackground(*hex_rgb(hexcolor))
        self.render()

    def _remove_actors(self) -> None:
        for a in self._actors:
            self.ren.RemoveActor(a)
        self._actors = []

    def clear(self) -> None:
        self._remove_actors()
        self.scene = None
        self.render()

    def set_mode(self, mode: str) -> None:
        self.mode = mode

    # ---- picking (display coordinates: VTK's, origin at the bottom left)
    def _project(self, pts: np.ndarray) -> np.ndarray:
        ren = self.ren
        w, h = ren.GetSize()
        if not len(pts) or w == 0 or h == 0:
            return np.zeros((len(pts), 3))
        cam = ren.GetActiveCamera()
        m = cam.GetCompositeProjectionTransformMatrix(ren.GetTiledAspectRatio(), -1, 1)
        M = np.array([[m.GetElement(i, j) for j in range(4)] for i in range(4)])
        hom = np.c_[pts, np.ones(len(pts))] @ M.T
        ndc = hom[:, :3] / hom[:, 3:4]
        return np.c_[(ndc[:, 0] + 1) / 2 * w, (ndc[:, 1] + 1) / 2 * h, ndc[:, 2]]

    def pick(self, x: float, y: float):
        """("atom", index, None), ("bond", index, None) or ("empty", None, world point) at display (x, y)."""
        pos = self._pos
        if len(pos):
            d = self._project(pos)
            r = np.hypot(d[:, 0] - x, d[:, 1] - y)
            near = np.flatnonzero(r < 10.0)
            if len(near):
                return ("atom", int(near[np.argmin(d[near, 2])]), None)
            if len(self._bond_list):
                a, b = d[self._bond_list[:, 0], :2], d[self._bond_list[:, 1], :2]
                ab = b - a
                t = np.clip(((np.array([x, y]) - a) * ab).sum(1) / np.maximum((ab * ab).sum(1), 1e-9), 0, 1)
                dist = np.hypot(*(a + t[:, None] * ab - np.array([x, y])).T)
                k = int(np.argmin(dist))
                if dist[k] < 6.0 and 0.15 < t[k] < 0.85:
                    return ("bond", k, None)
        return ("empty", None, self.world_at(x, y))

    def world_at(self, x: float, y: float) -> np.ndarray:
        """The world point under display (x, y), at the depth of the camera's focal point."""
        ren = self.ren
        fp = ren.GetActiveCamera().GetFocalPoint()
        ren.SetWorldPoint(*fp, 1.0)
        ren.WorldToDisplay()
        z = ren.GetDisplayPoint()[2]
        ren.SetDisplayPoint(float(x), float(y), z)
        ren.DisplayToWorld()
        w = ren.GetWorldPoint()
        return np.array(w[:3]) / (w[3] if w[3] else 1.0)

    # ---- what is shown
    def show_system(self, elements: np.ndarray, positions: np.ndarray, bonds: np.ndarray | None = None,
                    cell: np.ndarray | None = None, cell_origin: np.ndarray | None = None, reset_camera: bool = True,
                    colors: np.ndarray | None = None) -> None:
        """``colors``: per-atom RGB in 0-1 (an analysis pipeline's ``color`` column); NaN rows keep the element
        colour."""
        self.show_scene(Scene(elements, positions, bonds, cell, cell_origin, colors), reset_camera)

    def show_scene(self, scene: Scene, reset_camera: bool = True) -> None:
        """Draw ``scene``, which other viewports may share (``scene.update``, then ``refresh`` on each)."""
        self._remove_actors()
        self.scene = scene
        self._sync()
        self._actors = scene.actors(self.visuals)
        for a in self._actors:
            self.ren.AddActor(a)
        self.updates += 1
        if reset_camera:
            self.zoom_all()
        else:
            self.render()

    def _sync(self) -> None:
        s = self.scene
        self._pos = s.positions
        self._bond_list = s.bonds
        self._cell = s.cell

    def refresh(self) -> None:
        """Redraw after the shared scene moved."""
        if self.scene is not None:
            self._sync()
            self.updates += 1
            self.render()

    def update_positions(self, positions: np.ndarray, bonds: np.ndarray | None = None) -> None:
        """Fast path for animation/playback: swap the coordinate buffers only. Frames that do not fit the scene's atoms
        (a late frame of a molecule after the view changed to a box) are dropped, not drawn."""
        if self.scene is None or len(positions) != self.scene.n:
            return
        self.scene.update(positions)
        self.refresh()

    def set_visuals(self, visuals: Visuals) -> None:
        self.visuals = visuals
        if self.scene is not None:
            self.show_scene(self.scene, reset_camera=False)

    # ---- camera
    def set_view(self, view: str) -> None:
        self._view = view
        self.zoom_all()

    def zoom_all(self) -> None:
        """Fit the camera to the atoms and the cell (VTK's own reset when the viewport has no view)."""
        if self._view is None:
            self.ren.ResetCamera()
        else:
            pts = self.scene.bounds_points() if self.scene is not None else np.zeros((1, 3))
            w, h = self.ren.GetSize()
            if not (w and h):
                w, h = max(self.width(), 1), max(self.height(), 1)
            apply_camera(self.ren, Camera(self._view), pts, w / h)
            self._auto_fit = True
        self.render()

    def camera(self) -> Camera:
        return read_camera(self.ren, self._view or "perspective")

    def set_camera(self, camera: Camera) -> None:
        pts = self.scene.bounds_points() if self.scene is not None else None
        apply_camera(self.ren, camera, pts)
        self._auto_fit = False
        self.render()

    def render(self) -> None:
        # 2026-12-02: a task that finished after the window closed (an Analyze frame) rendered into the finalized
        # viewport; VTK then made a new OpenGL context for a native window that was gone ("failed to get valid pixel
        # format") and the process died with an access violation. A finalized viewport draws nothing.
        if getattr(self, "_finalized", False):
            return
        self.vtkw.GetRenderWindow().Render()

    def screenshot(self, path: str) -> None:
        if getattr(self, "_finalized", False):
            raise RuntimeError("the viewport was closed: nothing to capture")
        w2i = vtk.vtkWindowToImageFilter()
        w2i.SetInput(self.vtkw.GetRenderWindow())
        w2i.ReadFrontBufferOff()
        w2i.Update()
        wr = vtk.vtkPNGWriter()
        wr.SetFileName(path)
        wr.SetInputConnection(w2i.GetOutputPort())
        wr.Write()

    def finalize(self) -> None:
        """Release the OpenGL context while the native window still exists (the main window calls it on close)."""
        if not getattr(self, "_finalized", False):
            self._finalized = True
            self._remove_actors()
            self.vtkw.Finalize()

    def closeEvent(self, e):
        self.finalize()
        super().closeEvent(e)
