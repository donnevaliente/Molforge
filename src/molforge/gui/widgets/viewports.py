"""Several viewports of one pipeline, OVITO-style (docs/phase4.md stage 4.5).

Four panes (Top, Front, Left and Perspective by default), each with its own camera and visual elements, all showing
the same frame: the panel builds one ``Scene`` per frame and every pane draws it, so a pipeline edit or a new frame
reaches all of them at once. One pane is active (accent border): it is the one rendered to an image or a video, and
the one shown alone in the one-view layout. Each pane's caption is a menu: its view, Zoom All, its visual elements
and Maximize.
"""
from __future__ import annotations

import numpy as np
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QAction, QActionGroup
from PySide6.QtWidgets import QFrame, QGridLayout, QHBoxLayout, QMenu, QToolButton, QVBoxLayout, QWidget

from molforge.render.offscreen import OffscreenRenderer
from molforge.render.scene import Scene
from molforge.render.view import TITLES, VIEWS

from .viewport import MoleculeViewport

DEFAULT_VIEWS = ("top", "front", "left", "perspective")
SIZES = {"Small atoms": 0.6, "Default atoms": 1.0, "Large atoms": 1.5}


class ViewportPane(QFrame):
    activated = Signal(int)
    maximize = Signal(int)

    def __init__(self, index: int, view: str, background: str):
        super().__init__()
        self.index = index
        self.setObjectName("ViewPane")
        self.setProperty("active", "false")
        v = QVBoxLayout(self)
        v.setContentsMargins(2, 2, 2, 2)
        v.setSpacing(0)
        bar = QHBoxLayout()
        bar.setContentsMargins(4, 0, 4, 0)
        self.caption = QToolButton()
        self.caption.setObjectName("ViewCaption")
        self.caption.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.caption.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        self.menu = QMenu(self)
        self.caption.setMenu(self.menu)
        bar.addWidget(self.caption)
        bar.addStretch(1)
        v.addLayout(bar)
        self.viewport = MoleculeViewport(background=background, view=view)
        self.viewport.activated.connect(lambda: self.activated.emit(self.index))
        v.addWidget(self.viewport, 1)
        self.view = view
        self._build_menu()
        self._caption()

    def _build_menu(self) -> None:
        m = self.menu
        m.clear()
        views = m.addMenu("View")
        grp = QActionGroup(self)
        self.view_actions = {}
        for name in VIEWS:
            a = QAction(TITLES[name], self, checkable=True)
            a.setChecked(name == self.view)
            a.triggered.connect(lambda _=False, n=name: self.set_view(n))
            grp.addAction(a)
            views.addAction(a)
            self.view_actions[name] = a
        m.addAction("Zoom All", self.zoom_all)
        m.addSeparator()
        vis = self.viewport.visuals
        self.cell_action = m.addAction("Show Cell")
        self.cell_action.setCheckable(True)
        self.cell_action.setChecked(vis.cell)
        self.cell_action.toggled.connect(lambda on: self.set_visuals(cell=on))
        self.bonds_action = m.addAction("Show Bonds")
        self.bonds_action.setCheckable(True)
        self.bonds_action.setChecked(vis.bonds)
        self.bonds_action.toggled.connect(lambda on: self.set_visuals(bonds=on))
        sizes = m.addMenu("Atom Size")
        sg = QActionGroup(self)
        for text, f in SIZES.items():
            a = QAction(text, self, checkable=True)
            a.setChecked(f == vis.radius_scale)
            a.triggered.connect(lambda _=False, f=f: self.set_visuals(radius_scale=f))
            sg.addAction(a)
            sizes.addAction(a)
        m.addSeparator()
        m.addAction("Maximize", lambda: self.maximize.emit(self.index))

    def _caption(self) -> None:
        self.caption.setText(f"{TITLES[self.view]} ▾")
        self.caption.setAccessibleName(f"{TITLES[self.view]} viewport menu")
        self.viewport.setAccessibleName(f"{TITLES[self.view]} viewport")

    def set_view(self, view: str) -> None:
        self.view = view
        self.viewport.set_view(view)
        if view in getattr(self, "view_actions", {}):
            self.view_actions[view].setChecked(True)
        self._caption()
        self.activated.emit(self.index)

    def zoom_all(self) -> None:
        self.viewport.zoom_all()

    def set_visuals(self, **kw) -> None:
        from dataclasses import replace
        self.viewport.set_visuals(replace(self.viewport.visuals, **kw))

    def set_active(self, on: bool) -> None:
        self.setProperty("active", "true" if on else "false")
        self.style().unpolish(self)
        self.style().polish(self)

    def mousePressEvent(self, e):
        self.activated.emit(self.index)
        super().mousePressEvent(e)


class ViewportPanel(QWidget):
    """``show_frame(arrays)`` with ``molforge.render.movie.frame_arrays`` of a pipeline frame."""

    active_changed = Signal(int)

    def __init__(self, background: str = "#FFFFFF", views=DEFAULT_VIEWS):
        super().__init__()
        self.background = background
        self.panes = [ViewportPane(k, v, background) for k, v in enumerate(views)]
        self.grid = QGridLayout(self)
        self.grid.setContentsMargins(0, 0, 0, 0)
        self.grid.setSpacing(4)
        for k, p in enumerate(self.panes):
            self.grid.addWidget(p, k // 2, k % 2)
            p.activated.connect(self.set_active)
            p.maximize.connect(lambda k: (self.set_active(k), self.set_layout("one")))
        self.scene: Scene | None = None
        self.active = len(self.panes) - 1                 # the perspective view
        self.layout_mode = "four"
        self.set_active(self.active)
        self.set_layout("four")

    # ---- layout
    @property
    def pane(self) -> ViewportPane:
        return self.panes[self.active]

    @property
    def viewport(self):
        return self.pane.viewport

    def set_active(self, k: int) -> None:
        changed = k != self.active
        self.active = int(k)
        for j, p in enumerate(self.panes):
            p.set_active(j == self.active and self.layout_mode == "four")
        if self.layout_mode == "one":
            self._apply_layout()
        if changed:
            self.active_changed.emit(self.active)

    def set_layout(self, mode: str) -> None:
        """"four" (2×2) or "one" (the active pane alone)."""
        if mode not in ("one", "four"):
            raise ValueError(mode)
        self.layout_mode = mode
        self._apply_layout()
        for j, p in enumerate(self.panes):
            p.set_active(j == self.active and mode == "four")

    def _apply_layout(self) -> None:
        for j, p in enumerate(self.panes):
            p.setVisible(self.layout_mode == "four" or j == self.active)

    def set_background(self, hexcolor: str) -> None:
        self.background = hexcolor
        for p in self.panes:
            p.viewport.set_background(hexcolor)

    # ---- frames
    def show_frame(self, arrays: dict, reset_camera: bool = False) -> None:
        """Show one frame in every pane: the shared scene moves when the atoms and bonds are the same, else it is
        rebuilt."""
        s = self.scene
        n = len(arrays["elements"])
        if s is not None and not reset_camera and s.matches(n, arrays.get("bonds")):
            s.update(arrays["positions"], arrays.get("colors"), arrays.get("cell"), arrays.get("origin"))
            for p in self.panes:
                p.viewport.refresh()
            return
        self.scene = Scene(**arrays)
        for p in self.panes:
            p.viewport.show_scene(self.scene, reset_camera=reset_camera or s is None or s.n != n)

    def clear(self) -> None:
        self.scene = None
        for p in self.panes:
            p.viewport.clear()

    # ---- rendering
    def cameras(self):
        return [p.viewport.camera() for p in self.panes]

    def snapshot(self, k: int | None = None, width: int = 640, height: int = 480) -> np.ndarray | None:
        """Pane ``k`` (default: the active one) rendered off screen with its camera and visual elements."""
        if self.scene is None:
            return None
        vp = self.panes[self.active if k is None else k].viewport
        with OffscreenRenderer(width, height, self.background) as r:
            return r.render(self.scene, vp.camera(), vp.visuals)
