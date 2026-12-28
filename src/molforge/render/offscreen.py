"""Images of a scene without a window (docs/phase4.md stage 4.5): headless, in a worker thread, or from the CLI.

``OffscreenRenderer`` keeps one hidden OpenGL window of the image's size; a video renders every frame through the
same one. ``render_image`` writes a PNG with its print resolution (dpi) recorded, optionally with a transparent
background. The window lives in the thread that made it: make, use and close it in one thread.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy

from .scene import Scene, apply_camera, hex_rgb
from .view import Camera, Visuals

MAX_SIDE = 8192                     # pixels: larger images exceed what most OpenGL drivers allocate


def needs_main_thread() -> bool:
    """True where VTK's window, hidden or not, may be made only on the main thread: macOS (Cocoa). A render started
    from a worker thread there dies with a segfault in Cocoa (CI, 2026-11-28), so the window renders on the UI
    thread instead. Windows and Linux render in a worker."""
    import sys
    return sys.platform == "darwin"


def check_size(width: int, height: int) -> tuple[int, int]:
    w, h = int(width), int(height)
    if not (16 <= w <= MAX_SIDE and 16 <= h <= MAX_SIDE):
        raise ValueError(f"image size {w}×{h}: each side from 16 to {MAX_SIDE} pixels")
    return w, h


class OffscreenRenderer:
    def __init__(self, width: int, height: int, background: str = "#FFFFFF", transparent: bool = False,
                 samples: int = 8):
        self.width, self.height = check_size(width, height)
        self.transparent = transparent
        self.window = vtk.vtkRenderWindow()
        self.window.SetOffScreenRendering(1)
        self.window.SetSize(self.width, self.height)
        self.window.SetMultiSamples(samples)
        if transparent:
            self.window.SetAlphaBitPlanes(1)
        self.renderer = vtk.vtkRenderer()
        self.renderer.SetBackground(*hex_rgb(background))
        if transparent:
            self.renderer.SetBackgroundAlpha(0.0)
        self.window.AddRenderer(self.renderer)
        self._scene = None
        self._visuals = None
        self._actors: list = []
        self.camera: Camera | None = None           # as placed by the last render

    def _show(self, scene: Scene, visuals: Visuals) -> None:
        if scene is self._scene and visuals == self._visuals:
            return
        for a in self._actors:
            self.renderer.RemoveActor(a)
        self._actors = scene.actors(visuals)
        for a in self._actors:
            self.renderer.AddActor(a)
        self._scene, self._visuals = scene, visuals

    def render(self, scene: Scene, camera: Camera, visuals: Visuals | None = None) -> np.ndarray:
        """The image as an (height, width, 3) array, or (…, 4) with a transparent background."""
        self._show(scene, visuals or Visuals())
        self.camera = apply_camera(self.renderer, camera, scene.bounds_points(), self.width / self.height)
        self.window.Render()
        f = vtk.vtkWindowToImageFilter()
        f.SetInput(self.window)
        f.ReadFrontBufferOff()
        if self.transparent:
            f.SetInputBufferTypeToRGBA()
        f.Update()
        img = f.GetOutput()
        w, h, _ = img.GetDimensions()
        arr = vtk_to_numpy(img.GetPointData().GetScalars())
        return arr.reshape(h, w, -1)[::-1].copy()

    def close(self) -> None:
        for a in self._actors:
            self.renderer.RemoveActor(a)
        self._actors = []
        self.window.Finalize()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def save_png(arr: np.ndarray, path: str | Path, dpi: float | None = None, compress_level: int = 6) -> Path:
    """``compress_level`` 1 for a video's frames: 5× faster to write, still lossless."""
    from PIL import Image
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    im = Image.fromarray(np.ascontiguousarray(arr), "RGBA" if arr.shape[2] == 4 else "RGB")
    kw = {"compress_level": compress_level}
    if dpi:
        kw["dpi"] = (dpi, dpi)
    im.save(p, **kw)
    return p


def render_image(scene: Scene, path: str | Path, width: int = 1920, height: int = 1080, camera: Camera | None = None,
                 visuals: Visuals | None = None, background: str = "#FFFFFF", transparent: bool = False,
                 dpi: float | None = 300) -> Path:
    """One image of ``scene`` as a PNG (``dpi`` is recorded in the file for print sizes; it changes no pixel)."""
    with OffscreenRenderer(width, height, background, transparent) as r:
        arr = r.render(scene, camera or Camera(), visuals)
    return save_png(arr, path, dpi)


def print_size_cm(width: int, height: int, dpi: float) -> tuple[float, float]:
    return width / dpi * 2.54, height / dpi * 2.54
