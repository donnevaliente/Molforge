"""A pipeline's frames as an image or a video (docs/phase4.md stage 4.5): headless, from the CLI or a GUI task.

Every frame goes through the pipeline's per-frame modifiers (so a colour or a selection shows), is drawn by one
``OffscreenRenderer`` with a fixed camera (fitted to the first frame unless one is given) and written as a PNG to a
temporary folder; the folder is encoded and deleted, unless the frames are kept.
"""
from __future__ import annotations

import os
import shutil
import tempfile
import time
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from molforge.core.model.elements import Z_OF

from . import video
from .offscreen import OffscreenRenderer, render_image, save_png
from .scene import Scene
from .view import Camera, Visuals


def frame_arrays(fr) -> dict:
    """What a ``Scene`` needs from a pipeline frame."""
    el = fr.particles.get("element")
    z = np.array([Z_OF.get(str(e), 0) for e in el]) if el is not None else np.full(fr.n_atoms, 6)
    bonds = fr.bonds.pairs if fr.bonds is not None and len(fr.bonds) else None
    return {"elements": z, "positions": fr.positions, "bonds": bonds,
            "cell": fr.cell.matrix if fr.cell is not None else None,
            "origin": fr.cell.origin if fr.cell is not None else None,
            "colors": fr.particles.get("color")}


def scene_for(fr, previous: Scene | None = None) -> Scene:
    """A scene for frame ``fr``: ``previous`` moved, when it has the same atoms and bonds, else a new one."""
    a = frame_arrays(fr)
    if previous is not None and previous.matches(len(a["elements"]), a["bonds"]):
        previous.update(a["positions"], a["colors"], a["cell"], a["origin"])
        return previous
    return Scene(**a)


def frame_indices(n: int, start: int = 0, stop: int | None = None, every: int = 1) -> list[int]:
    """Frames ``start`` to ``stop`` (both included, 0-based), every ``every``-th."""
    if n <= 0:
        return []
    stop = n - 1 if stop is None else min(int(stop), n - 1)
    if every < 1:
        raise ValueError("every n-th frame: n must be 1 or more")
    if not 0 <= start <= stop:
        raise ValueError(f"frames {start} to {stop}: the first must be from 0 to the last ({n - 1})")
    return list(range(int(start), stop + 1, int(every)))


@dataclass
class VideoSettings:
    path: Path
    format: str | None = None                  # None: from the suffix
    fps: float = video.DEFAULT_FPS
    start: int = 0
    stop: int | None = None
    every: int = 1
    width: int = 1280
    height: int = 720
    background: str = "#FFFFFF"
    keep_frames: bool = False

    def __post_init__(self):
        self.path = Path(self.path)
        self.format = video.format_for(self.path, self.format)
        self.note = ""
        if self.format == "mp4":
            w, h = video.even_size(self.width, self.height)
            if (w, h) != (self.width, self.height):
                self.note = f"rendered at {w}×{h}: H.264 needs even sides"
            self.width, self.height = w, h

    def frames_folder(self) -> Path:
        return self.path.with_name(self.path.stem + "_frames")


@dataclass
class VideoResult:
    path: Path
    format: str
    frames: int
    bytes: int
    seconds: float
    camera: Camera
    frames_folder: Path | None = None
    notes: list[str] = field(default_factory=list)


def render_frame(pipeline, index: int, path: str | Path, width: int = 1920, height: int = 1080,
                 camera: Camera | None = None, visuals: Visuals | None = None, background: str = "#FFFFFF",
                 transparent: bool = False, dpi: float | None = 300) -> Path:
    """Frame ``index`` of ``pipeline`` as a PNG."""
    return render_image(scene_for(pipeline.frame(index)), path, width, height, camera, visuals, background,
                        transparent, dpi)


def render_video(pipeline, settings: VideoSettings, camera: Camera | None = None, visuals: Visuals | None = None,
                 progress=None, cancel=None) -> VideoResult:
    """``progress(fraction, message)``; ``cancel.is_set()`` stops it (``video.Cancelled``), leaving no files."""
    s = settings
    t0 = time.perf_counter()
    idx = frame_indices(len(pipeline), s.start, s.stop, s.every)
    if not idx:
        raise ValueError("the source has no frames")
    ok, why = video.availability()[s.format]
    if not ok:
        raise video.EncodeError(f"{video.FORMATS[s.format]} {why}")
    keep = s.frames_folder() if s.keep_frames else None
    if keep is not None:
        if keep.exists():
            shutil.rmtree(keep)
        keep.mkdir(parents=True)
        folder = keep
    else:
        folder = Path(tempfile.mkdtemp(prefix="molforge_frames_"))
    cam = camera or Camera()
    scene = None
    done = False
    # PNG writing (~150 ms a 720p frame, zlib releases the GIL) overlaps the rendering, a few frames in flight
    pool = ThreadPoolExecutor(max_workers=max(1, min(4, (os.cpu_count() or 2) - 1)))
    pending: deque = deque()
    level = 6 if keep is not None else 1     # a kept master compressed fully; temporary frames written fast
    try:
        with OffscreenRenderer(s.width, s.height, s.background) as r:
            for k, i in enumerate(idx):
                if cancel is not None and cancel.is_set():
                    raise video.Cancelled()
                scene = scene_for(pipeline.frame(i), scene)
                arr = r.render(scene, cam, visuals)
                cam = r.camera                   # fixed from the first frame on
                pending.append(pool.submit(save_png, arr, folder / (video.FRAME_NAME % k), None, level))
                while len(pending) > 8 or (pending and pending[0].done()):
                    pending.popleft().result()
                if progress is not None:
                    progress(0.8 * (k + 1) / len(idx), f"frame {k + 1} of {len(idx)}")
        while pending:
            pending.popleft().result()

        def enc(f):
            if progress is not None:
                progress(0.8 + 0.2 * f, "encoding")
        video.encode(folder, s.path, s.format, s.fps, enc, cancel)
        done = True
    finally:
        for f in pending:
            f.cancel()
        pool.shutdown(wait=True)
        if keep is None or not done:
            shutil.rmtree(folder, ignore_errors=True)
    notes = [s.note] if s.note else []
    return VideoResult(s.path, s.format, len(idx), s.path.stat().st_size, time.perf_counter() - t0, cam, keep, notes)
