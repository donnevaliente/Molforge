"""Cameras and visual elements of a viewport (docs/phase4.md stage 4.5). Plain Python and NumPy, no VTK.

The views are OVITO's, with z up: Top looks down -z, Front along +y, Left along +x, and Perspective (and Ortho, its
parallel twin) along (-1, -1, -1). A camera without a focal point is *fitted*: when it is drawn it is placed so the
atoms and the cell fill the image at its aspect ratio, with a 5 % margin.
"""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

# view: (viewing direction, up, parallel projection)
VIEWS: dict[str, tuple[tuple[float, float, float], tuple[float, float, float], bool]] = {
    "top": ((0, 0, -1), (0, 1, 0), True),
    "bottom": ((0, 0, 1), (0, 1, 0), True),
    "front": ((0, 1, 0), (0, 0, 1), True),
    "back": ((0, -1, 0), (0, 0, 1), True),
    "left": ((1, 0, 0), (0, 0, 1), True),
    "right": ((-1, 0, 0), (0, 0, 1), True),
    "perspective": ((-1, -1, -1), (0, 0, 1), False),
    "ortho": ((-1, -1, -1), (0, 0, 1), True),
}
TITLES = {k: k.capitalize() for k in VIEWS}
MARGIN = 1.05


def _unit(v) -> np.ndarray:
    v = np.asarray(v, float)
    n = np.linalg.norm(v)
    return v / n if n > 0 else v


@dataclass(frozen=True)
class Camera:
    """``direction``: where the camera looks; ``focal_point`` None: fitted when drawn. ``parallel_scale`` is half the
    image height in Å (parallel views); ``distance`` is from the camera to the focal point (Å)."""
    view: str = "perspective"
    direction: tuple[float, float, float] | None = None
    up: tuple[float, float, float] | None = None
    focal_point: tuple[float, float, float] | None = None
    distance: float | None = None
    parallel_scale: float | None = None
    view_angle: float = 30.0                  # degrees, the full vertical angle (perspective)
    parallel: bool | None = None

    def __post_init__(self):
        if self.view not in VIEWS:
            raise ValueError(f"unknown view {self.view!r}; one of {', '.join(VIEWS)}")

    @property
    def is_parallel(self) -> bool:
        return VIEWS[self.view][2] if self.parallel is None else bool(self.parallel)

    @property
    def fitted(self) -> bool:
        return self.focal_point is not None

    @property
    def title(self) -> str:
        return TITLES[self.view]

    def axes(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Viewing direction, right and up, orthonormal."""
        d0, u0, _ = VIEWS[self.view]
        d = _unit(self.direction if self.direction is not None else d0)
        u = _unit(self.up if self.up is not None else u0)
        r = np.cross(d, u)
        if np.linalg.norm(r) < 1e-9:                     # up along the direction: any perpendicular
            r = np.cross(d, (1, 0, 0) if abs(d[0]) < 0.9 else (0, 1, 0))
        r = _unit(r)
        return d, r, np.cross(r, d)

    def fit(self, points: np.ndarray, aspect: float) -> Camera:
        """The camera placed so ``points`` (atoms and cell corners) fill an image of width/height ``aspect``."""
        pts = np.asarray(points, float).reshape(-1, 3)
        if not len(pts):
            pts = np.zeros((1, 3))
        lo, hi = pts.min(0), pts.max(0)
        c = (lo + hi) / 2
        d, r, u = self.axes()
        corners = np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])]) - c
        x, y, z = corners @ r, corners @ u, corners @ d
        half = max(np.abs(y).max(), np.abs(x).max() / max(aspect, 1e-9), 0.5) * MARGIN
        depth = max(np.abs(z).max(), 0.5)
        if self.is_parallel:
            dist = 2 * depth + 10.0
        else:
            t = np.tan(np.radians(self.view_angle) / 2)
            need = np.maximum(np.abs(y) / t, np.abs(x) / (t * max(aspect, 1e-9))) - z
            dist = max(float(need.max()) * MARGIN, depth + 1.0)
        return replace(self, direction=tuple(d), up=tuple(u), focal_point=tuple(c), distance=float(dist),
                       parallel_scale=float(half))

    def position(self) -> np.ndarray:
        d, _, _ = self.axes()
        return np.asarray(self.focal_point, float) - (self.distance or 1.0) * d

    def zoomed(self, factor: float) -> Camera:
        """``factor`` > 1 zooms in."""
        if not self.fitted:
            return self
        if self.is_parallel:
            return replace(self, parallel_scale=self.parallel_scale / factor)
        return replace(self, distance=self.distance / factor)

    def unfitted(self) -> Camera:
        """The same view, fitted again when next drawn (Zoom All)."""
        return Camera(self.view, view_angle=self.view_angle, parallel=self.parallel)

    def settings(self) -> dict:
        return {k: (list(v) if isinstance(v, tuple) else v) for k, v in self.__dict__.items() if v is not None}


@dataclass(frozen=True)
class Visuals:
    """What a viewport draws: the cell outline, the bonds (when the frame has any) and the atom size (× the
    default: 0.22 of the van der Waals radius with bonds shown, 0.5 without)."""
    cell: bool = True
    bonds: bool = True
    radius_scale: float = 1.0

    def __post_init__(self):
        if not self.radius_scale > 0:
            raise ValueError("the atom size must be above 0")


def bounds_points(positions: np.ndarray, cell: np.ndarray | None = None, origin: np.ndarray | None = None
                  ) -> np.ndarray:
    """The points a fitted camera frames: the atoms and the cell's corners."""
    pos = np.asarray(positions, float).reshape(-1, 3)
    if cell is None:
        return pos
    m = np.asarray(cell, float).reshape(3, 3)
    o = np.zeros(3) if origin is None else np.asarray(origin, float)
    corners = np.array([o + i * m[0] + j * m[1] + k * m[2] for i in (0, 1) for j in (0, 1) for k in (0, 1)])
    return np.vstack([pos, corners])
