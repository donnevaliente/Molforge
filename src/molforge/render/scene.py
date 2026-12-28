"""What a viewport draws, as VTK data shared by every viewport and renderer (ADR-0003; docs/phase4.md stage 4.5).

A ``Scene`` holds one frame's atoms, half-bonds and cell as ``vtkPolyData``. ``actors(visuals)`` makes a new set of
mappers and actors over that data, one set per renderer, so several viewports show the same frame with their own
visual elements, and ``update`` moves every one of them at once. Only an OpenGL context is per window; the data are
not.
"""
from __future__ import annotations

import numpy as np
import vtk
from rdkit import Chem
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray

from .view import Camera, Visuals, bounds_points

_PT = Chem.GetPeriodicTable()
# Jmol/CPK element colours (design-system §8)
JMOL = {1: "#FFFFFF", 5: "#FFB5B5", 6: "#909090", 7: "#3050F8", 8: "#FF0D0D", 9: "#90E050", 14: "#F0C8A0",
        15: "#FF8000", 16: "#FFFF30", 17: "#1FF01F", 35: "#A62929", 53: "#940094", 11: "#AB5CF2", 26: "#E06633",
        13: "#BFA6A6", 12: "#8AFF00", 20: "#3DFF00", 29: "#C88033", 30: "#7D80B0"}
UNKNOWN = "#FF1493"
LARGE = 300_000            # atoms: points instead of glyph spheres, and no bonds
STICKS = 50_000            # atoms: bonds as instanced cylinders below this, lines above
STICK_RADIUS = 0.12        # Å


def element_rgb(z: int) -> tuple[int, int, int]:
    h = JMOL.get(int(z), UNKNOWN).lstrip("#")
    return tuple(int(h[i:i + 2], 16) for i in (0, 2, 4))


_RGB = np.array([element_rgb(z) for z in range(119)], np.uint8)
_RVDW = np.array([_PT.GetRvdw(z) if z > 0 else 1.7 for z in range(119)])


def hex_rgb(h: str) -> tuple[float, float, float]:
    c = h.lstrip("#")
    return tuple(int(c[i:i + 2], 16) / 255 for i in (0, 2, 4))


def _vtk_points(a: np.ndarray) -> vtk.vtkPoints:
    p = vtk.vtkPoints()
    p.SetData(numpy_to_vtk(np.ascontiguousarray(a, np.float64), deep=True))
    return p


class Scene:
    """One frame to draw. ``elements``: atomic numbers; ``colors``: per-atom RGB in 0-1 (a pipeline's ``color``
    column), NaN rows keep the element colour; ``bonds``: atom index pairs."""

    def __init__(self, elements, positions, bonds=None, cell=None, origin=None, colors=None):
        z = np.clip(np.asarray(elements, int).reshape(-1), 0, 118)
        self.elements = z
        self.n = len(z)
        self.positions = np.asarray(positions, float).reshape(-1, 3).copy()
        self.bonds = np.asarray(bonds if bonds is not None else np.zeros((0, 2)), int).reshape(-1, 2)
        self.cell = None if cell is None else np.asarray(cell, float).reshape(3, 3)
        self.origin = np.zeros(3) if origin is None else np.asarray(origin, float).reshape(3)
        self.large = self.n > LARGE
        self.atoms = vtk.vtkPolyData()
        self.points = _vtk_points(self.positions)
        self.atoms.SetPoints(self.points)
        self._set_colors(colors)
        sarr = numpy_to_vtk(_RVDW[z].copy(), deep=True)
        sarr.SetName("scale")
        self.atoms.GetPointData().AddArray(sarr)
        self.bond_poly = None              # lines (large systems)
        self.bond_points = None
        self.stick_poly = None             # one point per half-bond: centre, direction, length, colour
        if len(self.bonds) and not self.large:
            if self.n < STICKS:
                self._make_sticks()
            else:
                self._make_bonds()
        self.cell_poly = self._make_cell() if self.cell is not None else None

    # ---- data
    def _set_colors(self, colors) -> None:
        cols = _RGB[self.elements].copy()
        if colors is not None:
            c = np.asarray(colors, float).reshape(-1, 3)
            ok = np.isfinite(c).all(axis=1)
            cols[ok] = np.clip(np.round(c[ok] * 255), 0, 255).astype(np.uint8)
        self.rgb = cols
        carr = numpy_to_vtk(cols, deep=True)
        carr.SetName("colors")
        self.atoms.GetPointData().SetScalars(carr)
        if getattr(self, "bond_poly", None) is not None:
            self._bond_colors()
        if getattr(self, "stick_poly", None) is not None:
            self._stick_colors()

    def bond_ends(self, pos: np.ndarray) -> np.ndarray:
        """Atoms, then the far end of each half-bond (two per bond). With a periodic cell the half-bonds point to the
        nearest image of the partner (2026-11-21: a cured network's bonds across the boundary were drawn straight
        through the box)."""
        b = self.bonds
        d = pos[b[:, 1]] - pos[b[:, 0]]
        if self.cell is not None and len(d) and abs(np.linalg.det(self.cell)) > 1e-9:
            f = d @ np.linalg.inv(self.cell)
            d = (f - np.round(f)) @ self.cell
        ends = np.empty((2 * len(b), 3))
        ends[0::2] = pos[b[:, 0]] + d / 2
        ends[1::2] = pos[b[:, 1]] - d / 2
        return np.vstack([pos, ends])

    def _make_bonds(self) -> None:
        n, b = self.n, self.bonds
        k = np.arange(len(b))
        conn = np.empty((2 * len(b), 2), np.int64)              # two half-bonds per bond: atom -> its half's end
        conn[0::2, 0], conn[0::2, 1] = b[:, 0], n + 2 * k
        conn[1::2, 0], conn[1::2, 1] = b[:, 1], n + 2 * k + 1
        self.bond_points = _vtk_points(self.bond_ends(self.positions))
        poly = vtk.vtkPolyData()
        poly.SetPoints(self.bond_points)
        ca = vtk.vtkCellArray()
        ca.SetData(numpy_to_vtkIdTypeArray(np.arange(0, 4 * len(b) + 1, 2, dtype=np.int64), deep=True),
                   numpy_to_vtkIdTypeArray(conn.reshape(-1), deep=True))
        poly.SetLines(ca)
        self.bond_poly = poly
        self._bond_colors()

    # 2026-11-27: tubes (vtkTubeFilter) were rebuilt on the CPU each frame, 111 ms of a 1,008-atom video frame;
    # instanced cylinders move with a few NumPy arrays.
    def _stick_arrays(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        pos = self.positions
        ends = self.bond_ends(pos)[self.n:]
        starts = pos[self.bonds].reshape(-1, 3)                  # half 2k from atom i of bond k, 2k+1 from atom j
        d = ends - starts
        length = np.linalg.norm(d, axis=1)
        scale = np.c_[length, np.ones_like(length), np.ones_like(length)]
        return (starts + ends) / 2, d, scale

    def _make_sticks(self) -> None:
        c, d, s = self._stick_arrays()
        poly = vtk.vtkPolyData()
        self.stick_points = _vtk_points(c)
        poly.SetPoints(self.stick_points)
        for name, arr in (("dir", d), ("len", s)):
            a = numpy_to_vtk(np.ascontiguousarray(arr), deep=True)
            a.SetName(name)
            poly.GetPointData().AddArray(a)
        self.stick_poly = poly
        self._stick_colors()

    def _stick_colors(self) -> None:
        cc = numpy_to_vtk(np.ascontiguousarray(self.rgb[self.bonds].reshape(-1, 3), np.uint8), deep=True)
        cc.SetName("colors")
        self.stick_poly.GetPointData().SetScalars(cc)

    def _move_sticks(self) -> None:
        c, d, s = self._stick_arrays()
        self.stick_points.SetData(numpy_to_vtk(np.ascontiguousarray(c), deep=True))
        pd = self.stick_poly.GetPointData()
        for name, arr in (("dir", d), ("len", s)):
            a = numpy_to_vtk(np.ascontiguousarray(arr), deep=True)
            a.SetName(name)
            pd.AddArray(a)                                      # replaces the array of that name
        self.stick_poly.Modified()

    def _bond_colors(self) -> None:
        cc = np.ascontiguousarray(self.rgb[self.bonds].reshape(-1, 3), np.uint8)   # per half-bond: atom i, atom j
        self.bond_poly.GetCellData().SetScalars(numpy_to_vtk(cc, deep=True))

    def _make_cell(self) -> vtk.vtkPolyData:
        m, o = self.cell, self.origin
        corners = np.array([o + i * m[0] + j * m[1] + k * m[2] for i in (0, 1) for j in (0, 1) for k in (0, 1)])
        edges = [(0, 1), (0, 2), (0, 4), (1, 3), (1, 5), (2, 3), (2, 6), (3, 7), (4, 5), (4, 6), (5, 7), (6, 7)]
        poly = vtk.vtkPolyData()
        poly.SetPoints(_vtk_points(corners))
        lines = vtk.vtkCellArray()
        for a, b in edges:
            ln = vtk.vtkLine()
            ln.GetPointIds().SetId(0, a)
            ln.GetPointIds().SetId(1, b)
            lines.InsertNextCell(ln)
        poly.SetLines(lines)
        return poly

    def matches(self, n: int, bonds=None) -> bool:
        """Whether a frame of ``n`` atoms with ``bonds`` can be shown by ``update`` (same atoms and bonds)."""
        b = np.asarray(bonds if bonds is not None else np.zeros((0, 2)), int).reshape(-1, 2)
        return n == self.n and b.shape == self.bonds.shape and bool(np.array_equal(b, self.bonds))

    def update(self, positions, colors=None, cell=None, origin=None) -> None:
        """New positions (and colours, and cell) for the same atoms and bonds: every actor over this scene moves."""
        self.positions = np.asarray(positions, float).reshape(-1, 3).copy()
        self.points.SetData(numpy_to_vtk(np.ascontiguousarray(self.positions), deep=True))
        self.points.Modified()
        if colors is not None or getattr(self, "_had_colors", False):
            self._set_colors(colors)
        self._had_colors = colors is not None
        if cell is not None:
            self.cell = np.asarray(cell, float).reshape(3, 3)
            self.origin = np.zeros(3) if origin is None else np.asarray(origin, float).reshape(3)
            if self.cell_poly is not None:
                fresh = self._make_cell()
                self.cell_poly.SetPoints(fresh.GetPoints())
                self.cell_poly.Modified()
        if self.bond_points is not None:
            self.bond_points.SetData(numpy_to_vtk(np.ascontiguousarray(self.bond_ends(self.positions)), deep=True))
            self.bond_points.Modified()
        if self.stick_poly is not None:
            self._move_sticks()
        self.atoms.Modified()

    def bounds_points(self, pad: float = 1.0) -> np.ndarray:
        """The atoms' box grown by ``pad`` Å (an atom's drawn radius) and the cell's corners: what a fitted
        camera frames."""
        pos = self.positions
        if len(pos):
            lo, hi = pos.min(0) - pad, pos.max(0) + pad
            pos = np.array([lo, hi])
        return bounds_points(pos, self.cell, self.origin)

    # ---- actors
    def actors(self, visuals: Visuals | None = None) -> list[vtk.vtkActor]:
        """A fresh set of actors over this scene's data, for one renderer."""
        v = visuals or Visuals()
        out = []
        if self.n == 0:
            return out
        with_bonds = v.bonds and (self.bond_poly is not None or self.stick_poly is not None)
        factor = (0.22 if with_bonds else 0.5) * v.radius_scale
        if self.large:
            mapper = vtk.vtkPointGaussianMapper()
            mapper.SetScaleArray("scale")
            mapper.SetScaleFactor(factor)
        else:
            sphere = vtk.vtkSphereSource()
            res = 20 if self.n < 2000 else (12 if self.n < 50_000 else 8)
            sphere.SetThetaResolution(res)
            sphere.SetPhiResolution(res)
            mapper = vtk.vtkGlyph3DMapper()
            mapper.SetSourceConnection(sphere.GetOutputPort())
            mapper.SetScaleArray("scale")
            mapper.SetScaleModeToScaleByMagnitude()
            mapper.SetScaleFactor(factor)
        mapper.SetInputData(self.atoms)
        mapper.SetScalarModeToUsePointFieldData()
        mapper.SelectColorArray("colors")
        mapper.SetColorModeToDirectScalars()
        actor = vtk.vtkActor()
        actor.SetMapper(mapper)
        actor.GetProperty().SetSpecular(0.3)
        actor.GetProperty().SetSpecularPower(30)
        out.append(actor)
        if with_bonds and self.stick_poly is not None:
            stick = vtk.vtkLineSource()                       # a unit cylinder along x, the glyphs' direction
            stick.SetPoint1(-0.5, 0, 0)
            stick.SetPoint2(0.5, 0, 0)
            tube = vtk.vtkTubeFilter()                        # once per actor; the frames only move instances
            tube.SetInputConnection(stick.GetOutputPort())
            tube.SetRadius(STICK_RADIUS * min(v.radius_scale, 1.5))
            tube.SetNumberOfSides(12)
            tube.CappingOn()
            mapper = vtk.vtkGlyph3DMapper()
            mapper.SetSourceConnection(tube.GetOutputPort())
            mapper.SetInputData(self.stick_poly)
            mapper.SetOrientationArray("dir")
            mapper.SetOrientationModeToDirection()
            mapper.SetScaleArray("len")
            mapper.SetScaleModeToScaleByVectorComponents()
            mapper.SetScalarModeToUsePointFieldData()
            mapper.SelectColorArray("colors")
            mapper.SetColorModeToDirectScalars()
            actor = vtk.vtkActor()
            actor.SetMapper(mapper)
            actor.GetProperty().SetSpecular(0.3)
            actor.GetProperty().SetSpecularPower(30)
            out.append(actor)
        elif with_bonds:
            mapper = vtk.vtkPolyDataMapper()
            mapper.SetInputData(self.bond_poly)
            mapper.SetScalarModeToUseCellData()
            mapper.SetColorModeToDirectScalars()
            actor = vtk.vtkActor()
            actor.SetMapper(mapper)
            actor.GetProperty().SetLineWidth(1.5)
            out.append(actor)
        if v.cell and self.cell_poly is not None:
            mapper = vtk.vtkPolyDataMapper()
            mapper.SetInputData(self.cell_poly)
            mapper.ScalarVisibilityOff()
            actor = vtk.vtkActor()
            actor.SetMapper(mapper)
            actor.GetProperty().SetColor(0.45, 0.45, 0.5)
            actor.GetProperty().LightingOff()
            out.append(actor)
        return out


# ---------------------------------------------------------------------------------------------------- cameras
def apply_camera(renderer: vtk.vtkRenderer, camera: Camera, points: np.ndarray | None = None,
                 aspect: float | None = None) -> Camera:
    """Put ``camera`` on ``renderer``; a camera without a focal point is fitted to ``points`` first. Returns the
    camera as placed."""
    if not camera.fitted:
        if aspect is None:
            w, h = renderer.GetSize()
            aspect = w / h if w and h else 1.0
        camera = camera.fit(points if points is not None else np.zeros((1, 3)), aspect)
    d, _, u = camera.axes()
    c = renderer.GetActiveCamera()
    c.SetFocalPoint(*camera.focal_point)
    c.SetPosition(*camera.position())
    c.SetViewUp(*u)
    c.SetParallelProjection(camera.is_parallel)
    c.SetParallelScale(camera.parallel_scale)
    c.SetViewAngle(camera.view_angle)
    renderer.ResetCameraClippingRange()
    return camera


def read_camera(renderer: vtk.vtkRenderer, view: str = "perspective") -> Camera:
    """The renderer's camera as a ``Camera`` (after the user rotated, panned or zoomed it)."""
    c = renderer.GetActiveCamera()
    fp, pos = np.array(c.GetFocalPoint()), np.array(c.GetPosition())
    d = fp - pos
    dist = float(np.linalg.norm(d))
    return Camera(view, direction=tuple(d / dist) if dist else None, up=tuple(c.GetViewUp()),
                  focal_point=tuple(fp), distance=dist, parallel_scale=float(c.GetParallelScale()),
                  view_angle=float(c.GetViewAngle()), parallel=bool(c.GetParallelProjection()))
