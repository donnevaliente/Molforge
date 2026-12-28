"""Rendering (docs/phase4.md stage 4.5): scenes, cameras, images and videos of a pipeline's frames.

Uses VTK, never Qt, so images and videos render headless (``molforge render``) as well as from the GUI. ``core``
does not import this package (the import contract keeps VTK out of it).
"""
from .view import TITLES, VIEWS, Camera, Visuals

__all__ = ["TITLES", "VIEWS", "Camera", "Visuals"]
