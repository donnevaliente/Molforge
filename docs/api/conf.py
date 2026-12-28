"""Sphinx configuration of the MolForge API reference (roadmap 6.6): every name ``molforge.api`` exports, from its
docstrings. Build: ``python -m sphinx -W -n -b html docs/api docs/api/_build`` (needs the ``docs`` extra); CI builds it the same
way, so a broken reference or a warning fails the build."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from molforge.core.plugins import API_LABEL

project = "MolForge"
author = "the MolForge authors"
copyright = "MolForge authors, BSD-3-Clause"
release = API_LABEL

extensions = ["sphinx.ext.autodoc", "sphinx.ext.napoleon", "sphinx.ext.viewcode", "myst_parser"]
source_suffix = {".md": "markdown"}
master_doc = "index"
exclude_patterns = ["_build"]

autodoc_member_order = "bysource"
autodoc_typehints = "description"
autodoc_default_options = {"members": True, "undoc-members": True, "show-inheritance": True}
autodoc_mock_imports = ["PySide6", "vtk"]           # the API imports no Qt; mocked in case a dependency does
myst_enable_extensions = ["colon_fence"]

# -n (nitpicky): every type named in a signature must resolve. The build runs offline (no intersphinx), so the
# standard library's and numpy's types are named here instead of linked; MolForge's own types are documented in
# index.md, under "Types you meet but do not import".
nitpicky = True
nitpick_ignore = [("py:class", n) for n in (
    "numpy.ndarray", "np.ndarray", "pathlib.Path", "Path", "pathlib.PurePosixPath", "threading.Event",
    "collections.abc.Callable",
)]

html_theme = "alabaster"
html_title = f"MolForge plugin API {API_LABEL}"

# ADR-0036: every member of an exported class that is not promised says so, from the same list the tests check
from molforge.core.plugins.contract import promised  # noqa: E402

NOT_PROMISED = ("*Not part of plugin API v1:* reachable, but it may change in a 1.x release (named in the CHANGELOG). "
                "Use only the promised members in a plugin (ADR-0036).")


def _mark_unpromised(app, what, name, obj, options, lines):
    parts = name.split(".")
    if what not in ("method", "attribute", "property", "classmethod", "staticmethod") or len(parts) < 2:
        return
    cls, member = parts[-2], parts[-1]
    if not member.startswith("_") and not promised(cls, member):
        lines[:0] = [NOT_PROMISED, ""]


def setup(app):
    app.connect("autodoc-process-docstring", _mark_unpromised)
