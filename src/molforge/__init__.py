"""MolForge: GUI molecular dynamics suite (build -> simulate -> submit -> visualize)."""

__version__ = "0.5.0"

from .core import home as _home

_home.isolate_from_env()   # tests, examples and documentation scripts never reach the user's own home
