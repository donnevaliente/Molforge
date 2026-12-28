"""The API reference (roadmap 6.6) is generated from docstrings: every class, method and function that
``molforge.api`` exports has one, and the reference page lists every exported name."""
from __future__ import annotations

import inspect
from pathlib import Path

import molforge.api as api

INDEX = Path(__file__).resolve().parents[1] / "docs" / "api" / "index.md"


def _undocumented() -> list[str]:
    missing = []
    for name in api.__all__:
        obj = getattr(api, name)
        if not (inspect.isclass(obj) or inspect.isfunction(obj)):
            continue
        if not (obj.__doc__ or "").strip():
            missing.append(name)
        if inspect.isclass(obj):
            for attr, val in vars(obj).items():
                if not attr.startswith("_") and inspect.isfunction(val) and not (val.__doc__ or "").strip():
                    missing.append(f"{name}.{attr}")
    return missing


def test_every_exported_class_method_and_function_has_a_docstring():
    assert _undocumented() == []


def test_the_reference_page_lists_every_exported_name():
    text = INDEX.read_text(encoding="utf-8")
    absent = [n for n in api.__all__ if f"molforge.api.{n}" not in text]
    assert absent == []
