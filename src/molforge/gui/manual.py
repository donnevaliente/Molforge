"""Help › User Manual: the Markdown manual in docs/manual/, opened as web pages in the default browser.

Until 2026-12-03 the manual was a Qt window that closed with MolForge. It now opens in the browser (user request
2026-12-03), so it stays open on its own, in tabs, while MolForge runs or after it closes. The pages are built by
:mod:`molforge.core.manual` into a cache folder and rebuilt only when the manual changes.
"""
from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QUrl
from PySide6.QtGui import QDesktopServices

from molforge.core.manual import build, manual_dir, page_url, slug  # noqa: F401  (re-exported for callers and tests)


def open_in_browser(path: Path) -> bool:
    """Open a local page in the default browser (a seam the tests replace)."""
    return QDesktopServices.openUrl(QUrl.fromLocalFile(str(path)))


def open_manual(page: str = "README.md", fragment: str = "") -> Path:
    """Build the pages if the manual changed, open ``page`` (a chapter's .md name) at ``fragment`` in the browser,
    and return the file opened. Raises FileNotFoundError when this copy has no docs/manual."""
    if "#" in page and not fragment:
        page, _, fragment = page.partition("#")
    out = build()
    target = page_url(out, page or "README.md", fragment)
    if not target.exists():                            # a chapter that is not there: the contents instead
        target = page_url(out, "README.md")
    open_in_browser(target)
    return target
