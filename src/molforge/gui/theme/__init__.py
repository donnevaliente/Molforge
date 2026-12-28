"""Theme manager: tokens.json → QSS + QPalette; follows the OS appearance and text size (design-system v0.2)."""
from __future__ import annotations

import json
from pathlib import Path

from PySide6.QtCore import QObject, Qt, Signal
from PySide6.QtGui import QColor, QFont, QFontDatabase, QGuiApplication, QPalette
from PySide6.QtWidgets import QApplication

TOKENS = json.loads((Path(__file__).parent / "tokens.json").read_text(encoding="utf-8"))
MONO_FAMILIES = ["Cascadia Mono", "Consolas", "SF Mono", "Menlo", "JetBrains Mono", "DejaVu Sans Mono"]


def _rgba(c: str) -> QColor:
    if c.startswith("rgba"):
        r, g, b, a = [float(x) for x in c[5:-1].split(",")]
        q = QColor(int(r), int(g), int(b))
        q.setAlphaF(a)
        return q
    return QColor(c)


class ThemeManager(QObject):
    changed = Signal()

    def __init__(self, app: QApplication):
        super().__init__()
        self.app = app
        self.base_pt = app.font().pointSizeF() or 9.0   # the OS font size = the user's text-size setting
        self.zoom = 1.0
        self.scheme = "light"
        hints = QGuiApplication.styleHints()
        hints.colorSchemeChanged.connect(lambda *_: self.apply())
        app.setStyle("Fusion")
        self.apply()

    # ---- tokens
    def t(self, key: str) -> str:
        return TOKENS[self.scheme][key]

    def color(self, key: str) -> QColor:
        return _rgba(self.t(key))

    def pt(self, role: str = "body") -> float:
        return max(7.5, self.base_pt * self.zoom * TOKENS["type"][role])  # caption floor ~10 px

    def mono_font(self, role: str = "mono") -> QFont:
        fams = set(QFontDatabase.families())
        f = QFont(next((m for m in MONO_FAMILIES if m in fams), "Monospace"))
        f.setStyleHint(QFont.StyleHint.Monospace)
        f.setPointSizeF(self.pt(role))
        return f

    def set_zoom(self, z: float) -> None:
        self.zoom = min(2.0, max(0.8, z))
        self.apply()

    # ---- apply
    def apply(self) -> None:
        scheme = QGuiApplication.styleHints().colorScheme()
        self.scheme = "dark" if scheme == Qt.ColorScheme.Dark else "light"  # Unknown → light (documented fallback)
        import os
        forced = os.environ.get("MOLFORGE_COLOR_SCHEME")       # development/testing only (screenshots, QA)
        if forced in ("light", "dark"):
            self.scheme = forced
        pal = QPalette()
        roles = {
            QPalette.ColorRole.Window: "bg.window", QPalette.ColorRole.Base: "bg.surface",
            QPalette.ColorRole.AlternateBase: "bg.window", QPalette.ColorRole.Button: "bg.surface",
            QPalette.ColorRole.Text: "text.primary", QPalette.ColorRole.WindowText: "text.primary",
            QPalette.ColorRole.ButtonText: "text.primary", QPalette.ColorRole.Highlight: "accent.fill",
            QPalette.ColorRole.HighlightedText: "accent.fg", QPalette.ColorRole.PlaceholderText: "text.tertiary",
            QPalette.ColorRole.ToolTipBase: "bg.raised", QPalette.ColorRole.ToolTipText: "text.primary",
            QPalette.ColorRole.Link: "accent",
        }
        for role, key in roles.items():
            pal.setColor(role, self.color(key))
        pal.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.Text, self.color("text.tertiary"))
        pal.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.ButtonText, self.color("text.tertiary"))
        pal.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.WindowText, self.color("text.tertiary"))
        self.app.setPalette(pal)
        f = QFont(self.app.font())
        f.setPointSizeF(self.pt("body"))
        self.app.setFont(f)
        self.app.setStyleSheet(self.qss())
        self.changed.emit()

    def qss(self) -> str:
        T = TOKENS[self.scheme]
        r = TOKENS["radius"]
        return f"""
        QMainWindow, QWidget#Canvas {{ background: {T['bg.window']}; }}
        QWidget {{ color: {T['text.primary']}; }}
        QFrame#Sidebar {{ background: {T['bg.sidebar']}; border-right: 1px solid {T['separator']}; }}
        QToolButton#RailButton {{ border: none; border-radius: {r['card']}px; padding: 8px 4px; margin: 2px 6px;
            color: {T['text.secondary']}; font-size: {self.pt('callout'):.1f}pt; }}
        QToolButton#RailButton:hover {{ background: {T['bg.hover']}; }}
        QToolButton#RailButton:checked {{ background: {T['bg.selected']}; color: {T['accent']}; font-weight: 600; }}
        QToolButton {{ padding: 3px 8px; }}
        QToolButton::menu-indicator {{ image: none; width: 0px; }}
        QFrame#Toolbar {{ background: {T['bg.window']}; border-bottom: 1px solid {T['separator']}; }}
        QLabel#WindowTitle {{ font-weight: 600; font-size: {self.pt('headline'):.1f}pt; }}
        QLabel#Subtitle, QLabel[role="secondary"] {{ color: {T['text.secondary']}; }}
        QLabel[role="caption"] {{ color: {T['text.secondary']}; font-size: {self.pt('caption'):.1f}pt; }}
        QLabel[role="title"] {{ font-weight: 600; font-size: {self.pt('title'):.1f}pt; }}
        QLabel[role="titleLarge"] {{ font-weight: 600; font-size: {self.pt('title.large'):.1f}pt; }}
        QLabel[role="headline"] {{ font-weight: 600; }}
        QLabel[status="ok"] {{ color: {T['success']}; }} QLabel[status="warning"] {{ color: {T['warning']}; }}
        QLabel[status="error"] {{ color: {T['danger']}; }} QLabel[status="info"] {{ color: {T['info']}; }}
        QPushButton {{ background: {T['bg.surface']}; border: 1px solid {T['separator']}; border-radius: {r['control']}px;
            padding: 4px 12px; min-height: 20px; }}
        QPushButton:hover {{ background: {T['bg.hover']}; }}
        QPushButton:focus {{ border: 2px solid {T['accent']}; }}
        QPushButton[variant="prominent"] {{ background: {T['accent.fill']}; color: {T['accent.fg']}; border: none;
            font-weight: 600; padding: 5px 14px; }}
        QPushButton[variant="prominent"]:disabled {{ background: {T['separator']}; color: {T['text.tertiary']}; }}
        QPushButton[variant="plain"] {{ border: none; background: transparent; color: {T['accent']}; }}
        QPushButton[variant="destructive"] {{ color: {T['danger']}; }}
        QPushButton:disabled, QPushButton[variant="plain"]:disabled, QPushButton[variant="destructive"]:disabled {{
            color: {T['text.tertiary']}; }}
        QLineEdit, QPlainTextEdit, QTextEdit, QSpinBox, QDoubleSpinBox, QComboBox {{
            background: {T['bg.surface']}; border: 1px solid {T['separator']}; border-radius: {r['control']}px;
            padding: 3px 6px; selection-background-color: {T['accent.fill']}; selection-color: {T['accent.fg']}; }}
        QLineEdit:focus, QPlainTextEdit:focus, QSpinBox:focus, QDoubleSpinBox:focus, QComboBox:focus {{
            border: 2px solid {T['accent']}; }}
        QFrame#Card {{ background: {T['bg.raised']}; border: 1px solid {T['separator']}; border-radius: {r['card']}px; }}
        QFrame#Card[selected="true"] {{ border: 2px solid {T['accent']}; }}
        QFrame#ViewPane {{ border: 1px solid {T['separator']}; border-radius: {r['control']}px; }}
        QFrame#ViewPane[active="true"] {{ border: 2px solid {T['accent']}; }}
        QToolButton#ViewCaption {{ border: none; background: transparent; color: {T['text.secondary']}; padding: 2px 4px; }}
        QToolButton#ViewCaption::menu-indicator {{ image: none; }}
        QFrame#Panel {{ background: {T['bg.surface']}; border: 1px solid {T['separator']}; border-radius: {r['card']}px; }}
        QFrame#Inspector {{ background: {T['bg.surface']}; border-left: 1px solid {T['separator']}; }}
        QTableWidget, QTreeWidget, QListWidget {{ background: {T['bg.surface']}; border: 1px solid {T['separator']};
            border-radius: {r['control']}px; gridline-color: {T['separator']}; }}
        QHeaderView::section {{ background: {T['bg.window']}; color: {T['text.secondary']}; border: none;
            border-bottom: 1px solid {T['separator']}; padding: 4px 6px; font-weight: 600; }}
        QTabWidget::pane {{ border: none; border-top: 1px solid {T['separator']}; }}
        QTabBar::tab {{ padding: 5px 12px; color: {T['text.secondary']}; border: none; }}
        QTabBar::tab:selected {{ color: {T['text.primary']}; border-bottom: 2px solid {T['accent']}; }}
        QSplitter::handle {{ background: {T['separator']}; }}
        QSplitter::handle:horizontal {{ width: 1px; }} QSplitter::handle:vertical {{ height: 1px; }}
        QStatusBar {{ background: {T['bg.window']}; border-top: 1px solid {T['separator']}; color: {T['text.secondary']};
            font-size: {self.pt('caption'):.1f}pt; }}
        QToolTip {{ background: {T['bg.raised']}; color: {T['text.primary']}; border: 1px solid {T['separator']}; }}
        QProgressBar {{ border: none; background: {T['separator']}; border-radius: 3px; max-height: 6px; text-align: center; }}
        QProgressBar::chunk {{ background: {T['accent.fill']}; border-radius: 3px; }}
        QScrollArea {{ border: none; background: transparent; }}
        """
