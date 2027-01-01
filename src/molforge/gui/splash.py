"""The loading screen shown while MolForge starts (the 2026-12-28 "Bond M" design, ``assets/branding``).

Painted from the design's own values (a 960 × 600 artboard, scaled to the screen): the M mark (``logo.svg``, in the
artboard's coordinates), "MolForge" in Space Grotesk 700 (bundled, SIL Open Font License), the tagline, what is loading
with a percentage, a progress bar and the version. Nothing is animated: the imports hold the GUI thread, so only
:meth:`Splash.message` can repaint.
"""
from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QFont, QFontDatabase, QFontMetricsF, QGuiApplication, QPainter
from PySide6.QtWidgets import QWidget

BRANDING = Path(__file__).parent / "assets" / "branding"
W, H = 960.0, 600.0                        # the design's artboard
BG, TITLE, TAG, STATUS, BAR_BG, BAR = "#0F2326", "#EEF1F3", "#A9C0C2", "#C9D6D7", "#24403F", "#EF5A3C"
_FAMILY: str | None = None


def title_family() -> str:
    """Space Grotesk, loaded once from the bundled font (a system sans serif if it cannot be)."""
    global _FAMILY
    if _FAMILY is None:
        fid = QFontDatabase.addApplicationFont(str(BRANDING / "fonts" / "SpaceGrotesk[wght].ttf"))
        fams = QFontDatabase.applicationFontFamilies(fid) if fid >= 0 else []
        _FAMILY = fams[0] if fams else "Segoe UI"
    return _FAMILY


def app_icon():
    from PySide6.QtGui import QIcon
    return QIcon(str(BRANDING / "molforge.ico"))        # every size, with the thicker M below 48 px


class Splash(QWidget):
    """``message(text, percent)`` says what is loading and how far start-up is; ``finish()`` closes it."""

    def __init__(self, version: str = ""):
        super().__init__(None, Qt.WindowType.SplashScreen | Qt.WindowType.FramelessWindowHint)
        from PySide6.QtSvg import QSvgRenderer
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self.setAccessibleName("MolForge is starting")
        self.version = version
        self.text = "Starting…"
        self.percent = 0
        self.logo = QSvgRenderer(str(BRANDING / "logo.svg"))
        self.family = title_family()
        screen = QGuiApplication.primaryScreen().availableGeometry()
        # never below 0.8: the smallest text (15 px on the artboard) stays at least 12 px
        self.s = max(0.8, min(1.0, 0.6 * screen.width() / W, 0.66 * screen.height() / H))
        self.resize(int(W * self.s), int(H * self.s))
        self.move(screen.center() - self.rect().center())

    def message(self, text: str, percent: int | None = None) -> None:
        from PySide6.QtWidgets import QApplication
        self.text = text
        if percent is not None:
            self.percent = percent
        self.setAccessibleDescription(f"{text} {self.percent} %")
        self.repaint()
        QApplication.processEvents()

    def finish(self) -> None:
        self.close()

    # ---- painting, in the artboard's coordinates
    def paintEvent(self, _e):
        p = QPainter(self)
        p.setRenderHints(QPainter.RenderHint.Antialiasing | QPainter.RenderHint.TextAntialiasing
                         | QPainter.RenderHint.SmoothPixmapTransform)
        p.scale(self.s, self.s)
        p.fillRect(QRectF(0, 0, W, H), QColor(BG))
        self.logo.render(p, QRectF(405.75, 150.5, 148, 148))

        def font(family: str, size: int, bold: bool = False) -> QFont:
            f = QFont(family)
            f.setFamilies([family, "Segoe UI", "Helvetica Neue", "Arial"])
            f.setPixelSize(size)
            f.setWeight(QFont.Weight.Bold if bold else QFont.Weight.Normal)
            p.setFont(f)
            return f

        def line(x: float, baseline: float, text: str, color: str, align: float = 0.0):
            p.setPen(QColor(color))                             # align: 0 left, 0.5 centred, 1 right of x
            p.drawText(QPointF(x - align * QFontMetricsF(p.font()).horizontalAdvance(text), baseline), text)

        font(self.family, 60, bold=True)
        line(W / 2, 378, "MolForge", TITLE, 0.5)
        font("Inter", 18)
        line(W / 2, 418, "Build, simulate and watch molecules in one place", TAG, 0.5)
        font("Inter", 15)
        room = W - 112 - 60                                     # leaves the percentage its place
        line(56, 537, QFontMetricsF(p.font()).elidedText(self.text, Qt.TextElideMode.ElideMiddle, room), STATUS)
        line(W - 56, 537, f"{self.percent}%", STATUS, 1.0)
        line(W - 56, 582, f"v{self.version}" if self.version else "", TAG, 1.0)
        p.setPen(Qt.PenStyle.NoPen)
        bar = QRectF(56, 552, W - 112, 4)
        p.setBrush(QColor(BAR_BG))
        p.drawRoundedRect(bar, 2, 2)
        if self.percent > 0:
            p.setBrush(QColor(BAR))
            p.drawRoundedRect(QRectF(bar.left(), bar.top(), bar.width() * self.percent / 100, 4), 2, 2)
        p.end()
