"""The loading screen shown while MolForge starts (the 2026-11-28 design, ``assets/branding``).

Painted from the design's own values (a 1280 × 720 artboard, scaled to the screen): the logo (``logo.svg``) with its
dot orbiting once every 9 s, "Mol" and "Forge" in Space Grotesk 700 (bundled, SIL Open Font License), the tagline, a
280 × 3 bar whose fill slides across every 1.6 s, what is loading, and the version.
"""
from __future__ import annotations

import math
import time
from pathlib import Path

from PySide6.QtCore import QPointF, QRectF, Qt, QTimer
from PySide6.QtGui import QColor, QFont, QFontDatabase, QFontMetricsF, QGuiApplication, QPainter, QPainterPath
from PySide6.QtWidgets import QWidget

BRANDING = Path(__file__).parent / "assets" / "branding"
W, H = 1280.0, 720.0                       # the design's artboard
BG, TITLE, ACCENT, TAG, BAR_BG, STATUS, VERSION, ORBIT = ("#0A101C", "#F3F6FB", "#F5A524", "#9FB0C8", "#1C2840",
                                                          "#8494AD", "#6F7F99", "#B5F0E8")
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
    return QIcon(str(BRANDING / "mark-512.png"))


class Splash(QWidget):
    """``message(text)`` says what is loading; ``finish()`` closes it."""

    def __init__(self, version: str = ""):
        super().__init__(None, Qt.WindowType.SplashScreen | Qt.WindowType.FramelessWindowHint
                         | Qt.WindowType.WindowStaysOnTopHint)
        from PySide6.QtSvg import QSvgRenderer
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self.setAccessibleName("MolForge is starting")
        self.version = version
        self.text = "Starting…"
        self.logo = QSvgRenderer(str(BRANDING / "logo.svg"))
        self.family = title_family()
        screen = QGuiApplication.primaryScreen().availableGeometry()
        self.s = max(0.45, min(0.75, 0.66 * screen.width() / W, 0.66 * screen.height() / H))
        self.resize(int(W * self.s), int(H * self.s))
        self.move(screen.center() - self.rect().center())
        self.t0 = time.monotonic()
        self.timer = QTimer(self)
        self.timer.timeout.connect(self.update)
        self.timer.start(33)

    def message(self, text: str) -> None:
        from PySide6.QtWidgets import QApplication
        self.text = text
        self.setAccessibleDescription(text)
        self.repaint()
        QApplication.processEvents()

    def finish(self) -> None:
        self.timer.stop()
        self.close()

    # ---- painting, in the artboard's coordinates
    def paintEvent(self, _e):
        p = QPainter(self)
        p.setRenderHints(QPainter.RenderHint.Antialiasing | QPainter.RenderHint.TextAntialiasing
                         | QPainter.RenderHint.SmoothPixmapTransform)
        p.scale(self.s, self.s)
        p.fillRect(QRectF(0, 0, W, H), QColor(BG))
        t = time.monotonic() - self.t0
        top = (H - 441.0) / 2                                  # the column: 220 + 28 + 64 + 16 + 24 + 56 + 3 + 14 + 16
        box = QRectF(W / 2 - 110, top, 220, 220)
        self.logo.render(p, box)
        k = 220 / 200                                          # the logo's viewBox is 200 units
        a = 2 * math.pi * (t % 9.0) / 9.0                      # one turn in 9 s
        dx, dy = 62.0, -62.0                                    # the dot at (162, 38) around the centre (100, 100)
        x = 100 + dx * math.cos(a) - dy * math.sin(a)
        y = 100 + dx * math.sin(a) + dy * math.cos(a)
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(QColor(ORBIT))
        p.drawEllipse(QPointF(box.left() + x * k, box.top() + y * k), 5.5 * k, 5.5 * k)
        # "Mol" + "Forge"
        f = QFont(self.family)
        f.setPixelSize(64)
        f.setWeight(QFont.Weight.Bold)
        f.setLetterSpacing(QFont.SpacingType.AbsoluteSpacing, -1.5)
        p.setFont(f)
        fm = QFontMetricsF(f)
        w1, w2 = fm.horizontalAdvance("Mol"), fm.horizontalAdvance("Forge")
        x0, base = W / 2 - (w1 + w2) / 2, box.bottom() + 28 + fm.ascent() - (fm.height() - 64) / 2
        p.setPen(QColor(TITLE))
        p.drawText(QPointF(x0, base), "Mol")
        p.setPen(QColor(ACCENT))
        p.drawText(QPointF(x0 + w1, base), "Forge")
        y = box.bottom() + 28 + 64
        # the tagline
        f2 = QFont("Inter")
        f2.setFamilies(["Inter", "Segoe UI", "Helvetica Neue", "Arial"])
        f2.setPixelSize(20)
        f2.setItalic(True)
        f2.setLetterSpacing(QFont.SpacingType.AbsoluteSpacing, 0.4)
        p.setFont(f2)
        p.setPen(QColor(TAG))
        p.drawText(QRectF(0, y + 16, W, 26), Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignTop,
                   "Seeing the world in few atoms")
        y += 16 + 24
        # the bar: a 40 % fill sliding from -100 % to +250 % of its width, ease-in-out, every 1.6 s
        bar = QRectF(W / 2 - 140, y + 56, 280, 3)
        clip = QPainterPath()
        clip.addRoundedRect(bar, 1.5, 1.5)
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(QColor(BAR_BG))
        p.drawPath(clip)
        u = (t % 1.6) / 1.6
        ease = u * u * (3 - 2 * u)
        fw = 0.4 * bar.width()
        p.save()
        p.setClipPath(clip)
        p.setBrush(QColor(ACCENT))
        p.drawRoundedRect(QRectF(bar.left() + fw * (-1.0 + 3.5 * ease), bar.top(), fw, 3), 1.5, 1.5)
        p.restore()
        # what is loading, and the version
        f3 = QFont(f2)
        f3.setItalic(False)
        f3.setLetterSpacing(QFont.SpacingType.AbsoluteSpacing, 0)
        f3.setPixelSize(13)
        p.setFont(f3)
        p.setPen(QColor(STATUS))
        p.drawText(QRectF(0, bar.bottom() + 14, W, 20), Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignTop,
                   self.text)
        if self.version:
            f3.setPixelSize(12)
            p.setFont(f3)
            p.setPen(QColor(VERSION))
            p.drawText(QRectF(0, 0, W - 32, H - 24), Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignBottom,
                       f"v{self.version}")
        p.end()
