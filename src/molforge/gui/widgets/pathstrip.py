"""The thermodynamic path: design-system v0.2 §5 signature element.

Draws the protocol as T(t), the stroke coloured by temperature (path.cold → path.hot), stage
boundaries as hairlines, an optional measured-T overlay and a live "now" marker. Click a segment to
select its stage. Fully duplicated by the stage cards' numbers (never the only carrier of meaning).
"""
from __future__ import annotations

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QLinearGradient, QPainter, QPainterPath, QPen
from PySide6.QtWidgets import QSizePolicy, QToolTip, QWidget


def _mix(a: QColor, b: QColor, f: float) -> QColor:
    f = min(1.0, max(0.0, f))
    return QColor(int(a.red() + (b.red() - a.red()) * f), int(a.green() + (b.green() - a.green()) * f),
                  int(a.blue() + (b.blue() - a.blue()) * f))


class ThermoPathStrip(QWidget):
    stage_clicked = Signal(int)   # index into the protocol's stage list

    def __init__(self, theme, parent=None):
        super().__init__(parent)
        self.theme = theme
        self.segments: list[dict] = []   # {name, kind, t0, t1 (ps), T0, T1}
        self.measured: list[tuple[float, float]] = []
        self.now_ps: float | None = None
        self.highlight: tuple[float, float] | None = None
        self.selected: int | None = None
        self.setMinimumHeight(36)
        self.setMaximumHeight(36)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.setMouseTracking(True)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        theme.changed.connect(self.update)

    def set_protocol(self, protocol) -> None:
        self.segments = []
        t = 0.0
        if protocol is not None:
            for i, st in enumerate(protocol.stages()):
                if not st.enabled:
                    continue
                p = st.params
                if "steps" in p and "timestep" in p:
                    dur = float(p["steps"]) * float(p["timestep"]) / 1000.0
                    # a stage without a thermostat (a plugin's NVE, say) has a length but no set temperature
                    T0 = p.get("T_start")
                    T1 = p.get("T_stop", T0)
                    self.segments.append({"i": i, "name": st.name, "kind": st.kind, "t0": t, "t1": t + dur,
                                          "T0": None if T0 is None else float(T0),
                                          "T1": None if T1 is None else float(T1),
                                          "P": (p.get("P_start"), p.get("P_stop"))})
                    t += dur
                else:
                    self.segments.append({"i": i, "name": st.name, "kind": st.kind, "t0": t, "t1": t, "T0": None, "T1": None})
        total = self.segments[-1]["t1"] if self.segments else 0
        temps = [s["T0"] for s in self.segments if s["T0"] is not None] + [s["T1"] for s in self.segments if s["T1"] is not None]
        desc = (f"Thermodynamic path: {len(self.segments)} stages, "
                + (f"{min(temps):.0f} K to {max(temps):.0f} K, " if temps else "") + f"{total:.1f} ps")
        self.setAccessibleName(desc)
        self.setToolTip(desc)
        self.update()

    def set_measured(self, pts: list[tuple[float, float]], now_ps: float | None) -> None:
        self.measured, self.now_ps = pts, now_ps
        self.update()

    # ---- geometry
    def _total(self) -> float:
        return max((s["t1"] for s in self.segments), default=0.0) or 1.0

    # Colour uses a FIXED physical scale so a colour always means the same temperature across protocols
    # (298 K reads cool, a 600 K anneal reads hot), rather than stretching to each protocol's own range.
    COLOR_T = (200.0, 600.0)

    def _trange(self) -> tuple[float, float]:
        ts = [v for s in self.segments for v in (s["T0"], s["T1"]) if v is not None]
        ts += [T for _, T in self.measured]          # keep the measured overlay inside the strip
        if not ts:
            return 0.0, 1.0
        lo, hi = min(ts), max(ts)
        pad = max(10.0, 0.08 * (hi - lo))
        return lo - pad, hi + pad

    def _tcolor_frac(self, T: float) -> float:
        a, b = self.COLOR_T
        return (T - a) / (b - a)

    LABEL_BAND = 13   # px reserved at the top for stage labels, so the T(t) line never crosses them

    def _xy(self, t: float, T: float) -> QPointF:
        r = self.rect().adjusted(10, self.LABEL_BAND + 2, -10, -4)
        lo, hi = self._trange()
        return QPointF(r.left() + r.width() * t / self._total(), r.bottom() - r.height() * (T - lo) / (hi - lo))

    def paintEvent(self, e):
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        th = self.theme
        p.fillRect(self.rect(), th.color("bg.window"))
        cold, hot = th.color("path.cold"), th.color("path.hot")
        lo, hi = self._trange()
        sep = th.color("separator")
        for k, s in enumerate(self.segments):
            if s["T0"] is None:
                x = self._xy(s["t0"], lo).x()
                p.setPen(QPen(th.color("text.tertiary"), 1, Qt.PenStyle.DotLine))
                p.drawLine(QPointF(x, 4), QPointF(x, self.height() - 4))
                continue
            a, b = self._xy(s["t0"], s["T0"]), self._xy(s["t1"], s["T1"])
            grad = QLinearGradient(a, b)
            grad.setColorAt(0, _mix(cold, hot, self._tcolor_frac(s["T0"])))
            grad.setColorAt(1, _mix(cold, hot, self._tcolor_frac(s["T1"])))
            pen = QPen(grad, 3.0 if k == self.selected else 2.2)
            pen.setCapStyle(Qt.PenCapStyle.RoundCap)
            p.setPen(pen)
            p.drawLine(a, b)
            p.setPen(QPen(sep, 1))
            p.drawLine(QPointF(b.x(), 3), QPointF(b.x(), self.height() - 3))
            # stage label in caption text when the segment is wide enough
            f = p.font()
            f.setPointSizeF(self.theme.pt("caption"))
            p.setFont(f)
            txt = f"{s['name']} · {s['T1']:.0f} K"
            if b.x() - a.x() > p.fontMetrics().horizontalAdvance(txt) + 12:
                p.setPen(th.color("text.secondary"))
                p.drawText(QRectF(a.x() + 6, 0, b.x() - a.x() - 8, self.LABEL_BAND + 1),
                           Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter, txt)
        if self.highlight:
            x0, x1 = self._xy(self.highlight[0], lo).x(), self._xy(self.highlight[1], lo).x()
            c = th.color("accent")
            c.setAlpha(40)
            p.fillRect(QRectF(x0, 2, x1 - x0, self.height() - 4), c)
        if self.measured:
            path = QPainterPath(self._xy(*self.measured[0]))
            for t, T in self.measured[1:]:
                path.lineTo(self._xy(t, T))
            p.setPen(QPen(th.color("text.secondary"), 1))
            p.drawPath(path)
        if self.now_ps is not None:
            x = self._xy(self.now_ps, lo).x()
            p.setPen(QPen(th.color("accent"), 2))
            p.drawLine(QPointF(x, 2), QPointF(x, self.height() - 2))
        if not self.segments:
            p.setPen(th.color("text.tertiary"))
            p.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter, "Thermodynamic path appears when the protocol has MD stages")
        p.end()

    def _segment_at(self, x: float) -> int | None:
        lo, _ = self._trange()
        for k, s in enumerate(self.segments):
            if self._xy(s["t0"], lo).x() - 3 <= x <= self._xy(s["t1"], lo).x() + 3:
                return k
        return None

    def mouseMoveEvent(self, e):
        k = self._segment_at(e.position().x())
        if k is not None:
            s = self.segments[k]
            if s["T0"] is None:
                txt = f"{s['name']} ({s['kind']})"
            else:
                txt = f"{s['name']} ({s['kind'].upper()}): {s['T0']:.0f}→{s['T1']:.0f} K, {s['t1'] - s['t0']:.1f} ps"
                if s.get("P") and s["P"][0] is not None:
                    txt += f", {s['P'][0]:g}→{s['P'][1]:g} atm"
            QToolTip.showText(e.globalPosition().toPoint(), txt, self)

    def mousePressEvent(self, e):
        k = self._segment_at(e.position().x())
        if k is not None:
            self.selected = k
            self.stage_clicked.emit(self.segments[k]["i"])
            self.update()

    def keyPressEvent(self, e):
        if not self.segments:
            return
        if e.key() in (Qt.Key.Key_Right, Qt.Key.Key_Left):
            d = 1 if e.key() == Qt.Key.Key_Right else -1
            self.selected = (0 if self.selected is None else (self.selected + d) % len(self.segments))
            self.stage_clicked.emit(self.segments[self.selected]["i"])
            self.update()
