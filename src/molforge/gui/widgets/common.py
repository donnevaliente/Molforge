"""Small shared widgets: buttons with variants, LAMMPS highlighter, schema forms, themed plots, empty states."""
from __future__ import annotations

import re

import pyqtgraph as pg
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QFont, QSyntaxHighlighter, QTextCharFormat
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QFormLayout,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QProgressBar,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)


def button(text: str, variant: str = "", tooltip: str = "") -> QPushButton:
    b = QPushButton(text)
    if variant:
        b.setProperty("variant", variant)
    if tooltip:
        b.setToolTip(tooltip)
    b.setAccessibleName(text)
    return b


def label(text: str, role: str = "", status: str = "") -> QLabel:
    lab = QLabel(text)
    if role:
        lab.setProperty("role", role)
    if status:
        lab.setProperty("status", status)
    lab.setWordWrap(True)
    return lab


class _Waiting(QDialog):
    """Shown while something is read; it cannot be closed, only waited for."""

    def __init__(self, text: str, parent=None):
        super().__init__(parent, Qt.WindowType.Dialog | Qt.WindowType.CustomizeWindowHint | Qt.WindowType.WindowTitleHint)
        self.setWindowTitle("MolForge")
        self.setWindowModality(Qt.WindowModality.ApplicationModal)
        v = QVBoxLayout(self)
        v.addWidget(QLabel(text))
        bar = QProgressBar()
        bar.setRange(0, 0)
        bar.setAccessibleName(text)
        v.addWidget(bar)

    def reject(self):
        pass


def run_waiting(parent, text: str, fn, after_s: float = 0.7):
    """``fn()`` in a thread, and its result (or its error, raised here). Quick work returns as if called directly;
    anything longer shows ``text`` with a moving bar, so the window is never "Not Responding"."""
    import threading

    from PySide6.QtWidgets import QApplication
    out: dict = {}

    def work():
        try:
            out["value"] = fn()
        except BaseException as e:
            out["error"] = e
    t = threading.Thread(target=work, daemon=True)
    t.start()
    t.join(after_s)
    if t.is_alive():
        d = _Waiting(text, parent)
        d.show()
        while t.is_alive():
            QApplication.processEvents()
            t.join(0.02)
        d.hide()
        d.deleteLater()
    if "error" in out:
        raise out["error"]
    return out["value"]


def set_status(lab: QLabel, status: str, text: str) -> None:
    lab.setProperty("status", status)
    lab.setText(text)
    lab.style().unpolish(lab)
    lab.style().polish(lab)


class EmptyState(QWidget):
    """Icon-free empty state: one-line title, one sentence, at most two actions (design-system §9)."""

    def __init__(self, title: str, sentence: str, actions: list[QPushButton] = ()):
        super().__init__()
        v = QVBoxLayout(self)
        v.addStretch(1)
        t = label(title, "titleLarge")
        t.setAlignment(Qt.AlignmentFlag.AlignCenter)
        s = label(sentence, "secondary")
        s.setAlignment(Qt.AlignmentFlag.AlignCenter)
        v.addWidget(t)
        v.addWidget(s)
        h = QHBoxLayout()
        h.addStretch(1)
        for a in list(actions)[:2]:
            h.addWidget(a)
        h.addStretch(1)
        v.addSpacing(12)
        v.addLayout(h)
        v.addStretch(2)


class LammpsHighlighter(QSyntaxHighlighter):
    def __init__(self, doc, theme):
        super().__init__(doc)
        self.theme = theme
        theme.changed.connect(self.rehighlight)

    def _fmt(self, key: str, bold=False, italic=False) -> QTextCharFormat:
        f = QTextCharFormat()
        f.setForeground(self.theme.color(key))
        if bold:
            f.setFontWeight(QFont.Weight.DemiBold)
        f.setFontItalic(italic)
        return f

    def highlightBlock(self, text: str) -> None:
        s = text.lstrip()
        if s.startswith("#=="):
            self.setFormat(0, len(text), self._fmt("accent", bold=True))
            return
        m = re.match(r"^(\s*)(\w[\w/]*)", text)
        if m and not s.startswith("#"):
            self.setFormat(m.start(2), len(m.group(2)), self._fmt("text.primary", bold=True))
        for v in re.finditer(r"\$\{\w+\}|\$\w|\$\([^)]*\)", text):
            self.setFormat(v.start(), v.end() - v.start(), self._fmt("info"))
        i = text.find("#")
        if i >= 0:
            self.setFormat(i, len(text) - i, self._fmt("text.secondary", italic=True))


class SchemaForm(QWidget):
    """Form generated from a stage/plugin schema {name: (default, unit, help)} (ADR-0012)."""

    changed = Signal(str, object)

    def __init__(self, schema: dict, values: dict, choices: dict | None = None):
        """``choices``: name -> the values a text setting may take, shown as a drop-down list."""
        super().__init__()
        choices = choices or {}
        lay = QFormLayout(self)
        lay.setLabelAlignment(Qt.AlignmentFlag.AlignRight)
        lay.setVerticalSpacing(8)
        self.fields = {}
        for name, (default, unit, help_) in schema.items():
            v = values.get(name, default)
            if isinstance(default, bool):             # an opt-in switch (e.g. dump_netcdf)
                w = QCheckBox()
                w.setChecked(bool(v))
                w.toggled.connect(lambda val, n=name: self.changed.emit(n, bool(val)))
            elif isinstance(default, str) and name in choices:
                w = QComboBox()
                w.addItems([str(c) for c in choices[name]])
                w.setCurrentText(str(v))
                w.currentTextChanged.connect(lambda val, n=name: self.changed.emit(n, str(val)))
            elif isinstance(default, str):            # a path or a name (an analysis setting, ADR-0028)
                w = QLineEdit(str(v))
                w.textChanged.connect(lambda val, n=name: self.changed.emit(n, str(val)))
            elif isinstance(default, int):
                w = QSpinBox()
                w.setRange(0, 2_000_000_000)
                w.setValue(int(v))
                w.setSingleStep(max(1, int(default) // 10 or 1))
                w.valueChanged.connect(lambda val, n=name: self.changed.emit(n, int(val)))
            else:
                w = QDoubleSpinBox()
                w.setDecimals(10 if 0 < abs(float(default)) < 1e-3 else 3)   # small tolerances; a 0 default: 3
                w.setRange(-1e9, 1e9)
                w.setValue(float(v))
                w.valueChanged.connect(lambda val, n=name: self.changed.emit(n, float(val)))
            if unit and hasattr(w, "setSuffix"):
                w.setSuffix(f" {unit}")
            w.setToolTip(help_)
            w.setAccessibleName(f"{name} ({unit})" if unit else name)
            lab = QLabel(name.replace("_", " "))
            lab.setToolTip(help_)
            lay.addRow(lab, w)
            self.fields[name] = w


def card(title: str = "") -> tuple[QFrame, QVBoxLayout]:
    f = QFrame()
    f.setObjectName("Card")
    v = QVBoxLayout(f)
    v.setContentsMargins(16, 12, 16, 12)
    v.setSpacing(8)
    if title:
        v.addWidget(label(title, "headline"))
    return f, v


def themed_plot(theme, ylabel: str, xlabel: str = "time (ps)") -> pg.PlotWidget:
    pg.setConfigOptions(antialias=True)
    w = pg.PlotWidget()

    def apply():
        w.setBackground(theme.t("bg.surface"))
        for ax in ("left", "bottom"):
            a = w.getAxis(ax)
            a.setPen(pg.mkPen(theme.t("text.secondary")))
            a.setTextPen(pg.mkPen(theme.t("text.secondary")))
        w.showGrid(x=True, y=True, alpha=0.15)

    apply()
    theme.changed.connect(apply)
    w.setLabel("left", ylabel)
    w.setLabel("bottom", xlabel)
    for ax in ("left", "bottom"):
        w.getAxis(ax).enableAutoSIPrefix(False)   # never relabel 0.78 g/cm³ as "780 (×0.001)"
    w.setMenuEnabled(True)  # right-click → export CSV/PNG/SVG (pyqtgraph exporters)
    return w


OKABE_ITO = ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#F0E442"]
