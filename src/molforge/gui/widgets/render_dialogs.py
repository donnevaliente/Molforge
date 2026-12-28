"""Render Image and Render Video dialogs (docs/phase4.md stage 4.5, *4.5 Videos*).

Each dialog only collects settings (``values()``); the Analyze view renders them as a background task. The video
dialog shows the estimated file size before anything is rendered, and the tips for a small video.
"""
from __future__ import annotations

from pathlib import Path

from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from molforge.render import video
from molforge.render.offscreen import MAX_SIDE, print_size_cm

from .common import label, set_status

IMAGE_SIZES = {"1920 × 1080 (1080p)": (1920, 1080), "1280 × 720 (720p)": (1280, 720),
               "3840 × 2160 (4K)": (3840, 2160), "2400 × 1800 (print, 4:3)": (2400, 1800), "Custom": None}
VIDEO_SIZES = {f"{k} ({w} × {h})": (w, h) for k, (w, h) in video.RESOLUTIONS.items()} | {"Custom": None}
BACKGROUNDS = ("Viewport colour", "White", "Transparent")


def _spin(lo: int, hi: int, value: int, name: str) -> QSpinBox:
    s = QSpinBox()
    s.setRange(lo, hi)
    s.setValue(value)
    s.setAccessibleName(name)
    s.setKeyboardTracking(False)
    return s


class _SizeRow(QWidget):
    def __init__(self, presets: dict, default: str, on_change):
        super().__init__()
        self.presets = presets
        h = QHBoxLayout(self)
        h.setContentsMargins(0, 0, 0, 0)
        self.pick = QComboBox()
        self.pick.addItems(list(presets))
        self.pick.setAccessibleName("Size")
        self.w = _spin(16, MAX_SIDE, 1280, "Width in pixels")
        self.h = _spin(16, MAX_SIDE, 720, "Height in pixels")
        h.addWidget(self.pick, 1)
        h.addWidget(self.w)
        h.addWidget(label("×", "secondary"))
        h.addWidget(self.h)
        self.pick.currentTextChanged.connect(self._preset)
        self.pick.setCurrentText(default)
        self._preset(default)
        # connected after the preset is set: the dialog that owns this row has not stored it yet (it calls its own
        # update once its fields exist)
        self.w.valueChanged.connect(lambda *_: on_change())
        self.h.valueChanged.connect(lambda *_: on_change())

    def _preset(self, text: str) -> None:
        wh = self.presets.get(text)
        custom = wh is None
        self.w.setEnabled(custom)
        self.h.setEnabled(custom)
        if wh:
            self.w.setValue(wh[0])
            self.h.setValue(wh[1])

    def size(self) -> tuple[int, int]:
        return int(self.w.value()), int(self.h.value())


class _FileRow(QWidget):
    def __init__(self, path: Path, filters: str):
        super().__init__()
        h = QHBoxLayout(self)
        h.setContentsMargins(0, 0, 0, 0)
        self.edit = QLineEdit(str(path))
        self.edit.setAccessibleName("File")
        b = QPushButton("Choose…")
        b.clicked.connect(lambda: self._choose(filters))
        h.addWidget(self.edit, 1)
        h.addWidget(b)

    def _choose(self, filters: str) -> None:
        p, _ = QFileDialog.getSaveFileName(self, "Save as", self.edit.text(), filters)
        if p:
            self.edit.setText(p)

    def path(self) -> Path:
        return Path(self.edit.text().strip())


def _viewport_pick(names: list[str], active: int) -> QComboBox:
    c = QComboBox()
    c.addItems(names)
    c.setCurrentIndex(active)
    c.setAccessibleName("Viewport")
    return c


class RenderImageDialog(QDialog):
    def __init__(self, parent, path: Path, viewports: list[str], active: int):
        super().__init__(parent)
        self.setWindowTitle("Render Image")
        v = QVBoxLayout(self)
        f = QFormLayout()
        self.viewport = _viewport_pick(viewports, active)
        f.addRow("Viewport", self.viewport)
        self.size = _SizeRow(IMAGE_SIZES, next(iter(IMAGE_SIZES)), self._update)
        f.addRow("Size", self.size)
        self.dpi = _spin(30, 2400, 300, "Resolution in dots per inch")
        self.dpi.valueChanged.connect(lambda *_: self._update())
        f.addRow("Resolution (dpi)", self.dpi)
        self.background = QComboBox()
        self.background.addItems(BACKGROUNDS)
        self.background.setAccessibleName("Background")
        f.addRow("Background", self.background)
        self.fit = QCheckBox("Fit the camera to the atoms (Zoom All)")
        f.addRow("", self.fit)
        self.file = _FileRow(path, "PNG image (*.png)")
        f.addRow("File", self.file)
        v.addLayout(f)
        self.note = label("", "caption")
        v.addWidget(self.note)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.ok = bb.addButton("Render", QDialogButtonBox.ButtonRole.AcceptRole)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self._update()

    def _update(self) -> None:
        w, h = self.size.size()
        cw, ch = print_size_cm(w, h, self.dpi.value())
        self.note.setText(f"{w} × {h} pixels: {cw:.1f} × {ch:.1f} cm at {self.dpi.value()} dpi. "
                          "The dpi is recorded in the PNG for print; it changes no pixel.")

    def values(self) -> dict:
        w, h = self.size.size()
        return {"viewport": self.viewport.currentIndex(), "width": w, "height": h, "dpi": float(self.dpi.value()),
                "background": self.background.currentText(), "fit": self.fit.isChecked(), "path": self.file.path()}


class RenderVideoDialog(QDialog):
    def __init__(self, parent, path: Path, viewports: list[str], active: int, n_frames: int, start: int = 0):
        super().__init__(parent)
        self.setWindowTitle("Render Video")
        self.n_frames = n_frames
        avail = video.availability()
        v = QVBoxLayout(self)
        f = QFormLayout()
        self.format = QComboBox()
        self.format.setAccessibleName("Format")
        for k, name in video.FORMATS.items():
            ok, why = avail[k]
            self.format.addItem(name if ok else f"{name} (unavailable)", k)
            item = self.format.model().item(self.format.count() - 1)
            item.setEnabled(ok)
            item.setToolTip(why)
        self.format.setCurrentIndex(list(video.FORMATS).index(video.default_format()))
        self.format.currentIndexChanged.connect(lambda *_: self._format_changed())
        f.addRow("Format", self.format)
        self.format_note = label("" if avail["mp4"][0] else f"MP4 {avail['mp4'][1]}; Animated WebP is used instead.",
                                 "caption")
        self.format_note.setWordWrap(True)
        f.addRow("", self.format_note)
        self.viewport = _viewport_pick(viewports, active)
        f.addRow("Viewport", self.viewport)
        row = QWidget()
        h = QHBoxLayout(row)
        h.setContentsMargins(0, 0, 0, 0)
        self.first = _spin(1, max(n_frames, 1), start + 1, "First frame")
        self.last = _spin(1, max(n_frames, 1), max(n_frames, 1), "Last frame")
        self.every = _spin(1, max(n_frames, 1), 1, "Every n-th frame")
        for s in (self.first, self.last, self.every):
            s.valueChanged.connect(lambda *_: self._update())
        h.addWidget(self.first)
        h.addWidget(label("to", "secondary"))
        h.addWidget(self.last)
        h.addWidget(label("every", "secondary"))
        h.addWidget(self.every)
        f.addRow("Frames", row)
        self.fps = QDoubleSpinBox()
        self.fps.setRange(1, 120)
        self.fps.setDecimals(0)
        self.fps.setValue(video.DEFAULT_FPS)
        self.fps.setAccessibleName("Frames per second")
        self.fps.valueChanged.connect(lambda *_: self._update())
        f.addRow("Frame rate (fps)", self.fps)
        default = next(k for k in VIDEO_SIZES if k.startswith(video.DEFAULT_RESOLUTION))
        self.size = _SizeRow(VIDEO_SIZES, default, self._update)
        f.addRow("Resolution", self.size)
        self.background = QComboBox()
        self.background.addItems(BACKGROUNDS[:2])
        self.background.setAccessibleName("Background")
        f.addRow("Background", self.background)
        self.keep = QCheckBox("Keep the PNG frames (the lossless master)")
        self.keep.toggled.connect(lambda *_: self._update())
        f.addRow("", self.keep)
        self.file = _FileRow(path, "Video (*.mp4 *.webp *.gif)")
        f.addRow("File", self.file)
        v.addLayout(f)
        self.estimate = label("", "")
        self.estimate.setAccessibleName("Estimated size")
        v.addWidget(self.estimate)
        self.warning = label("", "caption")
        self.warning.setWordWrap(True)
        v.addWidget(self.warning)
        tips = label(video.TIPS, "caption")
        tips.setWordWrap(True)
        v.addWidget(tips)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.ok = bb.addButton("Render", QDialogButtonBox.ButtonRole.AcceptRole)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self._format_changed()

    def fmt(self) -> str:
        return self.format.currentData()

    def _format_changed(self) -> None:
        p = self.file.path()
        self.file.edit.setText(str(p.with_suffix(video.SUFFIX[self.fmt()])))
        self._update()

    def frames(self) -> int:
        a, b = self.first.value(), self.last.value()
        return 0 if b < a else (b - a) // self.every.value() + 1

    def _update(self) -> None:
        fmt = self.fmt()
        w, h = self.size.size()
        if fmt == "mp4":
            w, h = video.even_size(w, h)
        n = self.frames()
        est = video.estimate_bytes(fmt, w, h, n)
        secs = n / max(self.fps.value(), 1)
        self.estimate.setText(f"About {video.human(est)} · {n} frames · {secs:.1f} s at {self.fps.value():.0f} fps"
                              + (f" · frames kept: about {video.human(video.estimate_bytes('png', w, h, n))}"
                                 if self.keep.isChecked() else ""))
        msgs, status = [], ""
        if n == 0:
            msgs.append("The last frame is before the first.")
            status = "error"
        if fmt in ("webp", "gif") and video.memory_bytes(w, h, n) > 2e9:
            msgs.append(f"{video.FORMATS[fmt]} holds every frame in memory while it is written (about "
                        f"{video.human(video.memory_bytes(w, h, n))}): fewer frames, a lower resolution or MP4.")
            status = "warning"
        if fmt == "gif":
            msgs.append("GIF has 256 colours and is several times larger than MP4.")
        set_status(self.warning, status, " ".join(msgs))
        self.ok.setEnabled(n > 0)

    def values(self) -> dict:
        w, h = self.size.size()
        return {"viewport": self.viewport.currentIndex(), "format": self.fmt(), "start": self.first.value() - 1,
                "stop": self.last.value() - 1, "every": self.every.value(), "fps": float(self.fps.value()),
                "width": w, "height": h, "background": self.background.currentText(),
                "keep_frames": self.keep.isChecked(), "path": self.file.path()}
