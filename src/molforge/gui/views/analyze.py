"""Analyze: the analysis pipeline view (ADR-0011, ADR-0026 §5; docs/phase4.md stage 4.4).

The source sits at the top of the pipeline panel and the modifiers below it, top to bottom, each a card with an
on/off switch, its status and its time. Selecting a card shows its settings (editing one recomputes from that
modifier down: the pipeline's cache keeps everything above) and its results: a plot and a table, exported as CSV
with provenance lines and figures. The viewports and the time slider show the frame after every per-frame modifier:
four views (Top, Front, Left, Perspective) or the active one alone, each with its own camera and visual elements
(stage 4.5). Render Image… and Render Video… draw the active view off screen, as background tasks.

Nothing long runs on the UI thread (ADR-0008): frames are evaluated, and whole-trajectory modifiers computed, as
background tasks with progress and Cancel. Two modifiers that only read a file (thermo columns and a cooling scan's
density) are computed at once when a job opens, so the density summary of the Phase 1 view is there immediately.
"""
from __future__ import annotations

import dataclasses
import re
import time
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import Qt, QTimer, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QFrame,
    QHBoxLayout,
    QInputDialog,
    QLineEdit,
    QMenu,
    QPushButton,
    QScrollArea,
    QSlider,
    QSpinBox,
    QSplitter,
    QStackedWidget,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from molforge.core.analysis import stats
from molforge.core.analysis.pipeline import MODIFIERS, PRESETS, Pipeline, PresetError, for_job, preset, script
from molforge.core.analysis.pipeline import export as pexport
from molforge.core.analysis.pipeline.pipeline import ModifierError
from molforge.render import movie, video

from ..widgets.common import OKABE_ITO, EmptyState, button, card, label, set_status, themed_plot
from ..widgets.render_dialogs import BACKGROUNDS, RenderImageDialog, RenderVideoDialog
from ..widgets.viewports import ViewportPanel

GROUPS = ("General", "Polymer & Network")


def modifier_groups() -> list[str]:
    """MolForge's modifier groups, then those of the enabled modifier plugins."""
    from molforge.core.plugins import load
    load()
    extra = sorted({getattr(c, "group", "General") for c in MODIFIERS.values()} - set(GROUPS))
    return [*GROUPS, *extra]
FAST = {"ThermoSeries", "CoolingScanDensity"}        # read a file only: computed when a job opens
CHOICES = {("Clusters", "mode"): ["bonds", "cutoff"], ("RadiusOfGyration", "per"): ["molecule", "strand"],
           ("Profile", "axis"): ["x", "y", "z"], ("FreeVolume", "radii"): ["bondi"],
           ("Scattering", "mode"): ["S(q)", "powder"], ("Scattering", "radiation"): ["xray", "neutron"],
           ("Scattering", "route"): ["direct", "rdf"],
           ("Scattering", "wavelength"): ["CuKa1", "CuKa", "MoKa", "CoKa"]}
MAX_ROWS = 2000                                     # rows shown in the table (the CSV has them all)


class _Cancel:
    """A cancel token for the pipeline (``is_set``) over a GUI task's ``cancelled()``."""

    def __init__(self, cancelled):
        self.cancelled = cancelled

    def is_set(self) -> bool:
        return bool(self.cancelled())


def _sentence(name: str) -> str:
    t = name.replace("_", " ")
    return t[:1].upper() + t[1:]


def _base(annotation: str) -> str:
    a = str(annotation).replace(" ", "")
    m = re.match(r"list\[(\w+)\]", a)
    if m:
        return "list:" + m.group(1)
    parts = [p for p in a.split("|") if p != "None"]
    return (parts[0] if parts else "str") + ("?" if "None" in a.split("|") else "")


def parse_value(kind: str, text: str):
    """A setting typed in a line edit: ``list:int`` from "1, 2", ``float?`` (empty: None)…"""
    t = text.strip()
    if kind.startswith("list:"):
        el = kind[5:]
        items = [x.strip() for x in t.split(",") if x.strip()]
        conv = {"int": int, "float": float}.get(el, str)
        return [conv(x) for x in items]
    if kind.endswith("?"):
        if not t:
            return None
        kind = kind[:-1]
    return {"int": int, "float": float, "bool": lambda s: s.lower() in ("1", "true", "yes")}.get(kind, str)(t)


def format_value(v) -> str:
    if v is None:
        return ""
    if isinstance(v, list | tuple):
        return ", ".join(str(x) for x in v)
    return str(v)


# --------------------------------------------------------------------------------------------------------- cards
class ModifierCard(QFrame):
    """One pipeline item (design-system §6): enable switch, name, one-line status and time."""

    selected = Signal(int)
    toggled = Signal(int, bool)

    def __init__(self, index: int, title: str, kind: str, enabled: bool = True, source: bool = False):
        super().__init__()
        self.setObjectName("Card")
        self.index = index
        self.setFocusPolicy(Qt.FocusPolicy.TabFocus)
        self.setAccessibleName(f"{'Source' if source else 'Modifier'}: {title}")
        h = QHBoxLayout(self)
        h.setContentsMargins(10, 6, 10, 6)
        h.setSpacing(8)
        if not source:
            self.switch = QCheckBox()
            self.switch.setChecked(enabled)
            self.switch.setAccessibleName(f"Enable {title}")
            self.switch.setToolTip("Turn this modifier on or off")
            self.switch.toggled.connect(lambda on: self.toggled.emit(self.index, on))
            h.addWidget(self.switch)
        else:
            self.switch = None
        v = QVBoxLayout()
        v.setSpacing(0)
        self.name = label(title, "headline")
        sub = "whole trajectory" if kind == "trajectory" else ("source" if source else "per frame")
        self.kind = label(sub, "caption")
        v.addWidget(self.name)
        v.addWidget(self.kind)
        h.addLayout(v, 1)
        self.status = label("", "caption")
        self.status.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.status.setWordWrap(False)
        h.addWidget(self.status)

    def set_status(self, text: str, status: str = "") -> None:
        set_status(self.status, status, text)
        self.setToolTip(text)

    def set_selected(self, on: bool) -> None:
        self.setProperty("selected", "true" if on else "false")
        self.style().unpolish(self)
        self.style().polish(self)

    def mousePressEvent(self, e):
        self.selected.emit(self.index)
        super().mousePressEvent(e)

    def keyPressEvent(self, e):
        if e.key() in (Qt.Key.Key_Return, Qt.Key.Key_Enter, Qt.Key.Key_Space):
            self.selected.emit(self.index)
            return
        super().keyPressEvent(e)


class SettingsForm(QWidget):
    """The settings of one modifier, from its dataclass fields. ``changed(new modifier)`` on each edit; a value
    that does not parse shows an inline message and changes nothing."""

    changed = Signal(object)

    def __init__(self, modifier):
        super().__init__()
        self.modifier = modifier
        self.fields: dict[str, tuple[str, QWidget]] = {}
        lay = QFormLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        cls = type(modifier).__name__
        for f in dataclasses.fields(modifier):
            if f.name == "enabled":
                continue
            kind = _base(f.type)
            v = getattr(modifier, f.name)
            choices = CHOICES.get((cls, f.name))
            if choices:
                w = QComboBox()
                w.addItems(choices)
                w.setCurrentText(str(v))
                w.currentTextChanged.connect(lambda *_: self._emit())
            elif kind == "bool":
                w = QCheckBox()
                w.setChecked(bool(v))
                w.toggled.connect(lambda *_: self._emit())
            elif kind == "int":
                w = QSpinBox()
                w.setRange(-1_000_000_000, 1_000_000_000)
                w.setValue(int(v))
                w.setKeyboardTracking(False)
                w.valueChanged.connect(lambda *_: self._emit())
            elif kind == "float":
                w = QDoubleSpinBox()
                w.setRange(-1e12, 1e12)
                w.setDecimals(4)
                w.setValue(float(v))
                w.setKeyboardTracking(False)
                w.valueChanged.connect(lambda *_: self._emit())
            else:
                w = QLineEdit(format_value(v))
                if kind.startswith("list:"):
                    w.setPlaceholderText("comma-separated; empty for none")
                elif kind.endswith("?"):
                    w.setPlaceholderText("empty for none")
                w.editingFinished.connect(self._emit)
            w.setAccessibleName(_sentence(f.name))
            lay.addRow(_sentence(f.name), w)
            self.fields[f.name] = (kind, w)
        self.message = label("", "caption")
        lay.addRow(self.message)

    def values(self) -> dict:
        out = {}
        for name, (kind, w) in self.fields.items():
            if isinstance(w, QComboBox):
                out[name] = w.currentText()
            elif isinstance(w, QCheckBox):
                out[name] = w.isChecked()
            elif isinstance(w, QSpinBox):
                out[name] = int(w.value())
            elif isinstance(w, QDoubleSpinBox):
                out[name] = float(w.value())
            else:
                out[name] = parse_value(kind, w.text())
        return out

    def _emit(self) -> None:
        try:
            vals = self.values()
        except ValueError as e:
            set_status(self.message, "error", f"Not a valid value: {e}")
            return
        new = dataclasses.replace(self.modifier, **vals)
        if new.key() == self.modifier.key():
            return
        set_status(self.message, "", "")
        self.modifier = new
        self.changed.emit(new)


# --------------------------------------------------------------------------------------------------------- view
class AnalyzeView(QWidget):
    title = "Analyze"
    status = Signal(str)
    primary_text = "Export Results"

    def __init__(self, state, tasks, theme):
        super().__init__()
        self.state, self.tasks, self.theme = state, tasks, theme
        self.pipeline: Pipeline | None = None
        self.job_dir: Path | None = None
        self.selected = -1                       # -1: the source
        self.cards: list[ModifierCard] = []
        self.frame_index = 0
        self.frame_done = True
        self._gen = 0                            # the latest frame request (stale results are dropped)
        self.running: dict[int, object] = {}     # modifier index -> task
        self.series = None                       # the Phase 1 density series (for its summary)
        self._shown_n = None
        self._frame = None
        self._tables: dict = {}
        root = QHBoxLayout(self)
        root.setContentsMargins(16, 12, 16, 12)
        split = QSplitter(Qt.Orientation.Horizontal)
        root.addWidget(split)

        # ---- centre: viewport, time slider, results
        centre = QSplitter(Qt.Orientation.Vertical)
        top = QWidget()
        tv = QVBoxLayout(top)
        tv.setContentsMargins(0, 0, 8, 0)
        self.stack = QStackedWidget()
        open_btn = button("Open Job Folder…")
        open_btn.clicked.connect(self.open_dir)
        self.empty = EmptyState("No trajectory yet", "Run a protocol in Jobs, or open a job folder with a dump file.",
                                [open_btn])
        self.viewports = ViewportPanel(background=theme.t("viewport.bg"))
        theme.changed.connect(lambda: self.viewports.set_background(theme.t("viewport.bg")))
        self.stack.addWidget(self.empty)
        self.stack.addWidget(self.viewports)
        vb = QHBoxLayout()
        self.one_btn = button("One View", tooltip="The active view alone")
        self.one_btn.setCheckable(True)
        self.one_btn.clicked.connect(lambda: self.set_layout("one"))
        self.four_btn = button("Four Views", tooltip="Top, Front, Left and Perspective")
        self.four_btn.setCheckable(True)
        self.four_btn.clicked.connect(lambda: self.set_layout("four"))
        self.render_img_btn = button("Render Image…", tooltip="The active view as a PNG")
        self.render_img_btn.clicked.connect(lambda: self.render_image())
        self.render_vid_btn = button("Render Video…", tooltip="The active view over a frame range: MP4, WebP or GIF")
        self.render_vid_btn.clicked.connect(lambda: self.render_video())
        vb.addWidget(self.one_btn)
        vb.addWidget(self.four_btn)
        vb.addStretch(1)
        vb.addWidget(self.render_img_btn)
        vb.addWidget(self.render_vid_btn)
        tv.addLayout(vb)
        tv.addWidget(self.stack, 1)
        self.render_status = label("", "caption")
        self.render_status.setWordWrap(True)
        self._render_task = None
        tl = QHBoxLayout()
        self.play_btn = button("Play", tooltip="Space")
        self.play_btn.clicked.connect(self.toggle_play)
        self.slider = QSlider(Qt.Orientation.Horizontal)
        self.slider.setAccessibleName("Trajectory frame")
        self.slider.valueChanged.connect(self.show_frame)
        self.frame_lab = label("", "caption")
        self.frame_lab.setWordWrap(False)
        tl.addWidget(self.play_btn)
        tl.addWidget(self.slider, 1)
        tl.addWidget(self.frame_lab)
        tv.addLayout(tl)
        tv.addWidget(self.render_status)
        centre.addWidget(top)
        self.results_tabs = QTabWidget()
        pw = QWidget()
        pv = QVBoxLayout(pw)
        pv.setContentsMargins(0, 4, 8, 0)
        pick = QHBoxLayout()
        self.table_pick = QComboBox()
        self.table_pick.setAccessibleName("Result table")
        self.table_pick.currentTextChanged.connect(lambda *_: self._show_table())
        self.y_pick = QComboBox()
        self.y_pick.setAccessibleName("Plotted column")
        self.y_pick.currentTextChanged.connect(lambda *_: self._plot_table())
        pick.addWidget(label("Table", "caption"))
        pick.addWidget(self.table_pick, 1)
        pick.addWidget(label("Plot", "caption"))
        pick.addWidget(self.y_pick, 1)
        pv.addLayout(pick)
        self.plot = themed_plot(theme, "density (g/cm³)")
        self.curve = self.plot.plot([], [], pen=pg.mkPen(OKABE_ITO[0], width=1.5))
        self.mean_line = pg.InfiniteLine(angle=0, pen=pg.mkPen(OKABE_ITO[0], style=Qt.PenStyle.DashLine))
        self.plot.addItem(self.mean_line)
        self.mean_line.hide()
        self._extra_curves: list = []
        pv.addWidget(self.plot, 1)
        self.results_tabs.addTab(pw, "Plot")
        self.table = QTableWidget()
        self.table.setAccessibleName("Result values")
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.results_tabs.addTab(self.table, "Table")
        # the Property panel (ADR-0028 §6): its card beside Results, its curves in this tab
        from .property_results import PropertyPanel
        self.property = PropertyPanel(state, tasks, theme)
        self._to_property_card = False
        self.property.analysed.connect(lambda: QTimer.singleShot(50, self._scroll_to_property))
        self.property.status.connect(self.status.emit)
        self.results_tabs.addTab(self.property.plot_widget, "Property")
        centre.addWidget(self.results_tabs)
        centre.setSizes([640, 260])
        self.centre = centre
        split.addWidget(centre)

        # ---- inspector: the pipeline, the selection's settings and results
        self.inspector = insp = QScrollArea()
        insp.setWidgetResizable(True)
        insp.setMinimumWidth(300)
        insp.setMaximumWidth(480)
        inner = QWidget()
        iv = QVBoxLayout(inner)
        iv.setContentsMargins(8, 0, 0, 0)
        c, v = card("Pipeline")
        self.cards_box = QVBoxLayout()
        self.cards_box.setSpacing(6)
        v.addLayout(self.cards_box)
        row = QHBoxLayout()
        self.add_btn = QPushButton("Add Modifier")
        self.add_btn.setAccessibleName("Add Modifier")
        self.add_menu = QMenu(self)
        self._fill_add_menu(self.add_menu)
        self.add_menu.aboutToShow.connect(lambda: self._fill_add_menu(self.add_menu))
        self.add_btn.setMenu(self.add_menu)
        self.preset_btn = QPushButton("Presets")
        self.preset_btn.setAccessibleName("Presets")
        pm = QMenu(self)
        for name in PRESETS:
            pm.addAction(name, lambda n=name: self.apply_preset(n))
        self.preset_btn.setMenu(pm)
        row.addWidget(self.add_btn)
        row.addWidget(self.preset_btn)
        v.addLayout(row)
        row = QHBoxLayout()
        self.save_btn = button("Save Pipeline…")
        self.save_btn.clicked.connect(lambda: self.save_pipeline())
        self.open_btn = QPushButton("Open Saved")
        self.open_btn.setAccessibleName("Open Saved")
        self.saved_menu = QMenu(self)
        self.saved_menu.aboutToShow.connect(self._fill_saved_menu)
        self.open_btn.setMenu(self.saved_menu)
        row.addWidget(self.save_btn)
        row.addWidget(self.open_btn)
        v.addLayout(row)
        self.pipeline_note = label("", "caption")
        v.addWidget(self.pipeline_note)
        iv.addWidget(c)

        c, v = card("Settings")
        self.sel_title = label("", "headline")
        v.addWidget(self.sel_title)
        self.form_box = QVBoxLayout()
        v.addLayout(self.form_box)
        self.form: SettingsForm | None = None
        row = QHBoxLayout()
        self.compute_btn = button("Compute", tooltip="Compute this whole-trajectory modifier")
        self.compute_btn.clicked.connect(lambda: self.compute())
        self.cancel_btn = button("Cancel", tooltip="Stop the computation")
        self.cancel_btn.clicked.connect(lambda: self.cancel())
        row.addWidget(self.compute_btn)
        row.addWidget(self.cancel_btn)
        v.addLayout(row)
        row = QHBoxLayout()
        self.up_btn = button("Move Up")
        self.up_btn.clicked.connect(lambda: self.move(-1))
        self.down_btn = button("Move Down")
        self.down_btn.clicked.connect(lambda: self.move(1))
        self.remove_btn = button("Remove", "destructive")
        self.remove_btn.clicked.connect(lambda: self.remove())
        row.addWidget(self.up_btn)
        row.addWidget(self.down_btn)
        row.addWidget(self.remove_btn)
        v.addLayout(row)
        iv.addWidget(c)

        iv.addWidget(self.property)
        c, v = card("Results")
        self.dens = label("—", "secondary")
        self.dens.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        v.addWidget(self.dens)
        self.export_btn = button("Export Results", tooltip="CSV with provenance lines and figures (PNG, SVG)")
        self.export_btn.clicked.connect(self.export)
        v.addWidget(self.export_btn)
        self.frames_btn = button("Export Frames…", tooltip="Frames for a fine-tune, picked by a rule, as extended XYZ "
                                                          "with each frame's charge and spin (ADR-0050)")
        self.frames_btn.clicked.connect(lambda _=False: self.export_frames())
        v.addWidget(self.frames_btn)
        self.export_status = label("", "caption")
        v.addWidget(self.export_status)
        iv.addWidget(c)
        iv.addStretch(1)
        insp.setWidget(inner)
        split.addWidget(insp)
        split.setSizes([900, 340])
        self.timer = QTimer(self)
        self.timer.setInterval(120)
        self.timer.timeout.connect(self._tick)
        state.job_changed.connect(lambda: self.load(self.state.job_dir))
        state.project_changed.connect(self.reset)
        self._refresh_controls()

    # ------------------------------------------------------------------ menus
    def _fill_add_menu(self, menu: QMenu) -> None:
        menu.clear()
        for g in modifier_groups():
            sub = menu.addMenu(g.replace("&", "&&"))     # "Polymer & Network": a literal &, not a shortcut
            for name, cls in sorted(MODIFIERS.items(), key=lambda kv: kv[1].title):
                if getattr(cls, "group", "General") == g:
                    sub.addAction(cls.title, lambda n=name: self.add_modifier(n))

    def _fill_saved_menu(self) -> None:
        self.saved_menu.clear()
        proj = self.state.project
        names = script.names(proj.root) if proj is not None else []
        if not names:
            a = self.saved_menu.addAction("No saved pipelines")
            a.setEnabled(False)
        for n in names:
            self.saved_menu.addAction(n, lambda n=n: self.open_saved(n))

    # ------------------------------------------------------------------ state
    @property
    def viewport(self):
        """The active viewport."""
        return self.viewports.viewport

    def set_layout(self, mode: str) -> None:
        """"four" views or the active "one"."""
        self.viewports.set_layout(mode)
        self.one_btn.setChecked(mode == "one")
        self.four_btn.setChecked(mode == "four")

    @property
    def reader(self):
        """The trajectory's source when it has frames (the Phase 1 view's reader), else None."""
        return self.pipeline.source if self.pipeline is not None and len(self.pipeline) else None

    def reset(self):
        """Forget the previous job's pipeline, trajectory and plot (a new project starts empty)."""
        self.timer.stop()
        for t in list(self.running.values()):
            t.cancel()
        self.running.clear()
        if self._render_task is not None:
            self._render_task.cancel()
            self._render_task = None
        self.viewports.clear()
        self.render_status.setText("")
        self.pipeline, self.series, self.job_dir = None, None, None
        self.property.clear()
        self._frame, self._shown_n = None, None
        self._density_text, self._density_mean = [], None
        self.selected = -1
        self._gen += 1
        self.frame_done = True
        self._rebuild_cards()
        self._clear_results()
        self.dens.setText("—")
        self.frame_lab.setText("")
        self.pipeline_note.setText("")
        self.stack.setCurrentWidget(self.empty)
        self._refresh_controls()

    def primary_enabled(self) -> bool:
        return self.pipeline is not None

    def primary(self):
        self.export()

    def _root(self) -> Path | None:
        return self.state.project.root if self.state.project is not None else None

    def open_dir(self):
        d = QFileDialog.getExistingDirectory(self, "Open job folder", str(self._root() or ""))
        if d:
            self.load(Path(d))

    def load(self, job_dir):
        """Open a job folder: the pipeline MolForge chooses for it (``presets.for_job``)."""
        if job_dir is None:
            return
        self.reset()            # 2026-11-21: a job without a dump (a cure) showed the previous job's trajectory
        self.export_status.setText("")
        self.job_dir = Path(job_dir)
        root = self._root()
        try:
            inside = root is not None and self.job_dir.resolve().is_relative_to(root.resolve())
        except (OSError, ValueError):
            inside = False
        pl = for_job(self.job_dir, root if inside else None)
        if pl is not None:
            self.set_pipeline(pl)
        if self.property.show_folder(self.job_dir) and self.property.has_curves:   # a property job: its curves
            self.results_tabs.setCurrentWidget(self.property.plot_widget)
            if self.pipeline is None:                  # nothing to view (a sorption isotherm): the curves get the room
                total = max(sum(self.centre.sizes()), 600)
                self.centre.setSizes([int(total * 0.22), total - int(total * 0.22)])
                self._to_property_card = True          # and the inspector opens at the Property card, once analysed
        self.status.emit(f"Loaded {self.job_dir.name}")

    def _scroll_to_property(self) -> None:
        if self._to_property_card and self.property.isVisible():
            from PySide6.QtCore import QPoint
            self.inspector.verticalScrollBar().setValue(self.property.mapTo(self.inspector.widget(), QPoint(0, 0)).y())
        self._to_property_card = False

    def apply_property_module(self, pid: str) -> None:
        """Analyze › Property Modules › <module>: on the open folder (ADR-0028 §6)."""
        if self.job_dir is None:
            self.status.emit("Open a job folder first (Analyze › Open Job Folder…)")
            return
        self.property.apply_module(pid, self.job_dir)
        self.results_tabs.setCurrentWidget(self.property.plot_widget)

    def set_pipeline(self, pl: Pipeline) -> None:
        self.timer.stop()
        self.pipeline = pl
        self.selected = -1
        self._rebuild_cards()
        n = 0
        try:
            n = len(pl)
        except (OSError, ValueError) as e:
            self.pipeline_note.setText(f"The source cannot be read: {e}")
        if n:
            self.slider.blockSignals(True)
            self.slider.setRange(0, n - 1)
            self.slider.setValue(0)
            self.slider.blockSignals(False)
            self.stack.setCurrentWidget(self.viewports)
            self._shown_n = None
            self.show_frame(0)
        else:
            self.stack.setCurrentWidget(self.empty)
        for j, m in enumerate(pl.modifiers):            # file readers: at once
            if m.enabled and type(m).__name__ in FAST:
                try:
                    pl.results(j)
                except Exception as e:  # shown on the card, never raised into the event loop
                    pl.status[j] = {"state": "error", "error": f"{type(e).__name__}: {e}"}
        self._density_summary()
        first = next((j for j, m in enumerate(pl.modifiers) if pl.cached_results(j)), None)
        self.select(first if first is not None else (0 if pl.modifiers else -1))
        self._refresh_cards()

    # ------------------------------------------------------------------ cards
    def _rebuild_cards(self) -> None:
        while self.cards_box.count():
            w = self.cards_box.takeAt(0).widget()
            if w is not None:                  # gone at once, not when the event loop next deletes it
                w.hide()
                w.setParent(None)
                w.deleteLater()
        self.cards = []
        if self.pipeline is None:
            self.cards_box.addWidget(label("Open a job to analyse it.", "secondary"))
            return
        src = self.pipeline.source
        sc = ModifierCard(-1, type(src).__name__.replace("Source", " source"), "source", source=True)
        sc.selected.connect(self.select)
        self.cards_box.addWidget(sc)
        self.source_card = sc
        for j, m in enumerate(self.pipeline.modifiers):
            c = ModifierCard(j, m.title, m.kind, m.enabled)
            c.selected.connect(self.select)
            c.toggled.connect(self.set_enabled)
            self.cards_box.addWidget(c)
            self.cards.append(c)
        self._refresh_cards()

    def _refresh_cards(self) -> None:
        pl = self.pipeline
        if pl is None:
            return
        try:
            n = len(pl)
            self.source_card.set_status(f"{n} frame{'s' if n != 1 else ''}", "")
        except (OSError, ValueError) as e:
            self.source_card.set_status("Error", "error")
            self.source_card.setToolTip(str(e))
        for j, c in enumerate(self.cards):
            m = pl.modifiers[j]
            st = pl.status.get(j, {})
            if not m.enabled:
                c.set_status("Off", "")
            elif j in self.running:
                c.set_status(f"Computing {int(100 * st.get('progress', 0))}%", "info")
            elif st.get("state") == "error":
                c.set_status("Error", "error")
                c.setToolTip(st.get("error", ""))
            elif st.get("state") == "cancelled":
                c.set_status("Cancelled", "warning")
            elif m.kind == "trajectory":
                if pl.cached_results(j) is not None:
                    word = "Cached" if pl.status.get(j, {}).get("disk") else "Done"      # cached: from the disk cache
                    c.set_status(f"{word} {_dur(pl.status.get(j, {}).get('time'))}".strip(), "ok")
                else:
                    c.set_status("Not computed", "")
            elif st.get("state") in ("computed", "cached"):
                word = "Cached" if st["state"] == "cached" else "Done"
                c.set_status(f"{word} {_dur(st.get('time'))}".strip(), "ok")
            else:
                c.set_status("Waiting", "")
            c.set_selected(j == self.selected)
        if hasattr(self, "source_card"):
            self.source_card.set_selected(self.selected == -1)

    def select(self, j: int) -> None:
        self.selected = j
        if self.form is not None:
            self.form.hide()
            self.form.setParent(None)
            self.form.deleteLater()
            self.form = None
        pl = self.pipeline
        if pl is None or j < 0:
            src = pl.source if pl is not None else None
            self.sel_title.setText(type(src).__name__ if src is not None else "")
            if src is not None:
                files = ", ".join(p.name for p in src.files()[:6] if p is not None)
                self.form = QWidget()
                QVBoxLayout(self.form).addWidget(label(f"Files: {files}", "caption"))
                self.form_box.addWidget(self.form)
            self._show_results_of(None)
        else:
            m = pl.modifiers[j]
            self.sel_title.setText(m.title)
            self.form = SettingsForm(m)
            self.form.changed.connect(lambda new, j=j: self.replace_modifier(j, new))
            self.form_box.addWidget(self.form)
            self._show_results_of(j)
        self._refresh_cards()
        self._refresh_controls()

    def _refresh_controls(self) -> None:
        pl = self.pipeline
        j = self.selected
        has = pl is not None
        self.add_btn.setEnabled(has)
        self.preset_btn.setEnabled(self.job_dir is not None)
        self.save_btn.setEnabled(has and self.state.project is not None)
        self.open_btn.setEnabled(self.state.project is not None)
        self.export_btn.setEnabled(has)
        self.frames_btn.setEnabled(has and self._has_frames())
        mod = pl.modifiers[j] if has and 0 <= j < len(pl.modifiers) else None
        traj = mod is not None and mod.kind == "trajectory"
        self.compute_btn.setEnabled(traj and mod.enabled and j not in self.running)
        self.cancel_btn.setEnabled(j in self.running)
        self.up_btn.setEnabled(mod is not None and j > 0)
        self.down_btn.setEnabled(mod is not None and j < len(pl.modifiers) - 1)
        self.remove_btn.setEnabled(mod is not None)
        self.play_btn.setEnabled(has and self.reader is not None and len(self.pipeline) > 1)
        frames = has and self.reader is not None
        self.render_img_btn.setEnabled(frames and self._render_task is None)
        self.render_vid_btn.setEnabled(frames and self._render_task is None)
        self.one_btn.setChecked(self.viewports.layout_mode == "one")
        self.four_btn.setChecked(self.viewports.layout_mode == "four")

    # ------------------------------------------------------------------ edits
    def add_modifier(self, name: str) -> None:
        if self.pipeline is None:
            return
        m = MODIFIERS[name]()
        at = self.selected + 1 if 0 <= self.selected < len(self.pipeline.modifiers) else len(self.pipeline.modifiers)
        self.pipeline.modifiers.insert(at, m)
        self._edited(at)
        self.select(at)

    def replace_modifier(self, j: int, new) -> None:
        self.pipeline.modifiers[j] = new
        self._edited(j)

    def set_enabled(self, j: int, on: bool) -> None:
        m = self.pipeline.modifiers[j]
        if m.enabled != on:
            self.pipeline.modifiers[j] = dataclasses.replace(m, enabled=on)
            self._edited(j)

    def move(self, d: int) -> None:
        j, mods = self.selected, self.pipeline.modifiers
        k = j + d
        if 0 <= j < len(mods) and 0 <= k < len(mods):
            mods[j], mods[k] = mods[k], mods[j]
            self._edited(min(j, k))
            self.select(k)

    def remove(self) -> None:
        j, mods = self.selected, self.pipeline.modifiers
        if 0 <= j < len(mods):
            if j in self.running:
                self.running.pop(j).cancel()
            del mods[j]
            self._edited(j)
            self.select(min(j, len(mods) - 1) if mods else -1)

    def _edited(self, j: int) -> None:
        """Modifier ``j`` changed: everything from it down is stale (the cache keeps what is above)."""
        pl = self.pipeline
        for k in list(pl.status):
            if k >= j:
                pl.status.pop(k, None)
        for k in [k for k in self.running if k >= j]:
            self.running.pop(k).cancel()
        self._rebuild_cards()
        if self.reader is not None:
            self.show_frame(self.slider.value())
        self._show_results_of(self.selected if self.selected >= 0 else None)
        self._refresh_controls()

    # ------------------------------------------------------------------ frames
    def show_frame(self, i: int, reset: bool = False):
        """Evaluate frame ``i`` through the per-frame modifiers in the background, then show it."""
        if self.pipeline is None or self.reader is None:
            return
        self.frame_index = int(i)
        self._gen += 1
        gen, pl, idx = self._gen, self.pipeline, int(i)
        self.frame_done = False

        def work(report, cancelled):
            try:
                return gen, idx, pl.frame(idx), None
            except ModifierError as e:
                return gen, idx, pl.frame(idx, upto=e.index), e
        self.tasks.start(work, f"Frame {idx + 1}", on_done=self._frame_ready, on_error=self._frame_failed)

    def _frame_ready(self, res) -> None:
        gen, idx, fr, err = res
        if gen != self._gen or self.pipeline is None:
            return
        self.frame_done = True
        self._display(fr, idx)
        if err is not None:
            self.pipeline_note.setText(f"{self.pipeline.modifiers[err.index].title}: {err}")
        else:
            self.pipeline_note.setText("")
        self._refresh_cards()
        if self.selected >= 0 and self.pipeline.modifiers[self.selected].kind == "frame":
            self._show_results_of(self.selected)

    def _frame_failed(self, msg: str) -> None:
        self.frame_done = True
        self.pipeline_note.setText(msg.splitlines()[0])
        self._refresh_cards()

    def _display(self, fr, i: int) -> None:
        """Frame ``fr`` in every viewport (one shared scene)."""
        self.viewports.show_frame(movie.frame_arrays(fr), reset_camera=self._shown_n != fr.n_atoms)
        self._shown_n = fr.n_atoms
        t = fr.attributes.get("time_ps")
        note = " · positions of the data file" if fr.attributes.get("positions") else ""
        self.frame_lab.setText(f"frame {i + 1}/{len(self.pipeline)} · step {fr.timestep}"
                               + (f" · {t:g} ps" if t is not None else "") + note)
        self._frame = fr

    # ------------------------------------------------------------------ rendering (stage 4.5)
    def render_folder(self) -> Path:
        """``analysis/renders`` of the project; without a project, ``renders`` beside the job folder (a job folder
        itself is never written to)."""
        root = self._root()
        if root is not None:
            return root / "analysis" / "renders"
        return (self.job_dir.parent if self.job_dir is not None else Path.home()) / "renders"

    def _render_name(self, k: int) -> str:
        job = self.job_dir.name if self.job_dir is not None else "frame"
        return f"{job}_{self.viewports.panes[k].view}"

    def _background(self, choice: str) -> tuple[str, bool]:
        if choice == BACKGROUNDS[1]:
            return "#FFFFFF", False
        return self.viewports.background, choice == BACKGROUNDS[2]

    def render_image(self, values: dict | None = None):
        """The displayed frame of a viewport as a PNG (``values``: ``RenderImageDialog.values()``; None asks)."""
        if self._frame is None or self._render_task is not None:
            return None
        k = self.viewports.active
        if values is None:
            path = self.render_folder() / f"{self._render_name(k)}_frame{self.frame_index + 1}.png"
            d = RenderImageDialog(self, path, [p.caption.text().rstrip(" ▾") for p in self.viewports.panes], k)
            if d.exec() != RenderImageDialog.DialogCode.Accepted:
                return None
            values = d.values()
        k = values.get("viewport", k)
        vp = self.viewports.panes[k].viewport
        cam = vp.camera()
        if values.get("fit"):
            cam = cam.unfitted()
        visuals = vp.visuals
        bg, transparent = self._background(values.get("background", BACKGROUNDS[0]))
        arrays = movie.frame_arrays(self._frame)
        path = Path(values["path"]).with_suffix(".png")
        w, h, dpi = int(values["width"]), int(values["height"]), values.get("dpi", 300)

        def work(report, cancelled):
            from molforge.render.offscreen import render_image
            from molforge.render.scene import Scene
            return render_image(Scene(**arrays), path, w, h, cam, visuals, bg, transparent, dpi)
        return self._start_render(work, "Render image", lambda p: f"Image: {p} ({w} × {h})")

    def render_video(self, values: dict | None = None):
        """A frame range of a viewport as a video (``values``: ``RenderVideoDialog.values()``; None asks)."""
        if self.pipeline is None or self.reader is None or self._render_task is not None:
            return None
        k = self.viewports.active
        if values is None:
            path = self.render_folder() / f"{self._render_name(k)}{video.SUFFIX[video.default_format()]}"
            d = RenderVideoDialog(self, path, [p.caption.text().rstrip(" ▾") for p in self.viewports.panes], k,
                                  len(self.pipeline))
            if d.exec() != RenderVideoDialog.DialogCode.Accepted:
                return None
            values = d.values()
        k = values.get("viewport", k)
        vp = self.viewports.panes[k].viewport
        bg, _ = self._background(values.get("background", BACKGROUNDS[0]))
        s = movie.VideoSettings(Path(values["path"]), values.get("format"), values.get("fps", video.DEFAULT_FPS),
                                values.get("start", 0), values.get("stop"), values.get("every", 1),
                                values.get("width", 1280), values.get("height", 720), bg,
                                values.get("keep_frames", False))
        cam, visuals, pl = vp.camera(), vp.visuals, self.pipeline

        def work(report, cancelled):
            return movie.render_video(pl, s, cam, visuals, progress=lambda f, msg: report(("render", f, msg)),
                                      cancel=_Cancel(cancelled))

        def text(r):
            kept = f"; frames kept in {r.frames_folder}" if r.frames_folder else ""
            notes = f" ({'; '.join(r.notes)})" if r.notes else ""
            return (f"Video: {r.path} ({video.human(r.bytes)}, {r.frames} frames, {r.seconds:.0f} s to render"
                    f"{kept}){notes}")
        return self._start_render(work, f"Render {video.FORMATS[s.format]}", text)

    def _start_render(self, work, name: str, text):
        def partial(m):
            if isinstance(m, tuple) and m and m[0] == "render":
                set_status(self.render_status, "info", f"{name}: {int(100 * m[1])}% ({m[2]})")

        def done(res):
            self._render_task = None
            set_status(self.render_status, "ok", text(res))
            self.status.emit(text(res))
            self.last_render = res
            self._refresh_controls()

        def failed(msg):
            self._render_task = None
            first = msg.splitlines()[0]
            if first.startswith("Cancelled"):
                set_status(self.render_status, "warning", f"{name}: cancelled; nothing was written")
            else:
                set_status(self.render_status, "error", f"{name}: {first}")
            self._refresh_controls()

        set_status(self.render_status, "info", f"{name}…")
        from molforge.render.offscreen import needs_main_thread
        self._render_task = self.tasks.start(work, name, on_partial=partial, on_done=done, on_error=failed,
                                             main_thread=needs_main_thread())
        self._refresh_controls()
        return self._render_task

    def cancel_render(self) -> None:
        if self._render_task is not None:
            self._render_task.cancel()

    def toggle_play(self):
        if self.timer.isActive():
            self.timer.stop()
            self.play_btn.setText("Play")
        else:
            self.timer.start()
            self.play_btn.setText("Pause")

    def _tick(self):
        if self.reader is not None and self.frame_done:
            self.slider.setValue((self.slider.value() + 1) % len(self.pipeline))

    # ------------------------------------------------------------------ whole-trajectory modifiers
    def compute(self, j: int | None = None):
        """Compute whole-trajectory modifier ``j`` (default: the selected one) as a background task."""
        pl = self.pipeline
        j = self.selected if j is None else j
        if pl is None or not 0 <= j < len(pl.modifiers) or pl.modifiers[j].kind != "trajectory" or j in self.running:
            return None
        m = pl.modifiers[j]
        key = pl.level_keys()[j + 1]

        def work(report, cancelled):
            t0 = time.perf_counter()
            tables = pl.results(j, progress=lambda f: report(("progress", j, float(f))), cancel=_Cancel(cancelled))
            return j, key, tables, time.perf_counter() - t0

        def done(res):
            jj, k, _tables, _dt = res
            self.running.pop(jj, None)
            if self.pipeline is pl and pl.level_keys()[jj + 1] == k:
                self._refresh_cards()
                if self.selected == jj:
                    self._show_results_of(jj)
            self._refresh_controls()

        def failed(msg):
            self.running.pop(j, None)
            if self.pipeline is pl:
                if "Cancelled" in msg.splitlines()[0]:
                    pl.status[j] = {"state": "cancelled"}
                else:
                    pl.status.setdefault(j, {"state": "error", "error": msg.splitlines()[0]})
                self._refresh_cards()
                if self.selected == j:
                    self._show_results_of(j)
            self._refresh_controls()

        def partial(msg):
            if isinstance(msg, tuple) and msg and msg[0] == "progress" and self.pipeline is pl:
                pl.status.setdefault(msg[1], {})["progress"] = msg[2]
                self._refresh_cards()

        t = self.tasks.start(work, f"{m.title}", on_partial=partial, on_done=done, on_error=failed)
        self.running[j] = t
        pl.status[j] = {"state": "running", "progress": 0.0}
        self._refresh_cards()
        self._refresh_controls()
        return t

    def compute_all(self) -> None:
        if self.pipeline is not None:
            for j, m in enumerate(self.pipeline.modifiers):
                if m.enabled and m.kind == "trajectory" and self.pipeline.cached_results(j) is None:
                    self.compute(j)

    def cancel(self, j: int | None = None) -> None:
        j = self.selected if j is None else j
        t = self.running.get(j)
        if t is not None:
            t.cancel()
            self.cancel_btn.setEnabled(False)

    # ------------------------------------------------------------------ results
    def _clear_results(self) -> None:
        self._tables: dict = {}
        self.table_pick.blockSignals(True)
        self.table_pick.clear()
        self.table_pick.blockSignals(False)
        self.y_pick.clear()
        self.curve.setData([], [])
        for c in self._extra_curves:
            self.plot.removeItem(c)
        self._extra_curves = []
        self.mean_line.hide()
        self.table.clear()
        self.table.setRowCount(0)
        self.table.setColumnCount(0)

    def _tables_of(self, j: int | None) -> tuple[dict, dict]:
        """(tables, attributes) of modifier ``j``: a whole-trajectory one's computed tables, or what a per-frame
        one added to the current frame."""
        pl = self.pipeline
        if pl is None or j is None or not 0 <= j < len(pl.modifiers):
            return {}, {}
        m = pl.modifiers[j]
        if m.kind == "trajectory":
            return pl.cached_results(j) or {}, {}
        fr = getattr(self, "_frame", None)
        if fr is None or not self.frame_done or not m.enabled or pl.status.get(j, {}).get("state") == "error":
            return {}, {}                  # a frame on its way: its results come with it (no evaluation here)
        keep = {k: dict(v) for k, v in pl.status.items()}        # a lookup, not an evaluation: the cards stay
        try:
            before = pl.frame(self.frame_index, upto=j)
            after = pl.frame(self.frame_index, upto=j + 1)
        except (ModifierError, IndexError):
            return {}, {}
        finally:
            pl.status.clear()
            pl.status.update(keep)
        tabs = {k: t for k, t in after.tables.items() if before.tables.get(k) is not t}
        attrs = {k: v for k, v in after.attributes.items() if before.attributes.get(k, object()) != v}
        return tabs, attrs

    def _show_results_of(self, j: int | None) -> None:
        self._clear_results()
        pl = self.pipeline
        if pl is None:
            return
        tabs, attrs = self._tables_of(j)
        self._tables = tabs
        self.table_pick.blockSignals(True)
        self.table_pick.addItems(list(tabs))
        self.table_pick.blockSignals(False)
        lines = []
        if j is not None and 0 <= j < len(pl.modifiers):
            st = pl.status.get(j, {})
            if st.get("state") == "error":
                lines.append(f"Error: {st.get('error', '')}")
            elif st.get("state") == "cancelled":
                lines.append("Cancelled: compute again to finish it.")
            elif pl.modifiers[j].kind == "trajectory" and not tabs and j not in self.running:
                lines.append("Not computed yet: Compute runs it over the frames chosen in its settings.")
        for k, v in attrs.items():
            lines.append(f"{k}: {_fmt(v)}")
        for t in tabs.values():
            for k, v in t.meta.items():
                if k not in ("definition",):
                    lines.append(f"{k}: {_fmt(v)}")
        if j is not None and type(pl.modifiers[j]).__name__ == "ThermoSeries" and self._density_text:
            lines = self._density_text + [ln for ln in lines if not ln.startswith("Density ")]
        self.dens.setText("\n".join(lines) if lines else "—")
        self._show_table()

    def _show_table(self) -> None:
        t = self._tables.get(self.table_pick.currentText()) if self._tables else None
        self.table.clear()
        if t is None:
            self.table.setRowCount(0)
            self.table.setColumnCount(0)
            self.y_pick.clear()
            self._plot_table()
            return
        cols = list(t.columns)
        n = min(len(t), MAX_ROWS)
        self.table.setColumnCount(len(cols))
        self.table.setRowCount(n)
        self.table.setHorizontalHeaderLabels([f"{c} ({t.units[c]})" if t.units.get(c) else c for c in cols])
        for ci, c in enumerate(cols):
            a = t.columns[c]
            for r in range(n):
                it = QTableWidgetItem(_fmt(a[r]))
                it.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                self.table.setItem(r, ci, it)
        numeric = [c for c in cols[1:] if np.issubdtype(np.asarray(t.columns[c]).dtype, np.number)]
        self.y_pick.blockSignals(True)
        self.y_pick.clear()
        self.y_pick.addItems(numeric)
        pref = next((c for c in ("Density", "g_total", "ffv", "mw_reduced", "fraction_intact", "rg_mean")
                     if c in numeric), numeric[0] if numeric else "")
        self.y_pick.setCurrentText(pref)
        self.y_pick.blockSignals(False)
        self._plot_table()

    def _plot_table(self) -> None:
        for c in self._extra_curves:
            self.plot.removeItem(c)
        self._extra_curves = []
        self.mean_line.hide()
        t = self._tables.get(self.table_pick.currentText()) if self._tables else None
        y = self.y_pick.currentText()
        if t is None or not y or len(t) == 0:
            self.curve.setData([], [])
            return
        cols = list(t.columns)
        x = cols[0]
        xs = np.asarray(t.columns[x], float)
        ys = np.asarray(t.columns[y], float)
        self.curve.setData(xs, ys)
        self.plot.setLabel("bottom", f"{x} ({t.units[x]})" if t.units.get(x) else x)
        self.plot.setLabel("left", f"{y} ({t.units[y]})" if t.units.get(y) else y)
        if y == "Density" and self._density_mean is not None:
            self.mean_line.setValue(self._density_mean)
            self.mean_line.show()

    # ------------------------------------------------------------------ the Phase 1 density summary
    _density_text: list[str] = []
    _density_mean: float | None = None

    def _density_summary(self) -> None:
        """Final density, this run's production mean (block SE) and the replica group, as the Phase 1 view."""
        self._density_text, self._density_mean, self.series = [], None, None
        pl = self.pipeline
        j = next((k for k, m in enumerate(pl.modifiers) if type(m).__name__ == "ThermoSeries"), None)
        tabs = pl.cached_results(j) if j is not None else None
        if not tabs or "Density" not in tabs["thermo"].columns:
            return
        t = tabs["thermo"]
        self.series = t
        rho = t.columns["Density"]
        lines = [f"final {rho[-1]:.4f} g/cm³"]
        log = self.job_dir / "log.lammps" if self.job_dir is not None else None
        if log is not None and log.exists():
            from molforge.core.io.lammps_log import parse_log
            tp, vp = stats.production_series(parse_log(log), "Density")
            if vp is not None and len(vp) >= 4:
                r = stats.replica_stat(vp, tp)
                self._density_mean = r.mean
                lines.append(f"this run: {r.mean:.4f} ± {r.se:.4f} g/cm³ (block SE; first "
                             f"{int(stats.DROP_FRACTION * 100)} % of the production stage dropped)")
        g = self._group_of(self.job_dir) if self.job_dir is not None else None
        if g and g.get("summary") and "text" in g["summary"] and "n_completed" in g["summary"]:
            sm = g["summary"]       # a density group's; a property group's is its module's, on the Property card
            lines.append(f"replica group: {sm['text']}"
                         + ("" if sm["n_completed"] == sm["n_planned"] else
                            f" · {sm['n_completed']} of {sm['n_planned']} completed"))
        elif g is None:
            lines.append("single run: run replicas (Jobs › Replicas) for an honest error bar")
        self._density_text = lines

    def _group_of(self, job_dir) -> dict | None:
        """The replica group of the job whose folder (or fetched results) is ``job_dir``, if any."""
        proj = self.state.project
        if proj is None:
            return None
        try:
            jd = Path(job_dir).resolve()
            for j in proj.jobs():
                dirs = [proj.job_dir(j).resolve()] + ([proj.path(j["results_dir"]).resolve()]
                                                      if j.get("results_dir") else [])
                if jd in dirs:
                    return proj.group(j["group_id"]) if j.get("group_id") else None
        except (OSError, ValueError):
            return None
        return None

    # ------------------------------------------------------------------ presets, saving, export
    def apply_preset(self, name: str) -> None:
        if self.job_dir is None:
            return
        root = self._root()
        try:
            inside = root is not None and self.job_dir.resolve().is_relative_to(root.resolve())
            pl = preset(name, self.job_dir, root if inside else None)
        except (PresetError, OSError, ValueError) as e:
            set_status(self.export_status, "warning", str(e))
            return
        self.set_pipeline(pl)
        set_status(self.export_status, "", f"Preset: {name}")

    def save_pipeline(self, name: str | None = None) -> Path | None:
        proj = self.state.project
        if proj is None or self.pipeline is None:
            return None
        if name is None:
            name, ok = QInputDialog.getText(self, "Save Pipeline", "Name (letters, digits, - and _):",
                                            text=self.pipeline.name or "pipeline")
            if not ok or not name.strip():
                return None
        try:
            p = script.save(self.pipeline, proj.root, name.strip())
        except (ValueError, OSError) as e:
            set_status(self.export_status, "error", f"Not saved: {e}")
            return None
        self.pipeline.name = name.strip()
        set_status(self.export_status, "ok", f"Saved {p.relative_to(proj.root).as_posix()}")
        return p

    def open_saved(self, name: str) -> None:
        proj = self.state.project
        if proj is None:
            return
        from molforge.core import trust

        from ..widgets.trust_dialog import ask_trust
        try:
            try:
                got = script.load(proj.root, name)
            except trust.Untrusted as u:              # a raw script not on the trusted list: ask first
                if not ask_trust(self, u):
                    set_status(self.export_status, "warning", f"{name}: not opened (not trusted)")
                    return
                got = script.load(proj.root, name)
        except Exception as e:  # a saved file that no longer runs: say why, keep the current pipeline
            set_status(self.export_status, "error", f"{name}: {e}")
            return
        self.job_dir = got.pipeline.source.folder()
        self.set_pipeline(got.pipeline)
        note = "" if got.recognised else f" (kept as written: {got.reason})"
        set_status(self.export_status, "", f"Opened {got.path.name}{note}")

    def export_folder(self) -> Path:
        proj = self.state.project
        name = re.sub(r"[^\w.-]", "_", (self.pipeline.name or (self.job_dir.name if self.job_dir else "pipeline")))
        if proj is not None:
            return proj.path("analysis", "exports", name)
        return (self.job_dir or Path.cwd()) / "molforge_analysis"

    def export(self) -> list[Path]:
        """Every result already computed (whole-trajectory tables, and the current frame's tables) to CSV with
        provenance lines, and the figures. Nothing is computed here."""
        pl = self.pipeline
        if pl is None:
            set_status(self.export_status, "warning", "Nothing to export yet.")
            return []
        folder = self.export_folder()
        folder.mkdir(parents=True, exist_ok=True)
        written: list[Path] = []
        for j, m in enumerate(pl.modifiers):
            tabs = pl.cached_results(j) if m.kind == "trajectory" else self._tables_of(j)[0]
            if not tabs:
                continue
            stem = folder / f"{j + 1:02d}_{type(m).__name__}"
            if m.kind == "frame":
                stem = stem.with_name(f"{stem.name}_frame{self.frame_index + 1}")
            for t in tabs.values():
                written.append(pexport.write_csv(t, stem.with_name(f"{stem.name}_{t.name}.csv"),
                                                 pexport.provenance(pl, j, t)))
            if m.kind == "trajectory":
                try:
                    written += m.figures(tabs, stem)
                except Exception as e:  # a figure that cannot be drawn does not lose the CSV
                    set_status(self.export_status, "warning", f"{m.title}: no figure ({e})")
        if not written:
            set_status(self.export_status, "warning", "Nothing computed yet: compute a modifier first.")
            return []
        rel = folder.relative_to(self._root()).as_posix() if self._root() and folder.is_relative_to(self._root()) \
            else str(folder)
        set_status(self.export_status, "ok", f"Wrote {len(written)} files to {rel}")
        return written


    def _has_frames(self) -> bool:
        from molforge.core.analysis.pipeline.sources import DumpSource, XYZSource
        return self.pipeline is not None and isinstance(self.pipeline.source, DumpSource | XYZSource)

    def export_frames(self, dialog=None):
        """Frames of this run for a fine-tune (ADR-0050 step A5), after the pipeline's per-frame modifiers, as a
        background task. ``dialog``: a filled :class:`ExportFramesDialog` (tests), else one is asked."""
        from molforge.core.analysis.pipeline.frames_out import export_frames, run_labels
        pl = self.pipeline
        if pl is None or not self._has_frames():
            set_status(self.export_status, "warning", "This run saved no frames.")
            return None
        folder = pl.source.folder()
        dlg = dialog or ExportFramesDialog(self, len(pl), run_labels(folder))
        if dialog is None and not dlg.exec():
            return None
        rule, charge, spin = dlg.values()
        name = (folder.name if folder else "run")
        dest = self.export_folder().parent / "frames" / f"{name}_frames.extxyz"

        def work(report, cancelled):
            return export_frames(pl, dest, rule, charge=charge, spin=spin, run=name,
                                 progress=lambda f: report(("progress", float(f))), cancel=_Cancel(cancelled))

        def done(rec):
            set_status(self.export_status, "ok", f"Wrote {len(rec['frames'])} frames to {dest.name} "
                                                 f"(charge {rec['charge']}, spin {rec['spin']})")

        def failed(msg):
            set_status(self.export_status, "error", msg.splitlines()[0])

        set_status(self.export_status, "", "Writing frames…")
        return self.tasks.start(work, "Export Frames", on_done=done, on_error=failed)


class ExportFramesDialog(QDialog):
    """The rule that picks a run's frames for a fine-tune, and the charge and spin each frame is labelled with."""

    def __init__(self, parent, n_frames: int, labels: dict):
        super().__init__(parent)
        from molforge.core.analysis.pipeline.frames_out import MODES
        self.setWindowTitle("Export Frames")
        form = QFormLayout(self)
        form.addRow(label(f"Whole frames of this run ({n_frames} saved), as extended XYZ for labelling: no energies "
                          "or forces. Each frame records its charge and spin (the keys fairchem reads), the run, "
                          "frame, timestep and the potential that made it.", "muted"))
        self.rule = QComboBox()
        self.rule.addItems(list(MODES))
        self.rule.setCurrentText("count")
        self.count = QSpinBox()
        self.count.setRange(1, 1_000_000)
        self.count.setValue(min(100, max(1, n_frames)))
        self.every = QSpinBox()
        self.every.setRange(1, 1_000_000)
        self.every.setValue(10)
        self.start = QSpinBox()
        self.start.setRange(0, max(0, n_frames - 1))
        self.stop = QSpinBox()
        self.stop.setRange(1, max(1, n_frames))
        self.stop.setValue(max(1, n_frames))
        self.seed = QSpinBox()
        self.seed.setRange(0, 2**31 - 1)
        self.charge = QSpinBox()
        self.charge.setRange(-100, 100)
        self.charge.setValue(int(labels.get("charge") or 0))
        self.spin = QSpinBox()
        self.spin.setRange(1, 101)
        self.spin.setValue(int(labels.get("spin") or 1))
        self._run = (labels.get("charge"), labels.get("spin"))
        form.addRow("Rule", self.rule)
        form.addRow("Frames (count, random)", self.count)
        form.addRow("Every Nth (every)", self.every)
        form.addRow("From frame", self.start)
        form.addRow("To frame (not included)", self.stop)
        form.addRow("Seed (random)", self.seed)
        form.addRow("Total charge", self.charge)
        form.addRow("Spin multiplicity", self.spin)
        src = "from the run's fairchem chain" if labels.get("from") else "not stated by the run: check them"
        form.addRow(label(f"Charge and spin: {src}.", "caption"))
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        bb.button(QDialogButtonBox.StandardButton.Ok).setText("Export")
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        form.addRow(bb)
        self.rule.currentTextChanged.connect(self._sync)
        self._sync()

    def _sync(self) -> None:
        r = self.rule.currentText()
        self.count.setEnabled(r in ("count", "random"))
        self.every.setEnabled(r == "every")
        self.seed.setEnabled(r == "random")

    def values(self):
        from molforge.core.analysis.pipeline.frames_out import FramePick
        rule = FramePick(self.rule.currentText(), self.every.value(), self.count.value(), self.start.value(),
                         self.stop.value(), self.seed.value())
        c, s = self.charge.value(), self.spin.value()          # unchanged from the run's: recorded as the run's
        return rule, (None if c == self._run[0] else c), (None if s == self._run[1] else s)


def _dur(t) -> str:
    if t is None:
        return ""
    return f"{t * 1000:.0f} ms" if t < 1 else f"{t:.1f} s"


def _fmt(v) -> str:
    if isinstance(v, float | np.floating):
        return f"{v:.6g}"
    if isinstance(v, np.integer):
        return str(int(v))
    return str(v)
