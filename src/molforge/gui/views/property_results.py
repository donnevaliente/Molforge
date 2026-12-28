"""The Property panel of the Analyze page (ADR-0028 §6), beside Results.

Opening a property protocol's job shows its module: the version of the group's result shown and why, how many
versions exist and the spread of their results (the import-time result is always listed), the checks first, the
values, the analysis settings with **Re-analyse Group**, and the run's curves and fits in the centre's Property tab.
**Analyze › Property Modules › <module>** applies a module to any open run folder that has the files it needs.
**Export Property Result…** writes the version shown as JSON and CSV, with ``citations.bib``.
"""
from __future__ import annotations

import json
from pathlib import Path

import pyqtgraph as pg
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import QComboBox, QFileDialog, QHBoxLayout, QVBoxLayout, QWidget

from molforge.core import properties as props
from molforge.core.properties import reanalyse as ra

from ..widgets.common import OKABE_ITO, SchemaForm, button, card, label, set_status, themed_plot


class PropertyPanel(QWidget):
    """The inspector card and the centre plot of one property module's result."""

    status = Signal(str)
    analysed = Signal()              # a folder's analysis is shown (Analyze scrolls to the card)

    def __init__(self, state, tasks, theme):
        super().__init__()
        self.state, self.tasks, self.theme = state, tasks, theme
        self.module = None
        self.gid: str | None = None
        self.folder: Path | None = None
        self.run_result: dict | None = None
        self.has_curves = False
        self.values: dict = {}
        self.form: SchemaForm | None = None
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.card, v = card("Property")
        self.title = label("", "secondary")
        v.addWidget(self.title)
        row = QHBoxLayout()
        self.version_label = label("Version", "caption")
        row.addWidget(self.version_label)
        self.version = QComboBox()
        self.version.setAccessibleName("Version of the group's result")
        self.version.setToolTip("The import-time result is always listed; each re-analysis is a version beside it")
        self.version.currentIndexChanged.connect(lambda *_: self._show_version())
        self.version.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.version.setMinimumContentsLength(10)          # long version names must not widen the inspector
        row.addWidget(self.version, 1)
        v.addLayout(row)
        self.report = label("", "")
        self.report.setTextFormat(Qt.TextFormat.PlainText)
        self.report.setWordWrap(True)
        self.report.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.report.setAccessibleName("Property result")
        v.addWidget(self.report)
        v.addWidget(label("Analysis settings", "caption"))
        self.form_box = QVBoxLayout()
        v.addLayout(self.form_box)
        row = QVBoxLayout()
        self.reanalyse_btn = button("Re-analyse Group", tooltip="Every completed job of the group with these analysis "
                                                                "settings; saved as a new version, no simulation")
        self.reanalyse_btn.clicked.connect(lambda: self.reanalyse())
        self.export_btn = button("Export Property Result…", tooltip="The version shown as JSON and CSV, with "
                                                                    "citations.bib")
        self.export_btn.clicked.connect(lambda: self.export())
        row.addWidget(self.reanalyse_btn)
        row.addWidget(self.export_btn)
        v.addLayout(row)
        self.note = label("", "caption")
        v.addWidget(self.note)
        lay.addWidget(self.card)
        # the centre's Property tab
        self.plot_widget = QWidget()
        pv = QVBoxLayout(self.plot_widget)
        pv.setContentsMargins(0, 4, 8, 0)
        self.plot = themed_plot(theme, "")
        self.plot.addLegend(offset=(10, 10))
        pv.addWidget(self.plot, 1)
        self.plot_note = label("Open a property protocol's job to see its curves.", "caption")
        pv.addWidget(self.plot_note)
        self.card.hide()

    # ------------------------------------------------------------------ what to show
    def clear(self) -> None:
        self.module, self.gid, self.folder, self.run_result = None, None, None, None
        self.version.blockSignals(True)
        self.version.clear()
        self.version.blockSignals(False)
        self.plot.clear()
        self.has_curves = False
        self.plot.setVisible(False)
        self.plot_note.setText("Open a property protocol's job to see its curves.")
        self.card.hide()

    def show_folder(self, folder: Path | None) -> bool:
        """The module of the job in ``folder`` (a property protocol's), with its group; False when there is none."""
        self.clear()
        proj = self.state.project
        if folder is not None:
            from molforge.core.properties.sorption import is_sorption_folder
            if is_sorption_folder(Path(folder)):          # a sorption isotherm is no protocol job (ADR-0039 §7)
                self.apply_module("sorption", Path(folder))
                self.has_curves = True                     # the analysis runs in the background; its tab is shown
                return True
            from molforge.core.properties.gas_transport import is_gas_transport_folder
            if is_gas_transport_folder(Path(folder)):     # nor is a gas-transport bundle (ADR-0047)
                self.apply_module("gas_transport", Path(folder))
                self.has_curves = True
                return True
        if folder is None or proj is None:
            return False
        row = ra.job_for_folder(proj, Path(folder))
        rec = json.loads((row or {}).get("provenance") or "{}").get("protocol") if row else None
        m = props.for_record(rec) if rec else None
        if m is None:
            return False
        self.module, self.folder, self.gid = m, Path(folder), row.get("group_id")
        summ = json.loads(row.get("summary") or "{}") if row.get("summary") else {}
        self.run_result = summ.get("protocol_result")
        self._fill_versions()
        self.card.show()
        return True

    def apply_module(self, pid: str, folder: Path, analysis: dict | None = None) -> None:
        """Analyze › Property Modules › <module>: the module on an open folder, outside any group. **Re-analyse**
        then applies it again with the settings in the form."""
        self.clear()
        m = props.module(pid)
        self.module, self.folder = m, Path(folder)
        self.card.show()
        self.title.setText(f"{m.name} on {Path(folder).name}")
        set_status(self.report, "info", "Analysing…")

        def work(report, cancelled):
            return ra.analyse_folder(pid, folder, analysis=analysis)

        def done(res):
            self.run_result = res
            self.card.show()
            self.title.setText(f"{m.name} ({m.id} v{m.version}) on {Path(folder).name}: this folder alone, no group")
            lines = m.run_report(res) if hasattr(m, "run_report") else self._run_lines(res)
            worst = ("warning" if any(": warning" in ln or "[drifts]" in ln for ln in lines) else "ok") \
                if hasattr(m, "run_report") else "info"
            set_status(self.report, worst, "\n".join(lines))
            self._build_form(res.get("analysis_settings") or m.analysis_values())
            self.reanalyse_btn.setText("Re-analyse")
            self.version.hide()                       # a folder alone has no versions
            self.version_label.hide()
            self.reanalyse_btn.setToolTip("This folder again with the settings above; no simulation")
            self.reanalyse_btn.setEnabled(True)
            self.export_btn.setEnabled(False)
            self._plot()
            self.analysed.emit()
            self.status.emit(f"{m.name}: analysed {Path(folder).name}")

        def failed(msg):
            self.card.show()
            self.title.setText(f"{m.name} on {Path(folder).name}")
            set_status(self.report, "error", msg.splitlines()[-1])

        self.tasks.start(work, f"{m.name} on {Path(folder).name}", None, done, failed)

    def _run_lines(self, res: dict) -> list[str]:
        keep = {k: v for k, v in res.items() if isinstance(v, (int, float, str)) and k not in ("kind",)}
        return [f"{k}: {v:.4g}" if isinstance(v, float) else f"{k}: {v}" for k, v in keep.items()][:24]

    def _fill_versions(self) -> None:
        m, proj = self.module, self.state.project
        self.version.blockSignals(True)
        self.version.clear()
        if self.gid:
            try:
                rv = ra.report_versions(proj, self.gid, 0)
                for v in rv["versions"]:
                    self.version.addItem(v["label"] + (" (default)" if v["version"] == 0 else ""), v["version"])
            except (ValueError, KeyError):
                pass
        self.version.blockSignals(False)
        self.reanalyse_btn.setEnabled(bool(self.gid))
        self.version.show()
        self.version_label.show()
        self.reanalyse_btn.setText("Re-analyse Group")
        self.reanalyse_btn.setToolTip("Every completed job of the group with these analysis settings; saved as a new "
                                      "version, no simulation")
        self.export_btn.setEnabled(bool(self.gid))
        self.title.setText(f"{m.name} ({m.id} v{m.version})" + (f", group {self.gid}" if self.gid else ""))
        self._show_version()

    def _show_version(self) -> None:
        m, proj = self.module, self.state.project
        if m is None:
            return
        shown = self.version.currentData() or 0
        if self.gid and self.version.count():
            try:
                rv = ra.report_versions(proj, self.gid, int(shown))
            except (ValueError, KeyError) as e:
                set_status(self.report, "warning", str(e))
                return
            lines = rv["lines"] + [""] + rv["report"]
            worst = next((lv for lv, words in (("error", ("fail",)), ("warning", ("inconclusive", "differs",
                                                                                  "warning")))
                          if any(f": {w}" in ln for ln in rv["report"] for w in words)), "ok")
            set_status(self.report, worst, "\n".join(lines))
            self._build_form(rv["versions"][[v["version"] for v in rv["versions"]].index(int(shown))]
                             ["analysis_settings"])
        else:
            set_status(self.report, "info", "\n".join(self._run_lines(self.run_result or {})) or
                       "This job is not analysed yet (Import Results analyses it).")
            self._build_form(m.analysis_values())
        self._plot()

    def _build_form(self, values: dict) -> None:
        if self.form is not None:
            self.form.hide()
            self.form.deleteLater()
        self.values = {**self.module.analysis_values(), **{k: v for k, v in (values or {}).items()
                                                            if k in self.module.analysis_schema}}
        self.form = SchemaForm(self.module.analysis_schema, self.values, getattr(self.module, "analysis_choices", None))
        self.form.changed.connect(lambda k, v: self.values.__setitem__(k, v))
        self.form_box.addWidget(self.form)

    def _plot(self) -> None:
        self.plot.clear()
        s = self.module.series(self.run_result) if (self.module and self.run_result) else {}
        self.has_curves = bool(s and s.get("curves"))
        self.plot.setVisible(self.has_curves)      # no empty axes: the note says why (2026-12-05)
        if not self.has_curves:
            self.plot_note.setText(f"{self.module.name if self.module else 'This job'}: no curves to show"
                                   + ("" if self.run_result else " (not analysed yet)"))
            return
        self.plot.setLabel("bottom", s["x"])
        self.plot.setLabel("left", s["y"])
        self.plot.getViewBox().setAspectLocked(bool(s.get("equal_aspect")))
        if s.get("image") and s["image"].get("data"):          # a map (the sorption site map): a coloured image
            import numpy as np
            img = pg.ImageItem(np.asarray(s["image"]["data"], float))
            img.setColorMap(pg.colormap.get("viridis"))
            img.setRect(*s["image"]["rect"])
            self.plot.addItem(img)
            for lab in s.get("labels", []):
                ti = pg.TextItem(lab["text"], color="#E69F00", anchor=(0.5, 0.5))
                f = ti.textItem.font()
                f.setBold(True)
                ti.setFont(f)
                ti.setPos(lab["x"], lab["y"])
                self.plot.addItem(ti)
        logx, logy = bool(s.get("log_x")), bool(s.get("log_y"))
        self.plot.setLogMode(x=logx, y=logy)
        self.plot.getAxis("bottom").setTicks(_log_ticks(s["curves"]) if logx else None)
        k = 0
        for c in s["curves"]:
            if c["name"]:                          # an unnamed curve continues the one before (a fit's other branch)
                k += 1
            colour = OKABE_ITO[(k - 1) % len(OKABE_ITO)]
            if c.get("err"):                       # SE bars (pyqtgraph draws them in the axis' own, log, units)
                import numpy as np
                x = np.log10(np.asarray(c["x"], float)) if logx else np.asarray(c["x"], float)
                y, e = np.asarray(c["y"], float), np.asarray(c["err"], float)
                if logy:                           # the bar from y − SE to y + SE, in log10 units
                    top, bottom = np.log10(y + e), np.log10(np.clip(y - e, y * 1e-3, None))
                    self.plot.addItem(pg.ErrorBarItem(x=x, y=np.log10(y), top=top - np.log10(y),
                                                      bottom=np.log10(y) - bottom, beam=0,
                                                      pen=pg.mkPen(colour, width=1.2)))
                else:
                    self.plot.addItem(pg.ErrorBarItem(x=x, y=y, height=2 * e, beam=0,
                                                      pen=pg.mkPen(colour, width=1.2)))
            if c["style"] == "points":
                self.plot.plot(c["x"], c["y"], pen=None, symbol="o", symbolSize=7, symbolBrush=colour,
                               name=c["name"] or None)
            elif c["style"] == "open":             # a reference: open squares, so it never reads as a result
                self.plot.plot(c["x"], c["y"], pen=None, symbol="s", symbolSize=7, symbolBrush=None,
                               symbolPen=pg.mkPen(colour, width=1.5), name=c["name"] or None)
            elif c["style"] == "dots":             # positions over a map (framework atoms): small, light
                self.plot.plot(c["x"], c["y"], pen=None, symbol="o", symbolSize=4, symbolBrush="w",
                               symbolPen=None, name=c["name"] or None)
            elif c["style"] == "fit":
                self.plot.plot(c["x"], c["y"], pen=pg.mkPen(colour, width=2, style=Qt.PenStyle.DashLine),
                               name=c["name"] or None)
            else:
                self.plot.plot(c["x"], c["y"], pen=pg.mkPen(colour, width=1.5), name=c["name"] or None)
        self.plot_note.setText(f"{self.module.name}: {self.folder.name if self.folder else ''}")

    # ------------------------------------------------------------------ actions
    def reanalyse(self) -> None:
        m, proj, gid = self.module, self.state.project, self.gid
        if m is not None and not gid and self.folder is not None:     # a folder outside any group: apply it again
            self.apply_module(m.id, self.folder, {k: v for k, v in self.values.items() if k in m.analysis_schema})
            return
        if m is None or not gid:
            return
        given = {k: v for k, v in self.values.items() if k in m.analysis_schema}
        self.reanalyse_btn.setEnabled(False)
        set_status(self.note, "info", "Re-analysing the group…")

        def work(report, cancelled):
            return ra.reanalyse(proj, gid, given)

        def done(out):
            self.reanalyse_btn.setEnabled(True)
            set_status(self.note, "ok", f"Saved as re-analysis {out['version']} ({out['file'].name}); the import-time "
                                        "result is kept.")
            self._fill_versions()
            i = self.version.findData(out["version"])
            if i >= 0:
                self.version.setCurrentIndex(i)
            self.status.emit(f"{m.name}: re-analysis {out['version']} of group {gid}")

        def failed(msg):
            self.reanalyse_btn.setEnabled(True)
            set_status(self.note, "error", msg.splitlines()[-1])

        self.tasks.start(work, f"Re-analyse {gid}", None, done, failed)

    def export(self, folder: str | None = None) -> dict | None:
        proj, gid = self.state.project, self.gid
        if proj is None or not gid:
            return None
        if folder is None:
            folder = QFileDialog.getExistingDirectory(self, "Export Property Result", str(proj.path("analysis")))
            if not folder:
                return None
        out = ra.export_result(proj, gid, Path(folder), int(self.version.currentData() or 0))
        set_status(self.note, "ok", "Wrote " + ", ".join(p.name for p in out.values()))
        return out


def _log_ticks(curves: list[dict]):
    """A log axis labelled at 1, 2 and 5 × 10ⁿ in plain numbers (pyqtgraph's own: every minor tick, as 2·10¹)."""
    import math
    xs = [x for c in curves for x in c["x"] if x and x > 0]
    if not xs:
        return None
    lo, hi = math.floor(math.log10(min(xs))), math.ceil(math.log10(max(xs)))
    major, minor = [], []
    for e in range(lo, hi + 1):
        for m in range(1, 10):
            v = m * 10.0 ** e
            (major if m in (1, 2, 5) else minor).append((math.log10(v), f"{v:g}" if m in (1, 2, 5) else ""))
    return [major, minor]
