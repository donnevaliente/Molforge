"""Analyze › Powder Pattern… (ADR-0055 A): a crystal's powder pattern in one window.

Open a crystal file (CIF, POSCAR or extended XYZ), pick presets, and the plot and the peak table update. A second
crystal (the force field's relaxed cell, a polymorph) is drawn over it with the peak shifts by hkl; a measured file
(two columns: 2θ and intensity) is overlaid after scaling, with R_wp, and can refine the cell or give Williamson–Hall
size and strain. Everything shown can be exported: the curves as CSV, the plot as PNG or SVG, the peak table as CSV.

:func:`compute` does the work from a plain dict (the window's values), so it is tested without widgets.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLineEdit,
    QPushButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from molforge.core.analysis.powder_tool import compute, refine, size_strain, write_curves, write_peaks

from ..widgets.common import OKABE_ITO, button, label, set_status, themed_plot

__all__ = ["PowderDialog", "compute", "refine", "size_strain", "write_curves", "write_peaks"]

WAVELENGTHS = (("CuKa1", "Cu Kα1, 1.5406 Å"), ("CuKa", "Cu Kα (mean), 1.5418 Å"), ("MoKa1", "Mo Kα1, 0.7093 Å"),
               ("CoKa1", "Co Kα1, 1.7890 Å"), ("custom", "Other (Å)…"))

HELP = ("What to look at: peaks at the wrong angle mean a different cell (compare the relaxed cell); weak or missing "
        "peaks mean a different arrangement in the cell; broad peaks mean small crystallites or strain (the "
        "Williamson–Hall button separates the two). Heights depend on preferred orientation in a real sample: a "
        "film or fibre needs the March–Dollase setting.")


class PowderDialog(QDialog):
    """The Powder Pattern window (non-modal)."""

    def __init__(self, theme, parent=None, crystal: str | None = None):
        super().__init__(parent)
        self.theme = theme
        self.setWindowTitle("Powder Pattern")
        self.setWindowFlag(Qt.WindowType.WindowMaximizeButtonHint, True)
        self.resize(1180, 760)
        self.result: dict | None = None
        root = QHBoxLayout(self)
        split = QSplitter()
        root.addWidget(split)
        # ---- left: settings
        left = QWidget()
        lv = QVBoxLayout(left)
        f = QFormLayout()
        self.crystal = self._file_row(f, "Crystal", "Open a CIF, POSCAR or extended XYZ file",
                                      "Crystals (*.cif *.vasp *.poscar POSCAR* CONTCAR* *.xyz *.extxyz);;All files (*)")
        if crystal:
            self.crystal.setText(crystal)
        self.compare_edit = self._file_row(f, "Compare with", "Optional: a second crystal drawn over the first",
                                           "Crystals (*.cif *.vasp *.poscar POSCAR* CONTCAR* *.xyz *.extxyz);;"
                                           "All files (*)")
        self.measured = self._file_row(f, "Measured", "Optional: a measured pattern, two columns (2θ, intensity)",
                                       "Patterns (*.xy *.xye *.csv *.txt *.dat);;All files (*)")
        self.radiation = QComboBox()
        self.radiation.addItem("X-ray", "xray")
        self.radiation.addItem("Neutron", "neutron")
        f.addRow("Radiation", self.radiation)
        self.deuterate = QCheckBox("H as D (neutrons)")
        f.addRow("", self.deuterate)
        self.wavelength = QComboBox()
        for key, text in WAVELENGTHS:
            self.wavelength.addItem(text, key)
        f.addRow("Wavelength", self.wavelength)
        self.custom_wl = self._spin(0.1, 5.0, 1.5406, 4, " Å")
        f.addRow("Other wavelength", self.custom_wl)
        self.ka2 = QCheckBox("Add Kα2 (half Kα1's intensity)")
        f.addRow("", self.ka2)
        rng = QWidget()
        rh = QHBoxLayout(rng)
        rh.setContentsMargins(0, 0, 0, 0)
        self.tt_from = self._spin(1, 170, 5, 2, "°")
        self.tt_to = self._spin(2, 175, 60, 2, "°")
        rh.addWidget(self.tt_from)
        rh.addWidget(label("to"))
        rh.addWidget(self.tt_to)
        f.addRow("2θ range", rng)
        self.shape = QComboBox()
        self.shape.addItem("Constant width", "const")
        self.shape.addItem("Caglioti U, V, W", "caglioti")
        f.addRow("Instrument width", self.shape)
        self.fwhm = self._spin(0.001, 5, 0.1, 3, "° FWHM")
        f.addRow("FWHM", self.fwhm)
        cag = QWidget()
        ch = QHBoxLayout(cag)
        ch.setContentsMargins(0, 0, 0, 0)
        self.U, self.V, self.W = (self._spin(-1, 1, 0.01, 4, ""), self._spin(-1, 1, -0.005, 4, ""),
                                  self._spin(0, 1, 0.004, 4, ""))
        for w_, n in ((self.U, "U"), (self.V, "V"), (self.W, "W")):
            w_.setPrefix(f"{n} ")
            ch.addWidget(w_)
        f.addRow("Caglioti", cag)
        self.eta = self._spin(0, 1, 0.5, 2, "")
        f.addRow("Lorentzian fraction η", self.eta)
        self.size = self._spin(0, 10000, 0, 1, " nm")
        self.size.setSpecialValueText("none")
        f.addRow("Crystallite size", self.size)
        self.strain = self._spin(0, 0.1, 0, 4, "")
        self.strain.setSpecialValueText("none")
        f.addRow("Microstrain ε", self.strain)
        self.zero = self._spin(-2, 2, 0, 3, "°")
        f.addRow("Zero shift", self.zero)
        self.b_from_cif = QCheckBox("From the CIF's U/B values")
        f.addRow("Debye–Waller", self.b_from_cif)
        self.b_text = QLineEdit()
        self.b_text.setPlaceholderText("or per element, e.g. C=1.5, O=2.0 (Å²)")
        f.addRow("", self.b_text)
        self.pref = QLineEdit()
        self.pref.setPlaceholderText("hkl, e.g. 0 0 1 (empty: random powder)")
        f.addRow("Preferred orientation", self.pref)
        self.pref_r = self._spin(0.05, 5, 1.0, 2, "")
        self.pref_r.setToolTip("March–Dollase r: below 1 for plates with that normal facing the beam, above 1 for "
                               "needles")
        f.addRow("March–Dollase r", self.pref_r)
        self.labels_n = QComboBox()
        for n in (0, 4, 6, 10, 15):
            self.labels_n.addItem(f"{n} strongest" if n else "none", n)
        self.labels_n.setCurrentIndex(2)
        f.addRow("hkl labels", self.labels_n)
        lv.addLayout(f)
        row = QHBoxLayout()
        self.calc_btn = button("Calculate", "primary")
        self.refine_btn = button("Refine Cell", "", "Fit the lattice to the measured peak positions")
        self.wh_btn = button("Size and Strain", "", "Williamson–Hall on the measured peak widths")
        for b in (self.calc_btn, self.refine_btn, self.wh_btn):
            row.addWidget(b)
        lv.addLayout(row)
        help_ = label(HELP, "caption")
        help_.setWordWrap(True)
        lv.addWidget(help_)
        lv.addStretch(1)
        split.addWidget(left)
        # ---- right: plot, status, table
        right = QWidget()
        rv = QVBoxLayout(right)
        self.plot = themed_plot(theme, "intensity (relative)", "2θ (°)")
        self.plot.addLegend(offset=(10, 10))
        rv.addWidget(self.plot, 3)
        self.status = label("Open a crystal file, then Calculate.", "caption")
        self.status.setWordWrap(True)
        self.status.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        rv.addWidget(self.status)
        self.table = QTableWidget(0, 6)
        self.table.setHorizontalHeaderLabels(["2θ (°)", "d (Å)", "q (Å⁻¹)", "hkl", "multiplicity", "I (%)"])
        self.table.setSortingEnabled(True)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        rv.addWidget(self.table, 2)
        ex = QHBoxLayout()
        self.copy_btn = button("Copy Table")
        self.csv_btn = button("Export Curves CSV…")
        self.table_btn = button("Export Peak Table…")
        self.png_btn = button("Export Plot…")
        for b in (self.copy_btn, self.csv_btn, self.table_btn, self.png_btn):
            ex.addWidget(b)
        ex.addStretch(1)
        rv.addLayout(ex)
        split.addWidget(right)
        split.setSizes([400, 780])
        self.calc_btn.clicked.connect(self.calculate)
        self.refine_btn.clicked.connect(self.refine_cell)
        self.wh_btn.clicked.connect(self.size_strain)
        self.copy_btn.clicked.connect(self.copy_table)
        self.csv_btn.clicked.connect(self.export_curves)
        self.table_btn.clicked.connect(self.export_table)
        self.png_btn.clicked.connect(self.export_plot)
        self.shape.currentIndexChanged.connect(self._enable)
        self.wavelength.currentIndexChanged.connect(self._enable)
        self.radiation.currentIndexChanged.connect(self._enable)
        self.measured.textChanged.connect(self._enable)
        self._enable()

    # ---- small builders
    def _spin(self, lo, hi, val, dec, suffix):
        s = QDoubleSpinBox()
        s.setRange(lo, hi)
        s.setDecimals(dec)
        s.setValue(val)
        s.setSingleStep(10 ** -dec * 10 if dec > 1 else 1)
        if suffix:
            s.setSuffix(suffix)
        return s

    def _file_row(self, form, name, tip, filt):
        w = QWidget()
        h = QHBoxLayout(w)
        h.setContentsMargins(0, 0, 0, 0)
        e = QLineEdit()
        e.setPlaceholderText(tip)
        e.setAccessibleName(name)
        b = QPushButton("…")
        b.setFixedWidth(32)
        b.setAccessibleName(f"Choose {name.lower()} file")

        def pick():
            p, _ = QFileDialog.getOpenFileName(self, name, "", filt)
            if p:
                e.setText(p)
        b.clicked.connect(pick)
        h.addWidget(e, 1)
        h.addWidget(b)
        form.addRow(name, w)
        return e

    def _enable(self):
        cag = self.shape.currentData() == "caglioti"
        self.fwhm.setEnabled(not cag)
        for w_ in (self.U, self.V, self.W):
            w_.setEnabled(cag)
        self.custom_wl.setEnabled(self.wavelength.currentData() == "custom")
        self.ka2.setEnabled(str(self.wavelength.currentData()).endswith("Ka1"))
        self.deuterate.setEnabled(self.radiation.currentData() == "neutron")
        has = bool(self.measured.text().strip())
        self.refine_btn.setEnabled(has)
        self.wh_btn.setEnabled(has)

    def values(self) -> dict:
        cag = self.shape.currentData() == "caglioti"
        return {"crystal": self.crystal.text().strip(), "compare": self.compare_edit.text().strip(),
                "measured": self.measured.text().strip(), "radiation": self.radiation.currentData(),
                "deuterate": self.deuterate.isChecked(), "wavelength": self.wavelength.currentData(),
                "custom_wavelength": self.custom_wl.value(), "ka2": self.ka2.isChecked() and self.ka2.isEnabled(),
                "from": self.tt_from.value(), "to": self.tt_to.value(), "fwhm": self.fwhm.value(),
                "caglioti": (self.U.value(), self.V.value(), self.W.value()) if cag else None,
                "eta": self.eta.value(), "size_nm": self.size.value(), "strain": self.strain.value(),
                "zero_shift": self.zero.value(), "b_from_cif": self.b_from_cif.isChecked(),
                "b_iso": self.b_text.text(), "preferred_hkl": self.pref.text().strip(),
                "preferred_r": self.pref_r.value()}

    # ---- actions
    def calculate(self):
        try:
            QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
            self.result = compute(self.values())
        except Exception as e:
            set_status(self.status, "error", f"Couldn't calculate the pattern: {e}")
            return
        finally:
            QApplication.restoreOverrideCursor()
        self._draw()

    def _draw(self):
        from molforge.core.analysis.scattering import pattern_marks
        r = self.result
        p = r["pattern"]
        pl = self.plot
        pl.clear()
        top = p.profile.max() if len(p.profile) else 1.0
        y = 100 * p.profile / top
        pl.plot(p.grid, y, pen={"color": OKABE_ITO[0], "width": 2}, name=r["name"])
        if "pattern2" in r:
            q = r["pattern2"]
            pl.plot(q.grid, 100 * q.profile / q.profile.max(), pen={"color": OKABE_ITO[1], "width": 2},
                    name=r["name2"])
        if "compare" in r:
            c = r["compare"]
            pl.plot(c["x"], 100 * c["measured"] / top / c["scale"], pen={"color": OKABE_ITO[2], "width": 1},
                    name="measured (scaled)")
        n = int(self.labels_n.currentData())
        if n:
            import pyqtgraph as pg
            for t, h, txt in pattern_marks(p.two_theta, p.intensity, p.hkl, p.grid, y, n=n):
                lab = pg.TextItem(txt.split(" ×")[0], color=self.theme.t("text.secondary"), anchor=(0.5, 1.2))
                lab.setPos(t, h)
                pl.addItem(lab)
        self.table.setSortingEnabled(False)
        self.table.setRowCount(len(r["peaks"]))
        for i, row in enumerate(r["peaks"]):
            for j, (k, fmt) in enumerate((("two_theta", "{:.3f}"), ("d", "{:.4f}"), ("q", "{:.4f}"),
                                          ("hkl", "{}"), ("multiplicity", "{}"), ("I_rel", "{:.2f}"))):
                it = QTableWidgetItem()
                val = row[k]
                if isinstance(val, int | float) and k != "hkl":
                    it.setData(Qt.ItemDataRole.DisplayRole, float(fmt.format(val)) if k != "multiplicity"
                               else int(val))
                else:
                    it.setText(fmt.format(val))
                self.table.setItem(i, j, it)
        self.table.setSortingEnabled(True)
        msg = [f"{len(r['peaks'])} peaks, {p.meta['wavelength']}; {p.meta['peak shape']}; "
               f"Debye–Waller {p.meta['Debye–Waller']}; {p.meta['preferred orientation']}."]
        if r.get("shifts"):
            sh = ", ".join(f"{s['hkl'].split(' ×')[0]} {s['shift']:+.3f}°" for s in r["shifts"][:6])
            msg.append(f"Shifts of {r['name2']} from {r['name']}: {sh}.")
        if "compare" in r:
            c = r["compare"]
            msg.append(f"Measured: R_wp {c['R_wp']:.3f} over {c['range'][0]:.1f}–{c['range'][1]:.1f}° after "
                       "scaling only (no background or peak-shape fit).")
        msg += r.get("notes", [])
        set_status(self.status, "ok", " ".join(msg))

    def refine_cell(self):
        try:
            QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
            r = refine(self.values())
        except Exception as e:
            set_status(self.status, "error", f"Couldn't refine the cell: {e}")
            return
        finally:
            QApplication.restoreOverrideCursor()
        ch = ", ".join(f"{k} {r['refined'][k]:.4f} ({r['change_pct'][k]:+.2f} %)" for k in ("a", "b", "c")
                       if r["crystal_system"] != "cubic" or k == "a")
        set_status(self.status, "ok", f"Refined ({r['crystal_system']}, {len(r['peaks'])} peaks, RMS "
                   f"{r['rms_deg']:.4f}°, zero shift {r['zero_shift']:+.3f}°): {ch}; volume "
                   f"{r['volume_change_pct']:+.2f} %. Positions only, not Rietveld.")

    def size_strain(self):
        try:
            r = size_strain(self.values())
        except Exception as e:
            set_status(self.status, "error", f"Couldn't separate size and strain: {e}")
            return
        size = "above what the widths resolve" if not np.isfinite(r["size_nm"]) else f"{r['size_nm']:.1f} nm"
        set_status(self.status, "ok", f"Williamson–Hall ({r['n']} peaks, R² {r['r2']:.3f}): crystallite {size}, "
                   f"microstrain {r['strain']:.2e}. The instrumental width was removed with the settings above.")

    def _need(self) -> bool:
        if not self.result:
            set_status(self.status, "warn", "Calculate a pattern first.")
            return False
        return True

    def copy_table(self):
        if not self._need():
            return
        rows = ["\t".join(self.table.horizontalHeaderItem(j).text() for j in range(self.table.columnCount()))]
        for i in range(self.table.rowCount()):
            rows.append("\t".join(self.table.item(i, j).text() for j in range(self.table.columnCount())))
        QApplication.clipboard().setText("\n".join(rows))
        set_status(self.status, "ok", f"Copied {self.table.rowCount()} rows.")

    def export_curves(self):
        if not self._need():
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export Curves", "powder_pattern.csv", "CSV (*.csv)")
        if path:
            write_curves(Path(path), self.result)
            set_status(self.status, "ok", f"Saved {path}")

    def export_table(self):
        if not self._need():
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export Peak Table", "powder_peaks.csv", "CSV (*.csv)")
        if path:
            write_peaks(Path(path), self.result["peaks"])
            set_status(self.status, "ok", f"Saved {path}")

    def export_plot(self):
        if not self._need():
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export Plot", "powder_pattern.png", "PNG (*.png);;SVG (*.svg)")
        if not path:
            return
        import pyqtgraph.exporters as ex
        e = (ex.SVGExporter if path.lower().endswith(".svg") else ex.ImageExporter)(self.plot.plotItem)
        if path.lower().endswith(".png"):
            e.parameters()["width"] = 2000
        e.export(path)
        set_status(self.status, "ok", f"Saved {path}")
