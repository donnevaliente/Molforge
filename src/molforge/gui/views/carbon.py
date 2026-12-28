"""Build › Carbon Nanostructure… (ADR-0037 §1): graphene, AB graphite (a bulk box or a (001) slab) and single- or
multi-walled nanotubes, periodic with no edges.

The dialog only chooses, and shows the atoms and the box before anything is built (from the geometry, so a large
sheet costs nothing to preview); ``BuildView.carbon_nanostructure`` builds and types it (GAFF2 ``ca``, charge 0, the
accepted ``ca-ca-ca-ca`` improper analog, labelled).
"""
from __future__ import annotations

import math

from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFormLayout,
    QHBoxLayout,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from ..widgets.common import label, set_status

KINDS = (("graphene", "Graphene sheet"), ("graphite", "Graphite, bulk"), ("slab", "Graphite (001) slab"),
         ("nanotube", "Nanotube, single-walled"), ("mwcnt", "Nanotube, multi-walled (armchair)"))


def _spins(prefixes, lo, hi, values):
    w = QWidget()
    h = QHBoxLayout(w)
    h.setContentsMargins(0, 0, 0, 0)
    out = []
    for p, val in zip(prefixes, values):
        sp = QSpinBox()
        sp.setRange(lo, hi)
        sp.setValue(val)
        sp.setPrefix(p)
        sp.setAccessibleName(p.strip(" =×"))
        h.addWidget(sp)
        out.append(sp)
    h.addStretch(1)
    return w, out


def preview(v: dict) -> str:
    """The atoms and the box of ``v`` (``CarbonDialog.values``), from the geometry alone; raises ValueError for a
    choice the builder refuses."""
    from molforge.core.build import carbon as cb
    d = cb.CC
    k = v["kind"]
    if k in ("graphene", "graphite", "slab"):
        nx, ny = v["repeats"]
        if ny < 2:
            raise ValueError("at least 2 cells along y (a smaller cell bonds an atom to its own image)")
        lx, ly = nx * 3.0 * d, ny * math.sqrt(3.0) * d
        sheets = 1 if k == "graphene" else v["layers"]
        if k == "graphite" and sheets % 2:
            raise ValueError("bulk AB graphite needs an even number of sheets, so the stacking closes along z")
        lz = (v["vacuum"] if k == "graphene" else sheets * cb.SPACING if k == "graphite"
              else (sheets - 1) * cb.SPACING + v["vacuum"])
        what = {"graphene": "one sheet", "graphite": f"{sheets} sheets, AB, periodic along z",
                "slab": f"{sheets} sheets, AB, {(sheets - 1) * cb.SPACING:.2f} Å thick"}[k]
        return (f"{4 * nx * ny * sheets} atoms, {what}; box {lx:.2f} × {ly:.2f} × {lz:.2f} Å, "
                f"{lx * ly / 100.0:.2f} nm² in-plane")
    n, m = v["chirality"]
    if k == "mwcnt" and n != m:
        raise ValueError("the walls grown outward are armchair: give n = m")
    if not (n >= 1 and 0 <= m <= n):
        raise ValueError("n ≥ 1 and 0 ≤ m ≤ n")
    tubes = [(n, m)] if k == "nanotube" else [(n + 5 * j, n + 5 * j) for j in range(v["walls"])]
    geo = [cb.tube_geometry(a, b) for a, b in tubes]
    atoms = sum(4 * (a * a + a * b + b * b) // math.gcd(2 * b + a, 2 * a + b) for a, b in tubes) * v["cells"]
    width = v["vacuum"] or geo[-1]["diameter_A"] + 20.0
    t = geo[0]
    desc = (f"({t['n']},{t['m']}) {t['kind']}, diameter {t['diameter_A']:.2f} Å, chiral angle "
            f"{t['chiral_angle_deg']:.1f}°" if k == "nanotube" else
            f"{len(tubes)} walls, (" + "), (".join(f"{a},{b}" for a, b in tubes) + f"), outer diameter "
            f"{geo[-1]['diameter_A']:.2f} Å")
    return (f"{atoms} atoms, {desc}; {v['cells']} axial periods, {v['cells'] * t['period_A']:.2f} Å, periodic along "
            f"the axis; box {width:.2f} × {width:.2f} Å across")


class CarbonDialog(QDialog):
    """Choose the structure: its kind, the repeats or the tube, the sheets or walls, the vacuum."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Carbon Nanostructure")
        self.resize(620, 420)
        v = QVBoxLayout(self)
        v.addWidget(label("Periodic, with no edges. Every carbon is GAFF2's aromatic carbon (ca) at charge 0, with "
                          "parmchk2's ca-ca-ca-ca improper (an analog, labelled). No π polarisation.", "secondary"))
        self.form = f = QFormLayout()
        self.kind = QComboBox()
        for key, text in KINDS:
            self.kind.addItem(text, key)
        self.kind.setAccessibleName("Kind")
        f.addRow("Kind", self.kind)
        self.rep_row, self.reps = _spins(("x × ", "y × "), 1, 200, (6, 10))
        f.addRow("Rectangular cells", self.rep_row)
        self.layers = QSpinBox()
        self.layers.setRange(1, 40)
        self.layers.setValue(4)
        self.layers.setAccessibleName("Sheets")
        f.addRow("Sheets", self.layers)
        self.chi_row, self.chi = _spins(("n = ", "m = "), 0, 60, (10, 10))
        f.addRow("Chirality (n, m)", self.chi_row)
        self.walls = QSpinBox()
        self.walls.setRange(2, 10)
        self.walls.setValue(3)
        self.walls.setAccessibleName("Walls")
        f.addRow("Walls", self.walls)
        self.cells = QSpinBox()
        self.cells.setRange(1, 200)
        self.cells.setValue(4)
        self.cells.setAccessibleName("Axial periods")
        f.addRow("Axial periods", self.cells)
        self.vacuum = QDoubleSpinBox()
        self.vacuum.setRange(0.0, 200.0)
        self.vacuum.setSuffix(" Å")
        self.vacuum.setAccessibleName("Vacuum")
        f.addRow("Vacuum", self.vacuum)
        v.addLayout(f)
        self.preview = label("", "caption")
        self.preview.setWordWrap(True)
        v.addWidget(self.preview)
        v.addStretch(1)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.ok = bb.addButton("Build", QDialogButtonBox.ButtonRole.AcceptRole)
        self.ok.setDefault(True)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self.kind.currentIndexChanged.connect(self._kind_changed)
        for w in (*self.reps, self.layers, *self.chi, self.walls, self.cells, self.vacuum):
            w.valueChanged.connect(self._update)
        self._kind_changed()

    def _kind_changed(self, *_):
        k = self.kind.currentData()
        sheet = k in ("graphene", "graphite", "slab")
        self.form.setRowVisible(self.rep_row, sheet)
        self.form.setRowVisible(self.layers, k in ("graphite", "slab"))
        self.form.setRowVisible(self.chi_row, not sheet)
        self.form.setRowVisible(self.walls, k == "mwcnt")
        self.form.setRowVisible(self.cells, not sheet)
        self.form.setRowVisible(self.vacuum, k != "graphite")
        self.vacuum.blockSignals(True)
        self.vacuum.setValue({"graphene": 20.0, "slab": 30.0}.get(k, 0.0))
        self.vacuum.setSpecialValueText("diameter + 20 Å" if not sheet else "")
        self.vacuum.blockSignals(False)
        self.chi[1].setEnabled(k != "mwcnt")          # armchair walls: m follows n
        if k == "mwcnt" and self.chi[0].value() > 30:
            self.chi[0].setValue(5)
        self._update()

    def _update(self, *_):
        if self.kind.currentData() == "mwcnt" and self.chi[1].value() != self.chi[0].value():
            self.chi[1].blockSignals(True)
            self.chi[1].setValue(self.chi[0].value())
            self.chi[1].blockSignals(False)
        try:
            text = preview(self.values())
        except ValueError as e:
            set_status(self.preview, "error", str(e))
            self.ok.setEnabled(False)
            return
        set_status(self.preview, "info", text)
        self.ok.setEnabled(True)

    def values(self) -> dict:
        k = self.kind.currentData()
        return {"kind": k, "repeats": (self.reps[0].value(), self.reps[1].value()), "layers": self.layers.value(),
                "chirality": (self.chi[0].value(), self.chi[1].value()), "walls": self.walls.value(),
                "cells": self.cells.value(), "vacuum": self.vacuum.value()}


def build(v: dict):
    """The structure of ``v`` (``CarbonDialog.values``), untyped."""
    from molforge.core.build import carbon as cb
    k = v["kind"]
    if k == "graphene":
        return cb.graphene(*v["repeats"], vacuum=v["vacuum"])
    if k == "graphite":
        return cb.graphite(*v["repeats"], v["layers"])
    if k == "slab":
        return cb.graphite(*v["repeats"], v["layers"], vacuum=v["vacuum"])
    box = v["vacuum"] or None
    if k == "nanotube":
        return cb.nanotube(*v["chirality"], cells=v["cells"], box=box)
    return cb.armchair_mwcnt(v["chirality"][0], v["walls"], cells=v["cells"], box=box)
