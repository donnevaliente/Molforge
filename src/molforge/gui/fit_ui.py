"""Force Field › Penalty Audit (Phase 3c, user decisions 2026-11-25): the analog terms of the current molecule or box,
the fit plans, and Fit Term as a cluster QM bundle (export, import, accept). MolForge never connects: the person runs
the bundle and copies it back."""
from __future__ import annotations

import json

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QFormLayout,
    QHBoxLayout,
    QLineEdit,
    QPlainTextEdit,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from molforge.core.ff import audit as A
from molforge.core.ff import fitbundle as fb
from molforge.core.remote.profile import ClusterProfile, list_profiles
from molforge.core.remote.scheduler import Resources

from .widgets.common import button, label, set_status

COLUMNS = ("Kind", "Type", "Penalty", "Uses", "Bond", "Ring", "State")


class PenaltyAuditDialog(QDialog):
    def __init__(self, parent, state, tasks):
        super().__init__(parent)
        self.state, self.tasks = state, tasks
        self.setWindowTitle("Penalty Audit")
        self.resize(900, 620)
        self.system = state.box if state.box is not None else state.molecule
        v = QVBoxLayout(self)
        what = "the box" if state.box is not None else "the molecule"
        v.addWidget(label(f"Terms of {what} that parmchk2 filled by analogy, how often each acts, and how MolForge "
                          "would replace them. Fit Term runs the QM as a cluster bundle you submit yourself.", "caption"))
        self.table = QTableWidget(0, len(COLUMNS))
        self.table.setHorizontalHeaderLabels(COLUMNS)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        v.addWidget(self.table, 2)
        row = QHBoxLayout()
        row.addWidget(label("Plan", "caption"))
        self.plan = QComboBox()
        self.plan.setAccessibleName("Fit plan")
        self.plan.currentIndexChanged.connect(self._plan_changed)
        row.addWidget(self.plan, 1)
        v.addLayout(row)
        self.details = QPlainTextEdit()
        self.details.setReadOnly(True)
        self.details.setAccessibleName("Plan details")
        v.addWidget(self.details, 1)
        form = QFormLayout()
        self.cluster = QComboBox()
        for p in list_profiles():
            self.cluster.addItem(p.alias, p.alias)
        self.account = QLineEdit()
        self.account.setPlaceholderText("required: the allocation the QM job is charged to")
        self.cores = QSpinBox()
        self.cores.setRange(1, 128)
        self.cores.setValue(16)
        for lab, w in (("Cluster", self.cluster), ("Account", self.account), ("Cores", self.cores)):
            w.setAccessibleName(lab)
            form.addRow(lab, w)
        v.addLayout(form)
        btns = QHBoxLayout()
        self.export_btn = button("Export QM Bundle…", "prominent",
                                 tooltip="Prepare the model compound here (GAFF2, RESP) and write the QM job bundle")
        self.export_btn.clicked.connect(self.export)
        self.import_btn = button("Import Results…", tooltip="Fit and check a Fit Term bundle copied back to results/")
        self.import_btn.clicked.connect(lambda _=False: self.import_results())
        self.accept_btn = button("Accept Fit", tooltip="Put the imported fit into the project's fits")
        self.accept_btn.clicked.connect(self.accept_fit)
        self.accept_btn.setEnabled(False)
        self.keep_ring = QCheckBox("Keep ring terms as checked")
        self.keep_ring.setToolTip("Also record the ring check: the ring dihedrals keep their analog values, marked "
                                  "as checked against the QM Hessian")
        self.keep_ring.setEnabled(False)
        for b in (self.export_btn, self.import_btn, self.accept_btn, self.keep_ring):
            btns.addWidget(b)
        btns.addStretch(1)
        v.addLayout(btns)
        self.status = label("", "caption")
        v.addWidget(self.status)
        self.bundle_id = ""
        self.refresh()

    def refresh(self):
        if self.system is None or "gaff_type" not in self.system.atoms:
            set_status(self.status, "warning", "Type a molecule (or build a box) with GAFF2 first.")
            self.rows, self.plans = [], []
        else:
            self.rows = A.audit(self.system)
            self.plans = A.plans(self.rows)
        self.table.setRowCount(len(self.rows))
        for i, r in enumerate(self.rows):
            for k, val in enumerate((r.kind, r.label, f"{r.penalty:.1f}" if r.penalty is not None else "",
                                     str(r.count), r.bond, "yes" if r.in_ring else "", "fitted" if r.fitted else "analog")):
                it = QTableWidgetItem(val)
                if k in (2, 3):
                    it.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                self.table.setItem(i, k, it)
        self.table.resizeColumnsToContents()
        self.plan.clear()
        for p in self.plans:
            self.plan.addItem(f"{p.id} ({p.kind})", p.id)
        self._plan_changed()

    def current_plan(self):
        pid = self.plan.currentData()
        return next((p for p in self.plans if p.id == pid), None)

    def _plan_changed(self, *_):
        p = self.current_plan()
        self.export_btn.setEnabled(p is not None and p.kind == "scan")
        if p is None:
            self.details.setPlainText("No analog term above the refit penalty." if self.rows else "")
            return
        lines = [f"{p.id}: {p.kind}", f"types: {', '.join(p.labels)}"]
        if p.carriers:
            lines.append(f"fitted: {', '.join(p.carriers)} (scanned: {p.scan_label})")
        for lb, terms in p.fixed.items():
            lines.append(f"set: {lb} = {terms}")
        if p.fixed_source:
            lines.append(f"  ({p.fixed_source})")
        lines += p.notes
        ring = [q for q in self.plans if q.kind == "hessian"]
        if ring and p.kind == "scan":
            lines.append("the same job checks the ring terms " + ", ".join(lb for q in ring for lb in q.labels)
                         + " against its Hessian")
        self.details.setPlainText("\n".join(lines))

    def export(self):
        p = self.current_plan()
        if p is None or self.state.project is None:
            set_status(self.status, "warning", "Open a project and choose a scan plan.")
            return
        if not self.account.text().strip():
            set_status(self.status, "error", "Name the allocation the QM job is charged to.")
            return
        prof = ClusterProfile.load(self.cluster.currentData())
        res = Resources(partition="", ntasks=self.cores.value(), walltime_min=60 * fb.WALL_HOURS,
                        account=self.account.text().strip())
        proj, system, plans = self.state.project, self.system, self.plans

        def work(report, cancelled):
            prep = fb.prepare(system, p, proj.path("fits", "prep", p.id.replace(" ", "_")), log=report)
            have = {row.label for row in prep.model.types["dihedral"]}
            ring = [lb for q in plans if q.kind == "hessian" for lb in q.labels
                    if lb in have or "-".join(reversed(lb.split("-"))) in have]
            return fb.export(proj, prep, prof, res, log=report, ring_labels=ring)

        def done(b):
            self.bundle_id = b["id"]
            set_status(self.status, "ok", f"Bundle {b['id']} written to {b['folder']}; projected {b['estimate']}. "
                                          "Its README.txt has the commands.")

        set_status(self.status, "info", "Preparing the model compound (GAFF2, RESP)…")
        self.tasks.start(work, f"Fit Term bundle: {p.id}", lambda m: set_status(self.status, "info", str(m)), done,
                         lambda m: set_status(self.status, "error", m.splitlines()[0]))

    def import_results(self, bundle_id: str | None = None):
        proj = self.state.project
        if proj is None:
            return
        if not bundle_id:
            ids = sorted(p.name for p in (proj.root / "bundles").glob("fit-*") if p.is_dir())
            if not ids:
                set_status(self.status, "warning", "This project has no Fit Term bundle.")
                return
            bundle_id = ids[-1]

        def work(report, cancelled):
            return fb.import_results(proj, bundle_id, log=report)

        def done(rep):
            self.bundle_id = bundle_id
            self.accept_btn.setEnabled("fits" in rep or bool(rep.get("checked")))
            self.keep_ring.setEnabled(bool(rep.get("checked")))
            self.keep_ring.setChecked(bool(rep.get("checked")) and "fits" not in rep)
            self.details.setPlainText(_report_text(rep))
            set_status(self.status, "warning" if rep["problems"] else "ok",
                       f"Imported {bundle_id}" + (f"; {len(rep['problems'])} problem(s)" if rep["problems"] else ""))

        self.tasks.start(work, f"Import {bundle_id}", lambda m: set_status(self.status, "info", str(m)), done,
                         lambda m: set_status(self.status, "error", m.splitlines()[0]))

    def accept_fit(self):
        if not self.bundle_id or self.state.project is None:
            return
        try:
            paths = fb.accept(self.state.project, self.bundle_id,
                              ring="keep" if self.keep_ring.isChecked() and self.keep_ring.isEnabled() else None)
        except fb.FitBundleError as e:
            set_status(self.status, "error", str(e))
            return
        set_status(self.status, "ok", f"Accepted {len(paths)} term(s) into structures/fits/.")
        self.accept_btn.setEnabled(False)
        self.keep_ring.setEnabled(False)


def _report_text(rep: dict) -> str:
    lines = [f"{rep['id']}: {rep['smiles']} at {rep['level']}"]
    f = rep.get("fit")
    if f:
        lines.append(f"fit RMSE {f['rmse']:.3f} kcal/mol, max error {f['max_error']:.3f}")
        from molforge.core.ff.charges import charge_set_label
        for x in rep["fits"]:
            lines.append(f"  {x['label']:14s} {x['role']:8s} " + ", ".join(f"K {k:.3f} n {n} d {d:.0f}"
                                                                        for k, n, d in x["terms"])
                         + f"  [charges {charge_set_label(x.get('charges'))}]")
        lines += [f"  {n}" for n in f["notes"]]
    h = rep.get("hessian")
    if h:
        lines.append(f"ring check: {'PASSED' if h['passed'] else 'FAILED'} (tolerances {json.dumps(h['tolerances'])})")
        for g in h["geometry"]:
            lines.append(f"  {g['what']:28s} QM {g['qm']:9.4f}  MM {g['mm']:9.4f}  {g['diff']:+.4f} "
                         f"{'ok' if g['ok'] else 'OUT'}")
        for m in h["modes"]:
            lines.append(f"  mode QM {m['qm']:7.1f}  MM {m['mm']:7.1f} (zeroed {m['mm_zero']:7.1f})  {m['diff']:+.1%} "
                         f"overlap {m['overlap_mm']:.2f}  {'ok' if m['ok'] else 'OUT'}")
    lines += [f"problem: {p}" for p in rep["problems"]]
    return "\n".join(lines)
