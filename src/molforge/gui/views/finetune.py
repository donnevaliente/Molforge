"""Force Field › Fine-Tune MACE Model… and Import Fine-Tuned Model… (Phase 5.4; core in
``molforge.core.potentials.finetune``)."""
from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QHeaderView,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from molforge.core.potentials import finetune as ft
from molforge.core.qm.result import QMResult

from ..widgets.common import button, label, set_status


def project_results(project) -> list[Path]:
    """The QM results kept in the project (``qm/**.json``)."""
    if project is None:
        return []
    return sorted(project.path("qm").rglob("*.json"))


class FineTuneDialog(QDialog):
    """The training data, the foundation model, the training settings and the cluster request of a fine-tune."""

    def __init__(self, project, parent=None):
        super().__init__(parent)
        from molforge.core.potentials import list_all
        from molforge.core.remote.profile import list_profiles
        self.setWindowTitle("Fine-Tune MACE Model")
        self.setMinimumSize(720, 640)
        self.project = project
        self.profiles = list_profiles()
        self.foundations = [p for p in list_all() if p.kind == "mace"]
        self.results: dict[str, QMResult] = {}
        v = QVBoxLayout(self)
        intro = label("Fine-tune a MACE foundation model on QM energies and forces of this project. MolForge refuses "
                      "mixed levels of theory and charged frames, keeps each source's frames in one split, and writes "
                      "a job bundle with one GPU job per seed.", "secondary")
        intro.setWordWrap(True)
        v.addWidget(intro)
        v.addWidget(label("Training data", "headline"))
        self.data = QListWidget()
        self.data.setAccessibleName("QM results to train on")
        self.data.setMinimumHeight(140)
        v.addWidget(self.data)
        row = QHBoxLayout()
        self.add_btn = button("Add QM Outputs…")
        self.add_btn.clicked.connect(self.add_files)
        row.addWidget(self.add_btn)
        row.addStretch(1)
        v.addLayout(row)
        self.data_msg = label("", "caption")
        self.data_msg.setWordWrap(True)
        v.addWidget(self.data_msg)
        f = QFormLayout()
        self.valid = QDoubleSpinBox()
        self.test = QDoubleSpinBox()
        for w, val in ((self.valid, 0.1), (self.test, 0.1)):
            w.setRange(0.02, 0.4)
            w.setSingleStep(0.05)
            w.setValue(val)
        self.foundation = QComboBox()
        for p in self.foundations:
            self.foundation.addItem(p.name, p.sha256)
            self.foundation.setItemData(self.foundation.count() - 1, f"{p.licence}", Qt.ItemDataRole.ToolTipRole)
        self.name = QLineEdit("finetune")
        self.seeds = QLineEdit("1, 2, 3")
        self.epochs = QSpinBox()
        self.epochs.setRange(1, 5000)
        self.epochs.setValue(200)
        self.batch = QSpinBox()
        self.batch.setRange(1, 256)
        self.batch.setValue(8)
        self.e0s = QComboBox()
        for k, t in (("estimated", "estimated from the training set (least squares)"),
                     ("foundation", "the foundation model's"), ("average", "average (not with multihead)")):
            self.e0s.addItem(t, k)
        self.multihead = QCheckBox("Multihead fine-tuning (needs the foundation's replay set on the cluster)")
        self.pt_file = QLineEdit()
        self.pt_file.setPlaceholderText("path of the replay set on the cluster")
        for lab_, w in (("Validation share", self.valid), ("Test share", self.test), ("Foundation", self.foundation),
                        ("Name", self.name), ("Seeds", self.seeds), ("Epochs", self.epochs),
                        ("Batch size", self.batch), ("E0s", self.e0s), ("", self.multihead),
                        ("Replay set", self.pt_file)):
            w.setAccessibleName(lab_ or "Multihead fine-tuning")
            f.addRow(lab_, w)
        self.who = QComboBox()
        for p in self.profiles:
            self.who.addItem(p.alias, p.alias)
        self.env = QComboBox()
        self.part = QComboBox()
        self.gpus = QSpinBox()
        self.gpus.setRange(1, 8)
        self.wall = QSpinBox()
        self.wall.setRange(10, 60 * 24 * 7)
        self.wall.setValue(720)
        self.wall.setSuffix(" min per seed")
        self.account = QLineEdit()
        self.account.setPlaceholderText("required: the allocation the jobs are charged to")
        for lab_, w in (("Cluster", self.who), ("Environment", self.env), ("Partition", self.part),
                        ("GPUs", self.gpus), ("Wall time", self.wall), ("Account", self.account)):
            w.setAccessibleName(lab_)
            f.addRow(lab_, w)
        v.addLayout(f)
        self.msg = label("", "caption")
        self.msg.setWordWrap(True)
        v.addWidget(self.msg)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.go = bb.addButton("Write Bundle", QDialogButtonBox.ButtonRole.AcceptRole)
        self.go.setProperty("variant", "prominent")
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self.who.currentIndexChanged.connect(self._fill_cluster)
        self._fill_cluster()
        for p in project_results(project):
            self.add_result(p)
        self.data.itemChanged.connect(lambda *_: self._refresh())
        for sig in (self.account.textChanged, self.seeds.textChanged, self.multihead.toggled, self.pt_file.textChanged,
                    self.e0s.currentIndexChanged, self.foundation.currentIndexChanged):
            sig.connect(lambda *_: self._refresh())
        self._refresh()

    # ---- data
    def add_result(self, path: Path):
        from molforge.core.qm.result import read
        try:
            r = QMResult.load(path) if path.suffix == ".json" else read(path)
        except Exception as e:
            set_status(self.data_msg, "warning", f"{path.name}: {e}")
            return
        key = str(path)
        self.results[key] = r
        n = sum(1 for s in r.steps if s.energy is not None and s.gradient is not None)
        it = QListWidgetItem(f"{path.relative_to(self.project.root) if self.project and path.is_relative_to(self.project.root) else path.name}"
                             f"  —  {ft.level_of(r)}, {n} frame{'s' if n != 1 else ''} with forces")
        it.setData(Qt.ItemDataRole.UserRole, key)
        it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
        it.setCheckState(Qt.CheckState.Checked if n else Qt.CheckState.Unchecked)
        self.data.addItem(it)

    def add_files(self):
        paths, _ = QFileDialog.getOpenFileNames(self, "Add QM Outputs", "", "QM output (*.out *.log *.fchk *.json *.gz)")
        for p in paths:
            self.add_result(Path(p))
        self._refresh()

    def chosen(self) -> list[QMResult]:
        out = []
        for k in range(self.data.count()):
            it = self.data.item(k)
            if it.checkState() == Qt.CheckState.Checked:
                out.append(self.results[it.data(Qt.ItemDataRole.UserRole)])
        return out

    def _fill_cluster(self, *_):
        self.env.clear()
        self.part.clear()
        self.part.addItem("Cluster default", "")
        if not self.profiles:
            return
        p = self.profiles[self.who.currentIndex()]
        self.env.addItem("Profile default", "")
        for e in p.envs():
            self.env.addItem(e.name, e.name)
        for q in p.gpu_partitions or [x["name"] for x in p.partitions]:
            self.part.addItem(q, q)

    def spec(self) -> ft.FineTuneSpec:
        return ft.FineTuneSpec(foundation=self.foundation.currentData() or "", name=self.name.text().strip() or "finetune",
                               seeds=[int(s) for s in self.seeds.text().replace(" ", "").split(",") if s],
                               max_epochs=self.epochs.value(), batch_size=self.batch.value(),
                               e0s=self.e0s.currentData(), multihead=self.multihead.isChecked(),
                               pt_train_file=self.pt_file.text().strip())

    def _refresh(self):
        import tempfile
        problem = ""
        res = self.chosen()
        if not res:
            problem = "Tick the QM results to train on (Import QM Result, or Add QM Outputs…)."
        else:
            try:
                with tempfile.TemporaryDirectory() as td:
                    ts = ft.build_training_set(res, Path(td), self.valid.value(), self.test.value())
                set_status(self.data_msg, "ok", ts.summary())
            except ft.FineTuneError as e:
                problem = str(e)
                set_status(self.data_msg, "warning", problem)
        self.pt_file.setEnabled(self.multihead.isChecked())
        try:
            sp = self.spec()
            if not sp.seeds:
                raise ft.FineTuneError("give at least one seed")
            sp.args(sp.seeds[0])
        except (ValueError, ft.FineTuneError) as e:
            problem = problem or str(e)
        if not problem and not self.foundations:
            problem = "No MACE model in the Potential Manager to start from (Force Field › Potential Manager…)."
        if not problem and not self.profiles:
            problem = "Add a cluster first (Run › Add Cluster…): a fine-tune runs on the cluster's GPUs."
        if not problem and self.profiles and self.profiles[self.who.currentIndex()].su_per_gpu_hour is None:
            problem = "The cluster profile has no SU rate per GPU hour; set it in the cluster form."
        if not problem and not self.account.text().strip():
            problem = "Name the allocation the jobs are charged to."
        set_status(self.msg, "warning" if problem else "", problem)
        self.go.setEnabled(not problem)

    def write(self, log=None) -> dict:
        """Build the training set into ``<project>/finetune/<name>/data`` and write the bundle."""
        from molforge.core.remote.scheduler import Resources
        sp = self.spec()
        ts = ft.build_training_set(self.chosen(), self.project.path("finetune", sp.name, "data"), self.valid.value(),
                                   self.test.value())
        return ft.export_bundle(self.project, ts, sp, self.profiles[self.who.currentIndex()],
                                Resources(partition=self.part.currentData() or "", gpus=self.gpus.value(),
                                          walltime_min=self.wall.value(), account=self.account.text().strip()),
                                env=self.env.currentData() or "", log=log)


class FineTuneImportDialog(QDialog):
    """A fine-tune bundle read back: per seed, the model and its test errors, logged and recomputed here."""

    def __init__(self, out: dict, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Fine-Tuned Models")
        self.setMinimumSize(760, 300)
        v = QVBoxLayout(self)
        v.addWidget(label(f"{out['id']}: each model is in the Potential Manager. Test errors as MACE logged them, and "
                          "recomputed here on the same test set (float64).", "secondary"))
        t = QTableWidget(len(out["seeds"]), 6)
        t.setHorizontalHeaderLabels(["Seed", "E logged", "E here", "F logged", "F here", "Agree"])
        t.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        t.verticalHeader().setVisible(False)
        for k, s in enumerate(out["seeds"]):
            lg = next(iter((s.get("logged") or {}).values()), {})
            h = s.get("here") or {}
            vals = [str(s["seed"]), f"{lg.get('rmse_e_mev_atom', '—')}", f"{h.get('rmse_e_mev_atom', float('nan')):.2f}",
                    f"{lg.get('rmse_f_mev_a', '—')}", f"{h.get('rmse_f_mev_a', float('nan')):.2f}",
                    ("yes" if ft.agree(s.get("logged"), h) else "NO") if h else s.get("problem", "—")]
            for c, x in enumerate(vals):
                it = QTableWidgetItem(x)
                it.setFlags(it.flags() & ~Qt.ItemFlag.ItemIsEditable)
                t.setItem(k, c, it)
        t.setAccessibleName("Fine-tuned models")
        self.table = t
        v.addWidget(t)
        v.addWidget(label("E: RMSE of the energy per atom (meV/atom); F: RMSE of the forces (meV/Å).", "caption"))
        for p in out.get("problems", []):
            v.addWidget(label(p, "caption", status="warning"))
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
