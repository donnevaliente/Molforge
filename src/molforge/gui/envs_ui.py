"""Cluster › LAMMPS Environments (user, 2026-11-25): the profile's LAMMPS environments, build kits, probe scripts and
probe outputs. Nothing here connects to the cluster: kits and probes are files the person runs there."""
from __future__ import annotations

import os
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QFormLayout,
    QGridLayout,
    QHBoxLayout,
    QLineEdit,
    QPlainTextEdit,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from molforge.core.remote import buildenv, envprobe
from molforge.core.remote.profile import ClusterProfile

from .widgets.common import button, label, set_status

COLUMNS = ("Name", "Kind", "LAMMPS", "Launcher", "MACE", "State")


class EnvironmentsDialog(QDialog):
    def __init__(self, parent, profile: ClusterProfile):
        super().__init__(parent)
        self.profile = profile
        self.setWindowTitle(f"LAMMPS Environments: {profile.alias}")
        self.resize(820, 520)
        v = QVBoxLayout(self)
        v.addWidget(label("Each job runs one of these. MolForge never connects to find them: a build kit or a probe "
                          "script is a file you run on the cluster, and you bring the probe's output back here.",
                          "caption"))
        self.table = QTableWidget(0, len(COLUMNS))
        self.table.setHorizontalHeaderLabels(COLUMNS)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.itemSelectionChanged.connect(self._selected)
        v.addWidget(self.table, 2)
        self.details = QPlainTextEdit()
        self.details.setReadOnly(True)
        self.details.setAccessibleName("Environment details")
        v.addWidget(self.details, 1)
        row = QHBoxLayout()
        self.kit_btn = button("New Build Kit…", "prominent",
                              tooltip="Choose a MACE route and packages; MolForge writes a conda environment file, a "
                                      "build script and a probe for you to run on the cluster")
        self.kit_btn.clicked.connect(self.new_kit)
        self.probe_btn = button("Write Probe Script…", tooltip="The read-only probe for the selected environment")
        self.probe_btn.clicked.connect(self.write_probe)
        self.import_btn = button("Import Probe Output…", tooltip="Read what the probe printed into the profile")
        self.import_btn.clicked.connect(lambda _=False: self.import_output())
        self.default_btn = button("Make Default", tooltip="Jobs that name no environment use this one")
        self.default_btn.clicked.connect(self.make_default)
        for b in (self.kit_btn, self.probe_btn, self.import_btn, self.default_btn):
            row.addWidget(b)
        row.addStretch(1)
        v.addLayout(row)
        self.status = label("", "caption")
        v.addWidget(self.status)
        self.refresh()

    # ------------------------------------------------------------------ table
    def refresh(self):
        envs = self.profile.envs()
        default = self.profile.env().name
        self.table.setRowCount(len(envs))
        for i, e in enumerate(envs):
            li = e.lammps
            vals = (e.name + (" (default)" if e.name == default else ""), e.kind, li.version or "?",
                    " ".join([li.launcher or "none", *li.launcher_args]), ", ".join(e.mace_routes) or "—",
                    "planned, not probed" if e.planned else (f"probed {e.probed[:10]}" if e.probed else "detected"))
            for k, val in enumerate(vals):
                it = QTableWidgetItem(val)
                it.setData(Qt.ItemDataRole.UserRole, e.name)
                self.table.setItem(i, k, it)
        self.table.resizeColumnsToContents()
        if envs and not self.table.selectedItems():
            self.table.selectRow(0)
        self._selected()

    def current(self):
        it = self.table.item(self.table.currentRow(), 0) if self.table.currentRow() >= 0 else None
        return self.profile.env(it.data(Qt.ItemDataRole.UserRole)) if it else None

    def _selected(self):
        e = self.current()
        self.probe_btn.setEnabled(e is not None and e.kind != "module")
        self.default_btn.setEnabled(e is not None)
        if e is None:
            self.details.setPlainText("")
            return
        li = e.lammps
        lines = [e.label(), f"Packages: {' '.join(li.packages) or 'unknown'}",
                 f"Git: {li.git or '?'}; compiler: {li.build.get('compiler', '?')}",
                 f"MPI: {e.mpi.get('impl', '?')} {e.mpi.get('library', '')}"
                 + (" (from the conda environment)" if e.mpi.get("from_conda") else ""),
                 f"CUDA architectures: {', '.join(e.cuda_arch) or '?'}; GPUs seen: {'; '.join(e.gpus_seen) or '—'}",
                 f"Setup: {'; '.join(e.setup) or '—'}" + (f"; unloads {', '.join(e.unload)}" if e.unload else ""),
                 f"Python: torch {e.python.get('torch', '—')}, mace {e.python.get('mace', '—')}",
                 f"Conda export sha256: {e.conda_export_sha256 or '—'}", *[f"Note: {n}" for n in e.notes]]
        self.details.setPlainText("\n".join(lines))

    # ------------------------------------------------------------------ actions
    def new_kit(self):
        d = BuildKitDialog(self, self.profile)
        if d.exec() == QDialog.DialogCode.Accepted and d.result_kit:
            k = d.result_kit
            self.profile = ClusterProfile.load(self.profile.alias)
            self.refresh()
            set_status(self.status, "ok", f"Kit written to {k['folder']}. Its README.txt has the commands; projected: "
                                          f"build at most {k['build_su']:.0f} SU, probe at most {k['probe_su']:.0f} SU.")
            _reveal(k["folder"])

    def write_probe(self):
        e = self.current()
        if e is None:
            return
        folder = self.profile.env_dir() / e.name
        folder.mkdir(parents=True, exist_ok=True)
        sh = folder / f"{envprobe.probe_name(e)}.sh"
        sh.write_text(envprobe.probe_script(e), encoding="utf-8", newline="\n")
        set_status(self.status, "ok", f"Probe written to {sh}. On the cluster: bash {sh.name} > "
                                      f"{envprobe.probe_name(e)}.txt 2>&1, then Import Probe Output.")
        _reveal(folder)

    def import_output(self, path: str | None = None):
        if not path:
            path, _ = QFileDialog.getOpenFileName(self, "Import Probe Output", str(self.profile.env_dir()),
                                                  "Probe output (*.txt);;All files (*)")
        if not path:
            return
        try:
            env = envprobe.import_probe(self.profile, Path(path).read_text(encoding="utf-8", errors="replace"))
        except ValueError as ex:
            set_status(self.status, "error", str(ex))
            return
        self.refresh()
        set_status(self.status, "warning" if env.notes else "ok",
                   f"{env.name}: LAMMPS {env.lammps.version or '?'}, {len(env.lammps.packages)} packages"
                   + (f"; {len(env.notes)} note(s) below" if env.notes else ""))

    def make_default(self):
        e = self.current()
        if e is None:
            return
        self.profile.set_env(e, default=True)
        self.profile.save()
        self.refresh()


class BuildKitDialog(QDialog):
    def __init__(self, parent, profile: ClusterProfile):
        super().__init__(parent)
        self.profile, self.result_kit = profile, None
        self.setWindowTitle("New Build Kit")
        f = QFormLayout(self)
        self.name = QLineEdit("mace-libtorch")
        self.route = QComboBox()
        for r, d in buildenv.ROUTES.items():
            self.route.addItem(d["title"], r)
        self.route.currentIndexChanged.connect(self._route_changed)
        self.accel = QComboBox()
        for a in buildenv.ACCELERATORS:
            self.accel.addItem({"kokkos-cuda": "KOKKOS (CUDA)", "gpu-cuda": "GPU package (CUDA)",
                                "none": "CPU only (OpenMP)"}[a], a)
        self.arch = QComboBox()
        for a in buildenv.KOKKOS_ARCH:
            self.arch.addItem(a + (" (A100)" if a == "sm_80" else ""), a)
        self.arch.setCurrentIndex(list(buildenv.KOKKOS_ARCH).index("sm_80"))
        grid = QGridLayout()
        self.pkgs = {}
        for i, p in enumerate(buildenv.EXTRA_PACKAGES):
            cb = QCheckBox(p)
            self.pkgs[p] = cb
            grid.addWidget(cb, i // 4, i % 4)
        self.prefix = QLineEdit()
        try:
            self.prefix.setPlaceholderText(f"{buildenv.default_area(profile)}/envs/<name>")
        except buildenv.BuildError as e:
            self.prefix.setPlaceholderText(str(e))
        self.account = QLineEdit()
        self.account.setPlaceholderText("required: the allocation the build and probe jobs are charged to")
        self.toolchain = QComboBox()
        self.toolchain.addItem("Cluster modules (compiler, MPI, CUDA)", "modules")
        self.toolchain.addItem("Conda only (no modules; mace-mliap)", "conda")
        self.toolchain.setToolTip("Modules: the cluster's compiler, MPI and CUDA, as the validated build used. Conda: "
                                  "everything from conda-forge, for a machine without modules (single node only)")
        self.compiler = QLineEdit()
        self.compiler.setPlaceholderText("the C/C++ compiler module, for example a gcc module")
        self.mpi = QLineEdit()
        loaded = buildenv._loaded(profile, "mpi")
        self.mpi.setPlaceholderText(f"default: {loaded} (loaded at login)" if loaded else "the MPI module")
        self.host_arch = QLineEdit()
        self.host_arch.setPlaceholderText("optional Kokkos host architecture, e.g. ICELAKE")
        for lab, w in (("Name", self.name), ("MACE route", self.route), ("Accelerator", self.accel),
                       ("CUDA architecture", self.arch), ("Toolchain", self.toolchain),
                       ("Compiler module", self.compiler), ("MPI module", self.mpi),
                       ("Host architecture", self.host_arch)):
            w.setAccessibleName(lab)
            f.addRow(lab, w)
        f.addRow("Extra packages", grid)
        f.addRow("Environment path", self.prefix)
        f.addRow("Account", self.account)
        self.status = label("", "caption")
        f.addRow(self.status)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Cancel)
        self.write_btn = bb.addButton("Write Kit", QDialogButtonBox.ButtonRole.AcceptRole)
        bb.accepted.connect(self.write)
        bb.rejected.connect(self.reject)
        f.addRow(bb)

    def _route_changed(self, *_):
        r = self.route.currentData()
        if r == "mace-mliap":
            self.accel.setCurrentIndex(buildenv.ACCELERATORS.index("kokkos-cuda"))
        if r in ("python-cpu", "fairchem"):         # CPU LAMMPS (fairchem's model runs on the GPU through torch)
            self.accel.setCurrentIndex(buildenv.ACCELERATORS.index("none"))
        names = {"mace-libtorch": "mace-libtorch", "mace-mliap": "mace-mliap", "python-cpu": "ncmc-python",
                 "fairchem": "fairchem"}
        if self.name.text() in (*names.values(), "lammps"):
            self.name.setText(names.get(r, "lammps"))

    def write(self):
        spec = buildenv.BuildSpec(self.name.text().strip(), self.route.currentData(), self.accel.currentData(),
                                  self.arch.currentData(), [p for p, cb in self.pkgs.items() if cb.isChecked()],
                                  prefix=self.prefix.text().strip(), toolchain=self.toolchain.currentData(),
                                  compiler_module=self.compiler.text().strip(), mpi_module=self.mpi.text().strip(),
                                  host_arch=self.host_arch.text().strip())
        try:
            self.result_kit = buildenv.write_kit(spec, self.profile, self.account.text().strip())
        except (buildenv.BuildError, ValueError) as e:
            set_status(self.status, "error", str(e))
            return
        self.accept()


def _reveal(folder: Path) -> None:
    if os.environ.get("QT_QPA_PLATFORM") == "offscreen":
        return
    from PySide6.QtCore import QUrl
    from PySide6.QtGui import QDesktopServices
    QDesktopServices.openUrl(QUrl.fromLocalFile(str(folder)))
