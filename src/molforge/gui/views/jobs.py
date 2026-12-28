"""Jobs module: run on this PC or submit to a cluster; live thermo; job history (ADR-0007/0009/0010).

Local runs stream LAMMPS output directly. Cluster jobs (SLURM/PBS) are staged and hashed locally,
uploaded, submitted, then followed by polling the scheduler and tailing ``log.lammps`` over the one
SSH connection; finished jobs are fetched into ``results/<job id>/`` and opened in Analyze.
Reopening a project asks each cluster's scheduler about unfinished jobs (never marks them
interrupted).
"""
from __future__ import annotations

import json

import pyqtgraph as pg
from PySide6.QtCore import Qt, QTimer, QUrl, Signal
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QButtonGroup,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLineEdit,
    QMessageBox,
    QPlainTextEdit,
    QRadioButton,
    QSpinBox,
    QSplitter,
    QStackedWidget,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from molforge.core import workflow as wf
from molforge.core.remote import bundle as rbundle
from molforge.core.remote import jobs as rjobs
from molforge.core.remote.profile import ClusterProfile, list_profiles
from molforge.core.remote.scheduler import FINAL, Resources

from ..widgets.common import OKABE_ITO, button, card, label, set_status, themed_plot

POLL_S = 30


class JobsView(QWidget):
    title = "Jobs"
    status = Signal(str)
    job_finished = Signal(object)
    thermo = Signal(float, float)        # (time ps, T) for the path strip's live marker
    add_cluster_requested = Signal()
    primary_changed = Signal()
    cloned = Signal(str)                    # name of the new protocol file
    terminal_requested = Signal(object, str)   # (ClusterProfile, remote folder)
    qm_fetched = Signal(object, str)        # (job row, results folder) of a QM job: the Force Field page finishes it

    def __init__(self, state, tasks, theme):
        super().__init__()
        self.state, self.tasks, self.theme = state, tasks, theme
        self.task = None
        self.tails: dict[str, rjobs.LogTail] = {}
        self._series: dict[str, tuple[list, list, list]] = {}
        self._polling = False
        self._checked: set[str] = set()      # cluster jobs confirmed with the scheduler this session
        from ..remote_ui import GuiPrompter
        self.prompter = GuiPrompter(self)    # created HERE, on the UI thread; workers only call it
        root = QHBoxLayout(self)
        root.setContentsMargins(16, 12, 16, 12)
        split = QSplitter(Qt.Orientation.Horizontal)
        root.addWidget(split)
        centre = QWidget()
        cv = QVBoxLayout(centre)
        cv.setContentsMargins(0, 0, 8, 0)
        plots = QHBoxLayout()
        self.t_plot = themed_plot(theme, "temperature (K)")
        self.d_plot = themed_plot(theme, "density (g/cm³)")
        self.t_curve = self.t_plot.plot([], [], pen=pg.mkPen(OKABE_ITO[3], width=1.5))
        self.d_curve = self.d_plot.plot([], [], pen=pg.mkPen(OKABE_ITO[0], width=1.5))
        plots.addWidget(self.t_plot)
        plots.addWidget(self.d_plot)
        cv.addLayout(plots, 2)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setFont(theme.mono_font())
        self.log.setMaximumBlockCount(4000)
        self.log.setAccessibleName("LAMMPS output")
        cv.addWidget(label("LAMMPS output", "headline"))
        cv.addWidget(self.log, 1)
        lower = QSplitter(Qt.Orientation.Horizontal)
        hist = QWidget()
        hv = QVBoxLayout(hist)
        hv.setContentsMargins(0, 0, 0, 0)
        head = QHBoxLayout()
        head.addWidget(label("Job history", "headline"))
        head.addStretch(1)
        self.refresh_btn = button("Refresh Cluster Jobs", tooltip="Ask each cluster's scheduler about unfinished jobs")
        self.refresh_btn.clicked.connect(lambda: self.check_cluster_jobs(reason="Refreshing your cluster jobs."))
        self.submit_bundle_btn = button("Submit Bundle", tooltip="Sign in to the cluster, upload the selected exported "
                                        "bundle to its run folder and run its submit.sh, as its README.txt says. A "
                                        "bundle already submitted is recorded, not submitted again.")
        self.submit_bundle_btn.clicked.connect(lambda _=False: self.submit_selected_bundle())
        self.submit_bundle_btn.setEnabled(False)
        self.fetch_btn = button("Fetch Results", tooltip="Sign in to the cluster, download the selected job's folder "
                                                         "and import it")
        self.fetch_btn.clicked.connect(self.fetch_selected)
        self.fetch_all_btn = button("Fetch Finished Jobs", tooltip="Sign in to the cluster and download and import "
                                                                   "every job bundle whose run has ended")
        self.fetch_all_btn.clicked.connect(self.fetch_finished)
        self.fetch_all_btn.setEnabled(False)          # until a project with unfinished job bundles is open
        self.check_bundles_btn = button("Check Bundle Jobs", tooltip="Sign in to the cluster and ask about every job "
                                        "bundle not yet fetched, whether MolForge or you submitted it: not uploaded, "
                                        "pending, running, or ended and ready to fetch")
        self.check_bundles_btn.clicked.connect(self.check_bundles)
        self.check_bundles_btn.setEnabled(False)
        self.import_btn = button("Import Results", tooltip="Load a job folder you copied back from the cluster "
                                                           "yourself. MolForge does not connect.")
        self.import_btn.clicked.connect(self.import_selected)
        self.adopt_btn = button("Use Final Configuration", tooltip="Make the selected finished job's final "
                                "configuration (final.data) the project's box: positions and cell change, types, "
                                "charges and bonds do not. Use it after equilibrating a melt or a glass, before a "
                                "property protocol.")
        self.adopt_btn.clicked.connect(self.adopt_selected)
        self.adopt_btn.setEnabled(False)
        head.addWidget(self.refresh_btn)
        head.addWidget(self.submit_bundle_btn)
        head.addWidget(self.fetch_btn)
        head.addWidget(self.check_bundles_btn)
        head.addWidget(self.fetch_all_btn)
        head.addWidget(self.import_btn)
        head.addWidget(self.adopt_btn)
        hv.addLayout(head)
        self.table = QTableWidget(0, 7)
        self.table.setHorizontalHeaderLabels(["Job", "Status", "Name", "Where", "Input hash", "Final density (g/cm³)",
                                              "Wall (s)"])
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QTableWidget.SelectionMode.SingleSelection)
        self.table.itemSelectionChanged.connect(self._selection_changed)
        hv.addWidget(self.table)
        lower.addWidget(hist)
        from ..remote_files import RemoteFilesPanel
        self.files = RemoteFilesPanel(state, tasks, theme, self._session)
        self.files.terminal_requested.connect(self.terminal_requested)
        self.files.clone_requested.connect(self.clone_job)
        lower.addWidget(self.files)
        lower.setSizes([560, 440])
        lower.setMaximumHeight(300)
        cv.addWidget(lower)
        split.addWidget(centre)

        # ---- inspector
        self.inspector = insp = QWidget()
        insp.setObjectName("JobsInspector")
        insp.setMinimumWidth(270)
        insp.setMaximumWidth(420)
        iv = QVBoxLayout(insp)
        iv.setContentsMargins(8, 0, 0, 0)
        c, v = card("Run On")
        self.target = QComboBox()
        self.target.setAccessibleName("Run on")
        self.target.activated.connect(self._target_activated)
        v.addWidget(self.target)
        self.target_stack = QStackedWidget()
        # local options
        lw = QWidget()
        lv = QVBoxLayout(lw)
        lv.setContentsMargins(0, 0, 0, 0)
        row = QHBoxLayout()
        self.accel = {}
        grp = QButtonGroup(self)
        for k, txt in (("gpu", "GPU"), ("omp", "CPU (OpenMP)"), ("cpu", "Serial")):
            rb = QRadioButton(txt)
            grp.addButton(rb)
            row.addWidget(rb)
            self.accel[k] = rb
        self.accel["gpu"].setChecked(True)
        lv.addLayout(row)
        tr = QHBoxLayout()
        tr.addWidget(label("Threads"))
        self.threads = QSpinBox()
        self.threads.setRange(1, 64)
        self.threads.setValue(4)
        tr.addWidget(self.threads)
        tr.addStretch(1)
        lv.addLayout(tr)
        rr = QHBoxLayout()
        rr.addWidget(label("Replicas"))
        self.replicas = QSpinBox()
        self.replicas.setRange(1, 10)
        self.replicas.setValue(1)
        self.replicas.setAccessibleName("Replicas")
        self.replicas.setToolTip("Independent runs with different velocity seeds. Property protocols (density, Tg, "
                                 "modulus) default to 3 and report mean ± standard error.")
        rr.addWidget(self.replicas)
        rr.addStretch(1)
        self._replicas_row = rr
        self.caps = label("GPU: LAMMPS GPU package (OpenCL, mixed precision) via -sf hybrid gpu omp", "caption")
        lv.addWidget(self.caps)
        self.target_stack.addWidget(lw)
        # cluster options
        cw = QWidget()
        cf = QFormLayout(cw)
        cf.setContentsMargins(0, 0, 0, 0)
        self.partition = QComboBox()
        self.partition.currentIndexChanged.connect(self._partition_changed)
        self.nodes = QSpinBox()
        self.nodes.setRange(1, 512)
        self.ntasks = QSpinBox()
        self.ntasks.setRange(1, 65536)
        self.cpus = QSpinBox()
        self.cpus.setRange(1, 256)
        self.gpus = QSpinBox()
        self.gpus.setRange(0, 16)
        self.walltime = QSpinBox()
        self.walltime.setRange(1, 60 * 24 * 14)
        self.walltime.setValue(60)
        self.walltime.setSuffix(" min")
        self.account = QLineEdit()
        self.account.setPlaceholderText("required: the allocation to charge")
        self.account.setToolTip("The allocation (Slurm account, PBS project) the job is charged to. Every job script "
                                "MolForge writes names it, for a bundle you submit yourself too.")
        self.lammps_env = QComboBox()
        self.lammps_env.setToolTip("The cluster LAMMPS this job uses: the module build, or a conda environment or "
                                   "custom binary added with a probe (Cluster › LAMMPS Environments). Its packages "
                                   "and styles are what the job is checked against.")
        self.lammps_env.currentIndexChanged.connect(self._env_changed)
        for lab_, w in (("LAMMPS", self.lammps_env), ("Partition", self.partition), ("Nodes", self.nodes),
                        ("MPI tasks", self.ntasks), ("CPUs per task", self.cpus), ("GPUs", self.gpus),
                        ("Wall time", self.walltime), ("Account", self.account)):
            w.setAccessibleName(lab_)
            cf.addRow(lab_, w)
        self.cluster_caps = label("", "caption")
        self.cluster_caps.setWordWrap(True)
        cf.addRow(self.cluster_caps)
        self.bundle_btn = button("Export Job Bundle", tooltip="Write the job as a folder you upload and submit "
                                                              "yourself: inputs, job script, submit.sh and a "
                                                              "README with the exact commands. No connection is made.")
        self.bundle_btn.clicked.connect(self.export_bundle)
        cf.addRow(self.bundle_btn)
        self.target_stack.addWidget(cw)
        self.target_stack.currentChanged.connect(self._fit_stack)   # This PC's few options leave no gap below them
        self._fit_stack(0)
        v.addWidget(self.target_stack)
        v.addLayout(self._replicas_row)
        self.own_networks = QCheckBox("Each replica builds its own network")
        self.own_networks.setChecked(True)
        self.own_networks.setToolTip("For a crosslinked network, replicas after the first pack and cure their own "
                                     "network (fix bond/react) before the protocol, so the error bar includes the "
                                     "spread between networks, which is larger than the spread between velocity "
                                     "seeds. Off: every replica runs on the network already built.")
        self.own_networks.setVisible(False)
        v.addWidget(self.own_networks)
        self.replicas_note = label("", "caption")
        self.replicas_note.setWordWrap(True)
        v.addWidget(self.replicas_note)
        self.cancel_btn = button("Cancel Job", "destructive")
        self.cancel_btn.setEnabled(False)
        self.cancel_btn.clicked.connect(self.cancel)
        v.addWidget(self.cancel_btn)
        self.run_status = label("Create and validate a protocol, then run it here or on a cluster.", "secondary")
        self.run_status.setWordWrap(True)
        v.addWidget(self.run_status)
        iv.addWidget(c)
        iv.addStretch(1)
        split.addWidget(insp)
        split.setSizes([900, 300])
        self.poll_timer = QTimer(self)
        self.poll_timer.setInterval(POLL_S * 1000)
        self.poll_timer.timeout.connect(lambda: self.check_cluster_jobs(only_connected=True))
        self.poll_timer.start()
        state.project_changed.connect(self.refresh_table)
        state.project_changed.connect(self._reset_live)
        state.files_changed.connect(self._default_replicas)
        self.reload_targets()
        self._selection_changed()        # Fetch/Import Results start disabled: no cluster job is selected yet

    def _fit_stack(self, i: int):
        """The Run On card takes the height of the page shown, not of the tallest (the cluster request)."""
        from PySide6.QtWidgets import QSizePolicy
        for k in range(self.target_stack.count()):
            pol = QSizePolicy.Policy.Preferred if k == i else QSizePolicy.Policy.Ignored
            self.target_stack.widget(k).setSizePolicy(pol, pol)
        self.target_stack.adjustSize()

    # ---- targets
    def reload_targets(self, select: str | None = None):
        cur = select or self.target.currentData()
        self.target.blockSignals(True)
        self.target.clear()
        self.target.addItem("This PC", None)
        for p in list_profiles():
            self.target.addItem(f"{p.alias} ({p.scheduler.upper()})", p.alias)
        self.target.addItem("Add Cluster…", "__add__")
        idx = self.target.findData(cur)
        self.target.setCurrentIndex(idx if idx >= 0 else 0)
        self.target.blockSignals(False)
        self._target_activated(self.target.currentIndex())

    def _target_activated(self, i):
        alias = self.target.itemData(i)
        if alias == "__add__":
            self.target.setCurrentIndex(0)
            self.add_cluster_requested.emit()
            return
        self.target_stack.setCurrentIndex(0 if alias is None else 1)
        if alias:
            p = ClusterProfile.load(alias)
            self.partition.blockSignals(True)
            self.partition.clear()
            for part in p.partitions:
                self.partition.addItem(part["name"] + (" (GPU)" if part.get("gpus_per_node") else ""), part["name"])
            if not p.partitions:
                self.partition.addItem("(scheduler default)", "")
            self.partition.blockSignals(False)
            self._partition_changed()
            self.lammps_env.blockSignals(True)
            self.lammps_env.clear()
            for e in p.envs():
                self.lammps_env.addItem(e.name + (" (default)" if e.name == p.env().name else "")
                                        + (" (not probed)" if e.planned else ""), e.name)
            self.lammps_env.setCurrentIndex(max(0, self.lammps_env.findData(p.env().name)))
            self.lammps_env.blockSignals(False)
            self._env_changed()
        self.primary_changed.emit()

    def _env_changed(self, *_):
        alias = self.target.currentData()
        if not alias:
            return
        p = ClusterProfile.load(alias)
        try:
            e = p.env(self.lammps_env.currentData() or "")
        except KeyError:
            return
        li = e.lammps
        where = {"module": f"{li.exe}{', ' + li.module_lines[0] if li.module_lines else ''}",
                 "conda": f"conda {e.conda_prefix}", "custom": li.exe}[e.kind]
        self.cluster_caps.setText(f"{p.user}@{p.host} · LAMMPS {li.version or '?'} ({where}) · "
                                  f"accelerators {', '.join(li.accelerators) or '—'}"
                                  + (f" · MACE: {', '.join(e.mace_routes)}" if e.mace_routes else "")
                                  + f" · work folder {p.workdir}")

    def _partition_changed(self, *_):
        alias = self.target.currentData()
        if not alias:
            return
        p = ClusterProfile.load(alias)
        part = next((x for x in p.partitions if x["name"] == self.partition.currentData()), None)
        if part:
            self.gpus.setMaximum(max(0, part.get("gpus_per_node") or 0) or 16)
            if part.get("gpus_per_node") and self.gpus.value() == 0:
                self.gpus.setValue(1)
            if not part.get("gpus_per_node"):
                self.gpus.setValue(0)
            if part.get("timelimit_min"):
                self.walltime.setMaximum(part["timelimit_min"])

    def _profile(self) -> ClusterProfile | None:
        a = self.target.currentData()
        return ClusterProfile.load(a) if a and a != "__add__" else None

    # ---- primary action
    @property
    def primary_text(self) -> str:
        a = self.target.currentData() if hasattr(self, "target") else None
        return f"Submit to {a}" if a and a != "__add__" else "Run Locally"

    def primary_enabled(self) -> bool:
        return self.state.files is not None and self.task is None

    def primary(self):
        if self._profile() is not None:
            self.submit()
        else:
            self.run_local()

    def _reset_plots(self):
        self.log.clear()
        self.t_curve.setData([], [])
        self.d_curve.setData([], [])

    def _thermo_row(self, cols, row, ts, Ts, ds):
        cols = [c.lower() for c in cols]
        if "time" in cols and "temp" in cols:
            t = row[cols.index("time")] / 1000.0
            ts.append(t)
            Ts.append(row[cols.index("temp")])
            self.t_curve.setData(ts, Ts)
            self.thermo.emit(t, Ts[-1])
            if "density" in cols:
                ds.append(row[cols.index("density")])
                self.d_curve.setData(ts[-len(ds):], ds)

    def _default_replicas(self):
        """Property protocols (density, Tg, modulus) default to 3 replicas (decision 2026-11-16)."""
        f = self.state.files
        if f is None or not f.protocol.exists():
            self.replicas_note.setText("")
            return
        text = f.protocol.read_text(encoding="utf-8")
        prop = wf.property_of(text)
        box = self.state.box
        self.own_networks.setVisible(bool(prop and box is not None and (box.meta.get("crosslink") or {}).get("rebuild")))
        self.replicas.setValue(wf.default_replicas(text))
        self.replicas_note.setText(f"This protocol measures {prop}: {self.replicas.value()} replicas with different "
                                   "velocity seeds, reported as mean ± standard error." if prop else
                                   "Not a property protocol: one run.")

    def run_local(self):
        files, proj = self.state.files, self.state.project
        if not files or self.task is not None:
            return
        accel = next(k for k, rb in self.accel.items() if rb.isChecked())
        threads = self.threads.value()
        n = self.replicas.value()
        own = self.own_networks.isVisible() and self.own_networks.isChecked()
        try:
            wf.check_local_route(files)              # MACE on a LAMMPS without a MACE route: say so, stage nothing
        except wf.NoLocalRoute as e:
            set_status(self.run_status, "error", str(e))
            return
        if n > 1:
            try:
                wf.check_property_charges(files, proj)
            except wf.PreviewChargesError as e:
                set_status(self.run_status, "error", str(e))
                return
        series = {"ts": [], "Ts": [], "ds": []}
        self._reset_plots()

        def work(report, cancelled):
            kw = dict(accel=accel, threads=threads, log=lambda m: report(("msg", m)),
                      on_thermo=lambda blk, row: blk.kind == "md" and report(("thermo", blk.columns, row)),
                      on_line=lambda ln: report(("line", ln)), cancel=cancelled)
            if n > 1:
                summ = wf.run_replicas(proj, files, n=n, on_replica=lambda k, m: report(("replica", k, m)),
                                       rebuild_network=own, **kw)
                last = proj.group(summ["group_id"])["jobs"][-1]
                return ("group", summ, last)
            return wf.run_local(proj, files, **kw)

        def partial(msg):
            if msg[0] == "line":
                self.log.appendPlainText(msg[1])
            elif msg[0] == "msg":
                set_status(self.run_status, "info", msg[1])
            elif msg[0] == "thermo":
                self._thermo_row(msg[1], msg[2], series["ts"], series["Ts"], series["ds"])
            elif msg[0] == "replica":
                series.update(ts=[], Ts=[], ds=[])
                self._reset_plots()
                self.log.appendPlainText(f"--- replica {msg[1] + 1} of {msg[2]} ---")

        def done(res):
            if res[0] == "group":
                _, summ, last = res
                self.task = None
                self.cancel_btn.setEnabled(False)
                self.state.job_dir = proj.job_dir(last)
                self.state.job_changed.emit()
                self.refresh_table()
                ok = summ.get("n_completed") == summ.get("n_planned")
                set_status(self.run_status, "ok" if ok else "warning",
                           (f"Density {summ['text']}" if "text" in summ else "No replica completed")
                           + ("" if ok else f" · {summ.get('n_completed', 0)} of {summ['n_planned']} completed"))
                self.job_finished.emit(last)
                self.status.emit("Replicas finished")
                return
            job, r, v = res
            self.task = None
            self.cancel_btn.setEnabled(False)
            self.state.job, self.state.job_dir = job, job.dir
            self.state.job_changed.emit()
            self.refresh_table()
            if r is None:
                set_status(self.run_status, "error", "Validation failed: " + "; ".join(v.errors[:3]))
            else:
                ok = r.returncode == 0 and not r.errors and not r.cancelled
                set_status(self.run_status, "ok" if ok else ("warning" if r.cancelled else "error"),
                           ("Done" if ok else ("Cancelled" if r.cancelled else "Failed")) + f" in {r.wall_s:.1f} s · job {job.id}")
                self.job_finished.emit(job)
            self.status.emit("Job finished")

        def failed(m):
            self.task = None
            self.cancel_btn.setEnabled(False)
            set_status(self.run_status, "error", m.splitlines()[0])

        self.task = self.tasks.start(work, f"Local LAMMPS run ({accel.upper()})", partial, done, failed)
        self.cancel_btn.setEnabled(True)
        set_status(self.run_status, "info", f"Starting LAMMPS ({accel.upper()}, {threads} threads)…")

    # ---- cluster
    def _session(self, p: ClusterProfile, why: str):
        from ..remote_ui import shared_session
        return shared_session(p, self.prompter, why)

    def _resources(self) -> Resources:
        return Resources(partition=self.partition.currentData() or "", nodes=self.nodes.value(),
                         ntasks=self.ntasks.value(), cpus_per_task=self.cpus.value(), gpus=self.gpus.value(),
                         walltime_min=self.walltime.value(), account=self.account.text().strip(),
                         env=self.lammps_env.currentData() or "")

    def _account_missing(self) -> bool:
        """True (with the reason shown) when no account is named: every cluster job names its allocation, a bundle
        the user submits included (user 2026-12-06)."""
        if self.account.text().strip():
            return False
        set_status(self.run_status, "error", "Name the allocation to charge in Account: every job script MolForge "
                                             "writes names it.")
        self.account.setFocus()
        return True

    def submit(self):
        files, proj, p = self.state.files, self.state.project, self._profile()
        if not files or p is None or self.task is not None or self._account_missing():
            return
        if _fairchem_potential(files) is not None:
            set_status(self.run_status, "error", "A fairchem model (UMA) runs as lmp_fc stages from a bundle: use "
                                                 "Export Bundle, then submit it (molforge submit-bundle).")
            return
        res = self._resources()
        name = files.protocol.name.split(".", 1)[-1]
        n = self.replicas.value()
        own = self.own_networks.isVisible() and self.own_networks.isChecked()
        self._reset_plots()

        def work(report, cancelled):
            s = self._session(p, f"MolForge is submitting '{name}' to {p.alias}.")
            return rjobs.submit_files(proj, files, p, s, res, name, replicas=n, log=report, rebuild_network=own)

        def done(jobs_):
            self.task = None
            job = jobs_[-1]
            ids = ", ".join(j.id for j in jobs_)
            set_status(self.run_status, "ok", f"Submitted to {p.alias} · job{'s' if len(jobs_) > 1 else ''} {ids}. "
                                              f"MolForge checks {'them' if len(jobs_) > 1 else 'it'} every "
                                              f"{POLL_S} s while this window is open.")
            self.refresh_table()
            self.status.emit(f"Submitted job {job.id} to {p.alias}")
            QTimer.singleShot(1000, lambda: self.check_cluster_jobs(only_connected=True))

        def failed(m):
            self.task = None
            set_status(self.run_status, "error", m.splitlines()[0])

        set_status(self.run_status, "info", f"Submitting to {p.alias}…")
        self.task = self.tasks.start(work, f"Submit to {p.alias}", lambda m: set_status(self.run_status, "info", str(m)),
                                     done, failed)

    def export_bundle(self):
        """The job as a folder the user uploads and submits themself; MolForge opens no connection."""
        files, proj, p = self.state.files, self.state.project, self._profile()
        if not files or p is None or self.task is not None or self._account_missing():
            return
        res, n = self._resources(), self.replicas.value()
        own = self.own_networks.isVisible() and self.own_networks.isChecked()
        name = files.protocol.name.split(".", 1)[-1]
        try:
            pot = _fairchem_potential(files)
        except ValueError as e:
            set_status(self.run_status, "error", str(e))
            return
        fc = None
        if pot is not None:
            if res.gpus < 1:
                set_status(self.run_status, "error", "A fairchem model (UMA) runs on a GPU: set GPUs to 1.")
                return
            fc = FairchemOptionsDialog.ask(self, pot)
            if fc is None:
                return

        def done(out):
            self.refresh_table()
            ids = ", ".join(b.job.id for b in out)
            set_status(self.run_status, "ok",
                       f"Job bundle{'s' if len(out) > 1 else ''} written to bundles/ ({ids}). Follow README.txt in "
                       "the folder: upload, submit, copy the results back, then Import Results.")
            self.status.emit(f"Exported job bundle {ids}")
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(out[0].folder if len(out) == 1 else out[0].folder.parent)))

        self.tasks.start(lambda report, cancelled: rbundle.export_files(proj, files, p, res, name, replicas=n, log=report,
                                                                          rebuild_network=own, fairchem=fc),
                         f"Export bundle {name}", None, done,
                         lambda m: set_status(self.run_status, "error", m.splitlines()[0]))

    def import_selected(self):
        """Load results/<job id>/ that the user copied back (or a folder they choose). No connection."""
        row, proj = self._selected_row(), self.state.project
        if not row or not row.get("profile"):
            return
        source = None
        if not proj.path("results", row["id"]).is_dir():
            d = QFileDialog.getExistingDirectory(self, f"Folder copied back from the cluster for job {row['id']}",
                                                 str(proj.root))
            if not d:
                return
            source = d

        cure = proj.path("system", "cure_jobs", row["id"], "recipe.json").exists()

        def work(report, cancelled):
            if not cure:
                return rbundle.import_results(proj, row["id"], source, log=report)
            from molforge.core.protocol import networks
            out = networks.import_cure(proj, row["id"], source, log=report)     # a replica's network is stored
            if "cure" in out:
                prep, res = out.pop("cure")
                out["network"] = (res, prep.ff.retype(res.system))
            return out

        self.tasks.start(work, f"Import {row['id']}", None, lambda out: self._imported(row, out),
                         lambda m: set_status(self.run_status, "error", m.splitlines()[-1]))

    def _imported(self, row: dict, out: dict, verb: str = "Imported", again: str = "copy it again when it has"):
        """Show an imported job (Import Results, or Fetch Results on a bundle job)."""
        self.state.job_dir = out["dest"]
        self.state.job_changed.emit()
        self.refresh_table()
        if "network" in out:
            from .network import adopt_network
            res, typing = out["network"]
            adopt_network(self.state, res, typing, 0.0)
            self.status.emit(f"{row['id']}: cured network imported, conversion {res.conversion:.0%}")
        if out.get("replica_network"):
            self.status.emit(f"{row['id']}: stored as the network of replica {out['replica_network']} "
                             "(Protocol, Replica networks)")
        bad = [m for sev, m in out["checks"] if sev == "error"] + \
              ([out["info"]["lammps_error"]] if out["info"].get("lammps_error") else [])
        kind = "ok" if out["status"] == "completed" and not bad else "warning" if out["status"] == "running" \
            else "error"
        text = f"{verb} job {row['id']}: {out['status']}."
        if out["status"] == "running":
            text += f" The job had not ended when the folder was copied; {again}."
        set_status(self.run_status, kind, " ".join([text, *bad]))
        for sev, m in out["checks"]:
            self.status.emit(f"{row['id']} {sev}: {m}")
        if out["status"] == "completed":
            self.job_finished.emit(None)

    def _fetch_bundle_work(self, p: ClusterProfile, job_id: str):
        """A task that copies one bundle job from the cluster and imports it (the person pressed Fetch)."""
        proj = self.state.project

        def work(report, cancelled):
            s = self._session(p, f"MolForge is copying job {job_id} from {p.alias}.")
            last = [0.0]

            def progress(done, total, name):
                if done - last[0] >= 4e6 or done == total:
                    last[0] = done
                    report(f"{job_id}: {done / 1e6:.0f} of {total / 1e6:.0f} MB ({name})")
            out = rbundle.fetch_bundle(proj, s, job_id, progress=progress, cancelled=cancelled, log=report)
            if "cure" in out:
                prep, res = out.pop("cure")
                out["network"] = (res, prep.ff.retype(res.system))
            return out
        return work

    def fetch_finished(self):
        """Copy and import every bundle job of the project whose run has ended (the person asked: signs in)."""
        proj = self.state.project
        if proj is None or not rbundle.unfinished_bundles(proj):
            return

        def work(report, cancelled):
            sessions = {}

            def session_for(alias):
                if alias not in sessions:
                    sessions[alias] = self._session(ClusterProfile.load(alias),
                                                    f"MolForge is copying your finished jobs from {alias}.")
                return sessions[alias]
            items = rbundle.fetch_finished(proj, session_for, cancelled=cancelled, log=report)
            for it in items:                       # the network of a cure is adopted only from the job's own Fetch
                (it.get("result") or {}).pop("cure", None)
            return items

        def done(items):
            self.refresh_table()
            got = [i for i in items if i.get("result")]
            waiting = [i for i in items if i["outcome"] == "running"]
            other = [i for i in items if not i.get("result") and i["outcome"] != "running"]
            if got:
                self.state.job_dir = got[-1]["result"]["dest"]
                self.state.job_changed.emit()
            parts = [f"Fetched {len(got)} finished job{'s' if len(got) != 1 else ''}"
                     + (f" ({', '.join(i['job'] for i in got)})" if got else "") + "."]
            if waiting:
                parts.append(f"{len(waiting)} still running.")
            parts += [f"{i['job']}: {i['outcome']}" + (f" ({i['detail']})" if i.get("detail") else "") + "."
                      for i in other]
            bad = other or any(i["outcome"] != "completed" for i in got)
            set_status(self.run_status, "warning" if bad else "ok", " ".join(parts))
            if any(i["outcome"] == "completed" for i in got):
                self.job_finished.emit(None)

        self.tasks.start(work, "Fetch finished jobs", None, done,
                         lambda m: set_status(self.run_status, "error", m.splitlines()[-1]))

    def check_bundles(self):
        """Ask the cluster about every bundle job not yet fetched (the person asked: signs in), including bundles
        submitted by hand: their job number is read from the .molforge_jobid submit.sh left (user 2026-12-13)."""
        proj = self.state.project
        if proj is None or not rbundle.unfinished_bundles(proj):
            return

        def work(report, cancelled):
            sessions = {}

            def session_for(alias):
                if alias not in sessions:
                    sessions[alias] = self._session(ClusterProfile.load(alias),
                                                    f"MolForge is checking your job bundles on {alias}.")
                return sessions[alias]
            return rbundle.check_bundles(proj, session_for, log=report)

        def done(items):
            self.refresh_table()
            counts: dict[str, int] = {}
            for i in items:
                key = "ready to fetch" if i["outcome"].endswith("ready to fetch") else i["outcome"]
                counts[key] = counts.get(key, 0) + 1
            text = "Bundle jobs: " + ", ".join(f"{n} {k}" for k, n in counts.items()) + "."
            if counts.get("ready to fetch"):
                text += " Fetch Finished Jobs brings the ended ones back."
            set_status(self.run_status, "warning" if counts.get("error") else "ok", text)

        self.tasks.start(work, "Check bundle jobs", None, done,
                         lambda m: set_status(self.run_status, "error", m.splitlines()[-1]))

    def adopt_selected(self):
        """The selected finished job's final configuration becomes the project's box (``workflow.adopt_final``)."""
        from molforge.core import session
        proj, row = self.state.project, self._selected_row()
        if proj is None or row is None:
            return
        self.state.flush()
        try:
            out = wf.adopt_final(proj, row["id"])
        except wf.AdoptError as e:
            set_status(self.run_status, "error", str(e))
            return
        st = session.load(proj)
        self.state.box, self.state.box_info = st.box, st.box_info
        self.state.box_changed.emit()
        self.state.files_changed.emit()
        set_status(self.run_status, "ok", f"The box is now job {row['id']}'s final configuration (density "
                                          f"{out['density']:.4f} g/cm³). Property protocols start from it.")

    def clone_job(self, job_id: str):
        """Copy a job's hash-locked inputs into the project as a new, editable protocol."""
        from molforge.core.protocol.script import Protocol
        proj = self.state.project
        if proj is None:
            return
        try:
            new = wf.clone_job(proj, job_id)
        except (KeyError, FileNotFoundError) as e:
            set_status(self.run_status, "error", str(e))
            return
        ctx = self.state.protocol.ctx if self.state.protocol is not None else {}
        self.state.protocol = Protocol.from_script(new.protocol.read_text(encoding="utf-8"), ctx)
        self.state.files = new
        self.state.files_changed.emit()
        self.state.protocol_changed.emit()
        set_status(self.run_status, "ok", f"Job {job_id} copied to protocol/{new.protocol.name}. Edit it on the "
                                          "Protocol page, then run or export it as a new job.")
        self.cloned.emit(new.protocol.name)

    def check_cluster_jobs(self, only_connected: bool = False, reason: str = ""):
        """Refresh every unfinished cluster job of the project (scheduler, then log tail); fetch finished ones.

        ``only_connected``: the periodic poll never opens a new connection (no surprise MFA prompts);
        reopening a project and the Refresh button do, with ``reason`` shown in the sign-in dialog."""
        proj = self.state.project
        if proj is None or self._polling:
            return
        rows = proj.pending_cluster_jobs()
        if not rows:
            return
        from molforge.core.remote.connection import _SESSIONS
        self._polling = True

        def work(report, cancelled):
            out = []
            for row in rows:
                try:
                    p = ClusterProfile.load(row["profile"])
                except FileNotFoundError:
                    out.append(("error", row, f"cluster profile {row['profile']} no longer exists"))
                    continue
                if only_connected and not (_SESSIONS.get(p.alias) and _SESSIONS[p.alias].connected):
                    continue
                try:
                    s = self._session(p, reason or f"MolForge is checking your jobs on {p.alias}.")
                    upd = rjobs.refresh(proj, s, row)
                    tail = self.tails.setdefault(row["id"], rjobs.LogTail(s, row))
                    rows_new, lines = [], []
                    tail.poll(on_thermo=lambda blk, r: blk.kind == "md" and rows_new.append((blk.columns, list(r))),
                              on_line=lines.append)
                    fetched = None
                    if upd.status in FINAL:
                        fresh = next(j for j in proj.jobs() if j["id"] == row["id"])
                        fetched = rjobs.fetch(proj, s, fresh, log=report)
                    out.append(("ok", row, (upd, rows_new, fetched, lines[-2000:])))
                except Exception as e:
                    out.append(("error", row, f"{type(e).__name__}: {e}"))
            return out

        def done(results):
            self._polling = False
            for kind, row, payload in results:
                if kind == "error":
                    set_status(self.run_status, "warning", f"Job {row['id']}: {payload}")
                    continue
                upd, new_rows, fetched, lines = payload
                self._checked.add(row["id"])
                if lines:
                    self.log.appendPlainText("\n".join(lines))
                ts, Ts, ds = self._series.setdefault(row["id"], ([], [], []))
                for cols, r in new_rows:
                    self._thermo_row(cols, r, ts, Ts, ds)
                if upd.changed:
                    self.status.emit(f"Job {row['id']} on {row['profile']}: {upd.status}")
                if fetched is not None and rjobs.qm_of(row):       # RESP's QM steps: not a LAMMPS result
                    set_status(self.run_status, "ok" if upd.status == "completed" else "warning",
                               f"QM job {row['id']} {upd.status} on {row['profile']}; results in results/{row['id']}")
                    self.qm_fetched.emit({**row, "status": upd.status}, str(fetched))
                elif fetched is not None:
                    self.state.job_dir = fetched
                    self.state.job_changed.emit()
                    self.job_finished.emit(row)
                    set_status(self.run_status, "ok" if upd.status == "completed" else "warning",
                               f"Job {row['id']} {upd.status} on {row['profile']}; results in results/{row['id']}")
            self.refresh_table()

        def failed(m):
            self._polling = False
            set_status(self.run_status, "warning", m.splitlines()[0])

        self.tasks.start(work, "Check cluster jobs", None, done, failed)

    def _selected_row(self) -> dict | None:
        proj = self.state.project
        r = self.table.currentRow()
        if proj is None or r < 0 or self.table.item(r, 0) is None:
            return None
        jid = self.table.item(r, 0).text()
        return next((j for j in proj.jobs() if j["id"] == jid), None)

    def _selection_changed(self):
        row = self._selected_row()
        is_cluster = bool(row and row.get("profile"))
        self.fetch_btn.setEnabled(is_cluster)
        self.submit_bundle_btn.setEnabled(bool(is_cluster and rbundle.is_bundle(row) and row["status"] == "exported"))
        self.import_btn.setEnabled(is_cluster)
        self.adopt_btn.setEnabled(bool(row and row["status"] == "completed"))
        self.files.set_job(row if is_cluster else None)
        self.cancel_btn.setEnabled(self.task is not None or (is_cluster and row["status"] not in FINAL))
        if row and row["status"] in FINAL and self.task is None:
            self.show_finished(row)

    def show_finished(self, row: dict) -> bool:
        """A finished job's temperature and density and the end of its log, in the plots and LAMMPS output (never
        while a job runs here: those belong to it). False when the job has no log on this PC."""
        from pathlib import Path

        from molforge.core.io.lammps_log import parse_log
        proj = self.state.project
        root = Path(proj.root) if proj is not None else Path()
        log = next((root / d / "log.lammps" for d in (row.get("results_dir"), row.get("job_dir"))   # relative or not
                    if d and (root / d / "log.lammps").exists()), None)
        if log is None:
            return False
        ts, Ts, ds = [], [], []
        for b in parse_log(log).blocks:
            cols = [c.lower() for c in b.columns]
            if b.kind != "md" or "time" not in cols or "temp" not in cols or not b.rows:
                continue
            t0 = b.column("Time") / 1000.0
            ts += t0.tolist()
            Ts += b.column("Temp").tolist()
            ds += (b.column("Density").tolist() if "density" in cols else [float("nan")] * len(t0))
        self.t_curve.setData(ts, Ts)
        self.d_curve.setData([t for t, d in zip(ts, ds) if d == d], [d for d in ds if d == d])
        lines = log.read_text(encoding="utf-8", errors="replace").splitlines()
        head = f"# {row['id']}: the last {min(len(lines), 200)} lines of its log.lammps"
        self.log.setPlainText("\n".join([head, *lines[-200:]]))
        self.log.verticalScrollBar().setValue(self.log.verticalScrollBar().maximum())
        return True

    def submit_selected_bundle(self, confirm: bool = True, again: bool = False) -> None:
        """Submit to Cluster for a bundle exported earlier (any kind: protocol, property, QM, CP2K): what README.txt
        says, over the person's own sign-in; the Jobs page then checks and fetches it as before."""
        row, proj = self._selected_row(), self.state.project
        if not row or proj is None or not rbundle.is_bundle(row) or row["status"] != "exported":
            return
        account, su = bundle_charge(proj.root / "bundles" / row["id"])
        if confirm:
            ans = QMessageBox.question(
                self, "Submit Bundle",
                f"Sign in to {row['profile']} and submit bundle {row['id']} ({row.get('name') or ''}), charged to "
                f"{account or 'the account in its job script'}" + (f": {su}" if su else "") + ".",
                QMessageBox.StandardButton.Cancel | QMessageBox.StandardButton.Yes, QMessageBox.StandardButton.Cancel)
            if ans != QMessageBox.StandardButton.Yes:
                return
        p = ClusterProfile.load(row["profile"])
        self.submit_bundle_btn.setEnabled(False)

        def work(report, cancelled):
            from ...core.remote.guard import DuplicateRunsError
            try:
                return rbundle.submit_bundle(proj, self._session(p, f"MolForge is submitting bundle {row['id']}."),
                                             row["id"], log=report, again=again)
            except DuplicateRunsError as e:       # asked about in done(), on the window's thread
                return {"duplicate": str(e)}

        def done(out):
            if "duplicate" in out:
                self._selection_changed()
                set_status(self.run_status, "warning", f"Not submitted: {out['duplicate']}")
                ans = QMessageBox.question(
                    self, "Same Runs Already Submitted",
                    out["duplicate"].replace("(the window asks; molforge submit-bundle --again)", "").rstrip()
                    + ".\n\nSubmit it again anyway? This spends the SUs a second time.",
                    QMessageBox.StandardButton.Cancel | QMessageBox.StandardButton.Yes,
                    QMessageBox.StandardButton.Cancel)
                if ans == QMessageBox.StandardButton.Yes:
                    self.submit_selected_bundle(confirm=False, again=True)
                return
            self.refresh_table()
            how = "was already submitted as" if out.get("already") else "submitted as"
            set_status(self.run_status, "ok", f"Bundle {out['job']} {how} job {out['scheduler_id']} on {p.alias}. "
                                              "Check Bundle Jobs follows it; Fetch Finished Jobs brings it back.")
            self.status.emit(f"Submitted bundle {out['job']} to {p.alias}")

        def failed(m):
            self._selection_changed()
            set_status(self.run_status, "error", m.splitlines()[-1])

        set_status(self.run_status, "info", f"Submitting bundle {row['id']} to {p.alias}…")
        self.tasks.start(work, f"Submit {row['id']}", lambda m: set_status(self.run_status, "info", str(m)), done,
                         failed)

    def fetch_selected(self):
        row, proj = self._selected_row(), self.state.project
        if not row or not row.get("profile"):
            return
        p = ClusterProfile.load(row["profile"])
        if rbundle.is_bundle(row):                  # the person asked: sign in, copy the folder, import it
            self.tasks.start(self._fetch_bundle_work(p, row["id"]), f"Fetch {row['id']}", None,
                             lambda out: self._imported(row, out, "Fetched", "fetch it again when it has"),
                             lambda m: set_status(self.run_status, "error", m.splitlines()[-1]))
            return

        def work(report, cancelled):
            return rjobs.fetch(proj, self._session(p, f"MolForge is fetching job {row['id']}."), row, log=report)

        def done(dest):
            self.refresh_table()
            set_status(self.run_status, "ok", f"Fetched into results/{row['id']}")
            if rjobs.qm_of(row):
                self.qm_fetched.emit(row, str(dest))
                return
            self.state.job_dir = dest
            self.state.job_changed.emit()

        self.tasks.start(work, f"Fetch {row['id']}", None, done, lambda m: set_status(self.run_status, "error",
                                                                                      m.splitlines()[0]))

    def cancel(self):
        if self.task:
            self.task.cancel()
            return
        row, proj = self._selected_row(), self.state.project
        if row and row.get("profile") and row["status"] not in FINAL:
            p = ClusterProfile.load(row["profile"])
            self.tasks.start(lambda rep, c: rjobs.cancel(proj, self._session(p, f"Cancelling job {row['id']}."), row),
                             f"Cancel {row['id']}", None, lambda _r: self.refresh_table(),
                             lambda m: set_status(self.run_status, "error", m.splitlines()[0]))

    def _reset_live(self):
        self.tails.clear()
        self._series.clear()
        self._checked.clear()

    def refresh_table(self):
        proj = self.state.project
        self.table.setRowCount(0)
        self.fetch_all_btn.setEnabled(bool(proj and rbundle.unfinished_bundles(proj)))
        self.check_bundles_btn.setEnabled(self.fetch_all_btn.isEnabled())
        if not proj:
            return
        rows = proj.jobs()
        self.table.setRowCount(len(rows))
        for i, j in enumerate(rows):
            summ = json.loads(j["summary"]) if j.get("summary") else {}
            status = j["status"]
            if j.get("profile") and status in ("submitted", "pending", "running", "unknown", "staged"):
                if j["id"] not in self._checked:
                    status += " (last known; not yet checked)"
            vals = [j["id"], status, j["name"], j.get("profile") or "this PC", str(j["input_hash"])[:12],
                    f"{summ['final_density']:.4f}" if summ.get("final_density") else "—", str(summ.get("wall_s", "—"))]
            for k, val in enumerate(vals):
                self.table.setItem(i, k, QTableWidgetItem(val))
        self.table.resizeColumnsToContents()
        self._selection_changed()


def bundle_charge(folder) -> tuple[str, str]:
    """The allocation a bundle's job script names and its README's projected SUs, for the confirmation."""
    import re
    from pathlib import Path
    folder = Path(folder)
    account = ""
    for js in sorted(folder.glob("*.slurm")) + sorted(folder.glob("*.pbs")):
        m = re.search(r"^#SBATCH\s+--account=(\S+)|^#PBS\s+-A\s+(\S+)", js.read_text(errors="replace"), re.M)
        if m:
            account = m.group(1) or m.group(2)
            break
    su = ""
    readme = folder / "README.txt"
    if readme.exists():
        m = re.search(r"^Projected:\s+(.+?SUs?[^(\n]*)", readme.read_text(errors="replace"), re.M)
        if m:
            su = m.group(1).strip().rstrip("(").strip()
    return account, su


def _fairchem_potential(files):
    """The fairchem model the protocol's system runs on, or None (ADR-0050 step A3)."""
    from molforge.core.potentials import fc_chain
    return fc_chain.potential_of_files(files)


class FairchemOptionsDialog(QDialog):
    """What a fairchem model (UMA) is told about the system in a cluster job: its task, total charge and spin
    multiplicity (omol only), and the precision (ADR-0050 ⚑ c: FP32 for validation runs, TF32 for production)."""

    def __init__(self, parent, pot):
        super().__init__(parent)
        from molforge.core.potentials.kinds import Fairchem
        self.pot = pot
        self.setWindowTitle(f"Run {pot.name} with lmp_fc")
        form = QFormLayout(self)
        form.addRow(label("Each MD stage of the protocol becomes its own lmp_fc run, in order, in one GPU job; a "
                          "minimisation runs through fairchem's ASE calculator first. The checkpoint is not put in the bundle: "
                          "the job reads one copy kept in the cluster's job area (checkpoints/), which Submit uploads "
                          "the first time.", "muted"))
        self.task = QComboBox()
        tasks = [t for t in Fairchem.tasks_of(pot) if "forces" in Fairchem.trained(pot, t)]
        self.task.addItems(tasks)
        if "omol" in tasks:
            self.task.setCurrentText("omol")
        self.charge = QSpinBox()
        self.charge.setRange(-100, 100)
        self.spin = QSpinBox()
        self.spin.setRange(1, 101)
        self.spin.setValue(1)
        self.precision = QComboBox()
        self.precision.addItem("TF32 (production)", "tf32")
        self.precision.addItem("FP32 (validation runs)", "fp32")
        self.save_memory = QComboBox()
        self.save_memory.addItem("Automatic (on above 3,072 atoms)", None)
        self.save_memory.addItem("Off (faster; large boxes run out of GPU memory)", False)
        self.save_memory.addItem("On (far less GPU memory, about 3.5× slower)", True)
        self.save_memory.setToolTip("fairchem's activation checkpointing. Measured with UMA-S 1.2.1 in TF32 on an "
                                    "A100-40GB: 3,072 atoms fit without it, 4,608 did not")
        form.addRow("Model task", self.task)
        form.addRow("Total charge", self.charge)
        form.addRow("Spin multiplicity", self.spin)
        form.addRow("Precision", self.precision)
        form.addRow("Save GPU memory", self.save_memory)
        self.task.currentTextChanged.connect(self._task_changed)
        self._task_changed(self.task.currentText())
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        buttons.button(QDialogButtonBox.StandardButton.Ok).setText("Export")
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        form.addRow(buttons)

    def _task_changed(self, t):
        for w in (self.charge, self.spin):
            w.setEnabled(t == "omol")

    def options(self):
        from molforge.core.potentials import fc_chain
        return fc_chain.options_for(self.pot, self.task.currentText(), self.charge.value(), self.spin.value(),
                                    self.precision.currentData(),
                                    activation_checkpointing=self.save_memory.currentData())

    @classmethod
    def ask(cls, parent, pot):
        d = cls(parent, pot)
        if d.exec() != QDialog.DialogCode.Accepted:
            return None
        return d.options()
