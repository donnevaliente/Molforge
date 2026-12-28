"""Property protocols on the Protocol page (ADR-0023 §6): the protocol's settings form, its replica networks and the
Preflight panel, with Run Smoke Test, Run Locally and Export Bundles.

The generated jobs appear in the Protocol page as ordinary stage cards and script. An edit there is kept for that
job (and written to ``protocol/property/<protocol>/in.<job>``); every replica runs the edited script with its own
seeds, and the smoke test reruns because the script changed. The density protocol file is never touched.
"""
from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt, QTimer, QUrl, Signal
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLineEdit,
    QMessageBox,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from molforge.core import workflow as wf
from molforge.core.protocol import export as ex
from molforge.core.protocol import networks as nets
from molforge.core.protocol import preflight as pf
from molforge.core.protocol.smoke import SmokeFailed

from ..widgets.common import SchemaForm, button, card, label, set_status

MARK = {"ok": "✓", "info": "•", "warning": "⚑", "error": "✕"}     # every state also in words, never colour alone
MAX_SEED = 899_000_000            # LAMMPS: above 0, and at most 900,000,000 for fix langevin; replicas count up from it
DEFAULT_REPLICAS = 3                                               # property results: 3 replicas (2026-11-16)
GAS_PROTOCOLS = ("liquid_validation", "cohesive_energy")          # ΔHvap and CED need one molecule in the gas phase


class PropertySession:
    """What the person chose for one property protocol, and what was derived from it."""

    def __init__(self, proto, base, spec: dict | None):
        self.proto = proto
        self.settings = base.settings
        self.ctx = {k: v for k, v in base.ctx.items() if k != "exchange"}
        self.values = proto.values()
        self.n = getattr(proto, "default_replicas", DEFAULT_REPLICAS)
        self.spec = spec                                  # the network's rebuild spec (None: not a network)
        self.edited: dict[str, str] = {}
        self.smoke: dict[str, dict] = {}
        self.exchange_files: dict[str, Path] = {}
        self.exchange_error: str | None = None
        self.report: dict | None = None

    def needs_exchange(self) -> bool:
        return self.proto.uses_exchange(self.values)

    def jobs(self):
        return ex.replica_jobs(self.proto, self.settings, self.ctx, self.values, int(self.values["seed"]), self.edited)

    def problem(self) -> str | None:
        """Why these settings give no jobs (None: they do). A form passes through unusable values while it is
        typed in; until 2026-12-26 each one was an unexpected error with a crash report."""
        if not 1 <= int(self.values.get("seed", 1)) <= MAX_SEED:
            return f"the random seed must be from 1 to {MAX_SEED:,} (LAMMPS takes no other)"
        try:
            for j in self.jobs():
                j.script()
        except KeyError:                       # something the system still lacks (a Tg, templates): the preflight says it
            return None
        except ZeroDivisionError:
            return "a setting is 0 that must not be"
        except OverflowError:
            return "a setting is too large"
        except Exception as e:
            return (str(e) or type(e).__name__).splitlines()[0]
        return None

    def generated(self) -> dict[str, str]:
        return {j.name: j.script() for j in ex.replica_jobs(self.proto, self.settings, self.ctx, self.values,
                                                            int(self.values["seed"]))}


class PropertyPanel(QWidget):
    jobs_changed = Signal()          # the job list or a job's generated script changed: the page reloads it
    status = Signal(str)

    def __init__(self, state, tasks, theme):
        super().__init__()
        self.state, self.tasks, self.theme = state, tasks, theme
        self.s: PropertySession | None = None
        self.busy = False
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(12)

        # ---- settings
        self.settings_card, sv = card("Property protocol")
        self.about = label("", "secondary")
        sv.addWidget(self.about)
        row = QFormLayout()
        self.replicas = QSpinBox()
        self.replicas.setRange(1, 64)                 # the viscosity's time decomposition uses 30 (ADR-0033)
        self.replicas.setValue(DEFAULT_REPLICAS)
        self.replicas.setAccessibleName("Replicas")
        self.replicas.setToolTip("Property results use 3 replicas (the viscosity 30); on a network each replica has "
                                 "its own network")
        self.replicas.valueChanged.connect(self._replicas_changed)
        row.addRow(label("replicas"), self.replicas)
        sv.addLayout(row)
        self.form_box = QVBoxLayout()
        sv.addLayout(self.form_box)
        self.form = None
        lay.addWidget(self.settings_card)

        # ---- replica networks
        self.net_card, nv = card("Replica networks")
        self.net_rows = label("", "secondary")
        self.net_rows.setTextFormat(Qt.TextFormat.PlainText)
        nv.addWidget(self.net_rows)
        nb = QHBoxLayout()
        self.build_btn = button("Build Here", tooltip="Pack and cure the missing networks on this PC (the current "
                                                      "network's recipe, counts and density; each its own seeds)")
        self.build_btn.clicked.connect(self.build_here)
        self.cure_btn = button("Export Cure Bundles", tooltip="Export the missing networks' cures as job bundles for "
                                                              "the cluster chosen below; Fetch Results stores them")
        self.cure_btn.clicked.connect(self.export_cures)
        self.pick_btn = button("Add From File…", tooltip="Use a cured network you already have (.cjson) as the next "
                                                         "missing replica's")
        self.pick_btn.clicked.connect(self.add_from_file)
        nb.addWidget(self.build_btn)
        nb.addWidget(self.cure_btn)
        nv.addLayout(nb)
        nv.addWidget(self.pick_btn)
        lay.addWidget(self.net_card)

        # ---- the gas phase (liquid validation, cohesive energy): one molecule per species and replica, here
        self.gas_card, gv = card("Gas phase")
        self.gas_rows = label("", "secondary")
        self.gas_rows.setTextFormat(Qt.TextFormat.PlainText)
        self.gas_rows.setAccessibleName("Gas-phase runs")
        gv.addWidget(self.gas_rows)
        self.gas_btn = button("Run Gas Phase Here", tooltip="One molecule of each species per replica, no periodic "
                                                            "box, on this PC's CPU (5 ns by default). Finished runs are "
                                                            "kept; the analysis finds them in jobs/gas_local")
        self.gas_btn.clicked.connect(self.run_gas_here)
        gv.addWidget(self.gas_btn)
        self.gas_card.hide()
        lay.addWidget(self.gas_card)

        # ---- preflight
        self.pre_card, pv = card("Preflight")
        self.checks = label("", "")
        self.checks.setTextFormat(Qt.TextFormat.PlainText)
        self.checks.setAccessibleName("Preflight checks")
        pv.addWidget(self.checks)
        f = QFormLayout()
        self.cluster = QComboBox()
        self.cluster.setAccessibleName("Cluster")
        self.cluster.currentIndexChanged.connect(self._cluster_changed)
        self.partition = QComboBox()
        self.partition.setAccessibleName("Partition")
        self.lammps_env = QComboBox()
        self.lammps_env.setAccessibleName("Cluster LAMMPS")
        self.lammps_env.setToolTip("The cluster LAMMPS the bundles use: the profile's default, or another environment "
                                   "(Cluster › LAMMPS Environments), e.g. one built with REAXFF and QTB")
        self.account = QComboBox()
        self.account.setEditable(True)
        self.account.setAccessibleName("Allocation to charge")
        self.account.setToolTip("Every bundle names its allocation explicitly (#SBATCH --account)")
        self.account.currentTextChanged.connect(lambda _t: self.refresh_later())
        for c in (self.cluster, self.partition, self.lammps_env, self.account):   # long names must not widen it
            c.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
            c.setMinimumContentsLength(10)
        f.addRow(label("cluster"), self.cluster)
        f.addRow(label("partition"), self.partition)
        f.addRow(label("LAMMPS"), self.lammps_env)
        f.addRow(label("allocation"), self.account)
        pv.addLayout(f)
        self.skip = QCheckBox("Skip the smoke test")
        self.skip.setToolTip("The reason is recorded in the run record and the README")
        self.skip.toggled.connect(self._skip_toggled)
        self.skip_reason = QLineEdit()
        self.skip_reason.setPlaceholderText("Reason (recorded)")
        self.skip_reason.setAccessibleName("Reason for skipping the smoke test")
        self.skip_reason.setEnabled(False)
        self.skip_reason.textChanged.connect(lambda _t: self.refresh_later())
        pv.addWidget(self.skip)
        pv.addWidget(self.skip_reason)
        # the noise pilot of the feasibility check (ADR-0028 §4): automatic before a system's first export
        self.noise_skip = QCheckBox("Skip the noise pilot")
        self.noise_skip.setToolTip("The feasibility check then has no measured thermal noise; the reason is recorded "
                                   "in the run record and the README")
        self.noise_skip.toggled.connect(self._noise_skip_toggled)
        self.noise_reason = QLineEdit()
        self.noise_reason.setPlaceholderText("Reason (recorded)")
        self.noise_reason.setAccessibleName("Reason for skipping the noise pilot")
        self.noise_reason.setEnabled(False)
        pv.addWidget(self.noise_skip)
        pv.addWidget(self.noise_reason)
        nr = QHBoxLayout()
        self.noise_btn = button("Run Noise Pilot Here", tooltip="100 ps at the protocol's temperature on replica 1's "
                                                                "system: the thermal noise the feasibility check needs "
                                                                "(it also runs by itself before the first export)")
        self.noise_btn.clicked.connect(self.run_noise_pilot)
        self.noise_export_btn = button("Export Noise Pilot", tooltip="The noise pilot as one small cluster bundle, for "
                                                                     "a box too large to run it here")
        self.noise_export_btn.clicked.connect(self.export_noise_pilot)
        nr.addWidget(self.noise_btn)
        nr.addWidget(self.noise_export_btn)
        pv.addLayout(nr)
        br = QHBoxLayout()
        self.smoke_btn = button("Run Smoke Test", tooltip="Run every job here with its time lengths scaled down "
                                                          "(about 1/2000)")
        self.smoke_btn.clicked.connect(self.run_smoke)
        self.local_btn = button("Run Locally", tooltip="Run every job of every replica on this PC, one after another")
        self.local_btn.clicked.connect(self.run_locally)
        self.export_btn = button("Export Bundles", "prominent", tooltip="One job bundle per job and replica, for the "
                                                                        "cluster and allocation above")
        self.export_btn.clicked.connect(lambda _=False: self.export_bundles())
        self.submit_btn = button("Submit to Cluster", tooltip="Export the bundles, then sign in to the cluster, upload "
                                                              "each and run its submit.sh, as README.txt says. The "
                                                              "Jobs page follows them and fetches them.")
        self.submit_btn.clicked.connect(lambda: self.export_bundles(submit=True))
        br.addWidget(self.smoke_btn)
        br.addWidget(self.local_btn)
        pv.addLayout(br)
        xr = QHBoxLayout()
        xr.addWidget(self.export_btn, 1)
        xr.addWidget(self.submit_btn)
        pv.addLayout(xr)
        self.pilot_btn = button("Export Pilot Bundles", tooltip="8, 16 and 32 cores, a few SUs: measures the speeds "
                                                                "the cost projection needs")
        self.pilot_btn.clicked.connect(self.export_pilot)
        self.pilot_btn.hide()
        pv.addWidget(self.pilot_btn)
        self.result = label("", "caption")
        pv.addWidget(self.result)
        lay.addWidget(self.pre_card)

        self.timer = QTimer(self)
        self.timer.setSingleShot(True)
        self.timer.setInterval(300)
        self.timer.timeout.connect(self.refresh)
        self.hide()

    # ---- lifecycle
    def start(self, proto, base) -> None:
        """Show ``proto`` for the current system (``base``: its density protocol, for the styles and files)."""
        self.s = PropertySession(proto, base, wf.network_spec(self.state.project))
        if proto.id == "weld" and "weld" not in self.s.ctx:
            self.s = None
            self.status.emit("The Welding protocol runs on a weld stack: build one with Build › Crosslinked Network, "
                             "Form: Weld stack")
            self.hide()
            return
        self.about.setText(f"{proto.name}. The jobs appear as stages and script; edit them there or here.")
        self._title(self.settings_card, proto.name)
        self.replicas.blockSignals(True)
        self.replicas.setValue(getattr(proto, "default_replicas", DEFAULT_REPLICAS))
        self.replicas.blockSignals(False)
        self._build_form()
        self._load_clusters()
        self.net_card.setVisible(self.s.spec is not None)
        self.gas_card.setVisible(proto.id in GAS_PROTOCOLS)
        self.show()
        optional = "exchange" in proto.schema            # step strain: the exchange-on job is optional
        if optional or proto.uses_exchange(self.s.values):
            if self.s.spec is None:
                self.s.exchange_error = ("the system is not a network built from a recipe here, so there are no exchange "
                                         "reactions" + (": only the exchange-off job is generated" if optional else ""))
                if optional:
                    self.s.values["exchange"] = 0
                    self._build_form()
                self.status.emit(self.s.exchange_error)
            else:
                self._prepare_exchange()
                return
        self.jobs_changed.emit()
        self.refresh()

    def stop(self) -> None:
        self.timer.stop()
        self.s = None
        self.hide()

    def _title(self, c, text: str) -> None:
        from PySide6.QtWidgets import QLabel
        for lab in c.findChildren(QLabel):
            if lab.property("role") == "headline":
                lab.setText(text)
                return

    def _build_form(self) -> None:
        if self.form is not None:
            self.form.hide()
            self.form.deleteLater()
        self.form = SchemaForm(self.s.proto.schema, self.s.values)
        self.form.changed.connect(self._value_changed)
        self.form_box.addWidget(self.form)

    def _prepare_exchange(self) -> None:
        """Write the recipe's exchange templates (background: the first time prepares the recipe's molecules)."""
        s, proj, box = self.s, self.state.project, self.state.box
        set_status(self.checks, "info", "Preparing the recipe's exchange templates…")
        folder = proj.path("protocol", "property", s.proto.id, "exchange")

        def work(report, cancelled):
            return nets.exchange_context(proj, s.spec, box, folder, log=report)

        def done(out):
            if self.s is not s:
                return
            s.ctx["exchange"], s.exchange_files = out
            for n in out[0].get("notes") or []:
                self.status.emit(f"exchange templates: {n}")
            self.jobs_changed.emit()
            self.refresh()

        def failed(m):
            if self.s is not s:
                return
            s.exchange_error = f"no exchange templates: {m.splitlines()[-1]}"
            if "exchange" in s.proto.schema:
                s.values["exchange"] = 0
                s.exchange_error += "; only the exchange-off job is generated"
                self._build_form()
            self.jobs_changed.emit()
            self.refresh()

        self.tasks.start(work, "Prepare exchange templates", None, done, failed)

    # ---- settings
    def _value_changed(self, name: str, val) -> None:
        s = self.s
        if s is None:
            return
        s.values[name] = val
        if name == "exchange" and int(val) == 1 and "exchange" not in s.ctx:
            if s.spec is None:
                s.values["exchange"] = 0
                self.form.fields["exchange"].setValue(0)
                self.status.emit(s.exchange_error or "this system has no exchange reactions")
                return
            self._prepare_exchange()
            return
        if s.edited:
            self.status.emit("Settings changed: the generated jobs were updated; your script edits to "
                             f"{', '.join(sorted(s.edited))} were replaced")
            s.edited.clear()
        if self._refused():
            return
        self.jobs_changed.emit()
        self.refresh_later()

    def _refused(self) -> bool:
        """Settings that give no jobs: say why in the preflight, with nothing to run or export."""
        why = self.s.problem()
        if why is None:
            return False
        self.timer.stop()
        self.s.report = None
        set_status(self.checks, "error", f"{MARK['error']} Settings: {why}")
        self._buttons()
        return True

    def _replicas_changed(self, n: int) -> None:
        if self.s is not None:
            self.s.n = n
            self.refresh_later()

    def set_edited(self, job: str, text: str) -> None:
        """The page's script for ``job``: kept as an edit when it is not the generated script."""
        s = self.s
        if s is None:
            return
        if text == s.generated().get(job):
            s.edited.pop(job, None)
        else:
            s.edited[job] = text
        self.refresh_later()

    def job_file(self, job: str) -> Path:
        return self.state.project.path("protocol", "property", self.s.proto.id, f"in.{job}")

    # ---- inputs
    def current_files(self) -> dict[str, Path]:
        st, files = self.s.settings, self.state.files
        # a weld stack's slab A count travels beside its data file (weld.groups, ADR-0025)
        return {st.data_file: files.data, st.params_file: files.params,
                **nets.current_weld_files(self.state.box, files.data)}

    def replicas_list(self) -> list[dict]:
        s = self.s
        cur = self.current_files()
        if s.spec is None:
            return nets.replica_starts(self.state.project, s.n, s.settings.data_file, s.settings.params_file, cur)
        return nets.replicas(self.state.project, s.n, s.settings.data_file, s.settings.params_file, cur)

    def replica_files(self) -> list[dict | None]:
        x = self.s.exchange_files if self.s.needs_exchange() else {}
        return [{**r["files"], **x} if r["files"] else None for r in self.replicas_list()]

    # ---- clusters
    def _load_clusters(self) -> None:
        from molforge.core.remote import allocations
        from molforge.core.remote.profile import list_profiles
        cur = self.cluster.currentData()
        self.cluster.blockSignals(True)
        self.cluster.clear()
        self.cluster.addItem("No cluster (run here)", None)
        for p in list_profiles():
            self.cluster.addItem(f"{p.alias} ({p.scheduler.upper()})", p.alias)
        i = self.cluster.findData(cur) if cur else -1          # the first cluster unless one was chosen
        self.cluster.setCurrentIndex(i if i >= 0 else (1 if self.cluster.count() > 1 else 0))
        self.cluster.blockSignals(False)
        acc = self.account.currentText()
        self.account.blockSignals(True)
        self.account.clear()
        self.account.addItems(sorted(allocations.load().get("allocations", {})))
        if acc:
            self.account.setCurrentText(acc)
        self.account.blockSignals(False)
        self._cluster_changed()

    def profile(self):
        from molforge.core.remote.profile import ClusterProfile
        a = self.cluster.currentData()
        if not a:
            return None
        try:
            return ClusterProfile.load(a)
        except FileNotFoundError:                   # the profile was deleted while it was chosen
            return None

    def _cluster_changed(self, *_):
        p = self.profile()
        self.partition.clear()
        if p is not None:
            for part in p.partitions:
                if not part.get("gpus_per_node"):
                    self.partition.addItem(part["name"], part["name"])
            d = next((x["name"] for x in p.partitions if x.get("default") and not x.get("gpus_per_node")), None)
            if d:
                self.partition.setCurrentIndex(self.partition.findData(d))
            if not self.partition.count():
                self.partition.addItem("(scheduler default)", "")
        self.lammps_env.clear()
        self.lammps_env.addItem("Profile default" + (f" ({p.env().name})" if p is not None else ""), "")
        for e in (p.envs() if p is not None else []):
            if e.name != p.env().name:
                self.lammps_env.addItem(e.name, e.name)
        self.refresh_later()

    def _skip_toggled(self, on: bool) -> None:
        self.skip_reason.setEnabled(on)
        self.refresh_later()

    def skip_value(self) -> str | None:
        return self.skip_reason.text() if self.skip.isChecked() else None

    def _noise_skip_toggled(self, on: bool) -> None:
        self.noise_reason.setEnabled(on)

    def noise_skip_value(self) -> str | None:
        return self.noise_reason.text() if self.noise_skip.isChecked() else None

    def feasibility(self) -> dict | None:
        return (self.s.report or {}).get("feasibility") if self.s else None

    def _confirm_unresolvable(self, verb: str) -> bool | None:
        """None: the check does not say "not resolvable"; True: confirmed; False: cancelled."""
        f = self.feasibility()
        if not f or f["level"] != "confirm":
            return None
        ans = QMessageBox.warning(self, "Not resolvable at this size",
                                  f"{f['text']}\n\n{verb} anyway? The confirmation is recorded in the run record and "
                                  "the README.",
                                  QMessageBox.StandardButton.Cancel | QMessageBox.StandardButton.Yes,
                                  QMessageBox.StandardButton.Cancel)
        return ans == QMessageBox.StandardButton.Yes

    # ---- preflight
    def refresh_later(self) -> None:
        if self.s is not None:
            self.timer.start()

    def refresh(self) -> None:
        s = self.s
        if s is None or self.state.files is None:
            return
        reps = self.replicas_list()
        if s.spec is not None:
            lines = []
            for r in reps:
                if r["files"]:
                    lines.append(f"{MARK['ok']} replica {r['k']}: {r['source']}")
                elif r.get("pending"):
                    lines.append(f"{MARK['info']} replica {r['k']}: cure bundle {r['pending']} exported; fetch it when "
                                 "it has run")
                else:
                    lines.append(f"{MARK['error']} replica {r['k']}: no network yet")
            self.net_rows.setText("\n".join(lines))
            missing = any(not r["files"] and not r.get("pending") for r in reps)
            for b in (self.build_btn, self.cure_btn, self.pick_btn):
                b.setEnabled(missing and not self.busy)
            self.cure_btn.setEnabled(missing and not self.busy and self.profile() is not None)
        if s.proto.id in GAS_PROTOCOLS:
            self._gas_rows()
        s.values.update(ex.with_tg(s.proto, s.values, pf.tg_source(self.state.project)))   # Tg-relative settings
        s.values.update(ex.with_yield(s.proto, s.values, pf.yield_source(self.state.project)))   # creep
        if self._refused():
            return
        rep = pf.preflight(self.state.project, s.proto, s.values, s.settings, s.ctx,
                           [{**r, "files": f} for r, f in zip(reps, self.replica_files())],
                           s.edited, s.smoke, self.skip_value(), self.profile(), self.account.currentText().strip(),
                           s.exchange_error, networked=s.spec is not None)
        s.report = rep
        worst = next((lv for lv in ("error", "warning", "info") if any(c["level"] == lv for c in rep["checks"])), "ok")
        set_status(self.checks, worst, "\n".join(f"{MARK[c['level']]} {c['name']}: {c['text']}" for c in rep["checks"]))
        self.pilot_btn.setVisible(bool((rep.get("cost") or {}).get("need_pilot")))
        f = rep.get("feasibility") or {}
        need_noise = f.get("pilot") == "not run"
        from molforge.core.properties.feasibility import LOCAL_PILOT_MAX_ATOMS
        self.noise_btn.setVisible(need_noise and f.get("atoms", 0) <= LOCAL_PILOT_MAX_ATOMS)
        self.noise_export_btn.setVisible(need_noise)
        for w in (self.noise_skip, self.noise_reason):
            w.setVisible(need_noise or self.noise_skip.isChecked())
        self._buttons()

    def _gas_rows(self) -> None:
        from molforge.core.properties import liquid
        s = self.s
        self._gas_missing = False
        try:
            names = list(liquid.gas_species(s.values))
        except ValueError as e:
            set_status(self.gas_rows, "warning", f"{MARK['warning']} {e}")
            return
        rows = liquid.gas_status(liquid.gas_root(self.state.project), names, self.replicas.value())
        lines = []
        for r in rows:
            g = r["result"]
            if g:
                lines.append(f"{MARK['ok']} {r['name']} replica {r['replica']}: <E_pot> {g['e_gas']['mean']:.3f} ± "
                             f"{g['e_gas']['se']:.3f} kcal/mol over {g['sampled_ps']:.0f} ps")
            else:
                lines.append(f"{MARK['error']} {r['name']} replica {r['replica']}: not run")
        self._gas_missing = any(r["result"] is None for r in rows)
        level = "warning" if self._gas_missing else "ok"
        if self._gas_missing and self.state.box is None:
            lines.append("Open the packed box (Build) to run them: each gas phase is one of its molecules.")
        set_status(self.gas_rows, level, "\n".join(lines))

    def run_gas_here(self) -> None:
        """The gas phase of each species and replica on this PC (``liquid.run_gas_here``), from the packed box."""
        from molforge.core.properties import liquid
        s, proj, box = self.s, self.state.project, self.state.box
        if s is None or box is None:
            set_status(self.result, "warning", "Open the packed box first (Build): each gas phase is one of its molecules.")
            return
        try:
            mols = liquid.gas_molecules(box, s.values)
        except ValueError as e:
            set_status(self.result, "error", str(e))
            return
        n, T = self.replicas.value(), float(s.values["T"])
        root = liquid.gas_root(proj)

        def work(report, cancelled):
            return liquid.run_gas_here(mols, root, T=T, replicas=n, threads=1, log=report)

        def done(out):
            set_status(self.result, "ok", f"Gas phase: {len(out)} run(s) of {', '.join(mols)} at {T:g} K, in "
                                          f"{root.relative_to(proj.root)}")

        self._start(work, f"Gas phase {', '.join(mols)}", done, "Running the gas phase")

    def _buttons(self) -> None:
        rep = self.s.report if self.s else None
        self.gas_btn.setEnabled(not self.busy and getattr(self, "_gas_missing", False) and self.state.box is not None)
        ok = bool(rep and rep["ready"]) and not self.busy
        has_jobs = bool(rep and rep["jobs"]) and not self.busy
        self.smoke_btn.setEnabled(has_jobs and not self.skip.isChecked())
        self.local_btn.setEnabled(ok)
        cost_ok = bool(rep and rep.get("cost") and "SU_total" in rep["cost"])
        self.export_btn.setEnabled(ok and self.profile() is not None and cost_ok
                                   and bool(self.account.currentText().strip()))
        self.submit_btn.setEnabled(self.export_btn.isEnabled())
        self.pilot_btn.setEnabled(rep is not None and not self.busy and bool(self.account.currentText().strip()))
        self.noise_btn.setEnabled(not self.busy and bool(rep and rep["jobs"]))
        self.noise_export_btn.setEnabled(rep is not None and not self.busy and self.profile() is not None
                                         and bool(self.account.currentText().strip()))

    def below_tg(self) -> str | None:
        rep = self.s.report or {}
        return next((c["text"] for c in rep.get("checks", []) if c["name"] == "Temperature" and c["level"] == "warning"),
                    None)

    def _confirm_below_tg(self, verb: str) -> bool | None:
        """None: not below Tg + 50 K; True: confirmed; False: cancelled."""
        text = self.below_tg()
        if text is None:
            return None
        ans = QMessageBox.warning(self, "Below Tg + 50 K", f"{text}\n\n{verb} anyway? The confirmation is recorded.",
                                  QMessageBox.StandardButton.Cancel | QMessageBox.StandardButton.Yes,
                                  QMessageBox.StandardButton.Cancel)
        return ans == QMessageBox.StandardButton.Yes

    # ---- actions
    def _start(self, work, name: str, done, verb: str) -> None:
        self.busy = True
        self._buttons()
        set_status(self.result, "info", f"{verb}…")

        def ok(out):
            self.busy = False
            done(out)
            self.refresh()

        def failed(m):
            self.busy = False
            set_status(self.result, "error", m.splitlines()[-1])
            self.refresh()

        self.tasks.start(work, name, None, ok, failed)

    def run_smoke(self) -> None:
        s, proj = self.s, self.state.project
        jobs, files = s.jobs(), self.replica_files()[0]
        if files is None:
            return

        def work(report, cancelled):
            out = {}
            for j in jobs:
                sha = ex.script_sha(j.script())
                try:
                    out[j.name] = ex.smoke_jobs(proj, s.proto, [j], files, 4, list(s.smoke.values()), report)[0]
                except SmokeFailed as e:
                    out[j.name] = {"job": j.name, "sha": sha, "passed": False, "error": str(e)}
            return out

        def done(out):
            s.smoke.update(out)
            bad = [r for r in out.values() if not r["passed"]]
            set_status(self.result, "error" if bad else "ok",
                       bad[0]["error"] if bad else f"Smoke test passed: {', '.join(out)}")

        self._start(work, f"Smoke test {s.proto.id}", done, "Running the smoke test")

    def _common(self) -> dict:
        s = self.s
        return dict(tg=(s.report or {}).get("tg"), skip_smoke=self.skip_value(), edited=dict(s.edited),
                    smoke_records=list(s.smoke.values()))

    def run_locally(self) -> None:
        s, proj = self.s, self.state.project
        conf = self._confirm_below_tg("Run")
        if conf is False:
            return
        kw = {**self._common(), "confirm_below_tg": bool(conf)}
        files = self.replica_files()

        def work(report, cancelled):
            return ex.run_property_local(proj, s.proto, s.values, s.settings, s.ctx, files, log=report,
                                         cancel=cancelled, **kw)

        def done(out):
            jobs = out["jobs"]
            failed = [j for j in jobs if j["status"] != "completed"]
            text = (f"Ran {len(jobs)} job(s) here, group {out['group']}"
                    + (f"; {len(failed)} did not complete" if failed else "")
                    + (f". {out['summary']['text']}" if (out.get("summary") or {}).get("text") else ""))
            set_status(self.result, "warning" if failed else "ok", text)
            if jobs:
                row = next((j for j in proj.jobs() if j["id"] == jobs[-1]["job"]), None)
                if row:
                    self.state.job_dir = proj.job_dir(row)
                    self.state.job_changed.emit()
            self.status.emit(text)

        self._start(work, f"Run {s.proto.id} here", done, "Running here")

    def export_bundles(self, submit: bool = False) -> None:
        """Export Bundles; with ``submit`` (Submit to Cluster, user 2026-12-13), then upload each bundle and run its
        submit.sh over the person's own sign-in, as README.txt says. The jobs stay bundles: the Jobs page checks
        and fetches them."""
        s, proj, prof = self.s, self.state.project, self.profile()
        if prof is None:
            return
        verb = "Submit" if submit else "Export"
        conf = self._confirm_below_tg(verb)
        if conf is False:
            return
        unres = self._confirm_unresolvable(verb)
        if unres is False:
            return
        kw = {**self._common(), "confirm_below_tg": bool(conf), "confirm_unresolvable": bool(unres),
              "skip_noise_pilot": self.noise_skip_value()}
        files, account, part = self.replica_files(), self.account.currentText().strip(), self.partition.currentData()
        env = self.lammps_env.currentData() or ""
        if submit:
            cost = (s.report or {}).get("cost") or {}
            ans = QMessageBox.question(
                self, "Submit to Cluster",
                f"Export the bundles of {s.proto.id}, then sign in to {prof.alias} and submit them, charged to "
                f"{account}: about {cost.get('SU_total', 0):.1f} SUs projected.\n\nThe smoke test and the other "
                "checks run first; nothing is submitted if one fails.",
                QMessageBox.StandardButton.Cancel | QMessageBox.StandardButton.Yes, QMessageBox.StandardButton.Cancel)
            if ans != QMessageBox.StandardButton.Yes:
                return
            if getattr(self, "_prompter", None) is None:
                from ..remote_ui import GuiPrompter
                self._prompter = GuiPrompter(self)      # created here, on the UI thread; the worker only calls it

        def work(report, cancelled):
            out = ex.export_property(proj, s.proto, s.values, s.settings, s.ctx, files, prof, account,
                                     partition=part or "", log=report, env=env, **kw)
            if submit:
                from molforge.core.remote import bundle as rb

                from ..remote_ui import shared_session
                sess = shared_session(prof, self._prompter, f"MolForge is submitting {s.proto.id}'s bundles.")
                out["submitted"] = rb.submit_bundles(proj, sess, [j["job"] for j in out["jobs"]], log=report)
            return out

        def done(out):
            if submit:
                subs = out.get("submitted", [])
                ok = [i for i in subs if "error" in i] == []
                text = (f"Submitted {sum('error' not in i for i in subs)} of {len(out['jobs'])} job(s) to "
                        f"{prof.alias} ({out['SU_total']:.1f} SUs on {account}). The Jobs page follows them: Check "
                        "Bundle Jobs, then Fetch Finished Jobs.")
                if not ok:
                    err = next(i for i in subs if "error" in i)
                    text += (f" {err['job']} was not submitted: {err['error']}. The rest are exported in bundles/; "
                             "fix the cause and submit them from the Jobs page or with molforge submit-bundle.")
                set_status(self.result, "ok" if ok else "error", text)
                self.status.emit(text)
                self.state.files_changed.emit()
                return
            text = (f"Exported {len(out['jobs'])} bundle(s) to bundles/ ({out['SU_total']:.1f} SUs on {account}). "
                    "Follow README.txt in each folder; Fetch Results on the Jobs page brings them back.")
            set_status(self.result, "ok", text)
            self.status.emit(text)
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(proj.path("bundles"))))

        self._start(work, f"{verb} {s.proto.id}", done, "Exporting" + (" and submitting" if submit else ""))

    def run_noise_pilot(self) -> None:
        """The feasibility check's noise pilot here, now (ADR-0028 §4); the preflight then shows the measured SE."""
        s, proj = self.s, self.state.project
        files = self.replica_files()[0]
        if files is None:
            return

        def work(report, cancelled):
            return ex.feasibility_for(proj, s.proto, s.values, s.settings, files, s.n, log=report, ctx=s.ctx)

        def done(out):
            set_status(self.result, (out or {}).get("level", "info").replace("confirm", "warning"),
                       "Noise pilot recorded. " + ((out or {}).get("text") or ""))

        self._start(work, "Noise pilot", done, "Running the noise pilot here")

    def export_noise_pilot(self) -> None:
        s, proj, prof = self.s, self.state.project, self.profile()
        files = self.replica_files()[0]
        if prof is None or files is None:
            return
        account, part, skip = self.account.currentText().strip(), self.partition.currentData(), self.skip_value()
        env = self.lammps_env.currentData() or ""

        def work(report, cancelled):
            return ex.export_noise_pilot(proj, s.proto, s.values, s.settings, files, prof, account,
                                         partition=part or "", skip_smoke=skip, log=report, ctx=s.ctx, env=env)

        def done(out):
            text = (f"Exported the noise pilot ({out['cores']} cores, {out['SU']:.1f} SUs on {account}). When its "
                    "results are fetched, the feasibility check uses its measured noise.")
            set_status(self.result, "ok", text)
            self.status.emit(text)

        self._start(work, "Export noise pilot", done, "Exporting the noise pilot")

    def export_pilot(self) -> None:
        s, proj, prof = self.s, self.state.project, self.profile()
        files = self.replica_files()[0]
        if prof is None or files is None:
            return
        account, part, skip = self.account.currentText().strip(), self.partition.currentData(), self.skip_value()
        T = ex.pilot_temperature(s.proto, s.values)          # not T_high's 0 ("from Tg") as 0 K
        env, qtb = self.lammps_env.currentData() or "", str(s.values.get("thermostat", "")) == "qtb"

        def work(report, cancelled):
            return ex.export_pilot(proj, s.settings, s.ctx, files, prof, account, T, s.needs_exchange(),
                                   partition=part or "", skip_smoke=skip, log=report, env=env, qtb=qtb,
                                   prob=ex.pilot_probability(s.proto, s.values, T))

        def done(out):
            text = (f"Exported the pilot ({', '.join(str(o['cores']) for o in out)} cores, "
                    f"{sum(o['SU'] for o in out):.1f} SUs on {account}). When its results are fetched, the cost "
                    "projection uses the measured speeds.")
            set_status(self.result, "ok", text)
            self.status.emit(text)

        self._start(work, "Export pilot", done, "Exporting the pilot")

    # ---- replica networks
    def _missing(self) -> list[int]:
        return [r["k"] for r in self.replicas_list() if not r["files"] and not r.get("pending")]

    def _params_ref(self) -> str:
        return self.state.files.params.read_text(encoding="utf-8")

    def build_here(self) -> None:
        s, proj, todo, ref = self.s, self.state.project, self._missing(), self._params_ref()

        def work(report, cancelled):
            done = []
            for k in todo:
                if cancelled():
                    break
                report(f"network of replica {k}: packing and curing here")
                done.append(nets.build_here(proj, s.spec, k, s.settings.data_file, s.settings.params_file, ref,
                                            log=report))
            return done

        def done(out):
            set_status(self.result, "ok", "; ".join(f"replica {e['k']}: {e['source']}" for e in out) or "nothing built")

        self._start(work, "Build replica networks", done, f"Building {len(todo)} network(s) here")

    def export_cures(self) -> None:
        from molforge.core.remote.scheduler import Resources
        s, proj, prof, todo = self.s, self.state.project, self.profile(), self._missing()
        account = self.account.currentText().strip()
        if prof is None or not account:
            set_status(self.result, "warning", "Choose a cluster and the allocation to charge first.")
            return
        res = Resources(partition=self.partition.currentData() or "", nodes=1, ntasks=8, cpus_per_task=1, gpus=0,
                        walltime_min=240, account=account)
        su = res.walltime_min / 60 * res.ntasks

        est = (f"at most {su:.0f} SUs (the wall-time limit of {res.walltime_min} min x {res.ntasks} cores; the cure's "
               "speed is not measured yet)")

        def work(report, cancelled):
            return [nets.export_cure(proj, s.spec, k, prof, res, s.settings.data_file, s.settings.params_file,
                                     estimate=est, su=su, log=report) for k in todo]

        def done(out):
            text = (f"Exported {len(out)} cure bundle(s) ({', '.join(b.job.id for b in out)}), {est} each on {account}. "
                    "Fetch Results on the Jobs page stores each network.")
            set_status(self.result, "ok", text)
            self.status.emit(text)

        self._start(work, "Export cure bundles", done, "Exporting the cures")

    def add_from_file(self) -> None:
        from molforge.core.io.cjson import read_cjson
        s, proj, todo = self.s, self.state.project, self._missing()
        if not todo:
            return
        path, _ = QFileDialog.getOpenFileName(self, f"Network for replica {todo[0]}", str(proj.root),
                                              "MolForge structure (*.cjson)")
        if not path:
            return
        ref = self._params_ref()

        def work(report, cancelled):
            prep = nets.prepare(proj, s.spec, report)
            return nets.add(proj, todo[0], read_cjson(path), prep.ff, s.settings.data_file, s.settings.params_file,
                            f"from {Path(path).name}", ref)

        self._start(work, "Add replica network", lambda e: set_status(self.result, "ok",
                                                                      f"replica {e['k']}: {e['source']}"),
                    "Adding the network")
