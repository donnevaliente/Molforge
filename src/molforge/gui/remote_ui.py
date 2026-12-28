"""Cluster UI (ADR-0018): the GUI prompter, the Add Cluster sheet and the cluster list.

Threading rule: every remote call runs in a TaskCenter worker, never on the UI thread. Prompts
arrive from asyncssh's executor threads and are marshalled to the UI thread with a blocking queued
signal, so the network thread waits for the person's answer while the window stays responsive.
"""
from __future__ import annotations

import threading
from pathlib import Path

from PySide6.QtCore import QObject, Qt, Signal, Slot
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QMessageBox,
    QPlainTextEdit,
    QRadioButton,
    QSpinBox,
    QStackedWidget,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from molforge.core.remote import detect, keys, secrets
from molforge.core.remote.connection import RemoteSession, session_for
from molforge.core.remote.profile import (
    ALIAS_RE,
    ClusterProfile,
    Hop,
    host_problem,
    list_profiles,
    lookup_problem,
    molforge_home,
    parse_destination,
)

from .widgets.common import button, label, set_status


# --------------------------------------------------------------------------- prompter
class GuiPrompter(QObject):
    """Implements ``core.remote.connection.Prompter`` with native dialogs on the UI thread."""

    _ask = Signal(object)          # a request dict; handled on the UI thread, blocking the caller

    def __init__(self, parent_widget: QWidget, context: str = ""):
        super().__init__()
        self.parent_widget = parent_widget
        self.context = context      # e.g. "MolForge is checking your running jobs on hpc1"
        self._ask.connect(self._on_ask, Qt.ConnectionType.BlockingQueuedConnection)

    def _request(self, kind: str, **kw):
        req = {"kind": kind, **kw, "result": None}
        if threading.current_thread() is threading.main_thread():
            self._on_ask(req)
        else:
            self._ask.emit(req)
        return req["result"]

    # Prompter protocol (called from network threads)
    def confirm_host_key(self, host, port, key_type, fingerprint):
        return bool(self._request("host", host=host, port=port, key_type=key_type, fingerprint=fingerprint))

    def ask_password(self, user, host, prompt):
        return self._request("password", user=user, host=host, prompt=prompt)

    def ask_kbdint(self, host, name, instructions, prompts):
        return self._request("kbdint", host=host, name=name, instructions=instructions, prompts=prompts)

    def ask_passphrase(self, key_path):
        return self._request("passphrase", key_path=key_path)

    @Slot(object)
    def _on_ask(self, req):
        k = req["kind"]
        if k == "host":
            m = QMessageBox(self.parent_widget)
            m.setIcon(QMessageBox.Icon.Question)
            m.setWindowTitle("Trust This Server?")
            m.setText(f"MolForge has not connected to {req['host']} (port {req['port']}) before.")
            m.setInformativeText(f"Its {req['key_type']} host key fingerprint is\n\n{req['fingerprint']}\n\n"
                                 "Compare it with the fingerprint your cluster documents or your admins give you. "
                                 "MolForge remembers it and will refuse to connect if it ever changes.")
            trust = m.addButton("Trust and Connect", QMessageBox.ButtonRole.AcceptRole)
            m.addButton(QMessageBox.StandardButton.Cancel)
            m.exec()
            req["result"] = m.clickedButton() is trust
        elif k in ("password", "passphrase"):
            d = SecretDialog(self.parent_widget, "Password" if k == "password" else "Key Passphrase",
                             req.get("prompt") or f"Passphrase for {req.get('key_path')}", self.context)
            req["result"] = d.value() if d.exec() == QDialog.DialogCode.Accepted else None
        elif k == "kbdint":
            d = KbdIntDialog(self.parent_widget, req["host"], req["name"], req["instructions"], req["prompts"],
                             self.context)
            req["result"] = d.values() if d.exec() == QDialog.DialogCode.Accepted else None


class SecretDialog(QDialog):
    def __init__(self, parent, title, prompt, context=""):
        super().__init__(parent)
        self.setWindowTitle(title)
        v = QVBoxLayout(self)
        if context:
            v.addWidget(label(context, "secondary"))
        v.addWidget(QLabel(prompt))
        self.edit = QLineEdit()
        self.edit.setEchoMode(QLineEdit.EchoMode.Password)
        self.edit.setAccessibleName(prompt)
        v.addWidget(self.edit)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)

    def value(self) -> str:
        return self.edit.text()


class KbdIntDialog(QDialog):
    """Keyboard-interactive / MFA prompts, relayed verbatim from the server (e.g. Duo)."""

    def __init__(self, parent, host, name, instructions, prompts, context=""):
        super().__init__(parent)
        self.setWindowTitle(f"Sign In to {host}")
        v = QVBoxLayout(self)
        if context:
            v.addWidget(label(context, "secondary"))
        for txt in (name, instructions):
            if txt:
                lab = QLabel(txt)
                lab.setWordWrap(True)
                v.addWidget(lab)
        f = QFormLayout()
        self.edits = []
        for p, echo in prompts:
            e = QLineEdit()
            e.setEchoMode(QLineEdit.EchoMode.Normal if echo else QLineEdit.EchoMode.Password)
            e.setAccessibleName(p)
            f.addRow(p.strip(), e)
            self.edits.append(e)
        v.addLayout(f)
        v.addWidget(label("Answers go only to the server. MolForge never stores one-time passcodes.", "caption"))
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)

    def values(self) -> list[str]:
        return [e.text() for e in self.edits]


# --------------------------------------------------------------------------- Add Cluster sheet
class AddClusterDialog(QDialog):
    """Connection → Authentication → Connect & detect (background) → Review & save."""

    finished_profile = Signal(object)

    def __init__(self, parent, tasks, existing: ClusterProfile | None = None):
        super().__init__(parent)
        self.tasks = tasks
        self.setWindowTitle("Add Cluster" if existing is None else f"Edit Cluster {existing.alias}")
        self.resize(640, 560)
        self.profile: ClusterProfile | None = existing
        self.prompter = GuiPrompter(self, "MolForge is setting up this cluster.")
        v = QVBoxLayout(self)
        self.stack = QStackedWidget()
        v.addWidget(self.stack, 1)
        self.status = label("", "secondary")
        self.status.setWordWrap(True)
        v.addWidget(self.status)
        nav = QHBoxLayout()
        self.back_btn = button("Back")
        self.back_btn.clicked.connect(lambda: self._go(self.stack.currentIndex() - 1))
        self.next_btn = button("Continue", "prominent")
        self.next_btn.clicked.connect(self._next)
        cancel = button("Cancel")
        cancel.clicked.connect(self.reject)
        nav.addWidget(cancel)
        nav.addStretch(1)
        nav.addWidget(self.back_btn)
        nav.addWidget(self.next_btn)
        v.addLayout(nav)
        self._page_connection(existing)
        self._page_auth(existing)
        self._page_review()
        self._go(0)

    # ---- pages
    def _page_connection(self, p):
        w = QWidget()
        f = QFormLayout(w)
        f.addRow(label("Connection", "title"))
        self.alias = QLineEdit(p.alias if p else "")
        self.alias.setPlaceholderText("a short name, e.g. hpc1")
        self.host = QLineEdit(p.host if p else "")
        self.host.setPlaceholderText("login node, e.g. login.cluster.example.edu (user@host also works)")
        self.port = QSpinBox()
        self.port.setRange(1, 65535)
        self.port.setValue(p.port if p else 22)
        self.user = QLineEdit(p.user if p else "")
        self.jump = QLineEdit(", ".join(f"{h.user}@{h.host}:{h.port}" for h in p.jump) if p else "")
        self.jump.setPlaceholderText("optional: user@gateway[:port], comma-separated for a chain")
        self.sched = QComboBox()
        self.sched.addItem("Detect automatically", "")
        from molforge.core.remote.scheduler import choices
        for text, key in choices():                     # SLURM, PBS and any enabled scheduler plugin
            self.sched.addItem(text, key)
        for lab_, wdg in (("Name", self.alias), ("Host", self.host), ("Port", self.port), ("User name", self.user),
                          ("Jump host", self.jump), ("Scheduler", self.sched)):
            wdg.setAccessibleName(lab_)
            f.addRow(lab_, wdg)
        f.addRow(label("Nothing about your cluster is built into MolForge: everything comes from this form and "
                       "from read-only detection after you sign in.", "caption"))
        self.stack.addWidget(w)

    def _page_auth(self, p):
        w = QWidget()
        v = QVBoxLayout(w)
        v.addWidget(label("Authentication", "title"))
        self.auth_gen = QRadioButton("Create a new ed25519 key for MolForge and install it on the cluster (recommended)")
        self.auth_imp = QRadioButton("Use an existing private key")
        self.auth_agent = QRadioButton("Use the SSH agent")
        self.auth_pw = QRadioButton("Password and MFA only (ask every session)")
        (self.auth_imp if p and p.key_path else self.auth_gen).setChecked(True)
        for rb in (self.auth_gen, self.auth_imp, self.auth_agent, self.auth_pw):
            v.addWidget(rb)
        row = QHBoxLayout()
        self.key_path = QLineEdit(p.key_path if p else "")
        self.key_path.setPlaceholderText("path to an OpenSSH private key")
        browse = button("Choose…")
        browse.clicked.connect(self._choose_key)
        row.addWidget(self.key_path, 1)
        row.addWidget(browse)
        v.addLayout(row)
        self.passphrase = QLineEdit()
        self.passphrase.setEchoMode(QLineEdit.EchoMode.Password)
        self.passphrase.setPlaceholderText("optional passphrase for the new key (stored in Windows Credential Manager)")
        v.addWidget(self.passphrase)
        self.remember_pw = QCheckBox("Remember my password in Windows Credential Manager")
        v.addWidget(self.remember_pw)
        v.addWidget(label("You sign in once (password and, if your cluster uses it, Duo or another one-time code). "
                          "MolForge keeps one connection open for the session, so you are not asked again until it "
                          "drops. One-time codes are never stored.", "caption"))
        v.addStretch(1)
        self.stack.addWidget(w)

    def _page_review(self):
        w = QWidget()
        v = QVBoxLayout(w)
        v.addWidget(label("Review", "title"))
        f = QFormLayout()
        self.r_sched = QLabel("—")
        self.r_workdir = QLineEdit()
        self.r_lmp_mod = QComboBox()
        self.r_lmp_mod.setEditable(True)
        self.r_lmp_exe = QLineEdit()
        self.r_launcher = QComboBox()
        self.r_launcher.addItems(["srun", "mpirun", ""])
        f.addRow("Scheduler", self.r_sched)
        f.addRow("Remote work folder", self.r_workdir)
        f.addRow("LAMMPS module", self.r_lmp_mod)
        f.addRow("LAMMPS executable", self.r_lmp_exe)
        f.addRow("Launcher", self.r_launcher)
        v.addLayout(f)
        self.r_parts = QTableWidget(0, 5)
        self.r_parts.setHorizontalHeaderLabels(["Partition", "Time limit (min)", "Nodes", "CPUs/node", "GPUs/node"])
        self.r_parts.verticalHeader().setVisible(False)
        self.r_parts.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        v.addWidget(self.r_parts, 1)
        self.r_lmp = label("", "caption")
        self.r_lmp.setWordWrap(True)
        v.addWidget(self.r_lmp)
        self.r_notes = QPlainTextEdit()
        self.r_notes.setReadOnly(True)
        self.r_notes.setMaximumHeight(90)
        v.addWidget(self.r_notes)
        redetect = button("Detect Again with This Module")
        redetect.clicked.connect(lambda: self._connect_and_detect(redetect_only=True))
        v.addWidget(redetect)
        self.stack.addWidget(w)

    # ---- navigation
    def _go(self, i):
        i = max(0, min(i, self.stack.count() - 1))
        self.stack.setCurrentIndex(i)
        self.back_btn.setEnabled(i > 0)
        self.next_btn.setText(("Continue", "Connect and Detect", "Save Cluster")[i])

    def _choose_key(self):
        f, _ = QFileDialog.getOpenFileName(self, "Choose private key", str(Path.home() / ".ssh"))
        if f:
            self.key_path.setText(f)
            self.auth_imp.setChecked(True)

    def _next(self):
        i = self.stack.currentIndex()
        if i == 0:
            err = self._validate_connection()
            if err:
                set_status(self.status, "error", err)
                return
            set_status(self.status, "", "")
            self._go(1)
        elif i == 1:
            self._connect_and_detect()
        else:
            self._save()

    def _validate_connection(self) -> str | None:
        if not ALIAS_RE.match(self.alias.text().strip()):
            return "Name: use letters, digits, '.', '_' or '-' (it becomes the profile file name)."
        # accept what people paste: user@host, host:port, ssh://..., or a whole 'ssh -p N user@host' command
        user, host, port = parse_destination(self.host.text())
        self.host.setText(host)
        if user and not self.user.text().strip():
            self.user.setText(user)
        if port:
            self.port.setValue(port)
        err = host_problem(host)
        if err:
            return err
        if not self.user.text().strip():
            return "Enter your user name on the cluster."
        for hop in [host] + [h.host for h in self._hops()]:
            err = host_problem(hop) or lookup_problem(hop)
            if err:
                return err + ("" if hop == host else " (jump host)")
        if self.profile is None and (molforge_home() / "clusters" / f"{self.alias.text().strip()}.toml").exists():
            return f"A cluster named {self.alias.text().strip()} already exists. Choose another name or edit it."
        return None

    def _hops(self) -> list[Hop]:
        out = []
        for part in [x.strip() for x in self.jump.text().split(",") if x.strip()]:
            u, _, hp = part.rpartition("@")
            h, _, pt = hp.partition(":")
            out.append(Hop(h, int(pt or 22), u or self.user.text().strip()))
        return out

    def _base_profile(self) -> ClusterProfile:
        p = ClusterProfile(alias=self.alias.text().strip(), host=self.host.text().strip(), port=self.port.value(),
                           user=self.user.text().strip(), jump=self._hops(), auth="password",
                           scheduler=self.sched.currentData() or "slurm")
        if self.auth_imp.isChecked():
            p.auth, p.key_path = "key", self.key_path.text().strip()
        elif self.auth_agent.isChecked():
            p.auth = "agent"
        return p

    def _connect_and_detect(self, redetect_only: bool = False):
        prof = self.profile if redetect_only and self.profile else self._base_profile()
        gen = self.auth_gen.isChecked() and not redetect_only
        phrase = self.passphrase.text() or None
        module = (self.r_lmp_mod.currentText().strip() or None) if redetect_only else None
        remember = self.remember_pw.isChecked()
        prompter = self.prompter
        self.next_btn.setEnabled(False)

        class _Remembering:
            """Wraps the GUI prompter; stores the password only if the person asked for it."""
            def __init__(self, base):
                self.base = base
            def __getattr__(self, n):
                return getattr(self.base, n)
            def ask_kbdint(self, host, name, instructions, prompts):
                ans = self.base.ask_kbdint(host, name, instructions, prompts)
                if remember and ans:
                    for (p, _e), a in zip(prompts, ans):
                        if "assword" in p:
                            secrets.put(prof.alias, "password", a)
                return ans
            def ask_password(self, user, host, prompt):
                pw = self.base.ask_password(user, host, prompt)
                if remember and pw:
                    secrets.put(prof.alias, "password", pw)
                return pw

        def work(report, cancelled):
            s = RemoteSession(prof, _Remembering(prompter))
            report("Signing in…")
            s.connect()
            notes = []
            if gen:
                report("Creating an ed25519 key…")
                path, pub = keys.generate(prof.alias, phrase)
                report("Installing the public key in ~/.ssh/authorized_keys…")
                added = keys.install(s, pub)
                prof.auth, prof.key_path = "key", str(path)
                notes.append("public key " + ("installed" if added else "was already installed"))
            elif prof.auth == "key" and prof.key_path and not redetect_only:
                added = keys.install(s, keys.public_key_of(prof.key_path, phrase))
                notes.append("public key " + ("installed" if added else "was already installed"))
            report("Detecting the scheduler, partitions, modules and LAMMPS (read-only)…")
            detect.detect(s, prof, module)
            if prof.auth == "key" and not redetect_only:
                report("Checking that the key works on its own…")
                ok = keys.verify_key_login(prof, prompter)
                notes.append("key-only sign-in works" if ok else
                             "key-only sign-in was refused: this cluster may require MFA on every sign-in")
            s.close()
            return prof, notes

        def done(res):
            self.next_btn.setEnabled(True)
            self.profile, notes = res
            self._fill_review(notes)
            self._go(2)
            set_status(self.status, "ok", "Connected and detected. Check the values, then save.")

        def failed(msg):
            self.next_btn.setEnabled(True)
            set_status(self.status, "error", msg.splitlines()[0])

        self.tasks.start(work, f"Add cluster {prof.alias}", lambda m: set_status(self.status, "info", str(m)), done, failed)

    def _fill_review(self, notes):
        p = self.profile
        self.r_sched.setText(f"{p.scheduler.upper()} {p.scheduler_version}")
        self.r_workdir.setText(p.workdir)
        self.r_lmp_mod.clear()
        self.r_lmp_mod.addItems(p.modules.get("lammps", []))
        if p.lammps.module_lines:
            self.r_lmp_mod.setCurrentText(p.lammps.module_lines[0].replace("module load ", ""))
        self.r_lmp_exe.setText(p.lammps.exe)
        self.r_launcher.setCurrentText(p.lammps.launcher)
        self.r_parts.setRowCount(len(p.partitions))
        for i, x in enumerate(p.partitions):
            for k, val in enumerate((x["name"] + (" (default)" if x.get("default") else ""), x.get("timelimit_min"),
                                     x.get("nodes"), x.get("cpus"), x.get("gpus_per_node"))):
                self.r_parts.setItem(i, k, QTableWidgetItem("—" if val is None else str(val)))
        self.r_parts.resizeColumnsToContents()
        li = p.lammps
        self.r_lmp.setText(f"LAMMPS {li.version or 'not found'} · accelerators {', '.join(li.accelerators) or '—'}"
                           f"{' (KOKKOS GPU)' if li.kokkos_gpu else ''} · GPU API {li.gpu_api or '—'} · "
                           f"{sum(len(x) for x in li.styles.values())} styles · GPU partitions "
                           f"{', '.join(p.gpu_partitions) or '—'}")
        self.r_notes.setPlainText("\n".join([*notes, *p.notes]) or "No problems during detection.")

    def _save(self):
        p = self.profile
        if p is None:
            return
        p.workdir = self.r_workdir.text().strip()
        mod = self.r_lmp_mod.currentText().strip()
        p.lammps.module_lines = [f"module load {mod}"] if mod else []
        p.lammps.exe = self.r_lmp_exe.text().strip() or "lmp"
        p.lammps.launcher = self.r_launcher.currentText()
        if not p.workdir:
            set_status(self.status, "error", "Set the remote work folder (an absolute POSIX path).")
            return
        p.save()
        self.finished_profile.emit(p)
        self.accept()


# --------------------------------------------------------------------------- cluster list
class ClustersDialog(QDialog):
    def __init__(self, parent, tasks, on_changed=None):
        super().__init__(parent)
        self.tasks, self.on_changed = tasks, on_changed
        self.setWindowTitle("Clusters")
        self.resize(560, 360)
        v = QVBoxLayout(self)
        self.list = QListWidget()
        v.addWidget(self.list, 1)
        row = QHBoxLayout()
        add = button("Add Cluster…", "prominent")
        add.clicked.connect(self._add)
        edit = button("Edit / Detect Again…")
        edit.clicked.connect(self._edit)
        envs = button("LAMMPS Environments…", tooltip="The cluster's LAMMPS builds: module, conda and custom; "
                                                         "build kits and probes")
        envs.clicked.connect(self._envs)
        rm = button("Remove", "destructive")
        rm.clicked.connect(self._remove)
        for b in (add, edit, envs, rm):
            row.addWidget(b)
        row.addStretch(1)
        v.addLayout(row)
        v.addWidget(label(f"Profiles are plain TOML files in {molforge_home() / 'clusters'}; credentials live in the "
                          "OS keyring.", "caption"))
        self.refresh()

    def refresh(self):
        self.list.clear()
        for p in list_profiles():
            self.list.addItem(p.label())
            self.list.item(self.list.count() - 1).setData(Qt.ItemDataRole.UserRole, p.alias)

    def _current(self) -> ClusterProfile | None:
        it = self.list.currentItem()
        return ClusterProfile.load(it.data(Qt.ItemDataRole.UserRole)) if it else None

    def _changed(self, *_):
        self.refresh()
        if self.on_changed:
            self.on_changed()

    def _add(self):
        d = AddClusterDialog(self, self.tasks)
        d.finished_profile.connect(self._changed)
        d.exec()

    def _edit(self):
        p = self._current()
        if p:
            d = AddClusterDialog(self, self.tasks, existing=p)
            d.finished_profile.connect(self._changed)
            d.exec()

    def _envs(self):
        p = self._current()
        if p:
            from .envs_ui import EnvironmentsDialog
            EnvironmentsDialog(self, p).exec()
            self._changed()

    def _remove(self):
        p = self._current()
        if not p:
            return
        ans = QMessageBox.warning(self, "Remove Cluster?",
                                  f"Remove the profile {p.alias}? Its key file and your jobs on the cluster are not "
                                  "touched; stored passwords for it are deleted from the keyring.",
                                  QMessageBox.StandardButton.Cancel | QMessageBox.StandardButton.Discard,
                                  QMessageBox.StandardButton.Cancel)
        if ans == QMessageBox.StandardButton.Discard:
            p.path.unlink(missing_ok=True)
            for kind in ("password", "key-passphrase"):
                secrets.delete(p.alias, kind)
            self._changed()


def shared_session(profile: ClusterProfile, prompter: GuiPrompter, context: str):
    """The session for a profile. ``prompter`` must have been created on the UI thread (it is a QObject
    whose blocking queued slot runs there); ``context`` says why a sign-in is needed."""
    prompter.context = context
    return session_for(profile, prompter)
