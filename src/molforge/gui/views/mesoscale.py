"""Build › Mesoscale (Coarse-Graining)… (ADR-0054 §7): the coarse-graining steps in one window.

Each step is one of the ``molforge cg-*`` commands. Its form is made from the command's own options (their types,
defaults and help), so the window and the command line can't drift apart, and the window shows the exact command it
runs (copy it to run the step elsewhere, or to put it in a script). A step runs as its own process: a fit that
takes hours leaves the window free, its output streams into the log, and Cancel stops it and the LAMMPS it started.

:func:`fields` and :func:`argv` do the work from plain values, so they are tested without widgets.
"""
from __future__ import annotations

import re
import shlex
from dataclasses import dataclass
from pathlib import Path

from PySide6.QtCore import QProcess, QProcessEnvironment, Qt
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QDialog,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLineEdit,
    QListWidget,
    QPlainTextEdit,
    QScrollArea,
    QSplitter,
    QVBoxLayout,
    QWidget,
)

from molforge.core import tools

from ..widgets.common import button, label, set_status

# (command, title, what the step is for); the order is the workflow's
STEPS = (
    ("cg-target", "1  Targets",
     "Map an atomistic run to beads and store what the CG model must reproduce: the bead RDFs, the bond, angle and "
     "dihedral distributions, the pressure, chain size and the bead dynamics. Pick a built-in mapping (one bead per "
     "isoprene unit, 2:1 polystyrene, the EGDGE–HMDA network) or a mapping file."),
    ("cg-ibi", "2  Fit (IBI)",
     "Iterative Boltzmann inversion: CG runs of the target box, each followed by an update of the pair tables, until "
     "every RDF and the pressure match. Fixed density matches the compressibility instead (for big boxes and "
     "scattering); MolForge refuses a constant-pressure run with such a model."),
    ("cg-check", "3  Check",
     "A longer run of the converged model: RDFs, density at constant pressure, chain size, and how much faster the "
     "CG beads move than the atomistic ones (the time scaling). Another folder's potentials test transferability."),
    ("cg-saxs", "4  Scattering",
     "I(q) of the CG run at low q (X-ray or neutron, with deuterated bead types), against the atomistic run with "
     "--compare: the compressibility check."),
    ("cg-melt", "5  Big melt",
     "Long chains grown from the model's distributions, placed at random, pushed apart and run: chain size, "
     "internal distances, and frames for cg-ppa, cg-saxs and cg-backmap."),
    ("cg-ppa", "6  Entanglements",
     "Primitive path analysis of a big melt: N_e and M_e by the classical and the modified-coil estimators."),
    ("cg-backmap", "7  Back to atoms",
     "A big-melt frame rebuilt as atoms with the atomistic run's force field (one or more beads per unit, e.g. "
     "NR 1:1, PS 2:1): fragments placed on the beads, held "
     "while the nonbonded terms are switched on, then NVT and NPT. The check compares chain size with the CG melt "
     "and the bonded terms and density with the atomistic run."),
    ("cg-dpd", "8  DPD blend",
     "Groot–Warren DPD of a two-component blend with χ from molforge chi: the composition structure factor against "
     "ideal mixing and the RPA."),
    ("cg-dpd-report", "9  DPD report",
     "A finished DPD blend, here or copied back from a cluster: S(q) against ideal mixing and the RPA, the chains' "
     "diffusion time Rg²/D, and S and the composition spread against time, which tell an equilibrated blend from "
     "one still de-mixing."),
)


@dataclass
class Field:
    name: str                     # the click parameter name
    flag: str | None              # "--opt" (None for an argument)
    kind: str                     # path, int, float, bool, text
    default: object
    help: str
    required: bool
    argument: bool
    off_flag: str | None = None   # for --x/--no-x options


def _command(name: str):
    import typer.main

    from molforge.cli import app
    grp = typer.main.get_command(app)
    cmd = grp.commands.get(name) if hasattr(grp, "commands") else None
    if cmd is None:
        raise KeyError(f"no command {name!r}")
    return cmd


def _kind(p) -> str:
    """path, int, float, bool or text, from the parameter's Python annotation (Typer 0.2x keeps it in
    ``type_descriptor``; older Typer only has Click's ``type``)."""
    if getattr(p, "is_flag", False):
        return "bool"
    ann = getattr(getattr(p, "type_descriptor", None), "annotation", None)
    if ann is None:
        t = type(getattr(p, "type", None)).__name__.lower()
        ann = {"intparamtype": int, "floatparamtype": float, "boolparamtype": bool, "path": Path}.get(t, str)
    if isinstance(ann, type) and issubclass(ann, Path):
        return "path"
    return {int: "int", float: "float", bool: "bool"}.get(ann, "text")


def fields(name: str) -> list[Field]:
    """The command's parameters, in order, as form fields."""
    out = []
    for p in _command(name).params:
        if p.name == "help":
            continue
        kind = _kind(p)
        if getattr(p, "param_type_name", "") == "argument":
            out.append(Field(p.name, None, kind, p.default, getattr(p, "help", "") or "", bool(p.required), True))
        else:
            flag = max(p.opts, key=len)
            off = p.secondary_opts[0] if getattr(p, "secondary_opts", None) else None
            out.append(Field(p.name, flag, kind, p.default, p.help or "", bool(p.required), False, off))
    return out


def argv(name: str, values: dict) -> list[str]:
    """The command's arguments from the form's values (``values[field.name]``; text, numbers or booleans). Options
    left blank, or at their default, are left out, so the command reads as someone would type it."""
    out = [name]
    for f in fields(name):
        v = values.get(f.name)
        if f.argument:
            if v in (None, ""):
                if f.required:
                    raise ValueError(f"{f.name.replace('_', ' ')} is needed")
                continue
            out.append(str(v))
            continue
        if f.kind == "bool":
            want = bool(v)
            if want != bool(f.default):
                if want:
                    out.append(f.flag)
                elif f.off_flag:
                    out.append(f.off_flag)
            continue
        if v in (None, ""):
            if f.required:
                raise ValueError(f"{f.flag} is needed")
            continue
        sv = str(v).strip()
        if f.default is not None and not f.required and sv == _text(f.default):
            continue
        out += [f.flag, sv]
    return out


def _text(v) -> str:
    if isinstance(v, float):
        return f"{v:g}"
    return "" if v is None else str(v)


def shown(args: list[str]) -> str:
    """The command as typed in a terminal."""
    return "molforge " + " ".join(shlex.quote(a) if a else "''" for a in args)


class MesoscaleDialog(QDialog):
    """The Mesoscale window (non-modal)."""

    def __init__(self, theme, parent=None, folder: str | None = None):
        super().__init__(parent)
        self.theme = theme
        self.setWindowTitle("Mesoscale (Coarse-Graining)")
        self.setWindowFlag(Qt.WindowType.WindowMaximizeButtonHint, True)
        self.resize(1180, 780)
        self.proc: QProcess | None = None
        self.editors: dict[str, dict] = {}
        root = QVBoxLayout(self)
        top = QHBoxLayout()
        top.addWidget(label("Working folder"))
        # without a project: the installed app starts in its own program folder, where nothing can be written
        self.cwd = QLineEdit(folder or str(Path.home() if tools.frozen() else Path.cwd()))
        self.cwd.setToolTip("Relative paths in the forms are read from here, and the commands run here")
        top.addWidget(self.cwd, 1)
        pick = button("Choose…")
        pick.clicked.connect(lambda: self._pick_dir(self.cwd))
        top.addWidget(pick)
        root.addLayout(top)
        split = QSplitter()
        root.addWidget(split, 1)
        self.steps = QListWidget()
        for _, title, _ in STEPS:
            self.steps.addItem(title)
        self.steps.setMaximumWidth(220)
        split.addWidget(self.steps)
        right = QWidget()
        rv = QVBoxLayout(right)
        self.about = label("")
        self.about.setWordWrap(True)
        rv.addWidget(self.about)
        self.scroll = QScrollArea()
        self.scroll.setWidgetResizable(True)
        rv.addWidget(self.scroll, 2)
        cmd_row = QHBoxLayout()
        self.cmd = QLineEdit()
        self.cmd.setReadOnly(True)
        self.cmd.setToolTip("The same step from a terminal")
        cmd_row.addWidget(self.cmd, 1)
        copy = button("Copy")
        copy.clicked.connect(lambda: QApplication.clipboard().setText(self.cmd.text()))
        cmd_row.addWidget(copy)
        rv.addLayout(cmd_row)
        runs = QHBoxLayout()
        self.run_btn = button("Run", "primary")
        self.run_btn.clicked.connect(self.run)
        self.cancel_btn = button("Cancel")
        self.cancel_btn.setEnabled(False)
        self.cancel_btn.clicked.connect(self.cancel)
        self.status = label("")
        runs.addWidget(self.run_btn)
        runs.addWidget(self.cancel_btn)
        runs.addWidget(self.status, 1)
        rv.addLayout(runs)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(20000)
        rv.addWidget(self.log, 3)
        split.addWidget(right)
        split.setStretchFactor(1, 1)
        self.forms: dict[str, QWidget] = {}
        self.steps.currentRowChanged.connect(self._show_step)
        self.steps.setCurrentRow(0)

    # ---- forms
    def _step(self) -> str:
        return STEPS[max(0, self.steps.currentRow())][0]

    def _show_step(self, row: int) -> None:
        name, _, about = STEPS[row]
        self.about.setText(about)
        if name not in self.forms:
            self.forms[name] = self._form(name)
        self.scroll.takeWidget()               # the previous step's form stays in self.forms, filled in
        self.scroll.setWidget(self.forms[name])
        self._update_cmd()

    def _form(self, name: str) -> QWidget:
        w = QWidget()
        f = QFormLayout(w)
        eds: dict = {}
        for fd in fields(name):
            title = fd.name.replace("_", " ") if fd.argument else fd.flag.lstrip("-").replace("-", " ")
            if fd.required or fd.argument:
                title += " *"
            if fd.kind == "bool":
                e = QCheckBox(fd.help[:90])
                e.setChecked(bool(fd.default))
                e.toggled.connect(self._update_cmd)
                f.addRow(title, e)
            else:
                e = QLineEdit(_text(fd.default) if fd.default not in (None, "") else "")
                e.setPlaceholderText("" if fd.default not in (None, "") else ("required" if fd.required
                                                                               else "default"))
                e.textChanged.connect(self._update_cmd)
                if fd.kind == "path":
                    row = QWidget()
                    h = QHBoxLayout(row)
                    h.setContentsMargins(0, 0, 0, 0)
                    h.addWidget(e, 1)
                    b = button("…")
                    b.setToolTip("Choose a folder")
                    b.clicked.connect(lambda _=False, e=e: self._pick_dir(e))
                    h.addWidget(b)
                    f.addRow(title, row)
                else:
                    f.addRow(title, e)
            e.setToolTip(fd.help)
            eds[fd.name] = e
        self.editors[name] = eds
        return w

    def values(self, name: str | None = None) -> dict:
        name = name or self._step()
        out = {}
        for k, e in self.editors.get(name, {}).items():
            out[k] = e.isChecked() if isinstance(e, QCheckBox) else e.text()
        return out

    def _update_cmd(self, *_):
        name = self._step()
        if name not in self.editors:
            return
        try:
            self.cmd.setText(shown(argv(name, self.values(name))))
            self.run_btn.setEnabled(self.proc is None)
        except ValueError as e:
            self.cmd.setText(f"(not ready: {e})")
            self.run_btn.setEnabled(False)

    def _pick_dir(self, edit: QLineEdit) -> None:
        d = QFileDialog.getExistingDirectory(self, "Choose a folder", edit.text() or self.cwd.text())
        if d:
            edit.setText(d)

    # ---- running
    def run(self) -> None:
        name = self._step()
        try:
            args = argv(name, self.values(name))
        except ValueError as e:
            set_status(self.status, "error", str(e))
            return
        cwd = Path(self.cwd.text() or ".")
        if not cwd.is_dir():
            set_status(self.status, "error", f"no folder {cwd}")
            return
        cmd = tools.module_cmd("molforge.cli") + args
        p = QProcess(self)
        p.setWorkingDirectory(str(cwd))
        env = QProcessEnvironment.systemEnvironment()
        env.insert("PYTHONIOENCODING", "utf-8")
        env.insert("PYTHONUNBUFFERED", "1")
        p.setProcessEnvironment(env)
        p.setProcessChannelMode(QProcess.ProcessChannelMode.MergedChannels)
        p.readyReadStandardOutput.connect(lambda: self._read(p))
        p.finished.connect(lambda code, _status, p=p: self._finished(p, code))
        p.errorOccurred.connect(lambda e, p=p: self._not_started(p, e))
        self.log.appendPlainText(f"$ {shown(args)}")
        self.proc = p
        self.run_btn.setEnabled(False)
        self.cancel_btn.setEnabled(True)
        set_status(self.status, "info", f"running {name} …")
        p.start(cmd[0], cmd[1:])

    def _read(self, p: QProcess) -> None:
        text = bytes(p.readAllStandardOutput()).decode("utf-8", errors="replace")
        for ln in text.splitlines():
            # only Python's own library warnings are left out: MolForge's say something about the result
            if ln.strip() and not re.search(r"\.py:\d+: \w*Warning: |^\s*warnings\.warn\(", ln):
                self.log.appendPlainText(ln)

    def _not_started(self, p: QProcess, error) -> None:
        """A program that never started sends no ``finished``: without this the step stayed "running"."""
        if error == QProcess.ProcessError.FailedToStart:
            self.log.appendPlainText(p.errorString())
            self._finished(p, -1)

    def set_folder(self, folder: str) -> None:
        """The project opened since: the next step works there, not in the project the window was opened with."""
        if self.proc is None:
            self.cwd.setText(folder)

    def _finished(self, p: QProcess, code: int) -> None:
        self._read(p)
        cancelled = getattr(p, "_cancelled", False)
        self.proc = None
        self.cancel_btn.setEnabled(False)
        self._update_cmd()
        if cancelled:
            set_status(self.status, "warning", "cancelled")
        elif code == 0:
            set_status(self.status, "ok", "done")
        else:
            set_status(self.status, "error", f"stopped with exit code {code}: see the log")
        self.log.appendPlainText("")

    def cancel(self) -> None:
        """Stop the step and every process it started (LAMMPS runs as a child)."""
        p = self.proc
        if p is None:
            return
        p._cancelled = True
        if p.processId():
            tools.kill_tree(int(p.processId()))
        p.kill()

    def closeEvent(self, ev):
        if self.proc is not None:
            self.cancel()
        super().closeEvent(ev)
