"""Window › Python Console (Phase 5.2): IPython in this process, sharing the live window.

The console runs an in-process IPython kernel (qtconsole + ipykernel, BSD-3), so code typed there works on the same
objects as the window: the project, the molecule and its undo stack, the box, the protocol and the Analyze page's
pipeline. ``mf`` (a ``ConsoleSession``) is the way in; the names ``project``, ``molecule``, ``box``, ``protocol`` and
``pipeline`` are re-bound whenever the window changes them, and ``api`` is ``molforge.api``.

- Edits go through the molecule's undo stack: ``with mf.edit("rename"): molecule.name = "etoh"``; **Edit › Undo**
  reverts them like any edit made in the window.
- Code typed in the console runs on the window's thread, so long work goes to a background task with Cancel:
  ``t = mf.run(fn, ...)``, ``mf.pack(...)``, ``mf.compute(j)``; ``mf.wait(t)`` waits while the window stays
  responsive, and the task shows in Window › Activity.
- **Save Session as Script…** writes what was typed to ``<project>/scripts/console_<time>.py``.

If qtconsole or ipykernel cannot be loaded (a packaged build without them, decision 3 of docs/phase5.md), a smaller
console built on Python's ``code`` module takes its place with the same ``mf``.
"""
from __future__ import annotations

import contextlib
import dataclasses
import inspect
import io
import os
import time
import weakref
from pathlib import Path

from PySide6.QtCore import QCoreApplication, QEventLoop, Qt, QTimer, Signal
from PySide6.QtGui import QFont, QKeySequence, QShortcut
from PySide6.QtWidgets import (
    QApplication,
    QFileDialog,
    QHBoxLayout,
    QLineEdit,
    QPlainTextEdit,
    QVBoxLayout,
    QWidget,
)

from .widgets.common import button, label

BANNER = """MolForge Python console. Names: mf, project, molecule, box, protocol, pipeline, api.
  mf.build("CCO", "ethanol")             a molecule from SMILES (as Build Molecule)
  with mf.edit("label"): ...             an edit Edit > Undo reverts
  t = mf.pack([(molecule, 200)], density=0.7);  mf.wait(t)
  mf.open_job(folder); j = mf.add_modifier("RDF", cutoff=8.0); mf.wait(mf.compute(j)); mf.results(j)
  mf.run(fn, *args)                      any long function as a background task (Window > Activity, Cancel)
  help(mf)                               everything mf offers
"""


class ConsoleTask:
    """A background task started from the console. ``done``, ``result`` and ``error`` say how it ended;
    ``cancel()`` asks it to stop; ``mf.wait(task)`` waits for it (the window keeps responding)."""

    def __init__(self, task, name: str):
        self.task, self.name = task, name
        self.done, self.result, self.error = False, None, None
        task.signals.finished.connect(self._finished)
        task.signals.failed.connect(self._failed)

    def _finished(self, res):
        self.result, self.done = res, True

    def _failed(self, msg):
        self.error, self.done = msg, True

    def cancel(self):
        self.task.cancel()

    def __repr__(self):
        state = "running" if not self.done else ("failed: " + self.error.splitlines()[0] if self.error else "done")
        return f"<task {self.name!r}: {state}>"


class ConsoleSession:
    """``mf`` in the console: the live window's objects, and the actions that keep them consistent."""

    def __init__(self, window):
        self.window = window
        from molforge import api
        self.api = api

    # ---- the live objects (always current)
    @property
    def state(self):
        return self.window.state

    @property
    def project(self):
        return self.state.project

    @property
    def molecule(self):
        return self.state.molecule

    @property
    def box(self):
        return self.state.box

    @property
    def protocol(self):
        return self.state.protocol

    @property
    def undo_stack(self):
        return self.state.undo

    @property
    def analyze(self):
        return self.window.views[4]

    @property
    def pipeline(self):
        return self.analyze.pipeline

    def names(self) -> dict:
        return {"mf": self, "api": self.api, "project": self.project, "molecule": self.molecule, "box": self.box,
                "protocol": self.protocol, "pipeline": self.pipeline}

    # ---- molecules and edits
    def build(self, smiles: str, name: str = "molecule"):
        """A molecule from SMILES, made the current molecule (as Build Molecule does: a new molecule starts its
        own undo history)."""
        from molforge.core.build.rdkit_bridge import from_smiles
        s = from_smiles(smiles, name)
        self.state.set_molecule(s)
        return s

    def set_molecule(self, system):
        """Make ``system`` (a ``System``) the current molecule."""
        self.state.set_molecule(system)
        return system

    @contextlib.contextmanager
    def edit(self, label_: str = "console edit"):
        """``with mf.edit("label"): ...`` changes the current molecule as one undo step; the window redraws after."""
        if self.state.undo is None:
            raise RuntimeError("no molecule: build or open one first (mf.build)")
        with self.state.undo.edit(label_) as s:
            yield s
        # as a drawing edit on Build: the force-field assignment no longer fits the changed molecule
        self.state.typing = None
        self.state.typing_changed.emit()
        self.state.molecule_changed.emit()

    def undo(self):
        """Edit › Undo."""
        self.window.undo()

    def redo(self):
        """Edit › Redo."""
        self.window.redo()

    # ---- background work
    def run(self, fn, *args, name: str | None = None, **kwargs) -> ConsoleTask:
        """Run ``fn(*args, **kwargs)`` as a background task (Window › Activity, Cancel). If ``fn`` takes a
        ``cancelled`` argument it gets a function that says whether Cancel was pressed."""
        try:
            wants = "cancelled" in inspect.signature(fn).parameters
        except (TypeError, ValueError):
            wants = False

        def work(report, cancelled):
            return fn(*args, **kwargs, **({"cancelled": cancelled} if wants else {}))
        nm = name or getattr(fn, "__name__", "console task")
        return ConsoleTask(self.window.tasks.start(work, f"Console: {nm}"), nm)

    def wait(self, task: ConsoleTask, timeout: float | None = None):
        """Wait for a task while the window keeps responding; returns its result or raises its error."""
        t0 = time.monotonic()
        while not task.done:
            if timeout is not None and time.monotonic() - t0 > timeout:
                raise TimeoutError(f"{task.name} still running after {timeout} s")
            QCoreApplication.processEvents(QEventLoop.ProcessEventsFlag.AllEvents, 50)
            time.sleep(0.01)
        if task.error:
            raise RuntimeError(task.error)
        return task.result

    def pack(self, species, density: float | None = 0.7, edge: float | None = None, tolerance: float = 2.0,
             seed: int = 1234, forcefield: str = "gaff2", charges: str = "resp") -> ConsoleTask:
        """Pack a box as Pack Box does: ``species`` is a list of (System, count); untyped species are typed first
        with ``forcefield`` and ``charges``. The box becomes the window's box when the task ends."""
        from .views.pack_dialog import PackRequest, is_typed
        if edge is not None:
            density = None
        req = PackRequest(species=[(s, int(n)) for s, n in species], density=density, edge=edge,
                          tolerance=tolerance, seed=seed, ff_version=forcefield, charge_method=charges,
                          untyped=[s.name for s, _ in species if not is_typed(s)])
        t = self.window.views[0].start_pack(req)
        if t is None:
            raise RuntimeError(self.window.views[0].pack_status.text() or "the box was not packed")
        return ConsoleTask(t, "pack")

    # ---- analysis
    def open_job(self, folder):
        """Open a job folder on the Analyze page (as Open Job Folder)."""
        self.analyze.load(Path(folder))
        return self.pipeline

    def add_modifier(self, name: str, **settings) -> int:
        """Add modifier ``name`` (its class name, e.g. "RDF") with ``settings``; returns its index."""
        a = self.analyze
        if a.pipeline is None:
            raise RuntimeError("no trajectory: open a job folder first (mf.open_job)")
        from molforge.core.analysis.pipeline import MODIFIERS
        if name not in MODIFIERS:
            raise KeyError(f"no modifier {name!r}; one of {', '.join(sorted(MODIFIERS))}")
        a.add_modifier(name)
        j = a.selected
        if settings:
            a.replace_modifier(j, dataclasses.replace(a.pipeline.modifiers[j], **settings))
        return j

    def compute(self, j: int) -> ConsoleTask:
        """Compute whole-trajectory modifier ``j`` in the background (as Compute)."""
        t = self.analyze.compute(j)
        if t is None:
            raise RuntimeError(f"modifier {j} is not a whole-trajectory modifier, or is computing already")
        return ConsoleTask(t, f"compute {j}")

    def results(self, j: int) -> dict | None:
        """Modifier ``j``'s tables, once computed (None before)."""
        return self.pipeline.cached_results(j)

    def frame(self, i: int = 0):
        """Frame ``i`` through every per-frame modifier (runs here: fine for one frame)."""
        return self.pipeline.frame(i)

    def __repr__(self):
        p = self.project.root if self.project is not None else "no project"
        m = self.molecule.name if self.molecule is not None else "no molecule"
        return f"<MolForge session: {p}; molecule {m}; box {'yes' if self.box is not None else 'no'}>"


def save_session(lines: list[str], project, path: Path | None = None) -> Path:
    """Write the console inputs as a script (``<project>/scripts/console_<time>.py``)."""
    if path is None:
        if project is None:
            raise RuntimeError("no project open: choose where to save")
        path = project.path("scripts", f"console_{time.strftime('%Y%m%d-%H%M%S')}.py")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    head = ["# MolForge Python console session, saved " + time.strftime("%Y-%m-%d %H:%M"),
            "# Run it again in the console (Window > Python Console) with:  %run -i \"" + path.as_posix() + "\"",
            "# `mf` and the names project, molecule, box, protocol, pipeline, api come from the console.", ""]
    path.write_text("\n".join(head + [ln.rstrip() for ln in lines if ln.strip()]) + "\n", encoding="utf-8")
    return path


# --------------------------------------------------------------------------- the IPython console
_KERNEL = None          # one in-process kernel per process: IPython's shell is a singleton
_ACTIVE = None          # weak reference to the console window whose names the shell carries


def _kernel():
    global _KERNEL
    if _KERNEL is None:
        os.environ.setdefault("QT_API", "pyside6")
        os.environ.setdefault("PYDEVD_DISABLE_FILE_VALIDATION", "1")
        from qtconsole.inprocess import QtInProcessKernelManager
        km = QtInProcessKernelManager()
        km.start_kernel(show_banner=False)
        km.kernel.gui = "qt"
        kc = km.client()
        kc.start_channels()
        km.kernel.shell.events.register("post_run_cell", _after_cell)
        _KERNEL = (km, kc)
    return _KERNEL


def _after_cell(*_):
    """After every cell: re-bind the window's names (the Analyze page's pipeline, say, changes without a signal)."""
    w = _ACTIVE() if _ACTIVE is not None else None
    if w is not None:
        with contextlib.suppress(RuntimeError):      # the window was deleted
            w.push_names()


def shutdown_kernel() -> None:
    global _KERNEL
    if _KERNEL is not None:
        km, kc = _KERNEL
        with contextlib.suppress(Exception):
            kc.stop_channels()
            km.shutdown_kernel()
        _KERNEL = None


def ipython_available() -> bool:
    if os.environ.get("MOLFORGE_CONSOLE") == "plain":
        return False
    try:
        import ipykernel.inprocess  # noqa: F401
        import qtconsole.rich_jupyter_widget  # noqa: F401
        return True
    except Exception:
        return False


class ConsoleWindow(QWidget):
    """The console in its own window (Window › Python Console)."""
    closed = Signal()

    def __init__(self, window):
        super().__init__(window, Qt.WindowType.Window)
        self.setWindowTitle("Python Console")
        self.resize(820, 540)
        self.session = ConsoleSession(window)
        v = QVBoxLayout(self)
        v.setContentsMargins(8, 8, 8, 8)
        bar = QHBoxLayout()
        self.kind_lbl = label("", "caption")
        bar.addWidget(self.kind_lbl, 1)
        self.save_btn = button("Save Session as Script…", tooltip="Write what you typed to the project's scripts folder")
        self.save_btn.clicked.connect(self.save_dialog)
        bar.addWidget(self.save_btn)
        v.addLayout(bar)
        self.ipython = ipython_available()
        if self.ipython:
            self.kind_lbl.setText("IPython (in this process: it shares the window's project, molecule, box, "
                                  "pipeline and undo)")
            self.view = self._ipython_widget(window)
        else:
            self.kind_lbl.setText("Python console (qtconsole is not available: a simpler console with the same mf)")
            self.view = PlainConsole(self.session.names())
            self.view.after_cell = self.push_names
        v.addWidget(self.view, 1)
        st = window.state
        for sig in (st.project_changed, st.molecule_changed, st.box_changed, st.protocol_changed, st.job_changed):
            sig.connect(self.push_names)
        QShortcut(QKeySequence("Ctrl+W"), self, activated=self.close)

    def _ipython_widget(self, window):
        from qtconsole.rich_jupyter_widget import RichJupyterWidget
        km, kc = _kernel()
        w = RichJupyterWidget()
        w.kernel_manager, w.kernel_client = km, kc
        w.banner = BANNER
        dark = QApplication.palette().window().color().lightness() < 128
        w.set_default_style(colors="linux" if dark else "lightbg")
        km.kernel.shell.push(self.session.names())
        self.shell = km.kernel.shell
        global _ACTIVE
        _ACTIVE = weakref.ref(self)
        return w

    def push_names(self):
        names = self.session.names()
        if self.ipython:
            self.shell.push(names)
        else:
            self.view.namespace.update(names)

    last_error: str | None = None

    def execute(self, code: str):
        """Run ``code`` as if typed (tests, and the console's own actions). ``last_error`` holds the error it
        raised, or None."""
        if self.ipython:
            self.view.execute(code)
            QCoreApplication.processEvents()
            r = self.shell.last_execution_result
            err = (r.error_in_exec or r.error_before_exec) if r is not None else None
            self.last_error = f"{type(err).__name__}: {err}" if err is not None else None
            return self.shell.user_ns.get("_")
        out = self.view.push_code(code)
        self.last_error = self.view.last_error
        return out

    def namespace(self) -> dict:
        return self.shell.user_ns if self.ipython else self.view.namespace

    def inputs(self) -> list[str]:
        """What was typed in this console, in order."""
        if self.ipython:
            return [x for x in self.shell.history_manager.input_hist_raw[1:] if x.strip()][self._first_input:]
        return list(self.view.history)

    _first_input = 0

    def showEvent(self, e):
        if self.ipython and not getattr(self, "_shown", False):
            self._shown = True             # this session's inputs start here (the shell outlives a window)
            self._first_input = len([x for x in self.shell.history_manager.input_hist_raw[1:] if x.strip()])
        super().showEvent(e)

    def save(self, path: Path | None = None) -> Path:
        return save_session(self.inputs(), self.session.project, path)

    def save_dialog(self):
        proj = self.session.project
        start = str(proj.path("scripts")) if proj is not None else ""
        p, _ = QFileDialog.getSaveFileName(self, "Save Session as Script",
                                           str(Path(start) / f"console_{time.strftime('%Y%m%d-%H%M%S')}.py"),
                                           "Python (*.py)")
        if p:
            out = self.save(Path(p))
            self.kind_lbl.setText(f"Saved {out}")

    def closeEvent(self, e):
        self.closed.emit()
        super().closeEvent(e)


class PlainConsole(QWidget):
    """The fallback console on Python's ``code`` module: an output pane and an input line, the same namespace."""

    def __init__(self, namespace: dict):
        super().__init__()
        import code
        self.namespace = namespace
        self.last_error: str | None = None
        owner = self

        class _Interp(code.InteractiveConsole):
            def showtraceback(self):
                import sys
                owner.last_error = f"{type(sys.exc_info()[1]).__name__}: {sys.exc_info()[1]}"
                super().showtraceback()

            def showsyntaxerror(self, filename=None, **kw):
                import sys
                owner.last_error = f"SyntaxError: {sys.exc_info()[1]}"
                super().showsyntaxerror(filename, **kw)

        self.interp = _Interp(self.namespace)
        self.history: list[str] = []
        self._buffer: list[str] = []
        self.after_cell = None             # set by the console window: re-bind the window's names
        v = QVBoxLayout(self)
        v.setContentsMargins(0, 0, 0, 0)
        self.out = QPlainTextEdit()
        self.out.setReadOnly(True)
        mono = QFont("Consolas")
        mono.setStyleHint(QFont.StyleHint.Monospace)
        self.out.setFont(mono)
        self.out.setAccessibleName("Console output")
        self.out.setPlainText(BANNER)
        v.addWidget(self.out, 1)
        self.inp = QLineEdit()
        self.inp.setFont(mono)
        self.inp.setAccessibleName("Python input")
        self.inp.setPlaceholderText(">>> type Python, Return runs it")
        self.inp.returnPressed.connect(self._enter)
        v.addWidget(self.inp)
        QTimer.singleShot(0, self.inp.setFocus)

    def _enter(self):
        line = self.inp.text()
        self.inp.clear()
        self.push_code(line)

    def push_code(self, code: str):
        self.last_error = None
        out = io.StringIO()
        more = False
        for line in code.split("\n"):
            self.out.appendPlainText(("... " if self._buffer else ">>> ") + line)
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
                more = self.interp.push(line)
            self._buffer.append(line)
            if not more:
                self.history.append("\n".join(self._buffer).rstrip("\n"))
                self._buffer = []
                if self.after_cell is not None:
                    self.after_cell()
        text = out.getvalue()
        if text:
            self.out.appendPlainText(text.rstrip("\n"))
        return self.namespace.get("_")
