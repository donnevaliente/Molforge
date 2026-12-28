"""Background tasks for the GUI (ADR-0008): nothing long runs on the UI thread.

``run_task(fn, ...)`` executes ``fn(report, cancelled)`` on a QThreadPool worker. ``report(obj)``
sends partial results (frames, thermo rows, log lines) back to the UI thread through a queued
signal; ``cancelled()`` lets the task stop early. Results/errors arrive as signals too.
"""
from __future__ import annotations

import traceback
from collections.abc import Callable
from typing import Any

from PySide6.QtCore import QObject, QRunnable, QThreadPool, Signal

from molforge.core import tools


class TaskSignals(QObject):
    partial = Signal(object)
    finished = Signal(object)
    failed = Signal(str)


class Task(QRunnable):
    def __init__(self, fn: Callable[[Callable[[Any], None], Callable[[], bool]], Any], name: str):
        super().__init__()
        self.fn, self.name = fn, name
        self.signals = TaskSignals()
        self._cancel = False
        self.message = ""                 # latest progress text, shown in Activity
        self.setAutoDelete(False)

    def cancel(self) -> None:
        self._cancel = True

    def run(self) -> None:  # worker thread (or the UI thread, for a main_thread task)
        report = self.signals.partial.emit
        if getattr(self, "on_main_thread", False):
            from PySide6.QtWidgets import QApplication

            def report(m, _emit=self.signals.partial.emit):
                _emit(m)
                QApplication.processEvents()       # the window stays responsive and Cancel reaches the task
        try:
            with tools.cancellable(lambda: self._cancel):       # Cancel also stops the program the task runs
                res = self.fn(report, lambda: self._cancel)
            self.signals.finished.emit(res)
        except BaseException as e:  # surfaced in the UI, never swallowed; SystemExit from a plugin too (ADR-0056 C)
            if isinstance(e, KeyboardInterrupt) and getattr(self, "on_main_thread", False):
                raise
            self.signals.failed.emit(f"{type(e).__name__}: {e}\n{traceback.format_exc(limit=4)}")


class TaskCenter(QObject):
    """Tracks running tasks for the toolbar Activity item (design-system v0.2 §6)."""

    changed = Signal()

    def __init__(self):
        super().__init__()
        self.pool = QThreadPool.globalInstance()
        self.running: dict[int, Task] = {}
        self.history: list[tuple[str, str]] = []   # (name, outcome) — the permanent record

    def start(self, fn, name: str, on_partial=None, on_done=None, on_error=None, main_thread: bool = False) -> Task:
        """``main_thread``: run ``fn`` on the UI thread, at the next turn of the event loop, for work a platform
        allows only there (VTK's off-screen windows on macOS); its progress reports keep the window responsive."""
        t = Task(fn, name)
        t.on_main_thread = main_thread
        t.signals.partial.connect(lambda m, t=t: self._progress(t, m))
        if on_partial:
            t.signals.partial.connect(lambda m, cb=on_partial: _deliver(cb, m))
        t.signals.finished.connect(lambda res, t=t: self._end(t, "done", on_done, res))
        t.signals.failed.connect(lambda msg, t=t: self._end(t, "failed: " + msg.splitlines()[0], on_error, msg))
        self.running[id(t)] = t
        self.changed.emit()
        if main_thread:
            from PySide6.QtCore import QTimer
            QTimer.singleShot(0, t.run)
        else:
            self.pool.start(t)
        return t

    progressed = Signal()

    def _progress(self, t: Task, m) -> None:
        text = m if isinstance(m, str) else (m[1] if isinstance(m, tuple) and len(m) > 1 and m[0] == "msg" else None)
        if text:
            t.message = str(text)[:120]
            self.progressed.emit()

    def cancel(self, task_id: int) -> None:
        t = self.running.get(task_id)
        if t:
            t.cancel()
            t.message = "cancelling…"
            self.progressed.emit()

    def stop_all(self, wait_s: float = 15.0) -> bool:
        """Cancel every task and wait for them, keeping the window drawn; whether all of them ended."""
        import time

        from PySide6.QtWidgets import QApplication
        for t in list(self.running.values()):
            t.cancel()
        t0 = time.monotonic()
        while self.running and time.monotonic() - t0 < wait_s:
            QApplication.processEvents()
            time.sleep(0.02)
        return not self.running

    def _end(self, t: Task, outcome: str, cb, payload) -> None:
        self.running.pop(id(t), None)
        self.history.append((t.name, "cancelled" if t._cancel else outcome))
        self.changed.emit()
        if cb:
            _deliver(cb, payload)


def _deliver(cb, payload) -> None:
    """Run a completion callback. A task can outlive the widget that started it (a closed dialog or
    window). Its result then has nowhere to go, and is dropped instead of raising in the event loop."""
    try:
        cb(payload)
    except RuntimeError as e:
        if "already deleted" not in str(e):
            raise
