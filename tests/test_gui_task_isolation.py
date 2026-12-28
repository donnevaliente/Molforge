"""A failing background task ends on its own (ADR-0056 C): a plugin's sys.exit() or any error is reported as that
task's failure, and the window's task list stays usable."""
from __future__ import annotations

import sys

import pytest

pytest.importorskip("PySide6")


def _run(qtbot, fn):
    from molforge.gui.tasks import TaskCenter
    tc = TaskCenter()
    errors, done = [], []
    tc.start(fn, "probe", on_done=done.append, on_error=errors.append)
    qtbot.waitUntil(lambda: not tc.running, timeout=10000)
    return tc, errors, done


def test_a_task_that_calls_sys_exit_fails_instead_of_running_forever(qtbot):
    tc, errors, done = _run(qtbot, lambda report, cancelled: sys.exit(3))
    assert not done and errors and errors[0].startswith("SystemExit")
    assert tc.history[-1][1].startswith("failed: SystemExit")


def test_an_ordinary_error_is_reported_and_the_next_task_runs(qtbot):
    tc, errors, _ = _run(qtbot, lambda report, cancelled: [][1])
    assert errors and errors[0].startswith("IndexError")
    tc2, errors2, done2 = _run(qtbot, lambda report, cancelled: 42)
    assert done2 == [42] and not errors2
