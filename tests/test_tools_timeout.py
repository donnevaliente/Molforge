"""tools.run's time limit counts only time the computer was awake (2026-12-12)."""
import subprocess
import sys

import pytest

from molforge.core import tools


def test_a_program_over_its_limit_is_stopped(monkeypatch):
    monkeypatch.setattr(tools, "POLL_S", 0.2)
    with pytest.raises(subprocess.TimeoutExpired):
        tools.run([sys.executable, "-c", "import time; time.sleep(30)"], timeout=1.0)


def test_time_asleep_is_not_counted(monkeypatch):
    """A poll that spans a sleep (the clock jumps by hours) counts as one poll, so the program runs to its end."""
    monkeypatch.setattr(tools, "POLL_S", 0.2)
    real, jumped = tools.time.monotonic, []

    def clock():
        if not jumped and real() > start + 0.5:
            jumped.append(1)
        return real() + (8 * 3600 if jumped else 0)
    start = real()
    monkeypatch.setattr(tools.time, "monotonic", clock)
    r = tools.run([sys.executable, "-c", "import time; time.sleep(1.2); print('done')"], timeout=3.0)
    assert r.returncode == 0 and r.stdout.strip() == "done" and jumped


def test_output_and_exit_code_come_back():
    r = tools.run([sys.executable, "-c", "import sys; print('out'); print('err', file=sys.stderr); sys.exit(3)"],
                  timeout=60)
    assert (r.returncode, r.stdout.strip(), r.stderr.strip()) == (3, "out", "err")
