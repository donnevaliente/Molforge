"""A cure fetched before its job ended says so instead of 'did not finish'."""
from __future__ import annotations

import pytest

from molforge.core.react import bondreact as br


def test_read_cure_names_a_job_still_running(tmp_path):
    (tmp_path / ".molforge_status").write_text("running\n")
    with pytest.raises(br.CureError, match="still running when it was fetched"):
        br.read_cure(None, [], None, tmp_path, None)
    (tmp_path / ".molforge_status").write_text("failed\n")
    with pytest.raises(br.CureError, match="job status: failed"):
        br.read_cure(None, [], None, tmp_path, None)
