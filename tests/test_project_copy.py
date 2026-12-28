"""A project folder copied without its .molforge folder still runs (the jobs database is made on first use)."""
from __future__ import annotations

import shutil

from molforge.core.project import Project


def test_jobs_database_made_when_missing(tmp_path):
    p = Project.create(tmp_path / "a", git=False)
    shutil.rmtree(p.path(".molforge"), ignore_errors=True)
    q = Project.open(tmp_path / "a")
    gid = q.create_group("g", "density", [1, 2])
    assert gid and (tmp_path / "a" / ".molforge" / "jobs.sqlite").exists()
