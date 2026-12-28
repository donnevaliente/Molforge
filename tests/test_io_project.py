import subprocess

import numpy as np
import pytest

from molforge.core.io.lammps_dump import DumpReader
from molforge.core.io.lammps_log import LogParser
from molforge.core.project import Project, git_tree_sha1

LOG = """LAMMPS (29 Aug 2024 - Update 3)
WARNING: something mild (src/x.cpp:1)
Setting up cg style minimization ...
   Step          Temp          Density
         0   300            0.70
      2000   300            0.70
Loop time of 0.5 on 4 procs for 2000 steps with 900 atoms
"""
LOG = LOG + """
   Step          Temp          Density
         0   300            0.70
       100   301            0.72
Loop time of 1.5 on 4 procs for 100 steps with 900 atoms

Performance: 5.76 ns/day, 4.167 hours/ns, 66.667 timesteps/s, 60 katom-step/s
   Step          Temp          Press          Density
       100   301            1.0            0.72
       200   299            -3.0           0.75
Loop time of 1.5 on 4 procs for 100 steps with 900 atoms
"""


def test_log_parser_blocks_and_series():
    p = LogParser()
    for line in LOG.splitlines():
        p.feed(line)
    assert len(p.blocks) == 3 and p.blocks[2].columns == ["Step", "Temp", "Press", "Density"]
    assert [b.kind for b in p.blocks] == ["minimize", "md", "md"]
    steps, rho = p.series("Density")            # minimisation iterations are not time: excluded
    assert steps.tolist() == [0, 100, 100, 200] and rho[-1] == 0.75
    assert len(p.series("Density", include_minimize=True)[0]) == 6
    assert p.warnings and p.blocks[1].timesteps_per_s == pytest.approx(66.667)


DUMP = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS pp pp pp
0 10
0 10
0 10
ITEM: ATOMS id type element x y z ix iy iz
2 1 O 1 2 3 0 0 0
1 1 C 9.5 0 0 -1 0 0
ITEM: TIMESTEP
100
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS pp pp pp
0 11
0 11
0 11
ITEM: ATOMS id type element x y z ix iy iz
1 1 C 9.0 0 0 0 0 0
2 1 O 1 2 3 0 0 1
"""


def test_dump_reader_index_sort_unwrap(tmp_path):
    f = tmp_path / "d.lammpstrj"
    f.write_text(DUMP)
    r = DumpReader(f)
    assert len(r) == 2 and r.timesteps == [0, 100]
    fr = r.frame(0)
    assert fr.data["id"].tolist() == [1, 2] and fr.data["element"].tolist() == ["C", "O"]
    assert np.allclose(fr.positions(unwrap=True)[0], [-0.5, 0, 0])
    assert np.allclose(r.frame(1).positions(unwrap=True)[1], [1, 2, 14])


def test_git_tree_hash_matches_git(tmp_path, has_git):
    d = tmp_path / "inp"
    (d / "sub").mkdir(parents=True)
    (d / "in.protocol").write_text("units real\n")
    (d / "data.x").write_bytes(b"\x00binary\nline\n")
    (d / "sub" / "a.txt").write_text("hello\n")
    subprocess.run(["git", "init", "-q"], cwd=d, check=True)
    subprocess.run(["git", "config", "core.autocrlf", "false"], cwd=d, check=True)
    subprocess.run(["git", "add", "-A"], cwd=d, check=True)
    expected = subprocess.run(["git", "write-tree"], cwd=d, capture_output=True, text=True, check=True).stdout.strip()
    assert git_tree_sha1(d) == expected


def test_project_stage_job_records_hash(tmp_path, has_git):
    p = Project.create(tmp_path / "proj")
    src = tmp_path / "x.in"
    src.write_text("run 0\n")
    job = p.stage_job("t", {"in.protocol": src})
    rows = p.jobs()
    assert rows[0]["id"] == job.id and rows[0]["input_hash"] == job.input_hash == git_tree_sha1(job.dir)
    assert rows[0]["git_commit"]
    job.update("completed", summary={"final_density": 0.78})
    assert p.jobs()[0]["status"] == "completed"
