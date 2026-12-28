"""Phase 4.1 (ADR-0026): frames, streamed sources, bonds over time, the pipeline cache, saved pipelines, headless
export, large-system streaming, and ovito kept out of the shipped code."""
import gzip
import os
import shutil
import subprocess
import sys
import time
import tracemalloc
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pytest

from molforge.core.analysis import thermo
from molforge.core.analysis.pipeline import (
    DataSource,
    DumpSource,
    Frame,
    LogSource,
    Modifier,
    Pipeline,
    ThermoSeries,
    export,
    register,
    script,
)
from molforge.core.io import lammps_dump as ld

FIX = Path(__file__).parent / "fixtures"
ROOT = Path(__file__).parents[1]


# --------------------------------------------------------------------------- fixtures written by the tests
def _dump_frame(f, step, ids, pos, img=None, box=(0, 20), cols="id type x y z ix iy iz", types=None, extra=None):
    n = len(ids)
    f.write(f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n{n}\nITEM: BOX BOUNDS pp pp pp\n")
    f.write(f"{box[0]} {box[1]}\n" * 3)
    f.write(f"ITEM: ATOMS {cols}\n")
    img = np.zeros((n, 3), int) if img is None else img
    types = np.ones(n, int) if types is None else types
    for k in range(n):
        row = [str(ids[k]), str(types[k])] + ([extra[k]] if extra is not None else []) + \
              [f"{v:.6f}" for v in pos[k]] + [str(v) for v in img[k]]
        f.write(" ".join(row) + "\n")


DATA = """LAMMPS data file (pipeline test)

4 atoms
3 bonds
2 atom types
2 bond types

0 20 xlo xhi
0 20 ylo yhi
0 20 zlo zhi

Atom Type Labels

1 c3
2 hc

Bond Type Labels

1 c3-c3
2 c3-hc

Masses

1 12.011
2 1.008

Atoms # full

1 1 1 0.1 1.0 1.0 1.0 0 0 0
2 1 1 -0.1 2.5 1.0 1.0 0 0 0
3 2 2 0.05 4.0 1.0 1.0 0 0 0
4 2 2 -0.05 5.5 1.0 1.0 0 0 0

Bonds

1 1 1 2
2 2 2 3
3 1 3 4
"""


def _bond_dump(path, frames):
    with open(path, "w") as f:
        for step, rows in frames:
            f.write(f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ENTRIES\n{len(rows)}\nITEM: BOX BOUNDS pp pp pp\n")
            f.write("0 20\n0 20\n0 20\nITEM: ENTRIES c_b[1] c_b[2] c_b[3]\n")
            for a, b, t in rows:
                f.write(f"{a} {b} {t}\n")


@pytest.fixture
def job(tmp_path):
    d = tmp_path / "job"
    d.mkdir()
    (d / "eq.data").write_text(DATA)
    pos = np.array([[1.0, 1, 1], [2.5, 1, 1], [4.0, 1, 1], [5.5, 1, 1]])
    with open(d / "dump.prod.lammpstrj", "w") as f:
        for k, step in enumerate((0, 1000, 2000)):
            img = np.zeros((4, 3), int)
            img[3, 0] = k                      # atom 4 crosses the x boundary once per frame
            _dump_frame(f, step, [3, 1, 4, 2], pos[[2, 0, 3, 1]] + 0.1 * k, img[[2, 0, 3, 1]], types=[2, 1, 2, 1])
    return d


# --------------------------------------------------------------------------- frames
def test_frames_are_copy_on_write():
    a = np.arange(3.0)
    f = Frame({"position": np.zeros((3, 3)), "q": a})
    g = f.copy()
    assert g.particles["q"] is f.particles["q"]
    g.set("q", np.ones(3))
    assert np.all(f.particles["q"] == np.arange(3.0)) and np.all(g.particles["q"] == 1)
    with pytest.raises(ValueError):
        f.particles["q"][0] = 5.0                         # shared columns are frozen
    with pytest.raises(ValueError, match="atoms"):
        g.set("bad", np.ones(2))
    assert g.nbytes(exclude=f) == 3 * 8                    # only the new column counts


# --------------------------------------------------------------------------- the dump reader
def test_the_dump_index_is_saved_reused_and_rebuilt_when_the_dump_changes(job):
    p = job / "dump.prod.lammpstrj"
    r = ld.DumpReader(p)
    assert r.timesteps == [0, 1000, 2000] and (job / "dump.prod.lammpstrj.mfidx").exists()
    fr = r.frame(1)
    assert list(fr.data["id"]) == [1, 2, 3, 4]                       # sorted by id
    assert fr.positions(unwrap=True)[3, 0] == pytest.approx(5.6 + 20.0)
    r2 = ld.DumpReader(p)
    assert r2.offsets == r.offsets
    with open(p, "a") as f:                                          # the run went on: the index is stale
        _dump_frame(f, 3000, [1, 2, 3, 4], np.zeros((4, 3)))
    os.utime(p, ns=(time.time_ns(), time.time_ns() + 10**9))
    assert ld.DumpReader(p).timesteps == [0, 1000, 2000, 3000]


def test_gzip_dumps_read_like_text_dumps_in_any_order(job):
    p = job / "dump.prod.lammpstrj"
    g = job / "dump.gz.lammpstrj.gz"
    g.write_bytes(gzip.compress(p.read_bytes()))
    t, z = ld.DumpReader(p), ld.DumpReader(g)
    assert z.timesteps == t.timesteps
    for i in (2, 0, 1, 2):                                           # backwards seeks restart the stream
        assert np.array_equal(z.frame(i).positions(), t.frame(i).positions())


def test_string_columns_and_triclinic_cells(tmp_path):
    p = tmp_path / "tri.lammpstrj"
    p.write_text("ITEM: TIMESTEP\n5\nITEM: NUMBER OF ATOMS\n2\nITEM: BOX BOUNDS xy xz yz pp pp pp\n"
                 "0 12 2\n0 10 0\n0 10 0\nITEM: ATOMS id element x y z ix iy iz\n"
                 "2 H 1 1 1 0 1 0\n1 C 0 0 0 0 0 0\n")
    fr = ld.DumpReader(p).frame(0)
    assert list(fr.data["element"]) == ["C", "H"] and fr.data["id"].dtype == np.int64
    m = fr.cell_matrix()
    assert m[1, 0] == pytest.approx(2.0) and m[0, 0] == pytest.approx(10.0)
    assert fr.positions(unwrap=True)[1] == pytest.approx([1 + 2.0, 1 + 10.0, 1.0])  # +b = (xy, ly, 0)


def test_continuations_are_joined_and_replace_the_stopped_run(job):
    with open(job / "dump.prod.c1500.lammpstrj", "w") as f:           # restarted from the 1500 checkpoint
        for step in (1500, 2500):
            _dump_frame(f, step, [1, 2, 3, 4], np.ones((4, 3)) * step / 1000)
    assert [p.name for p in ld.continuations(job / "dump.prod.lammpstrj")] == [
        "dump.prod.lammpstrj", "dump.prod.c1500.lammpstrj"]
    src = DumpSource("dump.prod.lammpstrj", root=job)
    assert src.timesteps() == [0, 1000, 1500, 2500]                   # 2000 belonged to the stopped run


# --------------------------------------------------------------------------- topology and bonds over time
def test_the_data_file_gives_labels_masses_charges_and_bonds(job):
    src = DumpSource("dump.prod.lammpstrj", data="eq.data", root=job)
    fr = src.frame(0)
    assert list(fr.particles["type_label"]) == ["c3", "c3", "hc", "hc"]
    assert fr.particles["mass"] == pytest.approx([12.011, 12.011, 1.008, 1.008])
    assert fr.particles["charge"] == pytest.approx([0.1, -0.1, 0.05, -0.05])
    assert fr.bonds.source == "data file" and fr.bonds.pairs.tolist() == [[0, 1], [1, 2], [2, 3]]
    assert fr.unwrapped()[3, 0] == pytest.approx(5.5)
    assert src.frame(2).unwrapped()[3, 0] == pytest.approx(5.7 + 2 * 20.0)


def test_bonds_come_from_the_bond_dump_or_are_carried_forward(job):
    _bond_dump(job / "bonds.full.dump", [(1000, [(1, 2, 1), (2, 3, 2)]), (2000, [(1, 2, 1), (1, 4, 2)])])
    src = DumpSource("dump.prod.lammpstrj", data="eq.data", bonds="bonds.full.dump", root=job)
    b0, b1, b2 = (src.frame(i).bonds for i in range(3))
    assert b0.source == "data file" and len(b0) == 3
    assert b1.source == "bond dump" and b1.source_step == 1000 and b1.pairs.tolist() == [[0, 1], [1, 2]]
    assert b2.pairs.tolist() == [[0, 1], [0, 3]] and b2.types.tolist() == [1, 2]
    tl = src.timeline()
    late = tl.at(2500)
    assert late.source == "bond dump (carried forward)" and late.source_step == 2000


def test_a_dynamic_bond_dump_adds_to_the_data_files_other_bonds(job):
    """The exchange stages dump only the dynamic bonds (type 2 here); every other bond comes from the data file."""
    _bond_dump(job / "bonds.dyn.dump", [(1000, [(1, 4, 2), (1, 2, 1)])])
    src = DumpSource("dump.prod.lammpstrj", data="eq.data", bonds="bonds.dyn.dump", dynamic_types=[2], root=job)
    b = src.frame(1).bonds
    # static (type 1) bonds 1-2 and 3-4 from the data file; the dump's type-1 row is ignored, its type-2 bond kept
    assert b.pairs.tolist() == [[0, 1], [0, 3], [2, 3]] and b.types.tolist() == [1, 2, 1]


def test_a_dump_of_a_subset_keeps_only_bonds_inside_it(tmp_path):
    (tmp_path / "eq.data").write_text(DATA)
    with open(tmp_path / "dump.sub.lammpstrj", "w") as f:
        _dump_frame(f, 0, [2, 3], np.zeros((2, 3)))
    fr = DumpSource("dump.sub.lammpstrj", data="eq.data", root=tmp_path).frame(0)
    assert fr.n_atoms == 2 and fr.bonds.pairs.tolist() == [[0, 1]]


def test_a_data_file_and_a_log_are_sources_too(job):
    fr = DataSource("eq.data", root=job).frame(0)
    assert fr.n_atoms == 4 and len(fr.bonds) == 3
    shutil.copy(FIX / "remote" / "log_ethanol_npt_trimmed.lammps", job / "log.lammps")
    ls = LogSource("log.lammps", root=job)
    assert len(ls) == 0 and ls.log_files() == [job / "log.lammps"]


# --------------------------------------------------------------------------- the pipeline and its cache
@register
@dataclass
class _Shift(Modifier):
    dx: float = 1.0
    title = "shift (test)"

    def evaluate(self, frame, ctx):
        frame.set("position", frame.positions + [self.dx, 0, 0])
        return frame


@register
@dataclass
class _MeanX(Modifier):
    kind = "trajectory"

    def compute(self, pipeline, index, progress=None, cancel=None):
        xs = [fr.positions[:, 0].mean() for _, fr in pipeline.frames(upto=index, cancel=cancel)]
        from molforge.core.analysis.pipeline import Table
        return {"meanx": Table("meanx", {"frame": np.arange(len(xs)), "x": np.array(xs)}, {"x": "Å"})}


def test_editing_a_modifier_recomputes_from_it_onwards_only(job):
    a, b = _Shift(dx=1.0), _Shift(dx=10.0)
    pl = Pipeline(DumpSource("dump.prod.lammpstrj", root=job), [a, b])
    x0 = pl.frame(0).positions[0, 0]
    assert pl.evaluations == 2 and x0 == pytest.approx(1.0 + 11.0)
    pl.frame(0)
    assert pl.evaluations == 2                                        # cached
    b.dx = 20.0                                                       # edit the second: the first stays cached
    assert pl.frame(0).positions[0, 0] == pytest.approx(1.0 + 21.0) and pl.evaluations == 3
    a.dx = 2.0                                                        # edit the first: both run again
    assert pl.frame(0).positions[0, 0] == pytest.approx(1.0 + 22.0) and pl.evaluations == 5
    k = pl.key()
    a.enabled = False                                                 # a disabled modifier passes its input on
    assert pl.frame(0).positions[0, 0] == pytest.approx(1.0 + 20.0) and pl.key() != k
    assert pl.source.frame(0).positions[0, 0] == pytest.approx(1.0)  # the source frame was never written into


def test_whole_trajectory_results_and_the_memory_budget(job):
    pl = Pipeline(DumpSource("dump.prod.lammpstrj", root=job), [_Shift(dx=1.0), _MeanX()], cache_bytes=400)
    t = pl.results(1)["meanx"]
    assert t.columns["x"] == pytest.approx([3.25 + 1, 3.35 + 1, 3.45 + 1])
    assert pl.cache.used <= 400                                      # the budget holds
    n = pl.evaluations
    pl.results(1)
    assert pl.evaluations == n                                       # computed once per key


# --------------------------------------------------------------------------- saved pipelines and headless runs
def test_a_saved_pipeline_reads_back_without_running(job):
    pl = Pipeline(DumpSource("dump.prod.lammpstrj", data="eq.data", root=job), [_Shift(dx=2.5), ThermoSeries()])
    p = script.save(pl, job, "shifted")
    text = p.read_text()
    assert "source = DumpSource(dump='dump.prod.lammpstrj', data='eq.data')" in text and "_Shift(dx=2.5)" in text
    back = script.load(job, "shifted")
    assert back.recognised and back.pipeline.key() == pl.key() and script.names(job) == ["shifted"]


def test_a_hand_edited_pipeline_is_raw_and_runs_only_once_trusted(job):
    """ADR-0056 A1: a raw script runs as Python, so it needs the person's yes; a changed file is asked again."""
    from molforge.core import trust
    p = script.path_for(job, "loop")
    p.parent.mkdir(exist_ok=True)
    p.write_text("from molforge.core.analysis.pipeline import DumpSource, Pipeline\n"
                 "from tests.test_analysis_pipeline import _Shift\n"
                 "mods = [_Shift(dx=float(k)) for k in range(3)]\n"
                 "source = DumpSource('dump.prod.lammpstrj')\npipeline = Pipeline(source, mods)\n")
    with pytest.raises(trust.Untrusted) as e:
        script.load(job, "loop")
    assert e.value.kind == "script" and "mods = [" in e.value.preview()
    sys.path.insert(0, str(ROOT))
    try:
        back = script.load(job, "loop", trust=True)
        again = script.load(job, "loop")                     # on the list now: no question
    finally:
        sys.path.remove(str(ROOT))
    assert not back.recognised and "line 3" in back.reason
    assert back.pipeline.frame(0).positions[0, 0] == pytest.approx(1.0 + 3.0)
    assert again.pipeline.frame(0).positions[0, 0] == pytest.approx(1.0 + 3.0)
    p.write_text(p.read_text() + "# edited\n")
    with pytest.raises(trust.Untrusted):
        script.load(job, "loop")


def test_scripts_molforge_saves_are_trusted_and_a_copied_trust_list_is_not_read(job):
    from molforge.core import trust
    pl = Pipeline(DumpSource("dump.prod.lammpstrj", root=job), [])
    p = script.save(pl, job, "plain")
    assert trust.is_trusted(trust.sha256_file(p))
    assert trust.entries()[trust.sha256_file(p)]["why"] == "written by MolForge"
    # a trust file inside a project means nothing: only the person's own list counts
    assert job not in trust.trusted_file().parents


def test_headless_analyse_reproduces_the_phase1_density_export(tmp_path):
    """The 4.1 gate: a saved pipeline gives the Phase 1 Analyze view's density series, with provenance lines and
    PNG + SVG figures (the same check ran on the weld check's real job folder, 2026-11-27)."""
    proj = tmp_path / "proj"
    (proj / "jobs" / "a").mkdir(parents=True)
    log = proj / "jobs" / "a" / "log.lammps"
    shutil.copy(FIX / "remote" / "log_ethanol_npt_trimmed.lammps", log)
    script.save(Pipeline(LogSource("jobs/a/log.lammps", root=proj), [ThermoSeries()]), proj, "density")
    r = subprocess.run([sys.executable, "-m", "molforge.cli", "analyse", str(proj), "density"], capture_output=True,
                       text=True, env={**os.environ, "MOLFORGE_OFFLINE": "1"}, cwd=ROOT)
    assert r.returncode == 0, r.stderr
    out = proj / "results" / "analysis" / "density"
    comments, cols = export.read_csv(out / "01_ThermoSeries_thermo.csv")
    s = thermo.series(log, "Density")
    thermo.export_csv([s], tmp_path / "phase1.csv")
    _, ref = export.read_csv(tmp_path / "phase1.csv")
    assert set(ref) <= set(cols) and all(np.allclose(cols[k], ref[k]) for k in ref)
    assert any(c.startswith("source: jobs/a/log.lammps") for c in comments)
    assert any("Density [g/cm³]" in c for c in comments) and any(c.startswith("pipeline hash:") for c in comments)
    assert (out / "01_ThermoSeries_Density.png").stat().st_size > 0 and (out / "01_ThermoSeries_Density.svg").exists()


# --------------------------------------------------------------------------- large systems
def _big_dump(path: Path, n: int, frames: int) -> None:
    rng = np.random.default_rng(7)
    ids = np.arange(1, n + 1)
    with open(path, "w") as f:
        for k in range(frames):
            f.write(f"ITEM: TIMESTEP\n{k * 1000}\nITEM: NUMBER OF ATOMS\n{n}\nITEM: BOX BOUNDS pp pp pp\n")
            f.write("0 100\n0 100\n0 100\nITEM: ATOMS id type x y z ix iy iz\n")
            tab = np.column_stack([ids, 1 + ids % 3, rng.random((n, 3)) * 100, np.zeros((n, 3))])
            np.savetxt(f, tab, fmt=["%d", "%d", "%.4f", "%.4f", "%.4f", "%d", "%d", "%d"])


def _streamed_peak(path: Path, n: int, budget: int) -> tuple[int, float]:
    pl = Pipeline(DumpSource(path.name, root=path.parent), [_Shift(dx=0.5), _MeanX()], cache_bytes=budget)
    tracemalloc.start()
    t0 = time.perf_counter()
    t = pl.results(1)["meanx"]
    secs = time.perf_counter() - t0
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    assert len(t) == len(pl.source) and np.all(np.isfinite(t.columns["x"]))
    return peak, secs


def test_a_100k_atom_trajectory_streams_within_the_memory_budget(tmp_path):
    """ADR-0026 §4: the source holds the index, the cache its budget; a whole-trajectory modifier never holds every
    frame. 100k atoms x 10 frames (~ 40 MB of text)."""
    n, frames, budget = 100_000, 10, 16 << 20
    p = tmp_path / "dump.big.lammpstrj"
    _big_dump(p, n, frames)
    peak, secs = _streamed_peak(p, n, budget)
    frame_bytes = n * 8 * 3 * 4                  # positions, images and a modifier's copy, with parse buffers
    print(f"\n100k atoms x {frames} frames: peak {peak / 1e6:.1f} MB (budget {budget / 1e6:.0f} MB), {secs:.1f} s")
    assert peak < budget + 4 * frame_bytes


@pytest.mark.slow
@pytest.mark.skipif(not os.environ.get("MOLFORGE_LARGE"), reason="1M atoms: set MOLFORGE_LARGE=1 (run per release)")
def test_a_1m_atom_trajectory_streams_within_the_memory_budget(tmp_path):
    n, frames, budget = 1_000_000, 4, 64 << 20
    p = tmp_path / "dump.huge.lammpstrj"
    _big_dump(p, n, frames)
    peak, secs = _streamed_peak(p, n, budget)
    print(f"\n1M atoms x {frames} frames: peak {peak / 1e6:.0f} MB (budget {budget / 1e6:.0f} MB), {secs:.1f} s")
    assert peak < budget + 4 * n * 8 * 3 * 4


# --------------------------------------------------------------------------- shipping
def test_ovito_is_never_shipped():
    """ADR-0026 §6: ovito is a development-only dependency (cross-check tests), never imported by src/."""
    import tomllib
    meta = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    runtime = meta["dependencies"] + [d for k, v in meta["optional-dependencies"].items() if k != "dev" for d in v]
    assert not [d for d in runtime if d.lower().startswith("ovito")]
    hits = [p for p in (ROOT / "src").rglob("*.py")
            if any(ln.strip().startswith(("import ovito", "from ovito")) for ln in p.read_text(encoding="utf-8").splitlines())]
    assert not hits, hits


def test_sources_held_in_memory_never_share_a_key_or_a_disk_cache(tmp_path):
    """Until 2026-11-28 every file-less source of one class had one key (and the test helper used id(), which a
    later object reuses), so the disk cache gave one in-memory source another's results (macOS CI)."""
    import gc

    from molforge.core.analysis.pipeline.pipeline import Pipeline
    from molforge.core.analysis.pipeline.sources import Source, XYZSource

    class Mem(Source):
        def __init__(self, n):
            self.n = n

        def __len__(self):
            return 1

        def frame(self, i):
            raise NotImplementedError

    a = Mem(1)
    ka = a.key()
    assert a.key() == ka                                   # stable for one object
    del a
    gc.collect()
    b = Mem(2)                                             # may take a's memory, and with it a's id()
    assert b.key() != ka and Mem(1).key() != Mem(1).key()
    assert b.in_memory() and Pipeline(b, []).disk is None
    p = tmp_path / "x.xyz"
    p.write_text("1\n\nC 0 0 0\n")
    xs = XYZSource(p)
    assert not xs.in_memory() and xs.key() == XYZSource(p).key()     # files: the key follows the file


def test_the_trusted_command_lists_and_removes(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    from molforge.core import trust
    f = tmp_path / "m.model"
    f.write_bytes(b"x")
    sha = trust.sha256_file(f)
    trust.add("model", sha, f, "approved by the user")
    r = CliRunner().invoke(app, ["trusted"])
    assert r.exit_code == 0 and sha[:16] in r.output and "model file" in r.output
    assert CliRunner().invoke(app, ["trusted", "--remove", sha[:6]]).exit_code == 2      # too short to be sure
    r = CliRunner().invoke(app, ["trusted", "--remove", sha[:12]])
    assert r.exit_code == 0 and not trust.is_trusted(sha)
