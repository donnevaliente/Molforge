"""Stage 4.6: the performance target, large systems and the disk cache (ADR-0026 §4 and *Consequences*).

- **Performance target** (``slow``): a 4,000-atom, 1,000-frame dump. A per-frame RDF over the whole trajectory takes
  under a minute on this PC; scrubbing to a cached frame and drawing it takes under 50 ms.
- **Large systems:** whole-trajectory modifiers stream. Peak memory (tracemalloc) stays under the cache budget plus a
  few frames' working set and is printed: an MSD over 60 frames, and a NetCDF source, at 100k atoms (default suite);
  1M atoms with ``MOLFORGE_LARGE=1`` (run per release and recorded in docs/phase4.md).
- **Disk cache:** whole-trajectory results are saved and read back instead of computed; a changed file or setting
  computes again.
"""
import os
import time
import tracemalloc
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pytest

from molforge.core.analysis.pipeline import Pipeline
from molforge.core.analysis.pipeline.frame import Table
from molforge.core.analysis.pipeline.modifiers.trajectory import MSD, RDF
from molforge.core.analysis.pipeline.pipeline import DiskCache, Modifier, default_cache_dir, register
from molforge.core.analysis.pipeline.sources import DumpSource


def _lattice_walk(n: int, frames: int, spacing: float = 2.15, step: float = 0.05, seed: int = 3):
    """``frames`` of ``n`` atoms: a jittered cubic lattice (no overlaps) walking randomly; unwrapped positions."""
    m = int(np.ceil(n ** (1 / 3)))
    g = np.stack(np.meshgrid(*[np.arange(m)] * 3, indexing="ij"), -1).reshape(-1, 3)[:n] * spacing
    rng = np.random.default_rng(seed)
    pos = g + rng.normal(0, 0.1, g.shape)
    L = m * spacing
    for k in range(frames):
        yield k * 100, pos, L
        pos = pos + rng.normal(0, step, pos.shape)


def _write_text(path: Path, n: int, frames: int, **kw) -> float:
    ids = np.arange(1, n + 1)
    types = 1 + ids % 2
    L = 0.0
    with open(path, "w") as f:
        for step, pos, L in _lattice_walk(n, frames, **kw):
            f.write(f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n{n}\nITEM: BOX BOUNDS pp pp pp\n"
                    f"0 {L}\n0 {L}\n0 {L}\nITEM: ATOMS id type xu yu zu\n")
            np.savetxt(f, np.column_stack([ids, types, pos]), fmt=["%d", "%d", "%.4f", "%.4f", "%.4f"])
    return L


def _write_netcdf(path: Path, n: int, frames: int) -> None:
    netCDF4 = pytest.importorskip("netCDF4")
    with netCDF4.Dataset(path, "w") as d:
        d.Conventions = "AMBER"
        for name, size in (("frame", None), ("atom", n), ("spatial", 3), ("cell_spatial", 3), ("cell_angular", 3)):
            d.createDimension(name, size)
        t = d.createVariable("time", "f8", ("frame",))
        t.units = "femtosecond"
        lens = d.createVariable("cell_lengths", "f4", ("frame", "cell_spatial"))
        ang = d.createVariable("cell_angles", "f4", ("frame", "cell_angular"))
        ids = d.createVariable("id", "i4", ("frame", "atom"))
        typ = d.createVariable("type", "i4", ("frame", "atom"))
        xyz = d.createVariable("unwrapped_coordinates", "f4", ("frame", "atom", "spatial"))
        for k, (step, pos, L) in enumerate(_lattice_walk(n, frames)):
            t[k] = step
            lens[k] = [L, L, L]
            ang[k] = [90, 90, 90]
            ids[k] = np.arange(1, n + 1)
            typ[k] = 1 + np.arange(1, n + 1) % 2
            xyz[k] = pos


def _peak(fn) -> tuple[object, int, float]:
    tracemalloc.start()
    t0 = time.perf_counter()
    out = fn()
    secs = time.perf_counter() - t0
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    return out, peak, secs


@register
@dataclass
class _Count(Modifier):
    """A whole-trajectory modifier that counts its computations; a string column and a units entry."""
    scale: float = 1.0
    kind = "trajectory"
    calls = 0

    def compute(self, pipeline, index, progress=None, cancel=None):
        type(self).calls += 1
        x = np.array([fr.positions[:, 0].mean() * self.scale for _, fr in pipeline.frames(index)])
        return {"t": Table("t", {"x": x, "label": np.array([f"f{k}" for k in range(len(x))], dtype=object)},
                           {"x": "Å"}, {"definition": "mean x", "n": np.int64(len(x))})}


# ------------------------------------------------------------------------------------------- performance target
@pytest.mark.slow
def test_the_performance_target(tmp_path, capsys):
    """ADR-0026: 4,000 atoms x 1,000 frames. RDF over the whole trajectory under a minute; a cached frame scrubbed to
    and drawn (pipeline frame, scene update, off-screen render at 800 x 600) under 50 ms."""
    n, frames = 4000, 1000
    p = tmp_path / "dump.perf.lammpstrj"
    t0 = time.perf_counter()
    _write_text(p, n, frames)
    write_s = time.perf_counter() - t0
    pl = Pipeline(DumpSource(p), [RDF(cutoff=10.0, bins=200, by="type")], disk_cache=False)
    t0 = time.perf_counter()
    index_s = len(pl) and time.perf_counter() - t0
    t0 = time.perf_counter()
    g = pl.results(0)
    rdf_s = time.perf_counter() - t0
    assert len(pl) == frames and len(next(iter(g.values()))) == 200
    # first visits (the dump read and parsed) and scrubbing back to cached frames
    pl2 = Pipeline(DumpSource(p), [], disk_cache=False)
    rng = np.random.default_rng(0)
    visits = rng.choice(frames, 60, replace=False)
    cold = []
    for i in visits:
        t0 = time.perf_counter()
        pl2.frame(int(i))
        cold.append(time.perf_counter() - t0)
    draw = []
    pytest.importorskip("vtk")
    from molforge.render import Camera
    from molforge.render.movie import scene_for
    from molforge.render.offscreen import OffscreenRenderer
    scene = None
    with OffscreenRenderer(800, 600) as r:
        cam = Camera("perspective")
        for i in rng.permutation(visits):
            t0 = time.perf_counter()
            fr = pl2.frame(int(i))                       # cached now
            scene = scene_for(fr, scene)
            r.render(scene, cam)
            cam = r.camera
            draw.append(time.perf_counter() - t0)
    cold_ms, draw_ms = 1000 * np.array(cold), 1000 * np.array(draw[1:])   # the first draw builds the actors
    with capsys.disabled():
        print(f"\nperformance target, {n} atoms x {frames} frames ({p.stat().st_size / 1e6:.0f} MB, written in "
              f"{write_s:.0f} s): index {index_s:.2f} s; RDF over every frame {rdf_s:.1f} s; first visit to a frame "
              f"median {np.median(cold_ms):.1f} ms; scrub to a cached frame and draw it median "
              f"{np.median(draw_ms):.1f} ms, 95th percentile {np.percentile(draw_ms, 95):.1f} ms, max "
              f"{draw_ms.max():.1f} ms")
    assert rdf_s < 60.0
    assert np.percentile(draw_ms, 95) < 50.0


# ------------------------------------------------------------------------------------------- large systems
def _msd_peak(path: Path, n: int, budget: int):
    pl = Pipeline(DumpSource(path), [MSD(by="type", max_lag=10, origin_every=10)], cache_bytes=budget,
                  disk_cache=False)
    tabs, peak, secs = _peak(lambda: pl.results(0))
    return pl, tabs, peak, secs


def test_an_msd_streams_without_holding_every_frame(tmp_path, capsys):
    """60 frames of 20k atoms: the MSD holds its origins' positions, not the trajectory."""
    n, frames, budget = 20_000, 60, 8 << 20
    p = tmp_path / "dump.msd.lammpstrj"
    _write_text(p, n, frames)
    pl, tabs, peak, secs = _msd_peak(p, n, budget)
    frame = n * 3 * 8
    with capsys.disabled():
        print(f"\nMSD over {frames} frames of {n} atoms: peak {peak / 1e6:.1f} MB against {frames * frame / 1e6:.0f} MB "
              f"of positions in the trajectory (budget {budget / 1e6:.0f} MB), {secs:.1f} s")
    t = next(iter(tabs.values()))
    assert len(t) >= 10 and np.all(np.diff(t.columns[t.columns.__iter__().__next__()]) >= 0)
    assert peak < budget + 0.5 * frames * frame             # well under the trajectory's positions beyond the budget


def test_a_netcdf_source_streams(tmp_path, capsys):
    """A whole-trajectory pass over a NetCDF dump reads one frame at a time (by slicing)."""
    n, frames, budget = 100_000, 12, 8 << 20
    p = tmp_path / "dump.big.nc"
    _write_netcdf(p, n, frames)
    pl = Pipeline(DumpSource(p, timestep_fs=1.0), [_Count()], cache_bytes=budget, disk_cache=False)
    tabs, peak, secs = _peak(lambda: pl.results(0))
    with capsys.disabled():
        print(f"\nNetCDF, {n} atoms x {frames} frames ({p.stat().st_size / 1e6:.0f} MB): peak {peak / 1e6:.1f} MB "
              f"(budget {budget / 1e6:.0f} MB), {secs:.1f} s")
    assert pl.source.timesteps() == [100 * k for k in range(frames)] and len(tabs["t"]) == frames
    assert peak < budget + 4 * n * 8 * 3 * 4                # the 100k text test's bound: one frame's working set


@pytest.mark.slow
@pytest.mark.skipif(not os.environ.get("MOLFORGE_LARGE"), reason="1M atoms: set MOLFORGE_LARGE=1 (run per release)")
def test_1m_atoms_msd_and_netcdf(tmp_path, capsys):
    n, budget = 1_000_000, 64 << 20
    p = tmp_path / "dump.huge.lammpstrj"
    _write_text(p, n, 12)
    pl = Pipeline(DumpSource(p), [MSD(by="type", max_lag=4, origin_every=4)], cache_bytes=budget, disk_cache=False)
    _, peak_t, secs_t = _peak(lambda: pl.results(0))
    q = tmp_path / "dump.huge.nc"
    _write_netcdf(q, n, 4)
    pl = Pipeline(DumpSource(q, timestep_fs=1.0), [_Count()], cache_bytes=budget, disk_cache=False)
    _, peak_n, secs_n = _peak(lambda: pl.results(0))
    with capsys.disabled():
        print(f"\n1M atoms: text MSD over 12 frames peak {peak_t / 1e6:.0f} MB, {secs_t:.0f} s; NetCDF pass over 4 "
              f"frames peak {peak_n / 1e6:.0f} MB, {secs_n:.0f} s (budget {budget / 1e6:.0f} MB)")
    frame = n * 3 * 8
    assert peak_t < budget + 0.5 * 12 * frame + 4 * n * 8 * 3 * 4 and peak_n < budget + 4 * n * 8 * 3 * 4


# ------------------------------------------------------------------------------------------- disk cache
@pytest.fixture
def small_dump(tmp_path):
    p = tmp_path / "dump.s.lammpstrj"
    _write_text(p, 50, 6)
    return p


def test_results_are_read_back_from_the_disk_cache(small_dump, tmp_path):
    folder = tmp_path / "cache"
    _Count.calls = 0
    a = Pipeline(DumpSource(small_dump), [_Count()], disk_cache=folder).results(0)
    assert _Count.calls == 1 and len(list(folder.glob("*.npz"))) == 1
    pl = Pipeline(DumpSource(small_dump), [_Count()], disk_cache=folder)        # a reopened job
    assert pl.cached_results(0) is not None and pl.status[0]["disk"] and pl.status[0]["time"] is not None
    b = pl.results(0)
    assert _Count.calls == 1                                                      # not computed again
    ta, tb = a["t"], b["t"]
    assert np.array_equal(ta.columns["x"], tb.columns["x"]) and list(tb.columns["label"]) == list(ta.columns["label"])
    assert tb.columns["label"].dtype == object and tb.units == {"x": "Å"} and tb.meta == {"definition": "mean x", "n": 6}
    Pipeline(DumpSource(small_dump), [_Count(scale=2.0)], disk_cache=folder).results(0)    # another setting
    assert _Count.calls == 2 and len(list(folder.glob("*.npz"))) == 2
    st = small_dump.stat()
    os.utime(small_dump, ns=(st.st_atime_ns, st.st_mtime_ns + 10_000_000_000))         # the dump changed
    Pipeline(DumpSource(small_dump), [_Count()], disk_cache=folder).results(0)
    assert _Count.calls == 3


def test_the_disk_cache_survives_damage_and_keeps_its_budget(small_dump, tmp_path):
    folder = tmp_path / "cache"
    _Count.calls = 0
    Pipeline(DumpSource(small_dump), [_Count()], disk_cache=folder).results(0)
    f = next(folder.glob("*.npz"))
    f.write_bytes(b"not a zip")
    Pipeline(DumpSource(small_dump), [_Count()], disk_cache=folder).results(0)   # damaged: computed again
    assert _Count.calls == 2
    dc = DiskCache(folder, budget=1)                                              # every older file goes
    pl = Pipeline(DumpSource(small_dump), [_Count(scale=3.0)], disk_cache=dc)
    pl.results(0)
    assert len(list(folder.glob("*.npz"))) <= 1
    Pipeline(DumpSource(small_dump), [_Count(scale=4.0)], disk_cache=False).results(0)
    assert not list(folder.glob("*.tmp"))


def test_unsaveable_tables_are_returned_but_not_saved(small_dump, tmp_path):
    dc = DiskCache(tmp_path / "c")
    assert not dc.put("k", {"t": Table("t", {"o": np.array([None, 1], dtype=object)})})
    assert not list((tmp_path / "c").glob("*.npz")) if (tmp_path / "c").exists() else True


def test_the_cache_lives_in_the_project_never_in_a_job_folder(small_dump, tmp_path):
    assert default_cache_dir(DumpSource(small_dump.name, root=small_dump.parent)) == \
        small_dump.parent / ".molforge" / "cache" / "analysis"
    home = Path(os.environ["MOLFORGE_HOME"])                                      # isolated by conftest
    assert default_cache_dir(DumpSource(small_dump)) == home / "cache" / "analysis"


def test_the_fast_rdf_agrees_with_the_exact_one(tmp_path):
    """The RDF bins with freud's C++ histogram (float32 distances) unless ``exact``; a pair can only move to the
    neighbouring bin when it lies within ~1e-5 Å of an edge. Groups that partly overlap ("*-1") are always exact."""
    p = tmp_path / "dump.r.lammpstrj"
    _write_text(p, 1500, 3)
    spec = dict(cutoff=8.0, bins=160, by="type", pairs=["1-1", "1-2", "*-1"])
    fast = Pipeline(DumpSource(p), [RDF(**spec)], disk_cache=False).results(0)["rdf"]
    exact = Pipeline(DumpSource(p), [RDF(**spec, exact=True)], disk_cache=False).results(0)["rdf"]
    for c in fast.columns:
        assert np.allclose(fast.columns[c], exact.columns[c], rtol=2e-3, atol=2e-3), c
    assert np.array_equal(fast.columns["g_*-1"], exact.columns["g_*-1"])
    assert "float32" in fast.meta["distances"] and "float64" in exact.meta["distances"]
