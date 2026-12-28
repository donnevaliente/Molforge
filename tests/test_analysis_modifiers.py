"""Phase 4.2: the general modifiers, cross-checked against MDAnalysis (a runtime dependency) and ovito (development
only) as docs/phase4.md §3 asks: RDF within 1e-6, coordination numbers and clusters equal, MSD against MDAnalysis and
against a random walk with a known D."""
from __future__ import annotations

import threading
import warnings

import numpy as np
import pytest

from molforge.core.analysis.pipeline import (
    MSD,
    RDF,
    AssignColor,
    Bonds,
    Cancelled,
    Cell,
    Clusters,
    ComputeProperty,
    Coordination,
    DumpSource,
    Frame,
    Pipeline,
    Profile,
    Select,
    TimeSeries,
    script,
)
from molforge.core.analysis.pipeline import expr as ex
from tests.analysis_frames import fcc, liquid, write_dump

CUT, NB, COORD_CUT, CLUSTER_CUT = 8.0, 160, 3.2, 1.85


@pytest.fixture(scope="module")
def liquid_dump(tmp_path_factory):
    edges = np.r_[np.linspace(0, CUT, NB + 1)[1:], COORD_CUT, CLUSTER_CUT]
    pos, types, L = liquid(edges=edges)
    return write_dump(tmp_path_factory.mktemp("liq") / "liquid.dump", [(0, pos, types, L)])


@pytest.fixture(scope="module")
def fcc_dump(tmp_path_factory):
    pos, L = fcc()            # shifted off the slab edges (the profile test bins it)
    return write_dump(tmp_path_factory.mktemp("fcc") / "fcc.dump", [(0, pos + 0.4, np.ones(len(pos), int), L)])


def _close(a, b, tol=1e-6):
    """Within ``tol`` of each other, relative to max(1, |b|): MDAnalysis holds positions and the box in float32,
    which moves a crystal's g(r) peak of ~20 by ~1e-6 absolute."""
    return bool((np.abs(np.asarray(a) - np.asarray(b)) <= tol * np.maximum(1.0, np.abs(b))).all())


def _mda(dump, **kw):
    import MDAnalysis as mda
    warnings.filterwarnings("ignore", module="MDAnalysis")
    return mda.Universe(str(dump), format="LAMMPSDUMP", **kw)


# ------------------------------------------------------------------------------------------------ expressions
def test_expressions_select_compute_and_refuse_code(fcc_dump):
    pl = Pipeline(DumpSource(str(fcc_dump)), [Select(expression="type == 1 and z < 3.0"),
                                              ComputeProperty(name="r_xy", expression="sqrt(x**2 + y**2)",
                                                              only_selected=True),
                                              AssignColor(color="#0072B2", keep_selection=True)])
    f = pl.frame(0)
    z, sel = f.positions[:, 2], f.selection()
    assert np.array_equal(sel, z < 3.0) and f.attributes["n_selected"] == int((z < 3.0).sum())
    want = np.where(sel, np.hypot(f.positions[:, 0], f.positions[:, 1]), 0.0)
    assert np.allclose(f.particles["r_xy"], want)
    assert np.allclose(f.particles["color"][sel], [0, 0x72 / 255, 0xB2 / 255]) and np.isnan(f.particles["color"][~sel]).all()
    assert ex.evaluate("count(type in [1, 2])", f, reductions=True) == f.n_atoms
    for bad in ("__import__('os').system('echo')", "x.__class__", "[a for a in x]", "open('f')", "lambda: 1",
                "mean(x)"):                                     # mean() only in time series
        with pytest.raises(ex.ExpressionError):
            ex.evaluate(bad, f)
    with pytest.raises(ex.ExpressionError, match="no property 'zz'"):
        ex.evaluate("zz > 1", f)
    # the selection is per pipeline level: the cached frame above Select has none
    assert "selection" not in pl.frame(0, upto=0).particles


# ------------------------------------------------------------------------------------------------ RDF
def test_rdf_matches_mdanalysis_and_ovito_on_a_liquid(liquid_dump):
    from MDAnalysis.analysis.rdf import InterRDF
    pl = Pipeline(DumpSource(str(liquid_dump)), [RDF(cutoff=CUT, bins=NB, by="type", pairs=["1-1", "1-2", "2-2"])])
    t = pl.results(0)["rdf"].columns
    u = _mda(liquid_dump)
    a1, a2 = u.select_atoms("type 1"), u.select_atoms("type 2")
    ref = {"total": InterRDF(u.atoms, u.atoms, nbins=NB, range=(0, CUT), exclusion_block=(1, 1)).run(),
           "1-1": InterRDF(a1, a1, nbins=NB, range=(0, CUT), exclusion_block=(1, 1)).run(),
           "1-2": InterRDF(a1, a2, nbins=NB, range=(0, CUT)).run(),
           "2-2": InterRDF(a2, a2, nbins=NB, range=(0, CUT), exclusion_block=(1, 1)).run()}
    for name, r in ref.items():
        assert np.allclose(r.results.bins, t["r"], atol=1e-12)
        assert _close(r.results.rdf, t[f"g_{name}"]), name
    # n(r): the running integral of g, 4π ρ_B ∫ g r² dr
    vol = u.dimensions[:3].prod()
    edges = np.linspace(0, CUT, NB + 1)
    shell = 4 / 3 * np.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
    assert np.allclose(t["n_1-2"], np.cumsum(t["g_1-2"] * shell) * len(a2) / vol)

    ovito = pytest.importorskip("ovito")
    from ovito.io import import_file
    from ovito.modifiers import CoordinationAnalysisModifier
    del ovito
    op = import_file(str(liquid_dump))
    op.modifiers.append(CoordinationAnalysisModifier(cutoff=CUT, number_of_bins=NB, partial=True))
    tab = op.compute().tables["coordination-rdf"]
    xy = tab.xy()
    n = {"1": len(a1), "2": len(a2)}
    for k, name in enumerate(tab.y.component_names):
        a, b = name.split("-")
        # OVITO normalises A–A by N_A²/V; MolForge and MDAnalysis by N_A(N_A − 1)/V (no self pairs)
        conv = n[a] / (n[a] - 1) if a == b else 1.0
        assert _close(xy[:, k + 1] * conv, t[f"g_{name}"]), name


def test_rdf_of_an_fcc_crystal_has_twelve_nearest_neighbours(fcc_dump):
    from MDAnalysis.analysis.rdf import InterRDF
    pl = Pipeline(DumpSource(str(fcc_dump)), [RDF(cutoff=7.0, bins=140)])
    t = pl.results(0)["rdf"].columns
    r = t["r"]
    shells = [(3.0, 12), (4.0, 18), (4.8, 42), (5.4, 54)]           # 12, +6, +24, +12 neighbours
    for rr, n in shells:
        assert t["n_total"][np.searchsorted(r, rr)] == pytest.approx(n)
    u = _mda(fcc_dump)
    ref = InterRDF(u.atoms, u.atoms, nbins=140, range=(0, 7.0), exclusion_block=(1, 1)).run()
    assert _close(ref.results.rdf, t["g_total"])


def test_rdf_refuses_a_cutoff_beyond_half_the_box_and_can_be_cancelled(liquid_dump):
    with pytest.raises(ValueError, match="half the box"):
        Pipeline(DumpSource(str(liquid_dump)), [RDF(cutoff=15.0)]).results(0)
    stop = threading.Event()
    stop.set()
    with pytest.raises(Cancelled):
        Pipeline(DumpSource(str(liquid_dump)), [RDF(cutoff=5.0)]).results(0, cancel=stop)


# ------------------------------------------------------------------------------------------------ coordination
def test_coordination_equals_mdanalysis_and_ovito(liquid_dump, fcc_dump):
    from MDAnalysis.lib.distances import capped_distance
    f = Pipeline(DumpSource(str(fcc_dump)), [Coordination(cutoff=3.0)]).frame(0)
    assert (f.particles["coordination"] == 12).all()

    pl = Pipeline(DumpSource(str(liquid_dump)), [Coordination(cutoff=COORD_CUT, by="type"),
                                                 Coordination(cutoff=COORD_CUT, by="type", neighbors=["2"],
                                                              column="n_type2")])
    f = pl.frame(0)
    u = _mda(liquid_dump)
    pairs = capped_distance(u.atoms.positions, u.atoms.positions, COORD_CUT, box=u.dimensions,
                            return_distances=False)
    pairs = pairs[pairs[:, 0] != pairs[:, 1]]
    assert np.array_equal(np.bincount(pairs[:, 0], minlength=len(u.atoms)), f.particles["coordination"])
    is2 = u.atoms.types.astype(int) == 2
    assert np.array_equal(np.bincount(pairs[is2[pairs[:, 1]], 0], minlength=len(u.atoms)), f.particles["n_type2"])

    pytest.importorskip("ovito")
    from ovito.io import import_file
    from ovito.modifiers import CoordinationAnalysisModifier
    op = import_file(str(liquid_dump))
    op.modifiers.append(CoordinationAnalysisModifier(cutoff=COORD_CUT, number_of_bins=10))
    d = op.compute()
    order = np.argsort(np.asarray(d.particles["Particle Identifier"]))
    assert np.array_equal(np.asarray(d.particles["Coordination"])[order], f.particles["coordination"])


# ------------------------------------------------------------------------------------------------ clusters
def test_clusters_by_cutoff_equal_ovito(liquid_dump):
    f = Pipeline(DumpSource(str(liquid_dump)), [Clusters(mode="cutoff", cutoff=CLUSTER_CUT)]).frame(0)
    c = f.particles["cluster"]
    sizes = f.tables["clusters"].columns["n_atoms"]
    assert f.attributes["n_clusters"] == len(sizes) > 10 and (np.diff(sizes) <= 0).all()
    assert np.array_equal(np.bincount(c)[1:], sizes)
    pytest.importorskip("ovito")
    from ovito.io import import_file
    from ovito.modifiers import ClusterAnalysisModifier
    op = import_file(str(liquid_dump))
    op.modifiers.append(ClusterAnalysisModifier(cutoff=CLUSTER_CUT, sort_by_size=True))
    d = op.compute()
    oc = np.asarray(d.particles["Cluster"])[np.argsort(np.asarray(d.particles["Particle Identifier"]))]
    osizes = np.bincount(oc - oc.min())                                   # OVITO 3.17 numbers clusters from 0
    assert np.array_equal(np.sort(osizes)[::-1], sizes)
    assert len(set(zip(oc.tolist(), c.tolist(), strict=True))) == len(sizes)        # the same partition


def test_clusters_by_bonds_and_only_selected():
    pos = np.arange(30, dtype=float).reshape(10, 3)
    pairs = np.array([[0, 1], [1, 2], [3, 4], [6, 7], [7, 8], [8, 9]])
    fr = Frame({"position": pos, "mass": np.full(10, 12.0)}, Bonds(pairs, np.ones(6, np.int32), "data file"),
               Cell(np.eye(3) * 100, np.zeros(3)))
    out = Clusters().evaluate(fr.copy(), None)
    assert out.particles["cluster"].tolist() == [2, 2, 2, 3, 3, 4, 1, 1, 1, 1]
    assert out.tables["clusters"].columns["mass"].tolist() == [48.0, 36.0, 24.0, 12.0]
    fr.set("selection", np.array([1, 1, 1, 1, 1, 1, 1, 0, 1, 1], bool))       # atom 7 cuts the 6-9 chain
    out = Clusters(only_selected=True).evaluate(fr.copy(), None)
    assert out.particles["cluster"].tolist() == [1, 1, 1, 2, 2, 4, 5, 0, 3, 3]   # ties: lowest atom first
    with pytest.raises(ValueError, match="no bonds"):
        Clusters().evaluate(Frame({"position": pos}, cell=fr.cell), None)


# ------------------------------------------------------------------------------------------------ MSD
def _walk(n=600, frames=60, sigma=0.15, L=20.0, seed=3, drift=0.0):
    rng = np.random.default_rng(seed)
    u = [rng.uniform(0, L, (n, 3))]
    for _ in range(frames - 1):
        u.append(u[-1] + rng.normal(0, sigma, (n, 3)) + drift)
    return np.asarray(u), L


def test_msd_matches_mdanalysis_with_image_flags_and_without(tmp_path):
    from MDAnalysis.analysis.msd import EinsteinMSD
    u, L = _walk()
    types = np.where(np.arange(u.shape[1]) % 3 == 0, 2, 1)
    wrapped = u % L
    images = np.floor(u / L).astype(int)
    steps = [1000 * k for k in range(len(u))]
    d_img = write_dump(tmp_path / "img.dump", [(s, w, types, L) for s, w in zip(steps, wrapped, strict=True)], images)
    d_unw = write_dump(tmp_path / "unw.dump", [(s, x, types, L) for s, x in zip(steps, u, strict=True)],
                       unwrapped=True)
    d_bare = write_dump(tmp_path / "bare.dump", [(s, w, types, L) for s, w in zip(steps, wrapped, strict=True)])
    mda_u = _mda(d_unw, lammps_coordinate_convention="unwrapped")
    ref = EinsteinMSD(mda_u, select="all", msd_type="xyz", fft=False).run().results.timeseries
    ref2 = EinsteinMSD(mda_u, select="type 2", msd_type="xyz", fft=False).run().results.timeseries
    full = dict(max_lag=len(u) - 1, origin_every=1, by="type")
    for dump in (d_img, d_unw, d_bare):
        t = Pipeline(DumpSource(str(dump), timestep_fs=1.0), [MSD(**full)]).results(0)["msd"]
        assert _close(t.columns["msd_all"], ref), dump.name               # MDAnalysis: float32 positions
        assert _close(t.columns["msd_2"], ref2)
        assert np.allclose(t.columns["time_ps"], np.arange(len(u)))
    assert "minimum-image steps" in t.meta["definition"]


def test_msd_of_a_random_walk_gives_its_diffusion_coefficient(tmp_path):
    sigma, dt_ps = 0.15, 1.0                       # per axis per frame: D = sigma² / (2 dt)
    u, L = _walk(n=2000, frames=80, sigma=sigma, drift=0.05)
    steps = [1000 * k for k in range(len(u))]
    dump = write_dump(tmp_path / "w.dump", [(s, x, np.ones(len(x), int), L) for s, x in zip(steps, u, strict=True)],
                      unwrapped=True)
    t = Pipeline(DumpSource(str(dump), timestep_fs=1.0), [MSD(remove_drift=True)]).results(0)["msd"]
    d = float(t.meta["D all"].split()[0])
    assert d == pytest.approx(sigma ** 2 / (2 * dt_ps), rel=0.05)
    assert int(t.meta["positions held"].split()[2]) <= 21           # never the whole trajectory
    assert "m²/s" in t.meta["D all"]


# ------------------------------------------------------------------------------------------------ profiles
def test_profile_of_a_crystal_is_flat_and_fractions_add_up(fcc_dump, liquid_dump):
    pl = Pipeline(DumpSource(str(fcc_dump)), [ComputeProperty(name="mass", expression="63.546"),
                                              Profile(axis="z", bins=6)])
    t = pl.results(1)["profile"].columns
    pos, L = fcc()
    rho = len(pos) * 63.546 / L ** 3 * 1.66053906660
    assert np.allclose(t["density"], rho) and np.allclose(t["position"], (np.arange(6) + 0.5) * L / 6)
    t = Pipeline(DumpSource(str(liquid_dump)), [Profile(axis="x", bins=8, by="type")]).results(0)["profile"]
    c = t.columns
    assert "density" not in c and np.allclose(c["x_1"] + c["x_2"], 1.0)
    _, types, L = liquid(edges=None)
    assert np.allclose((c["n_1"] + c["n_2"]).mean(), len(types) / L ** 3 * 1000)


# ------------------------------------------------------------------------------------------------ time series
def test_time_series_of_reductions(tmp_path):
    u, L = _walk(n=50, frames=5)
    dump = write_dump(tmp_path / "t.dump", [(10 * k, x % L, np.ones(50, int), L) for k, x in enumerate(u)])
    pl = Pipeline(DumpSource(str(dump)), [Select(expression="x < 10"), TimeSeries(quantities=[
        "n_selected", "count(selection)", "mean(x)", "volume"])])
    t = pl.results(1)["series"].columns
    assert t["step"].tolist() == [0, 10, 20, 30, 40]
    assert np.array_equal(t["n_selected"], t["count(selection)"])
    assert np.allclose(t["mean(x)"], [(x % L)[:, 0].mean() for x in u]) and np.allclose(t["volume"], L ** 3)
    with pytest.raises(ValueError, match="per atom"):
        Pipeline(DumpSource(str(dump)), [TimeSeries(quantities=["x"])]).results(0)


# ------------------------------------------------------------------------------------------------ saving
def test_a_pipeline_of_general_modifiers_saves_and_reads_back(tmp_path, liquid_dump):
    mods = [Select(expression='type == 2'), Coordination(cutoff=3.2, by="type", neighbors=["1"]),
            Clusters(mode="cutoff", cutoff=2.3, only_selected=True), AssignColor(color="#009E73"),
            RDF(cutoff=6.0, bins=60, by="type", pairs=["1-2"]), MSD(max_lag=10),
            Profile(axis="y", by="type", groups=["1"]), TimeSeries(quantities=["mean(coordination)"])]
    pl = Pipeline(DumpSource(str(liquid_dump)), mods)
    p = script.save(pl, tmp_path, "general")
    back = script.load(tmp_path, "general")
    assert back.recognised, back.reason
    assert [type(m).__name__ for m in back.pipeline.modifiers] == [type(m).__name__ for m in mods]
    assert back.pipeline.key() == pl.key()
    assert "neighbors=['1']" in p.read_text()
