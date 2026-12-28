"""Stage 4.3: the polymer and network modifiers, the bond/react event log and the cure's topology output
(ADR-0026 §1 and §3; docs/phase4.md §3).

Known answers: periodic diamond networks with one defect each, chains that do or do not wrap the box, random A2 + B3
graphs against Flory–Stockmayer, spheres of known volume for free volume, MDAnalysis for Rg, and the exchange
protocol's own report for bond-exchange events. The event-log rebuild is checked on a real cure (LAMMPS 30 Sep 2026
develop, 20 EGDGE + 10 HMDA, Gasteiger charges, ``tests/fixtures/eventlog_cure``): its bonds must equal the bond
dumps at every frame.
"""
import gzip
from pathlib import Path

import numpy as np
import pytest

from molforge.core.analysis.pipeline import (
    BondExchange,
    Bonds,
    Cell,
    CrosslinkDensity,
    Frame,
    FreeVolume,
    GelPoint,
    LoopsAndDanglingEnds,
    Pipeline,
    RadiusOfGyration,
    TopologySource,
)
from molforge.core.analysis.pipeline import eventlog as el
from molforge.core.analysis.pipeline import network as nw
from molforge.core.analysis.pipeline.sources import Source
from tests.network_graphs import A, chain, diamond, ladder

CURE = Path(__file__).parent / "fixtures" / "eventlog_cure"
R_GAS = 8.314462618


def _frame(pos, bonds, mol, L, element="C", mass=None):
    pairs = np.sort(np.asarray(bonds, np.int64), axis=1)
    n = len(pos)
    part = {"position": np.asarray(pos, float), "id": np.arange(1, n + 1), "mol0": np.asarray(mol, np.int64),
            "mass": np.ones(n) if mass is None else np.asarray(mass, float),
            "element": np.array([element] * n, dtype=object)}
    return Frame(part, Bonds(pairs, np.ones(len(pairs), np.int32), "data file"), Cell(np.eye(3) * L, np.zeros(3)),
                 {"timestep": 0})


def _net(built):
    return CrosslinkDensity().evaluate(_frame(*built), None)


class Frames(Source):
    """An in-memory trajectory for the whole-trajectory modifiers."""

    def __init__(self, frames):
        self._f = frames

    def __len__(self):
        return len(self._f)

    def frame(self, i):
        return self._f[i].copy()


# --------------------------------------------------------------------------------------------------------- networks
def test_diamond_network_known_answers():
    """Perfect diamond: 8 junctions of f = 4, 16 strands, no loops, ν by hand, ξ = 16 − 8 + 1."""
    f = _net(diamond())
    a = f.attributes
    assert a["effective_junctions"] == 8 and a["effective_strands"] == 16
    assert f.tables["functionality"].columns["f"].tolist() == [4]
    assert a["effective_fraction"] == pytest.approx(1.0)
    assert a["percolation"].startswith("percolates (3-periodic")
    nu = 16 / 6.02214076e23 / (A ** 3 * 1e-30)                    # mol/m³, by hand
    assert a["nu_mol_m3"] == pytest.approx(nu, rel=1e-12)
    # the units are those of DMA: E' = 3 nu R T on the rubbery plateau gives back nu
    T = 300.0
    E = 3 * nu * R_GAS * T                                         # Pa
    assert E / (3 * R_GAS * T) == pytest.approx(a["nu_mol_m3"], rel=1e-12)
    assert E / 1e6 == pytest.approx(198.82, rel=1e-3)              # MPa for this hand count
    rho = 40 / (A ** 3) * 1.66053906660                            # 40 atoms of 1 g/mol: g/cm³
    assert a["Mc_g_mol"] == pytest.approx(rho * 1e6 / nu, rel=1e-9)
    assert a["Mc_g_mol"] == pytest.approx(40 / 16, rel=1e-9)       # mass per effective strand
    loops = LoopsAndDanglingEnds().evaluate(_frame(*diamond()), None).attributes
    assert (loops["primary_loops"], loops["secondary_loops"], loops["dangling_units"]) == (0, 0, 0)
    assert loops["cycle_rank"] == 9


def test_one_cut_strand_gives_two_dangling_ends_and_two_f3_junctions():
    f = _net(diamond(cut=True))
    t = f.tables["functionality"].columns
    assert dict(zip(t["f"].tolist(), t["junctions"].tolist(), strict=True)) == {3: 2, 4: 6}
    assert f.attributes["effective_strands"] == 15
    loops = LoopsAndDanglingEnds().evaluate(_frame(*diamond(cut=True)), None).attributes
    assert loops["dangling_units"] == 2 and loops["cycle_rank"] == 8
    roles = f.particles["network_role"]
    assert (roles == 1).sum() == 2                                 # the two halves of the cut strand


def test_primary_loop_is_counted_once_and_adds_no_path():
    f = _net(diamond(primary_loop=True))
    assert f.attributes["effective_junctions"] == 8 and f.attributes["effective_strands"] == 16
    assert f.tables["functionality"].columns["f"].tolist() == [4]
    loops = LoopsAndDanglingEnds().evaluate(_frame(*diamond(primary_loop=True)), None).attributes
    assert loops["primary_loops"] == 1 and loops["secondary_loops"] == 0 and loops["dangling_units"] == 0
    assert loops["loop_fraction"] == pytest.approx(3 / 43)             # by mass: 3 of 43 atoms


def test_secondary_loop_two_strands_to_one_neighbour_count_as_one_path():
    f = _net(diamond(secondary_loop=True))
    assert f.attributes["effective_strands"] == 16
    assert f.tables["functionality"].columns["f"].tolist() == [4]
    loops = LoopsAndDanglingEnds().evaluate(_frame(*diamond(secondary_loop=True)), None).attributes
    assert loops["secondary_loops"] == 1 and loops["primary_loops"] == 0


def test_pendant_chain_is_pruned():
    f = _net(diamond(pendant=True))
    assert f.attributes["effective_junctions"] == 8 and f.attributes["effective_strands"] == 16
    loops = LoopsAndDanglingEnds().evaluate(_frame(*diamond(pendant=True)), None).attributes
    assert loops["dangling_units"] == 3
    assert f.attributes["effective_fraction"] == pytest.approx(40 / 43)     # by mass


def test_moved_hydrogen_joins_its_unit():
    """A unit of one hydrogen bonded only to another unit (moved by a reaction) is part of that unit, not a
    dangling end."""
    pos, bonds, mol, L = diamond()
    n = len(pos)
    pos = np.vstack([pos, pos[0] + [0.0, 0.0, 1.0]])
    bonds = np.vstack([bonds, [0, n]])
    mol = np.append(mol, 999)
    el_ = np.array(["C"] * n + ["H"], dtype=object)
    fr = _frame(pos, bonds, mol, L)
    fr.set("element", el_)
    f = CrosslinkDensity().evaluate(fr, None)
    assert f.attributes["units"] == 24 and f.attributes["effective_junctions"] == 8
    plain = _frame(pos, bonds, mol, L)                              # as carbon it stays a pendant unit
    assert CrosslinkDensity().evaluate(plain, None).attributes["units"] == 25


# --------------------------------------------------------------------------------------------------------- percolation
def _clusters(built):
    pos, bonds, mol, L = built
    m = np.eye(3) * L
    g = nw.unit_graph(len(pos), bonds, nw.bond_vectors(pos, bonds, m), m, mol)
    return nw.clusters(g)


@pytest.mark.parametrize("one_molecule", [False, True])
def test_a_chain_wrapping_the_box_percolates(one_molecule):
    cl = _clusters(chain(wrap=True, one_molecule=one_molecule))
    assert len(cl) == 1 and cl[0].rank == 1 and cl[0].directions() == "x"
    assert cl[0].cycles.tolist() in ([[1, 0, 0]], [[-1, 0, 0]])


def test_the_same_chain_closed_inside_the_box_does_not():
    cl = _clusters(chain(wrap=False))
    assert len(cl) == 1 and not cl[0].percolates


def test_a_network_percolating_in_x_only_reports_x():
    cl = _clusters(ladder())
    assert len(cl) == 1 and cl[0].rank == 1 and cl[0].directions() == "x"


def test_percolation_without_positions_from_bond_vectors_only():
    """The walk over bond vectors gives the same shifts as the positions do (a cure's bond dump has no positions)."""
    pos, bonds, mol, L = diamond(cut=True)
    m = np.eye(3) * L
    v = nw.bond_vectors(pos, bonds, m)
    a = nw.unit_graph(len(pos), bonds, v, m, mol, positions=pos)
    b = nw.unit_graph(len(pos), bonds, v, m, mol)
    ra, rb = nw.reduce_network(a), nw.reduce_network(b)
    assert [c.rank for c in nw.clusters(a)] == [c.rank for c in nw.clusters(b)] == [3]
    assert (ra.n_strands, len(ra.junctions)) == (rb.n_strands, len(rb.junctions)) == (15, 8)


# --------------------------------------------------------------------------------------------------------- gel point
def _a2b3(n_units, seed, ps):
    rng = np.random.default_rng(seed)
    n_b3 = n_units * 2 // 5
    n_a2 = n_units - n_b3                                    # 3 A2 : 2 B3, equal numbers of A and B groups
    a = np.repeat(np.arange(n_a2), 2)
    b = np.repeat(np.arange(n_a2, n_units), 3)
    rng.shuffle(a)
    rng.shuffle(b)
    m = min(len(a), len(b))
    edges = np.column_stack([a[:m], b[:m]])
    shifts = rng.integers(-1, 2, size=(m, 3))               # random images: cycles wrap unless they cancel
    mw, perc = [], []
    for p in ps:
        k = int(round(p * m))
        g = nw.UnitGraph(n_units, np.arange(n_units), edges[:k], shifts[:k], np.zeros((k, 2), np.int64),
                         np.ones(n_units), np.ones(n_units, np.int64))
        top, masses = nw.largest(g)
        mw.append(nw.weight_average(masses))
        perc.append(top.percolates)
    return ps[int(np.argmax(mw))], (ps[int(np.argmax(perc))] if any(perc) else np.nan)


def test_gel_point_of_random_a2_b3_against_flory_stockmayer():
    """The peak of the reduced weight-average size lies just above p_c = 1/√2, closer for more units (the finite-
    size shift falls as N^(-1/3)); the largest cluster first percolates near it."""
    pc = nw.flory_stockmayer(2, 3)["p_A"]
    assert pc == pytest.approx(1 / np.sqrt(2))
    ps = np.round(np.arange(0.60, 0.86, 0.005), 4)
    small = [_a2b3(3000, s, ps) for s in range(3)]
    large = [_a2b3(30000, s, ps) for s in range(3)]
    p_small = np.mean([p for p, _ in small])
    p_large = np.mean([p for p, _ in large])
    assert abs(p_small - pc) < 0.06 and abs(p_large - pc) < 0.03
    assert abs(p_large - pc) < abs(p_small - pc)
    assert abs(np.nanmedian([q for _, q in large]) - pc) < 0.05


def test_flory_stockmayer_off_stoichiometry():
    fs = nw.flory_stockmayer(4, 2, ratio=0.8)
    assert fs["p_A"] == pytest.approx(1 / np.sqrt(0.8 * 3 * 1))
    assert fs["p_B"] == pytest.approx(0.8 * fs["p_A"])


# --------------------------------------------------------------------------------------------------------- event log
def _cure_source(**kw):
    return TopologySource(CURE / "data.in", bonds=CURE / "bonds.cure.dump.gz", events=CURE / "reactions.cure.json.gz",
                          log=CURE / "log.lammps", **kw)


def test_event_log_rebuild_equals_the_bond_dumps_of_a_real_cure():
    src = _cure_source()
    rb = src.rebuild()
    s = rb.summary()
    assert s["unmatched"] == 0 and s["ambiguous"] == 0 and s["complete"]
    assert s["events"] == 31 and s["per_reaction"] == {"epoxy_amine_1": 20, "epoxy_amine_2": 11}
    assert s["repeat_listings_dropped"] > 0                       # sites listed again while still held
    assert s["symmetric_sites"] > 0                               # e.g. the amine's two equivalent hydrogens
    cmp = src.timeline().compare_all()
    assert cmp == {"steps": 21, "differ": 0, "max_difference": 0}
    # the conversion from the events equals the cure log's v_conversion at every frame
    log_only = TopologySource(CURE / "data.in", bonds=CURE / "bonds.cure.dump.gz", log=CURE / "log.lammps")
    for i in range(len(src)):
        assert src.frame(i).attributes["conversion"] == pytest.approx(log_only.frame(i).attributes["conversion"])
    # between dumps the bonds come from the event log
    tl = src.timeline()
    b = tl.at(int(tl.steps[5]) + 500)
    assert b.source == "event log"


def test_event_log_without_bond_dumps(tmp_path):
    src = TopologySource(CURE / "data.in", events=CURE / "reactions.cure.json.gz", log=CURE / "log.lammps",
                         interval=2000)
    fr = src.frame(len(src) - 1)
    assert fr.bonds.source == "event log" and fr.attributes["reactions"] == 31


def test_an_unterminated_event_log_is_read_up_to_its_last_complete_step(tmp_path):
    text = gzip.decompress((CURE / "reactions.cure.json.gz").read_bytes()).decode()
    cut = text[: len(text) // 2]
    p = tmp_path / "reactions.json"
    p.write_text(cut, encoding="utf-8")
    full = el.read(CURE / "reactions.cure.json.gz", {"epoxy_amine_1": 100, "epoxy_amine_2": 100})
    part = el.read(p, {"epoxy_amine_1": 100, "epoxy_amine_2": 100})
    assert not part.complete and part.notes
    assert 0 < len(part.events) < len(full.events)
    assert [e.step for e in part.events] == [e.step for e in full.events[: len(part.events)]]


def test_lammps_versions_with_the_event_log():
    assert not el.supports_event_log("29 Aug 2024 - Update 3")
    assert el.supports_event_log("10 Dec 2025")
    assert el.supports_event_log("30 Sep 2026 - Development - a0e2bd6")
    assert el.supports_event_log(20251210) and not el.supports_event_log(20250722)
    assert not el.supports_event_log("")


def test_gel_point_of_the_real_cure():
    pl = Pipeline(_cure_source(), [GelPoint(f_a=4, f_b=2, ratio=1.0)])
    t = pl.results(0)["gelation"]
    c = t.columns
    assert np.all(np.diff(c["conversion"]) >= 0) and c["conversion"][-1] == pytest.approx(0.775)
    k = int(np.argmax(c["mw_reduced"]))
    assert t.meta["gel point (conversion)"] == pytest.approx(c["conversion"][k])
    first = int(np.flatnonzero(c["percolates"] == 1)[0])
    assert t.meta["percolation (conversion)"] == pytest.approx(c["conversion"][first])
    assert t.meta["Flory-Stockmayer p_c (limiting groups)"] == pytest.approx(1 / np.sqrt(3))
    assert "bond dump" in t.meta["bonds from"]
    assert c["largest_fraction"][-1] > c["largest_fraction"][0]


# --------------------------------------------------------------------------------------------------------- cure output
def test_cure_script_writes_bond_dumps_and_the_event_log():
    script = (CURE / "in.cure").read_text()
    assert "compute         mfbvec all bond/local dx dy dz" in script
    assert 'dump_modify     mfbonds format line "%.0f %.0f %.0f %.2f %.2f %.2f"' in script
    assert "bond/react stabilization yes statted 0.03 file reactions.cure.json" in script
    assert script.index("undump          mfbonds") < script.index("unfix           rxn")


def test_bond_dump_settings_and_storage():
    from molforge.core.react import bondreact as br
    from molforge.core.react import crosslink as cl
    cs = cl.CureSettings(timestep=1.0, max_steps=320000)
    assert br.bond_dump_every(cs, br.BondReactSettings()) == 2000                  # 2 ps default
    assert br.bond_dump_every(cs, br.BondReactSettings(bond_dump_ps=None)) is None
    with pytest.raises(br.CureError):
        br.bond_dump_every(cs, br.BondReactSettings(bond_dump_ps=0.5))
    assert br.with_event_log(br.BondReactSettings(), "29 Aug 2024 - Update 3").event_log is False
    assert br.with_event_log(br.BondReactSettings(), "30 Sep 2026 - Development").event_log is True
    assert br.with_event_log(br.BondReactSettings(event_log=False), "30 Sep 2026").event_log is False


def test_bond_dump_columns_give_vectors():
    src = _cure_source()
    fr = src.frame(10)
    assert fr.bonds.vectors is not None and np.isfinite(fr.bonds.vectors).all()
    d = np.linalg.norm(fr.bonds.vectors, axis=1)
    assert 0.9 < d.min() and d.max() < 2.0                         # bond lengths, Å
    assert fr.attributes["positions"].startswith("data file")


# --------------------------------------------------------------------------------------------------------- Rg
def test_radius_of_gyration_against_mdanalysis():
    mda = pytest.importorskip("MDAnalysis")
    rng = np.random.default_rng(3)
    L, n_chain, per = 20.0, 6, 12
    pos, bonds, mol, mass = [], [], [], []
    for c in range(n_chain):
        p = rng.uniform(0, L, 3)
        for k in range(per):
            if k:
                step = rng.normal(0, 1, 3)
                p = p + 1.5 * step / np.linalg.norm(step)
                bonds.append((len(pos) - 1, len(pos)))
            pos.append(p.copy())
            mol.append(c + 1)
            mass.append(12.011 if k % 2 else 15.999)
    true = np.array(pos)
    wrapped = true % L
    fr = _frame(wrapped, bonds, mol, L, mass=mass)
    pl = Pipeline(Frames([fr]), [RadiusOfGyration(per="molecule", by="mol0")])
    t = pl.results(0)["rg_molecules"].columns

    u = mda.Universe.empty(len(pos), n_residues=n_chain, atom_resindex=np.array(mol) - 1, trajectory=True)
    u.add_TopologyAttr("masses", np.array(mass))
    u.add_bonds(bonds)
    u.dimensions = [L, L, L, 90, 90, 90]
    u.atoms.positions = wrapped
    u.atoms.unwrap(compound="fragments")
    ref = np.array([r.atoms.radius_of_gyration() for r in u.residues])
    assert np.allclose(t["rg_mean"], ref, rtol=1e-6)
    # and the same as Rg of the unwrapped chains built here
    for c in range(n_chain):
        x, w = true[np.array(mol) == c + 1], np.array(mass)[np.array(mol) == c + 1]
        cm = (x * w[:, None]).sum(0) / w.sum()
        assert t["rg_mean"][c] == pytest.approx(np.sqrt((w * ((x - cm) ** 2).sum(1)).sum() / w.sum()), rel=1e-9)


# --------------------------------------------------------------------------------------------------------- free volume
def _spheres(centres, L=10.0):
    pos = np.asarray(centres, float)
    return Frame({"position": pos, "element": np.array(["C"] * len(pos), dtype=object), "id": np.arange(1, len(pos) + 1)},
                 Bonds.empty(), Cell(np.eye(3) * L, np.zeros(3)), {"timestep": 0})


def _sphere(a):
    return 4 / 3 * np.pi * a ** 3


def _lens(a, d):
    return np.pi * (4 * a + d) * (2 * a - d) ** 2 / 12


def test_free_volume_of_one_and_two_spheres():
    R, L = 1.70, 10.0
    fv = FreeVolume(spacing=0.1, probe_max=1.0, probe_step=0.5)
    one = Pipeline(Frames([_spheres([[5, 5, 5]])]), [fv]).results(0)["ffv"].columns
    two = Pipeline(Frames([_spheres([[5, 5, 4], [5, 5, 6]])]), [fv]).results(0)["ffv"].columns
    for k, p in enumerate(one["probe"]):
        a = R + p
        assert one["ffv"][k] == pytest.approx(1 - _sphere(a) / L ** 3, rel=2e-3)
        assert two["ffv"][k] == pytest.approx(1 - (2 * _sphere(a) - _lens(a, 2.0)) / L ** 3, rel=2e-3)
    # halving the grid spacing changes FFV by under 1 %
    assert np.all(one["relative_change"] < 0.01)


def test_free_volume_frame_average_and_standard_error():
    R, L = 1.70, 10.0
    frames = [_spheres([[5, 5, 5]]), _spheres([[2, 2, 2], [7, 7, 7]]), _spheres([[2, 2, 2], [7, 7, 7], [2, 7, 2]])]
    t = Pipeline(Frames(frames), [FreeVolume(spacing=0.1, probe_max=0.0)]).results(0)["ffv"]
    exact = np.array([1 - k * _sphere(R) / L ** 3 for k in (1, 2, 3)])
    assert t.columns["ffv"][0] == pytest.approx(exact.mean(), rel=2e-3)
    assert t.columns["ffv_se"][0] == pytest.approx(exact.std(ddof=1) / np.sqrt(3), rel=2e-2)
    assert "Bondi" in t.meta["definition"] and t.meta["converged"]
    cav = Pipeline(Frames(frames[:1]), [FreeVolume(spacing=0.2, probe_max=0.0)]).results(0)["cavities"]
    assert cav.meta["cavities per frame"] == 1                     # one connected free region around a sphere


def test_free_volume_refuses_unknown_elements():
    fr = _spheres([[5, 5, 5]])
    fr.set("element", np.array(["Xx"], dtype=object))
    with pytest.raises(ValueError, match="no bondi radius"):
        Pipeline(Frames([fr]), [FreeVolume()]).results(0)


# --------------------------------------------------------------------------------------------------------- exchange
def test_bond_exchange_matches_the_exchange_protocol(tmp_path):
    """The modifier and ``protocol/analysis.exchange_topology`` on the same bond dumps: the same intact fraction,
    partner changes, rate and KWW fit."""
    from molforge.core.analysis.pipeline import Topology
    from molforge.core.protocol import analysis as pa
    rng = np.random.default_rng(11)
    partner = {}
    topo = Topology.from_data(CURE / "data.in")
    atoms = topo.ids[topo.element == 1][:40]                     # hydrogens: never bonded to each other
    for a, b in atoms.reshape(-1, 2):
        partner[a], partner[b] = b, a
    lines = []
    for f in range(30):
        if f:
            for _ in range(2):
                a, c = rng.choice(atoms, 2, replace=False)
                b, d = partner[a], partner[c]
                if len({a, b, c, d}) == 4:
                    partner[a], partner[c], partner[b], partner[d] = c, a, d, b
        pairs = sorted({(min(a, b), max(a, b)) for a, b in partner.items()})
        lines += ["ITEM: TIMESTEP", str(f * 1000), "ITEM: NUMBER OF ENTRIES", str(len(pairs)),
                  "ITEM: BOX BOUNDS pp pp pp", "0 10", "0 10", "0 10", "ITEM: ENTRIES c_d[1] c_d[2] c_d[3]"]
        lines += [f"{a} {b} 99" for a, b in pairs]
    (tmp_path / "bonds.x.dump").write_text("\n".join(lines) + "\n")
    ref = pa.exchange_topology(tmp_path, "x", [99], timestep_fs=1.0)
    src = TopologySource(CURE / "data.in", bonds=tmp_path / "bonds.x.dump", dynamic_types=[99], timestep_fs=1.0)
    t = Pipeline(src, [BondExchange()]).results(0)["exchange"]
    assert np.allclose(t.columns["fraction_intact"], ref["fraction_intact"])
    assert t.meta["partner changes per bond (mean)"] == pytest.approx(ref["partner_changes_per_bond_mean"])
    assert t.meta["partner changes per bond per ns"] == pytest.approx(ref["partner_changes_per_bond_per_ns"])
    if "tau" in ref["kww"]:
        assert t.meta["KWW tau"] == pytest.approx(ref["kww"]["tau"])
    assert t.meta["exchanges"] > 0 and t.columns["exchanges"].sum() == t.meta["exchanges"]


# --------------------------------------------------------------------------------------------------------- saving
def test_network_pipeline_saves_and_loads(tmp_path):
    from molforge.core.analysis.pipeline import script
    src = TopologySource(str(CURE / "data.in"), bonds=str(CURE / "bonds.cure.dump.gz"),
                         events=str(CURE / "reactions.cure.json.gz"))
    pl = Pipeline(src, [CrosslinkDensity(), GelPoint(f_a=4, f_b=2)])
    script.save(pl, tmp_path, "gel")
    back = script.load(tmp_path, "gel")
    assert back.pipeline is not None and back.pipeline.key() == pl.key()


# --------------------------------------------------------------------------------------------------------- units
def test_units_sidecar_written_staged_and_read(tmp_path):
    """After a cure ``mol`` holds the network's pieces and the precursors travel in ``<data>.units`` (user decision
    2026-11-27): written with the data file, copied with it into a job, and read by the sources."""
    from molforge.core.analysis.pipeline import DataSource, DumpSource
    from molforge.core.io.lammps_data import read_data, units_path, write_data
    from molforge.core.model.system import System
    from tests.analysis_frames import write_dump
    r = read_data(CURE / "data.in")
    s = System("net")
    s.add_atoms(r.atoms["element"], r.atoms["position"], charge=r.atoms["charge"])
    s.add_bonds(r.topology["bonds"]["atoms"])
    s.cell = r.cell
    precursors = np.asarray(r.atoms["mol"], np.int64)
    s.atoms["unit"] = precursors.copy()
    s.atoms["mol"] = np.ones(s.n_atoms, np.int64)                  # one connected network
    data = write_data(s, tmp_path / "net.data")
    side = units_path(data)
    assert side.exists() and side.read_text().splitlines()[2] == f"1 {precursors[0]}"
    fr = DataSource(data).frame(0)
    assert np.array_equal(fr.particles["mol0"], precursors) and np.all(fr.particles["mol"] == 1)
    f = CrosslinkDensity().evaluate(fr, None)
    assert f.attributes["units"] == 30 and "network_warning" not in f.attributes
    # a job's own data and dump files share the input's atom IDs: the one sidecar in the folder is used
    job = tmp_path / "job"
    job.mkdir()
    (job / "eq.data").write_text(data.read_text())
    (job / "data.in.units").write_text(side.read_text())
    pos = r.atoms["position"]
    write_dump(job / "dump.lammpstrj", [(0, pos, np.ones(len(pos), int), float(r.cell.matrix[0, 0]))])
    d = DumpSource(job / "dump.lammpstrj", data=job / "eq.data").frame(0)
    assert np.array_equal(d.particles["mol0"], precursors)
    # without units the data file is written without a sidecar, and a stale one is removed
    del s.atoms["unit"]
    write_data(s, data)
    assert not side.exists()


def test_cured_networks_carry_their_precursors():
    from molforge.core.model.system import Cell, System
    from molforge.core.react import bondreact as br
    from molforge.core.react import weld
    box = System("box")
    box.add_atoms(np.array([6, 6, 6, 6]), np.zeros((4, 3)))
    box.atoms["mol"] = np.array([1, 1, 2, 2])
    assert br.precursor_units(box).tolist() == [1, 1, 2, 2]
    box.atoms["unit"] = np.array([5, 5, 6, 6])
    assert br.precursor_units(box).tolist() == [5, 5, 6, 6]       # a network keeps its own units
    a = box.copy()
    a.cell = Cell.orthorhombic(10, 10, 10)
    a.atoms["position"] = np.array([[1, 1, 1], [2, 1, 1], [3, 1, 1], [4, 1, 1]], float)
    st = weld.stack(a, a.copy(), gap=3.0)
    assert st.atoms["unit"].tolist() == [5, 5, 6, 6, 11, 11, 12, 12]


def test_units_from_another_data_file_and_the_cured_ids_warning():
    """A network whose molecule IDs are its clusters (what MolForge writes after a cure) is flagged; the units can
    come from the data file the cure started from, matched by atom ID."""
    from molforge.core.analysis.pipeline import DataSource
    pos, bonds, mol, L = diamond()
    fr = _frame(pos, bonds, np.ones(len(pos), np.int64), L)
    f = CrosslinkDensity().evaluate(fr, None)
    assert "look like those of a cured network" in f.attributes["network_warning"]
    a = DataSource(CURE / "data.in").frame(0)
    b = DataSource(CURE / "data.in", units=CURE / "data.in").frame(0)
    assert np.array_equal(a.particles["mol0"], b.particles["mol0"])
    assert "network_warning" not in CrosslinkDensity().evaluate(_frame(*diamond()), None).attributes


@pytest.mark.lammps
@pytest.mark.amber
@pytest.mark.slow
def test_a_fresh_cure_with_the_event_log(tmp_path):
    """Runs a small cure with the local LAMMPS when it has bond/react's file keyword (10Dec2025 or later): the event
    log's rebuild equals the bond dumps at every frame."""
    from molforge.core import workflow as wf
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.engine import lammps as engine
    from molforge.core.react import bondreact as br
    from molforge.core.react import crosslink as cl
    from molforge.core.react import network as rn
    from molforge.core.react import reaction as rx
    if not el.supports_event_log(engine.version_string()):
        pytest.skip(f"LAMMPS {engine.version_string() or '?'} predates bond/react's file keyword")
    smi = {"butylamine": "CCCCN", "gme": "COCC1CO1", "hmda": "NCCCCCCN", "egdge": "C1OC1COCCOCC1CO1",
           "adduct1": "CCCCNCC(O)COC", "adduct2": "CCCCN(CC(O)COC)CC(O)COC"}
    mol = {}
    for name, s in smi.items():
        m = from_smiles(s, name)
        wf.parametrize(m, "gasteiger", allow_analogs=True, workdir=tmp_path / name)
        mol[name] = m
    t1 = rx.build_template(rx.EPOXY_AMINE_PRIMARY, [mol["butylamine"], mol["gme"]], mol["adduct1"])
    t2 = rx.build_template(rx.EPOXY_AMINE_SECONDARY, [mol["adduct1"], mol["gme"]], mol["adduct2"])
    ff = rn.build_ff(list(mol.values()), tmp_path / "ff")
    box = rn.mixture([(mol["egdge"], 20), (mol["hmda"], 10)], 1.0, ff, seed=5, workdir=tmp_path / "pack")
    cs = cl.CureSettings(T=500.0, equil_steps=200, max_steps=8000, target=0.95, seed=99, accel="cpu", threads=1)
    res = br.cure_bond_react(box, [t1, t2], [mol["hmda"], mol["egdge"], mol["egdge"]], ff, tmp_path / "cure", cs,
                             br.BondReactSettings(bond_dump_ps=1.0))
    job = tmp_path / "cure"
    src = TopologySource(job / "data.in", bonds=job / br.BOND_DUMP_NAME, events=job / br.EVENT_LOG_NAME,
                         log=job / "log.lammps")
    s = src.rebuild().summary()
    assert s["unmatched"] == 0 and s["events"] == sum(res.reactions.values())
    assert src.timeline().compare_all()["differ"] == 0
