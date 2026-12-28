"""Bond exchange (Phase 3b, ADR-0021): exchange reactions, degenerate templates, the Reactor on one site,
conservation, fix bond/react exchange runs, and the improper-order check of the topology comparison.

Charges are Gasteiger (fast, local): these tests check bookkeeping, not charge quality.
"""
import re

import numpy as np
import pytest

from molforge.core import workflow as wf
from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.react import bondreact as br
from molforge.core.react import exchange as xc
from molforge.core.react import network as nw
from molforge.core.react import reaction as rx
from molforge.core.react import recipes as rc


@pytest.fixture(scope="module")
def dmds(tmp_path_factory):
    wd = tmp_path_factory.mktemp("dmds")
    m = from_smiles("CSSC", "dmds")
    wf.parametrize(m, "gasteiger", workdir=wd / "ff")
    t = rx.build_template(rx.DISULFIDE_METATHESIS, [m, m], [m, m])
    ff = nw.build_ff([m], wd / "types")
    return m, t, ff, wd


def test_disulfide_metathesis_definition():
    r = rx.DISULFIDE_METATHESIS
    assert r.edits() == ([(1, 2), (3, 4)], [(1, 3), (2, 4)])
    assert r.kind == "exchange" and r.cutoff == 4.12 and r.rmin > 2.095 and r.constraints == ((2, 4, 0.0, 4.12),)
    assert "arXiv:2304.05518" in r.citation
    assert rc.rdef_from_dict(rc.rdef_to_dict(r)) == r                        # saved recipes keep the new fields


def test_recipe_round_trip_keeps_the_exchange():
    r = rc.epoxy_disulfide()
    assert r.exchanges[0][0] is rx.DISULFIDE_METATHESIS and r.exchange_seed == ["amine", "amine"]
    back = rc.recipe_from_dict(rc.recipe_to_dict(r))
    assert back.exchanges == r.exchanges and back.exchange_seed == r.exchange_seed and back.steps == r.steps
    with pytest.raises(rc.RecipeError, match="disulfide"):
        rc.epoxy_disulfide(amine="NCCCCCCN")


@pytest.mark.amber
def test_exchange_template_is_degenerate(dmds):
    m, t, _, _ = dmds
    assert xc.degenerate(t) and not t.changed                               # same molecules out as in
    assert np.allclose(t.post_q, t.pre.atoms["charge"])
    assert xc.dynamic_bond_types([t]) == {("ss", "ss")}


def _two_disulfides(m, gap):
    """Two DMDS molecules, the second's S-S bond parallel to the first's at ``gap`` Å."""
    s = rx.concat([m.copy(), m.copy()], "pair", gap=0.0)
    s.topology["bonds"]["atoms"]
    S = np.flatnonzero(s.atoms["element"] == 16)
    a, b = S[:2], S[2:]
    for k in (0, 1):                                                        # align each molecule's S-S along x
        idx = np.arange(k * m.n_atoms, (k + 1) * m.n_atoms)
        s1, s2 = (a if k == 0 else b)
        u = s.positions[s2] - s.positions[s1]
        u /= np.linalg.norm(u)
        x = np.array([1.0, 0.0, 0.0])
        v = np.cross(u, x)
        c = float(u @ x)
        if np.linalg.norm(v) > 1e-9:
            vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
            rot = np.eye(3) + vx + vx @ vx / (1 + c)
        else:
            rot = np.eye(3) if c > 0 else -np.eye(3)
        p = (s.positions[idx] - s.positions[s1]) @ rot.T
        s.positions[idx] = p + np.array([0.0, k * gap, 0.0])
    return s, a, b


@pytest.mark.amber
def test_reactor_exchanges_one_site_and_conserves_everything(dmds):
    m, t, _, _ = dmds
    s, a, b = _two_disulfides(m, 3.6)
    before = s.copy()
    r = rx.Reactor(s, [t])
    cands = r.candidates(t)
    assert cands and all(d > t.rdef.rmin for d, _, _ in cands)               # no S paired with its own partner
    d, i, j = cands[0]
    mapping = r.match(t, i, j)
    assert mapping is not None and r.satisfies(t, mapping)
    ev = r.react(t, mapping)
    assert abs(ev.offset) < 1e-12                                           # degenerate: no charge offset
    bonds = rx._bondset(s)
    assert (min(i, j), max(i, j)) in bonds and len(bonds) == len(rx._bondset(before))
    c = xc.conservation(before, s, [t])
    assert c["conserved"] and c["exchanged_fraction"] == 1.0 and c["max_charge_change"] < 1e-12
    assert c["molecules_after"] == 2 and c["types_unchanged"]


@pytest.mark.amber
def test_second_pair_constraint_refuses_a_stretched_bond(dmds):
    m, t, _, _ = dmds
    s, a, b = _two_disulfides(m, 3.6)
    # invert the second molecule through its first S: a0-b0 stays 3.6 A, its partner b1 now points away, so
    # a1-b1 is about 5.5 A and the cross pairs a0-b1, a1-b0 are about 4.17 A (beyond the cutoff)
    idx = np.arange(m.n_atoms, 2 * m.n_atoms)
    centre = s.positions[b[0]].copy()
    s.positions[idx] = 2 * centre - s.positions[idx]
    dist = lambda x, y: float(np.linalg.norm(s.positions[x] - s.positions[y]))
    assert dist(a[0], b[0]) < 4.12 < dist(a[1], b[1]) and min(dist(a[0], b[1]), dist(a[1], b[0])) > 4.12
    r = rx.Reactor(s, [t])
    cands = r.candidates(t)
    assert {frozenset((i, j)) for _, i, j in cands} == {frozenset((int(a[0]), int(b[0])))}
    for _, i, j in cands:                                                   # the site matches, the constraint refuses it
        mapping = r.match(t, i, j)
        assert mapping is not None and not r.satisfies(t, mapping)


@pytest.mark.amber
def test_bond_react_exchange_templates(dmds, tmp_path):
    m, t, ff, _ = dmds
    sites = br.site_templates([t], [m, m], ff)
    st = sites[0]
    assert not br.check_unambiguous(sites)
    assert list(st.pre.atoms["gaff_type"]) == list(st.post.atoms["gaff_type"])     # no type changes
    assert np.allclose(st.pre.atoms["charge"], st.post.atoms["charge"])
    text = br.map_file(st, None)
    a, b = st.mapped[2] + 1, st.mapped[4] + 1
    assert f"distance {a} {b} 0.0 4.12" in text
    box = nw.mixture([(m, 20)], 1.0, ff, seed=3, workdir=tmp_path / "pack")
    files, _, _ = xc.write_exchange_job(box, [t], [m, m], ff, tmp_path / "x", xc.ExchangeSettings(steps=100))
    inp = files["in.exchange"].read_text()
    assert re.search(r"react disulfide_metathesis all 10 2\.5 4\.12 ", inp) and "prob 0.01" in inp
    atoms, bonds = xc.dynamic_type_ids(box, [t])                           # the ss atom type and the ss-ss bond type
    assert [box.types["atom"][a - 1].label for a in atoms] == ["ss"] and [box.types["bond"][b - 1].label for b in bonds] == ["ss-ss"]
    assert f"group           dynx type {atoms[0]}" in inp and "dump            bdump dynx local 10000 bonds.dynamic.dump" in inp
    assert inp.index("dump            bdump") < inp.index("run             100") < inp.index("undump          bdump")
    with pytest.raises(xc.ExchangeError, match="exchange reactions"):
        xc.write_exchange_job(box, [rx.build_template(rx.EPOXY_AMINE_PRIMARY, *_epoxy_models(tmp_path))], [m], ff,
                              tmp_path / "y")


def _epoxy_models(wd):
    mol = {}
    for name, smi in {"ba": "CCCCN", "gme": "COCC1CO1", "ad": "CCCCNCC(O)COC"}.items():
        s = from_smiles(smi, name)
        wf.parametrize(s, "gasteiger", allow_analogs=True, workdir=wd / name)
        mol[name] = s
    return [mol["ba"], mol["gme"]], mol["ad"]


@pytest.mark.bond_react
@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
@pytest.mark.slow
def test_bond_react_exchange_in_a_disulfide_liquid(dmds, tmp_path):
    """100 dimethyl disulfides at 400 K: fix bond/react exchanges partners and conserves the network."""
    m, t, ff, _ = dmds
    box = nw.mixture([(m, 100)], 1.05, ff, seed=11, workdir=tmp_path / "pack")
    xs = xc.ExchangeSettings(T=400.0, steps=3000, accel="cpu", threads=2, thermo_every=200, bond_dump_every=500)
    out = xc.run_exchange(box, [t], [m, m], ff, tmp_path / "x", xs)
    topo = out.topology_relaxation                                          # read from the dynamic-bond snapshots
    assert topo["n_bonds"] == 100 and len(topo["time_ps"]) == 7 and topo["fraction_intact"][0] == 1.0
    assert topo["fraction_intact"][-1] == pytest.approx(1.0 - out.conservation["exchanged_fraction"])
    c = out.conservation
    assert sum(out.exchanges.values()) > 0 and c["exchanged_fraction"] > 0, out.exchanges
    assert c["conserved"] and c["molecules_after"] == 100 and c["max_charge_change"] < br.CHARGE_TOL
    assert all(v["identical"] for v in out.topology_check.values()), out.topology_check
    assert out.rate_per_site_per_ns > 0 and not out.notes
    assert out.history and out.history[-1]["exchanges"] == sum(out.exchanges.values())


@pytest.mark.amber
def test_improper_order_differences_are_named(tmp_path):
    """An improper whose two outer atoms of the same type are swapped is the same term in another order:
    the topology check says so instead of reporting a mismatch."""
    from molforge.core.io.lammps_data import write_data
    m = from_smiles("Cc1ccccc1N", "toluidine")
    wf.parametrize(m, "gasteiger", workdir=tmp_path / "ff")
    ff = nw.build_ff([m], tmp_path / "types")
    box = nw.mixture([(m, 2)], 0.5, ff, seed=5, workdir=tmp_path / "pack")
    write_data(box, tmp_path / "out.data", "full")
    lines = (tmp_path / "out.data").read_text().splitlines()
    k = lines.index("Impropers") + 2
    labels = [box.types["improper"][int(x)].label for x in box.topology["impropers"]["type"]]
    tied = next(n for n, lb in enumerate(labels) if lb.split("-")[0] == lb.split("-")[1])
    f = lines[k + tied].split()
    f[2], f[3] = f[3], f[2]                                                 # swap the two tied outer atoms
    lines[k + tied] = " ".join(f)
    (tmp_path / "out.data").write_text("\n".join(lines) + "\n")
    _, rep = br.read_network(box, tmp_path / "out.data", ff)
    imp = rep["impropers"]
    assert not imp["identical"] and imp["ok"] and imp["same_up_to_outer_order"] and imp["order_differences"] == 1
    assert rep["bonds"]["identical"] and rep["angles"]["identical"]


_HMOVE = {
    "transesterification": (rx.TRANSESTERIFICATION, [("methanol", "CO"), ("ethyl_acetate", "CCOC(C)=O")],
                            [("methyl_acetate", "COC(C)=O"), ("ethanol", "CCO")], {"oh": "os", "os": "oh"}),
    "thiol-disulfide": (rx.THIOL_DISULFIDE, [("ethanethiol", "CCS"), ("dmds", "CSSC")],
                        [("ems", "CCSSC"), ("methanethiol", "CS")], {"sh": "ss", "ss": "sh"}),
}


def _hmove(tmp_path, name):
    rdef, reac, prod, _ = _HMOVE[name]
    mol = {}
    for n, smi in reac + prod:
        m = from_smiles(smi, n)
        wf.parametrize(m, "gasteiger", workdir=tmp_path / "ff" / n)
        mol[n] = m
    t = rx.build_template(rdef, [mol[n] for n, _ in reac], [mol[n] for n, _ in prod])
    return mol, t, [mol[n] for n, _ in reac]


def test_hydrogen_moving_exchange_definitions():
    t, s = rx.TRANSESTERIFICATION, rx.THIOL_DISULFIDE
    assert t.edits() == ([(1, 5), (2, 3)], [(1, 2), (3, 5)]) and t.h_moves[0][:2] == (5, 3)
    assert s.edits() == ([(1, 4), (2, 3)], [(1, 2), (3, 4)]) and s.h_moves[0][:2] == (4, 3)
    assert t.kind == s.kind == "exchange" and "Chem. Sci. 2016, 7, 30-38" in t.citation
    from rdkit import Chem
    acid = Chem.AddHs(Chem.MolFromSmiles("CC(=O)O"))
    assert not acid.HasSubstructMatch(t.patterns()[0])                     # a carboxylic acid OH is not an alcohol
    assert rc.rdef_from_dict(rc.rdef_to_dict(t)) == t


@pytest.mark.amber
@pytest.mark.parametrize("name", list(_HMOVE))
def test_hydrogen_moving_exchange_templates(tmp_path, name):
    _, t, _ = _hmove(tmp_path, name)
    swaps = _HMOVE[name][3]
    assert {t.pre_types[i]: t.post_types[i] for i in t.changed} == swaps    # the two heteroatoms swap types
    assert not xc.degenerate(t)
    assert abs(float(t.post_q[t.charge_region].sum() - t.pre.atoms["charge"][t.charge_region].sum())) < 1e-6


@pytest.mark.bond_react
@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
@pytest.mark.slow
@pytest.mark.parametrize("name", list(_HMOVE))
def test_hydrogen_moving_exchange_in_a_liquid(tmp_path, name):
    mol, t, seed = _hmove(tmp_path, name)
    ff = nw.build_ff(list(mol.values()), tmp_path / "types")
    reac = [n for n, _ in _HMOVE[name][1]]
    box = nw.mixture([(mol[n], 40) for n in reac], 0.9, ff, seed=3, workdir=tmp_path / "pack")
    out = xc.run_exchange(box, [t], seed, ff, tmp_path / "x",
                          xc.ExchangeSettings(T=400.0, steps=2000, accel="cpu", threads=2, thermo_every=250))
    c = out.conservation
    assert sum(out.exchanges.values()) > 0 and c["conserved"] and c["types_unchanged"]
    assert abs(c["net_charge_change"]) < 1e-6 and all(v["ok"] for v in out.topology_check.values())
    assert "distance" in (tmp_path / "x" / f"{t.rdef.name.replace('-', '_')}.map").read_text()   # the 3 A H limit


def _frames(*pair_sets):
    return [(k * 1000, {tuple(sorted(p)) for p in ps}) for k, ps in enumerate(pair_sets)]


def test_topological_relaxation_counts_partner_changes_not_swaps_back():
    """User, 2026-11-22: partner changes, not swaps back; the fraction of original partnerships intact vs time."""
    f = _frames([(1, 2), (3, 4), (5, 6)],
                [(1, 3), (2, 4), (5, 6)],          # 1,2,3,4 change partners
                [(1, 2), (3, 4), (5, 6)],          # ...and swap back: no net change for them
                [(1, 3), (2, 4), (5, 6)],          # change again
                [(1, 5), (3, 6), (2, 4)])          # 1, 3, 5, 6 change to new partners
    out = xc.topological_relaxation(f, timestep_fs=1.0)
    assert out["time_ps"] == [0.0, 1.0, 2.0, 3.0, 4.0] and out["n_bonds"] == 3
    assert out["fraction_intact"] == pytest.approx([1.0, 1 / 3, 1.0, 1 / 3, 0.0])
    # per atom: 1: A->3->(back)->3->5 = 2; 2: 4 (1 change); 3: 1 then 6 = 2; 4: 2 = 1; 5: 6->1 = 1; 6: 5->3 = 1
    assert out["partner_changes_per_bond_mean"] == pytest.approx((2 + 1 + 2 + 1 + 1 + 1) / 6)
    assert out["partner_changes_per_bond_min"] == 1.0 and out["snapshot_interval_ps"] == 1.0


def test_kww_fit_recovers_tau_and_beta():
    t = np.linspace(0, 5000, 101)
    out = xc.kww_fit(t, np.exp(-(t / 800.0) ** 0.6))
    assert out["tau"] == pytest.approx(800.0, rel=1e-3) and out["beta"] == pytest.approx(0.6, rel=1e-3)
    assert out["reached_1_over_e"]
    short = xc.kww_fit(t[:20], np.exp(-(t[:20] / 8000.0) ** 0.6))
    assert not short["reached_1_over_e"] and "extrapolation" in short["note"]


def test_read_bond_dump_keeps_the_dynamic_bond_types(tmp_path):
    head = ["ITEM: TIMESTEP", "{}", "ITEM: NUMBER OF ENTRIES", "{}", "ITEM: BOX BOUNDS pp pp pp", "0 1", "0 1", "0 1",
            "ITEM: ENTRIES c_dynb[1] c_dynb[2] c_dynb[3]"]
    frame = "\n".join(head) + "\n"
    text = frame.format(0, 3) + "2 1 4 \n3 4 4 \n5 6 2 \n" + frame.format(10000, 2) + "1 3 4 \n4 2 4 \n"
    (tmp_path / "b.dump").write_text(text)
    frames = xc.read_bond_dump(tmp_path / "b.dump", [4])
    assert frames == [(0, {(1, 2), (3, 4)}), (10000, {(1, 3), (2, 4)})]


def test_read_bond_dumps_drops_the_stopped_runs_frames_after_the_checkpoint(tmp_path):
    head = ["ITEM: TIMESTEP", "{}", "ITEM: NUMBER OF ENTRIES", "{}", "ITEM: BOX BOUNDS pp pp pp", "0 1", "0 1", "0 1",
            "ITEM: ENTRIES c_dynb[1] c_dynb[2] c_dynb[3]"]
    frame = "\n".join(head) + "\n"
    a = (frame.format(0, 2) + "1 2 4 \n3 4 4 \n" + frame.format(10, 2) + "1 3 4 \n2 4 4 \n"
         + frame.format(20, 2) + "1 4 4 \n2 3 4 \n")                    # step 20: the stopped run, after its checkpoint
    b = frame.format(20, 2) + "1 3 4 \n2 4 4 \n" + frame.format(30, 2) + "1 2 4 \n3 4 4 \n"   # continued from step 10
    (tmp_path / "a.dump").write_text(a)
    (tmp_path / "a.c10.dump").write_text(b)
    frames = xc.read_bond_dumps([tmp_path / "a.dump", tmp_path / "a.c10.dump"], [4])
    assert [s for s, _ in frames] == [0, 10, 20, 30] and frames[2][1] == {(1, 3), (2, 4)}
