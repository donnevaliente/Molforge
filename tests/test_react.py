"""Crosslinking (Phase 3a): reaction templates, the scripted loop's Reactor, and fix bond/react.

Charges here are Gasteiger (fast, local): these tests check bookkeeping, not charge quality.
"""
import numpy as np
import pytest

from molforge.core import workflow as wf
from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.react import bondreact as br
from molforge.core.react import crosslink as cl
from molforge.core.react import network as nw
from molforge.core.react import reaction as rx

SMILES = {"butylamine": "CCCCN", "gme": "COCC1CO1", "hmda": "NCCCCCCN", "egdge": "C1OC1COCCOCC1CO1",
          "adduct1": "CCCCNCC(O)COC", "adduct2": "CCCCN(CC(O)COC)CC(O)COC"}


@pytest.fixture(scope="module")
def chem(tmp_path_factory):
    wd = tmp_path_factory.mktemp("react")
    mol = {}
    for name, smi in SMILES.items():
        s = from_smiles(smi, name)
        wf.parametrize(s, "gasteiger", allow_analogs=True, workdir=wd / name)
        mol[name] = s
    t1 = rx.build_template(rx.EPOXY_AMINE_PRIMARY, [mol["butylamine"], mol["gme"]], mol["adduct1"])
    t2 = rx.build_template(rx.EPOXY_AMINE_SECONDARY, [mol["adduct1"], mol["gme"]], mol["adduct2"])
    ff = nw.build_ff(list(mol.values()), wd / "ff")
    return mol, [t1, t2], ff, wd


def _site(s, template):
    """(reactor, i, j, mapping) for the first site where the template matches, ignoring distance."""
    r = rx.Reactor(s, [template])
    found = r.first_site(template)
    assert found is not None, "no site"
    return (r, *found)


def test_reaction_definition_edits():
    breaks, forms = rx.EPOXY_AMINE_PRIMARY.edits()
    assert breaks == [(1, 5), (2, 3)]          # N-H and the epoxide CH2-O bond
    assert forms == [(1, 2), (3, 5)]           # N-C and O-H
    assert len(rx.EPOXY_AMINE_PRIMARY.patterns()) == 2
    assert all(p.GetNumAtoms() for p in rx.EPOXY_AMINE_PRIMARY.patterns())


@pytest.mark.amber
def test_templates_come_from_model_compounds(chem):
    mol, (t1, t2), ff, _ = chem
    changed1 = sorted(f"{t1.pre_types[i]}->{t1.post_types[i]}" for i in t1.changed)
    changed2 = sorted(f"{t2.pre_types[i]}->{t2.post_types[i]}" for i in t2.changed)
    assert changed1 == ["cx->c3", "cx->c3", "hn->ho", "n8->n7", "op->oh"]
    assert changed2 == ["cx->c3", "cx->c3", "hn->ho", "n7->n3", "op->oh"]
    # every type change is on a reacting (mapped) atom, so the matching region is deep enough
    assert set(t1.changed) <= set(t1.maps.values()) and set(t2.changed) <= set(t2.maps.values())
    # a product model that is not the product is refused
    with pytest.raises(rx.TemplateError):
        rx.build_template(rx.EPOXY_AMINE_PRIMARY, [mol["butylamine"], mol["gme"]], mol["adduct2"])
    with pytest.raises(rx.TemplateError):
        rx.build_template(rx.EPOXY_AMINE_PRIMARY, [mol["gme"], mol["gme"]], mol["adduct1"])


@pytest.mark.amber
def test_reactor_on_one_site(chem):
    mol, (t1, t2), ff, _ = chem
    s = rx.concat([mol["hmda"].copy(), mol["egdge"].copy(), mol["egdge"].copy()], "site")
    ff.retype(s)
    q0, n_bonds = s.net_charge(), s.n_bonds
    r, i, j, m = _site(s, t1)
    ev = r.react(t1, m)
    ff.retype(s)
    assert s.n_bonds == n_bonds                                   # two broken, two formed
    assert abs(s.net_charge() - q0) < 1e-9                        # charge conserved exactly
    gt = s.atoms["gaff_type"].astype(str)
    assert gt[ev.atoms[1]] == "n7" and gt[ev.atoms[3]] == "oh" and gt[ev.atoms[5]] == "ho"
    h, o = ev.atoms[5], ev.atoms[3]
    assert abs(np.linalg.norm(s.positions[h] - s.positions[o]) - rx.OH_BOND) < 1e-6
    assert nw.amine_census(s) == {"primary": 1, "secondary": 1, "tertiary": 0}
    # the reacted epoxide no longer matches; the secondary amine now matches the second template only
    assert rx.Reactor(s, [t1]).match(t1, ev.atoms[1], ev.atoms[2]) is None
    r2, i2, j2, m2 = _site(s, t2)
    assert i2 == ev.atoms[1]
    r2.react(t2, m2)
    ff.retype(s)
    assert abs(s.net_charge() - q0) < 1e-9
    assert nw.amine_census(s) == {"primary": 1, "secondary": 0, "tertiary": 1}
    assert len(set(s.molecule_ids())) <= 2                        # joined (a ring with one epoxy molecule is allowed)


@pytest.mark.amber
def test_reacted_site_has_the_adduct_types(chem):
    """A site reacted in the network carries the GAFF types antechamber gives the adduct model."""
    mol, (t1, _), ff, _ = chem
    s = rx.concat([mol["butylamine"].copy(), mol["gme"].copy()], "models")
    ff.retype(s)
    r, i, j, m = _site(s, t1)
    r.react(t1, m)
    assert sorted(s.atoms["gaff_type"].astype(str)) == sorted(mol["adduct1"].atoms["gaff_type"].astype(str))
    # with the product's charges on the whole (small) molecule minus the atoms beyond the charge depth
    region = [m[q] for q in t1.charge_region]
    want = t1.post_q[t1.charge_region]
    got = s.atoms["charge"][region]
    assert np.allclose(got - want, (got - want)[0], atol=1e-12)   # product charges plus one uniform offset


@pytest.mark.amber
def test_type_set_is_closed_and_refuses_strangers(chem):
    mol, templates, ff, wd = chem
    n = ff.counts()
    s = rx.concat([mol["hmda"].copy()] + [mol["egdge"].copy() for _ in range(4)], "full")
    ff.retype(s)
    for _ in range(4):                                            # react this amine molecule completely
        for t in templates:
            try:
                r, i, j, m = _site(s, t)
            except AssertionError:
                continue
            r.react(t, m)
            ff.retype(s)                                          # raises NotClosed if a term is missing
            break
    assert nw.amine_census(s) == {"primary": 0, "secondary": 0, "tertiary": 2}
    assert ff.counts() == n                                       # the fixed set did not grow
    stranger = from_smiles("CC(=O)C", "acetone")
    wf.parametrize(stranger, "gasteiger", workdir=wd / "acetone")
    with pytest.raises(nw.NotClosed):
        ff.retype(stranger)


@pytest.mark.amber
def test_bond_react_templates(chem):
    mol, templates, ff, wd = chem
    sites = br.site_templates(templates, [mol["hmda"], mol["egdge"], mol["egdge"]], ff)
    assert [s.name for s in sites] == ["epoxy-amine-1", "epoxy-amine-2"]
    for st in sites:
        assert st.pre.n_atoms == st.post.n_atoms
        assert st.edges and not set(st.edges) & set(st.fragment)  # no charge is updated on an edge atom
        nb_pre = rx.adjacency(st.pre)
        react = set(st.initiators) | {x for p in st.h_pairs for x in p}
        near_edge = set(rx.within(nb_pre, st.edges, 2))
        assert not react & near_edge                              # the manual's "too near the edge" rule
        assert abs(st.pre.atoms["charge"][st.fragment].sum() - st.post.atoms["charge"][st.fragment].sum()) < 1e-9
        text = br.molecule_file(st.pre, "t", st.fragment)
        assert "Fragments" in text and f"{st.pre.n_atoms} atoms" in text
        m = br.map_file(st, 3.0)
        assert "InitiatorIDs" in m and "EdgeIDs" in m and "Constraints" in m
        assert "Constraints" not in br.map_file(st, None)
        assert st.ident.replace("_", "").isalnum()
    assert br.check_unambiguous(sites) == []


def _approach(s, mol_ids, n, c, distance=3.0):
    """Move the molecule that holds atom ``c`` so that ``c`` sits ``distance`` from atom ``n``, and is the
    nearest atom of its molecule to ``n`` (so LAMMPS's nearest-partner rule picks this pair)."""
    pos = s.positions
    mine = np.flatnonzero(mol_ids == mol_ids[c])
    rest = np.flatnonzero(mol_ids != mol_ids[c])
    u = pos[n] - pos[rest].mean(axis=0)
    u /= np.linalg.norm(u)
    v = pos[mine].mean(axis=0) - pos[c]                           # from c into its own molecule
    # rotate the molecule about c so that v points along u (away from the other molecule)
    v /= np.linalg.norm(v)
    axis = np.cross(v, u)
    sn, cs = np.linalg.norm(axis), float(v @ u)
    rel = pos[mine] - pos[c]
    if sn > 1e-8:
        k = axis / sn
        rel = rel * cs + np.cross(k, rel) * sn + np.outer(rel @ k, k) * (1 - cs)
    elif cs < 0:
        rel = -rel
    pos[mine] = pos[n] + distance * u + rel


@pytest.mark.bond_react
@pytest.mark.lammps
@pytest.mark.amber
@pytest.mark.slow
@pytest.mark.parametrize("which", [0, 1])
def test_both_engines_write_the_same_site(chem, tmp_path, which):
    """One reaction through fix bond/react in LAMMPS and through the Reactor: the same atom types, the
    same charges, the same bonds, and LAMMPS's angles and dihedrals equal a rebuild from the bonds."""
    from molforge.core.engine import lammps as engine
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.lammps_data import write_data
    from molforge.core.model.system import Cell

    mol, templates, ff, _ = chem
    t = templates[which]
    s = rx.concat([mol["hmda"].copy(), mol["egdge"].copy()] + ([mol["egdge"].copy()] if which else []), "pair", gap=12.0)
    ff.retype(s)
    if which:                                                     # make the secondary amine first
        r, i, j, m = _site(s, templates[0])
        r.react(templates[0], m)
        ff.retype(s)
    s.atoms["mol"] = s.molecule_ids()
    r, i, j, m = _site(s, t)
    _approach(s, s.atoms["mol"], i, j)
    s.atoms["position"] = s.positions - s.positions.min(axis=0) + 10.0
    L = float(s.positions.max() + 10.0)
    s.cell = Cell.orthorhombic(L, L, L)
    start = s.copy()

    ref = s.copy()                                                # the scripted loop's result
    rr = rx.Reactor(ref, [t])
    mm = rr.match(t, i, j)
    assert mm is not None
    rr.react(t, mm)
    ff.retype(ref)

    sites = br.site_templates(templates, [mol["hmda"], mol["egdge"], mol["egdge"]], ff)
    write_data(start, tmp_path / "data.in", "full")
    write_params(start, tmp_path / "ff.params")
    br.write_templates(sites, tmp_path, None)
    cs = cl.CureSettings(T=1.0, timestep=0.01, equil_steps=0, max_steps=5, target=2.0, seed=77)
    script = br.cure_script(start, [sites[which]], cs, br.BondReactSettings(nevery=1, stabilize_steps=2, h_max=None), 1,
                            minimise=False)
    (tmp_path / "in.cure").write_text(script, encoding="utf-8", newline="\n")
    run = engine.run(tmp_path, "in.cure", accel="cpu", threads=1)
    assert run.returncode == 0 and not run.errors, run.errors
    got, report = br.read_network(start, tmp_path / "out.data", ff)

    assert list(got.atoms["gaff_type"]) == list(ref.atoms["gaff_type"])
    assert np.abs(got.atoms["charge"] - ref.atoms["charge"]).max() < 2e-6        # data-file precision
    assert abs(got.net_charge() - start.net_charge()) < 1e-5
    bonds = lambda x: sorted(tuple(sorted(map(int, b))) for b in x.topology["bonds"]["atoms"])
    assert bonds(got) == bonds(ref) != bonds(start)
    assert all(v["identical"] for v in report.values()), report
    # the replay of LAMMPS's reaction reproduces its charges, and the offset stayed in the fragment
    cc = br.check_charges(start, got, [t] if not which else templates)
    assert cc["replay_max_dev"] < 2e-6 and cc["changed_outside"] == 0 and cc["sites"] == 1


@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
@pytest.mark.slow
def test_loop_cures_a_small_box(chem, tmp_path):
    mol, templates, ff, _ = chem
    box = nw.mixture([(mol["egdge"], 20), (mol["hmda"], 10)], 1.0, ff, seed=5, workdir=tmp_path / "pack")
    assert nw.limiting_sites(box, templates) == 40
    cs = cl.CureSettings(equil_steps=500, segment_steps=500, max_steps=2000, target=0.2, accel="cpu", threads=2)
    res = cl.cure_loop(box, templates, ff, tmp_path / "loop", cs)
    assert res.conversion > 0 and sum(res.reactions.values()) == round(res.conversion * 40)
    assert abs(res.system.net_charge() - box.net_charge()) < 1e-9
    st = nw.network_stats(res.system)
    assert st["types"].get("oh", 0) == sum(res.reactions.values())
    assert st["molecules"] == 30 - sum(res.reactions.values()) or st["molecules"] > 0
    assert res.history[-1]["reactions"] == sum(res.reactions.values())


def test_recipe_generates_the_adducts():
    from molforge.core.react import recipes
    r = recipes.epoxy_amine("NCCCCCCN", "C1OC1COCCOCC1CO1", "CCCCN", "COCC1CO1")
    assert r.molecules["adduct1"] == "CCCCNCC(O)COC" and r.molecules["adduct2"] == "CCCCN(CC(O)COC)CC(O)COC"
    assert [s[0].name for s in r.steps] == ["epoxy-amine-1", "epoxy-amine-2"]
    assert r.seed == ["amine", "epoxy", "epoxy"] and list(r.monomers) == ["epoxy", "amine"]
    whole = recipes.epoxy_amine("NCCCCCCN", "C1OC1COCCOCC1CO1")          # the monomers as their own models
    assert set(whole.molecules) == {"amine", "epoxy", "adduct1", "adduct2"}
    sec = recipes.epoxy_amine("CNCCNC", "C1OC1COCCOCC1CO1")             # a secondary diamine reacts once per N
    assert [s[0].name for s in sec.steps] == ["epoxy-amine-2"] and sec.seed == ["amine", "epoxy"]
    for amine, epoxy in (("CCO", "C1OC1COCCOCC1CO1"), ("NCCN", "CCOCC"), ("CN(C)C", "C1OC1C")):
        with pytest.raises(recipes.RecipeError):
            recipes.epoxy_amine(amine, epoxy)


@pytest.mark.amber
def test_recipe_prepare_uses_the_cache(tmp_path):
    from molforge.core.react import recipes
    r = recipes.epoxy_amine("NCCCCCCN", "C1OC1COCCOCC1CO1", "CCCCN", "COCC1CO1")
    said = []
    p = recipes.prepare(r, "gasteiger", tmp_path / "w", said.append, cache=tmp_path / "cache")
    assert len(p.templates) == 2 and p.ff.refit_terms and len(list((tmp_path / "cache").glob("*.cjson"))) == 6
    said.clear()
    p2 = recipes.prepare(r, "gasteiger", tmp_path / "w2", said.append, cache=tmp_path / "cache")
    assert sum("from " in m for m in said) == 6 and p2.ff.counts() == p.ff.counts()
    assert np.allclose(p2.mol["adduct2"].atoms["charge"], p.mol["adduct2"].atoms["charge"])


@pytest.mark.bond_react
@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
@pytest.mark.slow
def test_cure_bundle_round_trip_without_a_connection(tmp_path, monkeypatch):
    """Export the cure as a job bundle, run its input as the cluster would, import the result."""
    import shutil
    import socket

    from molforge.core.engine import lammps as engine
    from molforge.core.project import Project
    from molforge.core.react import recipes
    from molforge.core.remote.scheduler import Resources
    from tests.test_bundle import _profile

    def no_network(*a, **k):
        raise AssertionError("a cure bundle must not open a connection")
    monkeypatch.setattr(socket, "create_connection", no_network)
    proj = Project.create(tmp_path / "p")
    recipe = recipes.epoxy_amine("NCCCCCCN", "C1OC1COCCOCC1CO1", "CCCCN", "COCC1CO1")
    prep = recipes.prepare(recipe, "gasteiger", tmp_path / "w", cache=proj.path("structures", "react_models"))
    cs = cl.CureSettings(equil_steps=500, max_steps=1500, target=0.15)
    b = recipes.export_cure_bundle(proj, prep, {"epoxy": 20, "amine": 10}, 1.0, _profile(),
                                   Resources(account="hpc_alloc_A", partition="gpu", gpus=1, walltime_min=30), cs, charge_method="gasteiger")
    names = {f.name for f in b.folder.iterdir()}
    assert {"in.protocol", "data.in", "ff.params", "job.slurm", "submit.sh", "README.txt", "epoxy_amine_1_pre.mol",
            "epoxy_amine_1_post.mol", "epoxy_amine_1.map", "epoxy_amine_2.map"} <= names
    assert "fix             rxn all bond/react" in (b.folder / "in.protocol").read_text()
    assert (proj.path("system", "cure_jobs", b.job.id) / "box.cjson").exists()
    with pytest.raises(Exception):                                # nothing copied back yet
        recipes.import_cure(proj, b.job.id)

    back = tmp_path / "copied_back"                               # what scp would bring home
    shutil.copytree(b.folder, back)
    run = engine.run(back, "in.protocol", accel="cpu", threads=2)
    assert run.returncode == 0 and not run.errors, run.errors
    (back / ".molforge_exit").write_text("0\n")
    prep2, res, summary = recipes.import_cure(proj, b.job.id, back)
    assert summary["status"] == "completed"
    assert res.conversion > 0 and res.reactions and all(c["identical"] for c in res.topology_check.values())
    assert abs(res.system.net_charge()) < 1e-4 and res.system.meta["crosslink"]["job"] == b.job.id
    assert "oh" in set(res.system.atoms["gaff_type"])
    with pytest.raises(recipes.RecipeError):
        recipes.import_cure(proj, "not-a-cure-job")


# --------------------------------------------------------------------------- charges at reacted sites (2026-11-18)
@pytest.mark.amber
def test_offset_stays_in_the_charge_region(chem):
    """The uniform offset goes only on the atoms that take product charges; every other atom keeps its charge."""
    mol, (t1, t2), ff, _ = chem
    s = rx.concat([mol["hmda"].copy(), mol["egdge"].copy(), mol["egdge"].copy()], "site")
    ff.retype(s)
    box = s.copy()
    events = []
    for t in (t1, t2):
        before = s.atoms["charge"].astype(float).copy()
        r, i, j, m = _site(s, t)
        ev = r.react(t, m)
        events.append(ev)
        ff.retype(s)
        region = sorted(ev.charged)
        assert region == sorted(m[q] for q in t.charge_region)
        rest = np.setdiff1d(np.arange(s.n_atoms), region)
        assert np.array_equal(s.atoms["charge"][rest], before[rest])
        want = (before[region].sum() - t.post_q[t.charge_region].sum()) / len(region)
        assert abs(ev.offset - want) < 1e-12
        assert np.allclose(s.atoms["charge"][list(ev.charged)], t.post_q[t.charge_region] + ev.offset, atol=1e-12)
    rep = rx.charge_report(box, s, events)
    assert rep["changed_outside"] == 0 and not rep["warn"] and rx.shift_notes(rep) == []


@pytest.mark.amber
def test_a_large_offset_is_flagged(chem):
    import copy
    mol, (t1, _), ff, _ = chem
    bad = copy.copy(t1)
    bad.post_q = t1.post_q.copy()
    bad.post_q[bad.charge_region[0]] += 1.0              # a product model that does not fit the site
    s = rx.concat([mol["hmda"].copy(), mol["egdge"].copy()], "site")
    ff.retype(s)
    box = s.copy()
    r, i, j, m = _site(s, bad)
    ev = r.react(bad, m)
    assert abs(ev.offset) > rx.SHIFT_WARN
    rep = rx.charge_report(box, s, [ev])
    assert rep["warn"] and "above" in rx.shift_notes(rep)[0]
    assert abs(s.net_charge() - box.net_charge()) < 1e-9          # still conserved


@pytest.mark.amber
def test_replay_reproduces_the_charges_of_a_network(chem):
    """Reactions applied in some order (both reactions of one amine N, in either order of its two epoxides)
    are recovered from the bonds alone, with the same charges; a 3-bond charge region re-charges the same
    network."""
    mol, (t1, t2), ff, wd = chem
    parts = [mol["hmda"].copy(), mol["hmda"].copy()] + [mol["egdge"].copy() for _ in range(4)]
    box = rx.concat(parts, "box", gap=4.0)
    ff.retype(box)
    s = box.copy()
    r = rx.Reactor(s, [t1, t2])
    n_ids = [int(i) for i in np.flatnonzero(s.atoms["element"] == 7)]
    c_ids = [int(i) for i in np.flatnonzero(s.atoms["gaff_type"].astype(str) == "cx")
             if sum(1 for j in r.nb[int(i)] if s.atoms["element"][j] == 1) == 2]
    pairs = [(n_ids[0], c_ids[5]), (n_ids[0], c_ids[1]), (n_ids[2], c_ids[2]), (n_ids[1], c_ids[7])]
    for i, j in pairs:                                           # N0 reacts with the higher-index carbon first
        t = t1 if s.atoms["gaff_type"][i] == "n8" else t2
        m = r.match(t, i, j)
        assert m is not None, (i, j)
        r.react(t, m)
    ff.retype(s)
    rp = rx.replay(box, s, [t1, t2], reference=s.atoms["charge"])
    assert len(rp.events) == 4 and rp.max_dev < 1e-12 and not rp.notes
    assert n_ids[0] in rp.reversed_sites                          # the order was recovered
    assert list(rp.system.atoms["gaff_type"]) == list(s.atoms["gaff_type"])
    assert abs(rx.charge_report(box, s, rp.events)["max_shift"] - max(abs(e.offset) for e in r.events)) < 1e-6
    t1d3 = rx.build_template(t1.rdef, [mol["butylamine"], mol["gme"]], mol["adduct1"], charge_depth=3, region_depth=4)
    t2d3 = rx.build_template(t2.rdef, [mol["adduct1"], mol["gme"]], mol["adduct2"], charge_depth=3, region_depth=4)
    assert len(t1d3.charge_region) > len(t1.charge_region)
    r3 = rx.replay(box, s, [t1d3, t2d3], reversed_sites=rp.reversed_sites)
    assert abs(r3.system.net_charge() - box.net_charge()) < 1e-9
    assert np.abs(r3.system.atoms["charge"] - s.atoms["charge"]).max() > 1e-4
    with pytest.raises(rx.TemplateError):
        rx.build_template(t1.rdef, [mol["butylamine"], mol["gme"]], mol["adduct1"], charge_depth=4)
    with pytest.raises(rx.TemplateError):                         # hydrogens at 4 bonds, matching region 3
        rx.build_template(t1.rdef, [mol["butylamine"], mol["gme"]], mol["adduct1"], charge_depth=3)


@pytest.mark.amber
def test_the_charge_region_never_splits_a_group(chem):
    """Every heavy atom in the region brings all its hydrogens, and every hydrogen its heavy atom, so no CH,
    CH2, NH or OH takes charges from two different RESP fits (user decision 2026-11-18)."""
    mol, (t1, t2), ff, _ = chem
    for t in (t1, t2):
        g = t.pre.copy()
        rx.apply_edits(g, t.rdef, t.maps)
        nb = rx.adjacency(g)
        el = t.pre.atoms["element"]
        reg = set(t.charge_region)
        for a in reg:
            if el[a] == 1:
                assert all(b in reg for b in nb[a]), a
            else:
                assert all(h in reg for h in nb[a] if el[h] == 1), a
        old = rx.build_template(t.rdef, [mol[n] for n in t.models["reactants"]], mol[t.models["product"]],
                                charge_hydrogens=False)
        assert set(old.charge_region) < reg                       # the old region split some groups


# --------------------------------------------------------------------------- replicas build their own networks
@pytest.mark.bond_react
@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
@pytest.mark.slow
def test_a_network_replica_builds_its_own_network(tmp_path):
    from molforge.core.engine import lammps as engine
    from molforge.core.project import Project
    from molforge.core.react import recipes

    proj = Project.create(tmp_path / "p")
    recipe = recipes.epoxy_amine("NCCCCCCN", "C1OC1COCCOCC1CO1", "CCCCN", "COCC1CO1")
    prep = recipes.prepare(recipe, "gasteiger", tmp_path / "w", cache=proj.path("structures", "react_models"))
    cs = cl.CureSettings(equil_steps=100, max_steps=300, target=0.1, accel="cpu", threads=1)
    box, res = recipes.cure(prep, {"epoxy": 8, "amine": 4}, 1.0, tmp_path / "cure", "bond/react", cs)
    net = res.system
    net.name = "network"
    spec = net.meta["crosslink"]["rebuild"]
    assert spec["pack_seed"] == 1234 and spec["counts"] == {"epoxy": 8, "amine": 4}
    prot = wf.default_protocol(net, "data.network", "network.params", nvt_steps=50, npt_steps=50)
    files = wf.write_project_files(proj, net, net, prot)
    assert wf.network_spec(proj) == spec                           # it travels with the project
    gid = proj.create_group("network", "density", [1, 2, 3])
    rf0, in0 = wf.replica_inputs(proj, files, gid, 0, 11, spec)
    assert set(in0) == {"data.network", "network.params", "in.protocol"}        # replica 1: the network itself
    rf1, in1 = wf.replica_inputs(proj, files, gid, 1, 22, spec)
    text = in1["in.protocol"].read_text()
    assert "packing seed 1235, cure seed 22" in text and "fix             rxn all bond/react" in text
    head, proto = text.split("\nclear\n", 1)
    assert "read_data       out.data" in proto and "include         ff.params" in proto
    assert {"data.in", "ff.params", "epoxy_amine_1.map", "epoxy_amine_2_post.mol"} <= set(in1)
    v = engine.validate(in1["in.protocol"].parent, "in.protocol")
    assert v.ok, v.errors
    run = engine.run(in1["in.protocol"].parent, "in.protocol", accel="cpu", threads=2)
    assert run.returncode == 0 and not run.errors, run.errors
    t_, rho = wf.stats.production_series(run.parser, "Density")     # the protocol's NPT, not the cure
    assert rho is not None and len(rho) and (in1["in.protocol"].parent / "final.data").exists()
    edited = files.params.read_text() + "\nbond_coeff 1 999.0 1.0\n"      # a hand-edited term
    with pytest.raises(recipes.RecipeError):
        recipes.replica_network_inputs(proj, spec, 1, 22, tmp_path / "x", files.protocol.read_text(), edited)


# --------------------------------------------------------------------------- reactions from picked atoms (3a.1)
def _epoxy_amine_picks(am, ep):
    el_a, el_e = am.atoms["element"], ep.atoms["element"]
    na, ne = am.neighbors(), ep.neighbors()
    n = int(np.flatnonzero(el_a == 7)[0])
    h = next(j for j in na[n] if el_a[j] == 1)
    ring = [i for i in range(ep.n_atoms) if el_e[i] == 6 and sum(el_e[j] == 1 for j in ne[i]) == 2
            and sum(el_e[j] == 8 for j in ne[i]) == 1 and any(el_e[k] == 6 and any(el_e[q] == 8 and q in ne[i]
                                                                                     for q in ne[k]) for k in ne[i])]
    c = ring[0]
    o = next(j for j in ne[c] if el_e[j] == 8)
    return dict(a=n, b=c, **{"break": o}, h=h, h_to=o)


def test_picked_atoms_give_the_epoxy_amine_reactions():
    from molforge.core.react import custom, recipes
    am, ep = from_smiles("CCCCN", "butylamine"), from_smiles("COCC1CO1", "gme")
    p = _epoxy_amine_picks(am, ep)
    defs = custom.reaction_from_picks(am, ep, p["a"], p["b"], p["break"], "b", p["h"], p["h_to"], name="picked")
    assert len(defs) == 2 and defs[0].edits() == rx.EPOXY_AMINE_PRIMARY.edits()
    a1 = recipes.adduct_smiles(defs[0], ["CCCCN", "COCC1CO1"])
    assert a1 == recipes.adduct_smiles(rx.EPOXY_AMINE_PRIMARY, ["CCCCN", "COCC1CO1"])
    assert recipes.adduct_smiles(defs[1], [a1, "COCC1CO1"]) == recipes.adduct_smiles(rx.EPOXY_AMINE_SECONDARY,
                                                                                     [a1, "COCC1CO1"])
    with pytest.raises(recipes.RecipeError):                     # the secondary-amine definition needs an N-H
        recipes.adduct_smiles(defs[1], ["CCCCN(C)C", "COCC1CO1"])
    r = recipes.from_reactions(defs, "NCCCCCCN", "C1OC1COCCOCC1CO1", names=("amine", "epoxy"))
    back = recipes.recipe_from_dict(recipes.recipe_to_dict(r))  # full definitions travel with the recipe
    assert [s[0].smarts for s in back.steps] == [d.smarts for d in defs] and back.molecules == r.molecules
    assert recipes.rdef_from_dict("epoxy-amine-1") is rx.EPOXY_AMINE_PRIMARY       # older saved recipes
    with pytest.raises(custom.PickError):
        custom.reaction_from_picks(am, ep, p["h"], p["b"])        # a hydrogen cannot be the reacting atom
    with pytest.raises(custom.PickError):
        custom.reaction_from_picks(am, ep, p["a"], p["b"], h=p["h"])     # where does the hydrogen go?


@pytest.mark.amber
def test_picked_templates_equal_the_built_in_ones(chem):
    from molforge.core.react import custom
    mol, (t1, t2), ff, _ = chem
    p = _epoxy_amine_picks(mol["butylamine"], mol["gme"])
    defs = custom.reaction_from_picks(mol["butylamine"], mol["gme"], p["a"], p["b"], p["break"], "b", p["h"],
                                      p["h_to"])
    for d, t, reactants, prod in ((defs[0], t1, ["butylamine", "gme"], "adduct1"),
                                  (defs[1], t2, ["adduct1", "gme"], "adduct2")):
        tp = rx.build_template(d, [mol[n] for n in reactants], mol[prod])
        ch = lambda x: sorted(f"{x.pre_types[i]}->{x.post_types[i]}" for i in x.changed)
        assert ch(tp) == ch(t) and len(tp.region) == len(t.region)
        s = rx.concat([mol["hmda"].copy(), mol["egdge"].copy(), mol["egdge"].copy()], "site")
        ff.retype(s)
        assert rx.Reactor(s, [tp]).first_site(tp) is not None or d is defs[1]
