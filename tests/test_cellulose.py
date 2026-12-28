"""GAFF2 cellulose from an oligomer (ADR-0032; user 2026-12-03). Without the user's crystal file these tests build a
cellotetraose with RDKit (β-D-glucose units joined by molzip, which keeps their configuration) and close four residues
into a ring across a periodic box as a stand-in for an infinite chain: the topology of a crystal, not its geometry.
With ``MOLFORGE_CELLULOSE_CIF`` set to the Nishiyama et al. 2002 CIF, the last test runs on the real crystal."""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from molforge.core.build import cellulose as cel
from molforge.core.build.rdkit_bridge import system_from_rdkit
from molforge.core.model.system import Cell

pytestmark = pytest.mark.amber            # antechamber and parmchk2 with AmberTools 26's gaff2.dat

UNIT = "OC[C@H]1O[C@@H]({c1})[C@H](O)[C@@H](O)[C@@H]1{o4}"         # β-D-glucopyranose with its links


def oligomer(n: int):
    frags = [UNIT.format(c1=f"[*:{i + 1}]" if i < n - 1 else "O", o4=f"O[*:{i}]" if i > 0 else "O") for i in range(n)]
    m = Chem.molzip(Chem.MolFromSmiles(".".join(frags)))
    Chem.SanitizeMol(m)
    m = Chem.AddHs(m)
    AllChem.EmbedMolecule(m, randomSeed=7)
    AllChem.MMFFOptimizeMolecule(m)
    s = system_from_rdkit(m, f"cello{n}")
    s.set_column("formal_charge", np.zeros(s.n_atoms, np.int8))
    return s


CHIRAL = {"C1": ("O5", "C2", "link"), "C2": ("C1", "C3", "O2"), "C3": ("C2", "C4", "O3"), "C4": ("C3", "C5", "O4"),
          "C5": ("C4", "O5", "C6")}


def handedness(s, res, r):
    a = dict(res.atoms[r])
    a["link"] = [j for j in s.neighbors()[a["C1"]] if j != a["O5"] and s.elements[j] == 8][0]
    return {c: int(np.sign(np.linalg.det([s.positions[a[k]] - s.positions[a[c]] for k in nb])))
            for c, nb in CHIRAL.items()}


def chain_order(res):
    start = next(k for k in range(res.n) if "HO4" in res.atoms[k])
    out, k = [], start
    while k is not None:
        out.append(k)
        k = res.next.get(k)
    return out


@pytest.fixture(scope="module")
def typed(tmp_path_factory):
    """The cellotetraose typed with GAFF2 and Gasteiger charges (a preview method: fast), and its residue table."""
    wd = tmp_path_factory.mktemp("cel")
    o = oligomer(4)
    res = cel.name_residues(o)
    order = chain_order(res)
    table, _ = cel.parametrize_oligomer(o, [res.of(k) for k in order], "gasteiger", workdir=wd / "olig")
    return o, res, order, table, wd


def test_residues_are_named_with_their_caps_and_keep_beta_d_glucose(typed):
    o, res, order, _, _ = typed
    g = oligomer(1)
    ref = handedness(g, cel.name_residues(g), 0)
    assert res.n == 4 and order == [0, 1, 2, 3] and res.next == {0: 1, 1: 2, 2: 3}
    assert [sorted(set(a) - set(cel.RESIDUE)) for a in res.atoms] == [["HO4"], [], [], ["HO1", "O1"]]
    assert all(handedness(o, res, k) == ref for k in range(4))
    assert o.n_atoms == 4 * 21 + 3


def test_the_residue_table_comes_from_the_two_middle_residues(typed):
    _, _, _, table, _ = typed
    rt = table["residue"]
    assert set(rt) == set(cel.RESIDUE)
    assert {rt[n]["type"] for n in ("C1", "C2", "C3", "C4", "C5")} == {"c6"} and rt["C6"]["type"] == "c3"
    assert rt["O4"]["type"] == rt["O5"]["type"] == "os" and rt["HO2"]["type"] == "ho"
    assert sum(v["charge"] for v in rt.values()) == pytest.approx(0.0, abs=1e-12)
    assert not table["oligomer"]["analog_terms"] and "frcmod" in table and "preview" in table["note"]


def ring(typed):
    """The four residues without caps, C1 of the last bonded to O4 of the first across a 60 Å box."""
    o, res, order, _, _ = typed
    s = o.copy()
    uid = s.atoms["uid"]
    link = (uid[res.atoms[order[-1]]["C1"]], uid[res.atoms[order[0]]["O4"]])
    s.delete_atoms(sorted(i for a in res.atoms for nm, i in a.items() if nm in cel.CAPS))
    s.add_bonds([(s.index_of_uid(link[0]), s.index_of_uid(link[1]))])
    s.atoms["position"] = s.positions + 30.0
    s.cell = Cell(np.eye(3) * 60.0)
    return s


def test_a_closed_chain_is_typed_from_the_table_and_runs_with_surface_labels(typed):
    from molforge.core import benchmark as bm
    from molforge.core.engine import lammps as engine
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.lammps_data import write_data
    _, _, _, table, wd = typed
    s = ring(typed)
    r = cel.parametrize_crystal(s, table, workdir=wd / "ring")
    assert r.ok and s.net_charge() == pytest.approx(0.0, abs=1e-9)
    assert list(s.atoms["residue_name"][:3]) and set(s.atoms["residue_name"]) == set(cel.RESIDUE)
    before = {row.label: row.params for row in s.types["atom"]}
    cel.surface_labels(s)
    assert {row.label: row.params for row in s.types["atom"]} == {k + "_cel": v for k, v in before.items()}
    assert all(lab.split("-") == sorted(lab.split("-")) for lab in s.types["bond"].labels())
    assert all(x.endswith("_cel") for x in s.atoms["gaff_type"])
    run = wd / "lmp"
    run.mkdir()
    write_data(s, run / "data.in")
    write_params(s, run / "ff.params")
    (run / "in.run").write_text("\n".join([*bm._styles(s), "read_data data.in", "include ff.params", "run 0"]) + "\n",
                                encoding="utf-8", newline="\n")
    out = engine.run(run, "in.run", accel="cpu", threads=1)
    assert out.returncode == 0 and not out.errors, out.errors[:2]


def test_chain_metrics_see_a_chain_leave_its_site(typed):
    _, _, _, table, wd = typed
    s0 = ring(typed)
    cel.parametrize_crystal(s0, table, workdir=wd / "ring2")
    same = cel.chain_metrics(s0, s0.copy())
    assert same["left_sheet"] == 0 and same["axis_shift_A"]["max"] == pytest.approx(0.0, abs=1e-9)
    assert same["omega_same_sector"] == 1.0 and same["rotation_deg"]["max_abs"] == pytest.approx(0.0, abs=1e-9)
    moved = s0.copy()
    moved.atoms["position"] = moved.positions + [3.0, 0.0, 0.0]
    assert cel.chain_metrics(s0, moved)["left_sheet"] == 1


def test_the_lattice_verdict_uses_the_users_tolerances(typed, tmp_path):
    from molforge.core.io.lammps_data import write_data
    _, _, _, table, wd = typed
    s0 = ring(typed)
    cel.parametrize_crystal(s0, table, workdir=wd / "ring3")
    ref = {"a": 7.784, "b": 8.201, "c": 10.380, "alpha": 90.0, "beta": 90.0, "gamma": 96.5, "density": 1.636}

    def run(a, gamma, rho):
        f = tmp_path / f"r{a}_{gamma}_{rho}"
        f.mkdir()
        t = np.arange(200)
        rows = np.column_stack([t, np.full(200, 4 * a), np.full(200, 4 * 8.201), np.full(200, 4 * 10.38),
                                np.full(200, 90.0), np.full(200, 90.0), np.full(200, gamma), np.full(200, rho)])
        np.savetxt(f / "lattice.dat", rows, header="t a b c al be ga rho")
        write_data(s0, f / "lattice_end.data")
        return cel.lattice_result(f, s0, ref)
    ok = run(7.784 * 1.019, 96.5 + 1.9, 1.636 * 0.981)
    assert ok["passed"] and ok["text"].startswith("passed")
    long_a = run(7.784 * 1.025, 96.5, 1.636)
    assert not long_a["passed"] and "a +2.50 %" in long_a["text"]
    assert "γ +2.50°" in run(7.784, 99.0, 1.636)["text"]
    assert "density -3.00 %" in run(7.784, 96.5, 1.636 * 0.97)["text"]


def test_a_prepared_cellulose_without_a_passing_lattice_check_is_refused(typed, tmp_path):
    from molforge.core.ff import plugins
    _, _, _, table, _ = typed
    cif = tmp_path / "x.cif"
    cif.write_text("data_x\n", encoding="utf-8")
    p = cel.save_prepared(tmp_path / "cel.json", cif, "A", table)
    with pytest.raises(plugins.ForceFieldError, match="no passing lattice check.*cellulose_lattice_check"):
        plugins.get("gaff2_cellulose").load_model(str(p))
    rec = json.loads(p.read_text(encoding="utf-8"))
    rec["lattice_check"] = {"passed": False, "text": "failed: a +2.50 %"}
    p.write_text(json.dumps(rec), encoding="utf-8")
    with pytest.raises(plugins.ForceFieldError, match="the last one: failed: a"):
        plugins.get("gaff2_cellulose").load_model(str(p))
    cif.write_text("data_y\n", encoding="utf-8")
    with pytest.raises(cel.CelluloseError, match="changed since"):
        plugins.get("gaff2_cellulose").load_model(str(p))


@pytest.mark.skipif(not os.environ.get("MOLFORGE_CELLULOSE_CIF"), reason="the user's cellulose Iβ CIF (not shipped)")
def test_the_users_crystal_gives_infinite_chains_a_slab_and_a_typed_box(tmp_path):
    from molforge.core.build.chain_crystal import chain_slab, read_crystal
    cif = Path(os.environ["MOLFORGE_CELLULOSE_CIF"])
    s = read_crystal(cif, keep=os.environ.get("MOLFORGE_CELLULOSE_KEEP", "A"))
    res = cel.name_residues(s)
    assert res.n == 4 and s.n_atoms == 84                    # two chains of two residues in the cell
    o, groups = cel.cut_oligomer(s)
    assert o.n_atoms == 87 and [len(g) for g in groups] == [22, 21, 21, 23]
    table, _ = cel.parametrize_oligomer(o, groups, "gasteiger", workdir=tmp_path / "olig")
    for face in ("110", "1-10", "100"):
        sl = chain_slab(s, face, layers=4, n_c=2, n_lateral=2)
        r = cel.parametrize_crystal(sl, table, workdir=tmp_path / face)
        assert r.ok and abs(sl.net_charge()) < 1e-8


def test_the_lattice_check_input_runs_on_a_triclinic_cell(typed):
    """2026-12-05, the first real lattice check: kspace_style before read_data made LAMMPS refuse the monoclinic cell
    ("Must redefine kspace_style after changing to triclinic box"). The input now runs on a tilted cell."""
    from molforge.core.engine import lammps as engine
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.lammps_data import write_data
    _, _, _, table, wd = typed
    s = ring(typed)
    s.cell = Cell(np.array([[60.0, 0.0, 0.0], [-6.0, 60.0, 0.0], [0.0, 0.0, 60.0]]))
    assert cel.parametrize_crystal(s, table, workdir=wd / "tri").ok
    run = wd / "tri_lmp"
    run.mkdir()
    write_data(s, run / "data.bulk")
    write_params(s, run / "ff.params")
    text = cel.lattice_input(s, equil_ps=0.002, avg_ps=0.002).replace("minimize        1e-6 1e-8 2000 20000",
                                                                       "minimize        1e-6 1e-8 20 200")
    lines = [ln.split()[0] for ln in text.splitlines() if ln.strip()]
    assert lines.index("kspace_style") > lines.index("read_data")
    (run / "in.lattice").write_text(text, encoding="utf-8", newline="\n")
    out = engine.run(run, "in.lattice", accel="cpu", threads=1)
    assert out.returncode == 0 and not out.errors, out.errors[:2]


def test_the_lattice_check_uses_its_threads_by_default():
    """2026-12-05: with accel "cpu" LAMMPS got no suffix, so --threads 6 ran every style on one core."""
    import inspect

    from molforge.core.engine import lammps as engine
    accel = inspect.signature(cel.lattice_check).parameters["accel"].default
    assert accel == "omp" and engine.accel_args(accel, 6) == ["-sf", "omp", "-pk", "omp", "6"]


def test_an_oligomer_holds_its_links_omegas_hydroxyls_and_caps(typed):
    """The QM and MM sides of the ring-bond fit hold the same dihedrals: φ and ψ of each link, ω and three hydroxyls
    of each residue, and the two caps' hydroxyls (24 for a cellotetraose), at the structure's own values."""
    from molforge.core.engine.held import dihedral
    o, res, _, _, _ = typed
    holds = cel.held_dihedrals(o, res)
    names = [h[2].split()[0] for h in holds]
    assert len(holds) == 24 and names.count("phi") == names.count("psi") == 3
    assert names.count("omega") == 4 and names.count("HO4") == names.count("HO1") == 1
    assert all(dihedral(o.positions, *q) == pytest.approx(v) for q, v, _ in holds)
    assert len({q for q, _, _ in holds}) == 24


def test_a_bond_fit_in_the_table_reaches_every_crystal_and_its_surface_labels(typed, tmp_path):
    _, _, _, table, _ = typed
    fit = {"labels": ["c6-c6", "c6-os"], "k": {"c6-c6": 226.81, "c6-os": 279.78},
           "r0_start": {"c6-c6": 1.5384, "c6-os": 1.43}, "r0": {"c6-c6": 1.503, "c6-os": 1.4061}, "rows": [],
           "iterations": 4, "converged": True, "level": "test level", "molecule": "cellobiose", "source": "a test",
           "held": 12, "charges": "RESP", "date": "2026-12-05", "notes": [],
           "charge_set": {"model": "resp", "version": 1, "description": "RESP"}}
    s = ring(typed)
    cel.parametrize_crystal(s, {**table, "bond_fit": fit}, workdir=tmp_path / "ring")
    rows = {r.label: r for r in s.types["bond"]}
    assert rows["c6-c6"].params[1] == 1.503 and rows["c6-os"].params[1] == 1.4061
    assert rows["c6-c6"].params[0] == pytest.approx(226.81) and rows["c3-c6"].params[1] == pytest.approx(1.5428)
    assert rows["c6-c6"].provenance.tier == "fitted" and s.meta["bond_fit"] == {"c6-c6": 1.503, "c6-os": 1.4061}
    assert rows["c6-c6"].provenance.charges["model"] == "resp"         # the preflight compares it with the crystal's
    cel.surface_labels(s)
    assert {r.label: r.params[1] for r in s.types["bond"]}["c6_cel-c6_cel"] == 1.503
    # keeping a fit moves the lattice check made without it aside: the surface is refused until it is run again
    p = tmp_path / "prep.json"
    p.write_text(json.dumps({"table": dict(table), "lattice_check": {"passed": False, "text": "failed"}}),
                 encoding="utf-8")
    rec = cel.set_bond_fit(p, fit)
    assert "lattice_check" not in rec and rec["lattice_checks_before"][0]["bond_fit"] is None
    assert json.loads(p.read_text(encoding="utf-8"))["table"]["bond_fit"]["r0"]["c6-c6"] == 1.503


def test_the_surface_step_runs_the_slab_with_z_not_periodic_and_both_without_tail(typed):
    """ADR-0032 §3's surface step: the slab with ``boundary p p f`` and slab PPPM, its bulk reference periodic, both
    without the tail correction (a slab is not homogeneous), so their energies compare."""
    from molforge.core.engine import lammps as engine
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.lammps_data import write_data
    _, _, _, table, wd = typed
    s = ring(typed)
    assert cel.parametrize_crystal(s, table, workdir=wd / "surf").ok
    slab, bulk = cel.surface_input(s, True), cel.surface_input(s, False)
    first = {t: [ln.split()[0] for ln in t.splitlines() if ln.strip()] for t in (slab, bulk)}
    assert first[slab].index("boundary") < first[slab].index("read_data")
    assert "kspace_modify   slab 3.0" in slab and "boundary" not in first[bulk] and "slab 3.0" not in bulk
    assert first[slab].index("kspace_style") > first[slab].index("read_data")
    for t in (slab, bulk):
        assert "tail no" in t and "tail yes" not in t and "fix             int all nvt" in t
    run = wd / "surf_lmp"
    run.mkdir()
    write_data(s, run / "data.in")
    write_params(s, run / "ff.params")
    text = cel.surface_input(s, True, equil_ps=0.002, avg_ps=0.002).replace("minimize        1e-6 1e-8 2000 20000",
                                                                            "minimize        1e-6 1e-8 20 200")
    (run / "in.surface").write_text(text, encoding="utf-8", newline="\n")
    out = engine.run(run, "in.surface", accel="cpu", threads=1)
    assert out.returncode == 0 and not out.errors, out.errors[:2]
    assert (run / "start.data").exists() and (run / "end.data").exists()


def test_the_surface_energy_and_a_peeled_chain_from_two_runs(typed, tmp_path):
    """(⟨E_slab⟩ − N_slab ⟨E_bulk⟩ / N_bulk) / 2A in mJ/m², and a chain that moved outward by more than half a layer
    spacing counted as peeled."""
    from molforge.core.io.lammps_data import write_data
    _, _, _, table, wd = typed
    s0 = ring(typed)
    cel.parametrize_crystal(s0, table, workdir=wd / "surf2")
    n_slab, n_bulk, area, gamma = 6048, 2268, 1486.4, 120.0
    eps = -2.5                                          # kcal/mol per atom in the bulk
    t = np.arange(400)
    noise = 0.5 * np.sin(t)
    bulk_e = n_bulk * eps + noise
    slab_e = n_slab * eps + gamma * 2 * area / cel.KCAL_MOL_A2_TO_MJ_M2 + noise
    for name, e in (("slab", slab_e), ("bulk", bulk_e)):
        (tmp_path / name).mkdir()
        np.savetxt(tmp_path / name / "energy.dat", np.column_stack([t, e]), header="t e")
    write_data(s0, tmp_path / "slab" / "start.data")
    moved = s0.copy()
    moved.atoms["position"] = moved.positions + [0.0, 0.0, 3.0]
    write_data(moved, tmp_path / "slab" / "end.data")
    r = cel.surface_result(tmp_path / "slab", tmp_path / "bulk", n_slab, n_bulk, area, 5.314)
    assert r["surface_energy_mJ_m2"][0] == pytest.approx(gamma, abs=0.01)
    assert 0 < r["surface_energy_mJ_m2"][1] < 1.0
    assert r["peel"]["peeled"] == 1 and r["peel"]["outward_A"]["max"] == pytest.approx(3.0, abs=1e-3)
    assert "surface energy 120.0" in r["text"] and "1 of 1 chains peeled" in r["text"]
    write_data(s0, tmp_path / "slab" / "end.data")
    assert cel.surface_result(tmp_path / "slab", tmp_path / "bulk", n_slab, n_bulk, area, 5.314)["peel"]["peeled"] == 0


def test_a_charge_set_is_added_named_and_refused_when_it_is_not_a_whole_neutral_residue(tmp_path):
    p = tmp_path / "cel.json"
    p.write_text(json.dumps({"version": 1}), encoding="utf-8")
    q = {nm: 0.0 for nm in cel.RESIDUE}
    q["O2"], q["HO2"] = -0.5, 0.5
    with pytest.raises(cel.CelluloseError, match="not 'default'"):
        cel.add_charge_set(p, "default", q, "x")
    with pytest.raises(cel.CelluloseError, match="missing"):
        cel.add_charge_set(p, "pbe", {k: v for k, v in q.items() if k != "C1"}, "x")
    with pytest.raises(cel.CelluloseError, match="sum to"):
        cel.add_charge_set(p, "pbe", {**q, "C1": 0.1}, "x")
    cel.add_charge_set(p, "periodic_pbe", q, "PBE crystal", note="n", source={"job": "j"})
    rec = json.loads(p.read_text(encoding="utf-8"))
    assert cel.charge_set_names(rec) == ["default", "periodic_pbe"]
    assert cel.charge_set(rec, None) is None and cel.charge_set(rec, "default") is None
    cs = cel.charge_set(rec, "periodic_pbe")
    assert cs["name"] == "periodic_pbe" and cs["label"] == "PBE crystal" and cs["residue"]["O2"] == -0.5
    with pytest.raises(cel.CelluloseError, match="no charge set 'other'"):
        cel.charge_set(rec, "other")


def test_residue_charges_come_back_from_a_shuffled_shifted_cell_and_label_the_crystal(typed, monkeypatch):
    _, _, _, table, wd = typed
    s = ring(typed)
    cel.parametrize_crystal(s, table, workdir=wd / "ring_set")
    monkeypatch.setattr(cel, "crystal_of", lambda rec: ring(typed))
    rng = np.random.default_rng(3)
    perm = rng.permutation(s.n_atoms)
    pos = s.positions[perm] + 60.0 * rng.integers(-1, 2, size=(s.n_atoms, 3)) + rng.normal(0, 0.05, (s.n_atoms, 3))
    q = s.atoms["charge"][perm] + 0.01                     # a net charge, as a fit's per-atom offset would leave
    out = cel.residue_charges_from({}, pos, list(np.array(s.symbols())[perm]), q, cell=np.eye(3) * 60.0)
    rt = table["residue"]
    assert out["shift_per_atom"] == pytest.approx(-0.01) and out["largest_spread"] == pytest.approx(0.0, abs=1e-12)
    assert out["match_max_A"] < 0.3
    assert all(out["residue"][nm] == pytest.approx(rt[nm]["charge"], abs=1e-12) for nm in cel.RESIDUE)
    with pytest.raises(cel.CelluloseError, match="not this cell"):
        cel.residue_charges_from({}, pos + 5.0, list(np.array(s.symbols())[perm]), q, cell=np.eye(3) * 60.0)
    cs = {"name": "periodic_pbe", "label": "PBE crystal", "residue": {nm: 0.0 for nm in cel.RESIDUE}}
    s2 = ring(typed)
    cel.parametrize_crystal(s2, table, workdir=wd / "ring_set2", charge_set=cs)
    assert np.allclose(s2.atoms["charge"], 0.0) and s2.meta["charges"]["method"] == "PBE crystal"
    assert s2.meta["charges"]["set"] == "periodic_pbe"
