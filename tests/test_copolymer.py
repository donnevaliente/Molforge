"""Copolymer builder (ADR-0041): sequences and their statistics, linear and graft chains, types and charges."""
import json

import numpy as np
import pytest

from molforge.core.build import copolymer as cp
from molforge.core.build import sequence as sq

S = "[*:1]CC([*:2])c1ccccc1"              # styrene
B = "[*:1]CC([*:2])C(=O)OCCCC"            # n-butyl acrylate
M = "[*:1]CC(C)([*:2])C(=O)OC"            # methyl methacrylate
G = "[*:1]CC(C)([*:2])C(=O)OCC[*:3]"      # a methacrylate carrying a side chain on its ester
E = "[*:1]OCC[*:2]"                       # ethylene oxide


# --------------------------------------------------------------------------------------------- sequences
def test_bernoulli_statistics_match_theory():
    spec = sq.SequenceSpec("random", ["A", "B"], 4000, {"A": 0.3, "B": 0.7})
    seqs, _ = sq.draw(spec, 5, 11)
    st = sq.stats(seqs, spec)
    p = st["predicted"]
    assert abs(st["composition"]["A"] - 0.3) < 4 * st["composition_scatter"]["A"]
    for k in ("A-A", "A-B", "B-A", "B-B"):
        assert st["dyads"][k] == pytest.approx(p["dyads"][k], abs=0.015)
    assert st["mean_run"]["B"] == pytest.approx(1 / 0.3, rel=0.05)
    assert st["run_number"] == pytest.approx(p["run_number"], rel=0.03)


def test_terminal_model_gives_the_mayo_lewis_composition():
    r1, r2, f1 = 0.52, 0.46, 0.5            # styrene / methyl methacrylate, a classic pair
    spec = sq.SequenceSpec("terminal", ["S", "M"], 5000, {"S": f1, "M": 1 - f1}, {"S,M": r1, "M,S": r2}, "test")
    f2 = 1 - f1
    F1 = (r1 * f1 ** 2 + f1 * f2) / (r1 * f1 ** 2 + 2 * f1 * f2 + r2 * f2 ** 2)
    assert sq.predict(spec)["composition"]["S"] == pytest.approx(F1, abs=1e-9)
    seqs, _ = sq.draw(spec, 4, 3)
    st = sq.stats(seqs, spec)
    assert st["composition"]["S"] == pytest.approx(F1, abs=4 * st["composition_scatter"]["S"])
    assert st["mean_run"]["S"] == pytest.approx(st["predicted"]["mean_run"]["S"], rel=0.05)


def test_terminal_model_drifts_with_conversion():
    # r_S > 1 > r_M: styrene goes in first, so chains made late are poorer in it
    spec = sq.SequenceSpec("terminal", ["S", "M"], 400, {"S": 0.5, "M": 0.5}, {"S,M": 3.0, "M,S": 0.3}, "test", 0.95)
    seqs, info = sq.draw(spec, 40, 5)
    x = np.array([i["conversion"] for i in info])
    fs = np.array([s.count("S") / len(s) for s in seqs])
    assert np.corrcoef(x, fs)[0, 1] < -0.8
    assert sq.predict(spec) is None                     # drift: no single prediction


def test_exact_architectures():
    assert sq.draw(sq.SequenceSpec("block", ["A", "B"], blocks=[("A", 3), ("B", 2), ("A", 1)]), 1, 0)[0] == \
        [["A", "A", "A", "B", "B", "A"]]
    assert sq.draw(sq.SequenceSpec("pattern", ["A", "B", "C"], 7, pattern=["A", "B", "A", "C"]), 1, 0)[0] == \
        [["A", "B", "A", "C", "A", "B", "A"]]
    e = sq.SequenceSpec("explicit", ["A", "B"], sequences=[["A", "B", "B"], ["B", "A"]])
    assert sq.draw(e, 3, 0)[0] == [["A", "B", "B"], ["B", "A"], ["A", "B", "B"]]
    g = sq.SequenceSpec("gradient", ["A", "B"], 2000, gradient=({"A": 1.0}, {"B": 1.0}))
    s = sq.draw(g, 1, 0)[0][0]
    assert s[:200].count("A") > 180 and s[-200:].count("B") > 180


def test_bad_sequences_are_refused():
    with pytest.raises(sq.SequenceError, match="source"):
        sq.SequenceSpec("terminal", ["A", "B"], 10, {"A": 1, "B": 1}, {"A,B": 1, "B,A": 1}).check()
    with pytest.raises(sq.SequenceError, match="r_BA"):
        sq.SequenceSpec("terminal", ["A", "B"], 10, {"A": 1, "B": 1}, {"A,B": 1}, "x").check()
    with pytest.raises(sq.SequenceError):
        sq.SequenceSpec("block", ["A"], blocks=[("C", 2)]).check()


# --------------------------------------------------------------------------------------------- chains
def test_linear_chain_units_and_blocks():
    spec = cp.CopolymerSpec({"S": S, "B": B}, sq.SequenceSpec("random", ["S", "B"], 6, {"S": 0.5, "B": 0.5}),
                            chains=2, seed=7, name="psba")
    chains = cp.build(spec, optimise=False)
    sizes = {"S": 16, "B": 21}
    for c in chains:
        assert c.system.n_atoms == sum(sizes[m] for m in c.sequence) + 2
        flat = sorted(a for b in c.blocks() for a in b)
        assert flat == list(range(c.system.n_atoms))                      # every atom in exactly one block
        back = cp.chain_of(c.system)
        assert back is not None and back.sequence == c.sequence
    assert chains[0].sequence != chains[1].sequence                       # each chain its own draw


def test_graft_chain_is_built_in_pieces():
    spec = cp.CopolymerSpec({"M": M, "G": G, "E": E}, sq.SequenceSpec("random", ["M"], 10, {"M": 1.0}), chains=1,
                            seed=3, name="comb",
                            graft=cp.GraftSpec("G", sq.SequenceSpec("pattern", ["E"], 4, pattern=["E"]), every=2,
                                               offset=1, tail_cap="[*]C"))
    c = cp.build(spec)[0]
    assert c.sites == [1, 3, 5, 7] and all(len(s) == 4 for s in c.sides)
    assert c.sequence[0] != "G" and c.sequence[-1] != "G"
    flat = sorted(a for b in c.blocks() for a in b)
    assert flat == list(range(c.system.n_atoms))
    pos = c.system.positions
    heavy = np.flatnonzero(c.system.atoms["element"] > 1)
    from scipy.spatial.distance import pdist
    assert pdist(pos[heavy]).min() > 1.1                                  # no overlapping heavy atoms
    st = cp.statistics(spec, [c])
    assert st["graft"]["sites"] == 4 and st["graft"]["mean_spacing"] == 2.0


def test_a_grafting_monomer_needs_a_graft():
    spec = cp.CopolymerSpec({"M": M, "G": G}, sq.SequenceSpec("random", ["M", "G"], 6, {"M": 1, "G": 1}))
    with pytest.raises(cp.CopolymerError, match="graft definition"):
        spec.check()


# --------------------------------------------------------------------------------------------- force field
@pytest.mark.amber
def test_every_chain_is_neutral_and_units_copy_the_homopolymer(tmp_path):
    spec = cp.CopolymerSpec({"S": S, "B": B}, sq.SequenceSpec("random", ["S", "B"], 6, {"S": 0.5, "B": 0.5}),
                            chains=2, seed=7, name="psba")
    chains = cp.build(spec, optimise=False)
    rep = cp.parametrize_copolymer(spec, chains, "gasteiger", tmp_path, allow_analogs=True)
    assert all(r.ok for r in rep.pop("typing_results"))
    for c in chains:
        q = c.system.atoms["charge"]
        for b in c.blocks():
            assert abs(q[b].sum()) < 1e-9
        # two interior units of the same monomer carry the same charges and types
        mids = [u for u in c.backbone()[1:-1]]
        for m in ("S", "B"):
            us = [u for u in mids if u.monomer == m]
            if len(us) >= 2 and not any(ch["monomer"] == m for ch in rep["junction_changes"]):
                assert np.allclose(q[us[0].atoms], q[us[1].atoms], atol=1e-3)
                assert list(c.system.atoms["gaff_type"][us[0].atoms]) == list(c.system.atoms["gaff_type"][us[1].atoms])
    json.dumps(rep, default=float)


@pytest.mark.amber
def test_a_junction_type_change_is_found(tmp_path):
    # a C=C next to another C=C is conjugated (GAFF2 ce/cf); next to a CH2 it is c2
    V, Et = "[*:1]C=C[*:2]", "[*:1]CC[*:2]"
    spec = cp.CopolymerSpec({"V": V, "Et": Et}, sq.SequenceSpec("pattern", ["V", "Et"], 6, pattern=["V", "V", "Et"]),
                            chains=1, name="vinyl")
    chains = cp.build(spec, optimise=False)
    rep = cp.parametrize_copolymer(spec, chains, "gasteiger", tmp_path, allow_analogs=True)
    ch = [c for c in rep["junction_changes"] if c["monomer"] == "V"]
    assert ch and {c["junction"] for c in ch} <= {"c2"} and {c["homopolymer"] for c in ch} <= {"ce", "cf"}
    c = chains[0]
    types = c.system.atoms["gaff_type"]
    # unit 3 (Et) follows V-V: the second V's tail-side carbon sees Et, so it is c2; its head side sees V
    v2 = c.backbone()[1]
    assert "c2" in set(types[v2.atoms])


@pytest.mark.amber
def test_graft_types_and_charges_from_the_branched_oligomer(tmp_path):
    spec = cp.CopolymerSpec({"M": M, "G": G, "E": E}, sq.SequenceSpec("random", ["M"], 8, {"M": 1.0}), chains=1,
                            seed=3, name="comb",
                            graft=cp.GraftSpec("G", sq.SequenceSpec("pattern", ["E"], 3, pattern=["E"]), every=3,
                                               offset=2, tail_cap="[*]C"))
    chains = cp.build(spec)
    rep = cp.parametrize_copolymer(spec, chains, "gasteiger", tmp_path, allow_analogs=True)
    assert all(r.ok for r in rep.pop("typing_results"))
    assert rep["graft"]["oligomer"] == "M-G(E3)-M"
    c = chains[0]
    q = c.system.atoms["charge"]
    assert abs(q.sum()) < 1e-9 and all(abs(q[b].sum()) < 1e-9 for b in c.blocks())


@pytest.mark.amber
def test_cli_copolymer_writes_a_project(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    r = CliRunner().invoke(app, ["copolymer", str(tmp_path / "p"), "--monomer", f"S={S}", "--monomer", f"B={B}",
                                 "--blocks", "S:3,B:3", "--chains", "2", "--charges", "gasteiger", "--allow-analogs",
                                 "--name", "sb"])
    assert r.exit_code == 0, r.output
    for f in ("structures/sb.mol", "system/data.sb", "forcefield/sb.params", "protocol/in.sb", "system/sequence.json",
              "system/copolymer_ff.json"):
        assert (tmp_path / "p" / f).exists(), f
    d = json.loads((tmp_path / "p" / "system" / "sequence.json").read_text())
    assert [c["sequence"] for c in d["chains"]] == ["S-S-S-B-B-B"] * 2
    assert f"{2 * (3 * 16 + 3 * 21 + 2)} atoms" in (tmp_path / "p" / "system" / "data.sb").read_text()


@pytest.mark.amber
def test_cli_reuses_an_earlier_builds_homopolymers(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    base = ["--monomer", f"S={S}", "--monomer", f"B={B}", "--chains", "1", "--charges", "gasteiger", "--allow-analogs"]
    r = CliRunner().invoke(app, ["copolymer", str(tmp_path / "a"), *base, "--blocks", "S:3,B:3", "--name", "a"])
    assert r.exit_code == 0, r.output
    saved = cp.homopolymers_from(tmp_path / "a")
    assert set(saved) == {"S", "B"} and len(saved["S"]["q"]) == 3
    r = CliRunner().invoke(app, ["copolymer", str(tmp_path / "b"), *base, "--pattern", "S,B", "--units", "6",
                                 "--name", "b", "--charges-from", str(tmp_path / "a")])
    assert r.exit_code == 0, r.output
    assert "reused from the earlier build" in r.output
    again = json.loads((tmp_path / "b" / "system" / "copolymer_ff.json").read_text())["homopolymers"]
    assert again["S"]["q"] == saved["S"]["q"] and again["B"]["types"] == saved["B"]["types"]
    # another monomer under the same name is refused, not refitted
    r = CliRunner().invoke(app, ["copolymer", str(tmp_path / "c"), "--monomer", f"S={M}", "--monomer", f"B={B}",
                                 "--chains", "1", "--charges", "gasteiger", "--allow-analogs", "--pattern", "S,B",
                                 "--units", "4", "--name", "c", "--charges-from", str(tmp_path / "a")])
    assert r.exit_code == 2 and "saved homopolymer of S" in r.output


def test_long_chains_are_embedded_in_segments_and_keep_their_stereo():
    from rdkit import Chem
    spec = cp.CopolymerSpec({"S": S, "B": B}, sq.SequenceSpec("random", ["S", "B"], 22, {"S": 0.5, "B": 0.5}),
                            chains=1, tacticity="atactic", name="t")
    tm = {k: cp.template(v) for k, v in spec.monomers.items()}
    seq = sq.draw(spec.backbone, 1, 5)[0][0]
    mol, keys, units, *_ = cp._whole(spec, seq, [], tm)
    cp._apply_tacticity(mol, [(u.monomer, u.atoms) for u in units], {k: cp._stereo_of(v) for k, v in
                                                                     spec.monomers.items()}, "atactic", 5)
    want = {a.GetIdx(): a.GetChiralTag() for a in mol.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED}
    xyz = cp._embed_linear(mol, keys, seq, tm, "[*][H]", "[*][H]", 0, False, 5, "t", 0, [])
    assert set(xyz) == set(keys)                             # 22 units: segments 1-10 and 11-22, no hydrogens left over
    conf = Chem.Conformer(mol.GetNumAtoms())
    for i, k in enumerate(keys):
        conf.SetAtomPosition(i, xyz[k].tolist())
    mol.AddConformer(conf, assignId=True)
    pos = mol.GetConformer().GetPositions()
    bonds = [np.linalg.norm(pos[b.GetBeginAtomIdx()] - pos[b.GetEndAtomIdx()]) for b in mol.GetBonds()]
    assert 0.9 < min(bonds) and max(bonds) < 1.7               # the junction bond included
    m2 = Chem.Mol(mol)
    for a in m2.GetAtoms():
        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    Chem.AssignStereochemistryFrom3D(m2)
    last = set(units[-1].atoms)                                # its carbon carries the H end cap: not a stereocentre
    wrong = [i for i in want if i not in last and m2.GetAtomWithIdx(i).GetChiralTag() != want[i]]
    assert len(want) >= 20 and not wrong


@pytest.mark.amber
def test_adopt_final_takes_a_runs_final_configuration(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    from molforge.core import session
    from molforge.core import workflow as wf
    from molforge.core.io.lammps_data import read_data, write_data
    from molforge.core.model.system import Cell
    from molforge.core.project import Project
    r = CliRunner().invoke(app, ["copolymer", str(tmp_path / "p"), "--monomer", f"S={S}", "--monomer", f"B={B}",
                                 "--blocks", "S:3,B:3", "--chains", "2", "--charges", "gasteiger", "--allow-analogs",
                                 "--name", "sb"])
    assert r.exit_code == 0, r.output
    proj = Project.open(tmp_path / "p")
    box = session.load(proj).box
    m = np.asarray(box.cell.matrix, float) * 0.9                # a run that compressed the box by 10 % per side
    box.cell = Cell(m, np.asarray(box.cell.origin, float))
    box.atoms["position"] = box.positions * 0.9
    (tmp_path / "p" / "results" / "J1").mkdir(parents=True)
    write_data(box, tmp_path / "p" / "results" / "J1" / "final.data", "full")
    r = CliRunner().invoke(app, ["adopt-final", str(tmp_path / "p"), "J1"])
    assert r.exit_code == 0, r.output
    out = read_data(tmp_path / "p" / "system" / "data.sb")
    assert np.allclose(np.asarray(out.cell.matrix), m, atol=1e-4)
    st = session.load(proj)
    got = st.box.meta["adopted_from"]
    assert got["job"] == "J1"
    rho0 = box.total_mass_amu() / (np.linalg.det(m / 0.9)) * 1.66053906660
    assert abs(got["density"] / rho0 - 1 / 0.729) < 1e-3
    with pytest.raises(wf.AdoptError):
        wf.adopt_final(proj, "nothing-here")
    # a file from another system is refused
    (tmp_path / "p" / "results" / "J2").mkdir()
    other = read_data(tmp_path / "p" / "results" / "J1" / "final.data")
    other.atoms["type"] = other.atoms["type"][::-1].copy()         # masses, so elements, in another order
    write_data(other, tmp_path / "p" / "results" / "J2" / "final.data", "full")
    r = CliRunner().invoke(app, ["adopt-final", str(tmp_path / "p"), "J2"])
    assert r.exit_code == 2 and "another system" in r.output


@pytest.mark.amber
def test_a_failed_junction_check_keeps_the_build(tmp_path, monkeypatch):
    from typer.testing import CliRunner

    from molforge.cli import app
    from molforge.core.ff.resp import ChargeError

    def boom(*a, **k):
        raise ChargeError("ORCA (HF 6-31G* TightSCF Opt) ran longer than 6 h in x and was stopped.")
    monkeypatch.setattr(cp, "resp_check", boom)
    r = CliRunner().invoke(app, ["copolymer", str(tmp_path / "p"), "--monomer", f"S={S}", "--monomer", f"B={B}",
                                 "--blocks", "S:2,B:2", "--chains", "1", "--charges", "gasteiger", "--allow-analogs",
                                 "--check-junctions", "--name", "sb"])
    assert r.exit_code == 0, r.output
    assert "junction check not finished" in r.output
    rep = json.loads((tmp_path / "p" / "system" / "copolymer_ff.json").read_text())
    assert rep["junction_check"] == [] and "6 h" in rep["junction_check_error"]
    assert set(rep["homopolymers"]) == {"S", "B"}                  # saved, so a rerun can reuse them


@pytest.mark.amber
def test_junction_check_qm_on_a_cluster(tmp_path, monkeypatch):
    """copolymer-check-bundle exports one QM bundle per cross-trimer asked for; copolymer-check reads a copied-back
    bundle for its trimer and runs the rest here, and stores the result."""
    from typer.testing import CliRunner

    from molforge import cli
    from molforge.core import workflow as wf
    from molforge.core.ff import qmbundle
    from molforge.core.remote.profile import ClusterProfile
    app = cli.app
    ClusterProfile(alias="hpc", host="h.example.edu", user="u", workdir="/work/u/molforge", scheduler="slurm",
                   qm_setup=["module load orca"]).save()
    r = CliRunner().invoke(app, ["copolymer", str(tmp_path / "p"), "--monomer", f"S={S}", "--monomer", f"B={B}",
                                 "--pattern", "S,B", "--units", "4", "--chains", "1", "--charges", "gasteiger",
                                 "--allow-analogs", "--name", "sb"])
    assert r.exit_code == 0, r.output
    exported = []

    def fake_export(proj, s, prof, res, **k):
        exported.append((s.name, s.n_atoms, res.account, k["finish"], k["plan_extra"]))
        return type("B", (), {"id": f"qm-{s.name}", "folder": tmp_path})()
    monkeypatch.setattr(qmbundle, "export_qm", fake_export)
    r = CliRunner().invoke(app, ["copolymer-check-bundle", str(tmp_path / "p"), "--cluster", "hpc", "--account",
                                 "hpc_alloc_B", "--trimer", "S-B-S", "--allow-analogs"])
    assert r.exit_code == 0, r.output
    assert [e[0] for e in exported] == ["check_SBS"] and exported[0][1] == 2 * 16 + 21 + 2
    assert exported[0][2] == "hpc_alloc_B" and "copolymer-check" in exported[0][3] and "--qm S-B-S=" in exported[0][3]
    assert exported[0][3].endswith(" --allow-analogs")
    assert exported[0][4] == {"copolymer_check": "S-B-S"}
    r = CliRunner().invoke(app, ["copolymer-check-bundle", str(tmp_path / "p"), "--cluster", "hpc", "--account",
                                 "hpc_alloc_B", "--trimer", "S-S-S"])
    assert r.exit_code == 2 and "not a cross-trimer" in r.output
    real, seen = wf.parametrize, {}

    def fake_parametrize(s, method, qm_results=None, charge_groups=None, **k):
        seen[s.name] = qm_results
        return real(s, "gasteiger", **{x: v for x, v in k.items() if x == "allow_analogs"})
    monkeypatch.setattr(wf, "parametrize", fake_parametrize)
    (tmp_path / "back").mkdir()
    r = CliRunner().invoke(app, ["copolymer-check", str(tmp_path / "p"), "--qm", f"S-B-S={tmp_path / 'back'}",
                                 "--allow-analogs"])
    assert r.exit_code == 0, r.output
    assert seen["check_SBS"] == tmp_path / "back" and seen["check_BSB"] is None
    rep = json.loads((tmp_path / "p" / "system" / "copolymer_ff.json").read_text())
    assert [x["trimer"] for x in rep["junction_check"]] == ["B-S-B", "S-B-S"]
    assert "junction check S-B-S" in r.output


def test_packing_retries_in_a_larger_box(monkeypatch):
    """Long chains get a box with room to spare, and a box Packmol cannot fill is retried less dense (2026-12-12)."""
    from molforge.core import workflow as wf
    from molforge.core.build.packmol import PackError
    spec = cp.spec_from_options({"S": S, "B": B}, pattern="S,B", units=12, chains=2, name="sb")
    chains = cp.build(spec, optimise=False)
    tried = []

    def fake(species, density, **k):
        tried.append(density)
        if len(tried) < 3:
            raise PackError("Packmol failed (exit 173); see packmol.log")
        return type("R", (), {"system": type("S", (), {"meta": {}})()})()
    monkeypatch.setattr(wf, "pack_mixture", fake)
    r, used = cp.pack(chains, 1.0, packing="packmol")
    assert len(tried) == 3 and used == pytest.approx(tried[0] * cp.PACK_RETRY ** 2)
    assert r.system.meta["dilute_melt"] is True
    tried.clear()

    def never(species, density, **k):
        tried.append(density)
        raise PackError("Packmol failed (exit 173); see packmol.log")
    monkeypatch.setattr(wf, "pack_mixture", never)
    with pytest.raises(cp.CopolymerError, match="could not place the chains"):
        cp.pack(chains, 1.0, packing="packmol")
    assert len(tried) == cp.PACK_TRIES


def test_explicit_sequences_must_match_the_chain_count():
    seqs = "S-S-S\nB-B-B\nS-B-S"
    with pytest.raises(cp.CopolymerError, match="3 explicit sequences for 10 chains"):
        cp.spec_from_options({"S": S, "B": B}, sequences=seqs, chains=10)
    assert cp.spec_from_options({"S": S, "B": B}, sequences=seqs, chains=3).chains == 3
    assert cp.spec_from_options({"S": S, "B": B}, sequences="S-B-S", chains=10).chains == 10   # one for all


@pytest.mark.amber
def test_adopt_final_replica_states_start_each_replica_from_its_own_melt(tmp_path):
    """adopt-final --replica k stores a melt replica's final box as replica k's starting state; the project's box is
    left alone, and the property export's replicas start from their own states (2026-12-12)."""
    from typer.testing import CliRunner

    from molforge.cli import app
    from molforge.core import session
    from molforge.core.io.lammps_data import read_data, write_data
    from molforge.core.project import Project
    from molforge.core.protocol import networks as nets
    r = CliRunner().invoke(app, ["copolymer", str(tmp_path / "p"), "--monomer", f"S={S}", "--monomer", f"B={B}",
                                 "--blocks", "S:3,B:3", "--chains", "2", "--charges", "gasteiger", "--allow-analogs",
                                 "--name", "sb"])
    assert r.exit_code == 0, r.output
    proj = Project.open(tmp_path / "p")
    st = session.load(proj)
    before = st.box.positions.copy()
    moved = st.box.copy()
    moved.atoms["position"] = moved.positions + 0.5
    (tmp_path / "p" / "results" / "J2").mkdir(parents=True)
    write_data(moved, tmp_path / "p" / "results" / "J2" / "final.data", "full")
    r = CliRunner().invoke(app, ["adopt-final", str(tmp_path / "p"), "J2", "--replica", "2"])
    assert r.exit_code == 0, r.output
    assert np.allclose(session.load(proj).box.positions, before)            # the project's box is untouched
    cur = {"data.sb": st.files.data, "sb.params": st.files.params}
    reps = nets.replica_starts(proj, 3, "data.sb", "sb.params", cur)
    assert [r["source"] for r in reps] == ["the project's box", "final configuration of job J2",
                                           "the project's box"]
    got = read_data(reps[1]["files"]["data.sb"])
    assert np.allclose(np.asarray(got.positions), moved.positions, atol=1e-4)
    assert reps[1]["files"]["sb.params"].read_text() == st.files.params.read_text()
    r = CliRunner().invoke(app, ["adopt-final", str(tmp_path / "p"), "J2", "--replica", "0"])
    assert r.exit_code == 2


def test_join_relaxation_undone_when_it_stretches_bonds(monkeypatch):
    """The MMFF pass over a joined chain is undone when it flings an atom (2026-12-25: PMMA V1 chains)."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles("CCCC"))
    AllChem.EmbedMolecule(m, randomSeed=1)
    before = m.GetConformer().GetPositions()

    def fling(mol, iters):
        mol.GetConformer().SetAtomPosition(1, (40.0, 0.0, 0.0))
        return "MMFF94"

    monkeypatch.setattr(cp, "_relax", fling)
    notes = []
    cp._relax_joined(m, 10, notes)
    assert np.allclose(m.GetConformer().GetPositions(), before)
    assert notes and "undone" in notes[0]

    monkeypatch.setattr(cp, "_relax", lambda mol, iters: "MMFF94")      # a pass that stretches nothing is kept
    notes = []
    cp._relax_joined(m, 10, notes)
    assert notes == []
