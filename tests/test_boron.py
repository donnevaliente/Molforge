"""Trigonal boron in GAFF2 (ADR-0053): antechamber's neighbour types kept, MolForge's b3 on the boron, its terms
from a boron parameter set; without one, every missing term named with the fit to run."""
from __future__ import annotations

import json

import numpy as np
import pytest

from molforge.core import workflow as wf
from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.ff import boron as bo

pytestmark = pytest.mark.amber

ARYL = "c1ccccc1B1OCCO1"           # 2-phenyl-1,3,2-dioxaborolane


def _test_set() -> bo.BoronSet:
    """Placeholder values to exercise the machinery only (labelled so); never shipped."""
    src = "TEST ONLY, not a fit"
    t = [bo.BoronTerm("bond", ("b3", "ca"), (300.0, 1.56), src), bo.BoronTerm("bond", ("b3", "os"), (400.0, 1.37), src),
         bo.BoronTerm("angle", ("b3", "ca", "ca"), (60.0, 121.0), src),
         bo.BoronTerm("angle", ("ca", "b3", "os"), (60.0, 124.0), src),
         bo.BoronTerm("angle", ("os", "b3", "os"), (70.0, 113.0), src),
         bo.BoronTerm("angle", ("b3", "os", "c3"), (60.0, 107.0), src),
         bo.BoronTerm("dihedral", ("ca", "ca", "b3", "os"), ((1, 0.5, 180.0, 2),), src),
         bo.BoronTerm("dihedral", ("c3", "os", "b3", "ca"), ((1, 1.0, 180.0, 2),), src),
         bo.BoronTerm("dihedral", ("c3", "os", "b3", "os"), ((1, 1.0, 180.0, 2),), src),
         bo.BoronTerm("improper", ("os", "os", "b3", "ca"), (1.1, 180.0, 2), src)]
    lj, ljs = bo.uff_lj()
    return bo.BoronSet(lj=lj, lj_source=ljs, terms=t, level="test")


def test_without_fitted_terms_every_missing_boron_term_is_named_with_the_fit(tmp_path, monkeypatch):
    monkeypatch.setattr(bo, "BUILTIN", tmp_path / "no_builtin_set")       # as before MolForge shipped one
    s = from_smiles(ARYL, "pb")
    r = wf.parametrize(s, "gasteiger", version="gaff2", workdir=tmp_path)
    assert not r.ok
    gt = list(s.atoms["gaff_type"])
    assert gt.count("b3") == 1 and gt.count("os") == 2 and "ca" in gt          # the neighbours keep GAFF2's types
    msgs = [i.message for i in r.issues if i.severity == "error"]
    for term in ("bond parameter for b3-ca", "bond parameter for b3-os", "angle parameter for os-b3-os",
                 "dihedral parameter for ca-ca-b3-os", "improper centred on b3"):
        assert any(term in m for m in msgs), term
    assert not any("b3-ca-ca-ca" in m or "b3-os-c3-c3" in m for m in msgs)      # GAFF2's own X-ca-ca-X, X-c3-os-X
    assert any("molforge boron-fit-export" in m for m in msgs) and len(msgs) == len(set(msgs))


def test_a_complete_boron_set_types_cleanly_with_each_term_labelled(tmp_path):
    s = from_smiles(ARYL, "pb")
    r = bo.type_boron(s, bset=_test_set(), workdir=tmp_path)
    assert r.ok, [str(i) for i in r.issues if i.severity == "error"]
    atom = s.types["atom"][s.types["atom"].index("b3")]
    assert atom.provenance.tier == "borrowed" and "UFF" in atom.provenance.source and atom.mass == pytest.approx(10.811)
    assert atom.params[0] == pytest.approx(0.180) and atom.params[1] == pytest.approx(4.083 / 2 ** (1 / 6))
    bond = s.types["bond"][s.types["bond"].index("b3-os")]
    assert bond.params == (400.0, 1.37) and bond.provenance.tier == "fitted" and "TEST ONLY" in bond.provenance.source
    dih = [row for row in s.types["dihedral"] if row.label in ("b3-ca-ca-ca", "ca-ca-ca-b3")]
    assert dih and "gaff2.dat" in dih[0].provenance.source and dih[0].provenance.line    # GAFF2's sourced wildcard
    assert any(row.label.endswith("b3-ca") for row in s.types["improper"])


def test_a_project_set_takes_the_place_of_a_shipped_term(tmp_path, monkeypatch):
    ship, own = tmp_path / "ship", tmp_path / "proj" / "structures" / "fits" / "boron"
    ship.mkdir()
    own.mkdir(parents=True)
    base = _test_set()
    (ship / "b3.json").write_text(json.dumps(bo.set_to_dict(base)))
    mine = bo.BoronSet(terms=[bo.BoronTerm("bond", ("b3", "os"), (450.0, 1.36), "project fit")])
    (own / "b3.json").write_text(json.dumps(bo.set_to_dict(mine)))
    monkeypatch.setattr(bo, "BUILTIN", ship)

    class P:
        def path(self, *a):
            return tmp_path.joinpath("proj", *a)
    m = bo.boron_sets(P())
    assert m.find("bond", ("os", "b3")).values == (450.0, 1.36) and "project fit" in m.find("bond", ("b3", "os")).source
    assert m.find("bond", ("b3", "ca")).values == (300.0, 1.56) and len(m.terms) == len(base.terms)


def test_an_accepted_project_set_reaches_every_gaff2_typing_through_the_open_project(tmp_path, monkeypatch):
    monkeypatch.setattr(bo, "BUILTIN", tmp_path / "no_builtin_set")       # as before MolForge shipped one
    from molforge.core.ff.gaff import assign_gaff
    from molforge.core.project import Project
    proj = Project.create(tmp_path / "proj", git=False)
    d = proj.path("structures", "fits", "boron")
    d.mkdir(parents=True)
    (d / "b3.json").write_text(json.dumps(bo.set_to_dict(_test_set())))
    s = from_smiles(ARYL, "pb")
    r = wf.parametrize(s, "gasteiger", version="gaff2", workdir=tmp_path / "w1")   # no project given: the open one
    assert r.ok and "b3" in list(s.atoms["gaff_type"]), [i.message for i in r.issues if i.severity == "error"]
    s2 = from_smiles(ARYL, "pb")
    assert assign_gaff(s2, workdir=tmp_path / "w2").ok                            # polymer and copolymer paths
    Project.active = None
    assert not assign_gaff(from_smiles(ARYL, "pb"), workdir=tmp_path / "w3").ok   # no project: the fit is named


@pytest.mark.parametrize("smiles", ["[B-](O)(O)(O)O", "[BH4-]"])
def test_a_boron_without_three_neighbours_is_refused_plainly(smiles, tmp_path):
    with pytest.raises(bo.BoronError, match="neutral trigonal boron"):
        bo.type_boron(from_smiles(smiles, "x"), bset=_test_set(), workdir=tmp_path)


def test_gaff1_still_refuses_boron(tmp_path):
    r = None
    with pytest.raises(Exception, match="no parameters for B"):
        r = wf.parametrize(from_smiles(ARYL, "pb"), "gasteiger", version="gaff", workdir=tmp_path)
        assert not r.ok


def test_seminario_recovers_gaff2_bonds_from_a_gaff2_hessian_and_the_modified_angles_are_closer(tmp_path):
    """On an MM Hessian the bond constants come back within 10 %; the additivity correction brings sp3 angles from
    up to 2x to within 1.4x (the rest of an angle's MM curvature is its torsions', which Seminario folds in)."""
    from molforge.core.ff import hessian
    from molforge.core.ff import seminario as se
    s = from_smiles("CCO", "eth")
    wf.parametrize(s, "gasteiger", version="gaff2", workdir=tmp_path / "t")
    x0 = hessian.mm_minimum(s, tmp_path / "m")
    H = hessian.mm_hessian(s, x0, tmp_path / "h")
    gt = list(s.atoms["gaff_type"])
    b, a = s.topology["bonds"]["atoms"], s.topology["angles"]["atoms"]

    def lab(r):
        k = tuple(gt[i] for i in r)
        return "-".join(min(k, k[::-1]))
    got = {m: {(c.kind, c.label): c for c in se.constants(H, x0, b, a, [lab(r) for r in b], [lab(r) for r in a],
                                                            modified=m)} for m in (False, True)}

    def ratio(c):
        tt = s.types[c.kind]
        return c.K / tt[tt.index(c.label)].params[0]
    for (kind, label), c in got[True].items():
        if kind == "bond":
            assert ratio(c) == pytest.approx(1.0, abs=0.10), label
    for label in ("c3-c3-hc", "hc-c3-hc", "h1-c3-oh", "c3-c3-oh"):
        mod, orig = ratio(got[True][("angle", label)]), ratio(got[False][("angle", label)])
        assert mod < orig and mod < 1.4, (label, mod, orig)


# ---- the boron fit, end to end on MM data: a known set in, the import must give it back
def _fake_bundle(proj, model, ref, tmp, level="TEST-MM"):
    """A finished boron Fit Term bundle whose "QM" is MM with ``ref``: the Hessian at the MM minimum, and the scan
    as rigid rotations of the scanned dihedral with MM energies (bonds and angles do not change along it)."""
    from molforge.core.build.rdkit_bridge import to_molblock
    from molforge.core.ff import boronfit as bf
    from molforge.core.ff import fitbundle as fb
    from molforge.core.ff import hessian as Hm
    from molforge.core.ff import torsion_fit as tf
    m = from_smiles(model.smiles, model.key)
    wf.parametrize(m, "gasteiger", version="gaff2", workdir=tmp / f"{model.key}_q")
    q = np.array(m.atoms["charge"], float)
    bo.type_boron(m, bset=ref, workdir=tmp / f"{model.key}_t")
    m.atoms["charge"] = q
    x = Hm.mm_minimum(m, tmp / f"{model.key}_min")
    m.atoms["position"] = x
    bid = f"fit-boron-{model.key}-test"
    folder, dest = proj.root / "bundles" / bid, proj.path("results", bid)
    folder.mkdir(parents=True)
    dest.mkdir(parents=True)
    atoms = bf._find(m, model.scan)
    up, down = fb._grid(tf.dihedral(x, *atoms))
    spec = tf.ScanSpec(bf._canon(model.scan), atoms, up + down, model.multiplicities, "dihedral", model.carriers)
    plan = {"id": bid, "plan": {"id": f"boron-{model.key}"}, "smiles": model.smiles, "level": level,
            "molblock": to_molblock(m), "charges": q.tolist(), "gaff_types": [str(t) for t in m.atoms["gaff_type"]],
            "charge_method": "Gasteiger (test)", "spec": {"label": spec.label, "atoms": list(atoms),
                                                          "angles": spec.angles, "multiplicities": list(spec.multiplicities),
                                                          "kind": "dihedral", "carriers": list(spec.carriers)},
            "cores": 1, "boron": {"key": model.key, "smiles": model.smiles, "name": model.name,
                                  "scan": list(model.scan), "multiplicities": list(model.multiplicities),
                                  "carriers": list(model.carriers)}}
    (folder / "plan.json").write_text(json.dumps(plan))
    (dest / "opt.out").write_text("ORCA TERMINATED NORMALLY\n")
    if model.key == "ring":
        h = Hm.mm_hessian(m, x, tmp / f"{model.key}_h") / Hm.HARTREE_KCAL * Hm.BOHR ** 2
        n3 = 3 * m.n_atoms
        lines = ["$hessian", f"{n3}"]
        for c0 in range(0, n3, 5):
            cols = list(range(c0, min(c0 + 5, n3)))
            lines.append("  " + "  ".join(str(c) for c in cols))
            lines += [f"{r} " + " ".join(f"{h[r, c]:.10e}" for c in cols) for r in range(n3)]
        masses = np.array([float(r.mass) for r in m.types["atom"]])[m.atoms["type"]]
        lines += ["", "$atoms", str(m.n_atoms)] + [
            f"{s} {w:.5f} {p[0] / Hm.BOHR:.10f} {p[1] / Hm.BOHR:.10f} {p[2] / Hm.BOHR:.10f}"
            for s, w, p in zip(m.symbols(), masses, x)]
        (dest / "opt.hess").write_text("\n".join(lines) + "\n")
    geoms = [tf.set_dihedral(m, x, atoms, a) for a in spec.angles]
    e = tf.mm_energies(m, geoms, set(), tmp / f"{model.key}_e") / Hm.HARTREE_KCAL
    pts = []
    for k, (a, g, en) in enumerate(zip(spec.angles, geoms, e)):
        (dest / f"p{k:02d}.xyz").write_text(f"{m.n_atoms}\n\n" + "".join(
            f"{s} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}\n" for s, p in zip(m.symbols(), g)))
        (dest / f"p{k:02d}.out").write_text(f"FINAL SINGLE POINT ENERGY      {en:.10f}\n")
        pts.append(f"p{k:02d} {a:.4f}")
    (dest / "scan_points.txt").write_text("\n".join(pts) + "\n")
    return bid


def test_the_boron_fit_gives_back_a_known_set_from_its_own_hessian_and_scans(tmp_path):
    from molforge.core.ff import boronfit as bf
    from molforge.core.project import Project
    src = "TEST reference"
    ref = _test_set()
    for t in list(ref.terms):
        if t.kind == "dihedral" or t.kind == "improper":
            ref.terms.remove(t)
    ref.terms += [bo.BoronTerm("dihedral", ("ca", "ca", "b3", "os"), ((1, 0.6, 180.0, 2),), src),
                  bo.BoronTerm("dihedral", ("c3", "os", "b3", "ca"), ((1, 1.2, 180.0, 2),), src),
                  bo.BoronTerm("dihedral", ("c3", "os", "b3", "os"), ((1, 0.9, 180.0, 2),), src),
                  bo.BoronTerm("improper", ("os", "os", "b3", "ca"), (2.0, 180.0, 2), src)]
    proj = Project.create(tmp_path / "p", "p")
    ring = _fake_bundle(proj, bf.MODELS[0], ref, tmp_path)
    opn = _fake_bundle(proj, bf.MODELS[1], ref, tmp_path)
    rep = bf.import_set(proj, ring, opn)
    got = bo.set_from_dict(rep["set"])
    for t in ref.terms:
        g = got.find(t.kind, t.types)
        assert g is not None and g.role == "fitted", t.types
        if t.kind in ("bond", "angle"):                       # matched through the same Seminario analysis of MM
            assert g.values[0] == pytest.approx(t.values[0], rel=0.05), t.types
            assert g.values[1] == pytest.approx(t.values[1], abs=0.01 if t.kind == "bond" else 1.0), t.types
    phb = got.find("dihedral", ("ca", "ca", "b3", "os"))
    k2 = sum(v[1] * (1 if v[2] == 180.0 else -1) for v in phb.values if v[3] == 2)
    assert k2 == pytest.approx(0.6, abs=0.05)                 # Ph-B recovered (n = 2, 180 deg)
    assert rep["passes"][-1]["phb"]["rmse"] < 0.05 and rep["passes"][-1]["bo"]["rmse"] < 0.2
    imp = got.find("improper", ("os", "os", "b3", "ca"))
    assert imp.values[0] == pytest.approx(2.0, rel=0.10)
    # one scan can't separate the two B-O carriers: their sum is fitted and shared equally (recorded in the report)
    bo2 = [sum(v[1] for v in got.find("dihedral", k).values if v[3] == 2) for k in (("c3", "os", "b3", "ca"),
                                                                                  ("c3", "os", "b3", "os"))]
    assert sum(bo2) == pytest.approx(2.1, abs=0.1) and bo2[0] == pytest.approx(bo2[1], abs=0.01)
    assert rep["passed"], rep["ring_check"] if "ring_check" in rep else rep
    out = bf.accept(proj, ring)
    assert out.name == "b3.json" and bo.boron_sets(proj).find("bond", ("b3", "os")).values == got.find("bond", ("b3", "os")).values


# --------------------------------------------------------------------------- the dioxaborolane vitrimer (ADR-0053)
def test_dioxaborolane_metathesis_swaps_the_diols_and_conserves_every_count():
    from molforge.core.react import recipes as rc
    from molforge.core.react.reaction import DIOXABOROLANE_METATHESIS as M
    brk, form = M.edits()
    assert len(brk) == len(form) == 4 and M.kind == "exchange" and M.cutoff == 4.3
    r = rc.dioxaborolane_metathesis()
    assert r.molecules["released"] == "CC1COB(c2ccccc2)O1" and r.byproducts == ["CC1COB(c2ccccc2)O1"]
    assert r.molecules["adduct1"] == "CC(=O)OCCCCC1COB(c2ccc(B3OCC(C)O3)cc2)O1"
    assert sorted(rc.exchange_products(M, [r.molecules["adduct1"], r.molecules["pendant"]])) == sorted(
        [r.molecules["adduct1"], r.molecules["pendant"]])                        # degenerate: the same molecules
    with pytest.raises(rc.RecipeError, match="two dioxaborolane"):
        rc.dioxaborolane_metathesis(crosslinker="CC1COB(c2ccccc2)O1")



def test_each_crosslinker_end_state_has_its_own_template_and_a_cure_replays(tmp_path):
    """The two cure templates see the crosslinker's far end (its ring's CH3, or the chain's CH2 once reacted), so the
    first-end template does not fire on a second end; and a cure whose initiators never bond each other (the borons
    swap their rings' O) is re-applied by ``replay`` (it found no site before 2026-12-26)."""
    from molforge.core.project import Project
    from molforge.core.react import recipes as rc
    from molforge.core.react.reaction import Reactor, concat, replay
    proj = Project.create(tmp_path / "p", git=False)
    d = proj.path("structures", "fits", "boron")
    d.mkdir(parents=True)
    (d / "b3.json").write_text(json.dumps(bo.set_to_dict(_test_set())))
    r = rc.dioxaborolane_metathesis()
    assert rc.recipe_from_dict(rc.recipe_to_dict(r)).steps[0][0].region_extend == ((6, 9),)
    prep = rc.prepare(r, "gasteiger", tmp_path / "w")
    first, second = prep.templates
    box = concat([prep.mol["pendant"].copy(), prep.mol["crosslinker"].copy(), prep.mol["pendant"].copy()], "box", gap=8)
    prep.ff.retype(box)
    net = box.copy()
    rx = Reactor(net, prep.templates, "template")
    hit = rx.first_site(first)
    assert hit is not None and rx.first_site(second) is None          # a fresh crosslinker: only the first-end one
    rx.react(first, hit[2])
    prep.ff.retype(net)
    rx = Reactor(net, prep.templates, "template")
    hit2 = rx.first_site(second)
    assert hit2 is not None and rx.first_site(first) is None          # its other end: only the second-end one
    rx.react(second, hit2[2])
    rp = replay(box, net, prep.templates, reference=net.atoms["charge"])
    assert sorted(e.reaction for e in rp.events) == ["dioxaborolane-cure", "dioxaborolane-cure-second"]
    assert not rp.notes and rp.max_dev < 1e-6

@pytest.mark.bond_react
@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.slow
def test_a_dioxaborolane_network_cures_with_the_released_dioxaborolane_removed(tmp_path):
    from molforge.core.project import Project
    from molforge.core.react import crosslink as cl
    from molforge.core.react import recipes as rc
    proj = Project.create(tmp_path / "p", git=False)
    d = proj.path("structures", "fits", "boron")
    d.mkdir(parents=True)
    (d / "b3.json").write_text(json.dumps(bo.set_to_dict(_test_set())))
    prep = rc.prepare(rc.dioxaborolane_metathesis(), "gasteiger", tmp_path / "w")
    assert len(prep.templates) == 2 and len(prep.exchange_templates) >= 3
    t = prep.templates[0]
    b1, b6 = t.maps[1], t.maps[6]
    assert t.pre_types[b1] == t.post_types[b1] == "b3" and t.pre_types[b6] == "b3"
    assert "b3" in {r.label for r in prep.ff.types["atom"]}
    cs = cl.CureSettings(equil_steps=200, max_steps=10000, target=0.5, accel="cpu", threads=2, T=500.0)
    box, res = rc.cure(prep, {"pendant": 16, "crosslinker": 4}, 0.9, tmp_path / "cure", "bond/react", cs)
    n = res.system.meta["crosslink"]
    made = sum(res.reactions.values())
    assert made > 0, res.reactions
    assert set(res.reactions) <= {t.rdef.name for t in prep.templates}
    assert n["byproducts_removed"] == {"CC1COB(c2ccccc2)O1": made}             # one released per crosslink end
    el = np.asarray(res.system.atoms["element"])
    assert int((el == 5).sum()) == 16 + 2 * 4 - made                           # borons: none lost but the released
    sizes = np.bincount(res.system.molecule_ids())
    assert 23 not in set(sizes[sizes > 0].tolist())                            # no released molecule left


@pytest.mark.bond_react
@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.slow
def test_copolymer_chains_with_pendant_dioxaborolanes_crosslink_into_one_network(tmp_path):
    """The PMMA V1 route on a small scale: copolymer chains typed from their oligomers, the network's type set with the
    chains in it (``recipes.network_ff_with``), and a cure of the packed box (``recipes.cure_box``)."""
    from molforge.core.build import copolymer as cp
    from molforge.core.project import Project
    from molforge.core.react import crosslink as cl
    from molforge.core.react import network as nw
    from molforge.core.react import recipes as rc
    proj = Project.create(tmp_path / "p", git=False)
    d = proj.path("structures", "fits", "boron")
    d.mkdir(parents=True)
    (d / "b3.json").write_text(json.dumps(bo.set_to_dict(_test_set())))
    mon = {"MMA": "[*:1]CC(C)([*:2])C(=O)OC", "DXB": "[*:1]CC(C)([*:2])C(=O)OCCCCC1COB(c2ccccc2)O1"}
    spec = cp.spec_from_options(mon, units=8, chains=4, random="MMA=0.5,DXB=0.5", seed=7)
    chains = cp.build(spec)
    rep = cp.parametrize_copolymer(spec, chains, "gasteiger", tmp_path / "ff", allow_analogs=True)
    assert not [i for r in rep["typing_results"] for i in r.issues if i.severity == "error"]
    prep = rc.prepare(rc.dioxaborolane_metathesis(), "gasteiger", tmp_path / "w")
    ff = rc.network_ff_with(prep, [c.system for c in chains], tmp_path / "types")
    box = nw.mixture([(c.system, 1) for c in chains] + [(prep.mol["crosslinker"], 4)], 0.6, ff, workdir=tmp_path / "pk")
    cs = cl.CureSettings(equil_steps=500, max_steps=20000, target=0.9, accel="cpu", threads=4, T=500.0)
    res = rc.cure_box(prep, box, tmp_path / "cure", "bond/react", cs)
    made = sum(res.reactions.values())
    assert made >= 4 and res.system.meta["crosslink"]["byproducts_removed"] == {"CC1COB(c2ccccc2)O1": made}
    sizes = np.bincount(res.system.molecule_ids())
    assert sizes.max() > max(c.system.n_atoms for c in chains) + 34          # chains joined through crosslinkers


@pytest.mark.slow
def test_dioxaborolane_network_command_exports_a_prebuilt_cure_bundle(tmp_path):
    """`molforge dioxaborolane-network` on a small scale: chains, crosslinkers and the packed box, exported as a cure
    bundle whose recipe records the prebuilt box, with the NPT compression before the first reaction."""
    from typer.testing import CliRunner

    from molforge.cli import app
    from molforge.core.project import Project
    from molforge.core.remote.profile import ClusterProfile
    ClusterProfile(alias="mock", host="h.example.edu", user="u", workdir="/work/u/molforge", scheduler="slurm").save()
    proj = Project.create(tmp_path / "p", git=False)
    d = proj.path("structures", "fits", "boron")
    d.mkdir(parents=True)
    (d / "b3.json").write_text(json.dumps(bo.set_to_dict(_test_set())))
    args = ["dioxaborolane-network", str(tmp_path / "p"), "--chains", "2", "--units", "8", "--pendant-fraction", "0.5",
            "--crosslinkers", "2", "--charges", "gasteiger", "--density", "0.5", "--cluster", "mock"]
    r = CliRunner().invoke(app, args + ["--account", " "])
    assert r.exit_code != 0 and "allocation" in r.output
    r = CliRunner().invoke(app, args + ["--account", "acct"])
    assert r.exit_code == 0, r.output
    assert "2 crosslinkers" in r.output and "Cure bundle:" in r.output
    keep = next(proj.path("system", "cure_jobs").iterdir())
    recipe = json.loads((keep / "recipe.json").read_text())
    assert recipe["prebuilt"] is True and recipe["rebuild"] is None and recipe["settings"]["equil_npt"] is True
    inp = "".join(p.read_text(errors="ignore") for p in proj.path("bundles").rglob("in.protocol"))
    assert "npt" in inp and "bond/react" in inp


def test_dioxaborolane_exchange_uses_the_measured_activation_energy():
    from molforge.core.react import dioxaborolane as dx
    xs = dx.exchange_settings(440.0, prob=0.5)
    assert xs.Ea_kJ_mol == 15.9 and "Röttger" in xs.Ea_source and xs.T_ref == 400.0
    xs.check()


@pytest.mark.bond_react
@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
@pytest.mark.slow
def test_a_prebuilt_dioxaborolane_cure_bundle_round_trips(tmp_path):
    """The V1 route's bundle, run here as the cluster would, reads back with the chains' type set: same type numbers,
    crosslinks made and the released dioxaborolane removed."""
    import shutil

    from molforge.core.engine import lammps as engine
    from molforge.core.project import Project
    from molforge.core.react import crosslink as cl
    from molforge.core.react import dioxaborolane as dx
    from molforge.core.react import recipes
    from molforge.core.remote.scheduler import Resources
    from tests.test_bundle import _profile
    proj = Project.create(tmp_path / "p", git=False)
    d = proj.path("structures", "fits", "boron")
    d.mkdir(parents=True)
    (d / "b3.json").write_text(json.dumps(bo.set_to_dict(_test_set())))
    b = dx.build(proj, chains=3, units=8, pendant_fraction=0.5, crosslinkers=3, charges="gasteiger", density=0.6)
    cs = cl.CureSettings(equil_steps=500, max_steps=20000, target=0.9, T=500.0, equil_npt=True)
    bun = recipes.export_cure_bundle(proj, b.prep, {"chains": 3, "crosslinker": 3}, b.report["pack_density"],
                                     _profile(), Resources(account="hpc_alloc_A", ntasks=4, walltime_min=30), cs,
                                     charge_method="gasteiger", box=b.box)
    back = tmp_path / "copied_back"
    shutil.copytree(bun.folder, back)
    run = engine.run(back, "in.protocol", accel="cpu", threads=4)
    assert run.returncode == 0 and not run.errors, run.errors
    (back / ".molforge_exit").write_text("0\n")
    _, res, summary = recipes.import_cure(proj, bun.job.id, back)
    assert summary["status"] == "completed"
    made = sum(res.reactions.values())
    assert made >= 1 and all(c["ok"] for c in res.topology_check.values()), res.topology_check
    assert res.system.meta["crosslink"]["byproducts_removed"] == {"CC1COB(c2ccccc2)O1": made}
    assert "b3" in set(res.system.atoms["gaff_type"])


def test_a_set_accepted_with_failed_checks_says_so_wherever_it_types(tmp_path):
    from molforge.core.ff import boronfit as bf
    from molforge.core.project import Project
    proj = Project.create(tmp_path / "p", git=False)
    d = proj.path("results", "fit-ring")
    d.mkdir(parents=True)
    (d / "boron_set.json").write_text(json.dumps(bo.set_to_dict(_test_set())))
    (d / "boron_report.json").write_text(json.dumps({
        "passed": False,
        "ring_check": {"passed": False, "geometry": [], "modes": [{"qm": 60.0, "mm": 74.0, "ok": False}]},
        "passes": [{"bonded": {"converged": False, "worst": 0.017, "capped": ["os-b3-os"]},
                    "phb": {"rmse": 0.06}, "bo": {"rmse": 1.01}}]}))
    out = bf.accept(proj, "fit-ring")
    s = bo.set_from_dict(json.loads(out.read_text()))
    v = s.validation
    assert v["passed"] is False and v["rmse_kcal_mol"] == {"phb": 0.06, "bo": 1.01}
    assert any("60->74" in f for f in v["failed"]) and any("os-b3-os" in f for f in v["failed"])
    assert "checks failed" in s.notes[-1]



def test_molforge_ships_the_accepted_boron_set_with_its_failed_checks_stated(tmp_path):
    """The set accepted 2026-12-24 (ADR-0053; accepted QM fits ship built in) types an aryl dioxaborolane in any
    project, and the typing says the set's ring check failed."""
    s = from_smiles("CC1COB(c2ccccc2)O1", "ring")
    r = wf.parametrize(s, "gasteiger", version="gaff2", workdir=tmp_path)
    assert r.ok, [str(i) for i in r.issues if i.severity == "error"]
    assert any("checks failed" in i.message and "ring modes" in i.message for i in r.issues)
    assert s.meta["forcefield"]["boron"]["validation"]["passed"] is False


def test_one_reaction_from_several_exchanges_gets_distinct_template_names():
    """ADR-0053's metathesis is three exchanges (crosslink-pendant, crosslink-crosslink, pendant-pendant) of one
    reaction: their templates need distinct names (LAMMPS molecule IDs) and keep the reaction as base name."""
    from dataclasses import dataclass

    from molforge.core.react.reaction import base_name
    from molforge.core.react.recipes import _unique_names

    @dataclass(frozen=True)
    class R:
        name: str

    @dataclass(frozen=True)
    class T:
        rdef: R

    names = [t.rdef.name for t in _unique_names(
        [T(R("m")), T(R("m~2")), T(R("m")), T(R("m")), T(R("other"))])]
    assert names == ["m", "m~2", "m~3", "m~4", "other"]
    assert {base_name(n) for n in names} == {"m", "other"}


def test_a_prebuilt_network_records_its_builder_for_exchange_and_replicas():
    from molforge.core.react import dioxaborolane as dx
    from molforge.core.react import recipes as rc
    b = dx.builder_record(8, 153, 0.25, 16, "resp", 1.0, 7, 1234)
    assert b["name"] == "dioxaborolane" and b["chains"] == 8 and b["crosslinkers"] == 16

    class P:
        recipe = rc.dioxaborolane_metathesis()
        charge_method, charge_depth, fits = "resp", 3, []

    spec = rc.prebuilt_spec(P, {"counts": {"x": 1}, "density": 1.0, "settings": {"T": 500}, "builder": b})
    assert spec["prebuilt"] is True and spec["builder"] == b and spec["settings"] == {"T": 500}
    assert spec["recipe"]["exchanges"]
