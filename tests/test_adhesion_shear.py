"""Interfaces (ADR-0030): AMBER-IFF silica in a GAFF2 box, the interface box's non-bonded settings, a network cured
against a surface, the adhesion and sliding stages, both analyses on synthetic output with a known answer, the
noise pilot's interface columns, and both protocols through LAMMPS on a small Lennard-Jones sandwich."""
from __future__ import annotations

import numpy as np
import pytest

from molforge.core import properties as props
from molforge.core.ff import nonbonded as nb
from molforge.core.ff import plugins
from molforge.core.ff.plugins import amber_iff as ai
from molforge.core.model.system import Cell, System
from molforge.core.protocol.properties import Adhesion, InterfacialShear
from molforge.core.protocol.script import Settings

ATM = 0.101325
PRM = """* a CHARMM file with only silica
BONDS
SC4   OC23  285.0000    1.6800
SC4   OC24  285.0000    1.6800
OC24  HOY   495.0000    0.9450
ANGLES
OC23 SC4  OC23  100.000    109.5000
SC4  OC24 HOY    50.000    115.0000
DIHEDRALS
X    SC4  OC23 X         0      0      0.00
IMPROPER
NONBONDED nbxmod  5 atom cdiel shift vatom vdistance vswitch -
cutnb 14.0 ctofnb 12.0 ctonnb 10.0 eps 1.0 e14fac 1.0 wmin 1.5
SC4      0.0       -0.093        2.075  ! Si
OC23     0.0       -0.054        1.735
HOY      0.0       -0.015        0.5425
END
"""


def test_the_charmm_silica_terms_are_read_and_converted(tmp_path):
    (tmp_path / "s.prm").write_text(PRM)
    p = ai.parse_prm(tmp_path / "s.prm")
    assert p["bonds"][("OC23", "SC4")][:2] == (285.0, 1.68) and p["angles"][("HOY", "OC24", "SC4")][:2] == (50.0, 115.0)
    eps, rmin2, _ = p["lj"]["SC4"]
    assert eps == pytest.approx(0.093) and 2 * rmin2 / 2 ** (1 / 6) == pytest.approx(3.6972, abs=1e-4)
    assert p["torsions"][0][4] == 0.0                        # IFF's silica torsions are zero


def test_amber_iff_combines_with_gaff2_and_tip3p_only():
    c = plugins.check_mixture(["gaff2", "amber_iff"])
    assert c.main == "gaff2" and "1.65" in c.citation and "arithmetic" in c.cross
    assert plugins.check_mixture(["amber_iff", "tip3p"]).main == "amber_iff"
    with pytest.raises(plugins.MixingError):
        plugins.check_mixture(["amber_iff", "pcff_iff"])
    s = System("clay")
    s.add_atoms([14], np.zeros((1, 3)), gaff_type=np.array(["SY1"], dtype=object))
    assert "silica only" in ai._verify_silica([("amber_iff", s)])[0]


def _iff_ready():
    p = plugins.get("amber_iff")
    if not p.prm_file().is_file():
        try:
            p.install(accept=True)
        except Exception as e:                                # no IFF archive on this machine
            pytest.skip(f"INTERFACE FF 1.5 archive not available: {e}")
    return p


@pytest.mark.iff
def test_an_iff_silica_model_in_its_amber_form():
    s = _iff_ready().load_model("SILICA/silica_Q3_4_7OH_0pct_ion").system
    bonds = {r.label: r.params for r in s.types["bond"]}
    assert bonds["OC23-SC4"] == (285.0, 1.65) and bonds["HOY-OC24"] == (495.0, 0.945)    # the SI's AMBER r0
    assert len(s.topology["dihedrals"]["atoms"]) == 0 and s.meta["forcefield"]["plugin"] == "amber_iff"
    assert s.meta["silanols"]["silanols"] == 112 and s.meta["silanols"]["per_nm2"] == pytest.approx(4.82, abs=0.01)
    assert s.meta["nonbonded"]["cutoff"] == 12.0
    q = np.asarray(s.atoms["charge"])
    assert abs(q.sum()) < 1e-6 and set(np.round(q, 3)) == {1.1, -0.55, -0.675, 0.4}


def test_an_interface_box_is_not_bulk_and_takes_its_recorded_cutoff():
    s = System("sandwich")
    rng = np.random.default_rng(1)
    s.add_atoms([18] * 400, rng.uniform(0, 20, (400, 3)))      # dense everywhere: the profile test says bulk
    s.cell = Cell.orthorhombic(20.0, 20.0, 20.0)
    s.meta["styles"] = {}
    assert nb.choose(s).mode == "tail" and nb.choose(s).lines["pair_style"] == "lj/cut/coul/long 10.0"
    s.meta["interface"] = {"slab_atoms": 100}
    c = nb.choose(s)
    assert c.geometry.kind == "interface" and c.mode == "cut" and "tail" not in c.lines["pair_modify"]
    s.meta["nonbonded"] = dict(ai.NONBONDED)
    c = nb.choose(s)
    assert c.lines["pair_style"] == "lj/cut/coul/long 12.0" and c.lines["kspace_style"] == "pppm 1.0e-5"


@pytest.mark.iff
@pytest.mark.amber
@pytest.mark.packmol
def test_a_network_cured_against_silica_keeps_the_surface_untouched(tmp_path):
    from molforge.core.react import recipes
    from molforge.core.react.network import NotClosed
    _iff_ready()
    recipe = recipes.epoxy_amine("NCCCCCCN", "C1OC1COCCOCC1CO1", "CCCCN", "COCC1CO1")
    prep = recipes.prepare(recipe, "gasteiger", tmp_path / "w", cache=tmp_path / "cache")
    surf = {"forcefield": "amber_iff", "model": "SILICA/silica_Q3_4_7OH_0pct_ion", "gap": 2.5}
    box, ff = recipes.surface_box(prep, {"epoxy": 20, "amine": 10}, 1.1, surf, workdir=tmp_path / "pack")
    n = box.meta["interface"]["slab_atoms"]
    assert n == 2184 and ff.surface.n_atoms == n
    labels = [r.label for r in box.types["atom"]]
    assert labels[:len(prep.ff.types["atom"])] == prep.ff.types["atom"].labels()     # the network's numbers stay
    assert labels[-4:] == ["SC4", "OC23", "OC24", "HOY"]
    t = np.asarray(box.atoms["gaff_type"]).astype(str)
    assert set(t[:n]) == {"SC4", "OC23", "OC24", "HOY"} and not set(t[n:]) & {"SC4", "OC23"}
    db = box.topology["dihedrals"]["atoms"]
    assert not (db < n).any()                                   # no silica torsions; the resin's are all there
    assert box.meta["surface"]["silanols"]["per_nm2"] == pytest.approx(4.82, abs=0.01)
    bad = box.copy()
    bad.add_bonds([(0, n + 1)])                                 # a bond to the surface: it does not react
    with pytest.raises(NotClosed, match="does not react"):
        ff.retype(bad)



def test_a_replica_of_a_surface_network_is_cured_against_the_same_surface(tmp_path, monkeypatch):
    """2026-12-03, three replicas of the §13.16 IFSS: Build Here cured a surface network's replicas as bulk networks
    (no silica), and its cure bundle did the same. A replica is now cured against the same surface with its own seeds,
    here or (since 2026-12-09, the cellulose example) as a cure bundle that packs against the surface, equilibrates z
    only and comes back with the surface's types."""
    from pathlib import Path

    from molforge.core.project import Project
    from molforge.core.protocol import networks as nets
    from molforge.core.react import crosslink as cl
    from molforge.core.react import recipes
    _iff_ready()
    proj = Project.create(tmp_path / "p")
    recipe = recipes.epoxy_amine("NCCCCCCN", "C1OC1COCCOCC1CO1", "CCCCN", "COCC1CO1")
    prep = recipes.prepare(recipe, "gasteiger", tmp_path / "w", cache=proj.path("structures", "react_models"))
    surf = {"forcefield": "amber_iff", "model": "SILICA/silica_Q3_4_7OH_0pct_ion", "gap": 2.5}
    spec = recipes.rebuild_spec(prep, {"epoxy": 20, "amine": 10}, 1.1, 1234, cl.CureSettings(seed=7), None)
    spec["surface"] = surf
    seen = {}

    def fake_cure(p, counts, density, workdir, surface, settings=None, pack_seed=1234, log=None, bond_react=None):
        seen.update(surface=surface, pack=pack_seed, seed=settings.seed)
        box, _ff = recipes.surface_box(p, counts, density, surface, pack_seed, Path(workdir) / "pack")
        box.meta["crosslink"] = {"conversion": 0.0}
        return box, cl.CureResult(system=box, conversion=0.0)
    monkeypatch.setattr(recipes, "surface_cure", fake_cure)
    e = nets.build_here(proj, spec, 2, "data.network", "network.params", None)
    assert seen == {"surface": surf, "pack": 1235, "seed": 8}
    assert "cured here against silica_Q3_4_7OH_0pct_ion (packing seed 1235, cure seed 8)" in e["source"]
    params = (proj.path("system", "networks", "net2") / "network.params").read_text(encoding="utf-8")
    assert "SC4" in params and "HOY" in params                    # the silica's types are in the replica's set
    # the cure bundle: packed against the same surface, z-only NPT first, the surface recorded for the import
    import json

    from molforge.core.io.cjson import read_cjson
    from molforge.core.react import bondreact as br
    from molforge.core.remote import bundle as rb
    from molforge.core.remote.scheduler import Resources
    from tests.test_bundle import _profile
    res = Resources(nodes=1, ntasks=8, walltime_min=240, account="hpc_test_2026")
    b = nets.export_cure(proj, spec, 3, _profile(), res, "data.network", "network.params")
    keep = proj.path("system", "cure_jobs", b.job.id)
    meta = json.loads((keep / "recipe.json").read_text(encoding="utf-8"))
    assert meta["surface"] == surf and meta["rebuild"]["surface"] == surf and meta["settings"]["equil_z_npt"]
    box = read_cjson(keep / "box.cjson")
    assert box.meta["surface"]["name"] == "silica_Q3_4_7OH_0pct_ion" and "SC4" in set(box.atoms["gaff_type"])
    assert "z 1.0 1.0 1000.0" in (b.folder / "in.protocol").read_text(encoding="utf-8")
    assert json.loads((keep / "replica_network.json").read_text(encoding="utf-8"))["pack_seed"] == 1236
    # back from the cluster: stored as replica 3's network with the surface's types (the cure's output faked)
    out = proj.path("results", b.job.id)
    out.mkdir(parents=True)
    (out / "log.lammps").write_text("LAMMPS (29 Aug 2024)\n", encoding="utf-8")
    monkeypatch.setattr(rb, "import_results", lambda *a, **k: {"status": "completed"})
    monkeypatch.setattr(br, "read_cure", lambda bx, *a, **k: cl.CureResult(system=bx, conversion=0.0))
    got = nets.import_cure(proj, b.job.id)
    assert got["replica_network"] == 3
    net3 = nets.network_system(proj, 3)
    assert net3.meta["surface"]["name"] == "silica_Q3_4_7OH_0pct_ion" and net3.meta["crosslink"]["against_surface"]
    params = (proj.path("system", "networks", "net3") / "network.params").read_text(encoding="utf-8")
    assert "SC4" in params and "HOY" in params


def _ctx(n=32, kspace=True):
    return {"interface": {"slab_atoms": n, "area_A2": 256.0}, "kspace": kspace}


def test_the_interface_stages_and_their_guards():
    st = Settings(styles=["units           real", "atom_style      full"], data_file="d", params_file="p")
    with pytest.raises(KeyError, match="surface"):
        Adhesion().jobs(st, {})
    (a,) = Adhesion().jobs(st, _ctx(), pull=1)
    txt = a.script()
    assert "group           s2_surf id 1:32" in txt and "group/group s2_mat kspace yes" in txt
    assert "change_box      all z scale" in txt and "x scale" not in txt          # z only: the crystal's cell kept
    assert "fix             s3_int all nvt" in txt and "deform 1 z erate" in txt     # the pull: in-plane cell fixed
    (sh,) = InterfacialShear().jobs(st, _ctx(kspace=False), v=10.0)
    txt = sh.script()
    assert "addforce v_s2_fm" in txt and "addforce v_s2_fs" in txt and "temp/partial 0 1 1" in txt
    assert "z ${s2_P_normal}" in txt and "slide_x.dat" in txt
    assert sh.ns["md"] == pytest.approx(0.05 + 0.3 + 20 / (10 * 0.01) / 1000)


def _adhesion_folder(path, W=150.0, area=1000.0, n=600, pull=False):
    path.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(2)
    u = -W * 2 * area / ai_conv() + rng.normal(0, 5.0, n)
    np.savetxt(path / "adhesion_interaction.dat", np.column_stack([np.arange(1, n + 1) * 1000, u, np.zeros(n),
                                                                   np.full(n, area)]))
    (path / "in.protocol").write_text("group           s2_surf id 1:32\n")


def ai_conv():
    from molforge.core.properties.feasibility import KCAL_PER_A2_TO_MJ_M2
    return KCAL_PER_A2_TO_MJ_M2


def test_the_work_of_adhesion_comes_back_with_its_label(tmp_path):
    m = props.module("adhesion")
    rs = []
    for k in range(3):
        _adhesion_folder(tmp_path / f"r{k}", W=150.0 + k)
        rs.append(m.analyse(tmp_path / f"r{k}", {"id": "adhesion", "job": "adhesion", "settings": {}}))
    assert rs[0]["W_mJ_m2"][0] == pytest.approx(150.0, abs=0.5) and rs[0]["window_ps"] == pytest.approx(499, abs=1)
    g = m.summary(None, rs)
    assert g["W_mJ_m2"][0] == pytest.approx(151.0, abs=0.5)
    text = "\n".join(m.report(g))
    assert "not the thermodynamic work of adhesion" in text and "potential-energy interaction" in g["labels"]["what"]


def _slab_and_matrix(shift_surface=0.0, shift_near=0.0):
    """32 'silica' atoms in a layer at z 0-4 Å, 64 'matrix' atoms above; the matrix near the face shifted along x."""
    s = System("sandwich")
    xy = np.array([(x, y) for x in np.arange(0, 16, 4.0) for y in np.arange(0, 16, 4.0)])
    pos = [np.column_stack([xy, np.full(len(xy), z)]) for z in (1.0, 3.0)]
    pos += [np.column_stack([xy, np.full(len(xy), z)]) for z in (6.0, 9.0, 12.0, 15.0)]
    p = np.vstack(pos)
    p[:32, 0] += shift_surface
    p[32:48, 0] += shift_near                                  # the layers next to the faces: z 6, and z 15
    p[80:96, 0] += shift_near                                  # (3 Å below the bottom face, through z = 0)
    s.add_atoms([14] * 32 + [6] * 64, p)
    s.cell = Cell.orthorhombic(16.0, 16.0, 18.0)
    return s


def _shear_folder(path, tau_peak=40.0, shift_near=0.0):
    from molforge.core.io.lammps_data import write_data
    path.mkdir(parents=True, exist_ok=True)
    area = 16.0 * 16.0
    from molforge.core.properties.feasibility import KCAL_PER_A3_TO_MPA
    d = np.linspace(0, 20, 2000)
    tau = np.where(d < 3, tau_peak * d / 3, tau_peak - 25 * np.minimum(d - 3, 1.0))        # rise, drop, plateau 15
    F = tau * 2 * area / KCAL_PER_A3_TO_MPA
    np.savetxt(path / "slide_x.dat", np.column_stack([np.arange(len(d)) * 1000, d, F, np.full(len(d), 1.0),
                                                      np.zeros(len(d)), np.full(len(d), 18.0)]))
    write_data(_slab_and_matrix(), path / "x_start.data")
    write_data(_slab_and_matrix(shift_surface=-10.0, shift_near=shift_near), path / "slide_x.data")
    (path / "in.protocol").write_text("group           s2_surf id 1:32\n")


def test_the_sliding_analysis_finds_the_ifss_and_where_it_slid(tmp_path):
    m = props.module("interfacial_shear")
    run = {**InterfacialShear().values(), "v": 10.0}
    _shear_folder(tmp_path / "face")
    r = m.analyse(tmp_path / "face", {"id": "interfacial_shear", "job": "shear", "settings": run})
    # a sharp peak at 3 Å, averaged over 0.5 Å bins: the bin [2.5, 3) holds the rise, 40 × 2.75 / 3
    assert r["ifss_MPa"] == pytest.approx(40 * 2.75 / 3, abs=0.3) and r["ifss_disp_A"] == pytest.approx(2.75, abs=0.01)
    assert r["sliding_MPa"][0] == pytest.approx(15.0, abs=0.5)
    assert r["location"]["where"] == "at the surface" and r["location"]["fraction"] == pytest.approx(0.0, abs=0.05)
    _shear_folder(tmp_path / "inside", shift_near=-10.0)          # the first matrix layer moved with the silica
    r2 = m.analyse(tmp_path / "inside", {"id": "interfacial_shear", "job": "shear", "settings": run})
    assert r2["location"]["where"] == "inside the matrix"
    g = m.summary(None, [r, r2])
    text = "\n".join(m.report(g))
    assert "inside the matrix in 1: their IFSS is a lower bound" in text
    assert "untreated surface; silane-treated fibres would bind more strongly" in text
    assert g["labels"]["velocity_m_s"] == 10.0 and g["labels"]["spring_kcal_mol_A2"] == 100.0
    assert "normal stress" in text


def test_a_cellulose_surface_is_named_with_its_cell_and_never_counted_as_silica(tmp_path):
    """2026-12-09: the first cellulose results were reported as silica (its hydroxyls counted as SiOH, the silane
    note). The report names the project's surface, and a cellulose slab cut at the crystal's cell says so."""
    import json
    m = props.module("interfacial_shear")
    run = {**InterfacialShear().values(), "v": 10.0}
    _shear_folder(tmp_path / "face")
    r = m.analyse(tmp_path / "face", {"id": "interfacial_shear", "job": "shear", "settings": run})

    class P:
        def path(self, *parts):
            return tmp_path.joinpath("proj", *parts)
    (tmp_path / "proj" / "system").mkdir(parents=True)
    meta = {"surface": {"name": "cellulose_Ib_110", "silanols": None,
                        "cellulose": {"label": "cellulose Iβ (110), dry crystal", "face": "110", "reps": [4, 3, 6],
                                      "lattice_check": {"cell": {"c": [10.5206, 0.0001]}}}}}
    (tmp_path / "proj" / "system" / "system.cjson").write_text(json.dumps(
        {"unitCell": {"cellVectors": [41.52, 0, 0, 0, 35.8, 0, 0, 0, 66.1]}, "molforge": {"meta": meta}}),
        encoding="utf-8")
    g = m.summary(P(), [r])
    text = "\n".join(m.report(g))
    assert "SiOH" not in text and "silane" not in text and "at the cellulose (110) face in 1 of 1" in text
    assert "surface: reported (cellulose Iβ (110), dry crystal)" in text and "-1.34 % along the chains" in text
    assert g["labels"]["surface"] == "cellulose Iβ (110), dry crystal" and "surface_silanols" not in g["labels"]
    a = props.module("adhesion").summary(P(), [{"W_mJ_m2": [170.0, 2.0], "T": 300.0, "drift_mJ_m2": 0.0,
                                                "silanols": None, "atoms": 10}])
    assert "-1.34 % along the chains" in a["labels"]["cell"] and "surface_silanols" not in a["labels"]


def test_the_noise_pilot_of_an_interface_box_gives_the_interface_quantities(tmp_path):
    from molforge.core.properties import feasibility as fz
    from molforge.core.protocol.property_stages import NOISE_COLUMNS
    rng = np.random.default_rng(3)
    n = 1000
    cols = {c: rng.normal(0, 1, n) for c in NOISE_COLUMNS}
    cols["step"] = np.arange(n) * 10.0
    cols["lx"], cols["ly"] = np.full(n, 30.0), np.full(n, 30.0)
    rows = np.column_stack([cols[c] for c in NOISE_COLUMNS] + [rng.normal(-400, 5, n), rng.normal(0, 3, n)])
    np.savetxt(tmp_path / "noise_pilot.dat", rows)
    q = fz.pilot_noise(tmp_path, 3000, 300.0)
    assert q["interaction_per_area"].unit == "mJ/m²" and q["interfacial_shear_stress"].unit == "MPa"
    assert q["interaction_per_area"].sd == pytest.approx(5 / (2 * 900) * ai_conv(), rel=0.1)


@pytest.mark.slow
@pytest.mark.lammps
def test_both_interface_protocols_run_in_lammps_on_a_small_sandwich(tmp_path):
    """64 argon-like atoms: the lower half the 'surface', the upper half the 'matrix' (no k-space)."""
    from molforge.core.protocol import smoke as sm
    lines = ["LAMMPS data (LJ sandwich, test)", "", "64 atoms", "1 atom types", "",
             "0.0 16.0 xlo xhi", "0.0 16.0 ylo yhi", "0.0 16.0 zlo zhi", "", "Masses", "", "1 39.948", "",
             "Atoms # full", ""]
    k = 0
    for m in range(4):
        for i in range(4):
            for j in range(4):
                k += 1
                lines.append(f"{k} {k} 1 0.0 {4 * i + 2.0} {4 * j + 2.0} {4 * m + 2.0}")
    (tmp_path / "ar.data").write_text("\n".join(lines) + "\n")
    (tmp_path / "ar.params").write_text("pair_coeff 1 1 0.238 3.405\n")
    st = Settings(styles=["units           real", "atom_style      full", "pair_style      lj/cut 7.5"],
                  data_file="ar.data", params_file="ar.params")
    files = {"ar.data": tmp_path / "ar.data", "ar.params": tmp_path / "ar.params"}
    ctx = {**_ctx(32, kspace=False), "barostat": "z"}
    for proto, kw in ((Adhesion(), {"pull": 1, "T": 60.0, "T_start": 60.0}),
                      (InterfacialShear(), {"v": 10.0, "T": 60.0, "T_start": 60.0})):
        (j,) = proto.jobs(st, ctx, **kw)
        assert sm.run_smoke(j.name, j.protocol, files, tmp_path / proto.id, threads=2)["passed"], proto.id
    d = np.loadtxt(tmp_path / "interfacial_shear" / "slide_x.dat", ndmin=2)
    assert abs(d[0, 1]) < 0.05 and d[-1, 1] > d[0, 1] - 0.05            # starts at rest; Δx from unwrapped centres


def test_a_graphite_surface_is_named_with_its_in_plane_strain(tmp_path):
    import json

    from molforge.core.properties.interface import surface_of

    class P:
        def path(self, *parts):
            return tmp_path.joinpath("proj", *parts)
    (tmp_path / "proj" / "system").mkdir(parents=True)
    label = "graphite (001), 4 sheets, pristine (untreated surface)"
    meta = {"surface": {"name": "graphite_001_4sheets", "silanols": None,
                        "carbon": {"label": label, "a_A": 2.4595, "check": {"passed": True, "a_A": 2.4373}}}}
    (tmp_path / "proj" / "system" / "system.cjson").write_text(json.dumps({"molforge": {"meta": meta}}),
                                                               encoding="utf-8")
    s = surface_of(P())
    assert s["name"] == label and s["short"] == "graphite (001)" and not s["silica"]
    assert "+0.91 % in-plane" in s["cell"] and "relaxed 2.437 Å" in s["cell"]
    a = props.module("adhesion").summary(P(), [{"W_mJ_m2": [90.0, 2.0], "T": 300.0, "drift_mJ_m2": 0.0,
                                                "silanols": None, "atoms": 10}])
    assert "+0.91 % in-plane" in a["labels"]["cell"] and a["labels"]["surface"] == label


def test_the_ifss_says_how_many_networks_gave_it_and_whether_it_clears_the_noise(tmp_path):
    m = props.module("interfacial_shear")
    run = {**InterfacialShear().values(), "v": 10.0}
    _shear_folder(tmp_path / "face")
    r = m.analyse(tmp_path / "face", {"id": "interfacial_shear", "job": "shear", "settings": run})
    assert r["bin_noise_MPa"] is not None and r["bin_noise_MPa"] < 5            # a clean synthetic slide
    text = "\n".join(m.report(m.summary(None, [r, dict(r)])))
    assert "IFSS above the noise: reported (yes, in every network" in text and "maximum, 2 of" not in text
    # graphite's case: one slide with no first maximum, the others' maxima inside the stress noise
    none = {**r, "ifss_MPa": None, "ifss_disp_A": None}
    weak = [{**r, "ifss_MPa": 4.2, "sliding_MPa": [2.4, 2.5], "bin_noise_MPa": 6.0},
            {**r, "ifss_MPa": 10.3, "sliding_MPa": [0.2, 1.3], "bin_noise_MPa": 7.0}]
    g = m.summary(None, [none, *weak])
    text = "\n".join(m.report(g))
    assert "IFSS (first stress maximum, 2 of 3 networks)" in text
    assert "from 2 of 3 networks: in the others the stress rose to no first maximum" in text
    assert "no static shear strength is resolved above thermal noise: the sliding stress is the result" in text
    old = {k: v for k, v in r.items() if k != "bin_noise_MPa"}                    # analysed before the noise was kept
    assert "IFSS above the noise" not in "\n".join(m.report(m.summary(None, [old, dict(old)])))
