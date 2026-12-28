"""Coarse-graining (ADR-0054): mappings, bead centres, distributions, IBI tables."""
from __future__ import annotations

import subprocess

import numpy as np
import pytest

from molforge.core.cg import distributions as D
from molforge.core.cg import ibi
from molforge.core.cg.mapping import BUILT_IN, Mapping, Rule, bead_positions, map_atoms


def _chain(units: int, unit_elems, unit_bonds, link):
    """A linear chain from repeating an atom list with intra-unit bonds and a link (a, b): atom a of unit k to
    atom b of unit k+1."""
    el, bonds = [], []
    n = len(unit_elems)
    for k in range(units):
        el += unit_elems
        bonds += [(i + k * n, j + k * n) for i, j in unit_bonds]
        if k:
            bonds.append((link[0] + (k - 1) * n, link[1] + k * n))
    return np.array(el), np.array(bonds)


def _isoprene_chain(units):
    # -CH2-C(CH3)=CH-CH2- : C0 C1 C2(methyl) C3 C4, then H: 2 on C0, 3 on C2, 1 on C3, 2 on C4
    el = [6, 6, 6, 6, 6] + [1] * 8
    b = [(0, 1), (1, 2), (1, 3), (3, 4), (0, 5), (0, 6), (2, 7), (2, 8), (2, 9), (3, 10), (4, 11), (4, 12)]
    return _chain(units, el, b, (4, 0))


def test_isoprene_mapping_puts_every_atom_in_one_bead_per_unit():
    el, bonds = _isoprene_chain(6)
    b = map_atoms(BUILT_IN["polyisoprene-1"], el, bonds)
    # the end units have one H fewer on their free end in a real chain; here they're all full units
    assert b.n == 6
    assert b.counts == {"I": 6}
    assert (b.bead_of >= 0).all()
    assert len(b.bonds) == 5
    assert all(len(a) == 13 for a in b.atoms)


def test_one_rule_can_make_two_beads_of_the_same_type():
    # ethane C-C with 3 H each: one rule, two beads of type "M"
    el = np.array([6, 6, 1, 1, 1, 1, 1, 1])
    bonds = np.array([(0, 1), (0, 2), (0, 3), (0, 4), (1, 5), (1, 6), (1, 7)])
    m = Mapping("ethane-2", [Rule("[#6H3]~[#6H3]", [("M", [0]), ("M", [1])])])
    b = map_atoms(m, el, bonds)
    assert b.types == ["M", "M"]
    assert len(b.bonds) == 1
    assert sorted(len(a) for a in b.atoms) == [4, 4]


def test_atoms_no_rule_covers_join_a_bonded_bead():
    el, bonds = _isoprene_chain(3)
    # cap: an extra CH3 on the first unit's C0 (which then has 2 H + the cap: still matches [#6;H2,H3])
    n = len(el)
    el = np.concatenate([el, [6, 1, 1, 1]])
    bonds = np.concatenate([bonds, [(0, n), (n, n + 1), (n, n + 2), (n, n + 3)]])
    b = map_atoms(BUILT_IN["polyisoprene-1"], el, bonds)
    assert b.n == 3 and b.leftovers == 1
    assert len(b.atoms[b.bead_of[n]]) == 17


def test_bead_centres_by_minimum_image_match_unwrapped():
    rng = np.random.default_rng(1)
    el, bonds = _isoprene_chain(4)
    b = map_atoms(BUILT_IN["polyisoprene-1"], el, bonds)
    L = np.array([10.0, 10.0, 10.0])
    x = np.cumsum(rng.normal(0, 0.3, (len(el), 3)), axis=0) + 9.5      # crosses the box edge; beads < L/2
    m = np.where(el == 1, 1.008, 12.011)
    ref = bead_positions(b, x, m)
    got = bead_positions(b, np.mod(x, L), m, box=L)
    d = got - ref
    d -= L * np.round(d / L)
    assert np.abs(d).max() < 1e-9


def test_ideal_gas_rdf_is_one():
    rng = np.random.default_rng(3)
    el = np.array([6] * 4000)
    beads = map_atoms(Mapping("atom", [Rule("[#6]", {"A": [0]})]), el, np.zeros((0, 2), int))
    topo = D.topology(beads)
    acc = D.Accumulator(beads, topo, D.Grids(rdf=(0.0, 8.0, 0.2)))
    L = np.array([40.0, 40.0, 40.0])
    for _ in range(5):
        acc.add(rng.uniform(0, 40, (4000, 3)), L)
    r, g = acc.result().rdf["A-A"]
    assert abs(g[r > 2].mean() - 1) < 0.02


def test_boltzmann_inversion_of_a_gaussian_bond_is_harmonic():
    kT = ibi.KB * 300
    x = np.arange(0.01, 12, 0.02)
    k, r0 = 50.0, 3.0
    p = x ** 2 * np.exp(-k * (x - r0) ** 2 / kT)
    p /= p.sum() * 0.02
    v = ibi.invert_bond(x, p, kT, width=0)
    m = np.abs(x - r0) < 0.15
    fit = np.polyfit(x[m], v[m], 2)
    assert fit[0] == pytest.approx(k, rel=0.02)
    assert -fit[1] / (2 * fit[0]) == pytest.approx(r0, abs=0.005)
    assert v[0] > v[m].max() and v[-1] > v[m].max()            # confined outside the sampled range


def test_pair_potential_is_zero_at_the_cutoff_and_repulsive_inside():
    kT = ibi.KB * 450
    r = np.arange(0.025, 15, 0.05)
    g = np.where(r < 4, 0, 1 + 0.3 * np.exp(-((r - 5) ** 2)))
    v = ibi.pmf_pair(r, g, kT, 15.0)
    assert abs(v[-1]) < 1e-9
    assert v[0] > v[r > 4].max() + 5 * kT
    assert np.all(np.diff(v[r < 3.5]) < 0)


def test_dihedral_cap_is_smooth():
    kT = ibi.KB * 450
    x = np.arange(-179, 180, 2.0)
    p = np.exp(-((x - 60) / 20) ** 2) + 1e-12
    v = ibi.invert_dihedral(x, p, kT)
    assert v.max() < 8 * kT
    f = ibi.force(x, v, periodic=True)
    assert np.abs(np.diff(f)).max() < 0.2


def _lmp():
    from molforge.core import tools
    t = tools.lammps()
    if not t.ok:
        pytest.skip("no LAMMPS")
    return t.path


def _single(tmp_path, kind, style, coeff, n_atoms, coords, topo_lines):
    data = ["t", "", f"{n_atoms} atoms", f"{n_atoms - 1} bonds", f"{1 if kind == 'angle' else 0} angles",
            f"{1 if kind == 'dihedral' else 0} dihedrals", "1 atom types", "1 bond types",
            "1 angle types", "1 dihedral types", "", "-20 20 xlo xhi", "-20 20 ylo yhi", "-20 20 zlo zhi", "",
            "Masses", "", "1 10", "", "Atoms # molecular", ""]
    data += [f"{i + 1} 1 1 {x} {y} {z}" for i, (x, y, z) in enumerate(coords)]
    data += ["", "Bonds", ""] + [f"{i + 1} 1 {i + 1} {i + 2}" for i in range(n_atoms - 1)]
    data += topo_lines
    (tmp_path / "data").write_text("\n".join(data) + "\n")
    other = {"angle": "dihedral_style zero\n", "dihedral": "angle_style zero\n"}[kind]
    (tmp_path / "in").write_text(f"""units real
atom_style molecular
pair_style zero 5
bond_style zero
{kind}_style {style}
{other}read_data data
pair_coeff * *
bond_coeff 1
{coeff}
{"angle_coeff *" if kind == "dihedral" else "dihedral_coeff *"}
special_bonds lj 0 0 1
thermo_style custom step pe
dump d all custom 1 f id fx fy fz
dump_modify d format float %.10g
run 0
""")
    subprocess.run([str(_lmp()), "-in", "in", "-log", "log", "-screen", "none"], cwd=tmp_path, check=True,
                   timeout=60)
    rows = [ln.split() for ln in (tmp_path / "f").read_text().splitlines()[-n_atoms:]]
    return np.array([[float(v) for v in r[1:]] for r in rows])


@pytest.mark.slow
def test_angle_and_dihedral_table_forces_match_lammps_analytic_styles(tmp_path):
    # angle: E = K (θ − θ0)² in radians, as angle_style harmonic, written per degree
    K, t0 = 20.0, 110.0
    x = np.linspace(0, 180, 181)
    ibi.write_table(tmp_path / "a.table", {"A": (x, K * np.radians(x - t0) ** 2)}, "angle")
    coords = [(1.5, 0, 0), (0, 0, 0), (-0.3, 1.4, 0.2)]
    ang = ["", "Angles", "", "1 1 1 2 3"]
    (tmp_path / "h").mkdir()
    (tmp_path / "t").mkdir()
    ibi.write_table(tmp_path / "t" / "a.table", {"A": (x, K * np.radians(x - t0) ** 2)}, "angle")
    fh = _single(tmp_path / "h", "angle", "harmonic", f"angle_coeff 1 {K} {t0}", 3, coords, ang)
    ft = _single(tmp_path / "t", "angle", "table linear 181", "angle_coeff 1 a.table A", 3, coords, ang)
    assert np.allclose(fh, ft, rtol=2e-3, atol=2e-3)
    # dihedral: E = K [1 + cos(2φ − 180°)], as dihedral_style charmm, on the distributions' grid
    xd = np.arange(-179, 180, 2.0)
    e = 1.3 * (1 + np.cos(np.radians(2 * xd - 180)))
    coords = [(1.5, 0.3, 0), (0, 0, 0), (-0.3, 1.4, 0.2), (0.5, 2.2, 1.3)]
    dih = ["", "Dihedrals", "", "1 1 1 2 3 4"]
    (tmp_path / "dc").mkdir()
    (tmp_path / "dt").mkdir()
    ibi.write_table(tmp_path / "dt" / "d.table", {"D": (xd, e)}, "dihedral")
    fc = _single(tmp_path / "dc", "dihedral", "charmm", "dihedral_coeff 1 1.3 2 180 0.0", 4, coords, dih)
    fd = _single(tmp_path / "dt", "dihedral", "table linear 180", "dihedral_coeff 1 d.table D", 4, coords, dih)
    assert np.allclose(fc, fd, rtol=1e-2, atol=1e-2)


def test_pressure_response_and_best_iteration():
    from molforge.core.cg import ibi as ib
    s = ib.Settings(pressure_from=4, tol_rdf=0.02, p_target_atm=1.0)
    hist = [{"iteration": 17, "pressure_atm": 113.0, "pressure_ramp": -0.02, "rdf_rms": {"A-A": 0.009}},
            {"iteration": 18, "pressure_atm": -194.0, "pressure_ramp": 0.035, "rdf_rms": {"A-A": 0.013}},
            {"iteration": 19, "pressure_atm": 360.0, "pressure_ramp": 0.0, "rdf_rms": {"A-A": 0.03}}]
    k = ib.pressure_response(hist, s)
    assert 15000 < k < 16000                       # (−194−113)/−0.02 and (360+194)/0.035
    assert ib.best_iteration(hist, s) == 17        # within tol_rdf and nearest 1 atm (19 fails the RDF)
    assert ib.pressure_response(hist[:1], s) is None
    # a sparse pair that never reaches tol_rdf doesn't decide: the iteration nearest 1 atm with every RDF within
    # 1.5x its best is kept, not iteration 4 (best RDFs, but 2,177 atm)
    sparse = [{"iteration": 4, "pressure_atm": 2177.0, "rdf_rms": {"A-A": 0.020, "X-X": 0.34}},
              {"iteration": 20, "pressure_atm": 15.0, "rdf_rms": {"A-A": 0.026, "X-X": 0.45}},
              {"iteration": 21, "pressure_atm": 3.0, "rdf_rms": {"A-A": 0.024, "X-X": 0.70}}]
    assert ib.best_iteration(sparse, s) == 20
    # a response measured the wrong way round (the pair update swamped the ramp) is ignored
    bad = [{"iteration": 1, "pressure_atm": 0.0, "pressure_ramp": 0.01, "rdf_rms": {}},
           {"iteration": 2, "pressure_atm": -50.0, "pressure_ramp": 0.0, "rdf_rms": {}}]
    assert ib.pressure_response(bad, s) is None


def test_transfer_names_the_terms_a_model_lacks():
    """A model fitted on one system run on another (cg-check --potentials) must cover every bead pair, bond and
    angle the second system uses; what it lacks is named instead of failing inside LAMMPS."""
    from types import SimpleNamespace

    from molforge.core.cg import ibi
    from molforge.core.cg.workflow import missing_terms
    g = (np.array([1.0, 2.0]), np.array([0.0, 0.0]))
    st = ibi.State(pair={"A-A": g, "A-B": g, "B-B": g}, bond={"A-B": g}, angle={"A-B-A": g})
    beads = SimpleNamespace(type_names=lambda: ["A", "B", "A", "C"])
    topo = SimpleNamespace(bond_keys=["A-B", "A-C"], angle_keys=["A-B-A"], dihedral_keys=["A-B-A-C"])
    gaps = missing_terms(st, beads, topo)
    assert gaps == ["pair A-C", "pair B-C", "pair C-C", "bond A-C"]
    beads2 = SimpleNamespace(type_names=lambda: ["B", "A"])
    assert missing_terms(st, beads2, SimpleNamespace(bond_keys=["A-B"], angle_keys=[], dihedral_keys=[])) == []


def test_fixed_density_ramp_follows_s0_not_the_pressure():
    """A fixed-density fit sizes the long-range ramp from S_NN (a repulsive tail lowers it), never from the
    pressure; the ordinary fit never touches S_NN."""
    from molforge.core.cg import distributions as D
    from molforge.core.cg import ibi as ib
    hist = [{"iteration": 6, "s0": 0.26, "kappa_ramp": 0.02}, {"iteration": 7, "s0": 0.25, "kappa_ramp": 0.02},
            {"iteration": 8, "s0": 0.24}, {"iteration": 9, "s0": 0.30, "kappa_ramp": 0.01},
            {"iteration": 10, "s0": 0.31}]                                   # rose with A: ignored
    assert ib.kappa_response(hist) == pytest.approx(-0.5)
    r = np.linspace(0.5, 12.0, 231)
    g = (r, np.ones_like(r))
    tgt = D.Dist(rdf={"A-A": g}, volume=1000.0)
    st = ib.State(pair={"A-A": (r, np.zeros_like(r))})
    s = ib.Settings(T=300.0, rc=12.0, pressure_from=0, fixed_density=True, s0_target=0.1)
    info = ib.update(st, tgt, tgt, s, pressure=5000.0, it=3, s0=0.3, k_response=-0.5)
    assert info["pressure_ramp"] == 0.0 and info["kappa_ramp"] > 0                       # S0 too high: repulsive
    assert info["kappa_ramp"] == pytest.approx(min(0.7 * 0.2 / 0.5, 0.1 * ib.KB * 300.0))
    s2 = ib.Settings(T=300.0, rc=12.0, pressure_from=0, s0_target=0.1)
    st2 = ib.State(pair={"A-A": (r, np.zeros_like(r))})
    info2 = ib.update(st2, tgt, tgt, s2, pressure=500.0, it=3, s0=0.3)
    assert "kappa_ramp" not in info2 and info2["pressure_ramp"] < 0


def test_best_iteration_of_a_fixed_density_fit_is_nearest_the_s0_target():
    from molforge.core.cg import ibi as ib
    s = ib.Settings(pressure_from=4, tol_rdf=0.02, fixed_density=True, s0_target=0.10, tol_s0=0.15)
    hist = [{"iteration": 10, "pressure_atm": 2.0, "rdf_rms": {"A-A": 0.012}, "s0": 0.25},
            {"iteration": 11, "pressure_atm": 900.0, "rdf_rms": {"A-A": 0.014}, "s0": 0.11},
            {"iteration": 12, "pressure_atm": 950.0, "rdf_rms": {"A-A": 0.013}, "s0": 0.105}]
    assert ib.best_iteration(hist, s) == 12
    # iterations inherited from the pressure fit (no S_NN, better RDFs) don't count
    inherited = [{"iteration": 8, "pressure_atm": 1.0, "rdf_rms": {"A-A": 0.005}}]
    late = [{"iteration": 13, "pressure_atm": 9000.0, "rdf_rms": {"A-A": 0.03}, "s0": 0.16},
            {"iteration": 14, "pressure_atm": 9500.0, "rdf_rms": {"A-A": 0.035}, "s0": 0.15}]
    assert ib.best_iteration(inherited + late, s) == 14


def test_npt_is_refused_for_a_fixed_density_model(tmp_path):
    import json

    from molforge.core.cg import workflow as wf
    (tmp_path / "model.json").write_text(json.dumps({"ensemble": "fixed density"}))
    with pytest.raises(wf.CGError):
        wf.refuse_npt(tmp_path)
    other = tmp_path / "p"
    other.mkdir()
    wf.refuse_npt(other)                                     # no record: a constant-pressure model
    assert wf.ensemble_of(other) == "constant pressure"


def test_threads_follow_the_system_size(tmp_path):
    from molforge.core.cg import ibi as ib
    d = tmp_path / "cg.data"
    for n, cores, want in ((120, 5, 1), (600, 4, 1), (2000, 4, 4), (2000, 2, 2), (40000, 6, 6)):
        d.write_text(f"LAMMPS data\n\n{n} atoms\n3 atom types\n")
        assert ib.threads_for(d, cores) == want
    assert ib.threads_for(tmp_path / "none.data", 3) == 3


def test_full_speed_is_harmless():
    """Turning off Windows power throttling for a child: True for a live process on Windows, False (no error) for
    no process or elsewhere."""
    import os
    import subprocess
    import sys

    from molforge.core import tools
    assert tools.full_speed(0) is False
    p = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(2)"])
    try:
        assert tools.full_speed(p.pid) is (os.name == "nt")
    finally:
        p.kill()
        p.wait()
