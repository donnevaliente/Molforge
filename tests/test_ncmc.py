"""NCMC bond exchange (ADR-0049): schedules, union topology, pair weights, statistics, and the end-point energy
identities through LAMMPS (the union box with its explicit pair terms has the old topology's energy at the old end
and the new topology's at the new end)."""
import math

import numpy as np
import pytest

from molforge.core import tools
from molforge.core.react import ncmc


def test_schedules_mirror():
    for a in (1.0, 0.4):
        assert ncmc.h_pair(0.0, a) == 1.0 and ncmc.h_pair(1.0, a) == 0.0
    for b in (0.0, 0.3):
        assert ncmc.h_bond(0.0, b) == 1.0 and ncmc.h_bond(1.0, b) == 0.0
        assert ncmc.h_bond(0.5, b) == pytest.approx(0.5)
    assert ncmc.h_bond(0.2, 0.3) == 1.0 and ncmc.h_bond(0.8, 0.3) == 0.0


def test_special_factors():
    assert ncmc.special_factors("amber") == ((0.0, 0.0, 0.5), (0.0, 0.0, 5.0 / 6.0))
    assert ncmc.special_factors("lj/coul 0.0 0.0 0.5") == ((0.0, 0.0, 0.5), (0.0, 0.0, 0.5))
    assert ncmc.special_factors("lj 0 0 0.5 coul 0 0 0.8333") == ((0.0, 0.0, 0.5), (0.0, 0.0, 0.8333))
    assert ncmc.special_factors(None) == ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0))
    with pytest.raises(ncmc.NCMCError):
        ncmc.special_factors("lj/coul 0 0 0.5 angle yes")


def test_scaled_styles():
    assert ncmc.scaled("bond", "harmonic", (300.0, 2.05), 0.25) == [75.0, 2.05]
    assert ncmc.scaled("dihedral", "fourier", (2, 3.0, 2, 0.0, 1.0, 3, 0.0), 0.5) == [2, 1.5, 2, 0.0, 0.5, 3, 0.0]
    assert ncmc.scaled("improper", "cvff", (1.1, -1, 2), 0.0) == [0.0, -1, 2]
    with pytest.raises(ncmc.NCMCError):
        ncmc.scaled("dihedral", "charmm", (1.0, 3, 0, 0.5), 0.5)


def _fluct(n, mu, sd, beta, rng):
    """Attempts whose W satisfies P(W)/P(-W) = exp(beta W) when mu = beta sd^2 / 2 (Gaussian work)."""
    w = rng.normal(mu, sd, n)
    out = []
    for k, x in enumerate(w):
        a = ncmc.Attempt(k, [], 10, 1, 10, 1, x, x, 0.0)
        a.accepted = bool(rng.random() < min(1.0, math.exp(-beta * x)))
        out.append(a)
    return out


def test_balance_stats_detect_bias():
    T = 400.0
    beta = 1.0 / (ncmc.BOLTZ * T)
    rng = np.random.default_rng(3)
    sd = 1.0 / beta
    good = ncmc.balance_stats(_fluct(4000, beta * sd ** 2 / 2, sd, beta, rng), T)
    assert good["jarzynski_pass"] and good["crooks_pass"]
    assert good["jarzynski_lhs"] == pytest.approx(1.0, abs=0.08)
    bad = ncmc.balance_stats(_fluct(4000, beta * sd ** 2 / 2 - 0.8 / beta, sd, beta, rng), T)
    assert not bad["crooks_pass"]


def _dmds_pair():
    from molforge.core import workflow as wf
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.model.system import Cell
    from molforge.core.react import network as nw
    from molforge.core.react import reaction as rx
    m = from_smiles("CSSC", "dmds")
    wf.parametrize(m, "gasteiger")
    t = rx.build_template(rx.DISULFIDE_METATHESIS, [m, m], [m, m])
    ff = nw.build_ff([m])
    return m, t, ff, Cell, nw


@pytest.mark.amber
def test_union_and_pair_weights():
    m, t, ff, Cell, nw = _dmds_pair()
    s = m.copy()
    p = m.positions
    # the second molecule's S-S bond 3.6 A from the first's, parallel, so the template matches
    s.replicate_molecule(m, [p + np.array([0.0, 3.6, 0.0])])
    s.cell = Cell.orthorhombic(30.0, 30.0, 30.0)
    s.positions[:] += 15.0 - s.positions.mean(axis=0)
    ff.retype(s)
    mv = ncmc.moves(s, [t])
    assert mv, "the template should match the two parallel disulfides"
    key, tt, mp = mv[0]
    assert sum(1 for x in mv if x[0] == key) >= 1
    new = ncmc.swapped(s, tt, mp, ff)
    U, sw = ncmc.union(s, new)
    nb_o, nb_n, nb_u = (len(x.topology["bonds"]["atoms"]) for x in (s, new, U))
    assert nb_o == nb_n and nb_u == nb_o + 2                 # two old and two new S-S bonds side by side
    sides = {side for _, _, side in sw}
    assert sides == {"old", "new"}
    lines = ncmc.zero_lines(U, sw)
    assert lines and all(ln.split()[0].endswith("_coeff") for ln in lines)
    nbs = ncmc.nonbonded_settings(U)
    assert nbs["rc"] > 0 and nbs["lj"] == (0.0, 0.0, 0.5)
    centres = sorted({a for pair in key[0] | key[1] for a in pair})
    rows = ncmc.pair_rows(s, new, U, centres, nbs)
    pairs = {(i - 1, j - 1): k for k, (i, j) in enumerate(zip(rows["i"], rows["j"]))}
    (a, b), (c, d) = (sorted(x) for x in key[1])             # formed bonds
    k = pairs[(a, b)]
    assert (rows["fo_lj"][k], rows["fn_lj"][k], rows["fu_lj"][k]) == (1.0, 0.0, 0.0)
    assert rows["changed"][k]
    for (x, y) in (sorted(z) for z in key[0]):               # broken bonds: excluded before, full after
        k = pairs[(x, y)]
        assert (rows["fo_lj"][k], rows["fn_lj"][k], rows["fu_lj"][k]) == (0.0, 1.0, 0.0)


@pytest.mark.amber
def test_the_weighted_proposal_keeps_the_reverse_proposable():
    """2026-12-20: with the hard 4.12 A window the reverse swap was unproposable in 88 % of the gate's attempts. The
    weighted proposal gives the window weight 1 and decays outside it, so a swap whose old partners drifted to
    5 A still has a reverse; the cutoff form lists only the window, all at weight 1."""
    assert ncmc.window_weight(3.0, 2.5, 4.12, 1.0) == 1.0
    assert ncmc.window_weight(5.12, 2.5, 4.12, 1.0) == pytest.approx(math.exp(-1.0))
    assert ncmc.window_weight(1.5, 2.5, 4.12, 1.0) == pytest.approx(math.exp(-1.0))
    m, t, ff, Cell, nw = _dmds_pair()

    def box(sep):
        s = m.copy()
        s.replicate_molecule(m, [m.positions + np.array([0.0, sep, 0.0])])
        s.cell = Cell.orthorhombic(30.0, 30.0, 30.0)
        s.positions[:] += 15.0 - s.positions.mean(axis=0)
        ff.retype(s)
        return s
    near, far = box(3.6), box(5.5)
    ns = ncmc.NCMCSettings()
    w_near = ncmc.proposal(near, [t], ns)
    hard = {(k, tuple(sorted(mp.items()))) for k, _, mp in ncmc.moves(near, [t])}
    assert hard
    for k, _, mp, w in w_near:                               # the window's sites at weight 1, the rest below
        assert (w == 1.0) == ((k, tuple(sorted(mp.items()))) in hard), w
    assert ncmc.moves(far, [t]) == []                        # the hard window lists nothing at 5.5 A ...
    w_far = ncmc.proposal(far, [t], ns)
    assert w_far and all(0.0 < w < 1.0 for *_, w in w_far)   # ... the weighted one still proposes, weighted down
    assert ncmc.proposal(far, [t], ncmc.NCMCSettings(proposal="cutoff")) == []
    with pytest.raises(ncmc.NCMCError):
        ncmc.NCMCSettings(proposal="x").check()


def test_balance_stats_use_the_proposal_probabilities():
    """A weighted attempt carries q_fwd and q_rev; W' = dE - kT ln(q_rev / q_fwd)."""
    T = 400.0
    kT = ncmc.BOLTZ * T
    a = ncmc.Attempt(0, [], 3, 1, 3, 1, 1.0, 1.0, 0.0, q_fwd=0.5, q_rev=0.25)
    st = ncmc.balance_stats([a], T)
    assert st["jarzynski_lhs"] == pytest.approx(math.exp(-(1.0 - kT * math.log(0.5)) / kT))
    b = ncmc.Attempt(0, [], 3, 1, 3, 1, 1.0, 1.0, 0.0, q_fwd=0.5, q_rev=0.0)
    assert ncmc.balance_stats([b], T)["reverse_valid"] == 0.0


@pytest.mark.skipif(tools.lammps_python_dir() is None, reason="LAMMPS Python module not installed")
def test_end_point_energies(tmp_path):
    """The union box reproduces the old topology's energy at the old end and the new one's at the new end, at the
    same coordinates, to 1e-3 kcal/mol, through PPPM, special bonds and the explicit pair terms."""
    from molforge.core.engine.lammps_worker import Worker
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.lammps_data import write_data
    from molforge.core.react.network import header
    m, t, ff, Cell, nw = _dmds_pair()
    box = nw.mixture([(m, 64)], 1.05, ff, seed=5, name="dmds", workdir=tmp_path / "pack")
    ff.retype(box)
    mv = ncmc.moves(box, [t])
    if not mv:
        pytest.skip("no disulfide pair within the cutoff in this packing")
    key, tt, mp = mv[0]
    new = ncmc.swapped(box, tt, mp, ff)
    U, sw = ncmc.union(box, new)
    nbs = ncmc.nonbonded_settings(U)
    centres = sorted({a for pair in key[0] | key[1] for a in pair})
    rows = ncmc.pair_rows(box, new, U, centres, nbs)

    def plain(s, name):
        f, pf = tmp_path / f"{name}.data", tmp_path / f"{name}.params"
        write_data(s, f, "full")
        write_params(s, pf)
        lmp.call(["clear", *header(s, str(f).replace("\\", "/"), str(pf).replace("\\", "/")),
                  "thermo_style custom step pe"])
        return lmp.call(["run 0"], ["pe"])["pe"]

    def at_end(h):
        f, pf = tmp_path / "u.data", tmp_path / "u.params"
        write_data(U, f, "full")
        write_params(U, pf)
        lmp.call(["clear", *header(U, str(f).replace("\\", "/"), str(pf).replace("\\", "/")),
                  "fix ncmc all external pf/callback 1 1", "fix_modify ncmc energy yes",
                  "thermo_style custom step pe", *ncmc.zero_lines(U, sw)])
        lmp.request({"op": "switch", "fix": "ncmc", "rc": nbs["rc"], "alpha_lj": ncmc.ALPHA_LJ,
                     "alpha_c": ncmc.ALPHA_C, **rows, **ncmc.switched_terms(U, sw)})
        lmp.request({"op": "h", "h": list(h), "hb": list(h)})
        return lmp.call(["run 0"], ["pe"])["pe"]

    with Worker("cpu", 2) as lmp:
        e_old, e_new = plain(box, "old"), plain(new, "new")
        u0, u1 = at_end((1.0, 0.0)), at_end((0.0, 1.0))
        # without the pair terms the union box is far off (its special list is the union graph's)
        lmp.call(["unfix ncmc"])
        bare = lmp.call(["run 0"], ["pe"])["pe"]
    assert abs(u0 - e_old) < 1e-3, (u0, e_old)
    assert abs(u1 - e_new) < 1e-3, (u1, e_new)
    assert abs(bare - e_new) > 1.0


def _fd(fun, x, eps=1e-6):
    g = np.zeros_like(x)
    for idx in np.ndindex(x.shape):
        xp, xm = x.copy(), x.copy()
        xp[idx] += eps
        xm[idx] -= eps
        g[idx] = (fun(xp) - fun(xm)) / (2 * eps)
    return g


def test_worker_term_gradients():
    """The worker's switched-term derivatives against finite differences: soft forms, angle, dihedral (both signs
    of the dihedral, near cis and trans)."""
    from molforge.core.engine import lammps_worker as lw
    rng = np.random.default_rng(1)
    for form in ("huber", "rational"):
        for h in (0.0, 0.3, 0.9, 1.0):
            d = np.array([-1.7, -0.2, 0.05, 2.4])
            e, de = lw.soft(d, 166.0, h, 0.1, form)
            assert np.allclose(de, _fd(lambda z: lw.soft(z, 166.0, h, 0.1, form)[0].sum(), d), rtol=1e-5, atol=1e-6)
            if h == 1.0:
                assert np.allclose(e, 166.0 * d * d)
            if h == 0.0:
                assert np.allclose(e, 0.0)
    for _ in range(5):
        x = rng.normal(size=(4, 3)) * 1.5
        th, ga, gb = lw.angle_geom((x[0] - x[1])[None], (x[2] - x[1])[None])
        g = _fd(lambda z: lw.angle_geom((z[0] - z[1])[None], (z[2] - z[1])[None])[0][0], x[:3])
        assert np.allclose(g[0], ga[0], atol=1e-6) and np.allclose(g[2], gb[0], atol=1e-6)
        phi, *gs = lw.dihedral_geom((x[1] - x[0])[None], (x[2] - x[1])[None], (x[3] - x[2])[None])

        def cosphi(z):
            p = lw.dihedral_geom((z[1] - z[0])[None], (z[2] - z[1])[None], (z[3] - z[2])[None])[0][0]
            return math.cos(3 * p - 0.3)
        g = _fd(cosphi, x)
        ana = np.array([-3 * math.sin(3 * phi[0] - 0.3) * gg[0] for gg in gs])
        assert np.allclose(g, ana, atol=1e-5)
    # trans is pi
    x = np.array([[1.0, 1.0, 0.0], [0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [2.5, -1.0, 0.0]])
    phi = lw.dihedral_geom((x[1] - x[0])[None], (x[2] - x[1])[None], (x[3] - x[2])[None])[0][0]
    assert abs(abs(phi) - math.pi) < 1e-9


@pytest.mark.amber
@pytest.mark.parametrize("smiles", ["CSSC", "c1ccccc1SSc1ccccc1"])
def test_typeset_retype_matches_network_ff(smiles):
    """The cluster's retyping (label lookup, no AmberTools) gives the same topology and types as ``NetworkFF.retype``
    after a swap, impropers (aromatic carbons) and left-out zero-barrier dihedrals included."""
    from molforge.core import workflow as wf
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.model.system import Cell
    from molforge.core.react import network as nw
    from molforge.core.react import reaction as rx
    m = from_smiles(smiles, "ds")
    wf.parametrize(m, "gasteiger")
    t = rx.build_template(rx.DISULFIDE_METATHESIS, [m, m], [m, m])
    ff = nw.build_ff([m])
    s = m.copy()
    s.replicate_molecule(m, [m.positions + np.array([0.0, 3.6, 0.0])])
    s.cell = Cell.orthorhombic(40.0, 40.0, 40.0)
    s.positions[:] += 20.0 - s.positions.mean(axis=0)
    ff.retype(s)
    ts = ncmc.TypeSet.from_ff(ff, [s])
    mv = ncmc.moves(s, [t])
    assert mv
    _, tt, mp = mv[0]
    a = ncmc.swapped(s, tt, mp, ff)
    b = ncmc.swapped(s, tt, mp, ts)
    assert np.array_equal(np.asarray(a.atoms["type"]), np.asarray(b.atoms["type"]))
    for kind, tk in (("bonds", "bond"), ("angles", "angle"), ("dihedrals", "dihedral"), ("impropers", "improper")):
        ta, tb = a.topology[kind], b.topology[kind]
        assert np.array_equal(np.asarray(ta["atoms"]), np.asarray(tb["atoms"])), kind
        la = [a.types[tk][int(x)].label for x in ta["type"]]
        lb = [b.types[tk][int(x)].label for x in tb["type"]]
        assert la == lb, kind
    if smiles != "CSSC":
        assert len(a.topology["impropers"]["atoms"]) > 0
