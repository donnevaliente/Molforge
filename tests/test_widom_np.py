"""MolForge's own Widom insertion (``core/sorption/widom_np``, user 2026-12-22): its energies against independent
brute-force sums, the tail term against LAMMPS's formula, the screening, and the files it reads and writes.
Checked against LAMMPS's ``compute group/group`` (Ewald 1e-6) on 15 placements each of CO₂ and CH₄ in a
natural-rubber frame: within 0.002 and 0.00001 kcal/mol (ADR-0047, 2026-12-22)."""

import math

import numpy as np
import pytest
from scipy.special import erfc

from molforge.core.sorption import widom_np as w


def _ewald_total(xyz, q, L, alpha, nmax=12, rc=None):
    """A plain Ewald energy (real space by minimum image within rc, all k with |n| <= nmax, self term), no exclusions."""
    V = float(np.prod(L))
    e_real = 0.0
    for i in range(len(xyz)):
        d = xyz[i + 1:] - xyz[i]
        d -= L * np.round(d / L)
        r = np.sqrt((d ** 2).sum(axis=1))
        m = r < rc
        e_real += float((q[i] * q[i + 1:][m] * erfc(alpha * r[m]) / r[m]).sum())
    g = np.array(np.meshgrid(*[np.arange(-nmax, nmax + 1)] * 3, indexing="ij")).reshape(3, -1).T
    g = g[(g != 0).any(axis=1)]
    k = 2 * math.pi * g / L
    k2 = (k ** 2).sum(axis=1)
    Sk = (q[:, None] * np.exp(1j * xyz @ k.T)).sum(axis=0)
    e_rec = float((2 * math.pi / V * np.exp(-k2 / (4 * alpha ** 2)) / k2 * np.abs(Sk) ** 2).sum())
    e_self = -alpha / math.sqrt(math.pi) * float((q ** 2).sum())
    return w.QQR2E * (e_real + e_rec + e_self)


def _host(n=300, L=22.0, seed=0):
    rng = np.random.default_rng(seed)
    xyz = rng.random((n, 3)) * L
    types = np.where(np.arange(n) % 2, 1, 2)
    q = np.where(types == 1, 0.3, -0.3)
    return np.full(3, L), xyz, types, q


def _co2():
    return w.Molecule(np.array([[-1.16, 0, 0], [0, 0, 0], [1.16, 0, 0]]), np.array([5, 6, 5]),
                      np.array([-0.35, 0.70, -0.35]))


FF = w.ForceField(eps={1: 0.1, 2: 0.07, 5: 0.157, 6: 0.054}, sig={1: 3.4, 2: 2.6, 5: 3.05, 6: 2.8}, rc=9.0,
                  mixing="arithmetic", tail=True, coulomb=True)


def test_coulomb_insertion_energy_is_the_ewald_difference():
    """Real space plus the reciprocal cross term equals E(host + molecule) − E(host) − E(molecule), each a full
    Ewald sum; the molecule's own self and image terms cancel in that difference only up to its interaction with
    its images, which is taken out by giving the molecule-alone sum the same geometry."""
    L, xyz, types, q = _host()
    mol = _co2()
    ew = w.Ewald(L, xyz, q, FF.rc, accuracy=1e-8)
    pos = np.array([[11.0, 10.0, 9.0]]) + mol.xyz
    lj_free = w.ForceField({k: 0.0 for k in FF.eps}, FF.sig, FF.rc, FF.mixing, False, True)
    w.SCREEN_KT, keep = 1e30, w.SCREEN_KT
    try:
        dU, _ = w.insertion_energies(pos[None], mol, L, xyz, types, q, lj_free, 298.0, ewald=ew)
    finally:
        w.SCREEN_KT = keep
    a = ew.alpha
    both = _ewald_total(np.vstack([xyz, pos]), np.concatenate([q, mol.q]), L, a, rc=FF.rc)
    host = _ewald_total(xyz, q, L, a, rc=FF.rc)
    alone = _ewald_total(pos, mol.q, L, a, rc=FF.rc)
    assert dU[0] == pytest.approx(both - host - alone, abs=2e-3)


def test_lennard_jones_against_a_minimum_image_sum():
    L, xyz, types, q = _host(seed=3)
    mol = _co2()
    ff = w.ForceField(FF.eps, FF.sig, FF.rc, "arithmetic", False, False)
    rng = np.random.default_rng(1)
    pos = rng.random((40, 1, 3)) * L + mol.xyz
    w.SCREEN_KT, keep = 1e30, w.SCREEN_KT
    try:
        dU, _ = w.insertion_energies(pos, mol, L, xyz, types, q, ff, 298.0)
    finally:
        w.SCREEN_KT = keep
    for n in range(len(pos)):
        e = 0.0
        for a in range(3):
            d = xyz - pos[n, a]
            d -= L * np.round(d / L)
            r = np.sqrt((d ** 2).sum(axis=1))
            for t in (1, 2):
                m = (types == t) & (r < ff.rc)
                eps = math.sqrt(ff.eps[t] * ff.eps[mol.types[a]])
                sig = (ff.sig[t] + ff.sig[mol.types[a]]) / 2
                sr6 = (sig / r[m]) ** 6
                e += float((4 * eps * (sr6 * sr6 - sr6)).sum())
        assert dU[n] == pytest.approx(e, rel=1e-9, abs=1e-9)


def test_tail_change_is_lammps_formula_for_one_added_molecule():
    _, _, types, _ = _host(n=10)
    mol = _co2()
    V = 1000.0

    def etail(i, j):
        e = math.sqrt(FF.eps[i] * FF.eps[j])
        s = (FF.sig[i] + FF.sig[j]) / 2
        return 8 * math.pi * e * s ** 6 * (s ** 6 - 3 * FF.rc ** 6) / (9 * FF.rc ** 9)
    # host 5 of type 1, 5 of type 2; molecule 2 of type 5, 1 of type 6
    n0 = {1: 5, 2: 5}
    n1 = {1: 5, 2: 5, 5: 2, 6: 1}
    want = (sum(n1[a] * n1[b] * etail(a, b) for a in n1 for b in n1)
            - sum(n0[a] * n0[b] * etail(a, b) for a in n0 for b in n0)) / V
    assert w.tail_change(FF, types, mol.types, V) == pytest.approx(want)


def test_screening_does_not_change_the_boltzmann_factor():
    L, xyz, types, q = _host(n=600, seed=7)
    mol = _co2()
    out = []
    for s in (100.0, 1e30):
        w.SCREEN_KT, keep = s, w.SCREEN_KT
        try:
            out.append(w.frame_widom(mol, L, xyz, types, q, FF, 298.0, 4000, np.random.default_rng(2)))
        finally:
            w.SCREEN_KT = keep
    assert out[0]["B"] == pytest.approx(out[1]["B"], rel=1e-12)
    assert out[0]["screened"] > out[1]["screened"]


def test_rotations_are_proper_and_uniform():
    R = w.random_rotations(20000, np.random.default_rng(0))
    assert np.allclose(np.einsum("nij,nkj->nik", R, R), np.eye(3), atol=1e-12)
    assert np.allclose(np.linalg.det(R), 1.0)
    assert np.abs((R @ np.array([1.0, 0, 0])).mean(axis=0)).max() < 0.02      # no preferred direction


def test_the_lammps_widom_input_and_molecule_are_read(tmp_path):
    (tmp_path / "in.widom_co2_1").write_text(
        "pair_style lj/cut/coul/long 10.0\npair_modify mix arithmetic tail yes\nkspace_style pppm 1.0e-4\n"
        "pair_coeff 1 1 0.0208 2.600176999   # hc\npair_coeff 5 5 0.15698914 3.05\npair_coeff 6 6 0.05365452 2.8\n"
        "molecule g_co2 gas_co2_w.mol\n", encoding="ascii")
    (tmp_path / "gas_co2_w.mol").write_text(
        "# co2\n\n3 atoms\n2 bonds\n\nCoords\n\n1 -1.16 0 0\n2 0 0 0\n3 1.16 0 0\n\nTypes\n\n1 5\n2 6\n3 5\n\n"
        "Charges\n\n1 -0.35\n2 0.7\n3 -0.35\n\nBonds\n\n1 6 1 2\n2 6 2 3\n", encoding="ascii")
    ff, mf = w.read_widom_input(tmp_path / "in.widom_co2_1")
    assert (ff.rc, ff.mixing, ff.tail, ff.coulomb, mf) == (10.0, "arithmetic", True, True, "gas_co2_w.mol")
    assert ff.eps[5] == pytest.approx(0.15698914) and ff.sig[1] == pytest.approx(2.600176999)
    mol = w.read_molecule(tmp_path / mf)
    assert mol.types.tolist() == [5, 6, 5] and mol.q.sum() == pytest.approx(0.0)
    (tmp_path / "bad").write_text("pair_style lj/cut/coul/long 10.0 12.0\npair_coeff 1 1 0.1 3\nmolecule g x\n")
    with pytest.raises(w.WidomNPError, match="separate LJ and Coulomb cutoffs"):
        w.read_widom_input(tmp_path / "bad")
    (tmp_path / "bad2").write_text("pair_style lj/cut 10.0\npair_modify shift yes\npair_coeff 1 1 0.1 3\nmolecule g x\n")
    with pytest.raises(w.WidomNPError, match="shifted"):
        w.read_widom_input(tmp_path / "bad2")
