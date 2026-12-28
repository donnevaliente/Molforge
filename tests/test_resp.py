"""RESP (Phase 2): ESP grid/units/sign checks, Fortran resp vs an independent NumPy fit, invariants."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.ff import charges as ch
from molforge.core.ff import resp

from .resp_numpy import fit, parse_resp_input

pytestmark = [pytest.mark.orca, pytest.mark.amber, pytest.mark.slow]

MOLS = {"ethanol": "CCO", "methyl_acetate": "CC(=O)OC"}


@pytest.fixture(scope="module", params=list(MOLS))
def single_conf(request, tmp_path_factory):
    s = from_smiles(MOLS[request.param], request.param)
    r = resp.resp_orca(s, conformers=1, workdir=tmp_path_factory.mktemp(f"resp_{request.param}"))
    return request.param, s, r


def test_esp_grid_units_and_sign_reproduce_the_qm_dipole(single_conf):
    """Independent of resp: an unrestrained least-squares ESP fit on our MK grid must reproduce
    ORCA's QM dipole. A wrong unit (Å vs bohr), sign or grid would break this."""
    _, s, r = single_conf
    (atoms, pts, v), = resp.read_esp(r.workdir / "mol.esp")
    inv = 1.0 / np.linalg.norm((pts[:, None] - atoms[None]) / resp.BOHR, axis=2)
    n = len(atoms)
    M = np.zeros((n + 1, n + 1))
    M[:n, :n], M[:n, n], M[n, :n] = inv.T @ inv, 1.0, 1.0
    q = np.linalg.solve(M, np.r_[inv.T @ v, 0.0])[:n]
    assert resp.dipole_debye(q, atoms) == pytest.approx(r.qm_dipole_debye, rel=0.03)
    assert r.n_points > 1000 and np.allclose(atoms, r.optimized_positions, atol=1e-5)


def test_far_field_potential_is_the_qm_dipole_field(single_conf):
    """orca_vpot at |r| = 60 bohr along the dipole axis equals mu/r^2 (points in bohr, V in au)."""
    _, s, r = single_conf
    import subprocess

    from molforge.core import tools
    cd = Path(r.states[0]["folder"])                 # the fitted minimum's ORCA folder
    (atoms, pts, v), = resp.read_esp(r.workdir / "mol.esp")
    q = resp.read_qout(r.workdir / "resp1.chg", len(atoms))
    c = atoms.mean(0) / resp.BOHR
    mu = (q[:, None] * (atoms / resp.BOHR - c)).sum(0)
    u = mu / np.linalg.norm(mu)
    far = np.vstack([c + 60 * u, c - 60 * u])
    (cd / "far.xyz").write_text("2\n" + "\n".join(" ".join(f"{x:.8f}" for x in p) for p in far) + "\n")
    orca = tools.orca().require()
    subprocess.run([str(orca.parent / "orca_vpot"), "qm.gbw", "qm.scfp", "far.xyz", "far.out"], cwd=cd, check=True,
                   capture_output=True)
    vf = np.loadtxt(cd / "far.out", skiprows=1)[:, 3]
    mu_qm = r.qm_dipole_debye / resp.DEBYE_PER_AU
    assert vf[0] > 0 > vf[1]                                     # positive end of the dipole is +u
    assert (vf[0] - vf[1]) / 2 == pytest.approx(mu_qm / 60 ** 2, rel=0.05)


def test_fortran_resp_matches_independent_numpy_fit(single_conf):
    name, s, r = single_conf
    (atoms, pts, v), = resp.read_esp(r.workdir / "mol.esp")
    n = len(atoms)
    i1 = parse_resp_input(r.workdir / "resp1.in")
    i2 = parse_resp_input(r.workdir / "resp2.in")
    q1_f = resp.read_qout(r.workdir / "resp1.chg", n)
    q2_f = resp.read_qout(r.workdir / "resp2.chg", n)
    q1_np = fit(atoms, pts, v, i1)
    q2_np = fit(atoms, pts, v, i2, q0=q1_f)                      # stage 2 starts from the stage-1 file, as resp -q
    assert np.abs(q1_np - q1_f).max() < 2e-4, (name, q1_np, q1_f)
    assert np.abs(q2_np - q2_f).max() < 2e-4, (name, q2_np, q2_f)


def test_resp_invariants(single_conf):
    name, s, r = single_conf
    assert abs(r.charges.sum()) < 1e-5
    cls = ch.equivalence_classes(s)
    for c in np.unique(cls):
        m = cls == c
        if m.sum() > 1 and s.elements[m][0] == 1:                 # methyl/methylene H: equal after stage 2
            assert np.ptp(r.charges[m]) < 1e-5, name
    assert r.rrms is not None and r.stage1_rrms is not None and r.rrms < 0.35


def _oh_torsion(r) -> float:
    st = r.states[0]
    return [v for k, v in st["torsions"].items() if k.endswith("-9")][0]


def test_lowest_energy_conformer_is_anti_ethanol(single_conf):
    """Default = lowest HF/6-31G* minimum among the xtb conformers within the HF window. GFN2-xTB
    ranks gauche lowest, HF/6-31G* ranks anti lowest (by ~0.09 kcal/mol, as experiment does)."""
    name, s, r = single_conf
    if name != "ethanol":
        pytest.skip("ethanol only")
    assert r.n_conformers == 1 and abs(abs(_oh_torsion(r)) - 180) < 10        # H-O-C-C anti
    xtb_best = r.conformer_table[0]
    assert xtb_best["xtb_dE_kcal"] == 0 and not xtb_best["fitted"]           # xtb's best is gauche, not fitted
    fitted = [row for row in r.conformer_table if row["fitted"]]
    assert len(fitted) == 1 and fitted[0]["hf_dE_kcal"] == 0 and fitted[0]["xtb_dE_kcal"] > 1.0
    st = r.states[0]
    assert st["stage1_dipole_D"] == pytest.approx(st["qm_dipole_D"], rel=0.05)
    assert st["final_dipole_D"] == pytest.approx(st["qm_dipole_D"], rel=0.05)   # anti: stage 2 costs little


def test_charges_are_deterministic_for_the_same_molecule(single_conf, tmp_path):
    """Same molecule from another atom order (OCC) and a distorted, rotated geometry: same charges per atom."""
    name, s, r = single_conf
    if name != "ethanol":
        pytest.skip("ethanol only")
    from .test_conformers import atom_map
    b = from_smiles("OCC", "ethanol")
    rng = np.random.default_rng(7)
    th = 1.1
    rot = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1]])
    b.atoms["position"] = b.positions @ rot.T + rng.normal(0, 0.15, b.positions.shape) + 5.0
    rb = resp.resp_orca(b, conformers=1, workdir=tmp_path)
    mp = atom_map(s, b)
    assert np.abs(r.charges - rb.charges[mp]).max() < 2e-4


def test_multiconformation_ethanol_boltzmann(tmp_path):
    """Option: anti + gauche (+ its mirror image), Boltzmann weights with wtmol = sqrt(n p)."""
    s = from_smiles("CCO", "ethanol")
    r = resp.resp_orca(s, conformers=2, workdir=tmp_path)
    assert r.n_conformers == 3 and [st["state"] for st in r.states] == ["hf1", "hf2", "hf2*"]
    pops = [st["population"] for st in r.states]
    assert sum(pops) == pytest.approx(1.0, abs=1e-3) and pops[1] == pytest.approx(pops[2], abs=1e-4)
    assert sum(st["wtmol"] ** 2 for st in r.states) == pytest.approx(3.0, abs=1e-3)
    assert all(st["final_rrms"] < 0.35 for st in r.states)
    h_ch2 = [i for i in range(s.n_atoms) if s.elements[i] == 1 and
             any(s.elements[j] == 6 and sum(s.elements[k] == 8 for k in s.neighbors()[j]) for j in s.neighbors()[i])]
    assert len(h_ch2) == 2 and abs(r.charges[h_ch2[0]] - r.charges[h_ch2[1]]) < 1e-6
    # the compromise of fitting both: hydroxyl charges smaller than for anti alone (docs/phase2_1.md)
    o = int(np.where(s.elements == 8)[0][0])
    single = resp.read_qout(tmp_path / "resp2.chg", s.n_atoms)
    assert np.allclose(single, r.charges) and r.charges[o] > -0.70


def test_mk_points_and_esp_file_round_trip(tmp_path):
    s = from_smiles("O", "water")
    pts, notes = resp.mk_points(s.positions, s.elements)
    d = np.linalg.norm(pts[:, None] - s.positions[None], axis=2)
    rad = np.array([resp.MK_RADII[int(z)] for z in s.elements])
    assert (d >= 1.4 * rad[None, :] - 1e-6).all() and not notes
    v = np.linspace(-0.01, 0.01, len(pts))
    resp.write_esp(tmp_path / "w.esp", s.positions, pts, v)
    (a2, p2, v2), = resp.read_esp(tmp_path / "w.esp")
    assert np.allclose(a2, s.positions, atol=1e-6) and np.allclose(p2, pts, atol=1e-6) and np.allclose(v2, v, rtol=1e-6)
    first = (tmp_path / "w.esp").read_text().splitlines()[0]
    assert first == f"{3:5d}{len(pts):5d}{0:5d}"


def test_strict_pipeline_hf_window_zero_fits_xtbs_best(tmp_path):
    """hf_window=0 is the literal "HF-optimise xtb's best" pipeline: for ethanol that is gauche."""
    r = ch.compute(from_smiles("CCO", "ethanol"), "resp", workdir=tmp_path, hf_window=0)
    assert abs(abs(_oh_torsion(r)) - 63) < 10 and sum(row["hf"] is not None for row in r.conformer_table) == 1


def test_an_imported_minimum_reuses_only_its_own_single_point(tmp_path):
    """2026-11-21: Import QM Results reused a wavefunction left by an earlier import without reading its dipole, so
    every retry failed (TypeError); and nothing checked that it was at the cluster's geometry. It is reused only when
    the method and the geometry are the same."""
    xyz = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.96], [0.93, 0.0, -0.24]])
    inp = ["! HF 6-31G* TightSCF", "%pal nprocs 8 end", "* xyz 0 1"]
    inp += [f"{e:2s} {x:16.10f} {y:16.10f} {z:16.10f}" for e, (x, y, z) in zip("OHH", xyz)] + ["*", ""]
    (tmp_path / "qm.inp").write_text("\n".join(inp), encoding="utf-8")
    (tmp_path / "qm.out").write_text("Magnitude (a.u.)       :      0.7\n****ORCA TERMINATED NORMALLY****\n")
    assert resp._cached_single_point(tmp_path, resp.SP_KEYWORDS, xyz) is None          # no wavefunction yet
    (tmp_path / "qm.gbw").write_bytes(b"x")
    out = resp._cached_single_point(tmp_path, resp.SP_KEYWORDS, xyz)
    assert out is not None and resp._qm_dipole_au(out) == 0.7
    moved = xyz.copy()
    moved[2, 0] += 0.01
    assert resp._cached_single_point(tmp_path, resp.SP_KEYWORDS, moved) is None        # another geometry
    assert resp._cached_single_point(tmp_path, "HF 6-31G* TightSCF Opt", xyz) is None   # another calculation
