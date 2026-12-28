"""Torsion fitting (molforge/core/ff/torsion_fit.py): geometry, the least-squares fit, MM energies without a
term, and a whole (cheap) ORCA scan and fit."""
import numpy as np
import pytest

from molforge.core.build.rdkit_bridge import from_smiles
from molforge.core.ff import torsion_fit as tf


def test_set_dihedral_and_rings():
    s = from_smiles("CCCC", "butane")
    c = [i for i in range(s.n_atoms) if s.atoms["element"][i] == 6]
    for target in (-120.0, 0.0, 60.0, 180.0):
        x = tf.set_dihedral(s, s.positions, c, target)
        assert abs(((tf.dihedral(x, *c) - target) + 180) % 360 - 180) < 1e-6
        d = np.linalg.norm(x[c[0]] - x[c[1]]), np.linalg.norm(x[c[2]] - x[c[3]])
        assert abs(d[0] - np.linalg.norm(s.positions[c[0]] - s.positions[c[1]])) < 1e-9   # rigid
    ring = from_smiles("C1CCCCC1", "cyclohexane")
    rc = [i for i in range(ring.n_atoms) if ring.atoms["element"][i] == 6][:4]
    with pytest.raises(tf.TorsionFitError):
        tf.set_dihedral(ring, ring.positions, rc, 30.0)


def test_fit_recovers_known_terms():
    phi = np.arange(0, 360, 15.0)
    phis = np.column_stack([phi, phi + 180.0])                 # two equivalent dihedrals, as on a phenyl
    true = 2.0 * (1 + np.cos(np.radians(2 * phis - 180))).sum(1) + 0.4 * (1 + np.cos(np.radians(4 * phis))).sum(1)
    terms, model = tf.fit_terms(phis, true + 3.0, (2, 4))
    assert np.allclose(model, true + 3.0, atol=1e-9)
    (k2, n2, d2), (k4, n4, d4) = terms
    assert (n2, n4) == (2, 4) and abs(k2 - 2.0) < 1e-9 and d2 == 180.0 and abs(k4 - 0.4) < 1e-9 and d4 == 0.0


@pytest.mark.amber
@pytest.mark.lammps
def test_mm_energy_without_a_term_is_exact(tmp_path):
    """Switching one dihedral type off changes the energy by exactly that type's Fourier energy."""
    from molforge.core import workflow as wf
    s = from_smiles("CCCC", "butane")
    wf.parametrize(s, "gasteiger", workdir=tmp_path / "ff")
    c = [i for i in range(s.n_atoms) if s.atoms["element"][i] == 6]
    geoms = [tf.set_dihedral(s, s.positions, c, a) for a in (60.0, 120.0, 180.0, 240.0)]
    label = next(s.types["dihedral"][int(ty)].label for q, ty in zip(s.topology["dihedrals"]["atoms"],
                                                                   s.topology["dihedrals"]["type"])
                 if tuple(map(int, q)) in (tuple(c), tuple(c[::-1])))
    full = tf.mm_energies(s, geoms, set(), tmp_path / "full")
    off = tf.mm_energies(s, geoms, {label}, tmp_path / "off")
    row = next(r for r in s.types["dihedral"] if r.label == label)
    m = int(row.params[0])
    terms = [row.params[1 + 3 * q:4 + 3 * q] for q in range(m)]
    inst = tf.instances(s, label)
    expect = np.array([sum(k * (1 + np.cos(np.radians(n * tf.dihedral(g, *q) - d))) for q in inst for k, n, d in terms)
                       for g in geoms])
    assert np.allclose(full - off, expect, atol=2e-4), (full - off, expect)


@pytest.mark.orca
@pytest.mark.amber
@pytest.mark.lammps
@pytest.mark.slow
def test_scan_and_fit_butane(tmp_path):
    """A whole scan and fit on butane at a cheap level: the fitted MM curve follows the QM scan."""
    from molforge.core import workflow as wf
    s = from_smiles("CCCC", "butane")
    wf.parametrize(s, "gasteiger", workdir=tmp_path / "ff")
    c = tuple(i for i in range(s.n_atoms) if s.atoms["element"][i] == 6)
    label = next(s.types["dihedral"][int(t)].label for q, t in zip(s.topology["dihedrals"]["atoms"],
                                                                  s.topology["dihedrals"]["type"])
                 if tuple(map(int, q)) in (c, c[::-1]))
    spec = tf.ScanSpec(label, c, [60.0, 90.0, 120.0, 150.0, 180.0], (1, 2, 3))
    res = tf.fit_torsion(s, spec, tmp_path / "fit", nprocs=2, level="HF STO-3G")
    assert len(res.e_qm) == 5 and min(res.e_qm) == 0.0 and res.rmse < 0.3, res
    tf.apply_fit(s, res)
    row = next(r for r in s.types["dihedral"] if r.label == label)
    assert row.provenance.tier == "fitted" and row.params[0] == 3 and label in s.meta["torsion_fits"]
    again = tf.fit_torsion(s, spec, tmp_path / "fit", nprocs=2, level="HF STO-3G")      # read back, not rerun
    assert again.e_qm == res.e_qm


def test_a_fit_file_with_its_barriers_reads_back():
    """2026-11-21: scripts/fit_disulfide_terms.py writes the barriers into each fit file, and reading the file back
    for the stress-relaxation export failed on that key."""
    import json
    from pathlib import Path

    from molforge.core.ff.torsion_fit import fit_from_dict
    f = Path(__file__).parents[1] / ".demo" / "vitrimer" / "structures" / "fits" / "ca-ca-ca-os.json"
    if not f.exists():
        import pytest
        pytest.skip("the vitrimer demo project's fits are not on this machine")
    r = fit_from_dict(json.loads(f.read_text()))
    assert r.label == "ca-ca-ca-os" and r.kind == "improper" and r.barriers()["qm"] > 0
