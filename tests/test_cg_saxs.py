"""Small-angle scattering from CG boxes (ADR-0055 C5)."""
from types import SimpleNamespace

import numpy as np
import pytest

from molforge.core.analysis.scattering import ScatteringError
from molforge.core.cg.saxs import bead_weights, from_frames


def _frames(x, L, n=4):
    return [(x, np.full(3, L))] * n


def test_ideal_gas_is_flat_at_one():
    rng = np.random.default_rng(1)
    L = 60.0
    frames = [(rng.uniform(0, L, (3000, 3)), np.full(3, L)) for _ in range(8)]
    types = np.array(["A"] * 1500 + ["B"] * 1500)
    out = from_frames(frames, types, {"A": 30.0, "B": 50.0}, q_max=0.3, bins=20)
    assert abs(np.mean(out["S"]) - 1.0) < 0.05
    assert out["q_min"] == pytest.approx(2 * np.pi / L)


def test_separated_blend_scatters_at_low_q_and_contrast_matters():
    """Two slabs of different beads: the composition wave at q = 2π/L shows as a strong low-q peak, and it
    vanishes when the two bead types scatter alike (no contrast)."""
    rng = np.random.default_rng(2)
    L = 60.0
    x = rng.uniform(0, L, (4000, 3))
    types = np.where(x[:, 0] < L / 2, "A", "B")
    frames = _frames(x, L)
    lo = from_frames(frames, types, {"A": 10.0, "B": 60.0}, q_max=0.3, bins=30)
    first = lo["S"][np.argmin(np.abs(lo["q"] - 2 * np.pi / L))]
    assert first > 20 * np.median(lo["S"][-10:])
    same = from_frames(frames, types, {"A": 35.0, "B": 35.0}, q_max=0.3, bins=30)
    first_same = same["S"][np.argmin(np.abs(same["q"] - 2 * np.pi / L))]
    assert first_same < 5 and first > 20 * first_same


def test_weights_from_atoms_and_deuteration():
    beads = SimpleNamespace(types=["P", "Q"], atoms=[np.array([0, 1, 2]), np.array([3, 4])],
                            type_names=lambda: ["P", "Q"])
    el = np.array(["C", "H", "H", "C", "H"])
    assert bead_weights(beads, el, "xray") == {"P": 8.0, "Q": 7.0}
    n = bead_weights(beads, el, "neutron")
    d = bead_weights(beads, el, "neutron", deuterate=["Q"])
    assert n["P"] == pytest.approx(6.646 - 2 * 3.739)
    assert d["Q"] == pytest.approx(6.646 + 6.671) and d["P"] == n["P"]
    with pytest.raises(ScatteringError):
        bead_weights(beads, el, "xray", deuterate=["Q"])
    with pytest.raises(ScatteringError):
        bead_weights(beads, el, "neutron", deuterate=["Z"])


def test_npt_frames_are_refused():
    x = np.zeros((10, 3))
    with pytest.raises(ScatteringError):
        from_frames([(x, np.full(3, 30.0)), (x, np.full(3, 31.0))], ["A"] * 10, {"A": 1.0})


def test_intensity_is_the_same_for_atoms_and_their_beads_at_low_q():
    """Grouping atoms into beads doesn't change I(q)/V while q·R_bead ≪ 1: tight triples of atoms against one
    bead at their centre with the summed weight."""
    from molforge.core.analysis.scattering import k_vectors
    from molforge.core.cg.saxs import intensity
    rng = np.random.default_rng(3)
    L = np.full(3, 80.0)
    centres = rng.uniform(0, 80.0, (1500, 3))
    atoms = np.repeat(centres, 3, axis=0) + rng.normal(0, 0.1, (4500, 3))
    w_at = np.tile([6.0, 1.0, 1.0], 1500)
    ks = k_vectors(np.diag(L), 0.2, 10, 400)
    i_at = intensity(atoms, L, w_at, 0.2, 10, kset=ks)
    i_cg = intensity(centres, L, np.full(1500, 8.0), 0.2, 10, kset=ks)
    ok = ~np.isnan(i_at)
    assert np.allclose(i_at[ok], i_cg[ok], rtol=0.03)
