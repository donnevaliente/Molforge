"""Replica melts built with different --seed share the oligomer their charges come from (2026-12-17: the second
natural-rubber box started a new RESP because its oligomer was embedded with the box's seed)."""
import numpy as np
import pytest

from molforge.core.build import polymer as pm

pytestmark = pytest.mark.amber


def test_the_charge_oligomer_does_not_follow_the_box_seed(tmp_path):
    out = []
    for seed in (72012, 72013):
        spec = pm.PolymerSpec("[*:1]C/C(C)=C\\C[*:2]", 6, seed=seed, name="nr")
        chain, res, olig = pm.parametrize_chain(spec, "gasteiger", workdir=tmp_path / str(seed))
        out.append((chain, olig))
    (c1, o1), (c2, o2) = out
    assert np.allclose(o1.system.positions, o2.system.positions)
    assert np.allclose(c1.system.atoms["charge"], c2.system.atoms["charge"])
    assert not np.allclose(c1.system.positions, c2.system.positions)          # the chains themselves differ
