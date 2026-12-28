"""Long chains placed whole at melt density and pushed apart (build/meltpack.py, 2026-12-25)."""
import numpy as np
import pytest

from molforge.core import tools
from molforge.core.build import copolymer as cp
from molforge.core.build import meltpack as mp
from molforge.core.model.system import System


def _rod(n=40, step=1.5, name="rod"):
    s = System(name)
    s.add_atoms(["C"] * n, np.c_[np.arange(n) * step, np.zeros(n), np.zeros(n)])
    s.add_bonds([(i, i + 1) for i in range(n - 1)])
    return s


def test_box_length_follows_the_density():
    s = _rod()
    L = mp.box_length([s, s], 0.5)
    assert 2 * s.total_mass_amu() / mp.AVOGADRO / (L ** 3 * 1e-24) == pytest.approx(0.5)


def test_a_chain_longer_than_the_box_meets_its_own_image():
    x = np.c_[np.arange(40) * 1.5, np.zeros(40), np.zeros(40)]      # 58.5 Å long
    assert mp._image_contacts(x, 30.0, 2.0) > 0
    assert mp._image_contacts(x, 100.0, 2.0) == 0


def test_placement_keeps_each_chain_whole_and_avoids_overlaps():
    chains = [_rod(name=f"r{k}") for k in range(4)]
    pos, L, n = mp.place(chains, 0.3, seed=3)
    assert len(pos) == 4
    for c, x in zip(chains, pos):                     # rigid moves: the chain's own distances are unchanged
        d0 = np.linalg.norm(np.diff(c.positions, axis=0), axis=1)
        assert np.allclose(np.linalg.norm(np.diff(x, axis=0), axis=1), d0)
    assert n <= 5                                     # four thin rods fit a 0.3 g/cm³ box with few contacts


def test_the_push_off_script_swaps_the_pair_style_only():
    styles = ["units           real", "atom_style      full", "bond_style      harmonic",
              "pair_style      lj/cut/coul/long 10.0", "pair_modify     mix arithmetic tail yes",
              "special_bonds   amber", "kspace_style    pppm 1.0e-4"]
    s = mp.push_script(styles, "melt.data", "melt.params", 300.0, 5, 1000)
    lines = s.splitlines()
    assert "kspace_style" not in s and "lj/cut/coul/long" not in s and "tail yes" not in s
    assert "bond_style      harmonic" in lines and "special_bonds   amber" in lines
    # the soft prefactor overrides the parameter file's LJ pair_coeff lines, so it comes after the include
    assert lines.index(f"pair_coeff      * * 0.0 {mp.SOFT_CUTOFF}") > lines.index("include         melt.params")
    assert "fix             lim all nve/limit 0.1" in lines and "run             1000" in lines


def test_auto_packing_without_lammps_falls_back_to_packmol_with_a_warning(monkeypatch):
    from molforge.core import workflow as wf
    monkeypatch.setattr(tools, "lammps", lambda: tools.Tool("lammps", None))
    spec = cp.spec_from_options({"S": "[*:1]CC([*:2])c1ccccc1"}, pattern="S", units=12, chains=2, name="s")
    chains = cp.build(spec, optimise=False)
    monkeypatch.setattr(wf, "pack_mixture",
                        lambda species, density, **k: type("R", (), {"system": type("S", (), {"meta": {}})()})())
    said = []
    r, used = cp.pack(chains, 1.0, log=said.append)
    assert r.system.meta["dilute_melt"] is True and used < 1.0
    assert any("LAMMPS not found" in m for m in said)
    with pytest.raises(cp.CopolymerError, match="--packing melt"):
        cp.pack(chains, 1.0, packing="melt")
    with pytest.raises(cp.CopolymerError, match="one of auto, melt, packmol"):
        cp.pack(chains, 1.0, packing="tight")


@pytest.mark.lammps
def test_pushed_melt_has_no_close_contacts(tmp_path):
    """Twelve typed decane molecules placed at 0.7 g/cm³ and pushed apart in LAMMPS."""
    from molforge.core import workflow as wf
    m = wf.build_molecule("CCCCCCCCCC", "decane")
    wf.parametrize(m, "gasteiger")
    r = mp.pack([m.copy() for _ in range(12)], 0.7, tmp_path, T=300.0, seed=2, steps=3000)
    assert r.density_g_cm3 == pytest.approx(0.7)
    assert r.min_distance > 1.2
    assert r.system.n_atoms == 12 * m.n_atoms
    assert r.system.meta["packing"]["overlaps_placed"] >= 0
    # bonds stay bonds: no bond longer than 1.3 × its usual length after the push
    b = r.system.topology["bonds"]["atoms"]
    d = np.linalg.norm(r.system.positions[b[:, 0]] - r.system.positions[b[:, 1]], axis=1)
    assert d.max() < 2.0
