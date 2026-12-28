"""The interface builder (core/build/interface.py): a periodic slab with molecules packed against it in a periodic
sandwich. Unwrapping along c, the refusal of bulk crystals (bonded across c, or filling the cell), the supercell, the
tilted in-plane cell, the mixing guard, and an IFF silica-water interface that runs in LAMMPS."""
from __future__ import annotations

import numpy as np
import pytest

from molforge.core.build.interface import InterfaceError, unwrap_slab
from molforge.core.ff import plugins
from molforge.core.model.system import Cell, System, perpendicular_widths, supercell


def _chain(n: int, cross_c: bool) -> System:
    """A row of atoms 1.5 Å apart along z in a 10 Å cell: bonded through the c boundary when ``cross_c``."""
    s = System("chain")
    s.add_atoms([6] * n, np.array([[1.0, 1.0, 8.5 + 1.5 * k] for k in range(n)]))   # crosses z = 10
    s.add_bonds([(k, k + 1) for k in range(n - 1)] + ([(n - 1, 0)] if cross_c else []))
    s.cell = Cell.orthorhombic(5.0, 5.0, 1.5 * n if cross_c else 10.0)
    return s


def test_a_slab_split_by_the_boundary_is_made_whole():
    s = _chain(3, cross_c=False)                     # z 8.5, 10.0 (= 0.0), 11.5 (= 1.5): one piece across the face
    u, lo, hi = unwrap_slab(s)
    z = u[:, 2] * 10.0
    assert np.allclose(np.diff(z), 1.5) and (hi - lo) * 10.0 == pytest.approx(3.0)


def test_a_crystal_bonded_through_c_is_refused():
    with pytest.raises(InterfaceError, match="bonded across c"):
        unwrap_slab(_chain(4, cross_c=True))


def test_the_supercell_rejoins_bonds_across_the_boundary():
    s = System("dimer")
    s.add_atoms([8, 8], np.array([[0.2, 1.0, 1.0], [2.8, 1.0, 1.0]]))      # bonded through x = 0 (1.4 Å apart)
    s.add_bonds([(0, 1)])
    s.cell = Cell.orthorhombic(3.0, 4.0, 5.0)
    big = supercell(s, (2, 1, 1))
    assert big.n_atoms == 4 and np.allclose(np.diag(big.cell.matrix), (6.0, 4.0, 5.0))
    d = [big.cell.minimum_image(big.positions[j] - big.positions[i]) for i, j in big.topology["bonds"]["atoms"]]
    assert np.allclose(np.linalg.norm(d, axis=1), 0.4)                     # 0.2 + (3 - 2.8): each to its nearest copy
    assert sorted(tuple(sorted(int(x) for x in b)) for b in big.topology["bonds"]["atoms"]) == [(0, 3), (1, 2)]
    assert perpendicular_widths(big.cell) == pytest.approx((6.0, 4.0, 5.0))


@pytest.mark.iff
@pytest.mark.packmol
def test_an_iff_silica_surface_with_water(tmp_path):
    from molforge.core.build.interface import build_interface
    from molforge.core.build.packmol import PackSpec
    from molforge.core.build.rdkit_bridge import from_smiles
    p = plugins.get("pcff_iff")
    slab = p.load_model("SILICA/silica_Q3_4_7OH_0pct_ion").system
    w = p.type(from_smiles("O", "water")).system
    r = build_interface(slab, [PackSpec(w, 400)], density_g_cm3=1.0, workdir=tmp_path)
    s = r.system
    assert s.n_atoms == slab.n_atoms + 1200 and abs(s.net_charge()) < 1e-6
    assert r.density_g_cm3 == pytest.approx(1.0) and r.min_distance > 1.96
    assert s.cell.matrix[2, 2] == pytest.approx(r.slab_thickness + 2 * r.gap + r.layer_thickness)
    f = s.cell.to_fractional(s.positions[: slab.n_atoms])
    assert f[:, :2].min() >= -1e-9 and f[:, :2].max() < 1.0      # in-plane: in the cell (only c is unwrapped)
    assert s.meta["forcefield"]["plugin"] == "pcff_iff" and s.meta["interface"]["slab_source"]["file"].endswith(".car")
    z = s.positions[:, 2]
    assert z[: slab.n_atoms].max() + r.gap <= z[slab.n_atoms:].min() + 0.05     # above the top face (Packmol: ~0.03 Å)
    with pytest.raises(plugins.MixingError):                                     # a GAFF2 water: no combination
        from molforge.core.workflow import parametrize
        g = parametrize(from_smiles("O", "water"), "gasteiger").system
        build_interface(slab, [PackSpec(g, 10)], thickness=10.0, workdir=tmp_path / "g")


@pytest.mark.iff
@pytest.mark.packmol
def test_a_bulk_cell_is_refused_unless_cleaved_and_a_tilted_cell_packs(tmp_path):
    from molforge.core.build.interface import build_interface
    from molforge.core.build.packmol import PackSpec
    from molforge.core.build.rdkit_bridge import from_smiles
    p = plugins.get("pcff_iff")
    res = p.load_model("CEMENT_MINERALS/tob14_avg_cell", reps=(3, 3, 1))
    assert res.ok and res.system.n_atoms == 9 * 104 and res.system.meta["iff_model"]["reps"] == [3, 3, 1]
    slab = res.system
    assert abs(slab.cell.matrix[1, 0]) > 1.0                                   # b tilted in the plane
    w = p.type(from_smiles("O", "water")).system
    with pytest.raises(InterfaceError, match="bulk cell"):
        build_interface(slab, [PackSpec(w, 100)], density_g_cm3=1.0, workdir=tmp_path / "a")
    r = build_interface(slab, [PackSpec(w, 100)], density_g_cm3=1.0, allow_cleave=True, workdir=tmp_path / "b")
    assert r.min_distance > 1.96 and r.system.meta["interface"]["cleaved_bulk_cell"]
    assert np.allclose(r.system.cell.matrix[:2], slab.cell.matrix[:2]) and r.system.cell.matrix[2, :2] == pytest.approx(0)


@pytest.mark.iff
@pytest.mark.packmol
def test_an_interface_box_gets_a_barostat_on_z_only(tmp_path):
    """An isotropic barostat would strain the crystal in its plane; the interface's height relaxes alone (a 20 ps
    check of the silica-water box: z 51.5 -> 45.2 Å, the middle of the water at 1.02 g/cm3)."""
    from molforge.core.build.interface import build_interface
    from molforge.core.build.packmol import PackSpec
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.protocol.script import Protocol
    from molforge.core.workflow import default_protocol
    p = plugins.get("pcff_iff")
    slab = p.load_model("SILICA/silica_Q3_4_7OH_0pct_ion").system
    w = p.type(from_smiles("O", "water")).system
    box = build_interface(slab, [PackSpec(w, 50)], thickness=8.0, workdir=tmp_path).system
    text = default_protocol(box, "data.system", "system.params").to_script()
    npt = [ln for ln in text.splitlines() if ln.startswith("fix") and " npt " in ln]
    assert npt and all(" z ${" in ln and " iso " not in ln for ln in npt)
    again = Protocol.from_script(text, {"barostat": "z"}).to_script()             # the round trip keeps it
    assert [ln for ln in again.splitlines() if ln.startswith("fix") and " npt " in ln] == npt
    bulk = default_protocol(w, "data.system", "system.params").to_script()
    assert all(" iso ${" in ln for ln in bulk.splitlines() if ln.startswith("fix") and " npt " in ln)
