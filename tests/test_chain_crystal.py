"""Crystals of infinite chains (ADR-0032 §2): a CIF read with its partly occupied sites chosen explicitly and its
hydrogens required, the chains found along c, and slabs cut along (h k 0) between whole chains. The crystal is an
orthorhombic polyethylene-like cell built here (two chains, two periods along c), not a published structure."""
from __future__ import annotations

import math

import numpy as np
import pytest

from molforge.core.build import chain_crystal as cc

A, B, C = 7.42, 4.95, 5.10


def pe_rows(phi: float = 42.0) -> list[tuple]:
    """(label, symbol, fx, fy, fz) of two all-trans chains at (0, 0) and (½, ½), four CH2 per chain per cell."""
    rows = []
    for ch, ((x0, y0), ph) in enumerate((((0.0, 0.0), phi), ((0.5, 0.5), -phi))):
        e = np.array([math.cos(math.radians(ph)), math.sin(math.radians(ph)), 0.0])
        p = np.array([-e[1], e[0], 0.0])
        o = np.array([x0 * A, y0 * B, 0.0])
        for k in range(4):
            s = 1 if k % 2 == 0 else -1
            c = o + s * 0.423 * e + [0, 0, k * C / 4]
            rows.append((f"C{ch}{k}", "C", *(c / [A, B, C])))
            for t, hl in ((1, "a"), (-1, "b")):
                h = c + 1.09 * (math.cos(math.radians(53.5)) * s * e + t * math.sin(math.radians(53.5)) * p)
                rows.append((f"H{ch}{k}{hl}", "H", *(h / [A, B, C])))
    return rows


def write_cif(path, rows, occ=None, group=None):
    occ, group = occ or {}, group or {}
    lines = ["data_test", f"_cell_length_a {A}", f"_cell_length_b {B}", f"_cell_length_c {C}",
             "_cell_angle_alpha 90", "_cell_angle_beta 90", "_cell_angle_gamma 90",
             "_symmetry_space_group_name_H-M 'P 1'", "loop_", "_symmetry_equiv_pos_as_xyz", "'x, y, z'", "loop_",
             "_atom_site_label", "_atom_site_type_symbol", "_atom_site_fract_x", "_atom_site_fract_y",
             "_atom_site_fract_z", "_atom_site_occupancy", "_atom_site_disorder_group"]
    for lab, sym, x, y, z in rows:
        lines.append(f"{lab} {sym} {x % 1:.6f} {y % 1:.6f} {z % 1:.6f} {occ.get(lab, 1.0)} {group.get(lab, '.')}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def test_a_chain_crystal_is_read_and_its_chains_run_along_c(tmp_path):
    s = cc.read_crystal(write_cif(tmp_path / "pe.cif", pe_rows()))
    assert s.n_atoms == 24 and s.n_bonds == 24 and s.meta["crystal"]["space_group"] == "P 1"
    ch = cc.chains_along_c(s)
    assert [len(x) for x in ch.atoms] == [12, 12]
    assert sorted(set(np.abs(ch.bond_c_offset))) == [0, 1]            # each chain closes across c


@pytest.mark.parametrize("face, per_layer, spacing", [("110", 4, 4.118), ("1-10", 4, 4.118), ("100", 2, 7.42 / 2),
                                                      ("010", 2, 4.95 / 2)])
def test_a_slab_is_cut_between_whole_chains(tmp_path, face, per_layer, spacing):
    s = cc.read_crystal(write_cif(tmp_path / "pe.cif", pe_rows()))
    sl = cc.chain_slab(s, face, layers=4, n_c=6, n_lateral=2, vacuum=30.0)
    nb = sl.neighbors()
    assert all(len(nb[i]) == (4 if z == 6 else 1) for i, z in enumerate(sl.elements))    # no bond cut
    b = sl.topology["bonds"]["atoms"]
    lengths = np.linalg.norm(sl.cell.minimum_image(sl.positions[b[:, 1]] - sl.positions[b[:, 0]]), axis=1)
    assert lengths.max() < 1.6                                         # chains closed across x at their real length
    m = sl.cell.matrix
    assert np.allclose(m, np.diag(np.diag(m))) and m[0, 0] == pytest.approx(6 * C)
    assert sl.molecule_ids().max() == 4 * per_layer and sl.meta["slab"]["chains_per_layer"] == [per_layer]
    z = np.sort(np.unique(np.round([sl.positions[sl.molecule_ids() == k][:, 2].mean()
                                    for k in range(1, 4 * per_layer + 1)], 2)))
    assert np.diff(z) == pytest.approx(np.full(3, spacing), abs=0.02)  # whole layers, one spacing apart
    assert m[2, 2] == pytest.approx(sl.positions[:, 2].max() + 30.0)


def test_partly_occupied_sites_need_an_arrangement_and_missing_hydrogens_are_refused(tmp_path):
    rows = pe_rows()
    h = [r for r in rows if r[0] == "H00a"][0]
    alt = ("H00aB", "H", h[2] + 0.01, h[3] + 0.01, h[4])
    occ = {"H00a": 0.6, "H00aB": 0.4}
    grp = {"H00a": "A", "H00aB": "B"}
    f = write_cif(tmp_path / "dis.cif", rows + [alt], occ, grp)
    with pytest.raises(cc.CrystalError, match="2 partly occupied sites: H00a .*Choose one arrangement"):
        cc.read_crystal(f)
    assert cc.read_crystal(f, keep="A").n_atoms == 24
    b = cc.read_crystal(f, keep="B")
    assert b.n_atoms == 24 and "H00aB" in b.meta["crystal"]["arrangement_note"]
    with pytest.raises(cc.CrystalError, match="no partly occupied site belongs to arrangement 'C'"):
        cc.read_crystal(f, keep="C")
    g = write_cif(tmp_path / "noh.cif", [r for r in rows if r[0] != "H01b"])
    with pytest.raises(cc.CrystalError, match="hydrogens are not added by guesswork"):
        cc.read_crystal(g)


def test_a_finite_molecule_is_not_a_chain_crystal(tmp_path):
    rows = [("C1", "C", 0.1, 0.1, 0.1), ("H1", "H", 0.1 + 1.09 / A, 0.1, 0.1), ("H2", "H", 0.1 - 0.36 / A, 0.1 + 1.03 / B, 0.1),
            ("H3", "H", 0.1 - 0.36 / A, 0.1 - 0.51 / B, 0.1 + 0.89 / C), ("H4", "H", 0.1 - 0.36 / A, 0.1 - 0.51 / B,
                                                                        0.1 - 0.89 / C)]
    s = cc.read_crystal(write_cif(tmp_path / "ch4.cif", rows))
    with pytest.raises(cc.CrystalError, match="not bonded to its image along c"):
        cc.chains_along_c(s)


def test_a_file_of_two_blocks_unnamed_group_and_deuterium_is_read(tmp_path):
    """Nishiyama et al. 2002's CIF (2026-12-03): an X-ray block without the hydroxyl hydrogens, then a neutron block
    with them as deuterium, a space group named '?', and only its symmetry operations. The first block with complete
    atoms is used, the operations expand it, and deuterium is read as hydrogen. A made-up P2_1 cell, not the paper's."""
    one = [r for r in pe_rows() if r[0].startswith(("C0", "H0"))]       # one chain; -x,-y,z+1/2 makes the other
    shift = [(lab, sym, x + 0.25, y + 0.25, z) for lab, sym, x, y, z in one]

    def block(name, rws):
        out = [f"data_{name}", f"_cell_length_a {A}", f"_cell_length_b {B}", f"_cell_length_c {C}",
               "_cell_angle_alpha 90", "_cell_angle_beta 90", "_cell_angle_gamma 90",
               "_symmetry_space_group_name_H-M ?", "loop_", "_symmetry_equiv_pos_as_xyz", "'x, y, z'",
               "'-x, -y, z+1/2'", "loop_", "_atom_site_label", "_atom_site_type_symbol", "_atom_site_fract_x",
               "_atom_site_fract_y", "_atom_site_fract_z"]
        return out + [f"{lab} {sym} {x % 1:.6f} {y % 1:.6f} {z % 1:.6f}" for lab, sym, x, y, z in rws]

    xray = [r for r in shift if not r[0].endswith("b")]                 # half the hydrogens missing
    neutron = [(lab, "D" if lab.endswith("b") else sym, x, y, z) for lab, sym, x, y, z in shift]
    f = tmp_path / "two.cif"
    f.write_text("\n".join(block("xray", xray) + [""] + block("neutron", neutron)) + "\n", encoding="utf-8")
    assert cc.block_names(f) == ["xray", "neutron"]
    s = cc.read_crystal(f)
    cr = s.meta["crystal"]
    assert cr["block"] == "neutron" and "data_xray: " in cr["block_note"] and "guesswork" in cr["block_note"]
    assert cr["space_group"] == "from its symmetry operations: x,y,z; -x,-y,z+1/2"
    assert "deuterium sites of the file read as hydrogen" in cr["deuterium_note"]
    assert s.n_atoms == 24 and sorted(set(s.elements)) == [1, 6]
    assert [len(x) for x in cc.chains_along_c(s).atoms] == [12, 12]
    with pytest.raises(cc.CrystalError, match="guesswork"):
        cc.read_crystal(f, block="xray")
    with pytest.raises(cc.CrystalError, match="no data block 'other'"):
        cc.read_crystal(f, block="other")
