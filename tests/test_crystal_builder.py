"""The general crystal and surface builder (ADR-0035): reading, kinds, species, supercells with their strain, and the
terminations and slabs of graphite (001), NaCl (100) and (111), alpha-quartz (0001) and urea (001).

Fixtures (tests/fixtures/crystals): urea, neutron at 123 K (Swaminathan and Craven, Acta Cryst. B 40 (1984) 300,
COD 9017316); alpha-quartz (Levien, Prewitt and Weidner, Am. Mineral. 65 (1980) 920); graphite (a = 2.464,
c = 6.711 Å, Trucano and Chen 1975); NaCl (a = 5.6402 Å)."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from molforge.core.build import cleave as cl
from molforge.core.build import crystal as cx

FIX = Path(__file__).parent / "fixtures" / "crystals"


def _read(name):
    return cx.read_crystal(FIX / f"{name}.cif")


@pytest.mark.parametrize("name,kind,formula,sg,density", [
    ("urea_cod9017316", "molecular", "C2H8N4O2", "P-42_1m (113)", 1.364),   # the CIF's _exptl_crystal_density_diffrn
    ("quartz_alpha", "framework", "O6Si3", "P3_221 (154)", 2.646),          # SiO2, Z = 3
    ("graphite", "layered", "C4", "P6_3/mmc (194)", 2.261),
    ("nacl", "ionic", "Cl4Na4", "Fm-3m (225)", 2.163),
])
def test_read_kind_and_density(name, kind, formula, sg, density):
    c = _read(name)
    assert c.kind == kind and c.formula() == formula and c.space_group() == sg
    assert c.density() == pytest.approx(density, rel=2e-3)


def test_quartz_bonds_and_the_origin_of_the_fixture():
    """Si-O 1.605 and 1.614 Å (Levien et al. 1980) and four bonds per Si: the fixture's setting is the right one."""
    c = _read("quartz_alpha")
    bonds, _, _, _ = c.graph()
    d = sorted({round(float(np.linalg.norm((c.frac[j] + s - c.frac[i]) @ c.cell)), 3) for i, j, s in bonds})
    assert d == [1.605, 1.614]
    nb = np.zeros(c.n_atoms, int)
    for i, j, _ in bonds:
        nb[i] += 1
        nb[j] += 1
    assert set(nb[c.z == 14]) == {4} and set(nb[c.z == 8]) == {2}


@pytest.mark.amber
def test_urea_species_and_assembly():
    from molforge.core.workflow import parametrize
    c = cx.supercell(_read("urea_cod9017316"), (2, 2, 2))
    assert c.n_atoms == 128 and len(c.molecules()) == 16 and c.density() == pytest.approx(1.364, rel=2e-3)
    sp = c.species()
    assert sp.counts() == [("urea_cod9017316_2x2x2", 16)] and not sp.problems
    assert sp.molecules[0].meta["smiles"] == "NC(N)=O"
    typed = sp.molecules[0].copy()
    assert parametrize(typed, "gasteiger", allow_analogs=True).ok   # urea: one analog dihedral
    s = cx.assemble(c, sp, [typed])
    assert s.n_atoms == 128 and s.n_bonds == 16 * 7 and abs(s.net_charge()) < 1e-6
    assert len(set(s.atoms["mol"])) == 16
    assert np.allclose(s.cell.matrix, np.diag(np.diag(c.cell)))
    # every molecule at its crystal place: the same atoms, whole, with C=O 1.26 Å (neutron, 123 K)
    co = [np.linalg.norm(s.positions[i] - s.positions[j]) for i, j in s.topology["bonds"]["atoms"]
          if {int(s.atoms["element"][i]), int(s.atoms["element"][j])} == {6, 8}]
    assert len(co) == 16 and np.allclose(co, co[0]) and 1.24 < co[0] < 1.28


def test_supercells_and_the_near_orthogonal_strain():
    g = _read("graphite")
    best = cx.near_orthogonal(g)[0]
    assert best.cells == 2 and best.strain == pytest.approx(0.0, abs=1e-9)
    assert sorted(round(x, 3) for x in best.lengths) == [2.464, 4.268, 6.711]
    o = cx.orthogonalise(g, best)
    assert np.allclose(o.cell, np.diag(np.diag(o.cell))) and o.density() == pytest.approx(g.density(), rel=1e-9)
    assert cx.ortho_strain(g.cell)[0] > 0.2                      # 120° → 90° is no small strain
    # an 89° cell: the strain is about cos(89°)/2 and is stated when accepted
    a = np.array([[10.0, 0, 0], [13.0 * math.cos(math.radians(89)), 13.0 * math.sin(math.radians(89)), 0],
                  [0, 0, 11.0]])                                 # unequal edges: no exactly rectangular supercell
    st, dv = cx.ortho_strain(a)
    assert st == pytest.approx(math.cos(math.radians(89)) / 2, rel=0.05) and dv > 0
    m = cx.Crystal("tilted", np.array([6, 6]), np.array([[0.1, 0.1, 0.1], [0.6, 0.6, 0.6]]), a)
    cand = cx.near_orthogonal(m, max_strain=0.01)[0]
    o2 = cx.orthogonalise(m, cand)
    assert cand.strain == pytest.approx(st, rel=1e-6) and f"{100 * st:.2f} %" in o2.meta["strain"]


def test_poscar_and_extxyz_read_the_same_crystal(tmp_path):
    import ase.io
    g = _read("quartz_alpha")
    for f, fmt in (("POSCAR", "vasp"), ("q.extxyz", "extxyz")):
        ase.io.write(tmp_path / f, g.ase(), format=fmt)
        r = cx.read_crystal(tmp_path / f)
        assert r.space_group() == g.space_group() and r.density() == pytest.approx(g.density(), rel=1e-6)


def test_miller_indices_forms():
    assert cl._hkl("001") == (0, 0, 1) and cl._hkl("1-10") == (1, -1, 0) and cl._hkl((2, 2, 0)) == (1, 1, 0)
    assert cl._hkl("0001") == (0, 0, 1) and cl._hkl("1 0 -1 0") == (1, 0, 0)
    with pytest.raises(cl.CleaveError):
        cl._hkl("1 1 1 1")


def _check_slab(s, vacuum):
    m = s.cell.matrix
    assert m[0, 1] == m[0, 2] == m[1, 2] == 0 and m[2, 0] == m[2, 1] == 0          # a on x, b in xy, c on z
    assert s.positions[:, 2].min() == pytest.approx(0, abs=1e-9)
    assert m[2, 2] == pytest.approx(s.positions[:, 2].max() + vacuum)


def test_graphite_001():
    g = _read("graphite")
    T = cl.terminations(g, "001", layers=2)
    assert len(T.terms) == 1 and T.route == "pymatgen"
    t = T.terms[0]
    assert t.bonds_cut_nm2 == pytest.approx(0, abs=1e-9) and t.symmetric and not t.polar
    s, rep = cl.cleave(g, "001", layers=2, repeats=(3, 3), terms=T, vacuum=20)
    _check_slab(s, 20)
    sheets = sorted({round(z, 2) for z in s.positions[:, 2]})
    assert np.allclose(np.diff(sheets), 6.711 / 2, atol=0.01)                   # 3.355 Å between graphene sheets
    nb = np.bincount(np.asarray(s.topology["bonds"]["atoms"]).ravel(), minlength=s.n_atoms)
    assert set(nb) == {3} and "exact" in rep["notes"][0]                       # sp2 everywhere, rectangular exactly


def test_nacl_100_nonpolar_and_111_polar():
    c = _read("nacl")
    t = cl.terminations(c, "100").terms
    assert len(t) == 1 and t[0].symmetric and not t[0].polar and t[0].stoichiometric
    T = cl.terminations(c, "111")
    assert all(x.polar and not x.symmetric for x in T.terms)                   # Tasker type 3
    assert {T.terms[0].top, T.terms[0].bottom} == {"Na4", "Cl4"}
    with pytest.raises(cl.CleaveError, match="net formal charge"):
        cl.cleave(c, "111", terms=T)
    s, rep = cl.cleave(c, "111", symmetric=False, terms=T)
    assert rep["termination"]["polar"] and abs(rep["termination"]["dipole_D_nm2"]) > 10


def test_quartz_0001_cuts_one_bond_per_surface_cell():
    """Each layer of Si is joined to the next by Si-O bonds; the best (0001) cut breaks one per surface cell
    (√3/2 a² = 20.92 Å²): 4.78 per nm² on each face. The slab keeps every other Si fourfold."""
    q = _read("quartz_alpha")
    T = cl.terminations(q, "0001", layers=3)
    best = T.terms[0]
    area = math.sqrt(3) / 2 * 4.916 ** 2
    assert best.symmetric and not best.polar and best.stoichiometric
    assert best.bonds_cut_nm2 == pytest.approx(100 / area, rel=1e-3)
    s, _ = cl.cleave(q, "0001", layers=3, repeats=(1, 1), terms=T)
    nb = np.bincount(np.asarray(s.topology["bonds"]["atoms"]).ravel(), minlength=s.n_atoms)
    si = np.asarray(s.atoms["element"]) == 14
    n_cells = round(np.linalg.det(s.cell.matrix[:2, :2]) / area)
    assert np.sum(4 - nb[si]) == 2 * n_cells                                    # one dangling bond per cell per face


def test_urea_001_molecules_whole_and_hbonds_cut():
    u = _read("urea_cod9017316")
    T = cl.terminations(u, "001", layers=2)
    assert T.route == "molecular" and len(T.terms) == 2
    best = T.terms[0]
    area = 5.584 ** 2
    assert best.hbonds_cut_nm2 * area / 100 == pytest.approx(4, abs=1e-6)        # 4 per surface cell (8 for the other)
    assert T.terms[1].hbonds_cut_nm2 * area / 100 == pytest.approx(8, abs=1e-6)
    assert all(t.symmetric and not t.polar for t in T.terms)                     # -4 along c turns half of them over
    s, rep = cl.cleave(u, "001", layers=2, repeats=(2, 2), terms=T, vacuum=25)
    _check_slab(s, 25)
    assert s.n_atoms == 2 * 2 * 4 * 8 and s.n_bonds == 16 * 7
    assert len(set(s.atoms["mol"])) == 16 and rep["route"] == "molecular"


def test_a_cleaved_slab_goes_to_the_interface_builder():
    from molforge.core.build.interface import unwrap_slab
    s, _ = cl.cleave(_read("urea_cod9017316"), "110", layers=2, repeats=(2, 1))
    f, lo, hi = unwrap_slab(s)
    assert hi - lo < 0.9


def test_chain_crystal_reader_still_refuses_missing_hydrogens(tmp_path):
    from molforge.core.build import chain_crystal as cc
    f = tmp_path / "noh.cif"
    f.write_text((FIX / "urea_cod9017316.cif").read_text().replace("H1 0.25570", "#H1 0.25570"))
    with pytest.raises(cc.CrystalError, match="hydrogens are not added"):
        cc.read_crystal(f)


def test_layers_match_and_stack():
    from molforge.core.build import layers as ly
    g, _ = cl.cleave(_read("graphite"), "001", layers=1, vacuum=10)
    n, _ = cl.cleave(_read("nacl"), "100", layers=1, vacuum=10)
    best = ly.match([g, n], max_strain=0.03, max_cells=16)[0]
    assert best.strains[0] == 0 and 0 < best.strains[1] <= 0.03
    a_g = abs(np.linalg.det(ly.lateral(g))) * best.cells[0]
    assert best.area_nm2 * 100 == pytest.approx(a_g, rel=1e-9)
    r = ly.stack([g, n], best, gaps=3.4, vacuum=20)
    s = r.system
    assert s.n_atoms == g.n_atoms * best.cells[0] + n.n_atoms * best.cells[1]
    nb = np.bincount(np.asarray(s.topology["bonds"]["atoms"]).ravel(), minlength=s.n_atoms)
    assert set(nb[np.asarray(s.atoms["element"]) == 6]) == {3}                    # graphene intact
    zc = s.positions[np.asarray(s.atoms["element"]) == 6, 2]
    zn = s.positions[np.asarray(s.atoms["element"]) != 6, 2]
    assert zn.min() - zc.max() == pytest.approx(3.4, abs=1e-6)
    assert s.cell.matrix[2, 2] == pytest.approx(s.positions[:, 2].max() + 20)
    assert "strained" in r.notes[0]


@pytest.mark.amber
def test_layers_keep_a_typed_molecular_slab_typed():
    from molforge.core.build import layers as ly
    from molforge.core.workflow import parametrize
    u = _read("urea_cod9017316")
    T = cl.terminations(u, "001", layers=1)
    slab, _ = cl.cleave(u, "001", layers=1, vacuum=10, terms=T)
    sp = T.info["species"]
    t = sp.molecules[0].copy()
    assert parametrize(t, "gasteiger", allow_analogs=True).ok
    typed = cl.assemble_slab(slab, sp, [t])
    m = ly.match([typed, typed], max_cells=4)
    two = next(x for x in m if x.cells == [2, 2])
    r = ly.stack([typed, typed], two, gaps=3.0, vacuum=10)
    s = r.system
    assert s.n_atoms == 4 * typed.n_atoms and len(set(s.atoms["mol"])) == 4 * len(set(typed.atoms["mol"]))
    assert len(s.types["atom"]) == len(typed.types["atom"]) and abs(s.net_charge()) < 1e-6
    assert s.n_bonds == 4 * typed.n_bonds
