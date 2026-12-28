import numpy as np
import pytest

from molforge.core.io.lammps_data import read_data, write_data
from molforge.core.model import Cell, TypeRow


def _typed_box(ethanol):
    s = ethanol
    s.perceive_topology()
    labels = ["c3", "c3", "oh", "hc", "hc", "hc", "h1", "h1", "ho"]
    masses = {"c3": 12.01, "oh": 16.0, "hc": 1.008, "h1": 1.008, "ho": 1.008}
    for lab in dict.fromkeys(labels):
        s.types["atom"].get_or_add(TypeRow(lab, (0.1, 3.0), mass=masses[lab]))
    s.set_column("type", np.array([s.types["atom"].index(l) for l in labels], np.int32))
    s.set_column("charge", np.linspace(-0.4, 0.4, 9) - np.linspace(-0.4, 0.4, 9).mean())
    for kind, tk in (("bonds", "bond"), ("angles", "angle"), ("dihedrals", "dihedral")):
        s.types[tk].get_or_add(TypeRow(f"{tk}1", (1.0, 1.0)))
    s.set_impropers([(0, 1, 2, 3)])
    s.types["improper"].get_or_add(TypeRow("i1", (1.1, -1, 2)))
    s.cell = Cell.orthorhombic(20, 21, 22)
    s.atoms["position"] = s.positions + 5.0
    return s


@pytest.mark.parametrize("style", ["full", "molecular", "charge", "atomic"])
def test_round_trip(tmp_path, ethanol, style):
    s = _typed_box(ethanol)
    p = write_data(s, tmp_path / f"data.{style}", style)
    r = read_data(p)
    assert r.n_atoms == s.n_atoms
    assert np.allclose(r.positions, s.positions, atol=1e-6)
    assert r.elements.tolist() == s.elements.tolist()  # elements recovered from masses
    assert r.atoms["type"].tolist() == s.atoms["type"].tolist()
    assert r.types["atom"].labels() == s.types["atom"].labels()
    assert np.allclose(r.cell.matrix, s.cell.matrix)
    if style in ("full", "charge"):
        assert np.allclose(r.atoms["charge"], s.atoms["charge"], atol=1e-6)
    if style in ("full", "molecular"):
        for kind in ("bonds", "angles", "dihedrals", "impropers"):
            assert r.topology[kind]["atoms"].tolist() == s.topology[kind]["atoms"].tolist()


def test_triclinic_header(tmp_path, ethanol):
    s = _typed_box(ethanol)
    s.cell = Cell.from_lammps(0, 20, 0, 20, 0, 20, xy=1.5, xz=-0.5, yz=0.25)
    r = read_data(write_data(s, tmp_path / "data.tri"))
    assert np.allclose(r.cell.matrix, s.cell.matrix)


@pytest.mark.lammps
def test_lammps_reads_our_data_file(tmp_path, ethanol):
    """LAMMPS itself must accept the file (ADR quality bar: writers checked against LAMMPS)."""
    from molforge.core.engine.lammps import validate
    s = _typed_box(ethanol)
    write_data(s, tmp_path / "data.x", "full")
    (tmp_path / "in.protocol").write_text(
        "units real\natom_style full\nbond_style harmonic\nangle_style harmonic\ndihedral_style harmonic\n"
        "improper_style cvff\npair_style lj/cut 8.0\nread_data data.x\npair_coeff * * 0.1 3.0\n"
        "bond_coeff * 300 1.5\nangle_coeff * 50 110\ndihedral_coeff * 1.0 1 2\nimproper_coeff * 1.1 -1 2\nrun 0\n")
    v = validate(tmp_path, "in.protocol")
    assert v.ok, v.errors


def test_neutral_molecules_stay_neutral_in_the_data_file(tmp_path):
    """RESP prints 6 decimals: the ethanol of the user's cluster run summed to -1e-6 e, and 150 copies made
    LAMMPS report a net charge of -0.00015 (2026-11-18). The rounding residual is now spread over the atoms,
    and the data file keeps each molecule's sum."""
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff.charges import ChargeResult, apply
    from molforge.core.io.lammps_data import read_data
    from molforge.core.model.system import Cell
    resp = np.array([-0.251652, 0.516501, -0.709296, 0.064553, 0.064553, 0.064553, -0.081819, -0.081819, 0.414425])
    assert abs(resp.sum() + 1e-6) < 1e-12                               # as RESP returned them
    s = from_smiles("CCO", "ethanol")
    apply(s, ChargeResult(resp, "RESP", ""))
    q = s.atoms["charge"]
    assert abs(s.net_charge()) < 1e-12 and "rounding residual" in s.meta["charges"]["note"]
    assert abs(q[3] - q[4]) < 1e-15                                     # equal atoms stay equal
    apply(s, ChargeResult(resp + 0.01, "RESP", ""))                      # not rounding: left alone, visible
    assert abs(s.net_charge() - (resp.sum() + 0.09)) < 1e-12
    apply(s, ChargeResult(resp, "RESP", ""))
    s.set_column("type", np.zeros(s.n_atoms, int))
    box = s.copy()
    box.cell = Cell.orthorhombic(60, 60, 60)
    rng = np.random.default_rng(0)
    for _ in range(149):
        box.replicate_molecule(s, [s.positions + rng.uniform(0, 55, 3)])
    back = read_data(write_data(box, tmp_path / "data.x", "charge"))
    assert abs(back.atoms["charge"].sum()) < 1e-9                       # 150 neutral molecules, a neutral file
    assert np.abs(back.atoms["charge"] - box.atoms["charge"]).max() < 2e-8
