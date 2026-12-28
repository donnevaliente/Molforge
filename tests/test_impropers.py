"""Physical check of the improper path (advisor): planar benzene must have ~zero improper energy.

GAFF impropers are cvff K d n with d = -1, n = 2: E = K[1 - cos 2phi] = 0 at planarity. A sign error
(d = +1) would give 2K per improper, ~13 kcal/mol for benzene's six ca-ca-ca-ha impropers.
"""
import re

import pytest

pytestmark = [pytest.mark.amber, pytest.mark.lammps]


def _eimp(tmp_path, flip_sign=False):
    from molforge.core import tools
    from molforge.core.build.optimize import optimize
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.engine.lammps import validate  # noqa: F401  (ensures LAMMPS present)
    from molforge.core.ff import charges as ch
    from molforge.core.ff.gaff import assign_gaff
    from molforge.core.ff.lammps_params import style_block, write_params
    from molforge.core.io.lammps_data import write_data
    from molforge.core.model import Cell

    s = from_smiles("c1ccccc1", "benzene")
    optimize(s, "mmff94", steps=2000)
    r = assign_gaff(s, "gaff2", workdir=tmp_path / "ff")
    assert r.ok, [str(i) for i in r.issues]
    assert len(s.topology["impropers"]["atoms"]) == 6
    ch.apply(s, ch.gasteiger(s))
    if flip_sign:
        for row in s.types["improper"]:
            k, d, n = row.params
            row.params = (k, -d, n)
    s.atoms["position"] = s.positions - s.positions.mean(0) + 15.0
    s.cell = Cell.orthorhombic(30, 30, 30)
    write_data(s, tmp_path / "data.b")
    write_params(s, tmp_path / "b.params")
    styles = "\n".join("pair_style      lj/cut/coul/cut 10.0" if ln.startswith("pair_style") else ln
                       for ln in style_block(s) if not ln.startswith("kspace_style"))
    (tmp_path / "in.b").write_text(styles + "\nread_data data.b\ninclude b.params\n"
                                   "thermo_style custom step pe ebond eangle edihed eimp\nrun 0\n")
    out = tools.run([tools.lammps().require(), "-in", "in.b", "-log", "none", "-nocite"], cwd=tmp_path, timeout=120)
    rows = [l.split() for l in out.stdout.splitlines() if re.match(r"^\s*0\s+[-\d.]", l)]
    assert rows, out.stdout[-1500:]
    return float(rows[-1][5])


def test_planar_benzene_has_zero_improper_energy(tmp_path):
    assert abs(_eimp(tmp_path)) < 0.05


def test_wrong_sign_would_be_detected(tmp_path):
    assert _eimp(tmp_path, flip_sign=True) > 10.0   # 6 impropers × 2 × 1.1 kcal/mol ≈ 13.2
