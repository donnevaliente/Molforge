"""The user's published parameter sets (ADR-0051): ions read as the paper gives them, rigid ions in every stage."""
from pathlib import Path

import numpy as np
import pytest

from molforge.core.ff import paramfile as pf
from molforge.core.protocol import stages as st

FIX = Path(__file__).parent / "fixtures" / "params" / "lipf6_oplsaa.mfparams.toml"


def test_lipf6_reads_as_the_papers_give_it():
    li = pf.species(FIX, "Li+")
    assert li.n_atoms == 1 and float(li.atoms["charge"].sum()) == pytest.approx(1.0)
    eps, sig = li.types["atom"][0].params
    assert eps == pytest.approx(0.01828, abs=1e-6) and sig == pytest.approx(2.12645)   # kJ/mol converted to kcal/mol
    p = pf.species(FIX, "PF6-")
    assert p.n_atoms == 7 and p.n_bonds == 6 and float(p.atoms["charge"].sum()) == pytest.approx(-1.0)
    assert len(p.topology["angles"]["atoms"]) == 15                  # 12 at 90°, 3 at 180°
    assert sorted(r.label for r in p.types["angle"]) == ["F_PF6-P_PF6-F_PF6@180", "F_PF6-P_PF6-F_PF6@90"]
    assert all(r.params[0] == 0.0 for k in ("bond", "angle") for r in p.types[k])     # rigid: exclusions only
    assert p.types["bond"][0].params[1] == pytest.approx(1.560)
    assert p.meta["rigid_bodies"][0]["labels"] == ["F_PF6", "P_PF6"]
    assert p.meta["forcefield"]["plugin"] == "oplsaa" and "jp0362133" in p.meta["forcefield"]["citation"]
    assert p.types["atom"][0].provenance.sha256 == pf.read(FIX)["sha256"]


@pytest.mark.parametrize("change, says", [
    (lambda t: t.replace('citation = "', 'cite = "', 1), "citation is required"),
    (lambda t: t.replace('energy_unit = "kJ/mol"', 'energy_unit = "eV"'), "energy_unit"),
    (lambda t: t.replace('1.34, 3.7400', '1.30, 3.7400'), "sum to"),
    (lambda t: t.replace("rigid = true\n", ""), "needs rigid = true"),
    (lambda t: t.replace('["F", "F_PF6", 1.560, 0.0, 0.0, -0.39, 3.1181, 0.2552]',
                         '["F", "F_PF6", 1.560, 0.0, 0.0, -0.39, 3.0, 0.2552]'), "two different parameter sets"),
])
def test_an_incomplete_or_inconsistent_file_is_refused(tmp_path, change, says):
    f = tmp_path / "x.mfparams.toml"
    f.write_text(change(FIX.read_text(encoding="utf-8")), encoding="utf-8")
    with pytest.raises(pf.ParamFileError, match=says):
        for n in pf.species_names(f):
            pf.species(f, n)


def test_charge_scaling_is_labelled():
    p = pf.species(FIX, "PF6-")
    pf.scale_charges(p, 0.8)
    assert float(p.atoms["charge"].sum()) == pytest.approx(-0.8)
    assert p.meta["charge_scaling"] == 0.8 and "× 0.8" in p.meta["charges"]["method"]
    with pytest.raises(pf.ParamFileError):
        pf.scale_charges(p, 1.5)


def test_a_box_of_rigid_ions_gets_its_groups(tmp_path):
    from molforge.core.build.packmol import combine_forcefields
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.model.system import Cell, System
    li, p = pf.species(FIX, "Li+"), pf.species(FIX, "PF6-")
    box = System("ions")
    combine_forcefields(box, [li, p])
    box.replicate_molecule(li, [li.positions + [5.0, 5.0, 5.0]])
    box.replicate_molecule(p, [p.positions + [12.0, 12.0, 12.0]])
    box.cell = Cell(np.eye(3) * 20.0)
    assert box.meta["rigid_bodies"] and box.meta["param_files"][0]["file"] == FIX.name
    txt = write_params(box, tmp_path / "ions.params").read_text(encoding="utf-8")
    ids = [str(box.types["atom"].index(lb) + 1) for lb in ("F_PF6", "P_PF6")]
    assert f"group           molforge_rigid type {' '.join(ids)}" in txt
    assert "group           molforge_free subtract all molforge_rigid" in txt


def test_every_stage_integrates_rigid_bodies_apart():
    ctx = {"rigid": True, "type_elements": "Li P F", "barostat": "iso"}
    for cls in (st.NVT, st.NPT, st.NVE, st.Minimize):
        s = cls(id="s2")
        lines = s.generate(2, ctx)
        txt = "\n".join(lines)
        assert "all nvt" not in txt and "all npt" not in txt and "all nve" not in txt
        if cls is st.Minimize:
            assert "fix             s2_hold molforge_rigid setforce 0.0 0.0 0.0" in txt and "unfix           s2_hold" in txt
            continue
        assert "unfix           s2_int_rig" in txt
        if cls is st.NPT:
            assert "s2_int molforge_free npt temp" in txt and txt.count("dilate all") == 1
        rig = next(ln for ln in lines if "_rig molforge_rigid" in ln)
        assert ("rigid/small molecule" in rig) if cls is st.NVE else ("rigid/nvt/small molecule temp ${s2_T_start} "
                                                                     "${s2_T_stop} ${s2_Tdamp}" in rig)
        # read back as the same stage (regenerate-and-compare), and the plain box is unchanged
        back = cls.from_block(2, "s2", s.name, lines[1:-1], ctx)
        assert back is not None and back.params == s.params
        assert "molforge_rigid" not in "\n".join(s.generate(2, {**ctx, "rigid": False}))


def test_conductivity_of_independent_ions_equals_nernst_einstein(tmp_path):
    """Independent random walks with known D: σ_EH from the collective charge displacement agrees with σ_NE from the
    ions' D, and both with the formula Σ N q² D / (V k_B T)."""
    from molforge.core.build.packmol import combine_forcefields
    from molforge.core.io.lammps_data import write_data
    from molforge.core.model.system import Cell, System
    from molforge.core.properties import transport as tr
    li, p = pf.species(FIX, "Li+"), pf.species(FIX, "PF6-")
    n, L = 200, 40.0
    box = System("ions")
    combine_forcefields(box, [li, p])
    rng = np.random.default_rng(7)
    box.replicate_molecule(li, [li.positions + rng.uniform(0, L, 3) for _ in range(n)])
    box.replicate_molecule(p, [p.positions + rng.uniform(0, L, 3) for _ in range(n)])
    box.cell = Cell(np.eye(3) * L)
    write_data(box, tmp_path / "data.ions")
    (tmp_path / "in.protocol").write_text("read_data data.ions\n", encoding="utf-8")
    (tmp_path / "log.lammps").write_text(f"MOLFORGE_TRANSPORT_VOLUME {L ** 3}\n", encoding="utf-8")
    D = {"Li": 0.5, "PF6": 1.0}                        # Å²/ps
    frames, dt = 4000, 1.0                             # ps
    steps_ = np.concatenate([np.sqrt(2 * D["Li"] * dt) * rng.standard_normal((frames - 1, n, 3)),
                             np.sqrt(2 * D["PF6"] * dt) * rng.standard_normal((frames - 1, n, 3))], axis=1)
    r = np.concatenate([np.zeros((1, 2 * n, 3)), np.cumsum(steps_, axis=0)])
    with open(tmp_path / "com.dat", "w", encoding="utf-8") as f:
        for k in range(frames):
            f.write(f"{k * 1000} {2 * n}\n")
            f.writelines(f"{m + 1} {x:.5f} {y:.5f} {z:.5f}\n" for m, (x, y, z) in enumerate(r[k]))
    out = tr.conductivity_job(tmp_path, {"T": 298.15}, {"slope_tol": 0.1, "upper_fraction": 0.5})
    expect = n * (tr.E_CHARGE ** 2) * (D["Li"] + D["PF6"]) * 1e-8 / ((L * 1e-10) ** 3 * tr.KB * 298.15) * 10.0
    assert out["sigma_ne"] == pytest.approx(expect, rel=0.05)
    assert out["sigma"] == pytest.approx(expect, rel=0.25)
    assert sorted(round(q, 6) for q in out["species_charges"].values()) == [-1.0, 1.0]
    # the group compares with a project's reference (ADR-0051; LP57: Landesfeind & Gasteiger 2019)
    from molforge.core.project import Project
    from molforge.core.protocol import references
    proj = Project.create(tmp_path / "proj", git=False)
    references.set(proj, "ionic_conductivity", {"sigma_mS_cm": expect, "T_K": 298.15, "sigma_u": 0.1 * expect,
                                                "source": "the formula"})
    g = tr.conductivity_group([out, out], proj)
    assert g["reference"]["difference_pct"] == pytest.approx(100 * (out["sigma"] - expect) / expect)
    assert tr.IonicConductivityModule().checks(g)[-1]["name"] == "reference"
