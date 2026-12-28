"""Cohesive energy density (ADR-0031 §1; user 2026-12-03): a pure liquid through LAMMPS with its gas phase here,
checked against its own ΔHvap; a mixture's arithmetic with known numbers; a crosslinked network refused."""
from __future__ import annotations

import math

import numpy as np
import pytest

from molforge.core import benchmark as bm
from molforge.core import properties as props
from molforge.core.properties import cohesive_energy as ce
from molforge.core.protocol.properties import CohesiveEnergy, LiquidValidation
from molforge.core.protocol.script import Settings

ST = Settings(styles=["units           real", "atom_style      full", "pair_style      lj/cut 8.0"],
              data_file="d.data", params_file="p.params")


def test_a_network_is_refused_and_the_job_is_liquid_validations():
    with pytest.raises(KeyError, match="needs separable molecules"):
        CohesiveEnergy().jobs(ST, {"network": True})
    (j,) = CohesiveEnergy().jobs(ST, liquid="methanol")
    (lv,) = LiquidValidation().jobs(ST, liquid="methanol")
    s = j.script()
    assert "cohesive energy density at 298.15 K" in s and "# protocol: cohesive_energy v1" in s
    assert s.split("#== stage 1")[1] == lv.script().split("#== stage 1")[1]        # the same stages


def test_a_mixtures_cohesive_energy_sums_each_species_gas_phase(tmp_path, monkeypatch):
    """10 A + 20 B: E_coh = 10·E_A + 20·E_B − E_liq; V from the box mass and density."""
    base = {"problems": [], "n_molecules": 30,
            "liquid": {"density": {"mean": 1.0, "se": 0.001},
                       "e_liq_per_molecule": {"mean": -12.0, "se": 0.01}}}
    monkeypatch.setattr(ce, "liquid_job", lambda *a, **k: base)
    gas = {"A": {"mean": -1.0, "se": 0.02}, "B": {"mean": 2.0, "se": 0.03}}
    monkeypatch.setattr(ce, "gas_candidates", lambda folder, name, rep, root="": [name])
    monkeypatch.setattr(ce, "gas_result", lambda c: {"e_gas": gas[c]})
    monkeypatch.setattr(ce, "box_mass_amu", lambda folder: 3000.0)
    run = {**CohesiveEnergy().values(species="A:10,B:20"), "replica": 1}
    r = ce.cohesive_job(tmp_path, run, {})
    e_coh = 10 * -1.0 + 20 * 2.0 - (-12.0 * 30)                   # 390 kcal/mol per box
    assert r["e_coh_kcal"][0] == pytest.approx(e_coh)
    ced = e_coh * 4184.0 / (3000.0 / 1.0)                          # J/cm³: per mole of boxes over cm³ per mole of boxes
    assert r["ced_J_cm3"][0] == pytest.approx(ced) and r["delta_MPa05"][0] == pytest.approx(math.sqrt(ced))
    assert r["e_coh_kcal"][1] == pytest.approx(math.sqrt((10 * 0.02) ** 2 + (20 * 0.03) ** 2 + (0.01 * 30) ** 2))
    bad = ce.cohesive_job(tmp_path, {**run, "species": "A:10,B:10"}, {})
    assert "the species add up to 20 molecules; the box has 30" in bad["problems"]
    g = props.module("cohesive_energy").summary(None, [r])
    assert g["ced_J_cm3"][0] == pytest.approx(ced)
    assert any("lower bound" in c["text"] for c in g["checks"])


@pytest.mark.amber
@pytest.mark.packmol
@pytest.mark.lammps
def test_a_pure_liquid_runs_and_its_ced_agrees_with_its_heat_of_vaporisation(tmp_path, monkeypatch):
    """30 methanol molecules (Gasteiger), lengths shrunk, as the liquid validation test: CED·M/ρ = ΔHvap − RT."""
    from molforge.core import workflow as wf
    from molforge.core.build.packmol import PackSpec, pack
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.engine import lammps as engine
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.lammps_data import write_data
    from molforge.core.properties import liquid
    mol = from_smiles("CO", "methanol")
    wf.parametrize(mol, "gasteiger", workdir=tmp_path / "ff")
    box = pack([PackSpec(mol, 30)], density_g_cm3=0.7, seed=5, name="meoh", workdir=tmp_path / "pack").system
    run = tmp_path / "results" / "run1"
    run.mkdir(parents=True)
    write_data(box, run / "data.liquid", "full")
    write_params(box, run / "ff.params")
    st = Settings(styles=bm._styles(box), data_file="data.liquid", params_file="ff.params")
    given = {"nvt_ps": 2.0, "min_ns": 0.004, "max_ns": 0.008, "block_ps": 2.0, "tol": 0.5, "prod_ns": 0.004,
             "liquid": "methanol"}
    (job,) = CohesiveEnergy().jobs(st, **given)
    (run / "in.protocol").write_text(job.script().replace("${s3_thermo_every}", "100"), encoding="utf-8", newline="\n")
    r = engine.run(run, "in.protocol", accel="cpu", threads=2)
    assert r.returncode == 0 and not r.errors, r.errors[:3]
    monkeypatch.setattr(bm, "GAS_EQUIL_PS", 1)
    monkeypatch.setattr(bm, "GAS_NS", 0.004)
    liquid.run_gas_here({"methanol": mol}, tmp_path / "results" / "gas_local", T=298.15, replicas=1)
    rec = {"id": "cohesive_energy", "job": "liquid", "replica": 1, "settings": CohesiveEnergy().values(**given)}
    a = props.module("cohesive_energy").analyse(run, rec)
    assert not a["problems"], a["problems"]
    lv = props.module("liquid_validation").analyse(run, {"id": "liquid_validation", "job": "liquid", "settings": {
        **LiquidValidation().values(**{k: v for k, v in given.items()}), "replica": 1}})
    rt = liquid.R_KCAL * 298.15
    per_mol = a["ced_J_cm3"][0] / 4184.0 * (a["mass_amu"] / 30) / a["density"]["mean"]          # kcal/mol
    assert per_mol == pytest.approx(lv["dhvap_kcal"]["mean"] - rt, rel=1e-6)
    assert np.isfinite(a["delta_MPa05"][0]) and a["delta_MPa05"][0] > 0


@pytest.mark.amber
@pytest.mark.packmol
def test_the_gas_phase_molecules_come_from_the_packed_box_in_its_packing_order(tmp_path):
    """The window's gas phase (user 2026-12-03): the settings name the species, one molecule of each is cut from the
    packed box with its types and charges, a mixture's counts must be the box's, and the runs go to jobs/gas_local."""
    from molforge.core import workflow as wf
    from molforge.core.build.packmol import PackSpec, pack
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.project import Project
    from molforge.core.properties import liquid
    a, b = from_smiles("CO", "methanol"), from_smiles("CCO", "ethanol")
    for m in (a, b):
        wf.parametrize(m, "gasteiger", workdir=tmp_path / m.name)
    box = pack([PackSpec(a, 5), PackSpec(b, 4)], density_g_cm3=0.5, seed=3, name="mix", workdir=tmp_path / "p").system
    assert liquid.gas_species({"liquid": "methanol"}) == {"methanol": None}
    assert liquid.gas_species({"species": "meoh:5, etoh:4"}) == {"meoh": 5, "etoh": 4}
    with pytest.raises(ValueError, match="name the liquid in the settings"):
        liquid.gas_species({"liquid": ""})
    mols = liquid.gas_molecules(box, {"species": "meoh:5,etoh:4"})
    assert list(mols) == ["meoh", "etoh"] and [m.n_atoms for m in mols.values()] == [6, 9]
    assert mols["etoh"].cell is None and mols["etoh"].net_charge() == pytest.approx(b.net_charge(), abs=1e-9)
    assert list(mols["etoh"].atoms["gaff_type"]) == list(b.atoms["gaff_type"])
    with pytest.raises(ValueError, match="2 molecules in the settings; the box packed 4 of ethanol"):
        liquid.gas_molecules(box, {"species": "meoh:5,etoh:2"})
    with pytest.raises(ValueError, match="the box holds 2.*give the mixture's species"):
        liquid.gas_molecules(box, {"liquid": "methanol"})
    proj = Project.create(tmp_path / "proj", "proj")
    root = liquid.gas_root(proj)
    assert root == proj.path("jobs", "gas_local")
    assert [(r["name"], r["replica"], r["result"]) for r in liquid.gas_status(root, ["meoh"], 2)] == \
        [("meoh", 1, None), ("meoh", 2, None)]
    run = proj.path("jobs", "job1")                    # a job folder: its gas phase is found beside it
    assert liquid.gas_dir(root, "meoh", 2) / "log.gas" in liquid.gas_candidates(run, "meoh", 2)
