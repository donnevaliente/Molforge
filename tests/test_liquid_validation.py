"""Liquid validation (ADR-0028 §7): the charge benchmark as a property module. The protocol writes the benchmark's
equilibration rule; a small methanol box runs through LAMMPS and is analysed with its gas phase run here; and the
seven liquids' stored task folders reproduce docs/benchmark.md (from the local .demo project, which is not in git:
skipped without it)."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from molforge.core import benchmark as bm
from molforge.core import properties as props
from molforge.core.protocol.properties import LiquidValidation
from molforge.core.protocol.script import Protocol, Settings

ROOT = Path(__file__).parents[1]
DEMO = ROOT / ".demo" / "charge_benchmark" / "results"


def _settings() -> Settings:
    return Settings(styles=["units           real", "atom_style      full", "pair_style      lj/cut/coul/long 10.0",
                            "kspace_style    pppm 1.0e-4"], data_file="data.liquid", params_file="ff.params")


def test_the_protocol_writes_the_benchmarks_equilibration_rule():
    (job,) = LiquidValidation().jobs(_settings())
    text = job.script()
    for marker in ("MOLFORGE_EQUIL_BLOCK", "MOLFORGE_EQUILIBRATED step $(step) time_ps $(time)",
                   "MOLFORGE_EQUIL_NOT_CONVERGED", "MOLFORGE_PRODUCTION_DONE"):
        assert marker in text, marker
    assert "thermo_style    custom step time temp press pe ke etotal density vol" in text
    assert "jump SELF s3_settled" in text and "label           s3_settled" in text
    # the minimum NPT period runs in block-length pieces, so PPPM is set up again as the box shrinks: in one long
    # run a UFF liquid packed at low density shrank by a third and LAMMPS stopped with "Out of range atoms"
    assert "variable        s3_m loop ${s3_nmin}" in text and "jump            SELF s3_min" in text
    assert "run             ${s3_min_ns_n}" not in text
    assert job.ns["md"] == pytest.approx(0.020 + bm.EQUIL_MAX_NS + bm.PROD_NS)     # costed at the NPT cap
    back = Protocol.from_script(text)                                                # a stage MolForge recognises
    assert [b.kind for b in back.blocks] == ["minimize", "nvt", "settle_produce"]
    assert back.blocks[2].params["block_ps"] == bm.BLOCK_PS and back.blocks[2].params["tol"] == bm.EQUIL_TOL
    v = LiquidValidation().values()
    assert (v["min_ns"], v["max_ns"], v["prod_ns"]) == (bm.EQUIL_MIN_NS, bm.EQUIL_MAX_NS, bm.PROD_NS)


def test_without_a_sourced_reference_nothing_is_compared(tmp_path):
    m = props.module("liquid_validation")
    r = {"kind": "liquid", "task": {"liquid": "", "T": 300.0, "replica": 1}, "problems": [], "liquid": {
        "density": {"mean": 0.8, "se": 0.001, "window": [0, 1], "n_samples": 100}}, "equilibration_converged": True}
    g = m.summary(None, [r, {**r, "task": {**r["task"], "replica": 2}}])
    assert g["checks"][0]["name"] == "reference" and g["checks"][0]["outcome"] == "none"
    assert "z" not in g["density"] and "deviation_percent" not in g["density"]


@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.slow
def test_a_small_box_runs_and_is_analysed_with_its_gas_phase_here(tmp_path, monkeypatch):
    """30 methanol molecules (Gasteiger), every length shrunk: the protocol's job runs through LAMMPS, the gas phase
    runs here, and the module gives the density and ΔHvap against the benchmark's reference."""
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
    st = Settings(styles=bm._styles(box), data_file="data.liquid", params_file="ff.params")   # as the benchmark
    given = {"nvt_ps": 2.0, "min_ns": 0.004, "max_ns": 0.008, "block_ps": 2.0, "tol": 0.5, "prod_ns": 0.004,
             "liquid": "methanol"}
    (job,) = LiquidValidation().jobs(st, **given)
    script = job.script().replace("${s3_thermo_every}", "100")                       # more samples, same stage
    (run / "in.protocol").write_text(script, encoding="utf-8", newline="\n")
    r = engine.run(run, "in.protocol", accel="cpu", threads=2)
    assert r.returncode == 0 and not r.errors, r.errors[:3]
    monkeypatch.setattr(bm, "GAS_EQUIL_PS", 1)
    monkeypatch.setattr(bm, "GAS_NS", 0.004)
    gas = liquid.run_gas_here({"methanol": mol}, tmp_path / "results" / "gas_local", replicas=1)
    assert gas[("methanol", 1)]["sampled_ps"] > 3
    m = props.module("liquid_validation")
    rec = {"id": "liquid_validation", "job": "liquid", "settings": {**LiquidValidation().values(**given),
                                                                    "replica": 1}, "charges": "Gasteiger"}
    a = m.analyse(run, rec)
    assert not a["problems"], a["problems"]
    assert a["n_molecules"] == 30 and a["equilibration_converged"] and a["equilibrated_at_ps"] is not None
    assert 0.3 < a["liquid"]["density"]["mean"] < 1.3 and np.isfinite(a["dhvap_kj"]["mean"])
    g = m.summary(None, [a])
    assert g["reference"]["name"] == "methanol" and "z" in g["density"] and g["labels"]["charges"] == "Gasteiger"
    assert [c["name"] for c in g["checks"]][:2] == ["density against the reference", "ΔHvap against the reference"]


# --------------------------------------------------------------------------- reference case: docs/benchmark.md
# liquid: ρ ± SE (g/cm³), dev %, z; ΔHvap ± SE (kJ/mol), dev %, z; <E_pot,gas> ± SE (kcal/mol); NPT until settled (ps)
DOC = {
    "methanol": (0.7528, 0.0004, -4.37, -58, 38.19, 0.06, 1.0, 6, 4.010, 0.014, [1500, 1750, 1500]),
    "ethanol": (0.7798, 0.0003, -0.71, -10, 43.66, 0.08, 2.8, 15, -19.609, 0.019, [1500, 1750, 2000]),
    "acetone": (0.7873, 0.0003, 0.32, 7, 34.65, 0.08, 10.8, 42, -4.348, 0.019, [1500, 1250, 1500]),
    "ethyl_acetate": (0.9106, 0.0002, 1.80, 43, 41.93, 0.11, 17.5, 57, -59.997, 0.026, [1250, 1250, 2250]),
    "dimethyl_disulfide": (1.0379, 0.0004, -1.26, -34, 35.81, 0.09, -6.2, -27, -0.181, 0.021, [1250, 2000, 1250]),
    "diethylamine": (0.7179, 0.0002, 2.65, 25, 33.91, 0.12, 7.8, 20, -33.953, 0.028, [1500, 3000, 1750]),
    "benzophenone_imine": (1.0836, 0.0005, 0.33, 0.7, 80.56, 0.15, 6.4, 5, 52.432, 0.032, [1500, 2500, 1750]),
}
# polarisation-corrected ΔHvap ± SE, dev % (docs/benchmark.md, from docs/benchmark_polarisation.json)
CORRECTED = {"methanol": (34.68, 0.07, -8.3), "ethanol": (42.03, 0.09, -1.0), "acetone": (33.84, 0.08, 8.2),
             "ethyl_acetate": (41.18, 0.11, 15.4), "dimethyl_disulfide": (35.40, 0.09, -7.3),
             "diethylamine": (32.67, 0.12, 3.8), "benzophenone_imine": (79.24, 0.15, 4.7)}


@pytest.mark.skipif(not (DEMO / "20261118-205314-b31ae0" / "t01" / "log.lammps").exists(),
                    reason="needs the local charge-benchmark project's results")
def test_the_seven_liquids_come_out_as_reported():
    m = props.module("liquid_validation")
    pol = str(ROOT / "docs" / "benchmark_polarisation.json")
    groups = {}
    for job in ("20261118-205314-b31ae0", "20261119-000144-10e1dd"):
        res: dict[str, list] = {}
        for d in sorted((DEMO / job).glob("t[0-9][0-9]")):
            task = json.loads((d / "task.json").read_text(encoding="utf-8"))
            rec = {"id": "liquid_validation", "task": task, "charges": task["charges"]["method"]}
            res.setdefault(task["liquid"], []).append(m.analyse(d, rec) | {"replica": task["replica"]})
        groups.update({k: m.summary(None, v, {"polarisation": pol}) for k, v in res.items()})
        old = bm.summarise(DEMO / job, DEMO / "gas_local")             # the benchmark's own entry point agrees
        for k, row in old["liquids"].items():
            assert row["density"]["mean"] == groups[k]["density"]["mean"] and row["dhvap"] == {
                kk: vv for kk, vv in groups[k]["dhvap"].items()}
    assert set(groups) == set(DOC)
    for k, (rho, rse, rdev, rz, dh, dse, ddev, dz, eg, ese, settled) in DOC.items():
        g = groups[k]
        d, h = g["density"], g["dhvap"]
        assert (round(d["mean"], 4), round(d["se"], 4), round(d["deviation_percent"], 2)) == (rho, rse, rdev), k
        assert round(d["z"], 1 if abs(rz) < 1 else 0) == rz, (k, d["z"])
        assert (round(h["mean"], 2), round(h["se"], 2), round(h["deviation_percent"], 1)) == (dh, dse, ddev), k
        assert round(h["z"]) == dz, (k, h["z"])
        assert (round(g["e_gas_kcal"]["mean"], 3), round(g["e_gas_kcal"]["se"], 3)) == (eg, ese), k
        assert g["equilibrated_at_ps"] == settled, k
        c = g["dhvap_polarisation_corrected"]
        assert (round(c["mean"], 2), round(c["se"], 2), round(c["deviation_percent"], 1)) == CORRECTED[k], k
        assert g["labels"]["replicas"] == 3 and g["labels"]["molecules"] == [500]
        assert g["labels"]["charges"].startswith("RESP HF/6-31G*")
    assert groups["diethylamine"]["not_settled_replicas"] == [2]
    assert any(c["name"] == "equilibration" and c["outcome"] == "warning" for c in groups["diethylamine"]["checks"])
    assert groups["benzophenone_imine"]["reference"]["rho_u_basis"].startswith("not stated by the source")
    assert all(c["outcome"] == "differs" for c in groups["methanol"]["checks"][:2])
    assert groups["benzophenone_imine"]["checks"][0]["outcome"] == "agrees"            # density z +0.7


def test_project_liquid_reference_keeps_the_dhvap_temperature_and_says_so(tmp_path):
    """A liquid that is not a benchmark liquid takes its reference from system/references.json; a ΔHvap measured at
    another temperature is kept with its own T, and the report says the comparison is approximate (ADR-0043 liquids:
    HMDSO's and trimethyl borate's ΔHvap are near 315-319 K)."""
    import pytest as _pt

    from molforge.core.project import Project
    from molforge.core.properties import liquid as lq
    from molforge.core.protocol import references
    proj = Project.create(tmp_path / "p", git=False)
    with _pt.raises(ValueError, match="density_g_cm3 or dhvap_kJ_mol"):
        references.set(proj, "liquid", {"name": "x", "T_K": 298.15, "source": "s"})
    references.set(proj, "liquid", {"name": "HMDSO", "T_K": 298.15, "density_g_cm3": 0.76, "dhvap_kJ_mol": 36.9,
                                    "dhvap_T_K": 315.0, "source": "d-src", "dhvap_source": "h-src"})
    ref = lq.reference("", proj)
    assert ref["dhvap_T"] == 315.0 and ref["rho_source"] == "d-src" and ref["dhvap_source"] == "h-src"
    row = {"name": "HMDSO", "T": 298.15, "completed": 1, "replicas": 1, "dhvap_exp_T": 315.0,
           "dhvap": {"mean": 40.0, "se": 0.5, "deviation_percent": 8.4, "z": 6.0}}
    assert "measured ΔHvap is at 315 K" in lq._text(row)
    row["dhvap_exp_T"] = 298.15
    assert "approximate" not in lq._text(row)



@pytest.mark.skipif(not DEMO.is_dir(), reason="the local .demo charge benchmark is not in git")
def test_a_protocol_replica_that_did_not_settle_is_named_by_its_result_replica():
    """A protocol run's replica is on the result, not in its task (a benchmark task's task.json has it): the summary
    named the unsettled replicas from task['replica'] and stopped on protocol runs (UFF benzene, 2026-12-13)."""
    m = props.module("liquid_validation")
    res = []
    for d in sorted((DEMO / "20261118-205314-b31ae0").glob("t[0-9][0-9]")):
        task = json.loads((d / "task.json").read_text(encoding="utf-8"))
        if task["liquid"] != "diethylamine":
            continue
        rep = task.pop("replica")                                    # as a protocol run records it
        res.append(m.analyse(d, {"id": "liquid_validation", "task": task}) | {"replica": rep})
    g = m.summary(None, res, {})
    assert g["not_settled_replicas"] == [2]
