"""The Sorption property module (ADR-0039 §7): a returned bundle's runs read, replicas combined per pressure, a
reference laid over the result with the difference per pressure, and the curves the Property panel draws."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from molforge.core import properties as props
from molforge.core.properties.base import NeedsMissing
from molforge.core.properties.sorption import is_sorption_folder

CELLS = 12


def sorption_bundle(root: Path, loadings=(2.0, 10.0), pressures=(1.0, 10.0), replicas=2, drift_at=None) -> Path:
    """A returned bundle's folder: runs/pNN_rM with meta.json, samples.txt (step, N, U) and .exit 0. The loading is
    stationary (per cell) unless ``drift_at`` names a point whose loading still climbs."""
    rng = np.random.default_rng(7)
    for i, (P, n) in enumerate(zip(pressures, loadings)):
        for r in range(1, replicas + 1):
            d = root / "runs" / f"p{i:02d}_r{r}"
            d.mkdir(parents=True)
            meta = {"sorbate": "ch4", "framework": "TraPPE-zeo", "framework_source": "test", "framework_checked": False,
                    "volume_A3": 63984.3, "framework_mass": 69215.6, "framework_density": 1796.3, "cells": CELLS,
                    "cutoff": 14.0, "tail": True, "kind": "gcmc", "T": 308.0, "P_bar": P, "phi": 0.99, "gas": "ch4",
                    "seed": 100 * i + r, "replica": r, "pore_volume_A3": None, "steps": 20000, "sample": 20}
            (d / "meta.json").write_text(json.dumps(meta), encoding="utf-8")
            N = n * CELLS + rng.normal(0, 2.0, 1001)
            if drift_at == i:
                N = N * np.linspace(0.6, 1.0, 1001)
            N = np.maximum(0, np.round(N))
            U = -4.0 * N + rng.normal(0, 3.0, 1001)
            np.savetxt(d / "samples.txt", np.column_stack([np.arange(1001) * 20, N, U]), header="step N U(kcal/mol)")
            (d / ".exit").write_text("0\n")
    return root


def _reference(path: Path) -> Path:
    path.write_text("# label: same-model reference\nP_bar,per_cell\n0.5,1.2\n2,3.0\n20,12.0\n", encoding="utf-8")
    return path


def test_the_module_reads_a_returned_bundle_and_compares_with_its_reference(tmp_path):
    b = sorption_bundle(tmp_path / "sorption-x")
    _reference(b / "reference_paper.csv")
    assert is_sorption_folder(b) and not is_sorption_folder(tmp_path)
    m = props.module("sorption")
    res = m.analyse(b, {"id": "sorption"})
    assert res["points"] == 2 and res["runs"] == 4 and res["unit"] == "per_cell"       # the reference's unit
    rows = {r["P_bar"]: r for r in res["rows"]}
    assert rows[1.0]["per_cell"] == pytest.approx(2.0, abs=0.05) and rows[1.0]["replicas"] == 2
    ref = res["references"][0]
    # interpolated on log P, log loading: 1 bar between (0.5, 1.2) and (2, 3.0) -> 1.2 * 2.5**0.5
    assert ref["comparison"][1.0] == pytest.approx(100 * (rows[1.0]["per_cell"] / (1.2 * 2.5 ** 0.5) - 1), abs=1e-6)
    lines = m.run_report(res)
    assert "equilibrated: pass" in lines[1] and "framework model: warning" in "\n".join(lines)
    assert any(ln.startswith("1 bar: ") and "per cell" in ln and "% vs reference" in ln for ln in lines)
    s = m.series(res)
    assert s["y"] == "molecules per unit cell" and not s["log_x"]
    ours, theirs = s["curves"]
    assert ours["style"] == "points" and len(ours["err"]) == 2 and theirs["style"] == "open"
    # the isosteric heat instead, and mol/kg chosen by hand (the reference is then not drawn: other unit)
    res2 = m.analyse(b, {"id": "sorption"}, {"show": "q_st", "loading": "mol_per_kg"})
    assert m.series(res2)["y"].startswith("isosteric heat")
    assert len(m.series({**res2, "show": "isotherm"})["curves"]) == 1


def test_a_drifting_point_is_flagged_and_an_empty_folder_says_what_it_needs(tmp_path):
    b = sorption_bundle(tmp_path / "b", drift_at=1)
    m = props.module("sorption")
    res = m.analyse(b, {"id": "sorption"})
    lines = m.run_report(res)
    assert "equilibrated: warning" in lines[1] and "10 bar" in lines[1] and "sorption-continue" in lines[1]
    assert any("[drifts]" in ln for ln in lines)
    with pytest.raises(NeedsMissing, match="run folders"):
        m.analyse(tmp_path / "nothing-here", {"id": "sorption"})


def test_property_analyse_prints_the_isotherm_report(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    from molforge.core.project import Project
    proj = Project.create(tmp_path / "p", git=False)
    b = sorption_bundle(proj.root / "results" / "sorption-x")
    r = CliRunner().invoke(app, ["property", "analyse", str(proj.root), str(b), "--module", "sorption"])
    assert r.exit_code == 0, r.output
    assert "CH4 — TraPPE-zeo, 308 K: 2 pressure(s), 4 run(s)" in r.output and "10 bar: " in r.output
    r = CliRunner().invoke(app, ["property", "list"])
    assert r.exit_code == 0 and "sorption  Sorption (GCMC)" in r.output
