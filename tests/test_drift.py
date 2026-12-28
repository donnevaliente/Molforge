"""NVE energy conservation measure (ADR-0050 gates): drift and fluctuation of TotEng per atom."""
from __future__ import annotations

import numpy as np
import pytest

from molforge.core.analysis.drift import atoms_in, nve_drift, nve_log


def _log(path, slope_eV_ps=0.002, noise=0.001, n=201):
    rng = np.random.default_rng(0)
    t = np.linspace(0.0, 5.0, n)
    e = -1000.0 + slope_eV_ps * t + rng.normal(0, noise, n)
    k = 10.0 + rng.normal(0, 0.3, n)
    lines = ["LAMMPS (30 Sep 2026)", "Step Time Temp PotEng KinEng TotEng Density"]
    lines += [f"{i * 10} {ti:.4f} 298.0 {ei - ki:.6f} {ki:.6f} {ei:.6f} 0.997" for i, (ti, ei, ki) in
              enumerate(zip(t, e, k, strict=True))]
    lines += ["Loop time of 12.3 on 1 procs for 2000 steps with 384 atoms"]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def test_drift_is_the_fitted_slope_per_atom(tmp_path):
    r = nve_drift(_log(tmp_path / "log.s3.lammps"), 384)
    assert r["drift_meV_atom_ps"] == pytest.approx(2.0 / 384, rel=0.15)        # 2 meV/ps over 384 atoms
    assert r["fluct_rms_meV_atom"] == pytest.approx(1.0 / 384, rel=0.2)       # 1 meV over 384 atoms
    assert r["ke_rms_meV_atom"] == pytest.approx(300.0 / 384, rel=0.2) and r["T_mean_K"] == 298.0
    assert r["span_ps"] == pytest.approx(5.0) and r["rows"] == 201
    assert nve_drift(tmp_path / "log.s3.lammps", 384, skip_ps=4.0)["rows"] == 41


def test_the_nve_stage_and_the_atom_count_are_found_in_a_job(tmp_path):
    (tmp_path / "stage.s2.in").write_text("fix             s2_int all nvt temp 1 1 0.05\nrun 10\n", encoding="utf-8")
    (tmp_path / "stage.s3.in").write_text("fix             s3_int all nve\nrun 10\n", encoding="utf-8")
    (tmp_path / "data.water").write_text("water\n\n384 atoms\n2 atom types\n", encoding="utf-8")
    assert nve_log(tmp_path).name == "log.s3.lammps" and atoms_in(tmp_path) == 384
    with pytest.raises(FileNotFoundError):
        nve_log(tmp_path / "missing")


def test_the_cli_prints_drift_and_fluctuation(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    (tmp_path / "stage.s3.in").write_text("fix             s3_int all nve\nrun 10\n", encoding="utf-8")
    (tmp_path / "data.water").write_text("water\n\n384 atoms\n", encoding="utf-8")
    _log(tmp_path / "log.s3.lammps")
    r = CliRunner().invoke(app, ["nve-drift", str(tmp_path)])
    assert r.exit_code == 0, r.output
    assert "log.s3.lammps: 384 atoms, 201 rows over 5 ps" in r.output and "meV/atom/ps" in r.output
