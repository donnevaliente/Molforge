"""CLI tests (typer CliRunner). The slice test stops before LAMMPS (--no-run) to stay fast."""
import pytest
from typer.testing import CliRunner

from molforge.cli import app

from .test_io_project import LOG

runner = CliRunner()


def test_analyze_writes_csv_and_png(tmp_path):
    (tmp_path / "log.lammps").write_text(LOG.replace("Temp          Press", "Temp          Press"))
    r = runner.invoke(app, ["analyze", str(tmp_path), "--reference", "0.7849"])
    assert r.exit_code == 0, r.output
    assert (tmp_path / "density.csv").exists() and (tmp_path / "density.png").exists()


@pytest.mark.amber
@pytest.mark.packmol
def test_slice_writes_all_project_files(tmp_path):
    r = runner.invoke(app, ["slice", str(tmp_path / "p"), "--smiles", "CCO", "--count", "20",
                            "--charges", "gasteiger", "--no-run"])
    assert r.exit_code == 0, r.output
    p = tmp_path / "p"
    for f in ("structures/ethanol.mol", "system/data.ethanol", "forcefield/ethanol.params", "protocol/in.ethanol"):
        assert (p / f).exists(), f
    assert "gaff2.dat v2.2.30" in (p / "forcefield/ethanol.params").read_text()


def test_slice_refuses_analogs_without_opt_in(tmp_path):
    pytest.importorskip("molforge.core.ff.gaff")
    from molforge.core import tools
    if not (tools.amberhome().ok and tools.packmol().ok):
        pytest.skip("antechamber/packmol not available")
    # phenol: the improper ca-ca-ca-oh is an analog term with no fit (DGEBA's analog terms all have built-in fits
    # since 2026-12-02)
    r = runner.invoke(app, ["slice", str(tmp_path / "p"), "--smiles", "Oc1ccccc1",
                            "--name", "phenol", "--charges", "gasteiger", "--no-run"])
    assert r.exit_code == 2 and "--allow-analogs" in r.output
