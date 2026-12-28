"""Miscibility χ (ADR-0042): the intermolecular energy from reruns, and χ from the CEDs."""
import itertools
import math

import numpy as np
import pytest

from molforge.core.analysis import stats
from molforge.core.properties import miscibility as mx


def _group(mean: float, se: float) -> stats.GroupStat:
    return stats.GroupStat(mean, se, 3, se, se, [])


def test_chi_from_ceds():
    """Two pure melts and a 50/50 blend whose CED is 1.1 J/cm³ below the volume-weighted mean: B = 4.4 J/cm³."""
    a = mx.Component("A", _group(350.0, 0.3), _group(1.0, 0.001), {k: 3000.0 for k in range(1, 5)})
    b = mx.Component("B", _group(330.0, 0.4), _group(1.0, 0.001), {k: 3000.0 for k in range(1, 5)})
    blend = mx.Component("AB", _group(338.9, 0.5), _group(1.0, 0.001),
                         {**{k: 3000.0 for k in range(1, 3)}, **{k: 3000.0 for k in range(3, 5)}})
    with pytest.raises(mx.ChiError, match="not a blend"):          # A and B chains weigh the same: not separable
        mx.chi(a, b, blend, 450.0, (100.0, 100.0))
    b.masses = {k: 3600.0 for k in range(1, 5)}
    blend.masses = {1: 3000.0, 2: 3000.0, 3: 3600.0, 4: 3600.0}
    r = mx.chi(a, b, blend, 450.0, (100.0, 120.0))
    phi_a = 6000 / (6000 + 7200)
    de = phi_a * 350 + (1 - phi_a) * 330 - 338.9
    assert r["phi_a"] == pytest.approx(phi_a) and r["delta_e_mix_J_cm3"] == pytest.approx(de)
    vr = math.sqrt(100 * 120)
    assert r["v_ref_cm3_mol"] == pytest.approx(vr)
    assert r["chi"] == pytest.approx(vr * de / (phi_a * (1 - phi_a)) / (mx.R_J * 450))
    assert r["chi_delta"] == pytest.approx(vr * (math.sqrt(350) - math.sqrt(330)) ** 2 / (mx.R_J * 450))
    assert mx.chi(a, b, blend, 450.0, (100.0, 120.0), v_ref=100.0)["chi"] == pytest.approx(
        100 * de / (phi_a * (1 - phi_a)) / (mx.R_J * 450))
    se = math.sqrt((phi_a * 0.3) ** 2 + ((1 - phi_a) * 0.4) ** 2 + 0.5 ** 2)
    assert r["delta_e_mix_se"] == pytest.approx(se) and r["resolved"] == (abs(r["chi"]) > 2 * r["chi_se"])
    assert "Enthalpic (mixing energy) only" in mx.report(a, b, [r])


def test_settings_block_without_velocity_and_thermo():
    text = ("# MolForge protocol\n#== settings ====================\nunits real\nread_data data.x\ninclude x.params\n"
            "thermo_style custom step pe\nvariable T_init equal 450.0\nvelocity all create ${T_init} 1\n"
            "#== end settings ====================\nrun 10\n")
    assert mx.settings_lines(text) == ["units real", "read_data data.x", "include x.params"]
    with pytest.raises(mx.ChiError):
        mx.settings_lines("units real\n")


@pytest.mark.slow
@pytest.mark.lammps
@pytest.mark.amber
@pytest.mark.packmol
def test_inter_energy_is_the_sum_of_pair_energies(tmp_path):
    """A 5-molecule ethanol box run here: E_inter from the reruns equals Σ over pairs of E(i+j) − E(i) − E(j)."""
    from typer.testing import CliRunner

    from molforge.cli import app
    from molforge.core.engine import lammps as engine
    from molforge.core.project import Project
    r = CliRunner().invoke(app, ["slice", str(tmp_path / "p"), "--smiles", "CCO", "--count", "5", "--density", "0.6",
                                 "--charges", "gasteiger", "--nvt-ps", "1", "--npt-ps", "12", "--no-run"])
    assert r.exit_code == 0, r.output
    r = CliRunner().invoke(app, ["run", str(tmp_path / "p"), "--accel", "cpu", "--threads", "1", "--replicas", "1"])
    assert r.exit_code == 0, r.output
    job = Project.open(tmp_path / "p").path("jobs", Project.open(tmp_path / "p").jobs()[0]["id"])
    it = mx.inter_energy(job, threads=1)
    assert len(it["steps"]) >= 4 and set(it["molecules"]) == {"1", "2", "3", "4", "5"}
    assert mx.inter_energy(job, threads=1) == it                       # cached
    settings = mx.settings_lines((job / "in.protocol").read_text(encoding="utf-8"))
    wd = job / "chi_rerun"

    def energy(name, mols):
        body = mx.rerun_input(settings, f"../{it['dump']}", it["first"], None).splitlines()
        body[-4:-4] = [f"group mf_keep molecule {' '.join(map(str, mols))}", "group mf_gone subtract all mf_keep",
                       "delete_atoms group mf_gone bond yes compress no"]
        (wd / f"in.{name}").write_text("\n".join(body) + "\n", encoding="utf-8")
        res = engine.run(wd, f"in.{name}", accel="cpu", threads=1)
        return [b for b in res.parser.blocks if "PotEng" in b.columns][-1].column("PotEng")
    alone = {k: energy(f"a{k}", [k]) for k in range(1, 6)}
    pairs = sum(energy(f"p{i}{j}", [i, j]) - alone[i] - alone[j] for i, j in itertools.combinations(range(1, 6), 2))
    assert np.allclose(pairs, it["e_inter"], atol=2e-3)
    assert np.all(mx.ced_series(it) > 0)                               # ethanol coheres


def test_predict_gives_the_se_of_chi_from_the_pure_melts_alone():
    """ADR-0042 §3: before a blend is built, its SE of χ from the pure melts' replica scatter; the replicas that would
    resolve a target χ. The PS/PnBA numbers of §13 (CED SEs 2.56 and 0.56 J/cm³ on 3 replicas, 450 K)."""
    a = mx.Component("ps", _group(187.26, 2.56), _group(0.9593, 0.003), {k: 3150.0 for k in range(1, 11)})
    b = mx.Component("pnba", _group(170.66, 0.56), _group(0.9148, 0.001), {k: 3880.0 for k in range(1, 11)})
    p = mx.predict(a, b, 0.5, 450.0, (104.15, 128.17), replicas=3, target=0.03)
    sd_a, sd_b = 2.56 * math.sqrt(3), 0.56 * math.sqrt(3)
    sd_bl = 0.5 * sd_a + 0.5 * sd_b
    de_se = math.sqrt((0.5 * 2.56) ** 2 + (0.5 * 0.56) ** 2 + sd_bl ** 2 / 3)
    vr = math.sqrt(104.15 / 0.9593 * 128.17 / 0.9148)
    assert p["delta_e_mix_se"] == pytest.approx(de_se)
    assert p["chi_se"] == pytest.approx(vr * de_se / (0.25 * mx.R_J * 450))
    assert not p["resolves_target"] and p["replicas_needed"] > 500          # ~966: far beyond any cluster budget
    assert p["delta_e_mix_at_target_J_cm3"] == pytest.approx(0.03 * 0.25 * mx.R_J * 450 / vr)
    assert "lower bound" in mx.predict_report(a, b, p)
    easy = mx.predict(a, b, 0.5, 450.0, (104.15, 128.17), replicas=3, target=2.0)
    assert easy["resolves_target"]
    with pytest.raises(mx.ChiError, match="between 0 and 1"):
        mx.predict(a, b, 1.0, 450.0, (104.15, 128.17))


def test_chi_delta_needs_no_blend_and_matches_the_blend_route():
    """NR and PS at 450 K (this work): CED 204.6 ± 3.2 and 187.3 ± 2.6 J/cm³ give χ_δ 0.0099 ± 0.0047 at 96.7."""
    a = mx.Component("nr", _group(204.63, 3.24), _group(0.7913, 0.0006), {1: 2724.8})
    b = mx.Component("ps", _group(187.26, 2.56), _group(0.9593, 0.0034), {1: 3150.0})
    r = mx.chi_delta(a, b, 450.0, (68.119, 104.152))
    assert r["v_ref_cm3_mol"] == pytest.approx(96.7, abs=0.1)
    assert r["chi_delta"] == pytest.approx(0.0099, abs=0.0002) and r["chi_delta_se"] == pytest.approx(0.0047, abs=3e-4)
    blend = mx.Component("ab", _group(195.0, 1.0), _group(0.87, 0.001), {1: 2724.8, 2: 3150.0})
    assert mx.chi(a, b, blend, 450.0, (68.119, 104.152))["chi_delta"] == pytest.approx(r["chi_delta"])
