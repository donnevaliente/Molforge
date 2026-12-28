"""TIP3P's saturated chemical potential by decoupling (ADR-0039 caution 3): inputs, BAR and the bundle."""
from __future__ import annotations

import json
import math

import numpy as np
import pytest

from molforge.core.sorption import water as wm

T = 298.0
BETA = 1.0 / (wm.KB_KCAL * T)


def test_windows_take_the_charges_off_first_then_the_lj():
    w = wm.windows()
    assert w[0] == (1.0, 1.0) and w[-1] == (0.0, 0.0) and len(w) == 22
    assert all(lam == 1.0 for q, lam in w[:len(wm.CHARGE_STEPS)])           # charges go first, at full LJ
    assert all(q == 0.0 for q, lam in w[len(wm.CHARGE_STEPS) - 1:])
    assert len(set(w)) == len(w)


def test_a_window_input_switches_only_the_solute_and_perturbs_to_both_neighbours():
    text = wm.fep_input(T, 5, 15, wm.FepSettings())
    q, lam = wm.windows()[15]
    soft = [ln for ln in text.splitlines() if ln.startswith("pair_coeff") and "soft" in ln]
    assert len(soft) == 4 and all(ln.split()[1] in "12" and ln.split()[2] in "34" for ln in soft)
    assert all(float(ln.split()[-1]) == lam for ln in soft)
    assert "set type 3 charge 0" in text and "tail yes" in text and "pair_modify mix arithmetic tail yes" in text
    assert "variable dl_b equal 0.1" in text and "variable dl_f equal -0.1" in text
    first = wm.fep_input(T, 5, 0, wm.FepSettings())
    assert "c_fep_b" not in first and "nan $(c_fep_f[1]" in first         # no window before the first
    assert "variable dqO_f equal 0.0834" in first                          # 0.1 of O's −0.834 taken off


def test_bar_recovers_a_known_free_energy():
    rng = np.random.default_rng(1)
    for dF, s in ((1.5, 1.0), (-3.0, 2.0), (0.2, 0.3)):
        wf = rng.normal(dF + s * s / 2, s, 40000)                          # Gaussian works obey Crooks exactly
        wr = rng.normal(-dF + s * s / 2, s, 40000)
        assert wm.bar(wf, wr) == pytest.approx(dF, abs=0.03 * max(1.0, s * s))


def _bundle(tmp_path, steps_kT, replicas=2, n=3000, rho=0.99):
    rng = np.random.default_rng(3)
    s = 0.8
    nw = len(wm.windows())
    V = wm.FepSettings().molecules * 18.0154 / wm.AVOGADRO / rho * 1e24
    for r in range(1, replicas + 1):
        for k in range(nw):
            d = tmp_path / "runs" / f"p{k:02d}_r{r}"
            d.mkdir(parents=True)
            back = (rng.normal(-steps_kT[k - 1] + s * s / 2, s, n) / BETA) if k > 0 else np.full(n, np.nan)
            fwd = (rng.normal(steps_kT[k] + s * s / 2, s, n) / BETA) if k < nw - 1 else np.full(n, np.nan)
            np.savetxt(d / "samples.txt", np.column_stack([np.arange(n) * 100, np.full(n, V), back, fwd]),
                       header="step V dU_back dU_fwd")
            (d / ".exit").write_text("0\n")
            (d / "meta.json").write_text(json.dumps({"kind": "fep_window", "T": T, "window": k, "replica": r,
                                                     "molecules": 512, "settings": {}}))
    return tmp_path


def test_analysis_gives_mu_ex_the_fugacity_and_its_se(tmp_path):
    nw = len(wm.windows())
    steps = np.linspace(0.6, -0.2, nw - 1)                                  # ΔF per step of decoupling, in kT
    out = wm.analyse(_bundle(tmp_path, steps))
    mu = -steps.sum() / BETA
    assert out["mu_ex_kcal"] == pytest.approx(mu, abs=0.03)
    assert 0 < out["mu_ex_se"] < 0.05
    assert out["density_g_cm3"] == pytest.approx(0.99, rel=1e-3)
    rho = 0.99 / 18.0154 * wm.AVOGADRO * 1e6
    f = rho * 1.380649e-23 * T * math.exp(BETA * out["mu_ex_kcal"]) / 1e5
    assert out["f_sat_bar"] == pytest.approx(f, rel=1e-9)
    assert out["humidity_relative_se"] == pytest.approx(BETA * out["mu_ex_se"])
    assert (tmp_path / "water_mu_298K.json").exists()


def test_a_missing_window_is_refused(tmp_path):
    nw = len(wm.windows())
    _bundle(tmp_path, np.zeros(nw - 1), replicas=1, n=200)
    (tmp_path / "runs" / "p07_r1" / ".exit").write_text("1\n")
    with pytest.raises(ValueError, match="p07_r1 exit 1"):
        wm.analyse(tmp_path)


def test_water_mu_command_bundles_every_window_with_its_account(tmp_path, monkeypatch):
    from typer.testing import CliRunner

    from molforge.cli import app
    from molforge.core.remote.profile import ClusterProfile
    from tests.test_bundle import _profile
    monkeypatch.setattr(ClusterProfile, "load", staticmethod(lambda alias: _profile()))
    r = CliRunner().invoke(app, ["water-mu", str(tmp_path), "--replicas", "2", "--ms-per-step", "40",
                                 "--cluster", "mock", "--account", "hpc_alloc_B"])
    assert r.exit_code == 0, r.output
    bdir = next((tmp_path / "bundles").iterdir())
    plan = json.loads((bdir / "plan.json").read_text())
    assert [j["cores"] for j in plan["jobs"]] == [32, 16] and plan["account"] == "hpc_alloc_B"
    slurm = (bdir / "job_1.slurm").read_text()
    assert slurm.count("-in in.fep") == 32
    assert "water-mu-import" in (bdir / "README.txt").read_text()
    # 40 ms/step x (2000 + 300 000) steps = 3.36 h, asked 1.5x
    assert plan["jobs"][0]["walltime_h"] == pytest.approx(math.ceil(3.3556 * 1.5 * 4) / 4)
