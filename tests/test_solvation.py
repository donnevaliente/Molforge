"""Hydration free energy by decoupling (ADR-0044): the windows, the inputs LAMMPS gets, and the estimators."""
from __future__ import annotations

import math
import re
import subprocess

import numpy as np
import pytest

from molforge.core import solvation as sv

T = 298.15
KT = sv.KB_KCAL * T


def _desc(n0=7, charges=(-0.4, 0.2, 0.2), water=(6, 7)):
    ns = len(charges)
    lj = [(0.1, 3.4)] * (n0 - 2) + [(0.1521, 3.1507), (0.0, 1.0)]
    return {"n_types": n0, "labels": [f"t{i}" for i in range(n0 - 2)] + ["OW", "HW"], "lj": lj,
            "mass": [12.0] * n0, "n_solute": ns, "solute_types": [1, 2, 2], "solute_charges": list(charges),
            "solute_masses": [12.0, 1.0, 1.0], "water_types": list(water)}


def test_the_windows_run_charges_off_then_vdw_and_share_the_middle_state():
    w = sv.water_states()
    assert w[0] == (1.0, 1.0) and w[-1] == (0.0, 0.0)
    assert len(w) == 18 and w[5] == (0.0, 1.0)              # 6 charge states, then 12 more vdW states
    assert [lam for q, lam in w[5:]] == list(sv.VDW_STEPS)
    assert sv.gas_states() == w[:6]


def test_the_vdw_perturbation_names_the_water_types_first_or_lammps_perturbs_nothing():
    # compute fep only walks the pairs I <= J: with the solute's (higher) types first it reported 0 (2026-12-13)
    inp = sv.window_input(_desc(), 7, sv.Settings(), 1, ["units real", "atom_style full"], water=True)
    fep = re.findall(r"^compute fep_\w+ all fep .*$", inp, re.M)
    pairs = [m for line in fep for m in re.findall(r"lambda (\S+) (\S+) v_", line)]
    assert pairs and all(int(i.split("*")[0]) < int(j.split("*")[0]) for i, j in pairs)
    assert ("6*7", "8*10") in pairs


def test_only_the_solute_water_pairs_are_soft_and_every_pair_is_written():
    d = _desc()
    inp = sv.window_input(d, 8, sv.Settings(), 1, ["units real"], water=True)
    lines = re.findall(r"^pair_coeff (\d+) (\d+) (\S+) (\S+) (\S+)(?: (\S+))?$", inp, re.M)
    n = d["n_types"] + d["n_solute"]
    assert len(lines) == n * (n + 1) // 2
    soft = {(int(i), int(j)) for i, j, st, *_ in lines if st.endswith("soft")}
    assert soft == {(w, s) for w in (6, 7) for s in (8, 9, 10)}
    lam = {float(x[5]) for x in lines if x[2].endswith("soft")}
    assert lam == {sv.water_states()[8][1]}


def test_the_charge_steps_scale_each_solute_atom_and_skip_neutral_ones():
    d = _desc(charges=(-0.4, 0.0, 0.4))
    var, attrs = sv._perturbation(d, 1.0, 1.0, 0.8, 1.0, "f", True)
    assert "atom charge 8 v_dq1_f" in attrs and "atom charge 10 v_dq3_f" in attrs and "atom charge 9" not in attrs
    assert any(v.endswith(f"{-0.4 * -0.2:.10g}") for v in var)


def _shifted_harmonic(c_kt, n=4000, seed=3):
    """Two harmonic states of equal width, the second shifted by 1 and raised by c (kT): ΔF = c exactly."""
    rng = np.random.default_rng(seed)
    x0, x1 = rng.normal(0, 1, n), rng.normal(1, 1, n)
    dU_f = (-x0 + 0.5 + c_kt) * KT
    dU_r = (x1 - 0.5 - c_kt) * KT
    return dU_f, dU_r


def test_bar_recovers_a_known_free_energy_and_agrees_with_molforges_own_bar():
    from molforge.core.sorption.water import bar
    dU_f, dU_r = _shifted_harmonic(1.7)
    r = sv.bar_pair(dU_f, dU_r, T)
    assert r["dG"] == pytest.approx(1.7 * KT, abs=4 * r["se"])
    own = bar(dU_f / KT, dU_r / KT) * KT
    assert r["dG"] == pytest.approx(own, abs=0.02)            # pymbar decorrelates first; the samples are iid here
    assert 0.2 < r["overlap"] < 1.0


def test_a_leg_sums_its_pairs_and_ti_agrees_on_a_linear_coupling():
    # U(λ) = U0 + λ·a·x with x ~ N(0, 1) at every λ (no back-reaction): ΔG from λ=1 to 0 is 0 by TI and BAR alike
    # up to the variance term; with the same samples both estimators must agree within their SE.
    rng = np.random.default_rng(7)
    states = [(1.0, 1.0), (0.5, 1.0), (0.0, 1.0)]
    rows = []
    for k, (q, _) in enumerate(states):
        x = rng.normal(0, 1, 3000)
        a = 0.5
        back = np.full_like(x, np.nan) if k == 0 else (states[k - 1][0] - q) * a * x
        fwd = np.full_like(x, np.nan) if k == len(states) - 1 else (states[k + 1][0] - q) * a * x
        dq = (sv._ti_target(q) - q) * a * x
        rows.append(np.column_stack([np.arange(len(x)), np.full_like(x, 1000.0), back, fwd, dq,
                                     np.full_like(x, np.nan)]))
    out = sv.leg(rows, states, T)
    assert out["bar"] == pytest.approx(out["charge"]["bar"])
    assert abs(out["charge"]["bar"] - out["charge"]["ti"]) < 3 * math.hypot(out["charge"]["bar_se"],
                                                                            out["charge"]["ti_se"]) + 0.02


@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.amber
def test_compute_fep_matches_direct_energy_differences(tmp_path):
    """The window inputs, run for 0 steps: compute fep's ΔU to the next state equals the energy at that state minus
    the energy here, for a charge step and for a soft-core step."""
    from molforge.core import tools
    cfg = sv.Settings(waters=120)
    plan = sv.prepare(tmp_path, "CCO", "ethanol", cfg, replicas=1, charge_method="gasteiger")
    assert plan["n_solute"] == 9
    lmp = str(tools.lammps().require())

    def energy(w, k, perturb):
        text = (w / "in.fep").read_text(encoding="ascii")
        head = text.split("neighbor 2.0 bin")[0]
        fep = re.findall(r"^(?:variable d\w+_f equal .*|compute fep_f .*)$", text, re.M)
        if perturb is not None:
            head = perturb(head)
        inp = head + "\n".join(fep if perturb is None else []) + \
            ("\nthermo_style custom step pe c_fep_f[1]\n" if perturb is None else "\nthermo_style custom step pe\n") + \
            "run 0\n"
        (w / "in.chk").write_text(inp, encoding="ascii")
        subprocess.run([lmp, "-in", "in.chk", "-log", "log.chk"], cwd=w, capture_output=True, check=True)
        row = re.search(r"Step\s+PotEng.*\n[ \t]*0[ \t]+(\S+)(?:[ \t]+(\S+))?", (w / "log.chk").read_text())
        return float(row.group(1)), (float(row.group(2)) if row.group(2) else None)

    ws = sv.windows_of(tmp_path, "water", 1)
    # a charge step: window 0 (charges 1.0) to 0.8
    pe0, fep = energy(ws[0], 0, None)
    pe1, _ = energy(ws[0], 0, lambda h: re.sub(r"^(set atom \d+ charge )(\S+)$",
                                                 lambda m: f"{m.group(1)}{float(m.group(2)) * 0.8:.10g}", h,
                                                 flags=re.M))
    assert fep == pytest.approx(pe1 - pe0, abs=1e-3)
    # a soft-core step: window 5 (charges off, λ 1) to λ 0.9
    pe0, fep = energy(ws[5], 5, None)
    pe1, _ = energy(ws[5], 5, lambda h: re.sub(r"^(pair_coeff \d+ \d+ lj/cut/coul/long/soft \S+ \S+) 1$",
                                                 r"\g<1> 0.9", h, flags=re.M))
    assert abs(fep) > 1e-3
    assert fep == pytest.approx(pe1 - pe0, abs=1e-3)


def test_only_windows_that_change_lambda_refuse_the_gpu():
    charge = "pair_style hybrid lj/cut/coul/long 10 lj/cut/coul/long/soft 1 0.5 10.0 10\n" \
             "compute fep_b all fep 298.15 atom charge 8 v_dq1_b tail yes\n"
    vdw = charge + "compute fep_f all fep 298.15 pair lj/cut/coul/long/soft lambda 6*7 8*16 v_dl_f tail yes\n"
    assert not sv.perturbs_lambda(charge)
    assert sv.perturbs_lambda(vdw)
