"""Sorption by GCMC (ADR-0039): the equation of state, the sorbate library, the framework files, the analysis, and
LAMMPS runs checked against exact answers (an ideal gas, a Lennard-Jones site in a periodic cage integrated on a
grid, a lone charged CO₂ with no self-energy)."""
from __future__ import annotations

import dataclasses
import json
import math
from pathlib import Path

import numpy as np
import pytest

from molforge.core.build.crystal import Crystal
from molforge.core.sorption import analysis as an
from molforge.core.sorption import eos
from molforge.core.sorption import framework as fw
from molforge.core.sorption import run as sr
from molforge.core.sorption.inputs import MCSettings, gcmc_input, widom_input
from molforge.core.sorption.sorbates import K_TO_KCAL, LIBRARY, Site, Sorbate, sorbate

T = 300.0


# --------------------------------------------------------------------------- equation of state
def test_pr_low_pressure_limit_is_the_second_virial():
    for gas in ("ch4", "co2", "n2"):
        P = 0.01
        phi = eos.fugacity_coefficient(gas, T, P)
        b2 = eos.second_virial(gas, T)
        assert math.log(phi) == pytest.approx(b2 * P * eos.BAR / (eos.R * T), rel=1e-3)
        assert eos.compressibility(gas, T, P) == pytest.approx(1 + b2 * P * eos.BAR / (eos.R * T), abs=1e-6)


def test_pr_co2_is_non_ideal_at_20_bar():
    z = eos.compressibility("co2", T, 20.0)
    phi = eos.fugacity_coefficient("co2", T, 20.0)
    assert 0.85 < z < 0.92 and 0.85 < phi < 0.92
    assert eos.molar_density("co2", T, 20.0) == pytest.approx(20e5 / (z * eos.R * T))


# NIST Chemistry WebBook, SRD 69, thermophysical properties of fluid systems (Lemmon, McLinden and Friend), isotherm
# at 300.00 K, read 2026-12-10: density in mol/L
NIST_300K = {"co2": [(1, 0.040287), (11, 0.46696), (21, 0.94655), (31, 1.4995)],
             "ch4": [(1, 0.040158), (11, 0.44929), (21, 0.87239), (31, 1.3097)],
             "n2": [(1, 0.040098), (11, 0.44176), (21, 0.84430), (31, 1.2471)]}


def test_pr_densities_against_nist_within_two_percent():
    for gas, rows in NIST_300K.items():
        for P, rho in rows:
            assert eos.molar_density(gas, T, P) / 1000 == pytest.approx(rho, rel=0.02), (gas, P)


def test_pr_unknown_gas_and_non_positive_pressure_are_refused():
    with pytest.raises(eos.EOSError, match="no critical constants"):
        eos.fugacity_coefficient("xe", T, 1.0)
    with pytest.raises(eos.EOSError, match="positive"):
        eos.fugacity_coefficient("co2", T, 0.0)


# --------------------------------------------------------------------------- the sorbate library
def test_trappe_values_are_the_websites():
    co2 = sorbate("co2")
    assert [(s.eps_K, s.sigma, s.charge) for s in co2.sites] == [(79.0, 3.05, -0.35), (27.0, 2.80, 0.70),
                                                                  (79.0, 3.05, -0.35)]
    assert co2.coords()[2, 0] - co2.coords()[0, 0] == pytest.approx(2.32)
    n2 = sorbate("n2")
    assert [s.charge for s in n2.sites] == [-0.482, 0.964, -0.482] and n2.sites[1].eps_K == 0.0
    ch4 = sorbate("ch4")
    assert (ch4.sites[0].eps_K, ch4.sites[0].sigma) == (148.0, 3.73) and not ch4.is_molecule
    for s in LIBRARY.values():
        assert s.source and s.reference
        assert abs(sum(x.charge for x in s.sites)) < 1e-12
    assert not sorbate("he").checked                      # helium waits for its source to be checked


def test_trappe_o2_is_zhang_and_siepmann_2006():
    o2 = sorbate("o2")
    assert [(s.eps_K, s.sigma, s.charge) for s in o2.sites] == [(49.0, 3.02, -0.113), (0.0, 1.0, 0.226),
                                                                 (49.0, 3.02, -0.113)]
    assert o2.coords()[2, 0] - o2.coords()[0, 0] == pytest.approx(1.21)
    assert o2.is_molecule and o2.checked and o2.sites[1].element == ""
    assert o2.mass == pytest.approx(31.998)


# --------------------------------------------------------------------------- framework files
def _cage(L=10.0, eps=120.0, sigma=3.4, cutoff=4.9):
    cr = Crystal("cage", np.array([18]), np.zeros((1, 3)), np.eye(3) * L)
    return cr, fw.FrameworkModel("test cage", {"Ar": (eps, sigma, 0.0)}, cutoff, False, "test")


LJ = Sorbate("lj", "LJ site", (Site("X", "Ar", 39.948, 120.0, 3.4, 0.0, (0.0, 0.0, 0.0)),), (), "test", "test")


def test_widths_below_twice_the_cutoff_are_refused(tmp_path):
    cr, model = _cage(L=10.0, cutoff=6.0)
    assert fw.repeats_for(cr.cell, 6.0) == (2, 2, 2)
    with pytest.raises(fw.FrameworkError, match="below twice the cutoff"):
        fw.write_system(tmp_path, cr, model, LJ)


def test_framework_must_be_neutral_and_fully_parameterised(tmp_path):
    cr = Crystal("x", np.array([14, 8]), np.array([[0, 0, 0], [0.5, 0.5, 0.5]]), np.eye(3) * 30)
    with pytest.raises(fw.FrameworkError, match="no parameters for O"):
        fw.write_system(tmp_path, cr, fw.FrameworkModel("m", {"Si": (1, 1, 0)}, 14, True, "s"), LJ)
    with pytest.raises(fw.FrameworkError, match="neutral"):
        fw.write_system(tmp_path, cr, fw.FrameworkModel("m", {"Si": (1, 1, 1.0), "O": (1, 1, -0.5)}, 14, True, "s"),
                        sorbate("co2"))


def test_trappe_zeo_is_the_papers_table_2(tmp_path):
    m = fw.trappe_zeo()
    assert m.sites == {"Si": (22.0, 2.3, 1.5), "O": (53.0, 3.30, -0.75)}       # Bai et al. 2013, Table 2
    assert m.cutoff == 14.0 and m.tail and "10.1021/jp4074224" in m.source and not m.checked
    assert m.sites["Si"][2] == -2 * m.sites["O"][2]                              # q_Si = -2 q_O: SiO2 is neutral
    p = tmp_path / "m.json"
    p.write_text(json.dumps({"name": "x", "source": "", "sites": {"Si": {"eps_K": 1, "sigma": 1, "charge": 0}}}))
    with pytest.raises(fw.FrameworkError, match="source"):
        fw.load_model(p)
    p.write_text(json.dumps({"name": "x", "source": "paper, Table 1", "cutoff": 14, "tail": True,
                             "sites": {"Si": {"eps_K": 1, "sigma": 2, "charge": 0.5}}}))
    m = fw.load_model(p)
    assert m.sites["Si"] == (1.0, 2.0, 0.5) and m.cutoff == 14 and m.tail and not m.checked


def test_inputs_follow_the_lammps_rules(tmp_path):
    cr = Crystal("x", np.array([14, 8, 8]), np.array([[0, 0, 0], [0.5, 0.5, 0.5], [0.25, 0.25, 0.25]]),
                 np.eye(3) * 30)
    model = fw.FrameworkModel("m", {"Si": (22.0, 2.3, 1.0), "O": (53.0, 3.3, -0.5)}, 14.0, True, "s")
    s = fw.write_system(tmp_path / "co2", cr, model, sorbate("co2"))
    text = gcmc_input(s, T, 1.0, 1.0, 1, 3)
    assert "mol sorb" in text and "mcmoves 0 0.5 0.5" in text and "kspace_style pppm" in text
    assert "exclude type 1 1 exclude type 1 2 exclude type 2 2" in text
    assert "pressure 0.98692327" in text                          # bar -> atm
    assert "gewald" not in text                                   # a charged framework sizes Ewald itself
    assert (tmp_path / "co2" / "sorbate.mol").read_text().count("\n1 1 1 2") == 1     # C=O bonds exclude pairs
    s = fw.write_system(tmp_path / "ch4", cr, model, sorbate("ch4"))
    text = gcmc_input(s, T, 1.0, 1.0, 1, 1)
    assert "kspace" not in text and "lj/cut 14" in text and "mcmoves 1 0 0" in text and " mol " not in next(ln for ln in text.splitlines() if " gcmc " in ln)
    data = (tmp_path / "ch4" / "system.data").read_text()
    assert " 0.000000 " in data.split("Atoms")[1]               # an uncharged sorbate never sees the charges
    assert "full_energy" in widom_input(s, T, 1)                   # tail corrections force full energy


# --------------------------------------------------------------------------- analysis
def test_isosteric_heat_from_a_known_correlation():
    rng = np.random.default_rng(1)
    N = rng.poisson(20, 20000).astype(float)
    q_kcal = 5.0
    U = -q_kcal * N + rng.normal(0, 1.0, N.size)
    q, se = an.isosteric_heat(N, U, T)
    assert q == pytest.approx(an.R_KJ * T + q_kcal * an.KCAL_KJ, abs=4 * se) and se < 0.1



def test_isosteric_heat_ignores_an_energy_offset_between_run_chunks(tmp_path):
    """LAMMPS re-sizes PPPM at each ``run N every K`` chunk, which moved the 2026-12-11 CO2/silicalite energies by a
    constant 1805 kcal/mol between chunks; q_st is taken within chunks, so the offset drops out."""
    rng = np.random.default_rng(2)
    K, every = 6000, 500
    steps = np.arange(K) * 10                               # a sample every 10 steps: 120 chunks of 500 steps
    odd = (steps // every) % 2                              # the PPPM size flips with the loading, so the offset
    N = rng.poisson(20 + 3 * odd).astype(float)             # goes with N (here: chunks of higher loading)
    U = -5.0 * N + rng.normal(0, 1.0, K) + 1805.3 * odd
    q_true = an.R_KJ * T + 5.0 * an.KCAL_KJ
    q_raw, _ = an.isosteric_heat(N, U, T)
    assert abs(q_raw - q_true) > 50                        # the offset ruins the plain formula
    # samples.txt as fix print writes it: each chunk boundary twice, the second row from the next chunk's setup
    lines = ["# step N U(kcal/mol)"]
    for s, n, u in zip(steps, N, U):
        if s and s % every == 0:
            lines.append(f"{s} {n:.0f} {u - 1805.3 * (((s // every) % 2) * 2 - 1):.6f}")
        lines.append(f"{s} {n:.0f} {u:.6f}")
    (tmp_path / "samples.txt").write_text("\n".join(lines) + "\n")
    rows = an.read_samples(tmp_path / "samples.txt")
    assert len(rows) == K and np.allclose(rows[:, 2], U, atol=1e-5)        # the later (next-chunk) row is kept
    seg = an.segments(rows[:, 0], every)
    assert seg[-1] == K * 10 // every - 1 and np.all(np.diff(seg) >= 0)
    q, se = an.isosteric_heat(N, U, T, groups=seg)
    assert q == pytest.approx(q_true, abs=4 * se) and se < 0.2
    res = an.point(rows, T, 1.0, 1.0, None, 64000.0, 20000.0, 8, every=every)
    assert res["q_st_kJ"] == pytest.approx(q_true, abs=1.0)
    # a continued run: the step goes back to 0, which starts a new chunk too
    assert list(an.segments(np.array([0, 10, 20, 0, 10]))) == [0, 0, 0, 1, 1]

def test_excess_is_absolute_minus_the_bulk_in_the_pores():
    rows = np.column_stack([np.arange(100), np.full(100, 40.0), np.full(100, -10.0)])
    res = an.point(rows, T, 10.0, 0.95, "co2", 64000.0, 20000.0, 8, pore_volume_A3=20000.0)
    bulk = eos.number_density_A3("co2", T, 10.0) * 20000.0
    assert res["excess_N"] == pytest.approx(40.0 - bulk)
    assert res["mol_per_kg"] == pytest.approx(40.0 / 20.0) and res["per_cell"] == 5.0
    assert res["drift"]["equilibrated"]


def test_drift_check_flags_a_rising_series():
    x = np.concatenate([np.full(500, 10.0), np.full(500, 14.0)]) + np.random.default_rng(2).normal(0, 0.3, 1000)
    assert not an.drift(x)["equilibrated"]


# --------------------------------------------------------------------------- LAMMPS against exact answers
def _grid_boltzmann(L=10.0, eps=120.0, sigma=3.4, rc=4.9, n=100):
    g = (np.arange(n) + 0.5) / n * L - L / 2
    X, Y, Z = np.meshgrid(g, g, g, indexing="ij")
    r = np.sqrt(X ** 2 + Y ** 2 + Z ** 2)
    e = eps * K_TO_KCAL
    with np.errstate(divide="ignore", over="ignore"):
        U = np.where(r < rc, 4 * e * ((sigma / r) ** 12 - (sigma / r) ** 6), 0.0)
    return float(np.mean(np.exp(-U / (an.KB_KCAL * T))))


@pytest.mark.lammps
@pytest.mark.mc
def test_widom_matches_the_integrated_boltzmann_factor(tmp_path):
    cr, model = _cage()
    _, mu = sr.widom(sr.Host(cr, model), LJ, T, tmp_path, insertions=2000, steps=60)
    w, se = an.boltzmann_factor(mu, T)
    assert w == pytest.approx(_grid_boltzmann(), abs=max(4 * se, 2e-3))


@pytest.mark.lammps
@pytest.mark.mc
def test_gcmc_in_the_henry_regime_gives_beta_f_v_w(tmp_path):
    """Sorbate–sorbate interactions off: ⟨N⟩ = βfV⟨W⟩ exactly, at any pressure."""
    cr, model = _cage()
    host = sr.Host(cr, model, 1, {(2, 2): (0.0, 1.0)})
    P = 200.0
    expect = P * 1e5 / (eos.R * T) * an.AVOGADRO * 1e-30 * 1000.0 * _grid_boltzmann()
    runs = [sr.gcmc_point(host, LJ, T, P, tmp_path / str(k), seed=k + 1, phi=1.0, gas=None,
                          cfg=MCSettings(steps=15000, exchanges=10, moves=5, sample=10)) for k in range(2)]
    mean = np.mean([r["N"] for r in runs])
    se = math.sqrt(sum(r["N_se"] ** 2 for r in runs)) / 2
    assert mean == pytest.approx(expect, abs=3.5 * se)
    assert all(r["acceptance"]["insertion"] > 0.5 for r in runs)


@pytest.mark.lammps
@pytest.mark.mc
def test_molecules_are_counted_and_charged_ones_have_no_self_energy(tmp_path):
    L = 24.0
    cr = Crystal("box", np.array([18]), np.zeros((1, 3)), np.eye(3) * L)
    model = fw.FrameworkModel("dummy", {"Ar": (0.0, 1.0, 0.0)}, 10.0, False, "test")
    co2 = sorbate("co2")
    _, mu = sr.widom(sr.Host(cr, model), co2, T, tmp_path / "self", insertions=100, steps=10)
    assert np.abs(mu).max() < 1e-3                                  # intramolecular pairs excluded under Ewald
    ghost = dataclasses.replace(co2, key="ghost", sites=tuple(dataclasses.replace(x, charge=0.0, eps_K=0.0)
                                                              for x in co2.sites))
    P = 20.0
    r = sr.gcmc_point(sr.Host(cr, model), ghost, T, P, tmp_path / "ideal", seed=7, phi=1.0, gas=None,
                      cfg=MCSettings(steps=30000, exchanges=10, moves=2, sample=20))
    ideal = P * 1e5 / (eos.R * T) * an.AVOGADRO * 1e-30 * L ** 3
    assert r["N"] == pytest.approx(ideal, abs=max(3.5 * r["N_se"], 0.15))
    assert r["attempts"]["rotation"] > 0


# --------------------------------------------------------------------------- cluster bundles
def test_runs_are_packed_into_32_16_and_8_core_jobs():
    from molforge.core.sorption.bundle import pack
    assert pack(3) == [8] and pack(8) == [8] and pack(9) == [16] and pack(24) == [16, 8] and pack(25) == [32]
    assert pack(40) == [32, 8] and pack(70) == [32, 32, 8] and pack(0) == []


@pytest.mark.lammps
@pytest.mark.mc
def test_bundle_names_its_account_runs_one_core_each_and_imports(tmp_path):
    from molforge.core.remote.scheduler import MissingAccount
    from molforge.core.sorption import bundle as sb
    from tests.test_bundle import _profile
    cr, model = _cage()
    host = sr.Host(cr, model, 1, {(2, 2): (0.0, 1.0)})
    cfg = MCSettings(steps=2000, exchanges=10, moves=5, sample=10)
    runs = []
    for k, P in enumerate((50.0, 100.0, 200.0)):
        d = tmp_path / "prep" / f"p{k}"
        sr.prepare_gcmc(host, LJ, T, P, d, seed=k + 1, cfg=cfg, phi=1.0, gas=None)
        runs.append(d)
    prof = _profile()
    with pytest.raises(MissingAccount):
        sb.export(tmp_path / "proj", runs, prof, "", 0.5, "test")
    b = sb.export(tmp_path / "proj", runs, prof, "hpc_alloc_A", 0.5, "LJ cage test")
    job = (b["folder"] / "job_1.slurm").read_text()
    assert "#SBATCH --account=hpc_alloc_A" in job and "#SBATCH --ntasks=8" in job and "--partition=single" in job
    assert job.count("--exact -n 1 -c 1") == 3 and job.rstrip().endswith('run(s) ended"') and "wait" in job
    assert b["su"] == pytest.approx(8 * 0.75)                      # 8 cores x (0.5 h x 1.5)
    assert "hpc_alloc_A" in (b["folder"] / "README.txt").read_text()
    # the user's returned folder: the same runs, done here
    back = tmp_path / "proj" / "results" / b["id"]
    shutil_copy = __import__("shutil").copytree
    shutil_copy(b["folder"], back)
    for d in sorted((back / "runs").iterdir()):
        sr.execute(d)
    (back / "runs" / "p2" / ".exit").write_text("1\n")             # one run failed on the cluster
    (back / "runs" / "p0" / ".exit").unlink()                       # one was stopped by the wall time, 60 % sampled
    rows = (back / "runs" / "p0" / "samples.txt").read_text().splitlines()
    keep = [r for r in rows if r.startswith("#")] + [r for r in rows if not r.startswith("#")][:120]
    (back / "runs" / "p0" / "samples.txt").write_text("\n".join(keep) + "\n")
    out = sb.import_results(tmp_path / "proj", b["id"])
    assert set(out["runs"]) == {"p0", "p1"} and out["failed"] == {"p2": "exit 1"}
    assert out["runs"]["p0"]["truncated"].endswith("120 of 200 samples analysed") and "truncated" not in out["runs"]["p1"]
    (back / "runs" / "p1" / ".exit").unlink()                       # stopped before half: failed
    (back / "runs" / "p1" / "samples.txt").write_text("\n".join(keep[:50]) + "\n")
    assert "did not finish" in sb.import_results(tmp_path / "proj", b["id"])["failed"]["p1"]
    expect = 50.0 * 1e5 / (eos.R * T) * an.AVOGADRO * 1e-30 * 1000.0 * _grid_boltzmann()
    assert out["runs"]["p0"]["N"] == pytest.approx(expect, rel=0.3)


@pytest.mark.lammps
@pytest.mark.mc
def test_command_line_isotherm_and_henry(tmp_path):
    from ase import Atoms
    from typer.testing import CliRunner

    from molforge.cli import app
    Atoms("Ar", positions=[[0, 0, 0]], cell=np.eye(3) * 10.0, pbc=True).write(tmp_path / "cage.extxyz")
    (tmp_path / "ref.csv").write_text("# label: a made-up reference\nP_bar,mol_per_kg\n1,0.1\n10,1.0\n")
    (tmp_path / "cage.json").write_text(json.dumps({"name": "argon cage", "source": "test", "cutoff": 4.9,
                                                    "tail": False,
                                                    "sites": {"Ar": {"eps_K": 120.0, "sigma": 3.4, "charge": 0.0}}}))
    r = CliRunner().invoke(app, ["sorption", str(tmp_path / "w"), "--framework", str(tmp_path / "cage.extxyz"),
                                 "--model", str(tmp_path / "cage.json"), "--sorbate", "ch4", "--T", "300",
                                 "--pressures", "1,10", "--replicas", "2", "--steps", "1500", "--sample", "10",
                                 "--reference", str(tmp_path / "ref.csv")])
    assert r.exit_code == 0, r.output
    assert "values not yet checked" in r.output and "isotherm.csv" in r.output
    assert (tmp_path / "w" / "sorption" / "ch4_cage_300K" / "isotherm.svg").exists()
    csv_text = (tmp_path / "w" / "sorption" / "ch4_cage_300K" / "isotherm.csv").read_text()
    assert "TraPPE website" in csv_text and csv_text.count("\n1.0,") + csv_text.count("\n10.0,") == 2
    r = CliRunner().invoke(app, ["henry", str(tmp_path / "w"), "--framework", str(tmp_path / "cage.extxyz"),
                                 "--model", str(tmp_path / "cage.json"), "--sorbate", "ch4", "--steps", "20"])
    assert r.exit_code == 0 and "K_H" in r.output, r.output
    r = CliRunner().invoke(app, ["sorption", str(tmp_path / "w"), "--framework", str(tmp_path / "cage.extxyz"),
                                 "--model", "trappe-zeo", "--sorbate", "co2", "--pressures", "1"])
    assert r.exit_code == 2 and "has no parameters for Ar" in r.output
    r = CliRunner().invoke(app, ["sorption", str(tmp_path / "w"), "--framework", str(tmp_path / "cage.extxyz"),
                                 "--model", str(tmp_path / "cage.json"), "--sorbate", "ch4", "--pressures", "1",
                                 "--bundle"])
    assert r.exit_code == 2 and "--account" in r.output


@pytest.mark.lammps
@pytest.mark.mc
def test_tail_corrections_follow_each_insertion(tmp_path):
    """With tail yes, LAMMPS adds 2 e_12 / V to an insertion beside one framework atom (e_ij = 8π ε σ⁶ (σ⁶ − 3 r_c⁶) /
    (9 r_c⁹)), so ⟨W⟩ = W_grid · exp(−β 2 e_12 / V)."""
    cr, _ = _cage()
    model = fw.FrameworkModel("t", {"Ar": (120.0, 3.4, 0.0)}, 4.9, True, "t")
    _, mu = sr.widom(sr.Host(cr, model, 1, {(2, 2): (0.0, 1.0)}), LJ, T, tmp_path, insertions=2000, steps=40)
    w, se = an.boltzmann_factor(mu, T)
    eps, s, rc = 120 * K_TO_KCAL, 3.4, 4.9
    dE = 2 * 8 * math.pi * eps * s ** 6 * (s ** 6 - 3 * rc ** 6) / (9 * rc ** 9) / 1000.0
    assert w == pytest.approx(_grid_boltzmann() * math.exp(-dE / (an.KB_KCAL * T)), abs=max(4 * se, 3e-3))


@pytest.mark.lammps
@pytest.mark.mc
def test_framework_electrostatics_match_an_independent_ewald_sum(tmp_path):
    """One CO₂ among ±0.8 e framework ions: the LAMMPS framework–CO₂ energy (type exclusions, special bonds and
    k-space together) against pymatgen's Ewald summation."""
    from pymatgen.analysis.ewald import EwaldSummation
    from pymatgen.core import Lattice, Structure

    from molforge.core.engine import lammps
    from molforge.core.sorption.inputs import _setup
    L, q = 16.0, 0.8
    pos = np.array([[i, j, k] for i in (0, 8) for j in (0, 8) for k in (0, 8)], float)
    z = np.array([11 if int(p.sum() / 8) % 2 == 0 else 9 for p in pos])           # Na +q, F −q
    model = fw.FrameworkModel("ions", {"Na": (0.0, 1.0, q), "F": (0.0, 1.0, -q)}, 7.5, False, "test")
    crystal = Crystal("ions", z, pos / L, np.eye(3) * L)
    co2 = sorbate("co2")
    rot = np.array([[0.8, 0.6, 0.0], [-0.6, 0.8, 0.0], [0, 0, 1]])
    mol = (co2.coords() - co2.coords().mean(axis=0)) @ rot.T + np.array([4.1, 3.7, 5.2])
    fw.SYMBOL.setdefault(9, "F")
    fw.MASS.setdefault("F", 18.998)

    def energy(tag, m, pre):
        d = tmp_path / tag
        s_ = fw.write_system(d, crystal, m, co2, preplaced=pre)
        lines = _setup(s_, MCSettings(kspace="ewald", kspace_accuracy=1e-7)) + ["thermo_style custom step pe",
                                                                "thermo_modify format float %.10f", "run 0"]
        (d / "in.e").write_text("\n".join(lines) + "\n", encoding="ascii", newline="\n")
        assert lammps.run(d, "in.e", accel="cpu", threads=1).returncode == 0
        return float((d / "log.lammps").read_text().split("Step")[-1].split("\n")[1].split()[1])

    bare = dataclasses.replace(model, sites={"Na": (0.0, 1.0, 0.0), "F": (0.0, 1.0, 0.0)})
    e_lmp = energy("all", model, [mol]) - energy("fw", model, []) - energy("co2", bare, [mol])

    def ewald(with_fw, with_co2):
        sp, xyz, ch = [], [], []
        if with_fw:
            for zz, p in zip(z, pos):
                sp.append("Na" if zz == 11 else "F")
                xyz.append(p)
                ch.append(q if zz == 11 else -q)
        if with_co2:
            for site, p in zip(co2.sites, mol):
                sp.append(site.element)
                xyz.append(p)
                ch.append(site.charge)
        st = Structure(Lattice.cubic(L), sp, xyz, coords_are_cartesian=True, site_properties={"charge": ch})
        return EwaldSummation(st, acc_factor=12.0).total_energy * 23.060548        # eV -> kcal/mol
    e_ref = ewald(True, True) - ewald(True, False) - ewald(False, True)
    assert abs(e_ref) > 0.5 and e_lmp == pytest.approx(e_ref, abs=2e-3)


@pytest.mark.lammps
@pytest.mark.mc
def test_helium_void_fraction_needs_sourced_cross_terms(tmp_path):
    cr, model = _cage()
    he = sorbate("he")
    with pytest.raises(fw.FrameworkError, match="no He-framework terms for Ar"):
        sr.void_fraction(sr.Host(cr, model), he, tmp_path / "refused", T)
    m = dataclasses.replace(model, cross={"He": {"Ar": (120.0, 3.4)}})
    r = sr.void_fraction(sr.Host(cr, m), he, tmp_path / "ok", T, insertions=2000, steps=40)
    assert r["void_fraction"] == pytest.approx(_grid_boltzmann(), abs=max(4 * r["void_fraction_se"], 3e-3))
    assert r["pore_volume_A3"] == pytest.approx(r["void_fraction"] * 1000.0) and not r["helium_checked"]
    m2 = dataclasses.replace(m, checked=True)
    assert sr.void_fraction(sr.Host(cr, m2), he, tmp_path / "ok2", T, insertions=200, steps=5)["helium_checked"]


@pytest.mark.lammps
@pytest.mark.mc
def test_bundle_from_the_command_line_on_a_charged_framework(tmp_path, monkeypatch):
    """The --bundle path: CO2 GCMC on a charged host (full_energy, Ewald with framework charges) runs as the pilot,
    the pilot's time sets the hours, and the bundle names its account and SUs."""
    from ase import Atoms
    from typer.testing import CliRunner

    from molforge.cli import app
    from molforge.core.remote.profile import ClusterProfile
    from tests.test_bundle import _profile
    L = 16.0
    pos = np.array([[i, j, k] for i in (0, 8) for j in (0, 8) for k in (0, 8)], float)
    sym = ["Na" if int(p.sum() / 8) % 2 == 0 else "F" for p in pos]
    Atoms(sym, positions=pos, cell=np.eye(3) * L, pbc=True).write(tmp_path / "ions.extxyz")
    fw.SYMBOL.setdefault(9, "F")
    fw.MASS.setdefault("F", 18.998)
    (tmp_path / "ions.json").write_text(json.dumps({
        "name": "ions", "source": "test", "cutoff": 7.5, "tail": False,
        "sites": {"Na": {"eps_K": 50.0, "sigma": 2.6, "charge": 0.8}, "F": {"eps_K": 50.0, "sigma": 3.0,
                                                                         "charge": -0.8}}}))
    monkeypatch.setattr(ClusterProfile, "load", staticmethod(lambda alias: _profile()))
    r = CliRunner().invoke(app, ["sorption", str(tmp_path / "w"), "--framework", str(tmp_path / "ions.extxyz"),
                                 "--model", str(tmp_path / "ions.json"), "--sorbate", "co2", "--T", "300",
                                 "--pressures", "0.5,5", "--replicas", "3", "--steps", "3000", "--bundle",
                                 "--cluster", "mock", "--account", "hpc_alloc_A"])
    assert r.exit_code == 0, r.output
    assert "pilot at 5 bar" in r.output and "hpc_alloc_A" in r.output
    bdir = next((tmp_path / "w" / "bundles").iterdir())
    plan = json.loads((bdir / "plan.json").read_text())
    assert len(list((bdir / "runs").iterdir())) == 6
    slurm = "".join(p.read_text() for p in bdir.glob("job_*.slurm"))
    assert "--account=hpc_alloc_A" in slurm or "-A hpc_alloc_A" in slurm
    # the k-space is sized once, for the empty host, and fixed (LAMMPS would re-size it at every checkpoint chunk)
    gcmc = next((bdir / "runs").iterdir()) / "in.gcmc"
    assert "kspace_modify gewald" in gcmc.read_text() and " mesh " in gcmc.read_text()
    assert slurm.count("--exact -n 1 -c 1") == 6 and plan
    pil = json.loads((tmp_path / "w" / "sorption" / "co2_ions_300K" / "pilot" / "result.json").read_text()) \
        if (tmp_path / "w" / "sorption" / "co2_ions_300K" / "pilot" / "result.json").exists() else None
    assert pil is None or pil.get("N") is not None


@pytest.mark.lammps
@pytest.mark.mc
def test_bulk_gas_box_reports_density_beside_peng_robinson(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    r = CliRunner().invoke(app, ["sorption", str(tmp_path), "--box", "20", "--sorbate", "ch4", "--T", "300",
                                 "--pressures", "10", "--steps", "1500", "--sample", "10"])
    assert r.exit_code == 2 and "below twice the cutoff" in r.output                 # 20 Å < 2 × 14 Å
    r = CliRunner().invoke(app, ["sorption", str(tmp_path), "--box", "30", "--sorbate", "ch4", "--T", "300",
                                 "--pressures", "10", "--steps", "1500", "--sample", "10"])
    assert r.exit_code == 0 and "Peng-Robinson 0.4" in r.output, r.output
    assert (tmp_path / "sorption" / "ch4_box_300K" / "isotherm.png").exists()
    text = (tmp_path / "sorption" / "ch4_box_300K" / "isotherm.csv").read_text()
    assert "density_mol_L" in text and "mol_per_kg" not in text and "per_cell" not in text
    r = CliRunner().invoke(app, ["sorption", str(tmp_path), "--sorbate", "ch4", "--pressures", "10"])
    assert r.exit_code == 2 and "--box" in r.output


MFI = Path(__file__).parent / "fixtures" / "sorption" / "MFI_COD2300642_P1.cif"


@pytest.mark.lammps
@pytest.mark.mc
def test_kspace_probe_makes_pppm_and_ewald_agree_in_silicalite(tmp_path):
    """The production setting (PPPM 1e-5, TraPPE-zeo, the 2 × 2 × 3 MFI box) against Ewald at 1e-5 and 1e-7, each
    with the k-space parameters fixed by run.kspace_probe: the energy of inserting CO2 into the channels agrees far
    below kT. (Letting LAMMPS size each static run separately gave constant offsets of up to 1.67 kcal/mol.)"""
    from molforge.core.engine import lammps
    from molforge.core.sorption import workflow as sw
    from molforge.core.sorption.inputs import _setup
    host = sw.host_from(MFI, fw.trappe_zeo())
    cart = host.crystal.frac @ host.crystal.cell
    co2 = sorbate("co2")
    rng = np.random.default_rng(3)
    L = np.diag(host.crystal.cell)
    mols = []
    while len(mols) < 3:                                  # centres at least 3.2 Å from every framework atom
        c = rng.random(3) * L
        d = cart - c
        d -= np.round(d / L) * L
        if np.linalg.norm(d, axis=1).min() > 3.2:
            ax = rng.normal(size=3)
            ax /= np.linalg.norm(ax)
            mols.append(c + np.outer([-1.16, 0.0, 1.16], ax))

    def energy(tag, model, pre, cfg):
        d = tmp_path / tag
        s_ = fw.write_system(d, host.crystal, model, co2, preplaced=pre)
        lines = _setup(s_, cfg) + [
            "thermo_style custom step pe", "thermo_modify format float %.10f", "run 0"]
        (d / "in.e").write_text("\n".join(lines) + "\n", encoding="ascii", newline="\n")
        assert lammps.run(d, "in.e", accel="cpu", threads=1).returncode == 0
        return float((d / "log.lammps").read_text().split("Step")[-1].split("\n")[1].split()[1])

    m = fw.trappe_zeo()
    out = {}
    for ks, acc in (("pppm", 1e-5), ("ewald", 1e-5), ("ewald", 1e-7)):
        cfg, info = sr.kspace_probe(host, co2, tmp_path / f"probe_{ks}{acc:g}", MCSettings(kspace=ks,
                                                                                         kspace_accuracy=acc))
        e_fw = energy(f"{ks}{acc:g}_fw", m, [], cfg)
        out[(ks, acc)] = [energy(f"{ks}{acc:g}_{k}", m, [x], cfg) - e_fw - info["kspace_self_kcal"]
                          for k, x in enumerate(mols)]
        assert info["kspace_self_spread_kcal"] < 0.005, info
    ref = out[("ewald", 1e-7)]
    assert max(abs(a) for a in ref) > 0.5                                # the molecules feel the framework
    for k in (("pppm", 1e-5), ("ewald", 1e-5)):                          # kT at 305 K is 0.61 kcal/mol
        assert np.allclose(out[k], ref, atol=0.01), out


def test_equilibration_start_skips_a_rise_and_keeps_the_25_percent_floor():
    rng = np.random.default_rng(0)
    for _ in range(5):                                                   # stationary: at or near the 25 % floor
        assert 500 <= an.equilibration_start(100 + rng.normal(0, 2, 2000)) <= 700
    rise = np.concatenate([np.linspace(20, 100, 1000), np.full(1000, 100.0)]) + rng.normal(0, 2, 2000)
    t0 = an.equilibration_start(rise)
    assert 1000 <= t0 <= 1300                                            # just past the rise
    p = an.point(np.column_stack([np.arange(2000), rise, -rise]), T, 1.0, 1.0, None, 1000.0, 100.0, 1)
    assert p["N"] == pytest.approx(100, abs=0.5) and p["drift"]["equilibrated"] and p["production_from"] >= 0.5


@pytest.mark.lammps
@pytest.mark.mc
def test_a_returned_run_is_continued_from_its_final_configuration(tmp_path):
    """Checkpoints and final.data are written; a continuation starts from the final molecules (bonds and charges
    intact), keeps the earlier samples in front, and its acceptance counts cover the new run only."""
    from molforge.core.sorption import bundle as sb
    L = 30.0
    cr = Crystal("box", np.array([18]), np.zeros((1, 3)), np.eye(3) * L)
    model = fw.FrameworkModel("dummy", {"Ar": (0.0, 1.0, 0.0)}, 14.0, True, "test")
    co2 = sorbate("co2")
    host = sr.Host(cr, model)
    first = tmp_path / "a"
    sr.prepare_gcmc(host, co2, T, 20.0, first, seed=3, cfg=MCSettings(steps=1200, sample=20, checkpoint=500))
    assert 'every 500 "write_data checkpoint.data nocoeff"' in (first / "in.gcmc").read_text()
    sr.execute(first)
    assert (first / "checkpoint.data").exists() and (first / "final.data").exists()
    n_end = int((first / "samples.txt").read_text().split()[-2])
    second = tmp_path / "b"
    meta = sr.continue_run(first, second, steps=600, seed=11)
    assert meta["samples_before"] == 61 and meta["started_from"] == "final.data"
    sr.execute(second)
    rows = an.read_table(second / "samples.txt")
    assert abs(rows[0, 1] - n_end) <= 3                       # starts where the first run ended
    res = sb.interpret(second, meta)
    assert res["samples"] > 30                               # history + new samples, after the equilibration cut
    with pytest.raises(sr.SorptionRunError, match="no final.data"):
        sr.continue_run(tmp_path / "missing", tmp_path / "c", 100, 1)
    # the command: a returned bundle, its runs continued into a new bundle timed from their own logs
    import shutil

    from typer.testing import CliRunner

    from molforge.cli import app
    from molforge.core.remote.profile import ClusterProfile
    from molforge.core.sorption import workflow as sw
    from tests.test_bundle import _profile
    proj = tmp_path / "proj"
    shutil.copytree(first, proj / "results" / "sorption-x" / "runs" / "p00_r1")
    sb.import_results(proj, "sorption-x")
    mp = pytest.MonkeyPatch()
    mp.setattr(ClusterProfile, "load", staticmethod(lambda alias: _profile()))
    try:
        r = CliRunner().invoke(app, ["sorption-continue", str(proj), "sorption-x", "--runs", "all", "--steps",
                                     "40000", "--cluster", "mock", "--account", "hpc_alloc_A"])
    finally:
        mp.undo()
    assert r.exit_code == 0, r.output
    assert "1 run(s) continued" in r.output and "hpc_alloc_A" in r.output
    cont = proj / "sorption" / "sorption-x-cont" / "p00_r1"
    assert "run 40000" in (cont / "in.gcmc").read_text() and (cont / "samples_before.txt").exists()
    # a new isotherm timed from the returned run's cluster log (per Monte Carlo attempt) instead of a pilot here
    per, name = sw.cluster_seconds_per_attempt(proj / "results" / "sorption-x")
    assert name == "p00_r1" and per == pytest.approx(sw.cluster_seconds_per_step(first) / 20.0)
    mp = pytest.MonkeyPatch()
    mp.setattr(ClusterProfile, "load", staticmethod(lambda alias: _profile()))
    try:
        r = CliRunner().invoke(app, ["sorption", str(tmp_path / "p2"), "--box", "30", "--sorbate", "co2",
                                     "--pressures", "5,10", "--steps", "1000000", "--exchanges", "15", "--moves",
                                     "5", "--timing-from", str(proj / "results" / "sorption-x"), "--bundle",
                                     "--cluster", "mock", "--account", "hpc_alloc_A"])
    finally:
        mp.undo()
    assert r.exit_code == 0, r.output
    assert "timing from sorption-x/p00_r1" in r.output and "pilot" not in r.output
    readme = next((tmp_path / "p2" / "bundles").glob("sorption-*/README.txt")).read_text()
    assert f"projected at {per * 20 * 1e6 / 3600:.2f} h" in readme and "1.3x" in readme
