"""Si/B stage 0 (user decisions 2026-11-25): the thermochemistry against ORCA's, the Eyring and Arrhenius relations,
the model reactions, the SU budget rule, the cluster bundle, and the import of a finished pathway."""
import json
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from molforge.core.analysis import thermochem as tc
from molforge.core.react import barriers as B

FIX = Path(__file__).parent / "fixtures" / "thermo"
BASH = shutil.which("bash")


@pytest.mark.parametrize("case", ["methanol_298", "methanol_600", "glycol_298", "glycol_600"])
def test_the_thermochemistry_matches_orca(case):
    """GFN2-xTB Opt Freq in ORCA 6.0.1 (1 atm, quasi-RRHO): G - E_el to 0.01 kcal/mol at 298 and 600 K."""
    rows = {ln.split()[0]: (float(ln.split()[1]), float(ln.split()[2])) for ln in (FIX / "orca_gibbs.txt").read_text()
            .splitlines()}
    e_el, g_orca = rows[case]
    sym, x, _ = B.read_xyz(FIX / f"{case}.xyz")
    f = B.hess_frequencies(FIX / f"{case}.hess")
    T = 298.15 if case.endswith("298") else 600.0
    ours = tc.thermo(e_el, [B.MASS[s] for s in sym], x, f, T, standard="1atm")
    assert ours["g_corr_kcal"] == pytest.approx((g_orca - e_el) * tc.HARTREE_KCAL, abs=0.01)
    one_molar = tc.thermo(e_el, [B.MASS[s] for s in sym], x, f, T, standard="1M")
    # 1 M against 1 atm: RT ln(c° R T / p°) less entropy, so G is higher by about that much
    assert one_molar["g_corr_kcal"] - ours["g_corr_kcal"] == pytest.approx(
        tc.R_KCAL * T * np.log(1000 * tc.NA * tc.KB * T / 101325.0), abs=1e-6)


def test_eyring_and_the_one_event_per_ns_threshold():
    need = tc.dg_for_rate(1e9, 600.0)
    assert need == pytest.approx(11.2, abs=0.05)                     # the user's ~11 kcal/mol at 600 K
    assert tc.eyring_rate(need, 600.0) == pytest.approx(1e9, rel=1e-9)
    a = tc.arrhenius_from(20.0, -0.005, 500.0)
    k_eyring = tc.KB * 500 / tc.H * np.exp(-0.005 / tc.R_KCAL) * np.exp(-20.0 / (tc.R_KCAL * 500))
    assert a["A_per_s"] * np.exp(-a["Ea_kcal"] / (tc.R_KCAL * 500)) == pytest.approx(k_eyring, rel=1e-9)


@pytest.mark.parametrize("pw", B.PATHWAYS, ids=lambda p: p.id)
def test_every_model_reaction_is_well_formed(pw):
    mols = [B.build(s) for s in pw.reactants]
    maps = {k for m in mols for k in m.maps}
    assert {i for b in pw.form + pw.break_ for i in b} <= maps
    assert sum(m.charge for m in mols) == pw.charge and pw.chemistry in B.CHEMISTRY and pw.citation
    for i, j in pw.break_:                                          # a breaking bond is a bond of one reactant
        m = next(m for m in mols if i in m.maps and j in m.maps)
        assert tuple(sorted((m.maps[i], m.maps[j]))) in B.bonds_of(m.symbols, m.xyz)
    assert {p.chemistry for p in B.PATHWAYS} == {1, 2, 3}


def _prep(pid: str, n_atoms_each=(13, 6)) -> B.Prepared:
    pw = B.BY_ID[pid]
    mols = [B.build(s) for s in pw.reactants]
    sym = mols[0].symbols + mols[1].symbols
    xyz = np.vstack([mols[0].xyz, mols[1].xyz + 6.0]).tolist()
    cand = B.Candidate(0, [B.Step(xyz, -10.0, -900.0, "R", "P")], xyz, xyz, -10.05, -10.06)
    return B.Prepared({**pw.__dict__}, sym, [], [], [cand], [
        {"smiles": m.smiles, "symbols": m.symbols, "charge": m.charge, "conformers": [(m.xyz.tolist(), -5.0)]}
        for m in mols])


def test_the_budget_drops_chemistries_from_the_bottom():
    preps = {p: _prep(p) for p in ("1a", "1b", "2a", "2b", "3a", "3b")}
    plan = B.plan_budget(preps, budget=250.0)
    per = plan["per_chemistry"]
    assert per[3]["su"] > per[1]["su"] and all(v["su"] > 0 for v in per.values())
    assert plan["kept"] == [c for c in (1, 2, 3) if sum(per[k]["su"] for k in range(1, c + 1)) <= 250.0]
    assert plan["total_su"] <= 250.0 and plan["kept"][:1] == [1]
    assert B.minutes_per_gradient(["C"] * 10 + ["H"] * 30) < B.minutes_per_gradient(["Si"] * 10 + ["H"] * 30)


def test_the_stage0_bundle_names_its_account_and_runs_every_step(tmp_path):
    from molforge.core.project import Project
    from molforge.core.remote import allocations
    from molforge.core.remote.profile import ClusterProfile
    proj = Project.create(tmp_path / "p", "p")
    prof = ClusterProfile(alias="mock", host="h.example.edu", user="u", workdir="/work/u/molforge", scheduler="slurm",
                          qm_setup=["module load orca"])
    preps = {p: _prep(p) for p in ("1a", "1b", "2a", "2b")}
    with pytest.raises(B.BarrierError, match="allocation"):
        B.export(proj, preps, prof, "")
    b = B.export(proj, preps, prof, "acct", chemistries=[1])
    f = b["folder"]
    assert sorted(p.name for p in f.iterdir() if p.is_dir()) == ["1a", "1b"]
    job = (f / "1a" / "job.slurm").read_text()
    assert "#SBATCH --account=acct" in job and "module load orca" in job and "bash run.sh" in job
    run = (f / "1a" / "run.sh").read_text()
    for step in ("OptTS Freq", "IRC", "InitHess read", "Opt Freq", "/VIBRATIONAL FREQUENCIES/{n=0}", "cc_ts$k",
                 "cc_end${k}_$s", "cc_mono", "NSTEPS"):
        assert step in run, step
    env = (f / "1a" / "pathway.env").read_text()
    assert 'LEVEL="wB97X-D3 def2-TZVP def2/J RIJCOSX"' in env and "DLPNO-CCSD(T) def2-TZVP def2-TZVP/C" in env
    assert (f / "1a" / "ts0_c1.xyz").exists() and (f / "1a" / "mono0_c1.xyz").exists() and 'NSTEPS="1"' in env
    readme = (f / "README.txt").read_text()
    assert "acct" in readme and "molforge barriers-import" in readme
    assert {c["job"] for c in allocations.load()["charges"]} >= {f"{b['id']}/1a", f"{b['id']}/1b"}
    if BASH:
        for s in ("1a/run.sh", "1a/job.slurm", "submit.sh"):
            assert subprocess.run([BASH, "-n", str(f / s)]).returncode == 0, s


def _hess(path: Path, freqs: list[float]) -> None:
    n = len(freqs) + 6
    lines = ["$vibrational_frequencies", str(n)] + [f"{k} 0.000000" for k in range(6)] + \
        [f"{k + 6} {w:.6f}" for k, w in enumerate(freqs)] + ["", "$end"]
    path.write_text("\n".join(lines) + "\n")


def _out(path: Path, e: float) -> None:
    path.write_text(f"FINAL SINGLE POINT ENERGY      {e:.10f}\n****ORCA TERMINATED NORMALLY****\n")


def _species_files(d: Path, base: str, sym, x, e: float, cc: float, freqs: list[float]) -> None:
    B.write_xyz(d / f"{base}.xyz", sym, x)
    _hess(d / f"{base}.hess", freqs)
    _out(d / f"{base}.out", e)
    _out(d / f"cc_{base}.out", cc)


def _finished(tmp_path: Path, two_steps: bool):
    """A synthetic finished pathway 1b: geometries whose bond graphs are the reactant (R), an intermediate (I: the
    moving H pulled off) and the product (P: the methanol O pulled off as well)."""
    pw = B.BY_ID["1b"]
    mols = [B.build(s) for s in pw.reactants]
    sym = mols[0].symbols + mols[1].symbols
    off = len(mols[0].symbols)
    xr = np.vstack([mols[0].xyz, mols[1].xyz + np.array([6.0, 0, 0])])
    xi = xr.copy()
    xi[off + mols[1].maps[4]] += np.array([0.0, 0.0, 8.0])
    xp = xi.copy()
    xp[off + mols[1].maps[3]] += np.array([0.0, 8.0, 0.0])
    r_b, i_b, p_b = (sorted(B.bonds_of(sym, x)) for x in (xr, xi, xp))
    assert len({tuple(map(tuple, b)) for b in (r_b, i_b, p_b)}) == 3
    steps = [B.Step(xr.tolist(), -1, -800, "R", "I"), B.Step(xr.tolist(), -1, -700, "I", "P")] if two_steps else         [B.Step(xr.tolist(), -1, -800, "R", "P")]
    cand = B.Candidate(0, steps, xr.tolist(), xp.tolist(), -1, -1, xi.tolist() if two_steps else None, None,
                       i_b if two_steps else None)
    prep = B.Prepared({**pw.__dict__}, sym, r_b, p_b if two_steps else i_b, [cand], [])
    d = tmp_path / "1b"
    d.mkdir()
    (d / "prepared.json").write_text(json.dumps(prep.to_dict()))
    (d / ".molforge_status").write_text("completed" + chr(10))
    real = [300.0 + 50 * k for k in range(3 * len(sym) - 7)]
    hk = tc.HARTREE_KCAL
    if two_steps:     # TS0 12 kcal/mol, TS1 20 kcal/mol (DLPNO) above R; I at -3
        _species_files(d, "ts0", sym, xr, -100.0, -100.5 + 12 / hk, [-800.0] + real)
        _species_files(d, "end0_F", sym, xr, -100.03, -100.5, real + [400.0])
        _species_files(d, "end0_B", sym, xi, -100.04, -100.5 - 3 / hk, real + [400.0])
        _species_files(d, "ts1", sym, xi, -100.0, -100.5 + 20 / hk, [-700.0] + real)
        _species_files(d, "end1_F", sym, xi, -100.04, -100.5 - 3 / hk, real + [400.0])
        _species_files(d, "end1_B", sym, xp, -100.05, -100.51, real + [400.0])
    else:             # one step: TS 20 kcal/mol above R; the product is the "I" geometry
        _species_files(d, "ts0", sym, xr, -100.0, -100.5 + 20 / hk, [-800.0] + real)
        _species_files(d, "end0_F", sym, xr, -100.03, -100.5, real + [400.0])
        _species_files(d, "end0_B", sym, xi, -100.02, -100.49, real + [410.0])
    return d


@pytest.mark.parametrize("two_steps", [False, True], ids=["one step", "two steps"])
def test_a_finished_pathway_is_read_and_assessed(tmp_path, two_steps):
    """The TS 20 kcal/mol (DLPNO) above the reactant complex, one imaginary mode per TS, every IRC connecting the
    minima its step should; for two steps the barrier is the higher TS's."""
    d = _finished(tmp_path, two_steps)
    res = B.analyse_pathway(d)
    assert res["n_steps"] == (2 if two_steps else 1) and res["rate_limiting_step"] == (1 if two_steps else 0)
    assert all(v for k, v in res["checks"].items() if "imaginary" in k or "connects" in k)
    assert res["dE_cc_kcal"] == pytest.approx(20.0, abs=1e-6)
    row = res["T"][600.0]
    assert row["events_per_site_per_ns"] == pytest.approx(tc.eyring_rate(row["dG_kcal"], 600.0) * 1e-9)
    if two_steps:
        assert row["dG_I_kcal"] < 0 and row["steps_dG_kcal"][0] < row["steps_dG_kcal"][1]
    a = B.assess(res)
    assert a["route_m_ok_plain_md"] == (row["dG_kcal"] <= 11.2) and "Ea =" in a["hybrid"]
    assert ("enhanced sampling" in a["route_m"]) != a["route_m_ok_plain_md"]
    (d / "ts0.hess").write_text((d / "ts0.hess").read_text().replace(" 300.000000", " -300.000000", 1))
    with pytest.raises(B.BarrierError, match="checks failed"):
        B.analyse_pathway(d)


def test_the_rotation_is_proper():
    rng = np.random.default_rng(3)
    for _ in range(50):
        r = B._rotation(rng)
        assert np.allclose(r @ r.T, np.eye(3), atol=1e-12) and np.linalg.det(r) == pytest.approx(1.0)


FAKE_ORCA = """#!/bin/bash
# ORCA stand-in: an optimisation from a *_restart1.xyz converges; any other stops at the cycle limit
inp="$1"; base="${inp%.inp}"
echo "1" > "$base.xyz"; echo "scratch" > "$base.SCF.tmp"
if grep -q "_restart1.xyz" "$inp"; then echo "                    ***********************HURRAY********************"
else echo "       The optimization did not converge but reached the maximum "; fi
echo "****ORCA TERMINATED NORMALLY****"
"""


@pytest.mark.skipif(BASH is None, reason="needs bash")
def test_an_optimisation_at_the_cycle_limit_is_restarted_and_scratch_removed(tmp_path):
    """Stage 0, 2026-11-26: ORCA prints TERMINATED NORMALLY at its cycle limit too and skips the frequencies; the
    run restarts from the last geometry with an exact Hessian, and ORCA's *.tmp scratch is removed on exit."""
    bin_ = tmp_path / "bin"
    bin_.mkdir()
    (bin_ / "orca").write_text(FAKE_ORCA, newline="\n")
    (bin_ / "orca").chmod(0o755)
    (tmp_path / "start.xyz").write_text("1\n\nH 0 0 0\n")
    script = ('LEVEL=x; CC_LEVEL=y; NPROCS=1; MAXCORE=1\n' + B.QM_FUNCS
              + 'opt end0_F start.xyz 0 "TightOpt Freq" "" 1; echo "rc=$?"\n')
    (tmp_path / "t.sh").write_text(script, newline="\n")
    env = {**os.environ, "PATH": f"{bin_.as_posix()}:" + os.environ.get("PATH", "")}
    r = subprocess.run([BASH, "t.sh"], cwd=tmp_path, capture_output=True, text=True, env=env)
    assert "rc=0" in r.stdout, r.stdout + r.stderr
    assert (tmp_path / "end0_F_try1.out").exists() and "HURRAY" in (tmp_path / "end0_F.out").read_text()
    inp = (tmp_path / "end0_F.inp").read_text()
    assert "end0_F_restart1.xyz" in inp and "Calc_Hess true" in inp
    assert not list(tmp_path.glob("*.tmp"))


def _stage0_project(tmp_path):
    """A project holding a copied-back stage 0 bundle (pathway 1b) whose reactant complex stopped at the cycle
    limit, as pathways 1a and 1b did on 2026-11-26."""
    from molforge.core.project import Project
    proj = Project.create(tmp_path / "p", "p")
    bid = "barriers-20261126-000000"
    res = proj.path("results", bid)
    res.mkdir(parents=True)
    d = _finished(res, two_steps=False)
    (d / "pathway.env").write_text('CHARGE="0"\nMULT="1"\nMAXCORE="2500"\nMONO_CHARGES="0 0"\n')
    (d / "end0_F.hess").unlink()
    (d / "end0_F.out").write_text("FINAL SINGLE POINT ENERGY      -100.0300000000\n"
                                  f"       The optimization {B.NOT_CONVERGED} \n****ORCA TERMINATED NORMALLY****\n")
    (proj.root / "bundles" / bid).mkdir(parents=True)
    (proj.root / "bundles" / bid / "plan.json").write_text(json.dumps(
        {"id": bid, "level": B.LEVEL, "cc_level": B.CC_LEVEL, "cores": 16, "jobs": [{"pathway": "1b"}]}))
    return proj, bid, d


def test_an_unconverged_minimum_is_named_and_its_followup_merges_back(tmp_path):
    from molforge.core.remote.profile import ClusterProfile
    proj, bid, d = _stage0_project(tmp_path)
    assert B.unconverged(d) == ["end0_F"]
    with pytest.raises(B.BarrierError, match="end0_F stopped at ORCA's cycle limit"):
        B.analyse_pathway(d)
    assert "barriers-followup" in B.import_results(proj, bid)["problems"][0]
    prof = ClusterProfile(alias="mock", host="h.example.edu", user="u", workdir="/work/u/molforge", scheduler="slurm",
                          qm_setup=["module load orca"])
    with pytest.raises(B.BarrierError, match="allocation"):
        B.export_followup(proj, bid, prof, "")
    b = B.export_followup(proj, bid, prof, "acct")
    f = b["folder"] / "1b"
    assert [j["items"] for j in b["jobs"]] == [["end0_F"]] and b["su"] > 0
    assert "#SBATCH --account=acct" in (f / "job.slurm").read_text()
    assert 'ITEMS="end0_F:0:1"' in (f / "pathway.env").read_text() and (f / "end0_F_restart0.xyz").exists()
    readme = (b["folder"] / "README.txt").read_text()
    assert "acct" in readme and "molforge barriers-import" in readme and b["id"] in readme
    if BASH:
        assert subprocess.run([BASH, "-n", str(f / "run.sh")]).returncode == 0
    # the follow-up's results come back; importing it merges them and reads the pathway again
    back = proj.path("results", b["id"], "1b")
    back.mkdir(parents=True)
    (back / ".molforge_status").write_text("completed\n")
    (back / ".molforge_elapsed").write_text("1800\n")
    sym, x, _ = B.read_xyz(d / "end0_F.xyz")
    real = [300.0 + 50 * k for k in range(3 * len(sym) - 7)]
    _species_files(back, "end0_F", sym, x, -100.03, -100.5, real + [400.0])
    rep = B.import_results(proj, b["id"])
    assert not rep["problems"] and rep["followup"]["merged"] == {"1b": ["end0_F"]}
    assert rep["pathways"]["1b"]["dE_cc_kcal"] == pytest.approx(20.0, abs=1e-6)
    assert _not_converged_in(d / f"superseded-{b['id']}" / "end0_F.out") and (d / "end0_F.hess").exists()
    assert json.loads((d / "followups.json").read_text())[0]["replaced"] == ["end0_F"]
    assert B.import_results(proj, b["id"])["pathways"]["1b"]       # importing again changes nothing
    assert _not_converged_in(d / f"superseded-{b['id']}" / "end0_F.out")


def _not_converged_in(path: Path) -> bool:
    return B.NOT_CONVERGED in path.read_text()
