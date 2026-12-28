"""ADR-0023 step 5: the exchange rate against temperature and the network-conservation report.

Synthetic folders with known answers (rates that follow an Arrhenius law, a swap that conserves the network and one
that does not), the protocol's jobs, and the reference case: the 3b.2 vitrimer exchange hold that ran on the cluster
(its data files are in the local .demo project, which is not in git; skipped without it)."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest

from molforge.core.analysis import conservation as cons
from molforge.core.project import Job, Project
from molforge.core.protocol import analysis as an
from molforge.core.protocol import references as refs
from molforge.core.protocol.properties import PROTOCOLS, ExchangeRate
from molforge.core.protocol.script import Protocol
from molforge.core.protocol.stages import RawBlock
from tests.test_protocol_analysis import _bond_dump
from tests.test_protocol_export import _vitrimer


# --------------------------------------------------------------------------- tiny LAMMPS data files
def _data(path: Path, bonds: list[tuple[int, int, int]], charges=None, types=None, n=8) -> Path:
    """n atoms (S atoms 1-4 of type 1, C atoms of type 2); bonds (type, a, b)."""
    charges = charges or [0.0] * n
    types = types or [1, 1, 1, 1] + [2] * (n - 4)
    lines = ["LAMMPS data (test)", "", f"{n} atoms", "2 atom types", f"{len(bonds)} bonds", "4 bond types", "",
             "0.0 20.0 xlo xhi", "0.0 20.0 ylo yhi", "0.0 20.0 zlo zhi", "", "Masses", "", "1 32.06", "2 12.011", "",
             "Atoms # full", ""]
    lines += [f"{k + 1} 1 {types[k]} {charges[k]} {2.0 * k} 1.0 1.0" for k in range(n)]
    lines += ["", "Bonds", ""] + [f"{k + 1} {t} {a} {b}" for k, (t, a, b) in enumerate(bonds)]
    path.write_text("\n".join(lines) + "\n")
    return path


# S-S bonds are type 1; each S also bonds a C (type 2)
SC = [(2, 1, 5), (2, 2, 6), (2, 3, 7), (2, 4, 8)]


def test_a_swap_of_partners_conserves_the_network(tmp_path):
    a = _data(tmp_path / "eq.data", [(1, 1, 2), (1, 3, 4), *SC])
    b = _data(tmp_path / "x600.data", [(1, 1, 3), (1, 2, 4), *SC])
    r = cons.compare(a, b, [1])
    assert r["conserved"] and r["failures"] == []
    assert r["dynamic_bonds_before"] == r["dynamic_bonds_after"] == 2 and r["original_dynamic_bonds_kept"] == 0
    assert r["exchanged_fraction"] == 1.0 and r["max_charge_change"] == 0.0 and r["molecules_after"] == 2


def test_a_lost_bond_a_type_change_or_charge_drift_is_reported(tmp_path):
    a = _data(tmp_path / "eq.data", [(1, 1, 2), (1, 3, 4), *SC])
    lost = cons.compare(a, _data(tmp_path / "b1.data", [(1, 1, 3), *SC]), [1])
    assert not lost["conserved"] and "dynamic bonds 2 -> 1" in str(lost["failures"])
    typ = cons.compare(a, _data(tmp_path / "b2.data", [(1, 1, 2), (1, 3, 4), *SC], types=[1, 1, 1, 2, 2, 2, 2, 2]), [1])
    assert not typ["conserved"] and "the number of atoms of some type changed" in typ["failures"]
    # an exchange that moves a hydrogen swaps two atoms' types: the counts are kept, so it is conserved
    swap = cons.compare(a, _data(tmp_path / "b4.data", [(1, 1, 2), (1, 3, 4), *SC], types=[1, 2, 1, 1, 2, 1, 2, 2]), [1])
    assert swap["conserved"] and swap["type_counts_unchanged"] and swap["atoms_retyped"] == 2
    q = cons.compare(a, _data(tmp_path / "b3.data", [(1, 1, 2), (1, 3, 4), *SC], charges=[0.01] + [0.0] * 7), [1])
    assert not q["conserved"] and q["max_charge_change"] == pytest.approx(0.01) and "net charge" in str(q["failures"])


# --------------------------------------------------------------------------- the protocol
def test_one_job_per_temperature_with_an_exchange_hold():
    st, ctx = _vitrimer()
    proto = ExchangeRate()
    assert "exchange_rate" in PROTOCOLS and proto.uses_exchange({})
    jobs = proto.jobs(st, ctx, T_low=500.0, T_high=650.0, T_step=50.0, hold_ns=2.0)
    assert [j.name for j in jobs] == ["T500", "T550", "T600", "T650"]
    hold = jobs[2].protocol.stages()[-1]
    assert hold.kind == "strain_hold" and hold.name == "x600" and hold.params["strain"] == 0.0
    assert hold.params["exchange"] == 1 and hold.params["T"] == 600.0 and hold.params["seed"] == 9301 + 7
    assert jobs[2].ns == pytest.approx({"md": 0.6, "exchange": 2.0})
    text = jobs[2].script()
    assert "bonds.x600.dump" in text and "write_data      x600.data" in text and "fix             rxn" in text
    back = Protocol.from_script(text, ctx)
    assert not any(isinstance(b, RawBlock) for b in back.blocks) and back.to_script() == text
    with pytest.raises(KeyError, match="exchange templates"):
        proto.jobs(st, {})
    with pytest.raises(ValueError, match="T_low"):
        proto.jobs(st, ctx, T_low=600.0, T_high=500.0)


def test_a_measured_activation_energy_scales_the_probability_with_temperature():
    """ADR-0053 d: the dioxaborolane rates use the measured Ea (15.9 kJ/mol). prob applies at T_ref (default T_high),
    lower temperatures get prob x exp(-Ea/R (1/T - 1/T_ref)); without Ea the probability is the same at every T."""
    st, ctx = _vitrimer()
    proto = ExchangeRate()
    kw = dict(T_low=400.0, T_high=480.0, T_step=40.0, hold_ns=2.0)
    flat = [j.protocol.stages()[-1].params["prob"] for j in proto.jobs(st, ctx, **kw)]
    assert flat == [0.01, 0.01, 0.01]           # the default since 2026-12-27 (re-fire limit)
    probs = [j.protocol.stages()[-1].params["prob"] for j in proto.jobs(st, ctx, Ea_kJ_mol=15.9, prob=1.0, **kw)]
    want = [math.exp(-15900 / 8.314462618 * (1 / T - 1 / 480.0)) for T in (400.0, 440.0, 480.0)]
    assert probs == pytest.approx(want) and probs[-1] == 1.0 and probs[0] == pytest.approx(0.451, abs=0.001)
    half = [j.protocol.stages()[-1].params["prob"] for j in proto.jobs(st, ctx, Ea_kJ_mol=15.9, prob=0.5, **kw)]
    assert half == pytest.approx([0.5 * w for w in want])
    with pytest.raises(ValueError, match="> 1"):
        proto.jobs(st, ctx, Ea_kJ_mol=15.9, T_ref=400.0, prob=1.0, **kw)


# --------------------------------------------------------------------------- analysis: rate and Arrhenius fit
EA = 40.0                         # kJ/mol, the synthetic rates' activation energy
K600 = 2.0                        # partner changes per bond per ns at 600 K


def _k(T):
    return K600 * math.exp(-EA * 1000 / an.R_J * (1 / T - 1 / 600.0))


def _rate_folder(d: Path, T: float, hold_ns=2.0, frame_ps=10.0, seed=0, conserved=True):
    """A finished exchange-rate job at T: bond dumps whose 2 S-S bonds swap partners at rate _k(T) per bond per ns."""
    d.mkdir(parents=True)
    rng = np.random.default_rng(seed)
    cycle = [[(1, 2), (3, 4)], [(1, 3), (2, 4)], [(1, 4), (2, 3)]]
    n = int(hold_ns * 1000 / frame_ps)
    p = _k(T) * frame_ps / 1000.0                       # chance of a change per frame interval
    state, frames = 0, []
    for _ in range(n + 1):
        frames.append(cycle[state])
        if rng.random() < p:
            state = (state + 1) % 3                      # a new partner (never straight back)
    _bond_dump(d / f"bonds.x{T:.0f}.dump", [[(a, b) for a, b in f] for f in frames], every=int(frame_ps * 1000))
    _data(d / "eq.data", [(4, 1, 2), (4, 3, 4), *SC])
    last = [(4, *frames[-1][0]), (4, *frames[-1][1])]   # the dump helper writes S-S as bond type 4
    _data(d / f"x{T:.0f}.data", (last if conserved else last[:1]) + SC)
    (d / "in.protocol").write_text("fix             rxn all bond/react stabilization yes statted 0.03 &\n"
                                   "                react disulfide_metathesis all 10 0.0 4.5 a b c prob 1.0 7\n")


def test_rate_per_temperature_and_the_arrhenius_fit_of_the_simulated_rate(tmp_path):
    proj = Project.create(tmp_path / "p", "x")
    refs.set(proj, "arrhenius", {"tau_ref_s": 42.0, "T_ref_K": 473.15, "Ea_kJ_mol": 200.0,
                                 "source": "Ruiz de Luzuriaga et al. 2022, V1"})
    s = ExchangeRate().values(T_low=500.0, T_high=650.0, T_step=50.0, hold_ns=40.0)
    results = []
    for rep in range(3):
        for T in (500.0, 550.0, 600.0, 650.0):
            _rate_folder(tmp_path / f"r{rep}_{T:.0f}", T, hold_ns=40.0, seed=100 * rep + int(T))
            results.append(an.analyse_job(tmp_path / f"r{rep}_{T:.0f}", {"id": "exchange_rate", "settings": s,
                                                                         "job": f"T{T:.0f}"}))
    r600 = next(r for r in results if r["T"] == 600.0)
    assert r600["kind"] == "exchange_rate" and r600["conservation"]["conserved"]
    assert r600["mechanisms"] == ["disulfide_metathesis"] and r600["accelerated"] is True
    assert r600["rate_per_bond_per_ns"] == pytest.approx(K600, rel=0.35)
    g = an.rate_group(proj, results)
    assert [row["T"] for row in g["per_T"]] == [500.0, 550.0, 600.0, 650.0] and g["per_T"][0]["n"] == 3
    fit = g["arrhenius_sim"]
    assert fit["n_points"] == 12 and fit["Ea_kJ_mol"] == pytest.approx(EA, abs=12.0) and fit["Ea_se_kJ_mol"] > 0
    assert g["conservation"]["conserved"] and g["report_first"] == "network conserved in every run"
    assert g["reference_Ea"]["Ea_kJ_mol"] == 200.0 and "not of the chemistry" in g["note"]
    assert "simulated Ea" in g["text"] and "accelerated simulation rate" in g["text"]


def test_a_run_that_lost_a_bond_is_reported_first(tmp_path):
    proj = Project.create(tmp_path / "p", "x")
    s = ExchangeRate().values()
    _rate_folder(tmp_path / "ok", 600.0)
    _rate_folder(tmp_path / "bad", 650.0, conserved=False)
    res = [an.analyse_job(tmp_path / "ok", {"id": "exchange_rate", "settings": s, "job": "T600"}),
           an.analyse_job(tmp_path / "bad", {"id": "exchange_rate", "settings": s, "job": "T650"})]
    g = an.rate_group(proj, res)
    assert not g["conservation"]["conserved"] and g["report_first"].startswith("NETWORK NOT CONSERVED: T650")


def test_arrhenius_needs_two_temperatures_with_exchange():
    assert an.arrhenius_fit([600.0, 600.0], [1.0, 1.2]) is None
    assert an.arrhenius_fit([500.0, 600.0], [0.0, 1.0]) is None
    two = an.arrhenius_fit([500.0, 600.0], [_k(500.0), _k(600.0)])
    assert two["Ea_kJ_mol"] == pytest.approx(EA) and two["Ea_se_kJ_mol"] is None


# --------------------------------------------------------------------------- the project report
def test_the_conservation_report_gathers_every_exchange_hold_per_mechanism(tmp_path):
    proj = Project.create(tmp_path / "p", "x")
    s = ExchangeRate().values()
    for name, T, ok in (("a", 600.0, True), ("b", 650.0, False)):
        d = proj.path("results", name)
        _rate_folder(d, T, conserved=ok)
        f = tmp_path / f"in_{name}"
        f.write_text("x")
        job = proj.stage_job(f"exchange_rate_T{T:.0f}", {"in.protocol": f})
        res = an.analyse_job(d, {"id": "exchange_rate", "settings": s, "job": f"T{T:.0f}"})
        Job(proj, job.id, job.dir, job.input_hash).update("completed", "", results_dir=f"results/{name}",
                                                          summary={"protocol_result": res})
    rep = an.conservation_report(proj)
    m = rep["mechanisms"]["disulfide_metathesis"]
    assert m["runs"] == 2 and m["checked"] == 2 and m["conserved"] == 1 and m["verdict"] == "NOT CONSERVED in some runs"
    assert json.loads(proj.path("analysis", "network_conservation.json").read_text())["mechanisms"]
    text = an.conservation_text(rep)
    assert text.startswith("disulfide_metathesis: NOT CONSERVED in some runs (1 of 2 checked") and "dynamic bonds 2 -> 1" in text
    assert an.conservation_text(an.conservation_report(Project.create(tmp_path / "q", "y"))).startswith("No analysed")


# --------------------------------------------------------------------------- reference case: the vitrimer 3b.2 hold
RUN = Path(__file__).parent.parent / ".demo" / "vitrimer" / "results" / "20261121-193438-5d9841"


@pytest.mark.skipif(not (RUN / "hold_on.data").exists(), reason="needs the local vitrimer project's 3b.2 results")
def test_the_vitrimer_exchange_hold_that_ran_conserved_its_network():
    from molforge.core.io.lammps_data import read_data
    labels = read_data(RUN / "equil.data").types["bond"].labels()
    ss = [k + 1 for k, lab in enumerate(labels) if lab == "ss-ss"]
    on = cons.compare(RUN / "equil.data", RUN / "hold_on.data", ss)
    off = cons.compare(RUN / "equil.data", RUN / "hold_off.data", ss)
    assert on["conserved"] and off["conserved"]
    assert (on["dynamic_bonds_before"], on["original_dynamic_bonds_kept"]) == (32, 25)      # 7 of 32 exchanged at 450 K
    assert off["original_dynamic_bonds_kept"] == 32                                         # the control: none
    assert on["bonds_before"] == on["bonds_after"] == 4256 and on["max_charge_change"] == 0.0


def test_the_dynamic_bonds_are_declared_in_the_input_and_read_back(tmp_path):
    """An exchange's dynamic bonds by type label (2026-11-24): not every bond between atoms of the dynamic types (an
    unreacted acid's C-OH bond joins two such atoms, and transesterification never breaks it)."""
    st, ctx = _vitrimer()
    ctx = {"exchange": {**ctx["exchange"], "dyn_bond_labels": ["c-os", "ho-oh"]}}
    (job,) = ExchangeRate().jobs(st, ctx, T_low=600.0, T_high=600.0)
    text = job.script()
    assert "# molforge-dynamic-bonds: c-os ho-oh" in text and Protocol.from_script(text, ctx).to_script() == text
    (tmp_path / "in.protocol").write_text(text)
    d = _data(tmp_path / "eq.data", [(1, 1, 2), (1, 3, 4), *SC]).read_text().replace(
        "Masses", "Bond Type Labels\n\n1 os-c\n2 c-oh\n3 c3-os\n4 ho-oh\n\nMasses")
    (tmp_path / "eq.data").write_text(d)
    assert an.declared_bond_types(tmp_path) == [1, 4]                  # labels in either order; c-oh is not one
    (tmp_path / "in.protocol").write_text(text.replace("# molforge-dynamic-bonds: c-os ho-oh\n", ""))
    assert an.declared_bond_types(tmp_path) is None                    # older jobs: the dump's types are used


def test_an_empty_tg_density_file_says_the_scan_wrote_nothing(tmp_path):
    p = tmp_path / "tg_density.dat"
    p.write_text("# step temp density\n")
    with pytest.raises(ValueError, match="no density samples: the scan stopped before its first sample"):
        an.tg_points(p, [600.0, 580.0], 10.0)
