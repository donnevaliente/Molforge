"""The feasibility check (ADR-0028 §4): the verdict thresholds, the two parts of the SE, the noise registry and its
box-size scaling, the export guard and its recorded confirmation, the noise pilot here, and the validation on the
2026-11-24 step-strain jobs (docs/phase3b.md §19; from the local .demo project, which is not in git: skipped
without it): the check must call that test not resolvable from its inputs."""
from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

from molforge.core import properties as props
from molforge.core.properties import feasibility as fz

DEMO = Path(__file__).parent.parent / ".demo" / "vitrimer"


def test_the_verdict_follows_the_users_thresholds():
    def v(signal, se_th=1.0, n=1):
        return fz.verdict("q", "MPa", signal, "test", se_th, None, n, 1000)
    assert v(4.0)["level"] == "ok" and v(4.0)["outcome"] == "resolvable"
    assert v(3.0)["level"] == "warning" and v(3.0)["outcome"] == "marginal"
    assert v(2.0)["level"] == "warning"
    low = v(1.0)
    assert low["level"] == "confirm" and low["outcome"] == "not resolvable" and low["to_resolve"]["factor"] == 16.0
    nothing = fz.verdict("q", "MPa", None, "", None, None, 3, 1000)
    assert nothing["outcome"] == "SE unknown" and nothing["se"] is None and "not known yet" in nothing["text"]
    unknown = v(None)
    assert unknown["level"] == "info" and unknown["smallest_resolvable"] == 2.0 and "lower bound" in unknown["text"]
    # SE² = (SE_th² + s_rep²) / n
    both = fz.verdict("q", "MPa", 1.0, "", 3.0, {"s_rep": 4.0, "from": "x", "scaling": "y"}, 4, 1000)
    assert both["se"] == pytest.approx(2.5) and not both["lower_bound"]


def test_noise_from_a_series_gives_the_se_of_its_mean():
    rng = np.random.default_rng(3)
    x = np.convolve(rng.normal(0, 1, 200_000), np.ones(20) / np.sqrt(20), mode="same")   # τ about 10 samples
    t = np.arange(len(x)) * 0.01                                                        # ps
    n = fz.series_noise(t, x, "x", "", 1000, 300.0, "test")
    assert n.sd == pytest.approx(1.0, rel=0.05) and 0.05 < n.tau_ps < 0.2
    blocks = x[: len(x) // 100 * 100].reshape(100, -1).mean(axis=1)                   # 20 ps windows
    assert n.se(20.0) == pytest.approx(blocks.std(ddof=1), rel=0.3)
    assert n.se(20.0, atoms=4000) == pytest.approx(n.se(20.0) / 2)                     # s ∝ N^(-1/2)


def test_the_registry_scales_with_the_box_and_measures_its_exponent():
    ref = {"s_rep": 6.0, "atoms": 4000, "unit": "MPa", "source": "the reference case"}
    a = fz.replica_scatter("step_strain", "two_strain_difference", 16000, ref)
    assert a["s_rep"] == pytest.approx(3.0) and a["groups"] == 0 and "reference case" in a["from"]
    assert a["scaling"].startswith("assumed: the scatter between replicas")
    fz.record_scatter("step_strain", "two_strain_difference", fz.scatter_entry([1.0, 9.0, 5.0], [1.0] * 3, 4000,
                                                                               "G1", "p"))
    one = fz.replica_scatter("step_strain", "two_strain_difference", 4000, ref)
    assert one["groups"] == 1 and one["s_rep"] == pytest.approx(math.sqrt(16 - 1)) and not one["measured_exponent"]
    fz.record_scatter("step_strain", "two_strain_difference", fz.scatter_entry([3.0, 5.0, 4.0], [0.0] * 3, 64000,
                                                                               "G2", "p"))
    two = fz.replica_scatter("step_strain", "two_strain_difference", 64000, ref)
    assert two["measured_exponent"] and two["exponent"] == pytest.approx(math.log(1 / math.sqrt(15)) / math.log(16))
    assert "measured exponent" in two["scaling"] and "assumed -0.5" in two["scaling"].replace("−", "-")
    reg = json.loads(fz.registry_file().read_text(encoding="utf-8"))
    assert [e["group"] for e in reg["step_strain"]["two_strain_difference"]] == ["G1", "G2"]


def test_a_rerun_replaces_the_projects_earlier_group_at_that_size():
    """2026-12-07: the epoxy κ check took the ethanol run set aside (ΔT 100 K, block error 0.0033 W/(m·K)) over its
    rerun (0.0295) because both had 4500 atoms and the older came first, and predicted an SE of 0.003 for a
    quantity measured at ±0.014. The new group's values are its import's; the old one's are close to its own."""
    old = fz.scatter_entry([0.2091, 0.2111, 0.2131], [0.0049, 0.0011, 0.0035], 4500, "G20261205-222551-06a5",
                           "ethanol_transport", 298.15, "W/(m·K)", 2000.0)
    new = fz.scatter_entry([0.2114, 0.2158, 0.2550], [0.0050, 0.0420, 0.0288], 4500, "G20261206-231821-9d1f",
                           "ethanol_transport", 298.15, "W/(m·K)", 2000.0)
    fz.record_scatter("thermal_conductivity", "kappa", old)
    fz.record_scatter("thermal_conductivity", "kappa", new)
    sc = fz.replica_scatter("thermal_conductivity", "kappa", 1520)
    assert sc["entry"]["group"] == "G20261206-231821-9d1f" and sc["groups"] == 1
    assert "not used: G20261205-222551-06a5 (replaced by the newer G20261206-231821-9d1f" in sc["from"]
    th = fz.measured_thermal(sc, 1520, 2000.0)
    assert th == pytest.approx(new["thermal_se_per_replica"] * math.sqrt(4500 / 1520))
    v = fz.verdict("κ", "W/(m·K)", None, "", th, sc, 3, 1520)
    assert v["se"] > 0.02                                   # was 0.0033 from the set-aside run
    # recorded the other way round (a re-import of the old group appends it last): still the newer group
    fz.record_scatter("thermal_conductivity", "kappa", old)
    assert fz.replica_scatter("thermal_conductivity", "kappa", 1520)["entry"]["group"] == "G20261206-231821-9d1f"


def test_other_projects_groups_at_one_size_are_pooled():
    a = fz.scatter_entry([1.0, 3.0, 5.0], [1.0] * 3, 4000, "G20261201-000000-aaaa", "p1", unit="MPa",
                         window_ps=1000.0)                   # s_obs 2, s_rep √3
    b = fz.scatter_entry([2.0, 2.0, 2.0, 2.0, 2.0], [2.0] * 5, 4000, "G20261202-000000-bbbb", "p2", unit="MPa",
                         window_ps=4000.0)                   # s_rep 0; thermal 2 over 4 ns = 4 over 1 ns
    far = fz.scatter_entry([1.0, 9.0], [0.0] * 2, 64000, "G20261203-000000-cccc", "p3", unit="MPa")
    for e in (a, b, far):
        fz.record_scatter("tensile", "E", e)
    sc = fz.replica_scatter("tensile", "E", 4000)
    e = sc["entry"]
    assert e["pooled"] == 2 and e["replicas"] == 8 and "groups G20261201-000000-aaaa, G20261202-000000-bbbb pooled" \
        in sc["from"]
    assert e["s_rep"] == pytest.approx(math.sqrt((2 * 3 + 4 * 0) / 6))       # weighted by replicas − 1
    assert e["thermal_se_per_replica"] == pytest.approx(math.sqrt((2 * 1 + 4 * 16) / 6))
    assert e["window_ps"] == 1000.0


def test_a_group_without_thermal_errors_reaches_the_registry():
    """An IFSS is a peak, with no block error per network (thermal_se None). Until 2026-12-03 that raised inside
    scatter_entry, the import swallowed it, and no IFSS group reached the registry. All of s_obs counts instead."""
    e = fz.scatter_entry([231.9, 244.2, 252.7], [None, None, None], 5224, "G3", "ifss", 300.0, "MPa")
    assert e["thermal_se_per_replica"] == 0.0 and e["s_rep"] == pytest.approx(e["s_obs"])
    assert e["s_obs"] == pytest.approx(10.46, abs=0.01)
    mixed = fz.scatter_entry([1.0, 9.0, 5.0], [1.0, None, float("nan")], 4000, "G4", "p")
    assert mixed["thermal_se_per_replica"] == 1.0                        # only the known ones are averaged


def test_a_peak_groups_scatter_counts_the_thermal_part_once():
    """2026-12-03 IFSS re-check: the registry's s_rep of a peak group (no block errors) already holds the thermal
    part; adding the pilot's 7.43 MPa on top predicted SE 7.42 MPa for 3 networks against 6.06 measured."""
    e = fz.scatter_entry([231.9, 244.2, 252.7], [None, None, None], 5224, "G3", "ifss", 300.0, "MPa")
    assert e["thermal_included"] and fz.thermal_included(e)
    assert fz.thermal_included({k: v for k, v in e.items() if k != "thermal_included"})      # recorded before
    assert not fz.thermal_included({"s_rep": 1.0, "atoms": 10, "source": "a paper"})          # a reference case
    sc = {"s_rep": e["s_rep"], "from": "noise registry", "scaling": "", "entry": e}
    v = fz.verdict("IFSS", "MPa", None, "", 7.43, sc, 3, 5224)
    assert v["s_rep"] == pytest.approx(math.sqrt(e["s_rep"] ** 2 - 7.43 ** 2))
    assert v["se"] == pytest.approx(e["s_obs"] / math.sqrt(3), rel=1e-9)     # the measured SE of the group itself
    assert v["se"] == pytest.approx(6.04, abs=0.03) and "taken out" in v["text"]
    known = fz.scatter_entry([1.0, 9.0, 5.0], [1.0, 1.0, 1.0], 4000, "G4", "p")
    assert not known["thermal_included"]
    v2 = fz.verdict("p", "", None, "", 1.0, {"s_rep": known["s_rep"], "from": "", "scaling": "", "entry": known}, 3,
                    4000)
    assert v2["s_rep"] == known["s_rep"]                                  # already net of its thermal part


def test_replicas_that_agree_within_their_block_errors_still_give_an_se():
    """2026-12-06, the ethanol κ re-export: three replicas agreed within their block errors (s_rep 0) and the group
    had no averaging window, so the check printed "SE 0". The window is recorded and the measured block error used."""
    assert fz.production_window_ps({"prod_ns": 2.0}) == 2000.0 and fz.production_window_ps({}) is None
    assert fz.mean_window([{"window_ps": 2000.0}, {"window_ps": 2000.0}]) == 2000.0
    assert fz.mean_window([{"window_ps": 2000.0}, {}]) is None
    e = fz.scatter_entry([0.2116, 0.2144, 0.2142], [0.0033] * 3, 4500, "G5", "p", 298.15, "W/(m·K)", 2000.0)
    assert e["s_rep"] == 0.0
    sc = {"s_rep": 0.0, "from": "noise registry", "scaling": "", "entry": e}
    th, basis = fz.thermal_part(None, sc, 4500, fz.production_window_ps({"prod_ns": 2.0}))
    assert th == pytest.approx(0.0033) and "measured on real runs" in basis
    v = fz.verdict("κ", "W/(m·K)", None, "", th, sc, 3, 4500)
    assert v["se"] == pytest.approx(0.0033 / math.sqrt(3))
    assert fz.thermal_part(None, sc, 4500, None)[0] is None                 # no window: not measured, never 0
    for mod, q in (("thermal_conductivity", "kappa"), ("dielectric_constant", "epsilon"), ("surface_tension", "gamma")):
        m = props.module(mod)
        assert "window_ps" in m.scatter_quantities({"scatter": {q: {"values": [1, 2], "window_ps": 1.0}}})[q]


def test_a_rubber_modulus_is_the_phantom_networks_with_the_affine_beside_it():
    G = fz.rubber_modulus({"strands": 30, "junctions": 18, "volume_A3": 46560.0}, 600.0)
    assert G["phantom_MPa"] == pytest.approx(12 * fz.K_B * 600 / 46560e-30 / 1e6)
    assert G["affine_MPa"] == pytest.approx(G["phantom_MPa"] * 30 / 12)
    assert "lower bound, used here" in G["basis"]


def test_an_unresolvable_export_needs_the_users_confirmation_and_it_is_recorded(monkeypatch):
    from molforge.core.protocol import export as ex
    feas = {"level": "confirm", "text": "two-strain difference: not resolvable", "pilot": "measured", "atoms": 4032,
            "replicas": 3, "quantities": [{"quantity": "two-strain difference", "outcome": "not resolvable",
                                           "ratio": 0.15, "unit": "MPa"}]}
    err = ex.Unresolvable(feas)
    assert "not resolvable" in str(err) and "Confirm to export anyway" in str(err) and err.feasibility is feas
    assert "CONFIRMED" in fz.record_line(feas, True) and "Not confirmed" in fz.record_line(feas, False)
    rec = fz.summary_of(feas, True)
    assert rec["confirmed_unresolvable"] and rec["quantities"][0]["ratio"] == 0.15


# --------------------------------------------------------------------------- the noise pilot, here
@pytest.mark.lammps
@pytest.mark.packmol
@pytest.mark.slow
def test_the_noise_pilot_runs_here_and_is_recorded_for_its_system(tmp_path):
    """30 methanol molecules (Gasteiger), 2 ps NVT: every quantity's s and τ, recorded for the system's data file,
    temperature and ensemble; the check then reads it."""
    from molforge.core import benchmark as bm
    from molforge.core import workflow as wf
    from molforge.core.build.packmol import PackSpec, pack
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.lammps_data import write_data
    from molforge.core.project import Project
    from molforge.core.protocol.script import Settings
    proj = Project.create(tmp_path / "p", git=False)
    mol = from_smiles("CO", "methanol")
    wf.parametrize(mol, "gasteiger", workdir=tmp_path / "ff")
    box = pack([PackSpec(mol, 30)], density_g_cm3=0.75, seed=5, name="meoh", workdir=tmp_path / "pack").system
    files = {"data.liquid": tmp_path / "data.liquid", "ff.params": tmp_path / "ff.params"}
    write_data(box, files["data.liquid"], "full")
    write_params(box, files["ff.params"])
    st = Settings(styles=bm._styles(box), data_file="data.liquid", params_file="ff.params")
    rec = fz.run_pilot_here(proj, st, files, 298.15, 1, run_ps=2.0, threads=2)
    assert set(rec["noise"]) == {"deviatoric_stress", "shear_stress", "density", "pe_per_atom", "normal_stress",
                                 "strain_x"}
    got = fz.noise_of(fz.stored_pilot(proj, files["data.liquid"], 298.15, 1))
    assert got["density"].sd > 0 and got["density"].atoms == 180 and got["density"].run_ps == pytest.approx(2.0, abs=0.02)
    m = props.module("liquid_validation")
    feas = fz.check(proj, m, {**m.protocol().values(), "liquid": "methanol"}, files["data.liquid"], 3)
    assert feas["pilot"].startswith("measured") and feas["quantities"][0]["se_thermal_per_replica"] > 0
    assert "of the reference 0.787" in feas["text"]


# --------------------------------------------------------------------------- validation: 2026-11-24 (§19)
@pytest.mark.skipif(not (DEMO / "results" / "20261123-142834-a85698" / "stress_off30.dat").exists(),
                    reason="needs the local vitrimer project's step-strain results")
def test_the_check_calls_the_2026_11_24_step_strain_test_not_resolvable():
    """From the inputs of those jobs (4,032 atoms, 3 networks, 10 ns holds at 600 K, strains 0.2/0.3/0.3), replica
    1's network and a 200 ps stored hold as the noise source: both comparisons not resolvable, with an SE dominated by
    the scatter between networks; and the reference case is the group's own scatter."""
    from molforge.core.project import Project
    p = Project.open(DEMO)
    g = next(x for x in p.groups() if x.get("property") == "step_strain")
    m = props.module("step_strain")
    rows = [j for j in p.group(g["id"])["jobs"] if j["status"] == "completed"]
    res = []
    for j in rows:
        rec = json.loads(j["provenance"])["protocol"]
        res.append(m.analyse(p.path(j["results_dir"]), rec) | {"replica": j["replica"]})
    s = m.summary(p, res)
    # the reference case is this group's scatter: s_rep = √(s_obs² − ⟨SE_th²⟩)
    for q, e in m.scatter_quantities(s).items():
        en = fz.scatter_entry(e["values"], e["thermal_se"], 4032, g["id"], "vitrimer", 600.0, "MPa", e["window_ps"])
        assert en["s_rep"] == pytest.approx(m.reference_scatter[q]["s_rep"], abs=0.01), q
        assert en["thermal_se_per_replica"] == pytest.approx(m.reference_scatter[q]["thermal_se_per_replica"], abs=0.01)
        assert en["window_ps"] == pytest.approx(m.reference_scatter[q]["window_ps"])
    j1 = next(j for j in rows if j["replica"] == 1 and "off" in j["name"])
    run = m.run_values(json.loads(j1["provenance"])["protocol"])
    f1 = p.path(j1["results_dir"])
    cure = json.loads((DEMO / "system" / "step_strain" / f"{g['id']}.json").read_text(encoding="utf-8"))
    net = next(x["network"] for x in cure["jobs"] if x["job"] == j1["id"])
    st = fz.network_structure(f1 / "eqT.data", p.path("results", net, "data.in"))
    assert (st["strands"], st["junctions"]) == (30, 18)
    noise = {"deviatoric_stress": fz.stress_series_noise([f1 / "stress_base.dat"], 4032, 600.0)}
    two, onoff = m.feasibility(p, run, 3, 4032, noise, st, cost_su=716.0)
    assert two["signal"] == pytest.approx(0.671, abs=0.005)                  # phantom G 2.14 MPa x 0.314
    assert two["se"] == pytest.approx(4.36, abs=0.01) and onoff["se"] == pytest.approx(7.95, abs=0.01)   # as §19
    for q in (two, onoff):
        assert q["level"] == "confirm" and q["outcome"] == "not resolvable" and q["ratio"] < 0.3
        assert q["s_rep"] > q["se_thermal_per_replica"]                    # dominated by the network scatter
        assert "phantom network G = (ν − μ)kT" in q["text"] and "affine" in q["text"]
        assert "N_atoms^(−1/2)" in q["text"] and q["to_resolve"]["factor"] > 100
    assert "misses slower fluctuations" in two["thermal_basis"]           # the 200 ps series gives a third
    # before any group existed (no registry, no reference case): the thermal part alone, a lower bound, already
    # put the signal below 2 SE
    m.reference_scatter = {}
    lone = m.feasibility(p, run, 3, 4032, noise, st)[0]
    assert lone["lower_bound"] and lone["s_rep"] is None and lone["level"] == "confirm" and 1.0 < lone["ratio"] < 2.0


def test_a_large_system_exports_its_noise_pilot_as_a_cluster_bundle(tmp_path, monkeypatch):
    """Above LOCAL_PILOT_MAX_ATOMS the export stops with NeedNoisePilot; Export Noise Pilot writes one small bundle
    that names its allocation and SUs, and its results, imported, are recorded for the system."""
    from molforge.core.project import Project
    from molforge.core.protocol import export as ex
    from molforge.core.protocol.properties import StepStrain
    from tests.test_bundle import _profile
    from tests.test_protocol_export import _inputs, _vitrimer
    proj = Project.create(tmp_path / "p", "x")
    st, ctx = _vitrimer()
    files = _inputs(tmp_path / "in", n=1)[0]
    monkeypatch.setattr(fz, "LOCAL_PILOT_MAX_ATOMS", 10)
    with pytest.raises(ex.NeedNoisePilot, match="Export Noise Pilot"):
        ex.feasibility_for(proj, StepStrain(), StepStrain().values(), st, files, 3)
    out = ex.export_noise_pilot(proj, StepStrain(), {}, st, files, _profile(), "hpc_test_2026", skip_smoke="test")
    assert out["account"] == "hpc_test_2026" and out["SU"] > 0 and out["cores"] == 8
    folder = Path(out["folder"])
    assert "noise_sample" in (folder / "in.protocol").read_text(encoding="utf-8")
    assert "hpc_test_2026" in (folder / "README.txt").read_text(encoding="utf-8")
    row = next(j for j in proj.jobs() if j["id"] == out["job"])
    rec = json.loads(row["provenance"])["protocol"]
    assert rec["id"] == "noise_pilot" and rec["for"] == "step_strain" and rec["settings"]["npt"] == 0
    # its results come back: a sampled series beside the data file it ran on
    back = tmp_path / "back"
    back.mkdir()
    (back / st.data_file).write_bytes(Path(files[st.data_file]).read_bytes())
    t = np.arange(2000) * 10
    rng = np.random.default_rng(1)
    cols = [t, 600 + rng.normal(0, 5, 2000), *[rng.normal(0, 300, 2000) for _ in range(7)],
            1.05 + rng.normal(0, 0.003, 2000), -5000 + rng.normal(0, 50, 2000), np.full(2000, 46000.0)]
    np.savetxt(back / "noise_pilot.dat", np.column_stack(cols))
    got = fz.import_pilot(proj, back, rec)
    assert got and fz.stored_pilot(proj, files[st.data_file], 600.0, 0)["noise"]["deviatoric_stress"]["sd"] > 0


def test_the_noise_pilot_gets_the_boxs_context(tmp_path, monkeypatch):
    """2026-12-02 (the chapter 13 interface example): the pilot was built with an empty context, so an interface
    box's pilot had no silica–matrix columns and its IFSS feasibility read "SE not known". A pilot stored without
    them is measured again."""
    from molforge.core.engine import lammps as engine
    from molforge.core.protocol import export as ex
    from molforge.core.protocol.properties import InterfacialShear
    from molforge.core.protocol.script import Settings
    from molforge.core.remote import speeds as sp
    st = Settings(styles=["units           real"], data_file="data.net", params_file="net.params")
    files = {"data.net": tmp_path / "data.net", "net.params": tmp_path / "net.params"}
    files["data.net"].write_text("LAMMPS data\n\n5224 atoms\n")
    files["net.params"].write_text("x")
    ctx = {"interface": {"slab_atoms": 2184, "area_A2": 1162.6}, "barostat": "z", "units": "real", "kspace": True}
    scripts = []

    def fake_run(d, name, **kw):
        scripts.append((Path(d) / name).read_text(encoding="utf-8"))
        raise RuntimeError("stop here")
    monkeypatch.setattr(engine, "run", fake_run)
    with pytest.raises(RuntimeError, match="stop here"):
        fz.run_pilot_here(_FakeProject(tmp_path), st, files, 300.0, 0, ctx=ctx)
    assert "group/group" in scripts[0] and "_fx_surf" in scripts[0]

    stale = {"noise": {"density": {}}, "data_file": "x"}
    calls = []
    monkeypatch.setattr(fz, "stored_pilot", lambda *a: stale)
    monkeypatch.setattr(fz, "run_pilot_here", lambda *a, **k: calls.append(k.get("ctx")))
    monkeypatch.setattr(fz, "check", lambda *a, **k: {"ok": True})
    monkeypatch.setattr(sp, "atoms_in_data", lambda d: 5224)
    ex.feasibility_for(_FakeProject(tmp_path), InterfacialShear(), InterfacialShear().values(), st, files, 1, ctx=ctx)
    assert calls == [ctx]
    calls.clear()
    ex.feasibility_for(_FakeProject(tmp_path), InterfacialShear(), InterfacialShear().values(), st, files, 1, ctx={})
    assert calls == []                                       # not an interface box: the stored pilot stands


class _FakeProject:
    def __init__(self, root):
        self.root = Path(root)

    def path(self, *parts):
        return self.root.joinpath(*parts)


@pytest.mark.amber
def test_a_long_noise_pilot_runs_in_pieces_and_samples_its_whole_length(tmp_path):
    """The pilot runs in pieces of at most 10 ps, so PPPM is set up again as a freshly packed box shrinks (UFF
    trimethyl borate stopped with "Out of range atoms" in one 100 ps run): 25 ps is three runs of 8333, 8333 and
    8334 steps, and the sampled series still covers the whole 25 ps."""
    from molforge.core import benchmark as bm
    from molforge.core import workflow as wf
    from molforge.core.build.packmol import PackSpec, pack
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.lammps_data import write_data
    from molforge.core.project import Project
    from molforge.core.protocol.script import Settings
    proj = Project.create(tmp_path / "p", git=False)
    mol = from_smiles("CO", "methanol")
    wf.parametrize(mol, "gasteiger", workdir=tmp_path / "ff")
    box = pack([PackSpec(mol, 30)], density_g_cm3=0.75, seed=5, name="meoh", workdir=tmp_path / "pack").system
    files = {"data.liquid": tmp_path / "data.liquid", "ff.params": tmp_path / "ff.params"}
    write_data(box, files["data.liquid"], "full")
    write_params(box, files["ff.params"])
    st = Settings(styles=bm._styles(box), data_file="data.liquid", params_file="ff.params")
    fz.run_pilot_here(proj, st, files, 298.15, 1, run_ps=25.0, threads=2)
    got = fz.noise_of(fz.stored_pilot(proj, files["data.liquid"], 298.15, 1))
    assert got["density"].run_ps == pytest.approx(25.0, abs=0.02)
    logs = list((proj.root).rglob("log.lammps"))
    text = max(logs, key=lambda f: f.stat().st_mtime).read_text(encoding="utf-8", errors="replace")
    runs = [int(x) for x in re.findall(r"^run\s+(\d+)", text, re.M)]
    assert runs[-3:] == [8333, 8333, 8334], runs
