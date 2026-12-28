"""Transport in liquids (ADR-0033; user 2026-12-03): self-diffusion and shear viscosity."""
from __future__ import annotations

import math

import numpy as np
import pytest

from molforge.core import properties as props
from molforge.core import transport_refs
from molforge.core.properties import transport as tr
from molforge.core.protocol.properties import SelfDiffusion, Viscosity
from molforge.core.protocol.script import Protocol, Settings

ST = Settings(styles=["units           real", "atom_style      full", "pair_style      lj/cut 8.0"])


def test_the_msd_over_every_origin_matches_the_direct_sum():
    rng = np.random.default_rng(3)
    r = np.cumsum(rng.normal(size=(60, 7, 3)), axis=0)
    direct = [np.mean([np.sum((r[i + m] - r[i]) ** 2, axis=1).mean() for i in range(60 - m)]) for m in range(60)]
    assert np.allclose(tr.msd_fft(r), direct)


def test_a_random_walk_gives_its_diffusion_coefficient_and_a_diffusive_range():
    rng = np.random.default_rng(1)
    D_A2_ps = 0.25                                                    # Å²/ps: 2.5e-9 m²/s
    t = np.arange(2000) * 0.1
    r = np.cumsum(rng.normal(scale=math.sqrt(2 * D_A2_ps * 0.1), size=(2000, 300, 3)), axis=0)
    msd = tr.msd_fft(r)
    lo, hi, ok = tr.diffusive_range(t, msd, 0.1, 0.5)
    assert ok and t[hi] == pytest.approx(99.9, abs=0.2)
    assert tr.slope_D(t, msd, lo, hi) == pytest.approx(2.5, rel=0.05)
    ballistic = (t ** 2)[:, None] * np.ones(3)                        # never diffusive: said so
    assert not tr.diffusive_range(t, ballistic[:, 0], 0.1, 0.5)[2]


def test_the_yeh_hummer_correction():
    """ξ k_B T / (6π η L): water-like η 0.89 mPa·s, L 30 Å, 298.15 K -> 0.232 × 1e-9 m²/s."""
    assert tr.yeh_hummer(298.15, 0.89, 30.0) == pytest.approx(2.837297 * 1.380649e-23 * 298.15 / (
        6 * math.pi * 0.89e-3 * 30e-10) * 1e9)
    assert tr.yeh_hummer(298.15, 0.89, 30.0) == pytest.approx(0.2324, abs=1e-3)


def test_the_time_decomposition_fit_recovers_the_plateau_of_noisy_replicas():
    t = np.arange(0, 100.0001, 0.05)
    true = tr._double_exp(t, 2.0, 0.7, 0.1, 1.5)                       # η∞ = 2·0.7·0.1 + 2·0.3·1.5 = 1.04
    rng = np.random.default_rng(7)
    E = np.array([true + 0.02 * np.sqrt(t) * np.cumsum(rng.normal(size=len(t))) / np.sqrt(np.arange(1, len(t) + 1))
                  for _ in range(30)])
    fit = tr.tdm_fit(t, E, 0.4)
    assert fit["eta"] == pytest.approx(1.04, rel=0.05) and fit["b"] > 0


def test_com_files_are_read_frame_by_frame(tmp_path):
    p = tmp_path / "com.dat"
    p.write_text("# Time-averaged data for fix x\n# TimeStep Number-of-rows\n# Row c_com[1] c_com[2] c_com[3]\n"
                 "0 2\n1 0.0 0.0 0.0\n2 1.0 2.0 3.0\n1000 2\n1 0.5 0.0 0.0\n2 1.0 2.5 3.0\n2000 1\n")
    steps, r = tr.read_com(p)
    assert steps.tolist() == [0, 1000] and r.shape == (2, 2, 3) and r[1, 1, 1] == 2.5


def test_the_protocols_settle_then_produce_at_fixed_volume_and_refuse_networks():
    (j,) = SelfDiffusion().jobs(ST)
    text = j.script()
    assert "com/chunk" in text and "shear.dat" not in text and "change_box      all x scale" in text
    assert Protocol.from_script(text).to_script() == text
    (v,) = Viscosity().jobs(ST)
    assert "shear.dat" in v.script() and "com.dat" not in v.script()
    assert Viscosity.default_replicas == 30 and SelfDiffusion.default_replicas == 3
    with pytest.raises(KeyError, match="network"):
        SelfDiffusion().jobs(ST, {"network": True})


def test_collected_references_are_used_only_once_checked(tmp_path, monkeypatch):
    from molforge.core.project import Project
    from molforge.core.protocol import references
    monkeypatch.setitem(transport_refs.REFS, "ethanol", {"eta": [{"value": 1.07, "u": 0.01, "T": 298.15,
                                                                   "source": "a paper", "read_at": "x",
                                                                   "checked": False}]})
    assert transport_refs.reference("ethanol", "eta") is None and transport_refs.unchecked("ethanol")
    proj = Project.create(tmp_path / "p", "p")
    references.set(proj, "viscosity", {"eta_mPa_s": 1.1, "T_K": 298.15, "source": "the user's"})
    assert transport_refs.reference("ethanol", "eta", proj)["source"] == "the user's"
    transport_refs.REFS["ethanol"]["eta"][0]["checked"] = True
    assert transport_refs.reference("ethanol", "eta", proj)["source"] == "a paper"


def test_a_diffusion_group_is_corrected_only_with_a_known_viscosity():
    res = [{"T": 298.15, "L_A": 30.0, "liquid": "", "species": {"C2H6O": {"D": d, "D_se": 0.05, "molecules": 500,
                                                                          "fit_ps": [10, 1000], "diffusive": True}}}
           for d in (1.0, 1.1, 0.9)]
    m = props.module("self_diffusion")
    g = m.summary(None, res)
    assert "D_inf" not in g["species"]["C2H6O"] and any(c["outcome"] == "not corrected" for c in g["checks"])
    with pytest.raises(ValueError, match="source"):
        m.summary(None, res, {"eta_mPa_s": 1.07})
    g = m.summary(None, res, {"eta_mPa_s": 1.07, "eta_source": "a measurement"})
    assert g["species"]["C2H6O"]["D_inf"][0] == pytest.approx(1.0 + tr.yeh_hummer(298.15, 1.07, 30.0))


@pytest.mark.slow
@pytest.mark.lammps
def test_both_protocols_run_in_lammps_and_are_analysed(tmp_path):
    """30 methanol molecules (Gasteiger), lengths shrunk: the files are written and read, the groups summarise."""
    from molforge.core import benchmark as bm
    from molforge.core import workflow as wf
    from molforge.core.build.packmol import PackSpec, pack
    from molforge.core.build.rdkit_bridge import from_smiles
    from molforge.core.engine import lammps as engine
    from molforge.core.ff.lammps_params import write_params
    from molforge.core.io.lammps_data import write_data
    mol = from_smiles("CO", "methanol")
    wf.parametrize(mol, "gasteiger", workdir=tmp_path / "ff")
    box = pack([PackSpec(mol, 30)], density_g_cm3=0.7, seed=5, name="meoh", workdir=tmp_path / "pack").system
    short = {"nvt_ps": 2.0, "min_ns": 0.004, "max_ns": 0.008, "block_ps": 2.0, "tol": 0.5, "vol_ps": 4.0,
             "prod_ns": 0.01}
    for pid, proto, extra, an in (("self_diffusion", SelfDiffusion(), {"com_ps": 0.1}, None),
                                  ("viscosity", Viscosity(), {}, {"t_max_ps": 4.0, "gk_cut_ps": 2.0})):
        res = []
        for k in range(2):
            run = tmp_path / pid / f"r{k}"
            run.mkdir(parents=True)
            write_data(box, run / "data.liquid", "full")
            write_params(box, run / "ff.params")
            st = Settings(styles=bm._styles(box), data_file="data.liquid", params_file="ff.params")
            given = {**short, **extra, "seed": 100 + k}
            (job,) = proto.jobs(st, **given)
            (run / "in.protocol").write_text(job.script(), encoding="utf-8", newline="\n")
            r = engine.run(run, "in.protocol", accel="cpu", threads=2)
            assert r.returncode == 0 and not r.errors, r.errors[:3]
            res.append(props.module(pid).analyse(run, {"id": pid, "job": "transport", "replica": k + 1,
                                                       "settings": proto.values(**given)}, an))
        g = props.module(pid).summary(None, res, an)
        if pid == "self_diffusion":
            assert list(res[0]["species"]) == ["CH4O"] and res[0]["species"]["CH4O"]["molecules"] == 30
            assert res[0]["L_A"] > 10 and g["species"]["CH4O"]["D"][0] > 0
        else:
            assert res[0]["samples"] == 5001 and res[0]["volume_A3"] > 0 and np.isfinite(g["eta_gk_mPa_s"][0])
        assert props.module(pid).report(g)


def test_every_collected_reference_names_its_source_and_waits_for_the_check():
    """ADR-0033 ⚑ e: each collected D and η carries its source, where it was read and its temperature; none is checked
    by MolForge itself."""
    for liquid, qs in transport_refs.REFS.items():
        for q, entries in qs.items():
            assert q in ("D", "eta") and entries, liquid
            for e in entries:
                assert e["source"] and e["read_at"] and 290 < e["T"] < 305 and e["value"] > 0, (liquid, q)
                assert e["checked"] is False, (liquid, q)
    assert {k for k, qs in transport_refs.REFS.items() if "D" in qs} == {"methanol", "ethanol", "acetone",
                                                                         "ethyl_acetate"}
