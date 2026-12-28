"""DPD blends (ADR-0054 §4): mapping, the a_ij matrix, the build and the coexistence χ."""
from __future__ import annotations

import json
import math

import numpy as np
import pytest

from molforge.core.cg import dpd


def test_mapping_to_real_units():
    # a bead of 100 cm³/mol at ρ = 3: r_c³ = 3 × 166.05 Å³
    assert dpd.length_scale_A(100.0) == pytest.approx((3 * 100 / 6.02214076e23 * 1e24) ** (1 / 3))
    assert dpd.chi_per_bead(0.1, 100.0, 300.0) == pytest.approx(0.3)
    assert dpd.chain_beads(100_000.0, 1.0, 100.0) == 1000


def test_a_matrix_follows_chi():
    b = dpd.Blend([dpd.Component("A", 10, 0.5), dpd.Component("B", 10, 0.5)], chi={"B-A": 0.572}, slope=0.286)
    assert b.a(0, 0) == pytest.approx(25.0) and b.a(0, 1) == pytest.approx(27.0)


def test_build_counts_fractions_and_bonds(tmp_path):
    b = dpd.Blend([dpd.Component("A", 10, 0.25), dpd.Component("B", 5, 0.75)], box=(10.0, 10.0, 10.0))
    rec = dpd.build(tmp_path, b)
    assert rec["beads"] == pytest.approx(3000, abs=10)
    lines = (tmp_path / "dpd.data").read_text().splitlines()
    nb = int(next(ln for ln in lines if ln.endswith(" bonds")).split()[0])
    assert nb == 75 * 9 + 450 * 4
    with pytest.raises(dpd.DPDError):
        dpd.build(tmp_path, dpd.Blend([dpd.Component("A", 1, 0.6), dpd.Component("B", 1, 0.6)]))


def test_slab_profile_recovers_flory_huggins_chi(tmp_path):
    """Two slabs of a symmetric monomer mixture with 10 % of the other type inside each."""
    rng = np.random.default_rng(0)
    L = np.array([20.0, 5.0, 5.0])
    n = 3000
    x = rng.random((n, 3)) * L
    t = np.where(x[:, 0] < 10, 1, 2)
    flip = rng.random(n) < 0.1
    t[flip] = 3 - t[flip]
    rows = "\n".join(f"{i + 1} 1 {t[i]} {x[i, 0]} {x[i, 1]} {x[i, 2]}" for i in range(n))
    head = f"ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n{n}\nITEM: BOX BOUNDS pp pp pp\n0 20\n0 5\n0 5\nITEM: ATOMS id mol type xu yu zu\n"
    (tmp_path / "dpd.dump").write_text(head + rows + "\n")
    r = dpd.slab_profile(tmp_path, start=0.0)
    assert r["phi_minority"] == pytest.approx(0.1, abs=0.02)
    assert r["chi_from_coexistence"] == pytest.approx(math.log(9) / 0.8, rel=0.1)
    json.dumps(r)


def test_bonded_runs_get_a_wide_ghost_cutoff_and_hot_runs_are_refused(tmp_path):
    """A bonded DPD run on one processor once heated to T* ~2.5 (bonds to a far image past the ghost cutoff)."""
    dpd.build(tmp_path, dpd.Blend([dpd.Component("A", 10, 0.5), dpd.Component("B", 10, 0.5)], box=(6.0, 6.0, 6.0)))
    dpd.write_input(tmp_path, 1000, 100)
    assert f"comm_modify vel yes cutoff {dpd.COMM_CUTOFF}" in (tmp_path / "in.dpd").read_text()
    mono = tmp_path / "mono"
    dpd.build(mono, dpd.Blend([dpd.Component("A", 1, 0.5), dpd.Component("B", 1, 0.5)], box=(6.0, 6.0, 6.0)))
    dpd.write_input(mono, 1000, 100)
    assert "comm_modify vel yes\n" in (mono / "in.dpd").read_text()

    def log(temps):
        rows = "\n".join(f"{1000 * i} {t} 20.0 6.0" for i, t in enumerate(temps))
        return f"run 0\n   Step          Temp          Press          PotEng\n{rows}\nLoop time of 1.0\n"
    (tmp_path / "log.lammps").write_text(log([1.0, 2.6, 2.5, 2.7, 2.6]))
    with pytest.raises(dpd.DPDError, match="mean T"):
        dpd.check_temperature(tmp_path)
    (tmp_path / "log.lammps").write_text(log([1.3, 1.02, 0.99, 1.03, 1.01]))
    assert dpd.check_temperature(tmp_path)["T_mean"] == pytest.approx(1.01, abs=0.02)


def test_rpa_limits_and_spinodal():
    """Debye limits, ideal mixing at q → 0 (φ(1−φ)N for a symmetric blend), and the RPA diverging at χ_s."""
    assert dpd.debye(0.0) == pytest.approx(1.0)
    assert dpd.debye(1e4) == pytest.approx(2e-4, rel=1e-3)
    assert dpd.rpa(1e-6, 0.5, 100, 100, 10.0, 10.0, 0.0) == pytest.approx(25.0, rel=1e-4)
    chi_s = dpd.spinodal_chi(0.5, 100, 100)
    assert chi_s == pytest.approx(0.02)
    assert dpd.rpa(1e-6, 0.5, 100, 100, 10.0, 10.0, 0.9 * chi_s) == pytest.approx(250.0, rel=1e-3)
    assert np.isnan(dpd.rpa(1e-6, 0.5, 100, 100, 10.0, 10.0, 1.1 * chi_s))


def test_blend_report_on_a_written_run(tmp_path):
    """Two straight chain kinds in a dump: Rg per component, shells with no wave vector left out, χ_fit returned."""
    b = dpd.Blend([dpd.Component("A", 4, 0.5), dpd.Component("B", 4, 0.5)], chi={"A-B": 0.05}, box=(4.0, 4.0, 4.0))
    rec = dpd.build(tmp_path, b)
    assert rec["counts"] == [96, 96]
    rng = np.random.default_rng(1)
    rows = []
    for c in range(48):                                    # straight chains, bond 0.5 along x: Rg² = 1.25 × 0.25
        start = rng.random(3) * 4
        for k in range(4):
            i = 4 * c + k
            p = start + [0.5 * k, 0, 0]
            rows.append(f"{i + 1} {c + 1} {1 if i < 96 else 2} {p[0]} {p[1]} {p[2]}")
    head = "ITEM: TIMESTEP\n{}\nITEM: NUMBER OF ATOMS\n192\nITEM: BOX BOUNDS pp pp pp\n0 4\n0 4\n0 4\nITEM: ATOMS id mol type xu yu zu\n"
    (tmp_path / "dpd.dump").write_text("".join(head.format(ts) + "\n".join(rows) + "\n" for ts in (0, 100)))
    (tmp_path / "log.lammps").write_text("   Step          Temp          Press          PotEng\n0 1.0 20 6\n100 1.0 20 6\n")
    r = dpd.blend_report(tmp_path, start=0.0)
    assert r["rg_rc"] == pytest.approx([math.sqrt(0.3125)] * 2, rel=1e-6)
    assert all(m > 0 for m in r["modes"]) and r["q"][0] == pytest.approx(2 * math.pi / 4, rel=0.05)
    assert len(r["chi_fit"]) == len(r["S"]) and (tmp_path / "result.json").exists()


def test_cg_dpd_command_builds_inputs(tmp_path):
    from typer.testing import CliRunner

    from molforge.cli import app
    out = tmp_path / "blend"
    res = CliRunner().invoke(app, ["cg-dpd", str(out), "--chi", "0.02", "--v-ref", "100", "--v-bead", "50",
                                   "--names", "NR,PS", "--beads", "20,40", "--box", "6", "--no-run"])
    assert res.exit_code == 0, res.output
    rec = json.loads((out / "dpd.json").read_text())
    assert rec["blend"]["chi"]["NR-PS"] == pytest.approx(0.01)
    assert [c["beads"] for c in rec["blend"]["components"]] == [20, 40]
    assert "spinodal" in res.output and (out / "in.dpd").exists()
    bad = CliRunner().invoke(app, ["cg-dpd", str(tmp_path / "x"), "--chi", "0.02", "--v-ref", "100", "--phi", "1.2",
                                   "--no-run"])
    assert bad.exit_code == 2 and "phi" in bad.output


def _walk_dump(path, n_chains=400, beads=4, frames=21, every=50, D=0.01, dt=0.04, L=12.0, seed=3):
    """Rigid chains whose centres take Gaussian steps of variance 2 D Δτ per axis between frames."""
    rng = np.random.default_rng(seed)
    start = rng.random((n_chains, 3)) * L
    shape = np.array([[0.5 * k, 0, 0] for k in range(beads)])
    head = ("ITEM: TIMESTEP\n{}\nITEM: NUMBER OF ATOMS\n{}\nITEM: BOX BOUNDS pp pp pp\n0 {L}\n0 {L}\n0 {L}\n"
            "ITEM: ATOMS id mol type xu yu zu\n")
    com = start.copy()
    out = []
    for f in range(frames):
        rows = []
        for c in range(n_chains):
            for k in range(beads):
                i = beads * c + k
                p = com[c] + shape[k]
                rows.append(f"{i + 1} {c + 1} {1 if c < n_chains // 2 else 2} {p[0]} {p[1]} {p[2]}")
        out.append(head.format(f * every, n_chains * beads, L=L) + "\n".join(rows) + "\n")
        com = com + rng.normal(0, math.sqrt(2 * D * every * dt), com.shape)
    path.write_text("".join(out))


def test_chain_diffusion_recovers_the_walk_and_growth_has_a_row_per_frame(tmp_path):
    """Chains whose centres random-walk with D = 0.01: D comes back within 15 %, Rg²/D from the chains' own Rg, and
    growth gives one row per frame with S on two shells and the composition spread."""
    b = dpd.Blend([dpd.Component("A", 4, 0.5), dpd.Component("B", 4, 0.5)], chi={"A-B": 0.0}, box=(12.0,) * 3)
    dpd.build(tmp_path, b)
    rec = json.loads((tmp_path / "dpd.json").read_text())
    rec["counts"] = [800, 800]
    (tmp_path / "dpd.json").write_text(json.dumps(rec))
    _walk_dump(tmp_path / "dpd.dump")
    d = dpd.chain_diffusion(tmp_path)
    assert d["D_rc2_per_tau"] == pytest.approx(0.01, rel=0.15)
    assert d["rg2_rc2"] == pytest.approx(0.3125, rel=1e-6)
    assert d["tau_diffusion"] == pytest.approx(d["rg2_rc2"] / d["D_rc2_per_tau"])
    assert d["run_tau"] == pytest.approx(20 * 50 * 0.04)
    g = dpd.growth(tmp_path, grid=12, cells=4)
    assert len(g) == 21 and len(g[0]["S_low"]) == 2 and 0 <= g[0]["cell_sd"] < 0.5


def test_chain_diffusion_refuses_uneven_frames(tmp_path):
    b = dpd.Blend([dpd.Component("A", 4, 0.5), dpd.Component("B", 4, 0.5)], chi={"A-B": 0.0}, box=(12.0,) * 3)
    dpd.build(tmp_path, b)
    rec = json.loads((tmp_path / "dpd.json").read_text())
    rec["counts"] = [80, 80]
    (tmp_path / "dpd.json").write_text(json.dumps(rec))
    _walk_dump(tmp_path / "dpd.dump", n_chains=40, frames=4)
    txt = (tmp_path / "dpd.dump").read_text().split("ITEM: TIMESTEP\n")
    frames = ["ITEM: TIMESTEP\n" + f for f in txt if f]
    frames.insert(1, frames[0])                          # a frame written twice, as a restart can
    (tmp_path / "dpd.dump").write_text("".join(frames))
    with pytest.raises(dpd.DPDError, match="evenly spaced"):
        dpd.chain_diffusion(tmp_path)
