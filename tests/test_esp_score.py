"""ADR-0046: scoring charge sets against a periodic DFT potential (core/dft/esp_score.py)."""
from pathlib import Path

import numpy as np
import pytest

from molforge.core.dft import esp_score as es


def _cell_tri():
    a, b, c, g = 7.8, 8.2, 10.4, np.radians(96.5)
    return np.array([[a, 0, 0], [b * np.cos(g), b * np.sin(g), 0], [0, 0, c]])


def test_split_does_not_change_the_potential():
    """The short/smooth split is a choice: two very different betas give the same potential up to a constant."""
    rng = np.random.default_rng(1)
    cell = _cell_tri()
    pos = rng.random((12, 3)) @ cell
    q = rng.normal(size=12)
    q -= q.mean()
    pts = rng.random((400, 3)) @ cell
    d = np.min(np.linalg.norm(pts[:, None] - pos[None], axis=2), axis=1)
    pts = pts[d > 1.2]
    v1 = es.potential(pts, cell, pos, q, beta=0.15, spacing=0.12)
    v2 = es.potential(pts, cell, pos, q, beta=0.6, spacing=0.12)
    diff = v1 - v2
    assert np.std(diff) < 2e-4 * np.std(v1)


def test_a_charge_in_a_large_box_is_coulomb():
    """Near one charge in a big cubic box the potential differences are Coulomb's, less the neutralising
    background's +2 pi r^2 / (3 V) (Poisson for a uniform -q / V). The next term is the lattice's O(r^4 / L^5):
    0.56 mV at 6 Å in a 40 Å box, 0.07 mV in a 60 Å one (the ratio is (60/40)^5)."""
    L = 60.0
    cell = np.eye(3) * L
    pos = np.array([[30.0, 30.0, 30.0]])
    r = np.array([2.0, 3.0, 4.0, 6.0])
    pts = pos + r[:, None] * np.array([1.0, 0.0, 0.0])
    v = es.potential(pts, cell, pos, np.array([1.0]))
    ref = es.COULOMB_EV_A * (1.0 / r + 2 * np.pi * r ** 2 / (3 * L ** 3))
    assert np.allclose(v - v[0], ref - ref[0], atol=1e-4)


def test_score_takes_the_best_offset():
    v_qm = np.array([1.0, -2.0, 0.5, 0.5])
    s = es.score(v_qm, v_qm - 0.3)
    assert s["rrms"] == pytest.approx(0.0, abs=1e-12) and s["offset_V"] == pytest.approx(0.3)
    s0 = es.score(v_qm, np.zeros(4))
    assert s0["rrms"] == pytest.approx(np.sqrt(np.sum((v_qm - v_qm.mean()) ** 2) / np.sum(v_qm ** 2)))


def test_uff_radii_as_cp2k_lists_them():
    assert [es.uff_radius(s) for s in ("H", "C", "O", "B", "Si")] == [1.443, 1.926, 1.750, 2.042, 2.148]


def _write_cube(path: Path, cell, shape, origin, numbers, positions, data):
    vox = np.asarray(cell) / np.array(shape)[:, None] / es.BOHR
    lines = ["cube", "test", f"{len(numbers)} {origin[0]:.6f} {origin[1]:.6f} {origin[2]:.6f}"]
    for n, v in zip(shape, vox):
        lines.append(f"{n} {v[0]:.10f} {v[1]:.10f} {v[2]:.10f}")
    for z, p in zip(numbers, np.asarray(positions) / es.BOHR):
        lines.append(f"{z} 0.0 {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}")
    flat = np.asarray(data).ravel()
    lines += [" ".join(f"{x:.8e}" for x in flat[i:i + 6]) for i in range(0, len(flat), 6)]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_cube_and_fit_points(tmp_path):
    """The cube reads back in Å, and the fit points follow the rule (outside every radius, even indices counted
    from -N/2) against a brute-force count."""
    cell = np.eye(3) * 9.0
    shape = (18, 18, 18)
    pos = np.array([[4.5, 4.5, 4.5], [1.0, 1.0, 8.5]])
    data = np.arange(np.prod(shape), dtype=float).reshape(shape)
    f = tmp_path / "v.cube"
    _write_cube(f, cell, shape, (0, 0, 0), [8, 1], pos, data)
    c = es.read_cube(f)
    assert np.allclose(c.positions, pos, atol=1e-6) and np.allclose(c.voxel, cell / 18, atol=1e-8)
    assert np.array_equal(c.data, data)
    idx = es.fit_points(c, cell, ["O", "H"], pos, cube_stride=1, resp_stride=2)
    ref = []
    rmin = [1.75, 1.443]
    for i in range(18):
        for j in range(18):
            for k in range(18):
                if any((x - 9) % 2 for x in (i, j, k)):
                    continue
                r = np.array([i, j, k]) * 0.5
                ok = True
                for a in range(2):
                    d = r - pos[a]
                    d -= 9.0 * np.round(d / 9.0)
                    ok &= np.linalg.norm(d) >= rmin[a]
                if ok:
                    ref.append(np.ravel_multi_index((i, j, k), shape))
    assert sorted(idx.tolist()) == sorted(ref)


def test_a_charges_input_writes_the_potential():
    from ase import Atoms

    from molforge.core.dft import cp2k
    a = Atoms("OH", positions=[[1, 1, 1], [1.9, 1, 1]], cell=np.eye(3) * 8.0, pbc=True)
    txt = cp2k.write_input(a, "charges", cp2k.Settings(resp={"equal": []}))
    assert "&V_HARTREE_CUBE" in txt and "STRIDE 1 1 1" in txt


def test_score_job_end_to_end(tmp_path):
    """A job folder whose 'DFT' potential is that of known charges: those charges score RRMS ~ 0, no charges ~ 1,
    and esp_scores.json is written."""
    import json
    cell = np.eye(3) * 8.0
    shape = (20, 20, 20)
    pos = np.array([[2.0, 2.0, 2.0], [2.95, 2.0, 2.0], [6.0, 5.5, 4.0]])
    q = np.array([-0.8, 0.45, 0.35])
    ijk = np.stack(np.meshgrid(*[np.arange(n) for n in shape], indexing="ij"), -1).reshape(-1, 3)
    pts = ijk @ (cell / np.array(shape)[:, None])
    v = es.potential(pts, cell, pos, q)
    _write_cube(tmp_path / "run-v_hartree-1_0.cube", cell, shape, (0, 0, 0), [8, 1, 1], pos,
                (-v / es.HARTREE_EV).reshape(shape))
    (tmp_path / "dft_plan.json").write_text(json.dumps({"task": "charges", "settings": {"resp": {"stride": 2}},
                                                         "runs": [{"cell": cell.tolist()}]}), encoding="utf-8")
    (tmp_path / "dft_report.json").write_text(json.dumps({"charges": {"charges": q.tolist(), "rrms": 0.001,
                                                                      "points": 0}}), encoding="utf-8")
    (tmp_path / "run.inp").write_text("&V_HARTREE_CUBE\n STRIDE 1 1 1\n", encoding="utf-8")
    out = es.score_job(tmp_path, {"half": q / 2})
    s = out["sets"]
    assert s["CP2K fit"]["rrms"] < 1e-5 and s["no charges"]["rrms"] > 0.5
    assert 0.3 < s["half"]["rrms"] < 0.7 and out["points"] > 100
    assert (tmp_path / "esp_scores.json").is_file()
    assert s["no charges"]["rms_vs_no_charges"] == pytest.approx(1.0) and s["CP2K fit"]["rms_vs_no_charges"] < 1e-3


def test_fewer_images_same_potential(monkeypatch):
    """Only the shifts that can reach within rc are summed (a box higher than 2 rc: the nearest image alone); the
    potential is the same as with every shift of -1..1 on each axis."""
    rng = np.random.default_rng(3)
    cell = np.array([[18.0, 0, 0], [1.5, 23.0, 0], [0, 0, 37.0]])
    pos = rng.random((10, 3)) @ cell
    q = rng.normal(size=10)
    pts = rng.random((300, 3)) @ cell
    assert len(es._shifts(cell, 4.0 / np.sqrt(0.3))) == 1
    v = es.potential(pts, cell, pos, q)
    m = np.stack(np.meshgrid(*[np.arange(-1, 2)] * 3, indexing="ij"), -1).reshape(-1, 3)
    monkeypatch.setattr(es, "_shifts", lambda c, rc: m @ c)
    assert np.allclose(v, es.potential(pts, cell, pos, q), atol=1e-12)


def test_a_slab_gets_one_sampling_section_per_face_and_the_scorer_reads_them_back():
    """CP2K's slab sampling takes points on one side of each listed atom only, so a slab's two faces need Z (above
    the top atoms) and -Z (below the bottom ones); an input's sections read back as written (ADR-0046, graphite)."""
    from ase import Atoms

    from molforge.core.dft import cp2k
    z = [10.0] * 2 + [13.35] * 2 + [16.7] * 2
    a = Atoms("C6", positions=[[0, 0, zz] for zz in z], cell=[4.0, 4.0, 30.0], pbc=True)
    r = {**cp2k.RESP_DEFAULTS, "sampling": "slab", "slab_atoms": [1, 2, 5, 6]}
    assert cp2k.slab_sections(r, a.positions) == [{"atoms": [5, 6], "direction": "Z"},
                                                  {"atoms": [1, 2], "direction": "-Z"}]
    assert cp2k.slab_sections({**r, "surf_direction": "z"}) == [{"atoms": [1, 2, 5, 6], "direction": "Z"}]
    with pytest.raises(ValueError, match="surf_direction"):
        cp2k.slab_sections({**r, "surf_direction": "W"})
    txt = "\n".join(cp2k.resp_block(r, 6, a.positions))
    assert txt.count("&SLAB_SAMPLING") == 2 and "SURF_DIRECTION -Z" in txt
    back = es.read_slab_sections(txt)
    assert back == {"sections": [{"atoms": [5, 6], "direction": "Z"}, {"atoms": [1, 2], "direction": "-Z"}],
                    "range": (3.0, 5.0), "length": 3.0}
    assert es.read_slab_sections("&SPHERE_SAMPLING\n&END SPHERE_SAMPLING") is None


def test_slab_fit_points_against_brute_force(tmp_path):
    """Slab points: strictly inside RANGE along the section's signed axis, under LENGTH laterally, minimum image,
    with no exclusion around atoms."""
    cell = np.diag([6.0, 6.0, 20.0])
    shape = (12, 12, 40)
    pos = np.array([[1.1, 1.2, 8.1], [4.1, 4.2, 12.1]])     # off the grid: no point on a boundary
    _write_cube(tmp_path / "v.cube", cell, shape, (0, 0, 0), [6, 6], pos, np.zeros(shape))
    c = es.read_cube(tmp_path / "v.cube")
    secs = [{"atoms": [2], "direction": "Z"}, {"atoms": [1], "direction": "-Z"}]
    idx = es.fit_points(c, cell, ["C", "C"], pos, resp_stride=1, slab=secs, slab_range=(3.0, 5.0), slab_length=2.0)
    ref = []
    for i in range(12):
        for j in range(12):
            for k in range(40):
                r = np.array([i * 0.5, j * 0.5, k * 0.5])
                for a, sgn in ((1, 1.0), (0, -1.0)):
                    d = r - pos[a]
                    d -= np.diag(cell) * np.round(d / np.diag(cell))
                    if 3.0 < sgn * d[2] < 5.0 and abs(d[0]) < 2.0 and abs(d[1]) < 2.0:
                        ref.append(np.ravel_multi_index((i, j, k), shape))
                        break
    assert len(ref) > 0 and sorted(idx.tolist()) == sorted(ref)
