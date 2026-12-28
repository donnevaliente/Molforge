"""The sorption site map (ADR-0039 §7) on configurations whose answer is known."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from molforge.core.sorption import sitemap as smod
from molforge.core.sorption.inputs import MCSettings

A = 10.0            # a cubic unit cell, 2 x 2 x 2 in the box: one "Si" at each corner
REP = 2


def _framework() -> np.ndarray:
    g = np.arange(REP) * A
    return np.array([(x, y, z) for x in g for y in g for z in g])


def _data(path: Path, molecules: list[np.ndarray], header: str = "test") -> None:
    fw = _framework()
    rows = [f"{i + 1} 0 1 0.0 {x:.6f} {y:.6f} {z:.6f}" for i, (x, y, z) in enumerate(fw)]
    n = len(rows)
    for m, mol in enumerate(molecules):
        for k, (x, y, z) in enumerate(mol):
            n += 1
            rows.append(f"{n} {m + 1} {2 + k} 0.0 {x:.6f} {y:.6f} {z:.6f}")
    L = A * REP
    text = [header, "", f"{n} atoms", "4 atom types", "", f"0 {L} xlo xhi", f"0 {L} ylo yhi", f"0 {L} zlo zhi", "",
            "Masses", "", "1 28.085", "2 15.999", "3 12.011", "4 15.999", "", "Atoms # full", "", *rows]
    path.write_text("\n".join(text) + "\n")


def _co2(centre: np.ndarray, axis=(1.0, 0.0, 0.0)) -> np.ndarray:
    ax = np.asarray(axis, float) / np.linalg.norm(axis)
    return np.array([centre - 1.16 * ax, centre, centre + 1.16 * ax])


def _run(folder: Path, configs: list[list[np.ndarray]]) -> Path:
    folder.mkdir(parents=True)
    _data(folder / "system.data", [])
    names = ["final.data", "checkpoint.data"]
    for name, mols in zip(names, configs):
        _data(folder / name, mols)
    (folder / "meta.json").write_text(json.dumps({"kind": "gcmc", "P_bar": 1.0, "T": 300.0, "cells": REP ** 3,
                                                  "sorbate": "co2", "framework": "test"}))
    return folder


def test_molecules_at_the_cell_centre_make_one_site_holding_them_all(tmp_path):
    rng = np.random.default_rng(0)
    mols = []
    for cx in range(REP):
        for cy in range(REP):
            for cz in range(REP):
                c = (np.array([cx, cy, cz]) + 0.5) * A + rng.normal(0, 0.15, 3)
                mols.append(_co2(c, rng.normal(size=3)))
    # one molecule split across the box's face: its centre must still come out whole
    mols[0] = _co2(np.array([0.05, 5.0, 5.0]) + 0.0, (1.0, 0.0, 0.0))
    mols[0] = np.mod(mols[0], A * REP)
    run = _run(tmp_path / "p00_r1", [mols, mols])
    sm = smod.site_map([run], REP ** 3, spacing=0.5, sigma=0.5)
    assert sm.repeats == (2, 2, 2)
    assert sm.symmetry_ops == 48                                   # Pm-3m, found from the framework alone
    assert sm.configurations == 2 and sm.molecules == 16
    assert sm.loading_per_cell == pytest.approx(1.0)
    assert sm.density.sum() * sm.voxel == pytest.approx(1.0, rel=1e-6)
    top = sm.sites[0]
    assert np.allclose(top["frac"], 0.5, atol=0.06) and top["multiplicity"] == 1
    assert top["population"] == pytest.approx(7 / 8, abs=0.12)       # 7 of 8 sit at the centre within 1.5 Å
    # the split molecule's centre is at (0.05, 5, 5), i.e. a face centre (multiplicity 3 in Pm-3m), not smeared
    face = [s for s in sm.sites if s["multiplicity"] == 3]
    assert face and face[0]["population"] == pytest.approx(1 / 8, abs=0.06)
    # projections hold the loading too: column density summed over the face's pixels
    for k in range(3):
        i, j = [m for m in range(3) if m != k]
        pixel = A * A / (sm.density.shape[i] * sm.density.shape[j])
        assert sm.projection(k).sum() * pixel == pytest.approx(1.0, rel=1e-6)


def test_frames_from_the_trajectory_after_the_production_start(tmp_path):
    run = _run(tmp_path / "p00_r1", [[]])
    (run / "final.data").unlink()
    (run / "samples.txt").write_text("# step N U\n" + "".join(f"{s} {0 if s < 300 else 1} 0.0\n"
                                                               for s in range(0, 1001, 10)))
    frames = []
    for step in (0, 500, 500, 1000):                        # 500 twice: a chunk boundary's frame
        c = np.array([5.0, 5.0, 5.0]) if step else np.array([2.0, 2.0, 2.0])
        mol = _co2(c)
        rows = [f"{k + 1} 1 {2 + k} {x:.4f} {y:.4f} {z:.4f}" for k, (x, y, z) in enumerate(mol)]
        frames.append("\n".join(["ITEM: TIMESTEP", str(step), "ITEM: NUMBER OF ATOMS", str(len(rows)),
                                 "ITEM: BOX BOUNDS pp pp pp", "0 20", "0 20", "0 20",
                                 "ITEM: ATOMS id mol type x y z", *rows]))
    (run / "sites.lammpstrj").write_text("\n".join(frames) + "\n")
    got, sources, *_ = smod.configurations(run)
    assert len(got) == 2 and "2 frames" in sources[0]          # step 0 is before the production start; 500 once
    assert np.allclose(got[0].centres, [[5.0, 5.0, 5.0]])


def test_make_maps_writes_the_cube_the_sites_and_the_projections(tmp_path):
    mols = [_co2((np.array([cx, cy, cz]) + 0.5) * A) for cx in range(2) for cy in range(2) for cz in range(2)]
    run = _run(tmp_path / "iso" / "p00_r1", [mols])
    recs = smod.make_maps(tmp_path / "iso")
    names = {f.name for f in recs[0]["files"]}
    assert {"sitemap_1bar.cube", "sitemap_1bar_sites.csv", "sitemap_1bar.png", "sitemap_1bar.svg"} <= names
    cube = (tmp_path / "iso" / "sitemap" / "sitemap_1bar.cube").read_text().splitlines()
    assert int(cube[2].split()[0]) == 1                                # the unit cell's one framework atom
    with pytest.raises(smod.SiteMapError, match="no runs at 5 bar"):
        smod.make_maps(tmp_path / "iso", [5.0])
    assert run.exists()


def test_gcmc_inputs_save_frames_for_the_map():
    from molforge.core.sorption.framework import System
    from molforge.core.sorption.inputs import gcmc_input
    s = System(Path("."), ["Si", "O", "C"], [1, 2], [3], [3], {1: (0, 1, 0), 2: (0, 1, 0), 3: (0.1, 3.0, 0)},
               8000.0, 1000.0, 3, False, 14.0, True, False, cells=1, lengths=(20.0, 20.0, 20.0))
    text = gcmc_input(s, 300.0, 1.0, 1.0, 1, 1, MCSettings(steps=60000, sample=30))
    assert "dump sites gas custom 300 sites.lammpstrj id mol type x y z" in text
    assert "dump" not in gcmc_input(s, 300.0, 1.0, 1.0, 1, 1, MCSettings(steps=600, frames=0))
