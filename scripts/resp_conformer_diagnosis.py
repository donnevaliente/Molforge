"""Diagnose multi-conformation RESP: which conformers, their energies, weighting, cross-conformer equivalencing.

Re-fits the ESP blocks of an existing multi-conformation RESP work folder (the ``conf*/conf.esp``
files and ``mol.ac`` that ``molforge.core.ff.resp.resp_orca`` leaves behind) in four ways, with
the locally built AmberTools ``respgen`` + ``resp`` and nothing else changed:

* each conformation alone (single-conformation RESP on it);
* all conformations, equal weights (what ``resp_multi`` does: ``respgen -n`` writes wtmol = 1.0);
* all conformations, Boltzmann weights at T, with the degeneracy you pass: ethanol gauche is
  doubly degenerate (g+ and g-), while only one of them is optimised.

Two conventions of ``resp.F`` matter for weighted fits (read from its source):
* ``matpot`` multiplies each conformation's ESP terms by ``wtmol**2``, while ``rstran`` adds the
  restraint once per centre copy, unscaled. Population weights p_k therefore enter as
  ``wtmol_k = sqrt(nmol * p_k)``. That keeps Σ wtmol² = nmol, the same restraint-to-ESP ratio as the
  equal-weight fit (p = 1/nmol reproduces it exactly).
* The RRMS that ``resp`` prints is wrong when wtmol ≠ 1: ``ssvpot`` is weighted, but ``evlchi``
  uses the unweighted ``apot``/``bpot``. So this script computes the RRMS per conformation itself,
  sqrt(Σ(V − V_q)² / Σ V²), from the ESP blocks.

Usage::

    python scripts/resp_conformer_diagnosis.py <resp work folder> [--T 298.15] [--degeneracy 1,2]
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

import numpy as np

from molforge.core.home import isolate

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from molforge.core import tools
from molforge.core.ff.resp import (
    BOHR,
    DEBYE_PER_AU,
    _final_energy,
    _qm_dipole_au,
    _read_xyz,
    _rrms,
    dipole_debye,
    read_esp,
    read_qout,
)

isolate()   # a documentation script: its own MolForge home, never the user's (core.home)

HARTREE_KCAL = 627.5094740631
R_KCAL = 0.0019872043


def dihedral(p0, p1, p2, p3) -> float:
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - b0.dot(b1) * b1
    w = b2 - b2.dot(b1) * b1
    return float(np.degrees(np.arctan2(np.cross(b1, v).dot(w), v.dot(w))))


def set_weights(text: str, weights: list[float]) -> str:
    """Replace the per-molecule wtmol lines ('    1.0' after &end, one per molecule) in a respgen input."""
    lines, k = text.splitlines(), 0
    end = next(i for i, ln in enumerate(lines) if ln.strip() == "&end")
    for i in range(end + 1, len(lines)):
        if lines[i].strip() == "1.0" and k < len(weights):
            lines[i] = f"{weights[k]:9.6f}"
            k += 1
    assert k == len(weights), f"found {k} wtmol lines, expected {len(weights)}"
    return "\n".join(lines) + "\n"


def rrms(q: np.ndarray, block) -> float:
    """sqrt(Σ(V − V_q)² / Σ V²) of charges q on one ESP block (atoms Å, points Å, V au)."""
    at, pts, v = block
    vq = (q[None, :] / np.linalg.norm((pts[:, None, :] - at[None]) / BOHR, axis=2)).sum(1)
    return float(np.sqrt(((v - vq) ** 2).sum() / (v ** 2).sum()))


def fit(src: Path, out: Path, confs: list[int], weights: list[float] | None, n_atoms: int) -> dict:
    out.mkdir(parents=True, exist_ok=True)
    shutil.copy(src / "mol.ac", out / "mol.ac")
    (out / "mol.esp").write_text("".join((src / f"conf{c}" / "conf.esp").read_text() for c in confs),
                                 encoding="ascii", newline="\n")
    env, abin = tools.amberhome().env, tools.amber_bin
    n = str(len(confs))
    for stage in ("resp1", "resp2"):
        r = tools.run([abin("respgen"), "-i", "mol.ac", "-o", f"{stage}.in", "-f", stage, "-n", n], cwd=out, env=env)
        assert r.returncode == 0, r.stdout + r.stderr
        if weights is not None:
            p = out / f"{stage}.in"
            p.write_text(set_weights(p.read_text(), weights), encoding="ascii", newline="\n")
    for args in (["-i", "resp1.in", "-o", "resp1.out", "-p", "resp1.pch", "-t", "resp1.chg", "-e", "mol.esp"],
                 ["-i", "resp2.in", "-o", "resp2.out", "-p", "resp2.pch", "-q", "resp1.chg", "-t", "resp2.chg",
                  "-e", "mol.esp"]):
        r = tools.run([abin("resp"), "-O", *args], cwd=out, env=env)
        assert r.returncode == 0, r.stdout + r.stderr
    q1, q2 = read_qout(out / "resp1.chg", n_atoms), read_qout(out / "resp2.chg", n_atoms)
    rep = {"q_stage1": q1.round(4).tolist(), "q_final": q2.round(4).tolist()}
    if weights is None:     # resp's own RRMS is only valid for unit weights
        rep |= {"resp_rrms_stage1": _rrms(out / "resp1.out"), "resp_rrms_final": _rrms(out / "resp2.out")}
    return rep


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("--T", type=float, default=298.15)
    ap.add_argument("--degeneracy", default="", help="comma list per conf folder (e.g. 1,2 for anti, gauche)")
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--dihedral", default="9,3,2,1", help="1-based atoms of the dihedral to report (ethanol H-O-C-C)")
    a = ap.parse_args()
    src = a.folder
    cdirs = sorted(d for d in src.glob("conf*") if (d / "conf.esp").exists())
    idx = [int(d.name[4:]) for d in cdirs]
    dih = [int(x) - 1 for x in a.dihedral.split(",")]
    info = []
    for d in cdirs:
        out = (d / "qm.out").read_text()
        xyz = _read_xyz(d / "qm.xyz")
        mu = _qm_dipole_au(out)
        info.append({"folder": d.name, "E_h": _final_energy(out), "dihedral_deg": round(dihedral(*xyz[dih]), 1),
                     "qm_dipole_D": round(mu * DEBYE_PER_AU, 3) if mu else None, "xyz": xyz})
    e0 = min(c["E_h"] for c in info)
    g = [float(x) for x in a.degeneracy.split(",")] if a.degeneracy else [1.0] * len(info)
    boltz = np.array([gi * np.exp(-(c["E_h"] - e0) * HARTREE_KCAL / (R_KCAL * a.T)) for gi, c in zip(g, info)])
    boltz /= boltz.sum()
    for c, w, gi in zip(info, boltz, g):
        c["dE_kcal"] = round((c["E_h"] - e0) * HARTREE_KCAL, 4)
        c["degeneracy"] = gi
        c["boltzmann_pop"] = round(float(w), 4)
    n_atoms = len(info[0]["xyz"])
    work = a.out or src / "diagnosis"
    fits = {}
    for c, k in zip(info, idx):
        fits[f"{c['folder']} alone"] = fit(src, work / f"only{k}", [k], None, n_atoms) | {"confs": [k]}
    fits["all, equal weights (resp_multi)"] = fit(src, work / "equal", idx, None, n_atoms) | {"confs": idx}
    nm = len(idx)
    # check of the weight convention: p = 1/nmol must reproduce the equal-weight fit exactly
    check = fit(src, work / "uniform_check", idx, [1.0] * nm, n_atoms)
    wt = np.sqrt(nm * boltz)
    fits[f"all, Boltzmann {a.T} K"] = fit(src, work / "boltz", idx, wt.tolist(), n_atoms) | {
        "confs": idx, "populations": boltz.round(4).tolist(), "wtmol": wt.round(4).tolist()}
    blocks = [read_esp(src / f"conf{k}" / "conf.esp")[0] for k in idx]
    for f in fits.values():
        q, q1 = np.array(f["q_final"]), np.array(f["q_stage1"])
        f["per_conformer"] = {c["folder"]: {"qm_dipole_D": c["qm_dipole_D"],
                                            "stage1_dipole_D": round(dipole_debye(q1, c["xyz"]), 3),
                                            "final_dipole_D": round(dipole_debye(q, c["xyz"]), 3),
                                            "stage1_rrms": round(rrms(q1, b), 4), "final_rrms": round(rrms(q, b), 4)}
                              for c, b in zip(info, blocks)}
    eq = fits["all, equal weights (resp_multi)"]
    weight_check = float(np.abs(np.array(check["q_final"]) - np.array(eq["q_final"])).max())
    for c in info:
        c.pop("xyz")
    rep = {"folder": str(src), "conformers": info, "fits": fits,
           "weight_convention_check_max_dq": weight_check}
    for name, f in fits.items():
        print(f"{name:34s} q_final {f['q_final']}")
        for cname, pc in f["per_conformer"].items():
            print(f"    on {cname}: dipole QM {pc['qm_dipole_D']} | stage1 {pc['stage1_dipole_D']} final "
                  f"{pc['final_dipole_D']} | RRMS stage1 {pc['stage1_rrms']} final {pc['final_rrms']}")
    print("unit-weight check, max |dq| vs equal fit:", weight_check)
    (work / "diagnosis.json").write_text(json.dumps(rep, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
