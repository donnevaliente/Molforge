"""Welding analysis (ADR-0025): what the weld protocol's files say about the two interfaces of a two-slab stack.

* **Profiles** (``profile_a_<tag>.dat``, ``profile_b_<tag>.dat``, ``fix ave/chunk``, reduced z bins): per frame,
  - the interdiffusion width, the z range where both slabs' densities exceed 10 % of their bulk values;
  - the overlap, ∫ρ_A ρ_B dz / (ρ_A,bulk ρ_B,bulk);
  - the void, the range where the total density is below 10 % of bulk.

  All three are per interface (the stack has two), in Å.
* **Crossing bonds:** bonds with one atom from each slab (slab A is atom ids 1..n_A), from a data file (every bond)
  or from the dynamic-bond dump of an exchange hold (against time).
* **Pull** (``pull_<mode>.dat``: strain and pzz): the tensile stress σ = -pzz in MPa, its peak and the strain there,
  and the work of separation ∫σ dL_z per unit area in mJ/m² (one fracture plane separates a periodic stack). The
  end state (``pull_<mode>.data``) tells where it broke: at an interface (slab A on one side of the largest void,
  slab B on the other) or inside a slab.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

ATM_MPA = 0.101325
ATM_A_TO_MJ_M2 = 1.01325e-2          # 1 atm x 1 Å = 1.01325e5 Pa x 1e-10 m = 1.01325e-5 J/m²
FRACTION = 0.10                      # of the bulk density: the edges of the mixed region and of a void
PURE = 0.95                          # a bin is in slab i's bulk where slab i is 95 % of the density


def read_profile(path: str | Path) -> list[tuple[int, np.ndarray, np.ndarray]]:
    """Frames of a ``fix ave/chunk`` file: (timestep, bin centres in reduced z, number density)."""
    frames, cur = [], None
    for ln in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if not ln.strip() or ln.startswith("#"):
            continue
        w = ln.split()
        if len(w) == 3 and not ln.startswith(" "):            # "Timestep Number-of-chunks Total-count"
            cur = (int(float(w[0])), int(w[1]), [], [])
            frames.append(cur)
        elif cur is not None and len(w) >= 4:
            cur[2].append(float(w[1]))
            cur[3].append(float(w[3]))
    return [(s, np.asarray(c), np.asarray(d)) for s, _n, c, d in frames if len(c) == _n]


def merged_profiles(paths: list[Path]) -> list[tuple[int, np.ndarray, np.ndarray]]:
    """A hold and its continuations: a later file replaces every earlier frame from its own first timestep on."""
    merged: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for p in paths:
        fr = read_profile(p)
        if not fr:
            continue
        first = fr[0][0]
        merged = {s: v for s, v in merged.items() if s < first}
        merged.update({s: (c, d) for s, c, d in fr})
    return [(s, *merged[s]) for s in sorted(merged)]


def _bulk(rho_i: np.ndarray, rho_tot: np.ndarray) -> float:
    pure = (rho_tot > 0) & (rho_i >= PURE * np.where(rho_tot > 0, rho_tot, 1))
    return float(rho_i[pure].mean()) if pure.any() else float(rho_i.max())


def interface_metrics(rho_a: np.ndarray, rho_b: np.ndarray, lz: float) -> dict:
    """Mixed width, overlap and void per interface (Å) of one frame. ``lz``: the box height (Å)."""
    rho_a, rho_b = np.asarray(rho_a, float), np.asarray(rho_b, float)
    dz = lz / len(rho_a)
    tot = rho_a + rho_b
    ba, bb = _bulk(rho_a, tot), _bulk(rho_b, tot)
    if ba <= 0 or bb <= 0:
        return {"width_A": None, "overlap_A": None, "void_A": None}
    mixed = (rho_a > FRACTION * ba) & (rho_b > FRACTION * bb)
    void = tot < FRACTION * 0.5 * (ba + bb)
    return {"width_A": float(mixed.sum() * dz / 2), "overlap_A": float((rho_a * rho_b).sum() * dz / (ba * bb) / 2),
            "void_A": float(void.sum() * dz / 2), "bulk_a": ba, "bulk_b": bb}


def profile_series(files_a: list[Path], files_b: list[Path], lz: float, timestep_fs: float = 1.0) -> dict | None:
    fa, fb = merged_profiles(files_a), merged_profiles(files_b)
    rows = []
    b_by = {s: d for s, _c, d in fb}
    for s, _c, da in fa:
        if s in b_by:
            rows.append({"time_ps": s * timestep_fs / 1000.0, **interface_metrics(da, b_by[s], lz)})
    if not rows:
        return None
    pick = lambda k: [r[k] for r in rows]
    return {"time_ps": pick("time_ps"), "width_A": pick("width_A"), "overlap_A": pick("overlap_A"),
            "void_A": pick("void_A"), "first": rows[0], "last": rows[-1], "frames": len(rows)}


def data_box(path: str | Path) -> dict:
    """The box of a LAMMPS data file: lx, ly, lz (Å)."""
    out = {}
    for ln in Path(path).read_text(encoding="utf-8", errors="replace").splitlines()[:40]:
        w = ln.split()
        if len(w) >= 4 and w[2] in ("xlo", "ylo", "zlo") and w[3] == w[2][0] + "hi":
            out["l" + w[2][0]] = float(w[1]) - float(w[0])
    return out


def data_bonds_and_z(path: str | Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(bond atom ids (n, 2), atom ids, atom z) from a LAMMPS data file written by write_data (atom style full)."""
    lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    sec, ids, zs, bonds = None, [], [], []
    for ln in lines:
        s = ln.strip()
        if not s:
            continue
        head = s.split("#")[0].strip()
        if head in ("Atoms", "Bonds", "Velocities", "Angles", "Dihedrals", "Impropers", "Masses"):
            sec = head
            continue
        if re.match(r"^[A-Za-z]", s):
            sec = None if not s.startswith(("Atoms", "Bonds")) else sec
            continue
        w = s.split()
        if sec == "Atoms" and len(w) >= 7:
            ids.append(int(w[0]))
            zs.append(float(w[6]))
        elif sec == "Bonds" and len(w) >= 4:
            bonds.append((int(w[2]), int(w[3])))
    return np.asarray(bonds, int).reshape(-1, 2), np.asarray(ids, int), np.asarray(zs, float)


def crossing_in_data(path: str | Path, n_a: int) -> int:
    from ..react.weld import crossing_bonds
    bonds, _ids, _z = data_bonds_and_z(path)
    return crossing_bonds(bonds, n_a)


def crossing_series(frames: list[tuple[int, set[tuple[int, int]]]], n_a: int, timestep_fs: float = 1.0) -> dict:
    """Crossing bonds against time from the dynamic-bond dump frames (``react.exchange.read_bond_dumps``)."""
    from ..react.weld import crossing_bonds
    t = [s * timestep_fs / 1000.0 for s, _b in frames]
    n = [crossing_bonds(np.asarray(sorted(b), int), n_a) if b else 0 for _s, b in frames]
    return {"time_ps": t, "crossing": n, "first": n[0] if n else None, "last": n[-1] if n else None}


def pull_metrics(path: str | Path, lz0: float) -> dict | None:
    """Peak tensile stress (MPa), the strain there, and the work of separation (mJ/m²) of a pull."""
    p = Path(path)
    if not p.exists():
        return None
    a = np.loadtxt(p, comments="#", ndmin=2)
    if a.size == 0 or a.shape[1] < 3:
        return None
    strain, sigma_atm = a[:, 1], -a[:, 2]                     # tension positive
    k = int(np.argmax(sigma_atm))
    e = np.concatenate([[0.0], strain])
    s = np.concatenate([[0.0], sigma_atm])
    work = float(np.trapezoid(np.clip(s, 0, None), e) * lz0 * ATM_A_TO_MJ_M2)
    return {"peak_MPa": float(sigma_atm[k] * ATM_MPA), "strain_at_peak": float(strain[k]),
            "work_mJ_m2": work, "final_MPa": float(sigma_atm[-1] * ATM_MPA), "strain_end": float(strain[-1]),
            "points": int(len(strain))}


def break_location(path: str | Path, n_a: int, bin_A: float = 1.0) -> dict | None:
    """Where a pulled stack broke: the largest empty z range of its end state, and which slab's atoms are on each
    side of it. "interface" when the two sides are different slabs, "slab A" / "slab B" when both are the same."""
    p = Path(path)
    if not p.exists():
        return None
    box = data_box(p)
    _b, ids, z = data_bonds_and_z(p)
    lz = box.get("lz")
    if not lz or not len(z):
        return None
    nb = max(8, int(round(lz / bin_A)))
    zr = np.mod(z, lz) / lz
    counts, _ = np.histogram(zr, bins=nb, range=(0, 1))
    empty = counts == 0
    if not empty.any():
        return {"broken": False, "where": None, "void_A": 0.0}
    e2 = np.concatenate([empty, empty])
    best, start, run, s0 = 0, 0, 0, 0
    for i, v in enumerate(e2):
        if v:
            if run == 0:
                s0 = i
            run += 1
            if run > best:
                best, start = run, s0
        else:
            run = 0
    best = min(best, nb)
    lo, hi = start % nb, (start + best) % nb                 # first empty bin, first bin after the void
    side = lambda b0: ids[(np.floor(zr * nb).astype(int) % nb) == (b0 % nb)]
    below = side(lo - 1)
    above = side(hi)
    sa = np.bincount((below > n_a).astype(int), minlength=2)
    sb = np.bincount((above > n_a).astype(int), minlength=2)
    ka, kb = int(np.argmax(sa)), int(np.argmax(sb))
    where = "interface" if ka != kb else ("slab A" if ka == 0 else "slab B")
    return {"broken": best * lz / nb >= 3.0, "where": where, "void_A": float(best * lz / nb),
            "void_centre": float(((start + best / 2) % nb) / nb)}


def contrast(off: list[float], on: list[float], what: str, unit: str) -> dict:
    """Exchange on against off, paired by replica stack (``off[k]`` and ``on[k]`` the same stack), by the user's
    three-outcome rule of 2026-11-24: "welds" if on - off > 2 SE, "fail" if < -2 SE, else "inconclusive" (not
    distinguishable at this size). SE from the spread of the paired differences; one replica is always
    inconclusive."""
    a, b = np.asarray(off, float), np.asarray(on, float)
    d = b - a
    n = int(len(d))
    m = float(d.mean()) if n else float("nan")
    se = float(d.std(ddof=1) / np.sqrt(n)) if n > 1 else float("nan")
    if n > 1 and m > 2 * se:
        outcome = "welds"
    elif n > 1 and m < -2 * se:
        outcome = "fail"
    else:
        outcome = "inconclusive"
    text = {"welds": f"welds: exchange raised {what} by {m:.3g} ± {se:.2g} {unit}",
            "fail": f"fail: exchange lowered {what} by {-m:.3g} ± {se:.2g} {unit}",
            "inconclusive": (f"inconclusive: {what} with exchange on and off are not distinguishable at this size "
                             f"(on - off = {m:+.3g} ± {se:.2g} {unit}, within 2 SE)" if n > 1 else
                             f"inconclusive: one replica (on - off = {m:+.3g} {unit}); the rule needs at least two")}[outcome]
    return {"outcome": outcome, "text": text, "n": n, "on_minus_off": m, "se": se,
            "per_replica_on_minus_off": d.tolist(), "off": [float(a.mean()), float(a.std(ddof=1) / np.sqrt(n))
                                                            if n > 1 else float("nan")],
            "on": [float(b.mean()), float(b.std(ddof=1) / np.sqrt(n)) if n > 1 else float("nan")],
            "rule": "welds if on - off > 2 SE, fail if < -2 SE, else inconclusive (paired by replica stack; user rule, "
                    "2026-11-24)"}
