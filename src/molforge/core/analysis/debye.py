"""The Debye scattering equation for finite objects (ADR-0055 C3): nanoparticles, clusters, a single chain, a
nanotube, with no periodic cell.

For N atoms with scattering weights w_i(q) (X-ray form factors or neutron lengths, as in :mod:`scattering`),
orientationally averaged (Debye 1915):

    I(q) = Σ_i Σ_j w_i w_j sin(q r_ij) / (q r_ij)

MolForge sums it through the distance histograms of each element pair (bins of ``bin_width`` Å), which turns the
N² sum over q into a sum over bins: I(q) = Σ_a N_a w_a² + 2 Σ_{a≤b} w_a w_b Σ_k h_ab(r_k) sinc(q r_k). The
binning error is of order (q δ)²/24 on each term: 1e-4 at q = 10 Å⁻¹ with δ = 0.005 Å. An optional isotropic
Debye–Waller factor damps the cross terms by exp(−B q²/(8π²)) (both atoms of a pair vibrating independently).

Reported per atom (I/N, electrons² or fm²) against q, and as a lab curve against 2θ with the X-ray polarisation
factor; no Lorentz factor (as for an amorphous sample, :func:`powder.lab_curve`), absorption or Compton
scattering.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import scattering as sc

MAX_ATOMS = 60000          # 1.8e9 pairs: about a minute; larger objects are refused rather than left to run for hours


class DebyeError(ValueError):
    pass


@dataclass
class DebyeResult:
    q: np.ndarray
    intensity: np.ndarray            # I(q)/N
    n_atoms: int
    composition: dict
    radiation: str
    meta: dict = field(default_factory=dict)


def histograms(positions: np.ndarray, elements, bin_width: float = 0.005, chunk: int = 2000
               ) -> tuple[np.ndarray, dict, dict]:
    """Pair-distance histograms per element pair (i < j, each pair once): bin centres (Å), {(a, b): counts} with
    a ≤ b, and the atom counts per element."""
    x = np.asarray(positions, float)
    el = np.asarray(elements).astype(str)
    n = len(x)
    if n < 1:
        raise DebyeError("no atoms")
    if n > MAX_ATOMS:
        raise DebyeError(f"{n} atoms: the Debye sum is limited to {MAX_ATOMS} atoms here")
    if not np.isfinite(x).all():
        raise DebyeError("some coordinates are not finite")
    span = float(np.linalg.norm(x.max(0) - x.min(0)))
    nb = int(np.ceil(span / bin_width)) + 2
    kinds = sorted(set(el))
    idx = {k: np.where(el == k)[0] for k in kinds}
    hist = {}
    for ia, a in enumerate(kinds):
        for b in kinds[ia:]:
            h = np.zeros(nb, np.int64)
            xa, xb = x[idx[a]], x[idx[b]]
            same = a == b
            step = max(1, min(chunk, int(2e7 // max(len(xb), 1))))     # about 0.5 GB of distances at most
            for s in range(0, len(xa), step):
                blk = xa[s:s + step]
                d = np.sqrt(((blk[:, None, :] - xb[None, :, :]) ** 2).sum(-1))
                if same:                         # each pair once: j > i
                    rows = np.arange(s, s + len(blk))[:, None]
                    d = d[np.arange(len(xb))[None, :] > rows]
                else:
                    d = d.ravel()
                h += np.bincount(np.floor(d / bin_width).astype(np.int64), minlength=nb)[:nb]
            hist[(a, b)] = h
    r = (np.arange(nb) + 0.5) * bin_width
    return r, hist, {k: len(v) for k, v in idx.items()}


def intensity(positions, elements, q, radiation: str = "xray", deuterate: bool = False, b_iso: float = 0.0,
              bin_width: float = 0.005) -> DebyeResult:
    """I(q)/N of a finite object by the Debye equation (see the module text). ``b_iso``: an isotropic B (Å²)."""
    q = np.asarray(q, float)
    if (q <= 0).any():
        raise DebyeError("q must be > 0")
    r, hist, counts = histograms(positions, elements, bin_width)
    n = sum(counts.values())
    w = sc.weights(list(counts), q, radiation, deuterate)
    out = sum(counts[a] * w[a] ** 2 for a in counts).astype(float)          # i = j
    dw = np.exp(-b_iso * q ** 2 / (8 * np.pi ** 2)) if b_iso else 1.0
    for (a, b), h in hist.items():
        nz = np.nonzero(h)[0]
        if not len(nz):
            continue
        qr = q[:, None] * r[nz][None, :]
        s = (np.sin(qr) / qr) @ h[nz]
        out += 2 * w[a] * w[b] * dw * s
    return DebyeResult(q, out / n, n, {k: v / n for k, v in counts.items()}, radiation,
                       {"bin_width_A": bin_width, "b_iso_A2": b_iso, "deuterate": deuterate,
                        "weights": sc.XRAY_SOURCE if radiation == "xray" else sc.NEUTRON_SOURCE})


def lab_curve(res: DebyeResult, two_theta, wavelength: float, polarisation: bool = True) -> np.ndarray:
    """The Debye intensity against 2θ (per atom), with the X-ray polarisation factor (1 + cos² 2θ)/2."""
    tt = np.asarray(two_theta, float)
    qq = sc.q_from_two_theta(tt, wavelength)
    out = np.interp(qq, res.q, res.intensity, left=np.nan, right=np.nan)
    if res.radiation == "xray" and polarisation:
        out = out * (1 + np.cos(np.radians(tt)) ** 2) / 2
    return out


def cluster_from_crystal(structure, diameter: float, centre=None):
    """A sphere of ``diameter`` Å cut from a crystal (pymatgen Structure): the atoms whose positions lie within
    diameter/2 of ``centre`` (default: the cell's centre), from a supercell that covers the sphere. Returns
    (positions Å, element symbols)."""
    lat = structure.lattice
    rad = diameter / 2
    # repeats along each axis so the sphere fits: the distance between opposite faces is V / |a_j × a_k|
    m = lat.matrix
    vol = abs(np.linalg.det(m))
    reps = []
    for i in range(3):
        j, k = [x for x in range(3) if x != i]
        h = vol / np.linalg.norm(np.cross(m[j], m[k]))
        reps.append(int(np.ceil(diameter / h)) + 2)
    frac = np.array([s.frac_coords for s in structure])
    els = np.array([s.specie.symbol if hasattr(s.specie, "symbol") else str(s.specie) for s in structure])
    grid = np.stack(np.meshgrid(*[np.arange(-(n // 2) - 1, n // 2 + 2) for n in reps], indexing="ij"), -1)
    shifts = grid.reshape(-1, 3)
    allf = (frac[None, :, :] + shifts[:, None, :]).reshape(-1, 3)
    pos = allf @ m
    c = (np.full(3, 0.5) @ m) if centre is None else np.asarray(centre, float)
    keep = np.linalg.norm(pos - c, axis=1) <= rad
    if not keep.any():
        raise DebyeError(f"no atoms within {rad:g} Å of the centre")
    return pos[keep] - c, np.tile(els, len(shifts))[keep]


def orientation_average(positions, elements, q, radiation: str = "xray", n_dir: int = 2000, seed: int = 0
                        ) -> np.ndarray:
    """|Σ_j w_j exp(i q·r_j)|²/N averaged over random directions of q: the quantity the Debye equation gives
    exactly, computed the slow way (for the tests)."""
    x = np.asarray(positions, float)
    el = np.asarray(elements).astype(str)
    q = np.asarray(q, float)
    rng = np.random.default_rng(seed)
    u = rng.normal(size=(n_dir, 3))
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    w = sc.weights(sorted(set(el)), q, radiation)
    wa = np.array([w[e] for e in el])                         # atoms × q
    out = np.zeros(len(q))
    for k, qq in enumerate(q):
        ph = np.exp(1j * qq * (u @ x.T))                      # dirs × atoms
        amp = ph @ wa[:, k]
        out[k] = (np.abs(amp) ** 2).mean() / len(x)
    return out
