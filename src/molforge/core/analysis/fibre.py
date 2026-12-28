"""Fibre (2D) diffraction of an oriented crystal (ADR-0055 C4): the pattern on a flat detector of a sample whose
crystallites have one crystal direction [uvw] (the fibre axis, e.g. a polymer's chain axis) near the lab fibre
axis, and are spun at random about it.

Geometry: the beam along x, the fibre axis vertical (lab z), the detector normal to the beam. A pixel at Bragg angle
θ and azimuth χ from the meridian (χ = 0 up, 90° the equator) sees the scattering vector whose angle α to the fibre
axis is cos α = cos θ cos χ (the Ewald sphere, exactly: reflections nearly along the axis need θ ≤ ψ and are missing
from the meridian of a perfect fibre).

Orientation: the angle β between a crystallite's [uvw] and lab z follows P(β) ∝ exp(−β²/2σ²) per solid angle
(folded so that up and down are the same, a non-polar fibre), with the spin about [uvw] uniform. A reflection whose
vector makes angle ψ with [uvw] then has the pole density

    f(α) = 4π ⟨P(β(φ))⟩_φ,  cos β = cos α cos ψ + sin α sin ψ cos φ,

normalised so that a random powder gives f = 1. The intensity at (2θ, χ) is Σ_hkl I_hkl profile(2θ − 2θ_hkl)
f_hkl(α), with I_hkl the powder pattern's (form factors, B, Lorentz–polarisation as in :mod:`powder`): every ring
integrates over χ to the powder intensity. Herman's orientation factor of the distribution, ⟨3 cos² β − 1⟩/2, is
reported (1 perfectly aligned, 0 random).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import powder as pw
from . import scattering as sc


class FibreError(ValueError):
    pass


@dataclass
class FibrePattern:
    two_theta: np.ndarray          # degrees, the radial grid
    chi: np.ndarray                # degrees, 0 (meridian) to 90 (equator)
    image: np.ndarray              # two_theta × chi
    reflections: list = field(default_factory=list)   # dicts: hkl, two_theta, psi, intensity
    meta: dict = field(default_factory=dict)

    def cut(self, chi: float) -> np.ndarray:
        """The profile along 2θ at the azimuth nearest ``chi``."""
        return self.image[:, int(np.argmin(np.abs(self.chi - chi)))]


def _p_beta(beta: np.ndarray, sigma: float) -> np.ndarray:
    b = np.minimum(beta, np.pi - beta)                          # non-polar fibre: up and down alike
    return np.exp(-0.5 * (b / sigma) ** 2)


def _norm(sigma: float) -> float:
    """1/∫P dΩ for the folded Gaussian."""
    beta = np.linspace(0, np.pi, 20001)
    return 1.0 / (2 * np.pi * np.trapezoid(_p_beta(beta, sigma) * np.sin(beta), beta))


def herman(sigma_deg: float) -> float:
    """⟨(3 cos² β − 1)/2⟩ of the orientation distribution."""
    s = np.radians(sigma_deg)
    beta = np.linspace(0, np.pi, 20001)
    w = _p_beta(beta, s) * np.sin(beta)
    return float(np.trapezoid(w * (3 * np.cos(beta) ** 2 - 1) / 2, beta) / np.trapezoid(w, beta))


def pole_density(alpha: np.ndarray, psi: float, sigma_deg: float, n_phi: int = 1441) -> np.ndarray:
    """f(α) for a reflection at angle ψ (rad) from the fibre axis; α in rad. 1 for a random powder."""
    s = np.radians(sigma_deg)
    c = _norm(s)
    phi = np.linspace(0, 2 * np.pi, n_phi)
    a = np.asarray(alpha, float)[..., None]
    cb = np.cos(a) * np.cos(psi) + np.sin(a) * np.sin(psi) * np.cos(phi)
    beta = np.arccos(np.clip(cb, -1, 1))
    return 4 * np.pi * c * np.trapezoid(_p_beta(beta, s), phi, axis=-1) / (2 * np.pi)


def pattern(structure, axis, sigma_deg: float, s: pw.PowderSettings | None = None, chi_step: float = 0.5
            ) -> FibrePattern:
    """The fibre pattern of ``structure`` with crystal direction ``axis`` = [u v w] along the fibre and an
    orientation spread ``sigma_deg``; peak shapes, wavelength, B and radiation from the powder settings."""
    s = s or pw.PowderSettings()
    if sigma_deg <= 0:
        raise FibreError("the orientation spread must be > 0° (use a small value, e.g. 2°, for a near-perfect fibre)")
    lam, lam_text = sc.wavelength_of(s.wavelength)
    lo, hi = float(s.two_theta[0]), float(s.two_theta[1])
    st = pw._structure(structure)
    uvw = np.asarray(axis, float)
    if uvw.shape != (3,) or not np.any(uvw):
        raise FibreError("the fibre axis is a crystal direction [u v w], not all zero")
    n_axis = uvw @ st.lattice.matrix
    n_axis /= np.linalg.norm(n_axis)
    refl = pw.reflections(st, lam, (lo, hi))
    if not len(refl["d"]):
        raise FibreError("no reflections in this 2θ range")
    inten = pw._intensities(st, refl, lam, s)
    g = refl["gvec"]
    psi = np.arccos(np.clip(np.abs(g @ n_axis) / np.linalg.norm(g, axis=1), 0, 1))
    tt = np.arange(lo, hi + 1e-9, s.step)
    chi = np.arange(0, 90 + 1e-9, chi_step)
    th = np.radians(tt / 2)
    alpha = np.arccos(np.clip(np.cos(th)[:, None] * np.cos(np.radians(chi))[None, :], -1, 1))
    w = pw.widths(refl["two_theta"], lam, s)
    img = np.zeros((len(tt), len(chi)))
    keep = inten > 1e-9 * inten.max()
    a_grid = np.linspace(0, np.pi / 2, 1801)                      # α ≤ 90° on the detector (cos α = cos θ cos χ ≥ 0)
    cache: dict = {}
    for i in np.nonzero(keep)[0]:
        c, wi = refl["two_theta"][i], w[i]
        m = np.abs(tt - c) < 12 * wi
        if not m.any():
            continue
        prof = pw._pv(tt[m], c, wi, s.eta)
        key = round(float(psi[i]), 5)
        if key not in cache:
            cache[key] = pole_density(a_grid, psi[i], sigma_deg)
        img[m] += inten[i] * prof[:, None] * np.interp(alpha[m], a_grid, cache[key])
    rows = [{"hkl": tuple(int(v) for v in refl["hkl"][i]), "two_theta": float(refl["two_theta"][i]),
             "psi": float(np.degrees(psi[i])), "intensity": float(inten[i])} for i in np.nonzero(keep)[0]]
    meta = {"wavelength": lam_text, "fibre axis": "[" + " ".join(f"{v:g}" for v in uvw) + "]",
            "spread": f"σ {sigma_deg:g}° (Gaussian in the tilt of the axis)",
            "Herman f": f"{herman(sigma_deg):.3f}", "radiation": s.radiation,
            "intensities": "the powder pattern's per reflection, spread over each ring by the pole density"}
    return FibrePattern(tt, chi, img, rows, meta)


def detector_image(fp: FibrePattern, pixels: int = 600) -> tuple[np.ndarray, float]:
    """The pattern mapped to a square detector picture in 2θ (degrees from the centre, all four quadrants by
    symmetry): returns the image (rows from top) and its half-width in degrees."""
    r_max = float(fp.two_theta[-1])
    ax = np.linspace(-r_max, r_max, pixels)
    X, Y = np.meshgrid(ax, -ax)
    r = np.hypot(X, Y)
    chi = np.degrees(np.arctan2(np.abs(X), np.abs(Y)))           # 0 up (meridian), 90 sideways (equator)
    ir = np.clip(np.searchsorted(fp.two_theta, r), 0, len(fp.two_theta) - 1)
    ic = np.clip(np.round(chi / (fp.chi[1] - fp.chi[0])).astype(int), 0, len(fp.chi) - 1)
    img = fp.image[ir, ic]
    img[(r < fp.two_theta[0]) | (r > r_max)] = 0.0
    return img, r_max


def plot(fp: FibrePattern, stem, pixels: int = 600) -> list:
    """The detector picture (square-root intensity, one hue light to dark) as PNG and SVG beside ``stem``."""
    from pathlib import Path

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    img, r = detector_image(fp, pixels)
    fig, ax = plt.subplots(figsize=(5.2, 4.6), dpi=200)
    m = ax.imshow(np.sqrt(np.clip(img / img.max(), 0, None)), extent=(-r, r, -r, r), cmap="Blues", origin="upper")
    ax.set_xlabel("2θ along the equator (°)")
    ax.set_ylabel("2θ along the meridian (°)")
    ax.set_title(f"fibre axis {fp.meta['fibre axis']} vertical, {fp.meta['spread']}", fontsize=8)
    cb = fig.colorbar(m, ax=ax, shrink=0.85)
    cb.set_label("√(intensity / maximum)")
    fig.tight_layout()
    out = []
    for ext in ("png", "svg"):
        f = Path(f"{stem}.{ext}")
        fig.savefig(f)
        out.append(f)
    plt.close(fig)
    return out


# --------------------------------------------------------------------------------------------- an MD box as the fibre
@dataclass
class BoxFibre:
    """I(q, α) of MD frames binned by |q| and by the angle α of q to the fibre axis (up and down folded)."""
    q: np.ndarray                  # bin centres, Å⁻¹
    cos_alpha: np.ndarray          # bin centres of |cos α|, 0 (equator) to 1 (meridian)
    intensity: np.ndarray          # q × cos α, per atom (electrons² or fm²); NaN where the box has no k-vector
    counts: np.ndarray             # k-vectors per bin, summed over frames
    frames: int
    meta: dict = field(default_factory=dict)


def box_intensity(frames, axis=(0.0, 0.0, 1.0), q_max: float = 3.0, q_bins: int = 60, a_bins: int = 18,
                  per_shell: int = 6000, radiation: str = "xray", deuterate: bool = False) -> BoxFibre:
    """The intensity per atom, |Σ_j w_j exp(i k·r_j)|²/N, on each frame's reciprocal-lattice vectors, binned by |k|
    and |cos α| (α the angle of k to ``axis``, a lab direction such as a tensile run's stretch axis). The sample is
    taken as spun about the axis, as a fibre is. Frames must share one box shape for one k set; a box that changes
    shape (an NPT or tensile run) gets each frame's own k set."""
    ax = np.asarray(axis, float)
    if ax.shape != (3,) or not np.any(ax):
        raise FibreError("the fibre axis is a lab direction (x y z), not all zero")
    ax = ax / np.linalg.norm(ax)
    acc = np.zeros((q_bins, a_bins))
    cnt = np.zeros((q_bins, a_bins))
    kset, cell0, n_frames, conc = None, None, 0, None
    for fr in frames:
        el = sc._elements(fr)
        if fr.cell is None or not all(fr.cell.pbc):
            raise FibreError("an MD fibre pattern needs a box periodic in x, y and z")
        m = np.asarray(fr.cell.matrix, float)
        if kset is None or not np.allclose(m, cell0, atol=1e-6):
            kset = sc.k_vectors(m, q_max, q_bins, per_shell)
            cell0 = m
        k = kset[0]
        kl = np.linalg.norm(k, axis=1)
        rho = sc.densities(fr, k)
        w = sc.weights(sorted(rho), kl, radiation, deuterate)
        amp = sum(w[a] * rho[a] for a in rho)
        val = np.abs(amp) ** 2 / len(el)
        qi = np.minimum((kl / q_max * q_bins).astype(int), q_bins - 1)
        ca = np.abs(k @ ax) / kl
        ai = np.minimum((ca * a_bins).astype(int), a_bins - 1)
        np.add.at(acc, (qi, ai), val)
        np.add.at(cnt, (qi, ai), 1.0)
        if conc is None:
            conc = {e: float((el == e).mean()) for e in sorted(set(el))}
        n_frames += 1
    if not n_frames:
        raise FibreError("no frames")
    with np.errstate(invalid="ignore", divide="ignore"):
        inten = np.where(cnt > 0, acc / cnt, np.nan)
    q = (np.arange(q_bins) + 0.5) * q_max / q_bins
    ca = (np.arange(a_bins) + 0.5) / a_bins
    meta = {"fibre axis": "(" + " ".join(f"{v:g}" for v in ax) + ") in the box", "radiation": radiation,
            "composition": conc, "q_min": f"{sc.q_min_of(fr):.3f} Å⁻¹ (2π over the box's widest plane spacing)",
            "method": "|Σ w exp(ik·r)|²/N on the box's reciprocal lattice, binned by |k| and |cos α|, spun about "
                      "the axis (ADR-0055 C4)"}
    return BoxFibre(q, ca, inten, cnt, n_frames, meta)


def _fill_alpha(bf: BoxFibre, reach: int = 2) -> np.ndarray:
    """Each q row's empty |cos α| bins from its neighbours along α (low q has few k-vectors), but only from bins at
    most ``reach`` bins away: a crystal's Bragg peak fills one α bin of its row, and spreading it along the whole row
    would put a meridian reflection on the equator. Bins farther from any k-vector stay empty (NaN)."""
    out = bf.intensity.copy()
    x = bf.cos_alpha
    idx = np.arange(len(x))
    for i in range(len(bf.q)):
        row = out[i]
        ok = np.isfinite(row)
        if not ok.any():
            continue
        near = np.min(np.abs(idx[:, None] - idx[ok][None, :]), axis=1) <= reach
        filled = np.interp(x, x[ok], row[ok]) if ok.sum() >= 2 else np.full(len(x), row[ok][0])
        # between two k-vector bins farther apart than the reach, leave the gap empty too
        out[i] = np.where(near, filled, np.nan)
    return out


def box_pattern(bf: BoxFibre, wavelength="CuKa1", two_theta=(5.0, 45.0), step: float = 0.1, chi_step: float = 1.0,
                polarisation: bool = True) -> FibrePattern:
    """The binned MD intensity on the flat detector: a pixel (2θ, χ) reads q = 4π sin θ/λ and |cos α| = cos θ cos χ.
    The X-ray polarisation factor (1 + cos² 2θ)/2; no Lorentz factor (as for an amorphous sample)."""
    lam, lam_text = sc.wavelength_of(wavelength)
    tt = np.arange(two_theta[0], two_theta[1] + 1e-9, step)
    chi = np.arange(0, 90 + 1e-9, chi_step)
    th = np.radians(tt / 2)
    q = 4 * np.pi * np.sin(th) / lam
    filled = _fill_alpha(bf)
    ca = np.cos(th)[:, None] * np.cos(np.radians(chi))[None, :]
    dq = bf.q[1] - bf.q[0]
    qi = np.clip(np.round((q - bf.q[0]) / dq).astype(int), 0, len(bf.q) - 1)
    img = np.empty((len(tt), len(chi)))
    for r in range(len(tt)):
        img[r] = np.interp(ca[r], bf.cos_alpha, filled[qi[r]])
    img[(q < float(bf.q[0])) | (q > float(bf.q[-1]) + dq / 2)] = np.nan
    if bf.meta.get("radiation", "xray") == "xray" and polarisation:
        img *= ((1 + np.cos(2 * th) ** 2) / 2)[:, None]
    meta = {**{k: v for k, v in bf.meta.items() if k != "composition"}, "wavelength": lam_text,
            "frames": bf.frames, "spread": "the MD box's own orientation", "Herman f": "–"}
    return FibrePattern(tt, chi, np.nan_to_num(img), [], meta)


def anisotropy(bf: BoxFibre, q_range=None) -> dict:
    """Where the scattering points: ⟨P2(cos α)⟩ of the intensity in a q window (by default the window around the
    strongest q row, the amorphous halo), and the equator/meridian ratio there. ⟨P2⟩ < 0: the intensity sits on the
    equator (chains along the axis scatter sideways); 0: isotropic."""
    import warnings
    filled = _fill_alpha(bf)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)      # rows below the box's q_min are empty
        prof = np.nanmean(filled, axis=1)
    if q_range is None:
        i = int(np.nanargmax(prof))
        sel = slice(max(0, i - 1), i + 2)
    else:
        sel = (bf.q >= q_range[0]) & (bf.q <= q_range[1])
    blk = filled[sel]
    x = bf.cos_alpha
    p2 = (3 * x ** 2 - 1) / 2
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        w = np.nanmean(blk, axis=0)                           # per |cos α| bin; bins are equal in solid angle
    out = {"q": [float(bf.q[sel].min()), float(bf.q[sel].max())], "P2": float(np.sum(w * p2) / np.sum(w)),
           "equator_over_meridian": float(w[0] / w[-1]) if w[-1] > 0 else float("inf")}
    # where the halo peaks along the equator and along the meridian (a stretch moves it: lower q along the axis)
    i0 = int(np.nanargmax(prof))
    lo_q, hi_q = 0.6 * bf.q[i0], 1.4 * bf.q[i0]
    m = (bf.q >= lo_q) & (bf.q <= hi_q)
    nb = max(1, len(x) // 6)

    def peak(cols):
        y = np.nanmean(filled[m][:, cols], axis=1)
        j = int(np.nanargmax(y))
        if 0 < j < len(y) - 1 and np.all(np.isfinite(y[j - 1:j + 2])):     # parabola through the top three bins
            a, b, c = y[j - 1], y[j], y[j + 1]
            den = a - 2 * b + c
            off = 0.5 * (a - c) / den if den != 0 else 0.0
        else:
            off = 0.0
        return float(bf.q[m][j] + off * (bf.q[1] - bf.q[0]))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        out["q_peak_equator"] = peak(slice(0, nb))
        out["q_peak_meridian"] = peak(slice(len(x) - nb, len(x)))
    return out
