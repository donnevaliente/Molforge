"""Simulated scattering (ADR-0038): crystal powder patterns, and S(q) and G(r) from MD frames.

* **Crystal powder patterns:** pymatgen's ``XRDCalculator`` gives peak positions, intensities and hkl (kinematic,
  atomic form factors, Lorentz-polarisation). MolForge adds the peak shape (pseudo-Voigt of an instrumental FWHM, or
  a Scherrer crystallite size) and checks pymatgen with its own direct sum (:func:`direct_peaks`, in the tests).
* **S(q) from frames:** the exact sum on the box's own reciprocal lattice (the method of freud's and Dynasor's
  direct structure factor, here with one fixed set of k-vectors per box so the element pairs add up) for every
  element pair, weighted by X-ray form factors or neutron scattering lengths in the Faber–Ziman form. Or,
  offered, the Fourier transform of the partial g(r) with a Lorch window. And G(r) from S(q).
* **A measured pattern beside it:** scaled by least squares, R_wp over the shared range (:func:`compare`).

Conventions: q = 4π sin θ / λ in Å⁻¹ (freud's k); 2θ in degrees. Total-scattering normalisation (Faber and Ziman
1965): S(q) = 1 + [I(q)/N − ⟨w²⟩] / ⟨w⟩², with I(q)/N = Σ_ab w_a w_b S'_ab(q), where S'_ab = (1/N) Σ_{i∈a, j∈b}
exp(i q·r_ij) (partials normalised by the total N), so S → 1 at large q and the weights cancel for one
element.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

# ---------------------------------------------------------------------------------------------------- constants
WAVELENGTHS = {"CuKa": 1.54184, "CuKa1": 1.54056, "MoKa": 0.71073, "CoKa": 1.79026}   # pymatgen's, Å
DEFAULT_WAVELENGTH = "CuKa1"
SCHERRER_K = 0.9

# Neutron coherent scattering lengths, fm: V. F. Sears, Neutron News 3(3) (1992) 29–37, as tabulated by NIST (NCNR,
# "Neutron scattering lengths and cross sections"), natural elements; D is the 2H isotope. B's imaginary part
# (absorption, −0.213i fm) is dropped and stated.
NEUTRON_B_FM = {"H": -3.7390, "D": 6.671, "Li": -1.90, "B": 5.30, "C": 6.6460, "N": 9.36, "O": 5.803, "F": 5.654,
                "Na": 3.63, "Mg": 5.375, "Al": 3.449, "Si": 4.1491, "P": 5.13, "S": 2.847, "Cl": 9.5770, "K": 3.67,
                "Ca": 4.70, "Ti": -3.438, "Fe": 9.45, "Cu": 7.718, "Zn": 5.680, "Br": 6.795, "I": 5.28}
NEUTRON_SOURCE = "Sears 1992 (Neutron News 3(3) 29–37), NIST table; coherent lengths only, no incoherent background"
XRAY_SOURCE = ("pymatgen's atomic scattering parameters (f(s) = Z − 41.78214 s² Σ a_i exp(−b_i s²), s = sin θ/λ; "
               "the parametrisation of De Graef and McHenry, Structure of Materials, ch. 11–12)")


class ScatteringError(ValueError):
    pass


# ---------------------------------------------------------------------------------------------------- weights
def _xray_params():
    from pymatgen.analysis.diffraction.xrd import ATOMIC_SCATTERING_PARAMS
    return ATOMIC_SCATTERING_PARAMS


def form_factor(element: str, q: np.ndarray) -> np.ndarray:
    """X-ray atomic form factor f(q) in electrons (q in Å⁻¹), from the same coefficients as pymatgen's patterns."""
    from pymatgen.core import Element
    params = _xray_params()
    if element not in params:
        raise ScatteringError(f"no X-ray scattering coefficients for {element!r}")
    s2 = (np.asarray(q, float) / (4 * np.pi)) ** 2
    a = np.array(params[element], float)
    z = Element(element).Z
    return z - 41.78214 * s2 * np.sum(a[:, 0][:, None] * np.exp(-a[:, 1][:, None] * s2), axis=0)


def weights(elements, q: np.ndarray, radiation: str, deuterate: bool = False) -> dict[str, np.ndarray]:
    """Per-element scattering weight against q: X-ray f(q) (electrons) or neutron b (fm, constant)."""
    q = np.asarray(q, float)
    out = {}
    for e in elements:
        if radiation == "xray":
            out[e] = form_factor(e, q)
        elif radiation == "neutron":
            key = "D" if (deuterate and e == "H") else e
            if key not in NEUTRON_B_FM:
                raise ScatteringError(f"no neutron scattering length for {e!r} in MolForge's table "
                                      f"({', '.join(sorted(NEUTRON_B_FM))})")
            out[e] = np.full_like(q, NEUTRON_B_FM[key])
        else:
            raise ScatteringError(f"radiation {radiation!r}: xray or neutron")
    return out


def q_from_two_theta(two_theta, wavelength: float) -> np.ndarray:
    return 4 * np.pi * np.sin(np.radians(np.asarray(two_theta, float)) / 2) / wavelength


def two_theta_from_q(q, wavelength: float) -> np.ndarray:
    x = np.asarray(q, float) * wavelength / (4 * np.pi)
    out = np.full_like(x, np.nan)
    ok = x <= 1
    out[ok] = 2 * np.degrees(np.arcsin(x[ok]))
    return out


def wavelength_of(w) -> tuple[float, str]:
    """A wavelength in Å from a name (CuKa1, CuKa, MoKa, CoKa) or a number; with its label."""
    if isinstance(w, str) and w in WAVELENGTHS:
        return WAVELENGTHS[w], f"{w} ({WAVELENGTHS[w]} Å)"
    try:
        v = float(w)
    except (TypeError, ValueError):
        raise ScatteringError(f"wavelength {w!r}: a number in Å or one of {', '.join(WAVELENGTHS)}") from None
    if not 0.05 < v < 5:
        raise ScatteringError(f"wavelength {v} Å is outside 0.05–5 Å")
    return v, f"{v} Å"


# ---------------------------------------------------------------------------------------------------- crystals
@dataclass
class Pattern:
    """A powder pattern: the peaks (2θ, intensity, d, hkl) and the profile on a 2θ grid."""
    wavelength: float
    two_theta: np.ndarray            # peak positions, degrees
    intensity: np.ndarray            # integrated intensities, unscaled (pymatgen's)
    d: np.ndarray                    # Å
    hkl: list[str]                   # "(1 1 0), (1 -1 0)": the reflections merged into each peak
    grid: np.ndarray = field(default_factory=lambda: np.zeros(0))
    profile: np.ndarray = field(default_factory=lambda: np.zeros(0))
    meta: dict = field(default_factory=dict)

    @property
    def q(self) -> np.ndarray:
        return q_from_two_theta(self.two_theta, self.wavelength)


def _hkl_text(entries) -> str:
    return ", ".join("(" + " ".join(str(int(i)) for i in e["hkl"]) + ")" for e in entries)


def powder_pattern(structure, wavelength="CuKa1", two_theta=(5.0, 60.0), fwhm: float | None = 0.1,
                   size_nm: float | None = None, eta: float = 0.5, step: float = 0.02) -> Pattern:
    """The powder pattern of a pymatgen ``Structure`` (or anything with ``.pymatgen()``, e.g. a Crystal).

    Peak shape: a pseudo-Voigt (``eta`` the Lorentzian fraction) of constant ``fwhm`` (° 2θ, instrumental), or, with
    ``size_nm``, the Scherrer width K λ / (L cos θ) (K 0.9) of a crystallite of that size. Debye–Waller factors are
    not applied (stated in ``meta``)."""
    from pymatgen.analysis.diffraction.xrd import XRDCalculator
    st = structure.pymatgen() if hasattr(structure, "pymatgen") else structure
    lam, lam_text = wavelength_of(wavelength)
    lo, hi = (float(two_theta[0]), float(two_theta[1]))
    if not 0 < lo < hi < 180:
        raise ScatteringError(f"2θ range {lo}–{hi}°: need 0 < from < to < 180")
    calc = XRDCalculator(wavelength=lam)
    pat = calc.get_pattern(st, scaled=False, two_theta_range=(lo, hi))
    p = Pattern(lam, np.asarray(pat.x, float), np.asarray(pat.y, float), np.asarray(pat.d_hkls, float),
                [_hkl_text(h) for h in pat.hkls])
    if size_nm:
        width = f"Scherrer, crystallite {size_nm:.4g} nm (K {SCHERRER_K:.2g})"
    elif fwhm:
        width = f"instrumental FWHM {fwhm:g}° 2θ"
    else:
        width = "sticks (no peak shape)"
    p.meta = {"method": "pymatgen XRDCalculator (kinematic; atomic form factors; Lorentz-polarisation)",
              "wavelength": lam_text, "peak shape": (f"pseudo-Voigt, η {eta:g}, " + width) if (fwhm or size_nm)
              else width, "Debye–Waller": "not applied", "form factors": XRAY_SOURCE,
              "intensity": "integrated, unscaled; the profile's peak areas equal them"}
    if fwhm or size_nm:
        p.grid = np.arange(lo, hi + step / 2, step)
        p.profile = profile(p.grid, p.two_theta, p.intensity, lam, fwhm=fwhm, size_nm=size_nm, eta=eta)
    return p


def peak_widths(two_theta, wavelength: float, fwhm: float | None = 0.1, size_nm: float | None = None) -> np.ndarray:
    tt = np.asarray(two_theta, float)
    if size_nm:
        theta = np.radians(tt / 2)
        return np.degrees(SCHERRER_K * wavelength / (size_nm * 10.0 * np.cos(theta)))
    if not fwhm or fwhm <= 0:
        raise ScatteringError("a peak shape needs fwhm > 0 or a crystallite size")
    return np.full_like(tt, float(fwhm))


def profile(grid, centres, areas, wavelength: float, fwhm=0.1, size_nm=None, eta: float = 0.5) -> np.ndarray:
    """Pseudo-Voigt peaks of unit-normalised shape times ``areas`` on ``grid`` (° 2θ)."""
    if not 0 <= eta <= 1:
        raise ScatteringError(f"η {eta}: between 0 (Gaussian) and 1 (Lorentzian)")
    x = np.asarray(grid, float)[:, None]
    c = np.asarray(centres, float)[None, :]
    w = peak_widths(centres, wavelength, fwhm, size_nm)[None, :]
    sig = w / (2 * np.sqrt(2 * np.log(2)))
    gauss = np.exp(-0.5 * ((x - c) / sig) ** 2) / (sig * np.sqrt(2 * np.pi))
    gam = w / 2
    lor = gam / (np.pi * ((x - c) ** 2 + gam ** 2))
    return ((eta * lor + (1 - eta) * gauss) * np.asarray(areas, float)[None, :]).sum(axis=1)


def direct_peaks(structure, wavelength="CuKa1", two_theta=(5.0, 60.0), tol: float = 1e-5) -> tuple[np.ndarray,
                                                                                                    np.ndarray]:
    """MolForge's own kinematic sum, the check on pymatgen: every reciprocal point g within the range, I =
    |Σ_j f_j(g) exp(2πi g·r_j)|² × (1 + cos² 2θ) / (sin² θ cos θ), summed over the points of one 2θ (within
    ``tol``°). Returns (2θ, intensity)."""
    st = structure.pymatgen() if hasattr(structure, "pymatgen") else structure
    lam, _ = wavelength_of(wavelength)
    lo, hi = two_theta
    rec = st.lattice.reciprocal_lattice_crystallographic          # 1/d units
    s_max = 2 * np.sin(np.radians(hi) / 2) / lam
    pts = rec.get_points_in_sphere([[0, 0, 0]], [0, 0, 0], s_max)
    hkl = np.array([np.round(p[0]).astype(int) for p in pts] if pts else np.zeros((0, 3)), int).reshape(-1, 3)
    g_len = np.array([p[1] for p in pts], float)
    keep = g_len > 1e-10
    hkl, g_len = hkl[keep], g_len[keep]
    tt = 2 * np.degrees(np.arcsin(np.clip(g_len * lam / 2, 0, 1)))
    inr = (tt >= lo) & (tt <= hi)
    hkl, g_len, tt = hkl[inr], g_len[inr], tt[inr]
    frac = np.array([s.frac_coords for s in st], float)
    els = [s.specie.symbol for s in st]
    q = 2 * np.pi * g_len
    f = {e: form_factor(e, q) for e in set(els)}
    fj = np.array([f[e] for e in els])                                   # (n_atoms, n_points)
    phase = np.exp(2j * np.pi * frac @ hkl.T)                             # (n_atoms, n_points)
    F = (fj * phase).sum(axis=0)
    theta = np.radians(tt / 2)
    lp = (1 + np.cos(2 * theta) ** 2) / (np.sin(theta) ** 2 * np.cos(theta))
    inten = np.abs(F) ** 2 * lp
    order = np.argsort(tt)
    tt, inten = tt[order], inten[order]
    out_t, out_i = [], []
    for t, i in zip(tt, inten, strict=True):
        if out_t and abs(t - out_t[-1]) < tol:
            out_i[-1] += i
        else:
            out_t.append(t)
            out_i.append(i)
    return np.array(out_t), np.array(out_i)


# ---------------------------------------------------------------------------------------------------- frames
def _elements(frame) -> np.ndarray:
    el = frame.particles.get("element")
    if el is None:
        raise ScatteringError("these frames have no element column (scattering needs each atom's element)")
    el = np.asarray(el).astype(str)
    if (el == "").any() or (el == "?").any():
        raise ScatteringError("some atoms have no element")
    return el


def _box_points(frame):
    """freud box and centred points of a frame (the cell must be periodic in all three directions)."""
    from .pipeline.neighbors import Periodic
    if frame.cell is None or not all(frame.cell.pbc):
        raise ScatteringError("S(q) needs a box periodic in x, y and z")
    per = Periodic(frame.cell, frame.positions, 0.1)
    return per.box, per.points, per


def q_min_of(frame) -> float:
    """The smallest q a box resolves, 2π over the largest spacing of its cell's lattice planes (2π/L for a cube).
    Below it the box says nothing (ADR-0038 caution 1)."""
    m = np.asarray(frame.cell.matrix, float)
    vol = abs(np.linalg.det(m))
    heights = [vol / np.linalg.norm(np.cross(m[(i + 1) % 3], m[(i + 2) % 3])) for i in range(3)]
    return float(2 * np.pi / max(heights))


def k_vectors(cell_matrix, q_max: float, bins: int, per_bin: int = 500, seed: int = 0) -> tuple[np.ndarray,
                                                                                              np.ndarray]:
    """Reciprocal-lattice vectors of a box up to ``q_max`` (Å⁻¹), at most ``per_bin`` in each of ``bins`` shells
    (all of them where a shell has fewer), chosen with a fixed seed so every element pair and every frame of one box
    uses the same set. One of each ±k pair is kept (S(k) = S(−k)). Returns (k vectors (n, 3), shell index)."""
    m = np.asarray(cell_matrix, float)
    rec = 2 * np.pi * np.linalg.inv(m).T                     # rows: reciprocal vectors b1, b2, b3
    vol = abs(np.linalg.det(m))
    heights = np.array([vol / np.linalg.norm(np.cross(m[(i + 1) % 3], m[(i + 2) % 3])) for i in range(3)])
    nmax = np.ceil(q_max * heights / (2 * np.pi)).astype(int)
    rng = np.random.default_rng(seed)
    total = int(np.prod(2 * nmax + 1))
    if total <= 3_000_000:
        g = np.stack(np.meshgrid(*[np.arange(-n, n + 1) for n in nmax], indexing="ij"), -1).reshape(-1, 3)
    else:                                                    # the small shells in full, the rest by random draws
        inner = np.maximum(1, (nmax * (1_000_000 / total) ** (1 / 3)).astype(int))
        g_in = np.stack(np.meshgrid(*[np.arange(-n, n + 1) for n in inner], indexing="ij"), -1).reshape(-1, 3)
        g_out = np.stack([rng.integers(-n, n + 1, 50 * per_bin * bins) for n in nmax], -1)
        g = np.vstack([g_in, g_out])
        span = 2 * nmax + 1                                   # one integer key per triple: a fast 1-D unique
        key = ((g[:, 0] + nmax[0]) * span[1] + (g[:, 1] + nmax[1])) * span[2] + (g[:, 2] + nmax[2])
        g = g[np.unique(key, return_index=True)[1]]
    first = np.where(g[:, 0] != 0, g[:, 0], np.where(g[:, 1] != 0, g[:, 1], g[:, 2]))
    g = g[first > 0]                                          # one of each ±k, no k = 0
    k = g @ rec
    kl = np.linalg.norm(k, axis=1)
    keep = kl <= q_max
    k, kl = k[keep], kl[keep]
    shell = np.minimum((kl / q_max * bins).astype(int), bins - 1)
    chosen = []
    for b in range(bins):
        idx = np.flatnonzero(shell == b)
        if len(idx) > per_bin:
            idx = rng.choice(idx, per_bin, replace=False)
        chosen.append(idx)
    sel = np.concatenate(chosen) if chosen else np.zeros(0, int)
    return k[sel], shell[sel]


def densities(frame, k: np.ndarray) -> dict[str, np.ndarray]:
    """ρ_a(k) = Σ_{i∈a} exp(i k·r_i) per element on the box's reciprocal-lattice vectors ``k`` (from
    :func:`k_vectors`), computed from fractional coordinates so the phases stay exact."""
    if frame.cell is None or not all(frame.cell.pbc):
        raise ScatteringError("S(q) needs a box periodic in x, y and z")
    el = _elements(frame)
    m = np.asarray(frame.cell.matrix, float)
    frac = np.asarray(frame.positions, float) @ np.linalg.inv(m)
    frac -= np.floor(frac)                                   # phases from fractional coordinates in [0, 1): k·r =
    nvec = (k @ m.T / (2 * np.pi)).round()                   # 2π n·f, exact in float32 to ~1e-4 rad at n ≈ 200
    tn = (2 * np.pi * nvec.T).astype(np.float32)
    rho = {}
    for a in sorted(set(el)):
        fa = frac[el == a].astype(np.float32)
        re = np.zeros(len(k), np.float64)
        im = np.zeros(len(k), np.float64)
        step = max(1, 8_000_000 // max(1, len(k)))
        for i in range(0, len(fa), step):
            ph = fa[i:i + step] @ tn
            re += np.cos(ph).sum(axis=0, dtype=np.float64)
            im += np.sin(ph).sum(axis=0, dtype=np.float64)
        rho[a] = re + 1j * im
    return rho


def partials_direct(frame, q_max: float, bins: int, per_bin: int = 500, kset=None) -> tuple[np.ndarray, dict]:
    """S'_ab(q) = (1/N) Re[ρ_a(k) ρ_b(k)*], ρ_a(k) = Σ_{i∈a} exp(i k·r_i), averaged over the k of each shell, for
    every element pair of one frame (a ≤ b): the exact sum on the box's reciprocal lattice, every pair on the same k
    (so the partials add up to the total). ``kset`` (from :func:`k_vectors`) reuses one set across frames. Returns
    (shell centres, {(a, b): S'_ab}); shells with no k are NaN."""
    if frame.cell is None or not all(frame.cell.pbc):
        raise ScatteringError("S(q) needs a box periodic in x, y and z")
    el = _elements(frame)
    k, shell = kset if kset is not None else k_vectors(frame.cell.matrix, q_max, bins, per_bin)
    rho = densities(frame, k)
    names = sorted(rho)
    n = len(el)
    count = np.bincount(shell, minlength=bins).astype(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = {}
        for ia, a in enumerate(names):
            for b in names[ia:]:
                sk = (rho[a] * np.conj(rho[b])).real / n
                out[(a, b)] = np.bincount(shell, weights=sk, minlength=bins) / count
    q = (np.arange(bins) + 0.5) * q_max / bins
    return q, out


def combine(q: np.ndarray, partials: dict, conc: dict, radiation: str, deuterate: bool = False) -> dict:
    """Faber–Ziman total S(q) and each pair's weighted share of S(q) − 1, from :func:`partials_direct`."""
    w = weights(sorted(conc), q, radiation, deuterate)
    mean_w = sum(conc[e] * w[e] for e in conc)
    mean_w2 = sum(conc[e] * w[e] ** 2 for e in conc)
    if np.any(np.abs(mean_w) < 1e-9):
        raise ScatteringError("the mean scattering weight is zero at some q (neutron lengths cancelling): the "
                              "Faber–Ziman normalisation is undefined; try deuterating")
    total = np.zeros_like(q)
    share = {}
    for (a, b), s in partials.items():
        mult = 1.0 if a == b else 2.0
        term = mult * w[a] * w[b] * s
        total += term
        self_part = conc[a] * w[a] ** 2 if a == b else 0.0
        share[f"{a}-{b}"] = (term - self_part) / mean_w ** 2
    return {"S": 1.0 + (total - mean_w2) / mean_w ** 2, "shares": share}


def partial_rdfs(frame, r_max: float, bins: int) -> tuple[np.ndarray, dict, float]:
    """Partial g_ab(r) of one frame for every element pair (a ≤ b), and the number density."""
    from .pipeline.modifiers.trajectory import _freud_counts
    from .pipeline.neighbors import Periodic
    el = _elements(frame)
    per = Periodic(frame.cell, frame.positions, r_max)
    edges = np.linspace(0.0, r_max, int(bins) + 1)
    shell = 4.0 / 3.0 * np.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
    names = sorted(set(el))
    out = {}
    made: dict = {}
    for ia, a in enumerate(names):
        idx_a = np.flatnonzero(el == a)
        for b in names[ia:]:
            idx_b = np.flatnonzero(el == b)
            same = a == b
            h = _freud_counts(per, idx_a, idx_b, same, int(bins), r_max, made)
            npairs = len(idx_a) * len(idx_b) - (len(idx_a) if same else 0)
            out[(a, b)] = h / (npairs / per.volume * shell)
    return 0.5 * (edges[1:] + edges[:-1]), out, len(el) / per.volume


def sq_from_rdf(r: np.ndarray, g: dict, rho: float, conc: dict, q: np.ndarray, radiation: str,
                deuterate: bool = False, lorch: bool = True) -> dict:
    """S(q) by Fourier transform of the partial g_ab(r) (Faber–Ziman), with the Lorch window
    sin(πr/R)/(πr/R) by default (Lorch 1969) against the termination ripples at R = r_max."""
    dr = r[1] - r[0]
    R = r[-1] + dr / 2
    win = np.sinc(r / R) if lorch else np.ones_like(r)        # numpy sinc(x) = sin(πx)/(πx)
    qr = np.outer(q, r)
    kern = np.sinc(qr / np.pi)                                 # sin(qr)/(qr)
    w = weights(sorted(conc), q, radiation, deuterate)
    mean_w = sum(conc[e] * w[e] for e in conc)
    total_f = np.zeros_like(q)
    share = {}
    for (a, b), gab in g.items():
        s_ab = 4 * np.pi * rho * (kern * (r ** 2 * (gab - 1.0) * win)[None, :]).sum(axis=1) * dr
        mult = 1.0 if a == b else 2.0
        term = mult * conc[a] * conc[b] * w[a] * w[b] * s_ab / mean_w ** 2
        total_f += term
        share[f"{a}-{b}"] = term
    return {"S": 1.0 + total_f, "shares": share}


def pdf_from_sq(q: np.ndarray, s: np.ndarray, r: np.ndarray, lorch: bool = False) -> np.ndarray:
    """The reduced pair distribution function G(r) = (2/π) ∫ q [S(q) − 1] sin(qr) dq over the q given (its range
    stated by the caller: the truncation at q_max broadens G(r))."""
    q = np.asarray(q, float)
    ok = np.isfinite(s)
    q, s = q[ok], np.asarray(s, float)[ok]
    win = np.sinc(q / q[-1]) if lorch else np.ones_like(q)
    integrand = (q * (s - 1.0) * win)[None, :] * np.sin(np.outer(r, q))
    return 2 / np.pi * np.trapezoid(integrand, q, axis=1)


def block_se(rows: np.ndarray, blocks: int = 4) -> np.ndarray:
    """The SE of the mean of per-frame rows (n_frames, n_q) from ``blocks`` block means; NaN under 2 frames per
    block."""
    rows = np.asarray(rows, float)
    n = len(rows)
    if n < 2 * blocks:
        blocks = n // 2
    if blocks < 2:
        return np.full(rows.shape[1], np.nan)
    means = np.array([b.mean(axis=0) for b in np.array_split(rows, blocks)])
    return means.std(axis=0, ddof=1) / np.sqrt(blocks)


# ---------------------------------------------------------------------------------------------------- measured
def read_measured(path) -> tuple[np.ndarray, np.ndarray]:
    """A measured pattern: two columns (2θ or q, intensity); lines starting #, ! or a letter are skipped; commas,
    tabs or spaces."""
    xs, ys = [], []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            t = line.strip().replace(",", " ").replace(";", " ")
            if not t or t[0] in "#!" or t[0].isalpha():
                continue
            parts = t.split()
            try:
                x, y = float(parts[0]), float(parts[1])
            except (ValueError, IndexError):
                continue
            xs.append(x)
            ys.append(y)
    if len(xs) < 5:
        raise ScatteringError(f"{path}: fewer than 5 data rows (two numeric columns)")
    x, y = np.array(xs), np.array(ys)
    order = np.argsort(x)
    return x[order], y[order]


def compare(x_obs, y_obs, x_calc, y_calc) -> dict:
    """The simulated pattern on the measured x, scaled by weighted least squares (weights 1/y_obs, the counting
    statistics), and R_wp = sqrt(Σ w (y_obs − s y_calc)² / Σ w y_obs²) over the shared range. Not a Rietveld fit: no
    background, zero shift or peak-shape refinement."""
    x_obs, y_obs = np.asarray(x_obs, float), np.asarray(y_obs, float)
    x_calc, y_calc = np.asarray(x_calc, float), np.asarray(y_calc, float)
    lo, hi = max(x_obs.min(), x_calc.min()), min(x_obs.max(), x_calc.max())
    m = (x_obs >= lo) & (x_obs <= hi) & (y_obs > 0)
    if m.sum() < 5:
        raise ScatteringError("the measured and simulated patterns share fewer than 5 points")
    yc = np.interp(x_obs[m], x_calc, y_calc)
    yo = y_obs[m]
    w = 1.0 / yo
    scale = float((w * yo * yc).sum() / (w * yc * yc).sum())
    rwp = float(np.sqrt((w * (yo - scale * yc) ** 2).sum() / (w * yo ** 2).sum()))
    return {"scale": scale, "R_wp": rwp, "range": (float(lo), float(hi)), "points": int(m.sum()),
            "x": x_obs[m], "measured": yo, "simulated_scaled": scale * yc,
            "note": "after scaling only: no background, zero shift or peak-shape refinement (not a Rietveld fit)"}


def pattern_marks(two_theta, intensity, hkl, grid, profile, n: int = 6, gap: float | None = None):
    """Labels for the ``n`` strongest reflections of a powder pattern, as (2θ, height on the scaled
    ``profile``, "(h k l)"), skipping any reflection within ``gap`` degrees of a stronger labelled one so
    labels don't collide (default: 4 % of the plotted range, at least 0.6°). ``profile`` is the curve the
    labels sit on, already scaled as plotted."""
    two_theta, intensity = np.asarray(two_theta, float), np.asarray(intensity, float)
    grid, profile = np.asarray(grid, float), np.asarray(profile, float)
    if gap is None:
        gap = max(0.6, 0.04 * float(grid.max() - grid.min())) if grid.size else 0.6
    picked: list[int] = []
    for i in np.argsort(-intensity):
        if len(picked) >= n:
            break
        if all(abs(two_theta[i] - two_theta[j]) > gap for j in picked):
            picked.append(int(i))
    marks = []
    for i in sorted(picked, key=lambda i: two_theta[i]):
        near = np.abs(grid - two_theta[i]) < gap / 2
        y = float(profile[near].max()) if near.any() else float(np.interp(two_theta[i], grid, profile))
        marks.append((float(two_theta[i]), y, f"({str(hkl[i]).strip('()')})"))
    return marks
